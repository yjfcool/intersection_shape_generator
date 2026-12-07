#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_all.hpp>
#include "constraints/infeasibility_detector.h"
#include "constraints/fence_check.h"
#include "optimizer/sdf_field.h"
#include <queue>
#include <unordered_set>

using namespace isg;

static Polygon2d makeSquarePoly(Vec2d c, double half) {
    Polygon2d p;
    p.outer = {{c[0]-half,c[1]-half},{c[0]+half,c[1]-half},
               {c[0]+half,c[1]+half},{c[0]-half,c[1]+half}};
    return p;
}

// ──────────────────────────────────────────────────────────────
TEST_CASE("BFS: open corridor is reachable", "[infeasibility]") {
    BoundingBox2d roi; roi.min_pt={-1,-5}; roi.max_pt={11,5};
    SDFField sdf; sdf.build(roi, {}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 8.0);
    bool ok = bfsReachable(sdf, fence, Vec2d(0,0), Vec2d(10,0), 0.2);
    REQUIRE(ok);
}

TEST_CASE("BFS: blocked by obstacle spanning full width", "[infeasibility]") {
    // Obstacle fills the entire corridor. The fence below spans y in [-6,6], so
    // the obstacle must reach past +/-6 to actually seal it; an obstacle of only
    // y in [-5,5] leaves a 1m gap under the fence roof that BFS legitimately
    // walks through.
    Polygon2d obs_poly;
    obs_poly.outer = {{3,-6.5},{7,-6.5},{7,6.5},{3,6.5}};
    Obstacle obs; obs.geometry = obs_poly;

    BoundingBox2d roi; roi.min_pt={-1,-6}; roi.max_pt={11,6};
    SDFField sdf; sdf.build(roi, {obs}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 6.0);
    bool ok = bfsReachable(sdf, fence, Vec2d(0,0), Vec2d(10,0), 0.3);
    REQUIRE_FALSE(ok);
}

TEST_CASE("detectSandwich: obstacle pressed against fence", "[infeasibility]") {
    // Obstacle touching right fence edge
    Polygon2d obs_poly;
    obs_poly.outer = {{8,-1},{10,-1},{10,1},{8,1}};
    Obstacle obs; obs.geometry = obs_poly;

    BoundingBox2d roi; roi.min_pt={-1,-6}; roi.max_pt={11,6};
    SDFField sdf; sdf.build(roi, {obs}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 5.0);  // right edge at x=10
    bool sandwich = detectSandwich(sdf, fence, 0.5);
    // Obstacle butts against fence → sandwich
    REQUIRE(sandwich);
}

TEST_CASE("preCheck: C-type topological block detected", "[infeasibility]") {
    Polygon2d obs_poly;
    obs_poly.outer = {{3,-5},{7,-5},{7,5},{3,5}};
    Obstacle obs; obs.geometry = obs_poly;

    BoundingBox2d roi; roi.min_pt={-1,-6}; roi.max_pt={11,6};
    SDFField sdf; sdf.build(roi, {obs}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 5.0);
    auto res = preCheck(sdf, fence, Vec2d(0,0), Vec2d(10,0), 3.5);
    REQUIRE(res.topological_block);
    REQUIRE(res.type == ViolationInfo::InfeasibilityType::TopologicalBlock);
}

TEST_CASE("preCheck: A-type narrow passage detected", "[infeasibility]") {
    // Small obstacle on one side leaving narrow gap
    Polygon2d obs_poly;
    obs_poly.outer = {{3,-4},{7,-4},{7,-0.5},{3,-0.5}};
    Obstacle obs; obs.geometry = obs_poly;

    BoundingBox2d roi; roi.min_pt={-1,-5}; roi.max_pt={11,5};
    SDFField sdf; sdf.build(roi, {obs}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 4.5);
    // Required width 6m (3 lanes × 2m): corridor only ~0.5m
    auto res = preCheck(sdf, fence, Vec2d(0,0), Vec2d(10,0), 6.0);
    REQUIRE(res.narrow_passage);
}

TEST_CASE("preCheck: no issue for clear corridor", "[infeasibility]") {
    BoundingBox2d roi; roi.min_pt={-1,-6}; roi.max_pt={11,6};
    SDFField sdf; sdf.build(roi, {}, 0.5, 0.0);

    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 5.0);
    auto res = preCheck(sdf, fence, Vec2d(0,0), Vec2d(10,0), 3.0);
    REQUIRE_FALSE(res.topological_block);
    REQUIRE_FALSE(res.fence_sandwich);
    REQUIRE(res.type == ViolationInfo::InfeasibilityType::None);
}

TEST_CASE("makeFallbackCurve: topological block → Infeasible", "[infeasibility]") {
    PreCheckResult pre;
    pre.topological_block = true;
    pre.type = ViolationInfo::InfeasibilityType::TopologicalBlock;

    Connectivity conn;
    conn.id="X"; conn.entry_lane_id="L1"; conn.exit_lane_id="R1";
    conn.turn_type = ConnTurnType::Straight;

    auto cc = makeFallbackCurve(pre, conn, Vec2d(0,0), Vec2d(5,0));
    REQUIRE(cc.status == CurveStatus::Infeasible);
    REQUIRE(!cc.curve);
}

TEST_CASE("makeFallbackCurve: sandwich → Degraded straight line", "[infeasibility]") {
    PreCheckResult pre;
    pre.fence_sandwich = true;
    pre.type = ViolationInfo::InfeasibilityType::Sandwich;

    Connectivity conn;
    conn.id="Y"; conn.entry_lane_id="L1"; conn.exit_lane_id="R1";
    conn.turn_type = ConnTurnType::Straight;

    Vec2d p0(0,0), p1(5,0);
    auto cc = makeFallbackCurve(pre, conn, p0, p1);
    REQUIRE(cc.status == CurveStatus::Degraded);
    REQUIRE(cc.curve);

    // Straight line: endpoints match
    REQUIRE_THAT((cc.curve->startPt()-p0).norm(),
                 Catch::Matchers::WithinAbs(0.0, 0.1));
    REQUIRE_THAT((cc.curve->endPt()  -p1).norm(),
                 Catch::Matchers::WithinAbs(0.0, 0.1));
}

TEST_CASE("tryRelaxFence: expansion blocked by road edge", "[infeasibility]") {
    Polygon2d fence = makeSquarePoly(Vec2d(5,0), 5.0);  // ±5 in both dims

    // Road edge exactly at fence boundary x=10
    LineString2d edge; edge.points = {{10,-10},{10,10}};
    Boundary bnd; bnd.type = Boundary::Type::RoadEdge; bnd.geometry = edge;

    Vec2d conflict(9, 0);
    auto res = tryRelaxFence(fence, {bnd}, conflict, 1.5);
    // Expansion would cross road edge → must fail
    REQUIRE_FALSE(res.success);
}

TEST_CASE("polygonContains basic", "[fence_check]") {
    Polygon2d square = makeSquarePoly(Vec2d(0,0), 2.0);
    REQUIRE( polygonContains(square, Vec2d(0,0)));
    REQUIRE( polygonContains(square, Vec2d(1,1)));
    REQUIRE_FALSE(polygonContains(square, Vec2d(3,0)));
    REQUIRE_FALSE(polygonContains(square, Vec2d(0,5)));
}

// 独立保留逐查询洪泛作为等价性参考，覆盖端点格强制可达的原有语义。
static bool referenceBfsReachable(const SDFField& sdf, const Polygon2d& fence,
                  const Vec2d& start, const Vec2d& goal, double mc) {
    if (!sdf.valid())
        return true;
    std::pair<int, int> _sc = sdf.worldToCell(start);
    int sr = _sc.first;
    int sc_ = _sc.second;
    std::pair<int, int> _gc = sdf.worldToCell(goal);
    int gr = _gc.first;
    int gc_ = _gc.second;
    int rows = sdf.rows(), cols = sdf.cols();
    auto key = [&](int r, int c) { return r * cols + c; };
    std::unordered_set<int> vis;
    std::queue<std::pair<int, int>> q;
    // 起终点由连接关系强制指定，其所在栅格必须视为可行域的一部分：连接点通常
    // 就落在围栏（路口面）边界上，格心因半格偏移常常落到围栏外，若一并套用
    // 围栏/净距门禁，任何干净通道都会被误判成拓扑死锁。
    auto isEndpointCell = [&](int r, int c) {
        return (r == sr && c == sc_) || (r == gr && c == gc_);
    };
    auto push = [&](int r, int c) {
        if (r < 0 || r >= rows || c < 0 || c >= cols)
            return;
        if (vis.count(key(r, c)))
            return;
        if (!isEndpointCell(r, c)) {
            Vec2d w = sdf.cellToWorld(r, c);
            std::pair<double, Vec2d> _q = sdf.queryWithGrad(w);
            if (_q.first < mc)
                return;
            if (!fence.outer.empty() && !polygonContains(fence, w))
                return;
        }
        vis.insert(key(r, c));
        q.push({r, c});
    };
    push(sr, sc_);
    int dx[] = {0, 0, 1, -1, 1, 1, -1, -1}, dy[] = {1, -1, 0, 0, 1, -1, 1, -1};
    while (!q.empty()) {
        std::pair<int, int> _fr = q.front();
        int r = _fr.first;
        int c = _fr.second;
        q.pop();
        if (r == gr && c == gc_)
            return true;
        for (int d = 0; d < 8; ++d)
            push(r + dx[d], c + dy[d]);
    }
    return false;
}

TEST_CASE("BFS component cache matches flood fill and invalidates on scene edits",
          "[infeasibility][component_cache]") {
    BoundingBox2d roi; roi.min_pt = Vec2d(-2,-4); roi.max_pt = Vec2d(12,4);
    SDFField sdf;
    Obstacle blocker; blocker.id = "divider";
    blocker.geometry.outer = {Vec3d(4,-4),Vec3d(5,-4),Vec3d(5,1),Vec3d(4,1)};
    sdf.build(roi, {blocker}, 0.5, 0.0);
    Polygon2d fence;
    fence.outer = {Vec3d(0,-3),Vec3d(10,-3),Vec3d(10,3),Vec3d(0,3)};
    const std::vector<Vec2d> points = {Vec2d(0,0),Vec2d(10,0),Vec2d(2,-2),
        Vec2d(8,-2),Vec2d(4.1,0),Vec2d(4.4,0),Vec2d(5.1,0),
        Vec2d(4,2),Vec2d(11,2),Vec2d(-1,-2)};
    const auto verify = [&](const SDFField& field, const Polygon2d& domain) {
        for (double clearance : {0.0,0.3,0.8})
            for (const auto& start : points)
                for (const auto& goal : points) {
                    INFO("start " << start.x() << "," << start.y()
                         << " goal " << goal.x() << "," << goal.y()
                         << " clearance " << clearance);
                    CHECK(bfsReachable(field, domain, start, goal, clearance) ==
                          referenceBfsReachable(field, domain, start, goal, clearance));
                }
    };
    verify(sdf, fence);
    const auto original_revision = sdf.revision();
    const SDFField copy = sdf;
    CHECK(copy.revision() == original_revision);
    verify(copy, fence);
    // 原对象局部更新后版本改变；副本必须仍使用其自己的旧网格连通性。
    blocker.geometry.outer = {Vec3d(4,-4),Vec3d(5,-4),Vec3d(5,4),Vec3d(4,4)};
    sdf.updateRegion(roi, {blocker});
    CHECK(sdf.revision() != original_revision);
    verify(sdf, fence);
    verify(copy, fence);
    fence.outer[2].y() = 0.5;
    verify(sdf, fence);  // 同一SDF但围栏变化也必须失效。
    const auto update_revision = sdf.revision();
    sdf.build(roi, {}, 0.5, 0.0);
    CHECK(sdf.revision() != update_revision);
    verify(sdf, fence);
    sdf.build(roi, {}, 0.5, 0.0);  // SDF自身的build缓存命中也要准确失效。
    verify(sdf, fence);
}
