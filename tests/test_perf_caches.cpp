// 性能优化引入的缓存与包围盒剪枝的等价性回归。
//
// 本轮把三处热路径改成「先查缓存/先按包围盒拒绝，再做原判定」：
//   1. IntersectionInput::findLane 的 id→Lane* 两级缓存；
//   2. cachedBoundarySafetySegments 按内容指纹复用边界安全段；
//   3. curveBoundarySafety / curveRawIntersectsBoundariesImpl 的分段包围盒剪枝。
// 这些改动都以「跳过的工作结论必然相同」为前提，所以回归的重点是：缓存不会
// 跨输入串味、原地改写输入后不会返回过期结果、贴近包围盒边界的真实接触不会
// 被剪枝漏判。
#include <catch2/catch_test_macros.hpp>

#include <string>
#include <vector>

#include "constraints/boundary_safety.h"
#include "curve/bezier.h"
#include "generation/curve_sampling.h"
#include "geometry/predicates.h"
#include <random>
#include "types.h"
#include "utils.h"
#include "perf_measurement.h"

using namespace isg;

TEST_CASE("Repeated timing rejects a single hard-limit overrun", "[perf_cache][timing]") {
    // 中位数合格不能掩盖尾部18.806秒；同时锁定偶数次和单次统计。
    const auto tail = summarizePerformance({11229.0, 18806.0, 11361.0});
    CHECK(tail.minimum == 11229.0);
    CHECK(tail.median == 11361.0);
    CHECK(tail.maximum == 18806.0);
    CHECK(tail.exceedsHardLimit(15000.0));
    const auto even = summarizePerformance({4000.0, 1000.0, 3000.0, 2000.0});
    CHECK(even.median == 2500.0);
    CHECK_FALSE(even.exceedsHardLimit(15000.0));
    CHECK(summarizePerformance({14999.0}).maximum == 14999.0);
}

namespace {

Lane makeLane(const std::string& id, const std::vector<Vec2d>& pts) {
    Lane lane;
    lane.id = id;
    lane.geometry.points = toVec3dArray(pts);
    return lane;
}

Boundary makeBoundary(const std::string& id, Boundary::Type type,
                      const std::vector<Vec2d>& pts) {
    Boundary bnd;
    bnd.id = id;
    bnd.type = type;
    bnd.geometry.points = toVec3dArray(pts);
    return bnd;
}

bool samePoint(const Vec2d& a, const Vec2d& b) {
    return a.x() == b.x() && a.y() == b.y();
}

BezierCurve straightCurve(const Vec2d& from, const Vec2d& to) {
    BezierSegment seg;
    seg.ctrl[0] = from;
    seg.ctrl[1] = from + (to - from) / 3.0;
    seg.ctrl[2] = from + 2.0 * (to - from) / 3.0;
    seg.ctrl[3] = to;
    BezierCurve curve;
    curve.segs.push_back(seg);
    return curve;
}

}  // namespace

TEST_CASE("Sampled pair block masks match unindexed intersections and first witnesses",
          "[perf_cache][joint_candidate][cluster]") {
    // 索引关闭后使用原逐段双循环作为独立参照；覆盖最后不完整块、
    // 64块位图边界、超过64块的回退、反序与共享端点容差。
    for (int count : {15, 48, 239, 1025, 1042}) {
        for (int mode = 0; mode < 4; ++mode) {
            SampledCurve a, b;
            for (int i = 0; i < count; ++i) {
                const double t = double(i) / (count - 1);
                const double x = -15.0 + 30.0 * t;
                a.pts.push_back(Vec2d(x, 3.0 * std::sin(6.0 * t)));
                b.pts.push_back(Vec2d(x, mode == 0 ? 8.0 :
                    mode == 1 ? -2.0 + 4.0 * t :
                    mode == 2 ? 3.0 * std::sin(6.0 * t) : 3.0 * t));
            }
            if (mode == 3) std::reverse(b.pts.begin(), b.pts.end());
            a.start = a.pts.front(); a.end = a.pts.back();
            b.start = b.pts.front(); b.end = b.pts.back();
            buildSampledCurveIndex(a); buildSampledCurveIndex(b);
            auto plain_a = a, plain_b = b;
            plain_a.segment_boxes.clear(); plain_a.block_boxes.clear();
            plain_b.segment_boxes.clear(); plain_b.block_boxes.clear();
            for (bool near_overlap : {false, true}) {
                Vec2d indexed_hit(123, 456), plain_hit = indexed_hit;
                const bool indexed = sampledCurvesIntersectBusiness(
                    a, b, 0.15, &indexed_hit, near_overlap);
                const bool plain = sampledCurvesIntersectBusiness(
                    plain_a, plain_b, 0.15, &plain_hit, near_overlap);
                INFO("points=" << count << " mode=" << mode << " near=" << near_overlap);
                CHECK(indexed == plain);
                CHECK(indexed_hit.isApprox(plain_hit, 1e-12));
            }
        }
    }
}

TEST_CASE("findLane cache keeps per-input results separate", "[perf_cache]") {
    IntersectionInput a;
    a.lanes.push_back(makeLane("L1", {Vec2d(0, 0), Vec2d(10, 0)}));
    a.lanes.push_back(makeLane("L2", {Vec2d(0, 5), Vec2d(10, 5)}));

    IntersectionInput b;
    b.lanes.push_back(makeLane("L1", {Vec2d(0, 100), Vec2d(10, 100)}));

    // 两个输入交替查询同一个 id：缓存必须按输入对象隔离，不能互相串味。
    for (int i = 0; i < 4; ++i) {
        const Lane* la = a.findLane("L1");
        const Lane* lb = b.findLane("L1");
        REQUIRE(la != nullptr);
        REQUIRE(lb != nullptr);
        CHECK(la->geometry.points.front().y() == 0.0);
        CHECK(lb->geometry.points.front().y() == 100.0);
    }
    CHECK(a.findLane("L2") != nullptr);
    CHECK(a.findLane("missing") == nullptr);
    CHECK(b.findLane("L2") == nullptr);
}

TEST_CASE("findLane cache survives in-place lane rewrite", "[perf_cache]") {
    IntersectionInput input;
    input.lanes.push_back(makeLane("A", {Vec2d(0, 0), Vec2d(10, 0)}));
    input.lanes.push_back(makeLane("B", {Vec2d(0, 5), Vec2d(10, 5)}));
    REQUIRE(input.findLane("A") != nullptr);
    REQUIRE(input.findLane("B") != nullptr);

    // 元素数量不变、缓冲区地址不变，只把 id 换位：索引若不校验命中项的 id
    // 就会返回错误 Lane。
    input.lanes[0].id = "B";
    input.lanes[1].id = "A";
    const Lane* found_a = input.findLane("A");
    const Lane* found_b = input.findLane("B");
    REQUIRE(found_a != nullptr);
    REQUIRE(found_b != nullptr);
    CHECK(found_a->geometry.points.front().y() == 5.0);
    CHECK(found_b->geometry.points.front().y() == 0.0);

    // 几何原地改写必须立刻可见（缓存只存指针，不存坐标副本）。
    input.lanes[1].geometry.points.front() = Vec3d(Vec2d(0, -7));
    CHECK(input.findLane("A")->geometry.points.front().y() == -7.0);
}

TEST_CASE("findLane address cache validates string content", "[perf_cache]") {
    IntersectionInput input;
    input.lanes.push_back(makeLane("A", {Vec2d(0, 0), Vec2d(10, 0)}));
    input.lanes.push_back(makeLane("B", {Vec2d(0, 5), Vec2d(10, 5)}));

    // 循环里的局部字符串通常复用同一栈地址而内容不同，直接命中一级地址缓存
    // 的场景。校验必须落到字符串内容上。
    for (int i = 0; i < 8; ++i) {
        const std::string id = (i % 2 == 0) ? "A" : "B";
        const Lane* lane = input.findLane(id);
        REQUIRE(lane != nullptr);
        CHECK(lane->id == id);
    }
    for (int i = 0; i < 4; ++i) {
        const std::string id = "nope";
        CHECK(input.findLane(id) == nullptr);
    }
}

TEST_CASE("entry/exit endpoints follow in-place geometry edits", "[perf_cache]") {
    IntersectionInput input;
    input.lanes.push_back(makeLane("E", {Vec2d(0, 0), Vec2d(10, 0)}));
    const std::pair<Vec2d, Vec2d> before = input.entryPtDir("E");
    CHECK(before.first.x() == 10.0);

    input.lanes[0].geometry.points.back() = Vec3d(Vec2d(12, 0));
    const std::pair<Vec2d, Vec2d> after = input.entryPtDir("E");
    CHECK(after.first.x() == 12.0);
    CHECK(input.exitPtDir("E").first.x() == 0.0);
}

TEST_CASE("boundary safety segment cache matches direct rebuild",
          "[perf_cache]") {
    const Vec2d center(5, 0);
    std::vector<Boundary> set_a;
    set_a.push_back(makeBoundary("b1", Boundary::Type::RoadEdge,
                                 {Vec2d(0, 4), Vec2d(10, 4)}));
    set_a.push_back(makeBoundary("b2", Boundary::Type::RoadEdge,
                                 {Vec2d(0, -4), Vec2d(10, -4)}));
    std::vector<Boundary> set_b;
    set_b.push_back(makeBoundary("b3", Boundary::Type::RoadEdge,
                                 {Vec2d(0, 9), Vec2d(10, 9)}));

    const std::vector<BoundarySafetySegment> ref_a =
        buildBoundarySafetySegments(set_a, center, nullptr, nullptr);
    const std::vector<BoundarySafetySegment> ref_b =
        buildBoundarySafetySegments(set_b, center, nullptr, nullptr);

    // 交替查询两套边界，缓存不得互相覆盖，且必须与直接重建逐项一致。
    for (int i = 0; i < 3; ++i) {
        const std::vector<BoundarySafetySegment>& got_a =
            cachedBoundarySafetySegments(set_a, center, nullptr);
        const std::vector<BoundarySafetySegment>& got_b =
            cachedBoundarySafetySegments(set_b, center, nullptr);
        REQUIRE(got_a.size() == ref_a.size());
        REQUIRE(got_b.size() == ref_b.size());
        for (std::size_t k = 0; k < ref_a.size(); ++k) {
            CHECK(samePoint(got_a[k].a, ref_a[k].a));
            CHECK(samePoint(got_a[k].b, ref_a[k].b));
            CHECK(got_a[k].center_signed == ref_a[k].center_signed);
            CHECK(got_a[k].road_edge == ref_a[k].road_edge);
        }
        for (std::size_t k = 0; k < ref_b.size(); ++k) {
            CHECK(samePoint(got_b[k].a, ref_b[k].a));
            CHECK(got_b[k].center_signed == ref_b[k].center_signed);
        }
    }

    // 坐标改写会改变内容指纹，缓存必须重建而不是复用旧段。
    set_a[0].geometry.points[0] = Vec3d(Vec2d(0, 6));
    const std::vector<BoundarySafetySegment> ref_moved =
        buildBoundarySafetySegments(set_a, center, nullptr, nullptr);
    const std::vector<BoundarySafetySegment>& got_moved =
        cachedBoundarySafetySegments(set_a, center, nullptr);
    REQUIRE(got_moved.size() == ref_moved.size());
    for (std::size_t k = 0; k < ref_moved.size(); ++k)
        CHECK(samePoint(got_moved[k].a, ref_moved[k].a));
}

TEST_CASE("boundary contact survives bounding-box pruning", "[perf_cache]") {
    const Vec2d center(5, 0);
    // 曲线自下向上穿过横向 RoadEdge：剪枝后仍必须判为相交。
    std::vector<Boundary> crossing;
    crossing.push_back(makeBoundary("cross", Boundary::Type::RoadEdge,
                                    {Vec2d(-20, 1), Vec2d(20, 1)}));
    const BezierCurve up = straightCurve(Vec2d(5, -6), Vec2d(5, 6));
    const BoundarySafetyResult hit =
        curveBoundarySafety(up, crossing, center, 128, 0.15);
    CHECK(hit.intersects);

    // 同一条曲线整体位于边界一侧且远离：不得判为相交。
    std::vector<Boundary> apart;
    apart.push_back(makeBoundary("apart", Boundary::Type::RoadEdge,
                                 {Vec2d(-20, 30), Vec2d(20, 30)}));
    const BoundarySafetyResult miss =
        curveBoundarySafety(up, apart, center, 128, 0.15);
    CHECK_FALSE(miss.intersects);

    // 贴着采样段包围盒边缘的接触：包围盒剪枝一旦用了严格小于就会漏判。
    std::vector<Boundary> grazing;
    grazing.push_back(makeBoundary("graze", Boundary::Type::RoadEdge,
                                   {Vec2d(5, -3), Vec2d(9, -3)}));
    const BezierCurve across = straightCurve(Vec2d(7, -8), Vec2d(7, 8));
    const BoundarySafetyResult graze =
        curveBoundarySafety(across, grazing, center, 128, 0.15);
    CHECK(graze.intersects);
}

TEST_CASE("indexed adherence preserves the public predicate at tolerance edges",
          "[perf_cache][adherence][joint]") {
    // 独立原内核作判定基准；包含容差边界、端点豁免、反序、重复点和长折线。
    // 不能用更粗采样或更宽容差换取联合搜索速度。
    const auto check = [&](const std::vector<Vec2d>& a, const std::vector<Vec2d>& b,
                           double endpoint, double tolerance) {
        const auto ai = buildAdherencePolylineIndex(a);
        const auto bi = buildAdherencePolylineIndex(b);
        CHECK(indexedPolylinesHaveForbiddenAdherenceForAudit(ai, bi, endpoint, tolerance) ==
              polylinesHaveForbiddenAdherenceForAudit(a, b, endpoint, tolerance));
    };
    for (double tolerance : {0.0, 1e-4, 0.18}) {
        for (double offset : {0.0, tolerance * 0.999, tolerance, tolerance * 1.001, 1.0}) {
            std::vector<Vec2d> a, b;
            for (int i = 0; i < 65; ++i) {
                a.push_back(Vec2d(i * 0.25, 0));
                b.push_back(Vec2d(i * 0.25 + 0.01, offset));
            }
            check(a, b, 0.15, tolerance);
            std::reverse(b.begin(), b.end());
            check(a, b, 0.15, tolerance);
        }
    }
    check({}, {Vec2d(0, 0), Vec2d(1, 0)}, 0.15, 1e-4);
    check({Vec2d(0, 0), Vec2d(0, 0)}, {Vec2d(0, 0), Vec2d(1, 0)}, 0.15, 1e-4);
    check({Vec2d(0, 0), Vec2d(0.1, 0)}, {Vec2d(0, 0), Vec2d(0.1, 0)}, 0.15, 1e-4);
    std::mt19937 random(3457);
    std::uniform_real_distribution<double> step(-1.0, 1.0);
    for (int trial = 0; trial < 300; ++trial) {
        std::vector<Vec2d> a, b;
        Vec2d p(step(random), step(random));
        for (int i = 0; i < 65; ++i) {
            p += Vec2d(0.3 + step(random), step(random));
            a.push_back(p);
            b.push_back(p + Vec2d(step(random), step(random)) * (trial % 2 ? 1e-4 : 1.0));
        }
        if (trial % 3 == 0) b[20] = b[19];
        if (trial % 5 == 0) std::reverse(b.begin(), b.end());
        for (double tolerance : {1e-4, 0.18}) {
            check(a, b, 0.15, tolerance);
            check(b, a, 0.15, tolerance);
        }
    }
}

TEST_CASE("Self intersection boxes preserve the original tolerance and all sampled pairs",
          "[perf_cache][shape][self_intersection]") {
    // 独立保留原40点双循环；跨尺度、近共线、重复控制点和多段曲线
    // 逐项比较，不能通过包围盒缩小原segmentsIntersect的共线容差。
    const auto original = [](const BezierCurve& curve, double ep) {
        const auto pts = curve.sample(40);
        for (std::size_t i = 0; i + 1 < pts.size(); ++i)
            for (std::size_t j = i + 2; j + 1 < pts.size(); ++j) {
                if (i == 0 && j + 1 == pts.size() - 1) continue;
                Vec2d hit;
                if (segmentsIntersect(pts[i], pts[i + 1], pts[j], pts[j + 1], &hit) &&
                    std::min((hit - pts.front()).norm(), (hit - pts.back()).norm()) > ep)
                    return true;
            }
        return false;
    };
    std::mt19937 rng(92671);
    std::uniform_real_distribution<double> coordinate(-10.0, 10.0);
    for (double scale : {1e-10, 1e-6, 1.0, 1e6})
        for (int trial = 0; trial < 160; ++trial) {
            BezierCurve curve;
            for (int n = 0; n < 1 + trial % 3; ++n) {
                BezierSegment segment;
                for (auto& point : segment.ctrl)
                    point = scale * Vec2d(coordinate(rng), coordinate(rng));
                if (trial % 5 == 0)
                    for (auto& point : segment.ctrl) point.y() *= 1e-10;
                if (trial % 7 == 0) segment.ctrl[2] = segment.ctrl[1];
                if (!curve.empty()) segment.ctrl[0] = curve.segs.back().ctrl[3];
                curve.segs.push_back(segment);
            }
            for (double ep : {0.0, 0.15, 1.0}) {
                INFO("scale=" << scale << " trial=" << trial << " endpoint=" << ep);
                CHECK(curveSelfIntersectsBusiness(curve, ep) == original(curve, ep));
            }
        }
}
