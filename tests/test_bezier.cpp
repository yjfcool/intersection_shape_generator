#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "curve/bezier.h"
#include "curve/curve_utils.h"
#include "utils.h"

#include "io/iodata_shapefile.h"
#include "utils/shapefile.hpp"

using Catch::Matchers::WithinAbs;

using namespace isg;

// ──────────────────────────────────────────────────────────────
TEST_CASE("BezierSegment evaluate endpoints", "[bezier]") {
    BezierSegment s;
    s.ctrl[0] = Vec2d(0,0);
    s.ctrl[1] = Vec2d(1,0);
    s.ctrl[2] = Vec2d(2,1);
    s.ctrl[3] = Vec2d(3,1);

    auto p0 = s.evaluate(0.0);
    auto p1 = s.evaluate(1.0);
    REQUIRE_THAT(p0[0], WithinAbs(0.0, 1e-9));
    REQUIRE_THAT(p0[1], WithinAbs(0.0, 1e-9));
    REQUIRE_THAT(p1[0], WithinAbs(3.0, 1e-9));
    REQUIRE_THAT(p1[1], WithinAbs(1.0, 1e-9));
}

TEST_CASE("BezierSegment tangent at endpoints", "[bezier]") {
    BezierSegment s;
    s.ctrl[0] = Vec2d(0,0);
    s.ctrl[1] = Vec2d(1,0);  // tangent at P0 ∝ (1,0)
    s.ctrl[2] = Vec2d(2,1);
    s.ctrl[3] = Vec2d(3,1);

    auto t0 = s.tangent(0.0);
    REQUIRE_THAT(t0.normalized()[0], WithinAbs(1.0, 1e-6));
    REQUIRE_THAT(t0.normalized()[1], WithinAbs(0.0, 1e-6));
}

TEST_CASE("BezierSegment de Casteljau split preserves endpoints", "[bezier]") {
    BezierSegment s;
    s.ctrl[0] = Vec2d(0,0);
    s.ctrl[1] = Vec2d(1,2);
    s.ctrl[2] = Vec2d(3,2);
    s.ctrl[3] = Vec2d(4,0);

    std::pair<BezierSegment,BezierSegment> _sp = s.splitAt(0.5);
    BezierSegment L = _sp.first, R = _sp.second;
    // Split point is shared
    REQUIRE_THAT((L.ctrl[3] - R.ctrl[0]).norm(), WithinAbs(0.0, 1e-9));
    // Original endpoints preserved
    REQUIRE_THAT((L.ctrl[0] - s.ctrl[0]).norm(), WithinAbs(0.0, 1e-9));
    REQUIRE_THAT((R.ctrl[3] - s.ctrl[3]).norm(), WithinAbs(0.0, 1e-9));
}

TEST_CASE("makeCubicG1 endpoint positions and tangents", "[bezier]") {
    Vec2d p0(0,0), t0(1,0), p1(5,0), t1(1,0);
    auto seg = makeCubicG1(p0, t0, p1, t1);

    REQUIRE_THAT((seg.ctrl[0]-p0).norm(), WithinAbs(0.0, 1e-9));
    REQUIRE_THAT((seg.ctrl[3]-p1).norm(), WithinAbs(0.0, 1e-9));

    // ctrl[1] must lie along t0 from p0
    Vec2d dir1 = (seg.ctrl[1]-p0).normalized();
    REQUIRE_THAT(dir1[0], WithinAbs(1.0, 1e-6));
    REQUIRE_THAT(dir1[1], WithinAbs(0.0, 1e-6));

    // ctrl[2] must lie along -t1 from p1
    Vec2d dir2 = (p1 - seg.ctrl[2]).normalized();
    REQUIRE_THAT(dir2[0], WithinAbs(1.0, 1e-6));
    REQUIRE_THAT(dir2[1], WithinAbs(0.0, 1e-6));
}

TEST_CASE("ordinary single cubic controls stay on directional axes and inside turn intersection",
          "[bezier][constraints]") {
    Vec2d p0(0, 0), p1(10, 10);
    Vec2d t0(1, 0), t1(0, 1);
    BezierCurve c;
    c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.9));
    c.segs.front().ctrl[1] += Vec2d(2.0, 1.0);
    c.segs.front().ctrl[2] += Vec2d(-1.0, 2.0);

    REQUIRE_FALSE(ordinarySingleCubicControlsValid(c, p0, t0, p1, t1));
    constrainOrdinarySingleCubicControls(c, p0, t0, p1, t1);

    CHECK(ordinarySingleCubicControlsValid(c, p0, t0, p1, t1));
    CHECK_THAT(c.segs.front().ctrl[1].x(), WithinAbs(10.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[1].y(), WithinAbs(0.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[2].x(), WithinAbs(10.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[2].y(), WithinAbs(0.0, 1e-6));
}

TEST_CASE("ordinary straight single cubic clamps lateral and oversized handles",
          "[bezier][constraints]") {
    Vec2d p0(0, 0), p1(8, 0), t0(1, 0), t1(1, 0);
    BezierCurve c;
    c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.5));
    c.segs.front().ctrl[1] = Vec2d(20, 4);
    c.segs.front().ctrl[2] = Vec2d(-5, -3);

    constrainOrdinarySingleCubicControls(c, p0, t0, p1, t1);
    CHECK(ordinarySingleCubicControlsValid(c, p0, t0, p1, t1));
    // 纯直行(a=b=1)没有前向方向交点，单侧上界各自等于整条弦；两侧同时吃满弦长
    // 会得到 P1=(8,0)、P2=(0,0)，即控制多边形沿弦完全倒序的 Z 形。弦方向联合预算
    // 因此把两侧在最小把手之上等比缩到 λ+μ = |chord| = 8，即各 4.0，且保持原有的
    // 两侧等长比例（拱顶位置不变）。
    CHECK_THAT(c.segs.front().ctrl[1].x(), WithinAbs(4.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[1].y(), WithinAbs(0.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[2].x(), WithinAbs(4.0, 1e-6));
    CHECK_THAT(c.segs.front().ctrl[2].y(), WithinAbs(0.0, 1e-6));
    CHECK(cubicControlPolygonMonotone(c.segs.front()));
    CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.0, 1e-12));
}

TEST_CASE("declared skew straight uses chord budget while turns keep their intersection cap",
          "[bezier][constraints][skew_straight]") {
    // 端点弦偏离进入方向，交点距入口仅约6m；这不是直行把手的业务上限。
    // 左右转仍须留在方向三角形中，不能随本次直行修复一起放宽。
    const Vec2d p0(0, 0), p1(76, 24), t0(1, 0), t1(1, 0.35);
    const auto straight = ordinarySingleCubicHandleBounds(
        p0, t0, p1, t1, true, ConnTurnType::Straight);
    const auto turn = ordinarySingleCubicHandleBounds(
        p0, t0, p1, t1, true, ConnTurnType::TurnLeft);
    REQUIRE(turn.has_direction_intersection);
    CHECK(turn.start_max < 0.1 * (p1 - p0).norm());
    CHECK_FALSE(straight.has_direction_intersection);
    CHECK_THAT(straight.start_max, WithinAbs((p1 - p0).norm(), 1e-9));
    BezierCurve curve;
    curve.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.4));
    CHECK(ordinarySingleCubicControlsValid(
        curve, p0, t0, p1, t1, 1e-5, true, ConnTurnType::Straight));
    CHECK_FALSE(ordinarySingleCubicControlsValid(
        curve, p0, t0, p1, t1, 1e-5, true, ConnTurnType::TurnLeft));
    curve.segs.front().ctrl[1] += Vec2d(0, 0.5);
    CHECK_FALSE(ordinarySingleCubicControlsValid(
        curve, p0, t0, p1, t1, 1e-5, true, ConnTurnType::Straight));
    constrainOrdinarySingleCubicControls(
        curve, p0, t0, p1, t1, true, ConnTurnType::Straight);
    CHECK(ordinarySingleCubicControlsValid(
        curve, p0, t0, p1, t1, 1e-5, true, ConnTurnType::Straight));
    CHECK(cubicControlPolygonMonotone(curve.segs.front()));
    // 弦预算仍禁止两侧同时吃满弦长的控制多边形倒序。
    curve.segs.front().ctrl[1] = p0 + straight.start_max * straight.start_dir;
    curve.segs.front().ctrl[2] = p1 - straight.end_max * straight.end_dir;
    CHECK_FALSE(ordinarySingleCubicControlsValid(
        curve, p0, t0, p1, t1, 1e-5, true, ConnTurnType::Straight));
}

TEST_CASE("chord projection budget rejects folded control polygons",
          "[bezier][constraints]") {
    // 近直行几何：makeCubicG1 的两个把手都等于 alpha*|chord|，因此预算
    // alpha*(a+b) <= 1+slack 在 a=b=1 时给出临界 alpha = (1+0.05)/2 = 0.525。
    const Vec2d p0(0, 0), p1(50, 0), t0(1, 0), t1(1, 0);

    SECTION("monotone below the critical alpha") {
        BezierCurve c;
        c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.45));
        CHECK(cubicControlPolygonMonotone(c.segs.front()));
        CHECK(ordinarySingleCubicControlsValid(c, p0, t0, p1, t1));
        CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.0, 1e-12));
    }

    SECTION("marginal overshoot inside the 5% slack still passes") {
        // 与 100000443 的连接 5 同量级（越界弦长的 2.4%）：形态与单调无异，
        // 零容差会连带改变候选集，因此预算带 kChordProjectionBudgetSlack 松量。
        BezierCurve c;
        c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.512));
        CHECK(cubicControlPolygonMonotone(c.segs.front()));
        CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.0, 1e-12));
    }

    SECTION("genuine Z/L fold is rejected and its magnitude reported") {
        // 与 100000385-u 的直行 55 同形态（两把手各占弦长 0.8，越界 55.5%）。
        BezierCurve c;
        c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.80));
        CHECK_FALSE(cubicControlPolygonMonotone(c.segs.front()));
        CHECK_FALSE(ordinarySingleCubicControlsValid(c, p0, t0, p1, t1));
        // used = 0.8*50 + 0.8*50 = 80，allowed = 50*1.05 = 52.5，
        // 超支比例 = (80 - 52.5)/50 = 0.55。
        CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.55, 1e-9));
        // 控制多边形沿弦倒序：proj(P1) = 40 > proj(P2) = 10。
        CHECK(c.segs.front().ctrl[1].x() > c.segs.front().ctrl[2].x());
    }

    SECTION("asymmetric handles may exceed the direction intersection and stay monotone") {
        // 弦向联合预算比逐侧上界更宽松也更准确：一侧把手越过方向交点、另一侧
        // 相应缩短仍然单调，物理避让需要的轴向延长因此不被误杀。
        BezierCurve c;
        c.segs.push_back(makeCubicG1(p0, t0, p1, t1, 0.5));
        c.segs.front().ctrl[1] = Vec2d(10.0, 0.0);
        c.segs.front().ctrl[2] = Vec2d(10.0, 0.0);  // 尾把手 40 = 0.8*chord
        CHECK(cubicControlPolygonMonotone(c.segs.front()));
        CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.0, 1e-12));
    }

    SECTION("overshoot is the worst segment of a multi-segment curve") {
        BezierCurve c;
        c.segs.push_back(makeCubicG1(p0, t0, Vec2d(25, 0), t1, 0.45));
        c.segs.push_back(makeCubicG1(Vec2d(25, 0), t0, p1, t1, 0.80));
        CHECK_THAT(curveChordBudgetOvershoot(c), WithinAbs(0.55, 1e-9));
    }
}

TEST_CASE("BezierCurve G1 at join points", "[bezier]") {
    std::vector<Vec2d> pts = {Vec2d(0,0), Vec2d(3,2), Vec2d(6,0)};
    std::vector<Vec2d> tans = {Vec2d(1,0), Vec2d(1,0.5), Vec2d(1,0)};
    for (auto& t : tans) t.normalize();

    BezierCurve c = makeCurveFromKnots(pts, tans);
    REQUIRE(c.segs.size() == 2);

    // Join point: P3 of seg[0] == P0 of seg[1]
    REQUIRE_THAT((c.segs[0].ctrl[3]-c.segs[1].ctrl[0]).norm(),
                 WithinAbs(0.0, 1e-9));

    // G1 at join: tangent direction is continuous
    Vec2d t_end_s0 = (c.segs[0].ctrl[3]-c.segs[0].ctrl[2]).normalized();
    Vec2d t_beg_s1 = (c.segs[1].ctrl[1]-c.segs[1].ctrl[0]).normalized();
    REQUIRE_THAT(cross2d(t_end_s0, t_beg_s1), WithinAbs(0.0, 1e-4));
}

TEST_CASE("BezierCurve arcLength is positive", "[bezier]") {
    std::vector<Vec2d> pts = {Vec2d(0,0), Vec2d(5,0)};
    std::vector<Vec2d> tans = {Vec2d(1,0), Vec2d(1,0)};
    auto c = makeCurveFromKnots(pts, tans);

    std::cout << toWKT(genVectorline({pts[0][0],pts[0][1],0}, {tans[0][0],tans[0][1],0}, 1.0), "in") << std::endl;
    std::cout << toWKT(genVectorline({pts[1][0],pts[1][1],0}, {tans[1][0],tans[1][1],0}, 1.0), "out") << std::endl;
    std::cout << toWKT(toArray(c.sample(50)), "c") << std::endl;

    double len = c.arcLength();
    REQUIRE(len > 4.5);
    REQUIRE(len < 5.5);
}

TEST_CASE("Arc sampling memo preserves results after edits and eviction", "[bezier][sampling_cache]") {
    // 独立保留原算法作对照：缓存不得改变任何采样点、末点或跨段累计顺序。
    const auto reference = [](const BezierCurve& curve, int n) {
        double length = 0.0;
        for (const auto& segment : curve.segs) length += segment.arcLength();
        const double step = length / (n - 1);
        double accumulated = 0.0, target = step;
        std::vector<Vec2d> points{curve.startPt()};
        for (const auto& segment : curve.segs) {
            Vec2d previous = segment.ctrl[0];
            for (int i = 1; i <= 50; ++i) {
                const Vec2d current = segment.evaluate(i * (1.0 / 50));
                const double distance = (current - previous).norm();
                while (accumulated + distance >= target && (int)points.size() < n - 1) {
                    const double f = (target - accumulated) / (distance + 1e-12);
                    points.push_back(previous + f * (current - previous));
                    target += step;
                }
                accumulated += distance;
                previous = current;
            }
        }
        while ((int)points.size() >= n) points.pop_back();
        points.push_back(curve.endPt());
        return points;
    };
    BezierCurve curve;
    curve.segs.push_back(makeCubicG1(Vec2d(0, 0), Vec2d(1, 0),
                                   Vec2d(12, 9), Vec2d(0, 1), 0.35));
    curve.segs.push_back(makeCubicG1(Vec2d(12, 9), Vec2d(0, 1),
                                   Vec2d(8, 20), Vec2d(-1, 0), 0.28));
    const auto verify = [&](const BezierCurve& candidate) {
        double length = 0.0;
        for (const auto& segment : candidate.segs) length += segment.arcLength();
        CHECK(candidate.arcLength() == length);
        for (int count : {3, 32, 128, 256}) {
            const auto actual = candidate.sampleByArcLength(count);
            const auto expected = reference(candidate, count);
            REQUIRE(actual.size() == expected.size());
            bool equal = true;
            for (std::size_t i = 0; i < actual.size(); ++i)
                equal = equal && actual[i].x() == expected[i].x() &&
                                 actual[i].y() == expected[i].y();
            CHECK(equal);
        }
    };
    verify(curve);
    curve.segs[0].ctrl[1].y() += 1e-10;  // 不能用小数截断键返回修改前的采样。
    verify(curve);
    const BezierCurve copy = curve;
    for (int i = 0; i < 600; ++i) {
        BezierCurve other = curve;
        other.segs[0].ctrl[1].x() += i * 0.0123;
        (void)other.sampleByArcLength(32);
    }
    verify(copy);  // 覆盖直接映射槽位碰撞及淘汰后的重建。
    curve.segs.pop_back();
    verify(curve);
}

TEST_CASE("curveToParams / curveFromParams round-trip", "[bezier]") {
    std::vector<Vec2d> pts = {Vec2d(0,0), Vec2d(4,3), Vec2d(8,0)};
    std::vector<Vec2d> tans = {Vec2d(1,0), Vec2d(1,0), Vec2d(1,0)};
    auto c = makeCurveFromKnots(pts, tans);

    VecXd params = curveToParams(c);
    BezierCurve c2 = curveFromParams(params, c);

    // Endpoints must be preserved
    REQUIRE_THAT((c.startPt()-c2.startPt()).norm(), WithinAbs(0.0, 1e-9));
    REQUIRE_THAT((c.endPt()  -c2.endPt()  ).norm(), WithinAbs(0.0, 1e-9));
}

TEST_CASE("localCurvature of straight line is zero", "[curve_utils]") {
    double k = localCurvature(Vec2d(0,0), Vec2d(1,0), Vec2d(2,0));
    REQUIRE_THAT(k, WithinAbs(0.0, 1e-6));
}

TEST_CASE("localCurvature of unit circle arc", "[curve_utils]") {
    // Three points on unit circle, angle step 30°
    double a = 0, b = M_PI/6, c_ = M_PI/3;
    Vec2d pa(std::cos(a),std::sin(a));
    Vec2d pb(std::cos(b),std::sin(b));
    Vec2d pc(std::cos(c_),std::sin(c_));
    double k = localCurvature(pa, pb, pc);
    REQUIRE_THAT(k, WithinAbs(1.0, 0.05));  // curvature of unit circle = 1
}

TEST_CASE("segmentsIntersect basic", "[curve_utils]") {
    Vec2d a(0,0), b(2,0), c(1,-1), d(1,1);
    Vec2d out;
    REQUIRE(segmentsIntersect(a,b,c,d,&out));
    REQUIRE_THAT(out[0], WithinAbs(1.0, 1e-6));
    REQUIRE_THAT(out[1], WithinAbs(0.0, 1e-6));
}

TEST_CASE("segmentsIntersect parallel lines do not intersect", "[curve_utils]") {
    Vec2d a(0,0), b(2,0), c(0,1), d(2,1);
    REQUIRE_FALSE(segmentsIntersect(a,b,c,d));
}

TEST_CASE("shallow turn arc floor does not force a straight connection to bulge",
          "[curve_utils][straight_family]") {
    // 14°的理想圆弧本身仅增加约0.25%长度；旧1.005地板连它都拒绝。
    // 同时锁住90°原有门槛，避免修复近直行时放松普通转弯形态。
    const double shallow = 14.0 * M_PI / 180.0;
    const double circle_ratio = shallow / (2.0 * std::sin(0.5 * shallow));
    CHECK(ordinaryTurnArcChordFloor(shallow, 100.0) < circle_ratio);
    CHECK(ordinaryTurnArcChordFloor(shallow, 100.0) < 1.002);
    CHECK(ordinaryTurnArcChordRestoreFloor(shallow, 100.0) < 1.002);
    CHECK(ordinaryTurnArcChordFloor(0.0, 100.0) == 1.0);
    CHECK_THAT(ordinaryTurnArcChordFloor(M_PI / 2.0, 100.0),
               WithinAbs(1.06, 1e-12));
    CHECK(ordinaryTurnArcChordRestoreFloor(M_PI / 2.0, 100.0) > 1.07);
}

TEST_CASE("ordinary single cubic floor follows asymmetric direction geometry",
          "[curve_utils][ordinary_single_necessity]") {
    // 方向交点距两端分别4m/50m；90度切向并不意味着能在此端点上拟合圆弧。
    const auto make = [](double a, double b) {
        BezierCurve curve;
        BezierSegment segment;
        segment.ctrl = {{Vec2d(-a, 0), Vec2d(-a / 3.0, 0),
                         Vec2d(0, -b / 3.0), Vec2d(0, -b)}};
        curve.segs.push_back(segment);
        return curve;
    };
    const auto balanced = make(30, 30);
    CHECK_THAT(ordinaryCurveArcChordFloor(balanced, balanced.endPt().norm() * std::sqrt(2.0)),
               WithinAbs(1.06, 1e-12));
    const auto skewed = make(4, 50);
    const double chord = (skewed.endPt() - skewed.startPt()).norm();
    const double floor = ordinaryCurveArcChordFloor(skewed, chord);
    CHECK(floor > 1.0);
    CHECK(floor < ordinaryTurnArcChordFloor(M_PI / 2.0, chord));
    CHECK(skewed.arcLength() / chord >= floor);
    auto transformed = skewed;
    for (auto& segment : transformed.segs)
        for (auto& point : segment.ctrl)
            point = Vec2d(-point.y(), point.x()) + Vec2d(100, -60);
    CHECK_THAT(ordinaryCurveArcChordFloor(transformed, chord), WithinAbs(floor, 1e-12));
}
