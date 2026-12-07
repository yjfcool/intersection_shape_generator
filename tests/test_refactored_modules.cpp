#include <catch2/catch_test_macros.hpp>

#include <algorithm>

#include "constraints/constraint_evaluator.h"
#include "constraints/lane_mouth_constraint.h"
#include "generation/ordered_fan_initializer.h"
#include "generation/road_edge_bend_candidates.h"
#include "constraints/boundary_safety.h"
#include "constraints/fence_check.h"
#include "constraints/shape_constraint.h"
#include "constraints/uturn_envelope_constraint.h"
#include "curve/bezier.h"
#include "geometry/predicates.h"
#include "curve/curve_utils.h"
#include "utils.h"
#include "domain/scene_view.h"
#include "io/iodata_json.h"
#include "initialization/fixed_shape_initializer.h"
#include "initialization/ordinary_curve_initializer.h"
#include "initialization/uturn_curve_initializer.h"
#include "initialization/avoidance_candidate_generator.h"
#include "generation/candidate_selector.h"
#include "generation/bounded_uturn_candidate_search.h"
#include "generation/curve_sampling.h"
#include "generation/segmented_uturn_candidate_search.h"
#include "generation/uturn_multi_constraint_search.h"
#include "generation/uturn_shape.h"
#include "generation/curve_post_processor.h"
#include "initialization/curve_initializer_registry.h"
#include "preprocessing/uturn_family_builder.h"
#include "preprocessing/crosswalk_clearance_calculator.h"
#include "toolkits/toolkits.h"
#include "ordering/generation_planner.h"
#include "optimizer/sdf_field.h"
#include "optimizer/lbfgs_solver.h"
#include "generation/curve_optimizer.h"
#include "generation/optimization_result_processor.h"
#include "generation/physical_repair_coordinator.h"
#include "generation/final_curve_auditor.h"
#include "generation/repair_budget.h"
#include "generation/repair_impact_closure.h"
#include "generation/atomic_curve_patch.h"
#include "generation/final_pair_auditor.h"
#include "generation/straight_family_template.h"
#include "generation/joint_candidate_search.h"
#include "generation/reference_channel.h"
#include "generation/ordinary_lead_candidate.h"

namespace {

isg::Lane lane(const std::string& id, const isg::Vec3d& a, const isg::Vec3d& b) {
    isg::Lane result;
    result.id = id;
    result.geometry.points.push_back(a);
    result.geometry.points.push_back(b);
    return result;
}

isg::BezierCurve cubic(const isg::Vec2d& p0, const isg::Vec2d& p1,
                       const isg::Vec2d& p2, const isg::Vec2d& p3) {
    isg::BezierCurve curve;
    isg::BezierSegment segment;
    segment.ctrl = {{p0, p1, p2, p3}};
    curve.segs.push_back(segment);
    return curve;
}

}  // namespace

TEST_CASE("InputNormalizer fills group references without mutating source") {
    isg::IntersectionInput source;
    source.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    source.lanes.push_back(lane("exit", isg::Vec3d(0, 10), isg::Vec3d(0, 20)));
    isg::LaneGroup entry;
    entry.id = "g-entry";
    entry.role = isg::GroupRole::Entry;
    entry.lanes.push_back("entry");
    isg::LaneGroup exit;
    exit.id = "g-exit";
    exit.role = isg::GroupRole::Exit;
    exit.lanes.push_back("exit");
    source.lane_groups.push_back(entry);
    source.lane_groups.push_back(exit);
    isg::Connectivity connection;
    connection.id = "c";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    source.connectivities.push_back(connection);

    const isg::IntersectionInput normalized = isg::InputNormalizer(source);
    REQUIRE(source.connectivities.front().enterGroupId.empty());
    REQUIRE(normalized.connectivities.front().enterGroupId == "g-entry");
    REQUIRE(normalized.connectivities.front().exitGroupId == "g-exit");
}

TEST_CASE("ConnectivityDirectionNormalizer reuses the indexed group direction") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("E1", isg::Vec3d(-10, 1), isg::Vec3d(0, 1)));
    // E2 与组方向只差 5.7°：同一进出口内的车道抖动，必须被统一到 +x。
    input.lanes.push_back(lane("E2", isg::Vec3d(-10, -1), isg::Vec3d(0, 0)));
    // E3 偏 90°：塞进同一 groupId 的另一条臂，跨臂保护必须原样保留它的端点切向。
    input.lanes.push_back(lane("E3", isg::Vec3d(0, -10), isg::Vec3d(0, -2)));
    input.lanes.push_back(lane("X", isg::Vec3d(10, 1), isg::Vec3d(20, 1)));
    isg::LaneGroup group;
    group.id = "entry";
    group.role = isg::GroupRole::Entry;
    group.lanes = {"E1", "E2", "E3"};
    input.lane_groups.push_back(group);
    isg::Connectivity straight;
    straight.id = "straight";
    straight.entry_lane_id = "E1";
    straight.exit_lane_id = "X";
    straight.turn_type = isg::ConnTurnType::Straight;
    input.connectivities.push_back(straight);

    const isg::Vec3d endpoint = input.lanes[1].geometry.points.back();
    const isg::Vec2d cross_arm_dir =
        input.entryPtDir("E3").second.normalized();
    isg::ConnectivityDirectionNormalizer(
        input, isg::ConnectivityDirectionConfig());

    REQUIRE(input.lanes[1].geometry.points.back().xy().isApprox(endpoint.xy()));
    REQUIRE(input.lanes[1].geometry.points.back().z() == endpoint.z());
    REQUIRE(input.entryPtDir("E2").second.normalized().dot(isg::Vec2d(1, 0)) > 0.99);
    REQUIRE(input.entryPtDir("E3").second.normalized().dot(cross_arm_dir) > 0.99);
}

TEST_CASE("FixedShapeInitializer preserves non-degenerate polyline segments") {
    isg::Connectivity connection;
    connection.geometry.points = {
        isg::Vec3d(0, 0, 4), isg::Vec3d(3, 0, 5),
        isg::Vec3d(3, 0, 6), isg::Vec3d(3, 4, 7)};

    const isg::FixedShapeInitializer initializer;
    REQUIRE(initializer.hasGeometry(connection));
    const isg::BezierCurve curve = initializer.build(connection);
    REQUIRE(curve.numSegments() == 2);
    REQUIRE(curve.segs.front().ctrl[0].isApprox(isg::Vec2d(0, 0)));
    REQUIRE(curve.segs.front().ctrl[3].isApprox(isg::Vec2d(3, 0)));
    REQUIRE(curve.segs.back().ctrl[0].isApprox(isg::Vec2d(3, 0)));
    REQUIRE(curve.segs.back().ctrl[3].isApprox(isg::Vec2d(3, 4)));
}

TEST_CASE("OrdinaryCurveInitializer keeps alpha order and tangent fallbacks") {
    const isg::OrdinaryCurveInitializer initializer;
    const std::vector<double> alphas = {0.50, 0.30, 0.12};
    const std::vector<isg::BezierCurve> candidates = initializer.buildAlphaCandidates(
        isg::Vec2d(0, 0), isg::Vec2d(0, 0),
        isg::Vec2d(10, 0), isg::Vec2d(0, 0), alphas);
    REQUIRE(candidates.size() == alphas.size());
    for (size_t i = 0; i < candidates.size(); ++i) {
        REQUIRE(candidates[i].numSegments() == 1);
        REQUIRE(candidates[i].segs.front().ctrl[0].isApprox(isg::Vec2d(0, 0)));
        REQUIRE(candidates[i].segs.front().ctrl[3].isApprox(isg::Vec2d(10, 0)));
    }
    REQUIRE(candidates[0].segs.front().ctrl[1].x() >
            candidates[1].segs.front().ctrl[1].x());
    REQUIRE(candidates[1].segs.front().ctrl[1].x() >
            candidates[2].segs.front().ctrl[1].x());
}

TEST_CASE("OrdinaryCurveInitializer uses quadratic elevation for ordinary turns") {
    const isg::OrdinaryCurveInitializer initializer;
    const isg::BezierCurve turn = initializer.buildPreferredSingleCubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(10, 10), isg::Vec2d(0, 1));
    REQUIRE(turn.numSegments() == 1);
    CHECK(turn.segs.front().ctrl[1].isApprox(
        isg::Vec2d(20.0 / 3.0, 0.0), 1e-9));
    CHECK(turn.segs.front().ctrl[2].isApprox(
        isg::Vec2d(10.0, 10.0 / 3.0), 1e-9));

    const isg::BezierCurve straight = initializer.buildPreferredSingleCubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(12, 0), isg::Vec2d(1, 0));
    REQUIRE(straight.numSegments() == 1);
    CHECK(straight.segs.front().ctrl[1].isApprox(isg::Vec2d(6, 0), 1e-9));
    CHECK(straight.segs.front().ctrl[2].isApprox(isg::Vec2d(6, 0), 1e-9));
    CHECK(straight.segs.front().ctrl[1].isApprox(
        straight.segs.front().ctrl[2], 1e-12));
    CHECK(std::abs(straight.arcLength() - 12.0) < 1e-8);

    const isg::BezierCurve skewed_straight =
        initializer.buildPreferredSingleCubic(
            isg::Vec2d(0, 0), isg::Vec2d(1, 0.1),
            isg::Vec2d(12, 0), isg::Vec2d(1, -0.1));
    REQUIRE(skewed_straight.numSegments() == 1);
    CHECK((skewed_straight.segs.front().ctrl[1] -
           skewed_straight.segs.front().ctrl[0]).norm() ==
          (skewed_straight.segs.front().ctrl[3] -
           skewed_straight.segs.front().ctrl[2]).norm());
    CHECK_FALSE(skewed_straight.segs.front().ctrl[1].isApprox(
        skewed_straight.segs.front().ctrl[2], 1e-9));
    CHECK(isg::ordinarySingleCubicControlsValid(
        skewed_straight, isg::Vec2d(0, 0), isg::Vec2d(1, 0.1),
        isg::Vec2d(12, 0), isg::Vec2d(1, -0.1), 1e-6, true));
}

TEST_CASE("Ordinary turn reference stays continuous across the arc-chord fallback threshold",
          "[ordinary_family][initializer_continuity]") {
    // 复现同入口相邻退出点跨过 1.35 的情况；镜像、缩放后仍应连续，
    // 同时保留切向轴、控制域与无自交，不能用放宽上限掩盖把手跳变。
    const isg::OrdinaryCurveInitializer initializer;
    for (double scale : {0.5, 1.0, 2.0}) {
        for (double mirror : {-1.0, 1.0}) {
            const auto transform = [&](const isg::Vec2d& p) {
                return isg::Vec2d(p.x() * scale, p.y() * scale * mirror);
            };
            const isg::Vec2d p0 = transform(isg::Vec2d(-14.41674649, -53.14965078));
            const isg::Vec2d a = transform(isg::Vec2d(-27.26401688, 10.57295568));
            const isg::Vec2d b = transform(isg::Vec2d(-26.01053678, 13.75720750));
            const isg::Vec2d t0 = transform(isg::Vec2d(12.64092708, 19.90652574)).normalized();
            const isg::Vec2d t1 = transform(isg::Vec2d(-35.78344540, 0.42563788)).normalized();
            const auto elevatedRatio = [&](double t) {
                const isg::Vec2d p1 = a + t * (b - a);
                const auto bounds = isg::ordinarySingleCubicHandleBounds(p0, t0, p1, t1, true);
                const auto elevated = cubic(p0,
                    p0 + t0 * (2.0 / 3.0) * bounds.direction_intersection_start,
                    p1 - t1 * (2.0 / 3.0) * bounds.direction_intersection_end, p1);
                return elevated.arcLength() / (p1 - p0).norm();
            };
            REQUIRE(elevatedRatio(0.0) > 1.35);
            REQUIRE(elevatedRatio(1.0) < 1.35);
            REQUIRE(elevatedRatio(20.0) < 1.25);
            // 没有族信息的单条初始化仍保留原升阶起点；只有显式选择连续
            // 参照才收敛到共同有界弧，避免全局扰动其它避让搜索。
            const auto standalone = initializer.buildPreferredSingleCubic(p0, t0, b, t1);
            const auto coherent = initializer.buildPreferredSingleCubic(
                p0, t0, b, t1, isg::ConnTurnType::Unknown, true);
            REQUIRE(standalone.numSegments() == 1);
            REQUIRE(coherent.numSegments() == 1);
            CHECK((standalone.segs.front().ctrl[1] - p0).norm() / (b - p0).norm() > 0.70);
            CHECK((coherent.segs.front().ctrl[1] - p0).norm() / (b - p0).norm() < 0.41);
            double lo = 0.0, hi = 1.0;
            for (int i = 0; i < 30; ++i) {
                const double mid = (lo + hi) * 0.5;
                if (elevatedRatio(mid) > 1.35) lo = mid;
                else hi = mid;
            }
            isg::BezierCurve previous;
            // 除临界点两侧，还将退出点沿同方向扫过整个1.25～1.35过渡区，
            // 防止将把手突变挪到混合区内或另一个端点。
            std::vector<double> stations;
            for (int i = 0; i <= 400; ++i) stations.push_back(i / 20.0);
            stations.push_back(lo - 1e-5);
            stations.push_back(hi + 1e-5);
            std::sort(stations.begin(), stations.end());
            for (double t : stations) {
                const isg::Vec2d p1 = a + t * (b - a);
                const auto curve = initializer.buildPreferredSingleCubic(
                    p0, t0, p1, t1, isg::ConnTurnType::Unknown, true);
                REQUIRE(curve.numSegments() == 1);
                CHECK(isg::ordinarySingleCubicControlsValid(curve, p0, t0, p1, t1, 1e-6, true));
                CHECK_FALSE(isg::curveSelfIntersectsBusiness(curve, 0.15));
                CHECK(curve.arcLength() / (p1 - p0).norm() < 1.35);
                CHECK(curve.startTan().normalized().dot(t0) > 0.999999);
                CHECK(curve.endTan().normalized().dot(t1) > 0.999999);
                if (!previous.empty()) {
                    for (int k = 1; k <= 2; ++k)
                        CHECK((curve.segs.front().ctrl[k] - previous.segs.front().ctrl[k]).norm() < 0.5 * scale);
                }
                previous = curve;
            }
        }
    }
}

TEST_CASE("UTurnCurveInitializer builds aligned and segmented shapes") {
    const isg::UTurnCurveInitializer initializer;
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d p1(4, 0);
    const isg::Vec2d t0(0, 1);
    const isg::Vec2d t1(0, -1);

    const isg::BezierCurve aligned = initializer.buildAligned(
        p0, t0, p1, t1, isg::Vec2d(1, 0), 0.25, 1.0, 2.0, 2.0);
    REQUIRE(aligned.numSegments() == 1);
    REQUIRE(aligned.segs.front().ctrl[0].isApprox(p0));
    REQUIRE(aligned.segs.front().ctrl[3].isApprox(p1));

    const isg::BezierCurve segmented = initializer.buildSegmented(
        p0, t0, p1, t1, 2.0, 2.0);
    REQUIRE(segmented.numSegments() == 3);
    REQUIRE(segmented.segs.front().ctrl[0].isApprox(p0));
    REQUIRE(segmented.segs.back().ctrl[3].isApprox(p1));
    REQUIRE(segmented.segs.front().ctrl[3].y() > p0.y());
    REQUIRE(segmented.segs.back().ctrl[0].y() > p1.y());
}

TEST_CASE("UTurnCurveInitializer keeps a narrow U-turn shape usable after minimum leads") {
    // 0.24m 横向间隙的极窄调头：首尾必须先拉满 2m 直段，中弧只能在这条
    // 0.24m 走廊里完成反向。此时"圆整"不是硬门禁——候选搜索的圆整判定
    // 只在 chord_len >= 1.0 时启用(segmented_uturn_candidate_search.cpp)，
    // 因为 segmentedUTurnMiddleArcLooksRound 的凸出量下限含 0.25m 绝对项，
    // 而中弧凸出量是 0.75 * arc_alpha * gap，gap=0.24 时默认把手比例
    // 2/3 只能凸出 0.12m，先验地不可能达标。窄间隙下真正的硬门禁是
    // 段数、最小直段、自交与曲率上限。
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d t0(0, 1);
    const isg::Vec2d p1(0.24, 0);
    const isg::Vec2d t1(0, -1);
    const isg::UTurnCurveInitializer initializer;
    const isg::BezierCurve curve = initializer.buildSegmented(p0, t0, p1, t1,
                                                              2.0, 2.0);

    REQUIRE(curve.numSegments() == 3);
    CHECK(isg::segmentedUTurnHasMinimumStraightLeads(curve, 2.0, 2.0));
    CHECK((curve.segs.front().ctrl[3] - curve.segs.front().ctrl[0]).norm() >= 2.0);
    CHECK((curve.segs.back().ctrl[3] - curve.segs.back().ctrl[0]).norm() >= 2.0);
    CHECK_FALSE(isg::curveSelfIntersectsBusiness(curve, 1.0));
    CHECK(curve.maxCurvature(40) < isg::segmentedUTurnMaxCurvatureLimit(
        p0, t0, p1, t1));

    // 圆整仍然是可达的，只是需要调用方把把手比例调大——候选搜索的
    // arc_alphas 一直枚举到 2.0，正是为窄间隙准备的档位。
    const isg::BezierCurve round_curve = initializer.buildSegmented(
        p0, t0, p1, t1, 2.0, 2.0, 2.0);
    REQUIRE(round_curve.numSegments() == 3);
    CHECK(isg::segmentedUTurnMiddleArcLooksRound(round_curve, isg::Vec2d(0, 1)));
    CHECK(isg::segmentedUTurnHasMinimumStraightLeads(round_curve, 2.0, 2.0));
}

TEST_CASE("UTurnCurveInitializer keeps minimum straight leads under lateral stagger") {
    // 首尾平齐点的横向错开沿 U 轴法线平移 q0/q1。切向与 U 轴不平行时，这个
    // 平移会在 -T 方向留下分量，把"最小直行段"的弦长读数压到 min_lead 之下，
    // 而轴向站位不变——于是候选搜索的最小直段门禁与家族平齐站位门禁互斥，
    // 三段式候选集被夹空，几何 U 型调头退化成跨不过人行横道的单段曲线。
    // buildSegmented 必须按错开量补偿 lead，使弦长读数重新达到 min_lead。
    const isg::UTurnCurveInitializer initializer;
    const isg::Vec2d p0(0.0, 0.0);
    const isg::Vec2d t0 = isg::Vec2d(1.0, -1.0).normalized();
    const isg::Vec2d p1(2.3, 2.3);
    // 出口切向与进入切向不严格反平行（真实路口的常态）：此时 U 轴是两者的
    // 角平分线，横向错开不再垂直于 T0，才会出现毫米级的弦长亏损。
    const isg::Vec2d t1 = isg::Vec2d(-1.05, 1.0).normalized();
    const double min_lead = 7.93;

    for (double stagger : {0.02, 0.10, 0.30}) {
        const isg::BezierCurve curve = initializer.buildSegmented(
            p0, t0, p1, t1, min_lead, min_lead, 2.0 / 3.0, stagger,
            0.0, 0.0, stagger, stagger);
        REQUIRE(curve.numSegments() == 3);
        // 严格容差下的最小直段门禁：与候选搜索使用的判定完全一致。
        CHECK(isg::segmentedUTurnHasMinimumStraightLeads(
            curve, min_lead, min_lead));
        // 补偿只沿切向加长，轴向站位仍须保持 q0/q1 平齐。
        isg::Vec2d axis = t0 - t1;
        axis.normalize();
        const isg::Vec2d q0 = curve.segs.front().ctrl[3];
        const isg::Vec2d q1 = curve.segs.back().ctrl[0];
        CHECK(std::abs(q0.dot(axis) - q1.dot(axis)) < 0.05);
        CHECK_FALSE(isg::curveSelfIntersectsBusiness(curve, 1.0));
    }
}

TEST_CASE("AvoidanceCandidateGenerator builds waypoint curves with endpoint G1") {
    const isg::AvoidanceCandidateGenerator generator;
    const std::vector<isg::Vec2d> points = {
        isg::Vec2d(0, 0), isg::Vec2d(3, 2),
        isg::Vec2d(7, 2), isg::Vec2d(10, 0)};
    const isg::BezierCurve curve = generator.buildWaypointCurve(
        points, isg::Vec2d(1, 0), isg::Vec2d(1, 0));

    REQUIRE(curve.numSegments() == 3);
    REQUIRE(curve.segs.front().ctrl[0].isApprox(points.front()));
    REQUIRE(curve.segs.back().ctrl[3].isApprox(points.back()));
    REQUIRE(curve.startTan().normalized().isApprox(isg::Vec2d(1, 0)));
    REQUIRE(curve.endTan().normalized().isApprox(isg::Vec2d(1, 0)));
    REQUIRE(generator.buildWaypointCurve(
        std::vector<isg::Vec2d>(1, isg::Vec2d(0, 0)),
        isg::Vec2d(1, 0), isg::Vec2d(1, 0)).empty());
}

TEST_CASE("CandidateSelector rejects stale and hard-violating reports stably") {
    std::vector<isg::CurveCandidate> candidates(4);
    candidates[0].quality_score = 1.0;

    candidates[1].quality_score = 3.0;
    candidates[1].acceptReport(isg::ConstraintReport());

    candidates[2].quality_score = 0.5;
    isg::ConstraintReport hard_report;
    isg::ConstraintResult violation;
    violation.severity = isg::ConstraintSeverity::Hard;
    violation.state = isg::ConstraintState::Violated;
    hard_report.results.push_back(violation);
    candidates[2].acceptReport(hard_report);

    candidates[3].quality_score = 3.0;
    candidates[3].acceptReport(isg::ConstraintReport());

    const isg::CandidateSelector selector;
    REQUIRE(selector.selectBest(candidates) == 1);
    candidates[1].replaceCurve(isg::BezierCurve());
    REQUIRE(selector.selectBest(candidates) == 3);
    candidates[3].replaceCurve(isg::BezierCurve());
    REQUIRE(selector.selectBest(candidates) == isg::CandidateSelector::npos);
}

TEST_CASE("CandidateSelector follows structured business lexicographic order") {
    std::vector<isg::CurveCandidate> candidates(4);
    for (auto& candidate : candidates)
        candidate.acceptReport(isg::ConstraintReport());

    candidates[0].physical_violation = 0.1;
    candidates[0].quality_score = 0.0;

    candidates[1].new_cluster_crosses = 1;
    candidates[1].quality_score = 0.0;

    candidates[2].fixed_shape_loss = 1;
    candidates[2].quality_score = 1.0;

    candidates[3].fixed_shape_loss = 1;
    candidates[3].quality_score = 1.0;

    const isg::CandidateSelector selector;
    REQUIRE(selector.selectBest(candidates) == 2);
    candidates[2].shape_hard_violations = 1;
    REQUIRE(selector.selectBest(candidates) == 3);
}

TEST_CASE("CurveInitializerRegistry applies U-turn fixed and ordinary priority") {
    isg::Connectivity connection;
    connection.id = "candidate";
    isg::CurveGenerationContext context;
    context.connectivity = &connection;
    context.entry = std::make_pair(isg::Vec2d(0, 0), isg::Vec2d(0, 1));
    context.exit = std::make_pair(isg::Vec2d(4, 0), isg::Vec2d(0, -1));
    isg::CurveInitializationOptions options;
    options.uturn_min_lead0 = 2.0;
    options.uturn_min_lead1 = 2.0;

    const isg::CurveInitializerRegistry registry;
    std::vector<isg::CurveCandidate> candidates = registry.build(context, options);
    REQUIRE(candidates.size() == 1);
    REQUIRE(candidates.front().origin == isg::CandidateOrigin::SegmentedUTurn);
    REQUIRE(candidates.front().curve.numSegments() == 3);

    connection.fixed_shape = true;
    connection.geometry.points = {isg::Vec3d(0, 0), isg::Vec3d(4, 4)};
    context.exit.second = isg::Vec2d(1, 0);
    candidates = registry.build(context, options);
    REQUIRE(candidates.size() == 1);
    REQUIRE(candidates.front().origin == isg::CandidateOrigin::FixedShape);
    REQUIRE(candidates.front().preserves_fixed_shape);

    options.allow_fixed_shape = false;
    options.ordinary_alphas = {0.4, 0.3};
    candidates = registry.build(context, options);
    REQUIRE(candidates.size() == 3);
    REQUIRE(candidates[0].origin == isg::CandidateOrigin::NaturalSingleCubic);
    REQUIRE(candidates[1].quality_score > candidates[0].quality_score);
    REQUIRE_FALSE(candidates[0].hasCurrentReport());
}

TEST_CASE("UTurnFamilyBuilder computes shared axis, radius and aligned station") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit", isg::Vec3d(4, 0), isg::Vec3d(4, -10)));
    isg::Connectivity connection;
    connection.id = "uturn-family";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    input.connectivities.push_back(connection);

    const isg::UTurnFamilyBuilder builder;
    REQUIRE(builder.isGeometricUTurn(connection, input));
    REQUIRE(builder.alignmentAxis(isg::Vec2d(0, 1), isg::Vec2d(0, -1))
                .isApprox(isg::Vec2d(0, 1)));
    REQUIRE(std::abs(builder.radiusKey(connection, input) - 4.0) < 1e-9);
    REQUIRE(std::abs(builder.requiredAlignedStation(
                isg::Vec2d(0, 0), isg::Vec2d(0, 1),
                isg::Vec2d(4, 0), isg::Vec2d(0, -1), 2.0, 3.0) - 3.0) < 1e-9);
}

TEST_CASE("UTurnFamilyBuilder closes transitive lane-group families and ranks radius") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry-a", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("entry-b", isg::Vec3d(2, -10), isg::Vec3d(2, 0)));
    input.lanes.push_back(lane("exit-a", isg::Vec3d(4, 0), isg::Vec3d(4, -10)));
    input.lanes.push_back(lane("exit-b", isg::Vec3d(8, 0), isg::Vec3d(8, -10)));

    isg::LaneGroup entry_group;
    entry_group.id = "entry-family";
    entry_group.role = isg::GroupRole::Entry;
    entry_group.lanes = {"entry-a", "entry-b"};
    isg::LaneGroup exit_group;
    exit_group.id = "exit-family";
    exit_group.role = isg::GroupRole::Exit;
    exit_group.lanes = {"exit-a", "exit-b"};
    input.lane_groups = {entry_group, exit_group};

    isg::Connectivity a;
    a.id = "a";
    a.entry_lane_id = "entry-a";
    a.exit_lane_id = "exit-a";
    isg::Connectivity b = a;
    b.id = "b";
    b.exit_lane_id = "exit-b";
    isg::Connectivity c = b;
    c.id = "c";
    c.entry_lane_id = "entry-b";
    input.connectivities = {a, b, c};

    const isg::UTurnFamilyBuilder builder;
    const std::vector<const isg::Connectivity*> component =
        builder.alignmentComponent(
            input.connectivities.front(), input,
            isg::UTurnAlignmentScope::LaneGroup);
    REQUIRE(component.size() == 3);
    const isg::UTurnFamilyRank a_rank = builder.radiusRank(
        input.connectivities[0], input, isg::UTurnAlignmentScope::LaneGroup);
    const isg::UTurnFamilyRank b_rank = builder.radiusRank(
        input.connectivities[1], input, isg::UTurnAlignmentScope::LaneGroup);
    REQUIRE(a_rank.family_size == 3);
    REQUIRE(a_rank.reverse_radius_rank > b_rank.reverse_radius_rank);
}

TEST_CASE("CrosswalkClearanceCalculator selects nearest crossing and far projection") {
    isg::IntersectionInput input;
    isg::Crosswalk near_crosswalk;
    near_crosswalk.id = "near";
    near_crosswalk.geometry.outer = {
        isg::Vec3d(-1, 3), isg::Vec3d(1, 3),
        isg::Vec3d(1, 5), isg::Vec3d(-1, 5)};
    isg::Crosswalk far_crosswalk;
    far_crosswalk.id = "far";
    far_crosswalk.geometry.outer = {
        isg::Vec3d(-1, 8), isg::Vec3d(1, 8),
        isg::Vec3d(1, 10), isg::Vec3d(-1, 10)};
    input.crosswalks = {far_crosswalk, near_crosswalk};

    const isg::CrosswalkClearanceCalculator calculator;
    const isg::CrosswalkClearanceResult ahead = calculator.ahead(
        isg::Vec2d(0, 0), isg::Vec2d(0, 1), input);
    REQUIRE(ahead.found);
    REQUIRE(ahead.crosswalk_id == "near");
    REQUIRE(std::abs(ahead.near - 3.0) < 1e-9);
    REQUIRE(std::abs(ahead.far - 5.0) < 1e-9);
    REQUIRE(std::abs(ahead.clearance - 5.3) < 1e-9);

    const isg::CrosswalkClearanceResult behind = calculator.behind(
        isg::Vec2d(0, 10), isg::Vec2d(0, 1), input);
    REQUIRE(behind.found);
    REQUIRE(behind.crosswalk_id == "far");

    isg::Crosswalk long_turn_crosswalk;
    long_turn_crosswalk.id = "long-turn";
    long_turn_crosswalk.geometry.outer = {
        isg::Vec3d(8, -1), isg::Vec3d(10, -1),
        isg::Vec3d(10, 11), isg::Vec3d(8, 11),
        isg::Vec3d(8, -1)};
    isg::CrosswalkClearanceResult long_entry;
    long_entry.found = true;
    long_entry.crosswalk_id = "long-turn";
    long_entry.near = 8.0;
    long_entry.far = 10.0;
    isg::CrosswalkClearanceResult long_exit = long_entry;
    REQUIRE(isg::crosswalkRelevantToUTurn(
        long_turn_crosswalk, isg::Vec2d(0, 0), isg::Vec2d(0, 10),
        long_entry, &long_exit));
    long_exit.near = 12.0;
    REQUIRE_FALSE(isg::crosswalkRelevantToUTurn(
        long_turn_crosswalk, isg::Vec2d(0, 0), isg::Vec2d(0, 10),
        long_entry, &long_exit));
}

TEST_CASE("UTurnFamilyBuilder derives one-sided and fallback lead floors") {
    isg::IntersectionInput input;
    isg::Crosswalk crosswalk;
    crosswalk.id = "entry-cw";
    crosswalk.geometry.outer = {
        isg::Vec3d(-1, 3), isg::Vec3d(1, 3),
        isg::Vec3d(1, 5), isg::Vec3d(-1, 5)};
    input.crosswalks.push_back(crosswalk);

    const isg::UTurnFamilyBuilder builder;
    const isg::UTurnLeadFloors one_sided = builder.leadFloors(
        isg::Vec2d(0, 0), isg::Vec2d(0, 1),
        isg::Vec2d(10, 0), isg::Vec2d(0, -1), input, 2.0);
    REQUIRE(one_sided.crosswalk0);
    REQUIRE_FALSE(one_sided.crosswalk1);
    REQUIRE(one_sided.lead0 > 5.0);
    REQUIRE(one_sided.lead1 == 0.0);

    input.crosswalks.clear();
    const isg::UTurnLeadFloors fallback = builder.leadFloors(
        isg::Vec2d(0, 0), isg::Vec2d(0, 1),
        isg::Vec2d(10, 0), isg::Vec2d(0, -1), input, 2.0);
    REQUIRE_FALSE(fallback.crosswalk0);
    REQUIRE_FALSE(fallback.crosswalk1);
    REQUIRE(fallback.lead0 == 2.0);
    REQUIRE(fallback.lead1 == 2.0);
}

TEST_CASE("UTurnFamilyBuilder shares the deepest station across a family") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit-near", isg::Vec3d(4, 0), isg::Vec3d(4, -10)));
    input.lanes.push_back(lane("exit-far", isg::Vec3d(8, 0), isg::Vec3d(8, -10)));
    isg::Connectivity near_connection;
    near_connection.id = "near";
    near_connection.entry_lane_id = "entry";
    near_connection.exit_lane_id = "exit-near";
    isg::Connectivity far_connection = near_connection;
    far_connection.id = "far";
    far_connection.exit_lane_id = "exit-far";
    input.connectivities = {near_connection, far_connection};

    const isg::UTurnFamilyBuilder builder;
    const double station = builder.alignmentComponentStation(
        input.connectivities.front(), input,
        isg::UTurnAlignmentScope::LaneEndpoint);
    REQUIRE(std::abs(station - 2.0) < 1e-9);

    double lead0 = 0.0;
    double lead1 = 0.0;
    builder.enforceAlignmentStation(
        isg::Vec2d(0, 0), isg::Vec2d(0, 1),
        isg::Vec2d(4, 0), isg::Vec2d(0, -1),
        station, lead0, lead1);
    REQUIRE(std::abs(lead0 - 2.0) < 1e-9);
    REQUIRE(std::abs(lead1 - 2.0) < 1e-9);
}

TEST_CASE("UTurnFamilyBuilder assembles a reusable initialization snapshot") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit-near", isg::Vec3d(4, 0), isg::Vec3d(4, -10)));
    input.lanes.push_back(lane("exit-far", isg::Vec3d(8, 0), isg::Vec3d(8, -10)));
    isg::Crosswalk crosswalk;
    crosswalk.id = "entry-crosswalk";
    crosswalk.geometry.outer = {
        isg::Vec3d(-1, 3), isg::Vec3d(1, 3),
        isg::Vec3d(1, 5), isg::Vec3d(-1, 5)};
    input.crosswalks.push_back(crosswalk);

    isg::Connectivity near_connection;
    near_connection.id = "near";
    near_connection.entry_lane_id = "entry";
    near_connection.exit_lane_id = "exit-near";
    isg::Connectivity far_connection = near_connection;
    far_connection.id = "far";
    far_connection.exit_lane_id = "exit-far";
    input.connectivities = {near_connection, far_connection};

    const isg::UTurnFamilyInfo info = isg::UTurnFamilyBuilder().build(
        input.connectivities.front(), input,
        isg::UTurnAlignmentScope::LaneEndpoint);
    REQUIRE(info.geometric_uturn);
    REQUIRE(info.axis.isApprox(isg::Vec2d(0, 1)));
    REQUIRE(std::abs(info.radius - 4.0) < 1e-9);
    REQUIRE(std::abs(info.aligned_station - 5.3) < 1e-9);
    REQUIRE(std::abs(info.lead0 - 5.3) < 1e-9);
    REQUIRE(std::abs(info.lead1 - 5.3) < 1e-9);
    REQUIRE(info.rank.family_size == 2);
    REQUIRE(info.rank.reverse_radius_rank == 2);
    REQUIRE(info.clearance_crosswalks.size() == 1);

    isg::CurveInitializationOptions options;
    options.uturn_arc_alpha = 0.75;
    options.applyUTurnFamily(info);
    REQUIRE(std::abs(options.uturn_min_lead0 - info.lead0) < 1e-9);
    REQUIRE(std::abs(options.uturn_min_lead1 - info.lead1) < 1e-9);
    REQUIRE(std::abs(options.uturn_arc_alpha - 0.75) < 1e-9);
}

TEST_CASE("CurveGenerationContextBuilder binds scene frames and U-turn family") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit", isg::Vec3d(4, 0), isg::Vec3d(4, -10)));
    isg::Connectivity connection;
    connection.id = "context-uturn";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    connection.turn_type = isg::ConnTurnType::UTurnLeft;
    input.connectivities.push_back(connection);

    isg::SceneContext scene(input);
    isg::ClusterOrderSolver topology;
    topology.build(input.connectivities, input.lanes, input.lane_groups,
                   input.crosswalks);
    const isg::CurveGenerationContext context =
        isg::CurveGenerationContextBuilder().build(
            scene, input.connectivities.front(),
            isg::UTurnAlignmentScope::LaneEndpoint, &topology);

    REQUIRE(context.scene == &scene);
    REQUIRE(context.connectivity == &input.connectivities.front());
    REQUIRE(context.entry.first.isApprox(isg::Vec2d(0, 0)));
    REQUIRE(context.exit.first.isApprox(isg::Vec2d(4, 0)));
    REQUIRE(context.turn == isg::ConnTurnType::UTurnLeft);
    REQUIRE(context.uturn_family.geometric_uturn);
    REQUIRE(std::abs(context.uturn_family.radius - 4.0) < 1e-9);
    REQUIRE(context.uturn_family.rank.family_size == 1);
}

TEST_CASE("SceneView indexes domain objects and endpoint frames") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    isg::SceneView view(input);
    REQUIRE(view.lane("entry") != nullptr);
    REQUIRE(view.lane("missing") == nullptr);
    REQUIRE(view.entryFrame("entry").first.isApprox(isg::Vec2d(0, 0)));
}

TEST_CASE("SceneContext exposes bound fields and turn metadata") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit", isg::Vec3d(0, 10), isg::Vec3d(0, 20)));
    isg::Connectivity connection;
    connection.id = "connection";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    connection.turn_type = isg::ConnTurnType::Straight;
    input.connectivities.push_back(connection);
    isg::SDFField fine;
    isg::SDFField coarse;
    isg::ClusterTopology topology;
    isg::SceneContext context(input);
    context.bindSdf(&fine, &coarse);
    context.bindClusterTopology(&topology);

    REQUIRE(context.sdf == &fine);
    REQUIRE(context.coarse_sdf == &coarse);
    REQUIRE(context.cluster_topology == &topology);
    REQUIRE(context.turn_metadata.at("connection").turn == isg::ConnTurnType::Straight);
    REQUIRE(context.turn_metadata.at("connection").entry_point.isApprox(isg::Vec2d(0, 0)));
}

TEST_CASE("ConstraintEvaluator audits obstacle boundary shape and continuity") {
    isg::IntersectionInput input;
    isg::Obstacle obstacle;
    obstacle.id = "obstacle";
    obstacle.geometry.outer = {isg::Vec3d(-1, -1), isg::Vec3d(1, -1),
                               isg::Vec3d(1, 1), isg::Vec3d(-1, 1)};
    input.obstacles.push_back(obstacle);
    isg::Boundary boundary;
    boundary.id = "median";
    boundary.type = isg::Boundary::Type::MedianStrip;
    boundary.geometry.points = {isg::Vec3d(-3, 3), isg::Vec3d(3, 3)};
    input.boundaries.push_back(boundary);
    isg::SceneContext context(input);
    isg::ConstraintProfile profile;
    profile.enforce_fence = false;

    const isg::ConstraintReport obstacle_report = isg::ConstraintEvaluator().evaluate(
        cubic(isg::Vec2d(-2, 0), isg::Vec2d(-1, 0), isg::Vec2d(1, 0), isg::Vec2d(2, 0)),
        context, profile);
    REQUIRE(obstacle_report.hasHardViolation());

    profile.check_obstacle = false;
    const isg::ConstraintReport boundary_report = isg::ConstraintEvaluator().evaluate(
        cubic(isg::Vec2d(0, 2), isg::Vec2d(0, 2.5), isg::Vec2d(0, 3.5), isg::Vec2d(0, 4)),
        context, profile);
    REQUIRE(boundary_report.hasHardViolation());

    input.boundaries.front().type = isg::Boundary::Type::RoadEdge;
    isg::SceneContext road_edge_context(input);
    profile.road_edge_clearance = 1.0;
    const isg::ConstraintReport clearance_report = isg::ConstraintEvaluator().evaluate(
        cubic(isg::Vec2d(-2, 2.5), isg::Vec2d(-1, 2.5),
              isg::Vec2d(1, 2.5), isg::Vec2d(2, 2.5)), road_edge_context, profile);
    // 两端点距 RoadEdge 为0.5m，动态非端点阈值为0.4m；平行中段仍在阈值外。
    CHECK_FALSE(clearance_report.hasHardViolation());
    const isg::ConstraintReport dipping_clearance_report = isg::ConstraintEvaluator().evaluate(
        cubic(isg::Vec2d(-2, 2.5), isg::Vec2d(-1, 2.8),
              isg::Vec2d(1, 2.8), isg::Vec2d(2, 2.5)), road_edge_context, profile);
    REQUIRE(dipping_clearance_report.hasHardViolation());
    const auto clearance_violation = std::find_if(
        dipping_clearance_report.results.begin(), dipping_clearance_report.results.end(),
        [](const isg::ConstraintResult& result) {
            return result.id == "physical.road_edge_clearance";
        });
    REQUIRE(clearance_violation != dipping_clearance_report.results.end());
    CHECK(clearance_violation->violation > 0.10);

    profile.check_boundary = false;
    profile.check_curvature = true;
    profile.max_curvature = 0.01;
    const isg::ConstraintReport curvature_report = isg::ConstraintEvaluator().evaluate(
        cubic(isg::Vec2d(0, 0), isg::Vec2d(0, 2), isg::Vec2d(2, 2), isg::Vec2d(2, 0)),
        context, profile);
    REQUIRE(curvature_report.hasHardViolation());

    profile.check_curvature = false;
    profile.check_g1 = true;
    isg::BezierCurve broken_g1;
    broken_g1.segs.push_back(cubic(isg::Vec2d(0, 0), isg::Vec2d(1, 0),
                                    isg::Vec2d(2, 0), isg::Vec2d(3, 0)).segs.front());
    broken_g1.segs.push_back(cubic(isg::Vec2d(3, 0), isg::Vec2d(3, 1),
                                    isg::Vec2d(3, 2), isg::Vec2d(3, 3)).segs.front());
    REQUIRE(isg::ConstraintEvaluator().evaluate(broken_g1, context, profile).hasHardViolation());

    profile.check_g1 = false;
    isg::BezierCurve self_crossing;
    self_crossing.segs.push_back(cubic(isg::Vec2d(-2, -2), isg::Vec2d(-1, -1),
                                       isg::Vec2d(1, 1), isg::Vec2d(2, 2)).segs.front());
    self_crossing.segs.push_back(cubic(isg::Vec2d(2, 2), isg::Vec2d(1, 2),
                                       isg::Vec2d(-1, 2), isg::Vec2d(-2, 2)).segs.front());
    self_crossing.segs.push_back(cubic(isg::Vec2d(-2, 2), isg::Vec2d(-1, 1),
                                       isg::Vec2d(1, -1), isg::Vec2d(2, -2)).segs.front());
    REQUIRE(isg::ConstraintEvaluator().evaluate(self_crossing, context, profile).hasHardViolation());
}

TEST_CASE("rough intersection fence remains a hard containment constraint",
          "[fence][constraint]") {
    isg::IntersectionInput input;
    input.area.is_rough = true;
    input.area.geometry.outer = {
        isg::Vec3d(-5, -5), isg::Vec3d(5, -5),
        isg::Vec3d(5, 5), isg::Vec3d(-5, 5)};
    isg::SceneContext context(input);
    isg::ConstraintProfile profile;
    profile.enforce_fence = true;
    profile.check_boundary = false;
    const isg::BezierCurve outside = cubic(
        isg::Vec2d(-4, 0), isg::Vec2d(-4, -8),
        isg::Vec2d(4, -8), isg::Vec2d(4, 0));
    const isg::ConstraintReport report =
        isg::ConstraintEvaluator().evaluate(outside, context, profile);
    REQUIRE(report.hasHardViolation());
    REQUIRE(report.results.size() == 1);
    REQUIRE(report.results.front().id == "fence.containment");
    REQUIRE(report.results.front().state == isg::ConstraintState::Violated);
}

TEST_CASE("road edge center side follows each segment of a bent edge",
          "[boundary][road-edge]") {
    isg::Boundary edge;
    edge.id = "bent-edge";
    edge.type = isg::Boundary::Type::RoadEdge;
    edge.geometry.points = {
        isg::Vec3d(0, 0), isg::Vec3d(10, -2), isg::Vec3d(12, -4)};
    const isg::Vec2d center(20, -10);
    const isg::BezierCurve outside_first = cubic(
        isg::Vec2d(2, 2), isg::Vec2d(4, 1.8),
        isg::Vec2d(6, 1.4), isg::Vec2d(8, 0.8));
    const isg::BoundarySafetyResult safety = isg::curveBoundarySafety(
        outside_first, std::vector<isg::Boundary>{edge}, center, 96);
    REQUIRE(safety.outside_road_edge);
    REQUIRE(safety.intersects);
}

// 宽岛绕行必须让完整曲线绕过轮廓，而非只让中间顶点落在岛外；
// 同时锁定两侧候选、路口面、首尾及内部 G1、自交和退化输入行为。
TEST_CASE("contour bypass clears a wide island with continuous tangents",
          "[avoidance][contour][fence]") {
    using namespace isg;
    Polygon2d obstacle;
    obstacle.outer = {Vec3d(8, -3), Vec3d(12, -3), Vec3d(12, 3),
                      Vec3d(10, 3), Vec3d(8, 3), Vec3d(8, -3)};
    Polygon2d fence;
    fence.outer = {Vec3d(-1, -8), Vec3d(21, -8), Vec3d(21, 8), Vec3d(-1, 8)};
    const Vec2d start(0, 0), end(20, 0), tangent(1, 0);
    const AvoidanceCandidateGenerator generator;
    const auto paths = generator.buildObstacleBypassPaths(start, end, obstacle, 2.0);
    REQUIRE(paths.size() == 2);
    CHECK(paths[0][1].y() * paths[1][1].y() < 0.0);
    for (const auto& path : paths) {
        const auto curve = generator.buildWaypointCurve(path, tangent, tangent, 0.18);
        CHECK((curve.startPt() - start).norm() < 1e-9);
        CHECK((curve.endPt() - end).norm() < 1e-9);
        CHECK(curve.startTan().normalized().dot(tangent) > 0.999999);
        CHECK(curve.endTan().normalized().dot(tangent) > 0.999999);
        CHECK_FALSE(curveSelfIntersectsBusiness(curve, 0.15));
        CHECK(curveInsideFence(curve, fence, 160));
        for (std::size_t i = 1; i < curve.segs.size(); ++i)
            CHECK(curve.segs[i - 1].evalDeriv1(1.0).normalized().dot(
                curve.segs[i].evalDeriv1(0.0).normalized()) > 0.999999);
        double minimum_clearance = 100.0;
        for (const auto& point : curve.sampleByArcLength(240)) {
            CHECK_FALSE(polygonContains(obstacle, point));
            minimum_clearance = std::min(minimum_clearance, pointToPolygonDist(point, obstacle));
        }
        CHECK(minimum_clearance > 1.0);
    }
    CHECK(generator.buildObstacleBypassPaths(Vec2d(10, 0), end, obstacle, 2.0).empty());
    obstacle.outer = {Vec3d(8, 0), Vec3d(12, 0)};
    CHECK(generator.buildObstacleBypassPaths(start, end, obstacle, 2.0).empty());
}

TEST_CASE("GenerationPlanner keeps straight turns ahead of turns and U-turns") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("straight", isg::Vec3d(0, 10), isg::Vec3d(0, 20)));
    input.lanes.push_back(lane("left", isg::Vec3d(-10, 0), isg::Vec3d(-20, 0)));
    input.lanes.push_back(lane("uturn", isg::Vec3d(1, -1), isg::Vec3d(1, -10)));
    const char* ids[] = {"straight-conn", "left-conn", "uturn-conn"};
    const char* exits[] = {"straight", "left", "uturn"};
    for (int i = 0; i < 3; ++i) {
        isg::Connectivity conn;
        conn.id = ids[i];
        conn.entry_lane_id = "entry";
        conn.exit_lane_id = exits[i];
        input.connectivities.push_back(conn);
    }
    const isg::GenerationPlan plan = isg::GenerationPlanner().build(input);
    REQUIRE(plan.batches.size() == 3);
    REQUIRE(plan.batches[0].conn_ids.size() == 1);
    REQUIRE(plan.batches[1].conn_ids.size() == 1);
    REQUIRE(plan.batches[2].conn_ids.size() == 1);
}

TEST_CASE("Unified evaluator checks ordinary shape and fixed-shape policy") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit", isg::Vec3d(0, 10), isg::Vec3d(0, 20)));
    isg::Connectivity conn;
    conn.id = "ordinary";
    conn.entry_lane_id = "entry";
    conn.exit_lane_id = "exit";
    input.connectivities.push_back(conn);
    isg::SceneContext scene(input);
    isg::CurveGenerationContext context;
    context.scene = &scene;
    context.connectivity = &input.connectivities.front();
    context.entry = input.entryPtDir("entry");
    context.exit = input.exitPtDir("exit");
    context.profile.enforce_fence = false;
    context.profile.check_ordinary_shape = true;
    isg::GenerationState state;

    const isg::BezierCurve ordinary = cubic(isg::Vec2d(0, 0), isg::Vec2d(0, 3),
                                             isg::Vec2d(0, 7), isg::Vec2d(0, 10));
    REQUIRE_FALSE(isg::ConstraintEvaluator().evaluate(ordinary, context, state).hasHardViolation());

    const isg::BezierCurve multi = isg::makeCurveFromKnots(
        {isg::Vec2d(0, 0), isg::Vec2d(0, 5), isg::Vec2d(0, 10)},
        {isg::Vec2d(0, 1), isg::Vec2d(0, 1), isg::Vec2d(0, 1)});
    REQUIRE(isg::ConstraintEvaluator().evaluate(multi, context, state).hasHardViolation());

    isg::Connectivity fixed_conn = input.connectivities.front();
    fixed_conn.id = "fixed";
    fixed_conn.fixed_shape = true;
    input.connectivities.push_back(fixed_conn);
    isg::CurveGenerationContext fixed_context = context;
    fixed_context.connectivity = &input.connectivities.back();
    fixed_context.profile.check_ordinary_shape = false;
    fixed_context.profile.require_fixed_shape_preservation = true;
    isg::CurveCandidate candidate;
    candidate.curve = ordinary;
    candidate.preserves_fixed_shape = false;
    REQUIRE(isg::ConstraintEvaluator().evaluate(candidate, fixed_context, state).hasHardViolation());
    candidate.preserves_fixed_shape = true;
    REQUIRE_FALSE(isg::ConstraintEvaluator().evaluate(candidate, fixed_context, state).hasHardViolation());

    isg::ConstraintEvaluator evaluator;
    evaluator.audit(candidate, fixed_context, state);
    REQUIRE(candidate.hasCurrentReport());
    candidate.replaceCurve(multi);
    REQUIRE_FALSE(candidate.hasCurrentReport());
    REQUIRE(candidate.report.results.empty());
}

TEST_CASE("Single straight cubic rejects endpoint hooks despite a small lateral envelope",
          "[ordinary_single_necessity][shape][straight]") {
    // 总体横偏和弧长很小的直行，仍可能因过短端部把手形成尖钩。
    // 复核必须和两段直行共用R>=4m门槛，不能因为少一段而放行。
    isg::Connectivity conn;
    conn.turn_type = isg::ConnTurnType::Straight;
    isg::CurveGenerationContext context;
    context.connectivity = &conn;
    context.entry = {isg::Vec2d(0, 0), isg::Vec2d(1, 0.08).normalized()};
    context.exit = {isg::Vec2d(50, 0), isg::Vec2d(1, -0.08).normalized()};
    const auto hooked = cubic(context.entry.first,
        context.entry.first + 0.2 * context.entry.second,
        context.exit.first - 15.0 * context.exit.second, context.exit.first);
    REQUIRE(hooked.arcLength() / 50.0 < 1.01);
    REQUIRE(hooked.maxCurvature(128) > isg::kOrdinaryStraightMaxCurvature);
    CHECK(isg::evaluateOrdinaryShape(hooked, context, isg::GenerationState()).id ==
          "shape.ordinary.straight");
    CHECK(isg::evaluateOrdinaryShape(hooked, context, isg::GenerationState()).state ==
          isg::ConstraintState::Violated);
    const auto smooth = cubic(context.entry.first,
        context.entry.first + 15.0 * context.entry.second,
        context.exit.first - 15.0 * context.exit.second, context.exit.first);
    CHECK(smooth.maxCurvature(128) < isg::kOrdinaryStraightMaxCurvature);
    CHECK(isg::evaluateOrdinaryShape(smooth, context, isg::GenerationState()).state ==
          isg::ConstraintState::Satisfied);
    // 声明直行不能因车道与端点弦夹角超过几何阈值而逃到转弯分支。
    CHECK(isg::ordinaryShapeTurnStrength(isg::ConnTurnType::Straight, 0.4, 0.05) == 0.0);
    CHECK(isg::ordinaryShapeTurnStrength(isg::ConnTurnType::Straight, 0.4, 0.5) == 0.4);
    CHECK(isg::ordinaryShapeTurnStrength(isg::ConnTurnType::TurnRight, 0.01) > 0.25);
    CHECK(isg::ordinaryShapeTurnStrength(isg::ConnTurnType::Unknown, 0.4) == 0.4);
    context.entry.second = isg::Vec2d(1, 0.35).normalized();
    context.exit.second = isg::Vec2d(1, 0.30).normalized();
    const auto skewed_hook = cubic(context.entry.first,
        context.entry.first + 3.0 * context.entry.second,
        context.exit.first - 15.0 * context.exit.second, context.exit.first);
    REQUIRE(skewed_hook.maxCurvature(128) > isg::kOrdinaryStraightMaxCurvature);
    const auto report = isg::evaluateOrdinaryShape(skewed_hook, context, isg::GenerationState());
    CHECK(report.state == isg::ConstraintState::Violated);
    CHECK(report.id == "shape.ordinary.straight");
}

TEST_CASE("Skewed ordinary turn keeps a legal single cubic inside its direction triangle",
          "[ordinary_single_necessity][shape]") {
    // 复现216919975的5：交点距入口仅5.28m、距出口56.31m，不能用
    // 等半径圆弧的弧长门槛强迫它鼓包到方向三角形之外。
    const isg::Vec2d p0(-39.687950805298, 23.567348948991);
    const isg::Vec2d t0(0.976461450769, -0.215691991417);
    const isg::Vec2d p1(-29.457801764987, -33.648863995181);
    const isg::Vec2d t1(0.090160728171, -0.995927227811);
    isg::IntersectionInput input;
    isg::Connectivity conn;
    conn.id = "skewed";
    conn.turn_type = isg::ConnTurnType::TurnRight;
    input.connectivities.push_back(conn);
    isg::SceneContext scene(input);
    isg::CurveGenerationContext context;
    context.scene = &scene;
    context.connectivity = &input.connectivities.front();
    context.entry = {p0, t0};
    context.exit = {p1, t1};
    context.profile.enforce_fence = false;
    context.profile.check_ordinary_shape = true;
    isg::GenerationState state;
    const auto bounds = isg::ordinarySingleCubicHandleBounds(p0, t0, p1, t1, true);
    REQUIRE(bounds.has_direction_intersection);
    const auto single = cubic(p0, p0 + (2.0 / 3.0) * bounds.start_max * bounds.start_dir,
        p1 - (2.0 / 3.0) * bounds.end_max * bounds.end_dir, p1);
    CHECK(isg::ordinarySingleCubicControlsValid(single, p0, t0, p1, t1, 1e-5, true));
    CHECK(single.arcLength() / (p1 - p0).norm() <
          isg::ordinaryTurnArcChordFloor(isg::curveEndpointTurnAngle(single), (p1 - p0).norm()));
    CHECK(isg::evaluateOrdinaryShape(single, context, state).state ==
          isg::ConstraintState::Satisfied);
    CHECK_FALSE(isg::curveSelfIntersectsBusiness(single, 1.0));
    CHECK(single.maxCurvature(40) < 2.5);

    // 放宽的是非对称几何的基准，尖钩/压平和无必要拆段仍须拒绝。
    const auto flattened = cubic(p0, p0 + 0.2 * bounds.start_max * bounds.start_dir,
        p1 - 0.2 * bounds.end_max * bounds.end_dir, p1);
    CHECK(isg::evaluateOrdinaryShape(flattened, context, state).state ==
          isg::ConstraintState::Violated);
    const isg::Vec2d chord = p1 - p0;
    const isg::Vec2d normal(-chord.normalized().y(), chord.normalized().x());
    const isg::Vec2d knot = p0 + 0.2 * chord + 6.0 * normal;
    const isg::Vec2d tangent = ((knot - p0).normalized() + (p1 - knot).normalized()).normalized();
    const auto redundant = isg::makeCurveFromKnots({p0, knot, p1}, {t0, tangent, t1}, 0.2);
    CHECK(isg::evaluateOrdinaryShape(redundant, context, state).state ==
          isg::ConstraintState::Violated);
}

TEST_CASE("Unified evaluator checks segmented U-turn, Crosswalk and cluster pairs") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -12), isg::Vec3d(0, 0)));
    input.lanes.push_back(lane("exit", isg::Vec3d(4, 0), isg::Vec3d(4, -12)));
    input.crosswalks.push_back(isg::Crosswalk());
    input.crosswalks.front().id = "cw";
    input.crosswalks.front().geometry.outer = {
        isg::Vec3d(-2, 2), isg::Vec3d(2, 2), isg::Vec3d(2, 4), isg::Vec3d(-2, 4)};
    isg::Connectivity conn;
    conn.id = "uturn";
    conn.entry_lane_id = "entry";
    conn.exit_lane_id = "exit";
    input.connectivities.push_back(conn);
    isg::ClusterTopology topology;
    isg::SceneContext scene(input);
    scene.bindClusterTopology(&topology);
    isg::CurveGenerationContext context;
    context.scene = &scene;
    context.connectivity = &input.connectivities.front();
    context.entry = input.entryPtDir("entry");
    context.exit = input.exitPtDir("exit");
    context.profile.enforce_fence = false;
    context.profile.check_uturn_shape = true;
    context.profile.check_crosswalk = true;
    isg::GenerationState state;

    isg::BezierCurve uturn;
    uturn.segs.push_back(cubic(isg::Vec2d(0, 0), isg::Vec2d(0, 1.7),
                                isg::Vec2d(0, 3.3), isg::Vec2d(0, 5)).segs.front());
    uturn.segs.push_back(cubic(isg::Vec2d(0, 5), isg::Vec2d(0, 7.7),
                                isg::Vec2d(4, 7.7), isg::Vec2d(4, 5)).segs.front());
    uturn.segs.push_back(cubic(isg::Vec2d(4, 5), isg::Vec2d(4, 3.3),
                                isg::Vec2d(4, 1.7), isg::Vec2d(4, 0)).segs.front());
    REQUIRE_FALSE(isg::ConstraintEvaluator().evaluate(uturn, context, state).hasHardViolation());

    isg::BezierCurve crosswalk_intrusion = uturn;
    crosswalk_intrusion.segs[1] = cubic(isg::Vec2d(0, 3), isg::Vec2d(3, 3),
                                        isg::Vec2d(3, 3), isg::Vec2d(0, 3)).segs.front();
    REQUIRE(isg::ConstraintEvaluator().evaluate(crosswalk_intrusion, context, state).hasHardViolation());

    isg::ClusterTopology crossing_topology;
    isg::CurvePair pair;
    pair.id_a = "uturn";
    pair.id_b = "sibling";
    crossing_topology.pairs.push_back(pair);
    scene.bindClusterTopology(&crossing_topology);
    isg::BezierCurve sibling = cubic(isg::Vec2d(-2, 8), isg::Vec2d(-1, 8),
                                      isg::Vec2d(1, 8), isg::Vec2d(2, 8));
    state.accepted_curves["sibling"] = sibling;
    context.profile.check_uturn_shape = false;
    context.profile.check_crosswalk = false;
    context.profile.check_cluster = true;
    const isg::BezierCurve crossing = cubic(isg::Vec2d(-2, 6), isg::Vec2d(-1, 7),
                                             isg::Vec2d(1, 9), isg::Vec2d(2, 10));
    REQUIRE(isg::ConstraintEvaluator().evaluate(crossing, context, state).hasHardViolation());

    crossing_topology.pairs.front().exempt = isg::CrossExemption::StructuralCross;
    context.profile.allow_structural_cross = true;
    REQUIRE_FALSE(isg::ConstraintEvaluator().evaluate(crossing, context, state).hasHardViolation());
    const isg::BezierCurve nearby = cubic(isg::Vec2d(-2, 8.1), isg::Vec2d(-1, 8.1),
                                           isg::Vec2d(1, 8.1), isg::Vec2d(2, 8.1));
    REQUIRE_FALSE(isg::ConstraintEvaluator().evaluate(nearby, context, state).hasHardViolation());
    // 结构性交叉不豁免真实重叠；硬审计与联合选择共用0.1mm共线带宽。
    const isg::BezierCurve overlap = cubic(isg::Vec2d(-2, 8.00005), isg::Vec2d(-1, 8.00005),
                                            isg::Vec2d(1, 8.00005), isg::Vec2d(2, 8.00005));
    REQUIRE(isg::ConstraintEvaluator().evaluate(overlap, context, state).hasHardViolation());
}

TEST_CASE("JsonCodec accepts legacy 2D points and preserves elevation") {
    const isg::Vec3d legacy = isg::vec3dFromJson(
        nlohmann::json::parse("{\"x\":1.5,\"y\":-2.0}"));
    REQUIRE(legacy.x() == 1.5);
    REQUIRE(legacy.y() == -2.0);
    REQUIRE(legacy.z() == 0.0);

    const isg::Vec3d elevated(3.0, 4.0, 12.5);
    const isg::Vec3d decoded = isg::vec3dFromJson(isg::vec3dToJson(elevated));
    REQUIRE(decoded.x() == elevated.x());
    REQUIRE(decoded.y() == elevated.y());
    REQUIRE(decoded.z() == elevated.z());
}

TEST_CASE("CurvePostProcessor restores exact endpoints and endpoint G1") {
    isg::LBFGSSolver solver;
    const isg::CurvePostProcessor processor(solver);
    isg::SDFField sdf;
    const isg::Polygon2d fence;
    const isg::Vec2d entry(0, 0);
    const isg::Vec2d exit(10, 0);
    const isg::Vec2d entry_tangent(1, 0);
    const isg::Vec2d exit_tangent(1, 0);
    const isg::BezierCurve source = cubic(
        isg::Vec2d(0.1, 0.2), isg::Vec2d(2, 1),
        isg::Vec2d(8, -1), isg::Vec2d(9.9, -0.2));

    const isg::BezierCurve processed = processor.process(
        source, sdf, fence, 10.0, entry_tangent, exit_tangent,
        true, &entry, &exit);
    REQUIRE(processed.numSegments() == 1);
    REQUIRE(processed.startPt().isApprox(entry));
    REQUIRE(processed.endPt().isApprox(exit));
    REQUIRE(processed.startTan().normalized().isApprox(entry_tangent));
    REQUIRE(processed.endTan().normalized().isApprox(exit_tangent));
}

TEST_CASE("CurveOptimizer preserves endpoint contract for an ordinary cubic") {
    isg::IntersectionInput input;
    input.lanes.push_back(lane(
        "entry", isg::Vec3d(0, 0), isg::Vec3d(0, 1)));
    input.lanes.push_back(lane(
        "exit", isg::Vec3d(10, 0), isg::Vec3d(10, 1)));
    isg::SDFField sdf;
    isg::LBFGSSolver solver;
    const isg::CurveOptimizer optimizer(solver);
    const isg::BezierCurve initial = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(2, 0.5),
        isg::Vec2d(8, -0.5), isg::Vec2d(10, 0));
    isg::CurveOptimizationOptions options;
    options.outer_iterations = 1;
    options.enforce_fence = false;
    options.constrain_single_cubic_axes = true;

    const isg::BezierCurve optimized = optimizer.optimize(
        initial, input, sdf, std::vector<isg::SiblingCurve>(),
        isg::Vec2d(1, 0), isg::Vec2d(1, 0), options);
    REQUIRE_FALSE(optimized.empty());
    REQUIRE(optimized.startPt().isApprox(initial.startPt(), 1e-6));
    REQUIRE(optimized.endPt().isApprox(initial.endPt(), 1e-6));
    REQUIRE(optimized.startTan().normalized().dot(isg::Vec2d(1, 0)) > 0.99);
    REQUIRE(optimized.endTan().normalized().dot(isg::Vec2d(1, 0)) > 0.99);
}

TEST_CASE("OptimizationResultProcessor falls back from divergent optimization") {
    isg::LBFGSSolver solver;
    const isg::OptimizationResultProcessor processor(solver);
    isg::SDFField sdf;
    const isg::Polygon2d fence;
    const isg::BezierCurve initial = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(2, 0),
        isg::Vec2d(8, 0), isg::Vec2d(10, 0));
    const isg::BezierCurve divergent = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1000, 1000),
        isg::Vec2d(-1000, -1000), isg::Vec2d(10, 0));

    const isg::BezierCurve result = processor.process(
        initial, divergent, sdf, fence,
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(10, 0), isg::Vec2d(1, 0));
    REQUIRE(result.startPt().isApprox(initial.startPt()));
    REQUIRE(result.endPt().isApprox(initial.endPt()));
    REQUIRE(result.arcLength() < divergent.arcLength());
}

TEST_CASE("UTurnEnvelopeConstraint detects expansion and collapse") {
    const isg::UTurnEnvelopeConstraint constraint;
    const isg::Vec2d entry(0, 0);
    const isg::Vec2d exit(10, 0);
    const isg::BezierCurve reference = cubic(
        entry, isg::Vec2d(0, 8), isg::Vec2d(10, 8), exit);
    const isg::BezierCurve collapsed = cubic(
        entry, isg::Vec2d(3, 0.1), isg::Vec2d(7, 0.1), exit);
    const isg::BezierCurve expanded = cubic(
        entry, isg::Vec2d(200, 200), isg::Vec2d(-200, 200), exit);

    REQUIRE_FALSE(constraint.exceeds(reference, reference, entry, exit));
    REQUIRE_FALSE(constraint.collapses(reference, reference, entry, exit));
    REQUIRE(constraint.collapses(collapsed, reference, entry, exit));
    REQUIRE(constraint.exceeds(expanded, reference, entry, exit));
}

TEST_CASE("BoundedUTurnCandidateSearch delegates audit and selects safely") {
    const isg::Vec2d entry(0, 0);
    const isg::Vec2d exit(4, 0);
    const isg::Vec2d entry_tangent(0, 1);
    const isg::Vec2d exit_tangent(0, -1);
    const isg::BezierCurve reference =
        isg::UTurnCurveInitializer().buildAligned(
            entry, entry_tangent, exit, exit_tangent,
            entry_tangent, 0.0, 1.0, 2.0, 2.0);
    const isg::BoundedUTurnCandidateSearch search;
    isg::BezierCurve rejected;
    const bool has_rejected = search.search(
        entry, entry_tangent, exit, exit_tangent, reference,
        [](const isg::BezierCurve&) {
            isg::BoundedUTurnCandidateAudit audit;
            audit.physical_violation = true;
            return audit;
        },
        rejected, 2.0, 2.0);
    REQUIRE_FALSE(has_rejected);

    int audited = 0;
    isg::BezierCurve selected;
    const bool found = search.search(
        entry, entry_tangent, exit, exit_tangent, reference,
        [&](const isg::BezierCurve&) {
            ++audited;
            isg::BoundedUTurnCandidateAudit audit;
            audit.sibling_crosses = 0;
            return audit;
        },
        selected, 2.0, 2.0);
    REQUIRE(found);
    REQUIRE(audited > 0);
    REQUIRE(selected.startPt().isApprox(entry));
    REQUIRE(selected.endPt().isApprox(exit));
    REQUIRE(selected.startTan().normalized().dot(entry_tangent) > 0.99);
    REQUIRE(selected.endTan().normalized().dot(exit_tangent) > 0.99);
}

TEST_CASE("PhysicalRepairCoordinator preserves repair order and U-turn fallback") {
    const isg::PhysicalRepairCoordinator coordinator;
    const isg::BezierCurve initial = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(3, 0), isg::Vec2d(4, 0));
    const isg::BezierCurve current = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 3),
        isg::Vec2d(3, 3), isg::Vec2d(4, 0));
    std::vector<std::string> calls;
    const isg::PhysicalRiskAuditor auditor =
        [&](const isg::BezierCurve& curve) {
            calls.push_back("audit");
            isg::PhysicalRiskSnapshot risk;
            const double height = curve.segs.front().ctrl[1].y();
            risk.boundary = height > 2.5;
            risk.obstacle = height > 0.5 && height <= 2.5;
            return risk;
        };
    const isg::PhysicalRepairAttempt boundary_repair =
        [&](const isg::BezierCurve&, isg::BezierCurve& repaired) {
            calls.push_back("boundary");
            repaired = cubic(
                isg::Vec2d(0, 0), isg::Vec2d(1, 2),
                isg::Vec2d(3, 2), isg::Vec2d(4, 0));
            return true;
        };
    const isg::PhysicalRepairAttempt obstacle_repair =
        [&](const isg::BezierCurve&, isg::BezierCurve& repaired) {
            calls.push_back("obstacle");
            repaired = initial;
            return true;
        };

    const isg::PhysicalRepairResult ordinary = coordinator.repair(
        initial, current, false, auditor,
        boundary_repair, obstacle_repair);
    REQUIRE(ordinary.boundary_repaired);
    REQUIRE_FALSE(ordinary.risk.physical());
    REQUIRE(ordinary.curve.segs.front().ctrl[1].y() == 0.0);
    REQUIRE(calls == std::vector<std::string>{
        "audit", "boundary", "audit", "obstacle", "audit"});

    calls.clear();
    const isg::PhysicalRepairResult uturn = coordinator.repair(
        initial, current, true, auditor,
        boundary_repair, obstacle_repair);
    REQUIRE_FALSE(uturn.boundary_repaired);
    REQUIRE_FALSE(uturn.risk.physical());
    REQUIRE(uturn.curve.segs.front().ctrl[1].y() == 0.0);
    REQUIRE(calls == std::vector<std::string>{"audit", "audit"});
}

TEST_CASE("FinalCurveAuditor preserves status and reason precedence") {
    const isg::FinalCurveAuditor auditor;
    isg::ConnectivityCurve curve;
    curve.violation.max_fence_overflow = 3.0;

    isg::FinalCurveAuditSnapshot clean;
    auditor.apply(clean, curve);
    REQUIRE(curve.status == isg::CurveStatus::OK);
    REQUIRE(curve.violation.reason.empty());
    REQUIRE(curve.violation.max_fence_overflow == 3.0);

    curve.violation.exempt_crosses.push_back(isg::Vec2d(1, 2));
    auditor.apply(clean, curve);
    REQUIRE(curve.status == isg::CurveStatus::WarnA2);

    isg::FinalCurveAuditSnapshot fence_violation;
    fence_violation.update_fence_overflow = true;
    fence_violation.max_fence_overflow = 0.30;
    fence_violation.fence_violation = true;
    auditor.apply(fence_violation, curve);
    REQUIRE(curve.status == isg::CurveStatus::Infeasible);
    REQUIRE(curve.violation.max_fence_overflow == 0.30);
    REQUIRE(curve.violation.reason == "curve leaves input intersection area");

    isg::FinalCurveAuditSnapshot violations;
    violations.obstacle_intersection = true;
    violations.self_intersection = true;
    violations.boundary_intersection = true;
    violations.uturn = true;
    violations.road_edge_clearance_violation = true;
    violations.ordinary_single_axis_violation = true;
    violations.update_fence_overflow = true;
    violations.max_fence_overflow = 0.25;
    violations.fence_violation = true;
    auditor.apply(violations, curve);
    REQUIRE(curve.status == isg::CurveStatus::Infeasible);
    REQUIRE(curve.violation.max_obstacle_penetration == 0.01);
    REQUIRE(curve.violation.max_fence_overflow == 0.25);
    REQUIRE(curve.violation.reason ==
            "ordinary single cubic control points leave endpoint direction axes");

    violations.ordinary_single_axis_violation = false;
    violations.fence_violation = false;
    auditor.apply(violations, curve);
    REQUIRE(curve.violation.reason == "curve violates RoadEdge clearance");
}

TEST_CASE("Final hard reports expose residual shape failures without hiding physical failures",
          "[joint_candidate][final_audit]") {
    using namespace isg;
    ConnectivityCurve curve;
    ConstraintResult shape;
    shape.id = "shape.ordinary.turn";
    shape.severity = ConstraintSeverity::Hard;
    shape.state = ConstraintState::Violated;
    shape.reason = "illegal turn arch";
    ConstraintReport report;
    report.results.push_back(shape);
    FinalCurveAuditor auditor;
    auditor.applyHardReport(report, curve);
    CHECK(curve.status == CurveStatus::Degraded);
    CHECK(curve.violation.reason.find(shape.id) != std::string::npos);
    const auto reason = curve.violation.reason;
    auditor.applyHardReport(report, curve);
    CHECK(curve.violation.reason == reason);
    auto boundary = shape;
    boundary.id = "physical.boundary";
    boundary.reason = "boundary crossing";
    report.results.push_back(boundary);
    auditor.applyHardReport(report, curve);
    CHECK(curve.status == CurveStatus::Infeasible);
    CHECK(curve.violation.reason.find(boundary.id) != std::string::npos);
    auditor.applyHardReport(ConstraintReport(), curve);
    CHECK(curve.status == CurveStatus::Infeasible);
    // 同簇发现不得把已有物理Infeasible覆盖为较轻的Degraded。
    curve.id = "a";
    ConnectivityCurve other;
    other.id = "b";
    std::vector<ConnectivityCurve> curves = {curve, other};
    FinalPairFinding finding;
    finding.id_a = "a"; finding.id_b = "b";
    FinalPairAuditor().apply({finding}, curves);
    CHECK(curves[0].status == CurveStatus::Infeasible);
    CHECK(curves[1].status == CurveStatus::Degraded);
}

TEST_CASE("RepairBudget preserves bounded global repair defaults") {
    const isg::RepairBudget budget;
    REQUIRE(budget.mode2_uturn_pair_passes == 2);
    REQUIRE(budget.mode2_uturn_pairs_per_pass == 4);
    REQUIRE(budget.shared_endpoint_pair_repairs == 20);
    REQUIRE(budget.early_straight_uturn_repairs == 4);
    REQUIRE(budget.final_straight_uturn_repairs == 6);
    REQUIRE(budget.pure_topology_passes == 3);
    REQUIRE(budget.pure_topology_repairs_per_pass == 6);
    REQUIRE(budget.shape_restores == 8);
    REQUIRE(budget.base_expression_passes == 1);
    REQUIRE(budget.pair_safe_passes == 3);
    // 与生产预算一致：四个共享端点转向阶段，加非共享转弯及共享近直行阶段。
    REQUIRE(budget.pair_safe_phases == 6);
    REQUIRE(budget.regeneration_passes == 1);
    REQUIRE(budget.regenerations_per_pass == 8);
}

TEST_CASE("RepairImpactClosureBuilder limits audit to constrained neighbors") {
    isg::CurvePair ab;
    ab.id_a = "a";
    ab.id_b = "b";
    isg::CurvePair bc;
    bc.id_a = "b";
    bc.id_b = "c";
    isg::CurvePair ad;
    ad.id_a = "a";
    ad.id_b = "d";
    ad.exempt = isg::CrossExemption::StructuralCross;
    const std::vector<isg::CurvePair> pairs{ab, bc, ad};

    const isg::RepairImpactClosure closure =
        isg::RepairImpactClosureBuilder().build(
            pairs, std::unordered_set<isg::ConnId>{"a"});
    REQUIRE(closure.pairs.size() == 1);
    REQUIRE(closure.curve_ids.size() == 2);
    REQUIRE(closure.curve_ids.count("a") == 1);
    REQUIRE(closure.curve_ids.count("b") == 1);
    REQUIRE(closure.curve_ids.count("c") == 0);
    REQUIRE(closure.curve_ids.count("d") == 0);
    REQUIRE(closure.neighbors.at("a") == std::vector<isg::ConnId>{"b"});
    REQUIRE(closure.neighbors.at("b") == std::vector<isg::ConnId>{"a"});

    const auto neighbors = isg::RepairImpactClosureBuilder().neighbors(
        pairs, std::unordered_set<isg::ConnId>{"a", "b", "c"});
    REQUIRE(neighbors.at("a") == std::vector<isg::ConnId>{"b"});
    REQUIRE(neighbors.at("b") ==
            std::vector<isg::ConnId>{"a", "c"});
    REQUIRE(neighbors.at("c") == std::vector<isg::ConnId>{"b"});
    REQUIRE(neighbors.count("d") == 0);
}

TEST_CASE("AtomicCurvePatch commits all prepared curves or none") {
    std::vector<isg::ConnectivityCurve> results(2);
    results[0].id = "a";
    results[1].id = "b";
    const isg::BezierCurve original_a = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(2, 0), isg::Vec2d(3, 0));
    const isg::BezierCurve original_b = cubic(
        isg::Vec2d(0, 1), isg::Vec2d(1, 1),
        isg::Vec2d(2, 1), isg::Vec2d(3, 1));
    results[0].curve.reset(new isg::BezierCurve(original_a));
    results[1].curve.reset(new isg::BezierCurve(original_b));

    const isg::BezierCurve replacement_a = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 2),
        isg::Vec2d(2, 2), isg::Vec2d(3, 0));
    const isg::BezierCurve replacement_b = cubic(
        isg::Vec2d(0, 1), isg::Vec2d(1, 3),
        isg::Vec2d(2, 3), isg::Vec2d(3, 1));
    int prepared = 0;
    const isg::CurvePatchPreparer prepare =
        [&](isg::ConnectivityCurve& result, const isg::BezierCurve& curve) {
            ++prepared;
            result.curve.reset(new isg::BezierCurve(curve));
            result.status = isg::CurveStatus::WarnA2;
        };

    const bool committed = isg::AtomicCurvePatch().apply(
        std::vector<isg::CurvePatchEntry>{
            isg::CurvePatchEntry{"a", replacement_a},
            isg::CurvePatchEntry{"b", replacement_b}},
        results, prepare);
    REQUIRE(committed);
    REQUIRE(prepared == 2);
    REQUIRE(results[0].curve->segs.front().ctrl[1].y() == 2.0);
    REQUIRE(results[1].curve->segs.front().ctrl[1].y() == 3.0);
    REQUIRE(results[0].status == isg::CurveStatus::WarnA2);
    REQUIRE(results[1].status == isg::CurveStatus::WarnA2);

    prepared = 0;
    const bool rejected = isg::AtomicCurvePatch().apply(
        std::vector<isg::CurvePatchEntry>{
            isg::CurvePatchEntry{"a", original_a},
            isg::CurvePatchEntry{"missing", original_b}},
        results, prepare);
    REQUIRE_FALSE(rejected);
    REQUIRE(prepared == 0);
    REQUIRE(results[0].curve->segs.front().ctrl[1].y() == 2.0);
    REQUIRE(results[1].curve->segs.front().ctrl[1].y() == 3.0);
}

TEST_CASE("FinalPairAuditor audits every applicable pair and maps severity") {
    std::vector<isg::ConnectivityCurve> results(3);
    results[0].id = "a";
    results[1].id = "b";
    results[2].id = "c";
    const isg::BezierCurve curve = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(2, 0), isg::Vec2d(3, 0));
    for (auto& result : results)
        result.curve.reset(new isg::BezierCurve(curve));

    isg::CurvePair ab;
    ab.id_a = "a";
    ab.id_b = "b";
    ab.exempt = isg::CrossExemption::ObstacleCross;
    isg::CurvePair bc;
    bc.id_a = "b";
    bc.id_b = "c";
    isg::CurvePair ac;
    ac.id_a = "a";
    ac.id_b = "c";
    ac.exempt = isg::CrossExemption::StructuralCross;
    int audited = 0;
    const isg::FinalPairViolationDetector detector =
        [&](const isg::CurvePair&, const isg::BezierCurve&,
            const isg::BezierCurve&, isg::Vec2d& location) {
            ++audited;
            location = isg::Vec2d(audited, -audited);
            return true;
        };

    const isg::FinalPairAuditor auditor;
    const std::vector<isg::FinalPairFinding> findings = auditor.audit(
        std::vector<isg::CurvePair>{ab, bc, ac}, results, detector);
    REQUIRE(audited == 2);
    REQUIRE(findings.size() == 2);
    REQUIRE(findings[0].id_a == "a");
    REQUIRE(findings[1].id_b == "c");

    auditor.apply(findings, results);
    REQUIRE(results[0].status == isg::CurveStatus::WarnA2);
    REQUIRE(results[1].status == isg::CurveStatus::Degraded);
    REQUIRE(results[2].status == isg::CurveStatus::Degraded);
    REQUIRE(results[0].violation.exempt_crosses.size() == 1);
    REQUIRE(results[1].violation.exempt_crosses.size() == 2);
    REQUIRE(results[2].violation.exempt_crosses.size() == 1);
}

TEST_CASE("IntersectionIO string roundtrip preserves domain references") {
    isg::IntersectionInput input;
    input.id = "roundtrip";
    input.mode = 2;
    input.lanes.push_back(lane("entry", isg::Vec3d(0, -10, 2), isg::Vec3d(0, 0, 3)));
    isg::Connectivity connection;
    connection.id = "connection";
    connection.entry_lane_id = "entry";
    connection.enterGroupId = "group-entry";
    input.connectivities.push_back(connection);

    const isg::IntersectionInput decoded = isg::IntersectionIO::fromJsonString(
        isg::IntersectionIO::toJsonString(input));
    REQUIRE(decoded.id == input.id);
    REQUIRE(decoded.mode == input.mode);
    REQUIRE(decoded.lanes.front().geometry.points.back().z() == 3.0);
    REQUIRE(decoded.connectivities.front().enterGroupId == "group-entry");
}

TEST_CASE("CurveSampling preserves sibling metadata and exempt sampling policy") {
    isg::SiblingCurve regular;
    regular.id = "regular";
    regular.curve = cubic(
        isg::Vec2d(0, 0), isg::Vec2d(1, 0),
        isg::Vec2d(2, 0), isg::Vec2d(3, 0));
    regular.expected_side = 1;
    regular.ref_perp = isg::Vec2d(0, 1);
    regular.shared_endpoint = true;
    isg::SiblingCurve exempt = regular;
    exempt.id = "exempt";
    exempt.exempt_a1 = true;

    const auto sampled = isg::sampleSiblingsForIntersections(
        std::vector<isg::SiblingCurve>{regular, exempt}, 8, false);
    REQUIRE(sampled.size() == 2);
    REQUIRE_FALSE(sampled[0].sampled.pts.empty());
    REQUIRE(sampled[0].expected_side == 1);
    REQUIRE(sampled[0].ref_perp.isApprox(isg::Vec2d(0, 1)));
    REQUIRE(sampled[0].shared_endpoint);
    REQUIRE(sampled[1].sampled.pts.empty());
    REQUIRE(sampled[1].exempt_a1);
}

TEST_CASE("UTurnMultiConstraintSearch delegates audits and preserves endpoint G1") {
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d t0(1, 0);
    const isg::Vec2d p1(0, 4);
    const isg::Vec2d t1(-1, 0);
    const isg::BezierCurve reference = isg::UTurnCurveInitializer().buildAligned(
        p0, t0, p1, t1, isg::Vec2d(0, 1), 0.0);
    int samples = 0;
    int audits = 0;
    isg::UTurnSearchBackend backend;
    backend.sample = [&](const isg::BezierCurve& curve) {
        ++samples;
        return isg::sampleCurveForIntersections(curve);
    };
    backend.sibling_cross_count = [&](const isg::BezierCurve&) {
        ++audits;
        return 0;
    };
    backend.obstacle_penalty = [](const isg::BezierCurve&) { return 0.0; };
    backend.boundary_penalty = [](const isg::BezierCurve&) { return 0.0; };
    backend.endpoint_side_violation = [](const isg::SampledCurve&) { return 0.0; };

    isg::IntersectionInput input;
    input.area.is_rough = true;
    const isg::UTurnSolverResult result = isg::UTurnMultiConstraintSearch().search(
        p0, t0, p1, t1, input, {}, reference, backend, 0.0, 0.0);
    REQUIRE(std::isfinite(result.cost));
    REQUIRE_FALSE(result.curve.empty());
    REQUIRE(samples > 0);
    REQUIRE(audits == samples);
    REQUIRE(result.curve.startTan().normalized().dot(t0) > 0.99);
    REQUIRE(result.curve.endTan().normalized().dot(t1) > 0.99);
}

TEST_CASE("UTurnShape recognizes segmented leads and crosswalk clearance") {
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d t0(1, 0);
    const isg::Vec2d p1(0, 4);
    const isg::Vec2d t1(-1, 0);
    const isg::BezierCurve curve = isg::UTurnCurveInitializer().buildSegmented(
        p0, t0, p1, t1, 1.0, 1.0, 2.0 / 3.0);
    REQUIRE(curve.numSegments() == 3);
    REQUIRE(isg::segmentLooksStraight(curve.segs.front()));
    REQUIRE(isg::segmentLooksStraight(curve.segs.back()));
    REQUIRE(isg::curveLooksUTurnForClusterExemption(curve));
    REQUIRE(isg::segmentedUTurnMiddleArcLooksRound(curve, t0));
    REQUIRE(isg::segmentedUTurnMiddleArcClearsCrosswalks(curve, {}));
}

TEST_CASE("SegmentedUTurnCandidateSearch delegates hard audits") {
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d t0(1, 0);
    const isg::Vec2d p1(0, 4);
    const isg::Vec2d t1(-1, 0);
    isg::BezierCurve curve = isg::UTurnCurveInitializer().buildAligned(
        p0, t0, p1, t1, isg::Vec2d(0, 1), 0.0);
    isg::IntersectionInput input;
    input.area.is_rough = true;
    int audits = 0;
    const isg::SegmentedUTurnAuditor auditor =
        [&](const isg::BezierCurve&, bool) {
            ++audits;
            return isg::SegmentedUTurnAudit();
        };
    const bool found = isg::SegmentedUTurnCandidateSearch().search(
        p0, t0, p1, t1, input, {}, auditor, false, curve, 1.0, 1.0);
    REQUIRE(found);
    REQUIRE(audits > 1);
    REQUIRE(curve.numSegments() == 3);
    REQUIRE(curve.startTan().normalized().dot(t0) > 0.99);
    REQUIRE(curve.endTan().normalized().dot(t1) > 0.99);
}

TEST_CASE("singleCubicSignedEndCurvature orders a shared-endpoint fan-out") {
    // 共享端点与共享端点切向的一族单段三次曲线，其端点邻域左右次序完全由
    // 有符号端点曲率决定；本例验证符号语义、闭式解和"h0 单调不足以定序"。
    const isg::Vec2d p0(0, 0);
    const isg::Vec2d t0(1, 0);
    const isg::Vec2d p1(20, 10);       // 远端在进入切向左侧
    const isg::Vec2d t1 = isg::Vec2d(1, 1).normalized();
    auto make = [&](double h0, double h1) {
        isg::BezierSegment seg;
        seg.ctrl[0] = p0;
        seg.ctrl[1] = p0 + t0 * h0;
        seg.ctrl[2] = p1 - t1 * h1;
        seg.ctrl[3] = p1;
        isg::BezierCurve c;
        c.segs.push_back(seg);
        return c;
    };
    // 左偏的曲线转入率为正，直线为零。
    REQUIRE(isg::singleCubicSignedEndCurvature(make(6.0, 6.0), true) > 0.0);
    const isg::Vec2d chord = p1 - p0;
    isg::BezierSegment line;
    line.ctrl[0] = p0;
    line.ctrl[1] = p0 + 0.25 * chord;
    line.ctrl[2] = p0 + 0.75 * chord;
    line.ctrl[3] = p1;
    isg::BezierCurve straight;
    straight.segs.push_back(line);
    REQUIRE(std::abs(isg::singleCubicSignedEndCurvature(straight, true)) < 1e-12);

    // 闭式解 kappa0 = (2/3)*(cross(T0,chord) - h1*cross(T0,T1)) / h0^2。
    const double h0 = 5.0, h1 = 7.0;
    const double expected = (2.0 / 3.0) *
        (isg::cross2d(t0, chord) - h1 * isg::cross2d(t0, t1)) / (h0 * h0);
    REQUIRE(std::abs(isg::singleCubicSignedEndCurvature(make(h0, h1), true) -
                     expected) < 1e-9);

    // 尾把手相同时，共享侧把手 h0 单调即可定序（h0 越短转入越急）。
    const double ka = isg::singleCubicSignedEndCurvature(make(5.0, 2.0), true);
    const double kb = isg::singleCubicSignedEndCurvature(make(6.0, 2.0), true);
    REQUIRE(ka > kb);
    // 但尾把手独立选取即可把这一次序翻转：h0 仍是 5 < 6，转入率却反过来。
    // 这正是逐对比较共享侧把手投影无法表达扇出总序的原因。
    const double k_short_h0 = isg::singleCubicSignedEndCurvature(
        make(5.0, 6.0), true);
    const double k_long_h0 = isg::singleCubicSignedEndCurvature(
        make(6.0, 0.5), true);
    REQUIRE(k_short_h0 < k_long_h0);

    // 尾端点侧的语义与首端点一致：值越大越偏向该端点切向的左侧。
    const isg::BezierCurve c = make(6.0, 6.0);
    REQUIRE(isg::singleCubicSignedEndCurvature(c, false) < 0.0);
    REQUIRE(std::abs(isg::singleCubicSignedEndCurvature(isg::BezierCurve(), true))
            < 1e-12);
}

// ── 围栏（粗糙路口面）越界判定 ────────────────────────────────────────────────
// 粗糙路口面的外环是从各进出口车道端头连出来的，所以外环恰好穿过每条曲线的连接点。
// 由此产生两类不可归因于生成器的"越界"，必须与真实外溢分开（见 fence_check.h）。
namespace {

isg::Polygon2d makeSquareFence() {
    isg::Polygon2d fence;
    fence.outer = {isg::Vec2d(0, 0), isg::Vec2d(100, 0), isg::Vec2d(100, 100),
                   isg::Vec2d(0, 100)};
    return fence;
}

// 底边中段被切掉一块（y=0 抬到 y=5），用来构造"面本身不含两连接点之间直线弦"的情形，
// 即粗糙面把转角切掉的等价几何。
isg::Polygon2d makeNotchedFence() {
    isg::Polygon2d fence;
    fence.outer = {isg::Vec2d(0, 0),   isg::Vec2d(30, 0),   isg::Vec2d(30, 5),
                   isg::Vec2d(70, 5),  isg::Vec2d(70, 0),   isg::Vec2d(100, 0),
                   isg::Vec2d(100, 100), isg::Vec2d(0, 100)};
    return fence;
}

isg::BezierCurve makeCubic(const isg::Vec2d& p0, const isg::Vec2d& c1,
                           const isg::Vec2d& c2, const isg::Vec2d& p1) {
    isg::BezierCurve curve;
    isg::BezierSegment seg;
    seg.ctrl = {p0, c1, c2, p1};
    curve.segs.push_back(seg);
    return curve;
}

}  // namespace

TEST_CASE("fence exemption separates connection-point rounding from real overflow",
          "[fence][constraint]") {
    const isg::Polygon2d fence = makeSquareFence();
    const isg::Vec2d p0(10, -0.0005);   // 连接点本身，毫米级落在外环外侧
    const isg::Vec2d p1(90, 3.0);

    // 一、连接点本身：生成器自由度为零，允许量到 kFenceEndpointOutsideTol。
    REQUIRE(isg::fenceOutsideIsConnectionPointRounding(fence, p0, p0, p1));
    // 但"车道端点被数据放在面外很远"仍要报出来。
    const isg::Vec2d far_ep(10, -0.20);
    REQUIRE_FALSE(isg::fenceOutsideIsConnectionPointRounding(fence, far_ep, far_ep, p1));

    // 二、连接点近侧贴外环的一小段：允许量收紧到 kFenceConnectionRoundingTol。
    //     实测 sps 加密后会在此处多打出 0.23mm 一点（intersection_cross 61）。
    REQUIRE(isg::fenceOutsideIsConnectionPointRounding(
        fence, isg::Vec2d(10.04, -0.00023), p0, p1));
    // 同一位置但深 10mm，已超出坐标舍入尺度，不豁免。
    REQUIRE_FALSE(isg::fenceOutsideIsConnectionPointRounding(
        fence, isg::Vec2d(10.04, -0.010), p0, p1));
    // 跨度之外的真实中段外溢不豁免，哪怕只有 3.7mm（intersection_cross 65 实测值）。
    REQUIRE_FALSE(isg::fenceOutsideIsConnectionPointRounding(
        fence, isg::Vec2d(11.9, -0.0037), p0, p1));
}

TEST_CASE("curveInsideFence tolerates endpoint rounding but not interior overflow",
          "[fence][constraint]") {
    const isg::Polygon2d fence = makeSquareFence();
    // 首尾连接点各外溢 0.5mm，中段整体在面内：判为面内。
    const isg::BezierCurve clean = makeCubic(
        isg::Vec2d(10, -0.0005), isg::Vec2d(30, 10), isg::Vec2d(70, 10),
        isg::Vec2d(90, -0.0005));
    CHECK(isg::curveInsideFence(clean, fence, 25));
    CHECK(isg::curveInsideFence(clean, fence, 64));   // 审计用密度
    CHECK(isg::curveInsideFence(clean, fence, 160));  // 加密也不应翻结论
    CHECK(isg::curveFenceOverflow(clean, fence, 160) == 0.0);

    // 同样的端点，但中段压到外环之外：必须报出。
    const isg::BezierCurve dipping = makeCubic(
        isg::Vec2d(10, -0.0005), isg::Vec2d(30, -0.02), isg::Vec2d(70, -0.02),
        isg::Vec2d(90, -0.0005));
    CHECK_FALSE(isg::curveInsideFence(dipping, fence, 64));
    CHECK(isg::curveFenceOverflow(dipping, fence, 160) > 0.005);
}

TEST_CASE("fence overflow forced by the face is separated from shape defects",
          "[fence][constraint]") {
    const isg::Polygon2d fence = makeNotchedFence();
    const isg::Vec2d p0(20, 1), p1(80, 1);
    // 面本身不含两连接点之间的直线弦：缺口底面在 y=5，弦却走 y=1。
    const double chord = isg::fenceChordOverflow(fence, p0, p1, 160);
    REQUIRE(chord > 3.9);

    // 绕到缺口上方：完全在面内，不产生任何外溢。
    const isg::BezierCurve over = makeCubic(p0, isg::Vec2d(30, 20),
                                            isg::Vec2d(70, 20), p1);
    CHECK(isg::curveInsideFence(over, fence, 64));

    // 贴着弦走：外溢不超过弦强制的下限，归因于面画小了。
    const isg::BezierCurve along = makeCubic(p0, isg::Vec2d(35, 1),
                                             isg::Vec2d(65, 1), p1);
    const double along_out = isg::curveFenceOverflow(along, fence, 160);
    CHECK_FALSE(isg::curveInsideFence(along, fence, 64));
    CHECK(isg::fenceOverflowForcedByFace(along_out, chord));

    // 比直连还差：越过底边继续向外，超出弦强制下限，属形态缺陷。
    const isg::BezierCurve below = makeCubic(p0, isg::Vec2d(35, -6),
                                             isg::Vec2d(65, -6), p1);
    const double below_out = isg::curveFenceOverflow(below, fence, 160);
    CHECK(below_out > chord + 1.0);
    CHECK_FALSE(isg::fenceOverflowForcedByFace(below_out, chord));
}

// 共同模板必须由几何决定，与输入顺序及坐标系无关；端点和三处G1均为硬契约。
TEST_CASE("straight family common template preserves geometry and ordering",
          "[straight_family_template][generation][shape]") {
    using namespace isg;
    std::vector<StraightFamilyFrame> frames;
    for (double x : {-4.0, 0.0, 4.0})
        frames.push_back({Vec2d(0, 0), Vec2d(0, 1), Vec2d(x, 100), Vec2d(0, 1)});
    const auto curves = buildStraightFamilyWaypointTemplate(frames, .28, 3, .24, .24);
    REQUIRE(curves.size() == 3);
    CHECK(straightFamilyCrossSectionsOrdered(curves, Vec2d(0, 1)));
    for (std::size_t i = 0; i < curves.size(); ++i) {
        const auto& c = curves[i];
        REQUIRE(c.numSegments() == 2);
        CHECK((c.startPt() - frames[i].start).norm() < 1e-9);
        CHECK((c.endPt() - frames[i].end).norm() < 1e-9);
        CHECK(c.startTan().normalized().dot(frames[i].start_tangent) > .999999);
        CHECK(c.endTan().normalized().dot(frames[i].end_tangent) > .999999);
        CHECK(c.segs[0].evalDeriv1(1).normalized().dot(
            c.segs[1].evalDeriv1(0).normalized()) > .999999);
        CHECK_FALSE(curveSelfIntersectsBusiness(c, .15));
    }
    for (std::size_t i = 0; i < curves.size(); ++i)
        for (std::size_t j = i + 1; j < curves.size(); ++j)
            CHECK_FALSE(curvesIntersectBusiness(curves[i], curves[j], .15));
    const auto rotate = [](const Vec2d& p) { return Vec2d(-p.y(), p.x()); };
    const Vec2d shift(125, -37);
    auto transformed = frames;
    std::reverse(transformed.begin(), transformed.end());
    for (auto& f : transformed) {
        f.start = rotate(f.start) + shift; f.end = rotate(f.end) + shift;
        f.start_tangent = rotate(f.start_tangent); f.end_tangent = rotate(f.end_tangent);
    }
    const auto moved = buildStraightFamilyWaypointTemplate(transformed, .28, 3, .24, .24);
    REQUIRE(moved.size() == 3);
    CHECK(straightFamilyCrossSectionsOrdered(moved, Vec2d(-1, 0)));
    for (std::size_t i = 0; i < moved.size(); ++i)
        for (int s = 0; s < 2; ++s)
            for (int k = 0; k < 4; ++k)
                CHECK((moved[i].segs[s].ctrl[k] -
                    (rotate(curves[2 - i].segs[s].ctrl[k]) + shift)).norm() < 1e-8);
}

TEST_CASE("straight family template rejects incompatible frames and reversed fan",
          "[straight_family_template][generation][cluster]") {
    using namespace isg;
    std::vector<StraightFamilyFrame> frames = {
        {Vec2d(0, 0), Vec2d(0, 1), Vec2d(-4, 100), Vec2d(0, 1)},
        {Vec2d(0, 0), Vec2d(0, 1), Vec2d(4, 100), Vec2d(0, 1)}};
    auto bad = frames;
    bad[1].start.x() = 1;
    CHECK(buildStraightFamilyWaypointTemplate(bad, .28, 3, .24, .24).empty());
    bad = frames; bad[1].end_tangent = Vec2d(1, 0);
    CHECK(buildStraightFamilyWaypointTemplate(bad, .28, 3, .24, .24).empty());
    auto curves = buildStraightFamilyWaypointTemplate(frames, .28, 3, .24, .24);
    REQUIRE(curves.size() == 2);
    // 交换中间断面而保留出口序，明确制造先反序后交叉的族，必须拒绝。
    for (int k : {2, 3}) std::swap(curves[0].segs[0].ctrl[k], curves[1].segs[0].ctrl[k]);
    for (int k : {0, 1}) std::swap(curves[0].segs[1].ctrl[k], curves[1].segs[1].ctrl[k]);
    CHECK_FALSE(straightFamilyCrossSectionsOrdered(curves, Vec2d(0, 1)));
}

// 用户要求：同入口避让直行固定P1，P2有序展开，控制链及局部间距均不能失衡。
TEST_CASE("avoidance straight family keeps a shared handle and balanced local spread",
          "[straight_family_template][fan-gates][shape]") {
    using namespace isg;
    std::vector<StraightFamilyFrame> frames;
    for(double x:{-4.,0.,4.})frames.push_back({{0,0},{0,1},{x,100},{0,1}});
    const auto curves=buildStraightFamilyWaypointTemplate(frames,.25,2,.30,.25);
    REQUIRE(curves.size()==3);CHECK(straightFamilyEntrySpreadBalanced(curves));
    for(std::size_t i=0;i<3;++i)for(std::size_t j=i+1;j<3;++j) {
        CHECK((curves[i].segs[0].ctrl[1]-curves[j].segs[0].ctrl[1]).norm()<1e-10);
        CHECK(straightFamilyEntryPairCompatible(curves[i],curves[j]));
        CHECK_FALSE(straightFamilyControlChainsCross(curves[i],curves[j]));
    }
    auto uneven=curves;uneven[1].segs[0].ctrl[1].y()+=1.;
    CHECK_FALSE(straightFamilyEntrySpreadBalanced(uneven));
    uneven=curves;
    for(int k:{2,3})uneven[1].segs[0].ctrl[k]+=.27*(frames[2].end-frames[0].end);
    for(int k:{0,1})uneven[1].segs[1].ctrl[k]+=.27*(frames[2].end-frames[0].end);
    CHECK_FALSE(straightFamilyEntrySpreadBalanced(uneven));
    auto mixed=curves;BezierSegment single;
    single.ctrl={{frames[1].start,curves[1].segs[0].ctrl[1],{0,60},frames[1].end}};
    mixed[1].segs={single};
    CHECK_FALSE(straightFamilyEntrySpreadBalanced(mixed));
    CHECK_FALSE(straightFamilyEntrySpreadBalanced({}));
    auto crossing=curves;
    crossing[0].segs[0].ctrl[2]={-3,10};crossing[0].segs[0].ctrl[3]={3,20};
    crossing[1].segs[0].ctrl[2]={3,10};crossing[1].segs[0].ctrl[3]={-3,20};
    CHECK(straightFamilyControlChainsCross(crossing[0],crossing[1]));
    // 旋转/平移及输入次序不影响左右序和归一化局部间距。
    auto moved=curves;std::reverse(moved.begin(),moved.end());
    for(auto& c:moved)for(auto& s:c.segs)for(auto& p:s.ctrl)p=Vec2d(-p.y(),p.x())+Vec2d(130,-40);
    CHECK(straightFamilyEntrySpreadBalanced(moved));
}

TEST_CASE("straight minimum representation audits the complete avoidance family shape",
          "[straight_family_template][fan-gates][shape]") {
    using namespace isg;
    IntersectionInput input;Lane entry;entry.id="in";entry.geometry.points={{0,-5},{0,0}};input.lanes={entry};
    std::vector<StraightFamilyFrame> frames;
    for(int i=0;i<3;++i) {
        const double x=4.*(i-1);Lane lane;lane.id="out"+std::to_string(i);lane.geometry.points={{x,100},{x,105}};
        input.lanes.push_back(lane);Connectivity c;c.id=lane.id;c.entry_lane_id="in";c.exit_lane_id=lane.id;
        c.exitGroupId="out";c.turn_type=ConnTurnType::Straight;input.connectivities.push_back(c);
        frames.push_back({{0,0},{0,1},{x,100},{0,1}});
    }
    const auto curves=buildStraightFamilyWaypointTemplate(frames,.25,2,.30,.25);
    SceneContext scene(input);GenerationState state;
    for(std::size_t i=0;i<3;++i)state.accepted_curves[input.connectivities[i].id]=curves[i];
    auto ctx=CurveGenerationContextBuilder().build(scene,input.connectivities[1]);
    ctx.profile.check_ordinary_min_segments=true;
    CHECK(evaluateOrdinaryShape(curves[1],ctx,state).state!=ConstraintState::Violated);
    BezierCurve single;BezierSegment s;s.ctrl={{{0,0},curves[1].segs[0].ctrl[1],{0,60},{0,100}}};single.segs={s};
    CHECK(evaluateOrdinaryShape(single,ctx,state).state==ConstraintState::Violated);
    input.connectivities[2].fixed_shape=true;
    CHECK_FALSE(usesStraightEntryFamilyContract(input,input.connectivities[0]));
}

// 两两均兼容不代表三元形态约束成立；叶节点拒绝后必须继续最低成本层搜索。
TEST_CASE("joint search continues after a complete family shape rejects a pairwise solution",
          "[joint_candidate][fan-gates][shape]") {
    using namespace isg;
    const std::vector<std::size_t> sizes={2,2,2};
    const std::vector<std::pair<std::size_t,std::size_t>> edges={{0,1},{1,2},{0,2}};
    const std::vector<std::vector<std::size_t>> costs={{0,1},{0,1},{0,1}};
    int rejected=0;
    const auto result=searchJointCandidatesByCost(sizes,edges,[](std::size_t,std::size_t,std::size_t,std::size_t){return false;},
        costs,1000,100.,[&](const std::vector<std::size_t>& selected) {
            const bool valid=selected==std::vector<std::size_t>({1,0,1});
            if(!valid)++rejected;return valid;
        });
    CHECK(result.status==JointSearchStatus::Solved);CHECK(result.selected==std::vector<std::size_t>({1,0,1}));
    CHECK(result.selected_cost==2);CHECK(rejected>0);
    const auto impossible=searchJointCandidatesByCost(sizes,edges,[](std::size_t,std::size_t,std::size_t,std::size_t){return false;},
        costs,1000,100.,[](const std::vector<std::size_t>&){return false;});
    CHECK(impossible.status==JointSearchStatus::CandidateDomainExhausted);
    CHECK(impossible.selected.empty());
}

TEST_CASE("Joint candidate search moves cross-endpoint blockers in one selection",
          "[joint_candidate][cluster]") {
    using namespace isg;
    // 三条曲线的现状均为0；只换一条会碰邻居，三条同时选1才可行。
    // 单元素域模拟固定形态，不能因跨端点搜索而撤销保护。
    const std::vector<std::size_t> sizes = {2, 2, 2, 1};
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {1, 2}, {2, 0}, {2, 3}};
    const auto result = searchJointCandidates(sizes, edges,
        [](std::size_t a, std::size_t ai, std::size_t b, std::size_t bi) {
            if (b == 3) return ai == 0;
            (void)a;
            return ai != bi;
        });
    REQUIRE(result.status == JointSearchStatus::Solved);
    CHECK(result.selected == std::vector<std::size_t>{1, 1, 1, 0});
}

TEST_CASE("Joint candidate search checks neighbours together and distinguishes its limits",
          "[joint_candidate][cluster]") {
    using namespace isg;
    // 奇环两色问题逐对都有支持，但没有全体兼容组合；不能只检查星形支持。
    const std::vector<std::size_t> sizes = {2, 2, 2};
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {1, 2}, {2, 0}};
    const auto incompatible = [](std::size_t, std::size_t ai,
                                 std::size_t, std::size_t bi) { return ai == bi; };
    const auto exhausted = searchJointCandidates(sizes, edges, incompatible);
    CHECK(exhausted.status == JointSearchStatus::CandidateDomainExhausted);
    CHECK(exhausted.selected.empty());
    const auto limited = searchJointCandidates(sizes, edges, incompatible, 0);
    CHECK(limited.status == JointSearchStatus::BudgetExhausted);
    CHECK(limited.selected.empty());
    const auto empty = searchJointCandidates({2, 0}, {{0, 1}}, incompatible);
    CHECK(empty.status == JointSearchStatus::CandidateDomainExhausted);
    CHECK(empty.selected.empty());
}

TEST_CASE("Joint residual supports survive domain pruning and branch rollback",
          "[joint_candidate][cluster]") {
    using namespace isg;
    // 独立枚举四变量全部81种组合，对照含奇环、单元素域和成本剪枝的
    // 多组兼容表，防止残留支撑在兄弟分支间被误用而产生漏解或非法解。
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {1, 2}, {2, 0}, {2, 3}, {0, 3}};
    unsigned int rng = 97131;
    for (int trial = 0; trial < 80; ++trial) {
        std::vector<std::size_t> sizes = {3, 3, 3, trial % 3 == 0 ? 1u : 3u};
        std::vector<std::vector<bool>> blocked(edges.size(), std::vector<bool>(9));
        for (auto& table : blocked)
            for (std::size_t k = 0; k < table.size(); ++k) {
                rng = rng * 1664525u + 1013904223u;
                table[k] = (rng >> 24) < 145;
            }
        std::vector<std::vector<std::size_t>> costs = {{0, 1, 2}, {2, 0, 1},
                                                     {1, 2, 0}, {0, 1, 2}};
        costs[3].resize(sizes[3]);
        const auto forbidden = [&](std::size_t a, std::size_t ai,
                                   std::size_t b, std::size_t bi) {
            for (std::size_t e = 0; e < edges.size(); ++e)
                if (edges[e] == std::make_pair(a, b)) return bool(blocked[e][3 * ai + bi]);
            return false;
        };
        std::size_t best = 100;
        for (std::size_t a = 0; a < sizes[0]; ++a)
            for (std::size_t b = 0; b < sizes[1]; ++b)
                for (std::size_t c = 0; c < sizes[2]; ++c)
                    for (std::size_t d = 0; d < sizes[3]; ++d) {
                        const std::vector<std::size_t> values = {a, b, c, d};
                        bool valid = true;
                        for (const auto& edge : edges)
                            valid = valid && !forbidden(edge.first, values[edge.first],
                                                       edge.second, values[edge.second]);
                        if (valid) best = std::min(best, costs[0][a] + costs[1][b] +
                                                  costs[2][c] + costs[3][d]);
                    }
        const auto result = searchJointCandidatesByCost(sizes, edges, forbidden, costs);
        INFO("trial=" << trial << " exhaustive best=" << best);
        REQUIRE(result.status == (best < 100 ? JointSearchStatus::Solved :
                                   JointSearchStatus::CandidateDomainExhausted));
        if (best == 100) continue;
        REQUIRE(result.selected.size() == sizes.size());
        CHECK(result.selected_cost == best);
        for (const auto& edge : edges)
            CHECK_FALSE(forbidden(edge.first, result.selected[edge.first],
                                  edge.second, result.selected[edge.second]));
    }
}

TEST_CASE("Motor hard audit checks endpoint positions and lane tangents",
          "[joint_candidate][g1][final_audit]") {
    using namespace isg;
    IntersectionInput input;
    SceneContext scene(input);
    Connectivity conn;
    conn.id = "endpoint-audit";
    CurveGenerationContext context;
    context.scene = &scene; context.connectivity = &conn;
    context.entry = {Vec2d(0, 0), Vec2d(1, 0)};
    context.exit = {Vec2d(10, 10), Vec2d(0, 1)};
    context.profile.check_g1 = true;
    const auto good = cubic(Vec2d(0, 0), Vec2d(4, 0), Vec2d(10, 6), Vec2d(10, 10));
    ConstraintEvaluator evaluator;
    REQUIRE_FALSE(evaluator.evaluate(good, context, GenerationState()).hasHardViolation());
    auto displaced = good;
    for (auto& point : displaced.segs[0].ctrl) point.x() += 0.2;
    const auto wrong_position = evaluator.evaluate(displaced, context, GenerationState());
    CHECK(std::any_of(wrong_position.results.begin(), wrong_position.results.end(),
        [](const ConstraintResult& result) { return result.id == "geometry.endpoints"; }));
    auto reversed = good;
    reversed.segs[0].ctrl[2] = Vec2d(10, 14);
    const auto wrong_direction = evaluator.evaluate(reversed, context, GenerationState());
    CHECK(std::any_of(wrong_direction.results.begin(), wrong_direction.results.end(),
        [](const ConstraintResult& result) { return result.id == "shape.endpoint_g1"; }));
}

TEST_CASE("Reference channel interpolates both endpoint offsets and preserves exact G1",
          "[joint_candidate][shape]") {
    using namespace isg;
    BezierCurve reference;
    BezierSegment segment;
    segment.ctrl = {{Vec2d(0, 0), Vec2d(6, 0), Vec2d(10, 4), Vec2d(10, 10)}};
    reference.segs = {segment};
    const Vec2d start(-2, 0), t0(1, 0), end(10, 12), t1(0, 1);
    const auto curve = buildReferenceChannelCandidate(reference, start, t0,
        end, t1, 0.5, 0.4, 0.3);
    REQUIRE(curve.numSegments() == 2);
    CHECK((curve.startPt() - start).norm() < 1e-12);
    CHECK((curve.endPt() - end).norm() < 1e-12);
    CHECK(curve.startTan().normalized().dot(t0) > 1 - 1e-12);
    CHECK(curve.endTan().normalized().dot(t1) > 1 - 1e-12);
    CHECK((curve.segs[0].ctrl[3] - curve.segs[1].ctrl[0]).norm() < 1e-12);
    CHECK(curve.segs[0].evalDeriv1(1).normalized().dot(
        curve.segs[1].evalDeriv1(0).normalized()) > 1 - 1e-12);
    const auto offset_curve = buildReferenceChannelCandidate(
        reference, start, t0, end, t1, 0.5, 0.0, 0.3);
    REQUIRE(offset_curve.numSegments() == 2);
    const Vec2d expected_knot = reference.evaluate(0.5) +
        0.5 * (start - reference.startPt()) +
        0.5 * (end - reference.endPt());
    CHECK((offset_curve.segs[0].ctrl[3] - expected_knot).norm() < 1e-12);
    const auto waypoint_shifted = offsetTwoSegmentWaypoint(offset_curve, 1.5, -0.75);
    REQUIRE(waypoint_shifted.numSegments() == 2);
    CHECK((waypoint_shifted.startPt() - offset_curve.startPt()).norm() < 1e-12);
    CHECK((waypoint_shifted.endPt() - offset_curve.endPt()).norm() < 1e-12);
    CHECK(waypoint_shifted.startTan().normalized().dot(
        offset_curve.startTan().normalized()) > 1 - 1e-12);
    CHECK(waypoint_shifted.endTan().normalized().dot(
        offset_curve.endTan().normalized()) > 1 - 1e-12);
    CHECK(waypoint_shifted.segs[0].evalDeriv1(1).normalized().dot(
        waypoint_shifted.segs[1].evalDeriv1(0).normalized()) > 1 - 1e-12);
    CHECK((waypoint_shifted.segs[0].ctrl[3] -
           offset_curve.segs[0].ctrl[3]).norm() > 1.0);
    const auto reversed = buildReferenceChannelCandidate(reference, end, -t1,
        start, -t0, 0.5, 0.4, 0.3);
    REQUIRE(reversed.numSegments() == 2);
    CHECK((reversed.startPt() - end).norm() < 1e-12);
    CHECK((reversed.endPt() - start).norm() < 1e-12);
    CHECK(reversed.startTan().normalized().dot(-t1) > 1 - 1e-12);
    CHECK(reversed.endTan().normalized().dot(-t0) > 1 - 1e-12);
    CHECK(buildReferenceChannelCandidate(reference, start, t0,
        end, t1, 0, 0, 0.3).empty());
    CHECK(buildReferenceChannelCandidate(reference, start, t0,
        end, Vec2d::Zero(), 0.5, 0, 0.3).empty());
}


TEST_CASE("Joint complexity is minimized across the component rather than per variable",
          "[joint_candidate][cluster][shape]") {
    using namespace isg;
    const std::vector<std::size_t> sizes = {2, 2, 1};
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {{0, 1}, {1, 2}};
    // 首选值组合0,0需两个附加段；联合替换0号后，只需一个附加段。
    const std::vector<std::vector<std::size_t>> costs = {{0, 1}, {2, 0}, {0}};
    const auto forbidden = [](std::size_t, std::size_t ai,
                              std::size_t b, std::size_t bi) {
        return b == 1 && ai != bi;
    };
    const auto result = searchJointCandidatesByCost(sizes, edges, forbidden, costs);
    REQUIRE(result.status == JointSearchStatus::Solved);
    CHECK(result.selected == std::vector<std::size_t>{1, 1, 0});
    CHECK(result.selected_cost == 1);
    // 成本最低层耗尽才可升级；预算耗尽不能当作单段无解，且不返回半套组合。
    const auto limited = searchJointCandidatesByCost(sizes, edges, forbidden, costs, 0);
    CHECK(limited.status == JointSearchStatus::BudgetExhausted);
    CHECK(limited.selected.empty());
    const auto all_single = searchJointCandidatesByCost(sizes, edges,
        [](std::size_t, std::size_t, std::size_t, std::size_t) { return false; }, costs);
    REQUIRE(all_single.status == JointSearchStatus::Solved);
    CHECK(all_single.selected == std::vector<std::size_t>{0, 1, 0});
    CHECK(all_single.selected_cost == 0);
}

TEST_CASE("Adherence pruning preserves shallow parallel contacts and endpoint exclusion",
          "[joint_candidate][cluster][geometry]") {
    using namespace isg;
    // 平移、转向及正反参数化下的近距平行线，覆盖投影端点松量与真实重叠。
    for (double angle : {0.0, 0.3, 1.2, 2.7}) {
        const Vec2d axis(std::cos(angle), std::sin(angle));
        const Vec2d normal(-axis.y(), axis.x());
        const auto line = [&](double station, double offset, double length) {
            const Vec2d start = Vec2d(17, -29) + station * axis + offset * normal;
            const Vec2d end = start + length * axis;
            return cubic(start, start + (end - start) / 3.0,
                         start + 2.0 * (end - start) / 3.0, end);
        };
        const auto a = line(0.0, 0.0, 10.0);
        for (double tolerance : {1e-4, 0.18}) {
            CHECK(curvesHaveForbiddenAdherenceForAudit(a,
                line(3.0, 0.5 * tolerance, 5.0), 0.15, tolerance));
            CHECK(curvesHaveForbiddenAdherenceForAudit(a,
                line(8.0, 0.5 * tolerance, -5.0), 0.15, tolerance));
            CHECK_FALSE(curvesHaveForbiddenAdherenceForAudit(a,
                line(3.0, 2.1 * tolerance, 5.0), 0.15, tolerance));
            CHECK_FALSE(curvesHaveForbiddenAdherenceForAudit(a,
                line(9.99, 0.0, 5.0), 0.15, tolerance));
        }
    }
}


TEST_CASE("Joint propagation reports an external cause behind an internal empty domain",
          "[joint_candidate][cluster]") {
    using namespace isg;
    const auto result = searchJointCandidates({2, 2, 1, 1}, {{0, 1}, {0, 2}, {1, 3}},
        [](std::size_t, std::size_t ai, std::size_t b, std::size_t bi) {
            if (b == 2) return ai != 0;
            if (b == 3) return ai != 1;
            return ai != bi;
        });
    REQUIRE(result.status == JointSearchStatus::CandidateDomainExhausted);
    // 域最终在内部边0|1上清空；闭包仍须获得外部阻塞源，才能共同移动它。
    CHECK(std::find(result.conflict_variables.begin(), result.conflict_variables.end(), 2)
        != result.conflict_variables.end());
    CHECK(std::find(result.conflict_variables.begin(), result.conflict_variables.end(), 3)
        != result.conflict_variables.end());
}

TEST_CASE("Concave RoadEdge uses an unambiguous nearby lane as its drivable side",
          "[joint_candidate][boundary][road_edge_local_side]") {
    using namespace isg;
    Boundary edge;
    edge.type = Boundary::Type::RoadEdge;
    edge.geometry.points = {Vec2d(10, 0), Vec2d(0, 0), Vec2d(0, 20)};
    std::vector<Lane> lanes = {lane("approach", Vec3d(20, -2, 0), Vec3d(10, -2, 0))};
    const Vec2d center(-5, 5);
    const auto inside = cubic(Vec2d(8, -2), Vec2d(6, -2), Vec2d(4, -2), Vec2d(2, -2));
    const auto outside = cubic(Vec2d(8, 2), Vec2d(6, 2), Vec2d(4, 2), Vec2d(2, 2));
    const auto crossing = cubic(Vec2d(8, -2), Vec2d(6, -1), Vec2d(4, 1), Vec2d(2, 2));
    const auto check = [&](const BezierCurve& curve) {
        return curveBoundarySafety(curve, std::vector<Boundary>{edge}, center,
            128, kConnectionPointTolerance, 0.10, 0.05, nullptr, 0.18, &lanes);
    };
    CHECK_FALSE(check(inside).intersects);
    CHECK(check(outside).outside_road_edge);
    CHECK(check(crossing).intersects);
    std::reverse(edge.geometry.points.begin(), edge.geometry.points.end());
    CHECK_FALSE(check(inside).intersects);
    CHECK(check(outside).outside_road_edge);
    // 内容缓存必须包含车道坐标，不能沿用修改前的行驶侧。
    for (auto& point : lanes.front().geometry.points) point.y() = 2;
    CHECK(check(inside).outside_road_edge);
    CHECK(cachedBoundarySafetySegments({edge}, center, nullptr, &lanes).back().center_signed > 0);
}


TEST_CASE("Ordinary lead-arc-lead preserves exact G1 and remains a justified fallback",
          "[joint_candidate][shape][ordinary_leads]") {
    using namespace isg;
    const auto candidate = buildOrdinaryLeadArcLeadCandidate(
        Vec2d(0, 0), Vec2d(1, 0), Vec2d(10, 10), Vec2d(0, 1), 6.0, 6.0);
    REQUIRE(candidate.numSegments() == 3);
    CHECK((candidate.startPt() - Vec2d(0, 0)).norm() < 1e-10);
    CHECK((candidate.endPt() - Vec2d(10, 10)).norm() < 1e-10);
    for (std::size_t i = 1; i < candidate.segs.size(); ++i) {
        CHECK((candidate.segs[i - 1].ctrl[3] - candidate.segs[i].ctrl[0]).norm() < 1e-10);
        CHECK(candidate.segs[i - 1].evalDeriv1(1).normalized().dot(
            candidate.segs[i].evalDeriv1(0).normalized()) > 1.0 - 1e-10);
    }
    Connectivity conn;
    conn.turn_type = ConnTurnType::TurnLeft;
    CurveGenerationContext context;
    context.connectivity = &conn;
    context.entry = {Vec2d(0, 0), Vec2d(1, 0)};
    context.exit = {Vec2d(10, 10), Vec2d(0, 1)};
    context.profile.check_ordinary_min_segments = false;
    CHECK(evaluateOrdinaryShape(candidate, context, GenerationState()).state == ConstraintState::Satisfied);
    auto bad = candidate;
    bad.segs[0].ctrl[1].y() += 1.0;
    CHECK(evaluateOrdinaryShape(bad, context, GenerationState()).state == ConstraintState::Violated);
    context.profile.check_ordinary_min_segments = true;
    // 没有场景避让依据时，形态合格也不能成为多加两段的理由。
    CHECK(evaluateOrdinaryShape(candidate, context, GenerationState()).state == ConstraintState::Violated);
    CHECK(buildOrdinaryLeadArcLeadCandidate(Vec2d(0, 0), Vec2d(0, 0),
        Vec2d(10, 10), Vec2d(0, 1), 2, 2).empty());
}

TEST_CASE("Joint cost pruning skips geometry for inadmissible representation costs",
          "[joint_candidate][shape][perf_cache]") {
    using namespace isg;
    std::size_t checks = 0;
    const std::vector<std::size_t> sizes = {3, 3};
    const std::vector<std::vector<std::size_t>> costs = {{0, 1, 2}, {0, 1, 2}};
    const auto solved = searchJointCandidatesByCost(sizes, {{0, 1}},
        [&](std::size_t, std::size_t a, std::size_t, std::size_t b) {
            ++checks;
            CHECK(a == 0);
            CHECK(b == 0);
            return false;
        }, costs);
    REQUIRE(solved.status == JointSearchStatus::Solved);
    CHECK(solved.selected == std::vector<std::size_t>{0, 0});
    CHECK(solved.selected_cost == 0);
    CHECK(checks == 1);
}

TEST_CASE("Joint forward checking bounds geometry work on wide compatible domains",
          "[joint_candidate][cluster][perf_cache]") {
    using namespace isg;
    // 宽域上首组候选已有完整解，只需检查所选值对邻域的支撑；每条约束
    // 仍必须验收，不能为了减少配对工作接受只满足部分边的组合。
    std::size_t calls = 0;
    const std::vector<std::size_t> sizes(6, 128);
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {0, 2}, {1, 3}, {2, 3}, {3, 4}, {4, 5}, {5, 0}};
    const auto result = searchJointCandidates(sizes, edges,
        [&](std::size_t, std::size_t a, std::size_t, std::size_t b) {
            ++calls;
            return a != b;
        });
    REQUIRE(result.status == JointSearchStatus::Solved);
    CHECK(result.selected == std::vector<std::size_t>(6, 0));
    CHECK(calls <= edges.size() * 128);
}

TEST_CASE("Joint bounded probe falls back without losing global incompatibility",
          "[joint_candidate][cluster][perf_cache]") {
    using namespace isg;
    // 每条二元边都有支撑，但三条边合在一起无解。重复候选使前向探测
    // 无法靠首几个分支判定全域；工作量上限回退AC后仍须完整报告域耗尽，
    // 不能把一次探测结束误报为可解或把局部支撑当成全簇解。
    const std::vector<std::size_t> sizes(3, 257);
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {1, 2}, {0, 2}};
    const auto incompatible = [](std::size_t a, std::size_t ai,
                                 std::size_t b, std::size_t bi) {
        return a == 0 && b == 2 ? ai == bi : ai != bi;
    };
    const auto result = searchJointCandidates(sizes, edges, incompatible, 5000, 2000.0);
    CHECK(result.status == JointSearchStatus::CandidateDomainExhausted);
    CHECK(result.selected.empty());
    // 放开闭环边后必须给出同时满足全部边的完整解，固定域亦不可漏检。
    const auto feasible = searchJointCandidates({257, 257, 1}, edges,
        [](std::size_t a, std::size_t ai, std::size_t b, std::size_t bi) {
            (void)a; (void)b;
            return ai != bi;
        }, 5000, 2000.0);
    REQUIRE(feasible.status == JointSearchStatus::Solved);
    CHECK(feasible.selected == std::vector<std::size_t>{0, 0, 0});
}

// 开放车道口没有纵向Boundary也必须参与物理硬门禁；只容忍自己的真实连接端点。
TEST_CASE("approach mouths reject interior crossings and preserve endpoint contacts", "[fan-gates][boundary]") {
    using namespace isg;
    IntersectionInput input;
    Lane entry;entry.id="entry";entry.geometry.points={{-2,0},{0,0}};
    entry.left_edge_id="el";entry.right_edge_id="er";
    Lane exit;exit.id="exit";exit.geometry.points={{10,0},{12,0}};
    exit.left_edge_id="xl";exit.right_edge_id="xr";
    Lane other;other.id="other";other.geometry.points={{7,0},{5,0}};
    other.left_edge_id="ol";other.right_edge_id="orr";
    input.lanes={entry,exit,other};
    const auto edge=[&](const std::string& id,const Vec3d& a,const Vec3d& b) {
        LaneEdge e;e.id=id;e.geometry.points={a,b};input.lane_edges.push_back(e);
    };
    edge("el",{-2,1},{0,1});edge("er",{-2,-1},{0,-1});
    edge("xl",{10,1},{12,1});edge("xr",{10,-1},{12,-1});
    edge("ol",{7,-2},{5,-2});edge("orr",{7,2},{5,2});
    LaneGroup eg;eg.id="eg";eg.role=GroupRole::Entry;eg.lanes={"entry","entry"};
    LaneGroup xg;xg.id="xg";xg.role=GroupRole::Exit;xg.lanes={"exit"};
    LaneGroup og;og.id="og";og.role=GroupRole::Entry;og.lanes={"other"};input.lane_groups={eg,xg,og};
    BezierCurve curve;BezierSegment segment;segment.ctrl={{{0,0},{3,0},{7,0},{10,0}}};curve.segs.push_back(segment);
    SceneContext scene(input);ConstraintProfile profile;
    profile.check_boundary=true;profile.enforce_fence=false;
    CHECK(curveBoundarySafety(curve,laneMouthBoundaries(input),Vec2d::Zero(),128).intersects);
    REQUIRE(laneMouthBoundaries(input).size()==3);
    input.lane_groups.pop_back(); // 自己进入和退出组的横断面不构成内部穿越。
    CHECK_FALSE(curveBoundarySafety(curve,laneMouthBoundaries(input),Vec2d::Zero(),128).intersects);
    const auto old_size=input.boundaries.size();appendLaneMouthBoundaries(input);
    CHECK(input.boundaries.size()==old_size+2);
    appendLaneMouthBoundaries(input);CHECK(input.boundaries.size()==old_size+2);
    input.lane_edges.clear();CHECK(laneMouthBoundaries(input).empty());
}

// 近同向切线的横移扇出需要按退出方位整体有序，不能套用90度弯的反向半径序。
TEST_CASE("parallel fan handle ordering distinguishes lane shifts from ordinary turns", "[fan-gates][shape]") {
    using namespace isg;
    const auto curve=[](double x,double handle) {
        BezierCurve c;BezierSegment s;s.ctrl={{{0,0},{0,handle},{x,20},{x,30}}};c.segs.push_back(s);return c;
    };
    CHECK_FALSE(parallelFanHandlesOutOfOrder(curve(10,3),curve(5,5)));
    CHECK(parallelFanHandlesOutOfOrder(curve(10,7),curve(5,5)));
    CHECK(parallelFanHandlesOutOfOrder(curve(5,5),curve(10,7)));
    CHECK_FALSE(parallelFanHandlesOutOfOrder(curve(-10,7),curve(5,5)));
    auto turned=curve(10,7);turned.segs.back().ctrl[2]={5,30};
    CHECK_FALSE(parallelFanHandlesOutOfOrder(turned,curve(5,5)));
}


// 方位角次序必须兼容刚体变换与出口纵向错位；逐对关系始终对称。
TEST_CASE("parallel fan order follows bearing rather than lateral distance", "[fan-gates][shape]") {
    using namespace isg;
    const auto make=[](Vec2d end,double h) {
        BezierCurve c;BezierSegment s;s.ctrl={{{0,0},{0,h},end-Vec2d(0,5),end}};c.segs.push_back(s);return c;
    };
    auto a=make({10,50},3),b=make({8,20},5);
    CHECK(parallelFanHandlesOutOfOrder(a,b)); // b的方位角较大，不能比a晚展开。
    for(double angle:{0.,.7,2.3}) {
        const auto transform=[&](BezierCurve curve) {
            for(auto& seg:curve.segs)for(auto& p:seg.ctrl) {
                const double x=p.x(),y=p.y();p={std::cos(angle)*x-std::sin(angle)*y+200,
                    std::sin(angle)*x+std::cos(angle)*y-150};
            }return curve;
        };
        CHECK(parallelFanHandlesOutOfOrder(transform(a),transform(b)));
        CHECK(parallelFanHandlesOutOfOrder(transform(b),transform(a)));
    }
}


// 默认生成接入在联合回归失败后撤回；RoadEdge参考不变的候选测试随候选源码归档。


// 左右边线端头与真实中心线端点有毫米/厘米错位，开口前沿必须经过实际终点。
// 本测试不扩大0.1mm接触容差，离开终点后的真实回穿仍必须拒绝。
TEST_CASE("lane mouth front includes the real centerline endpoint without widening tolerance", "[fan-gates][boundary]") {
    using namespace isg;
    for(double offset:{0.00624,0.02032,0.58}) {
        IntersectionInput input;Lane lane;lane.id="exit";
        lane.geometry.points={{0,offset},{0,-5}};lane.left_edge_id="l";lane.right_edge_id="r";input.lanes={lane};
        LaneEdge left;left.id="l";left.geometry.points={{-2,0},{-2,-5}};
        LaneEdge right;right.id="r";right.geometry.points={{2,0},{2,-5}};input.lane_edges={left,right};
        LaneGroup group;group.id="out";group.role=GroupRole::Exit;group.lanes={"exit"};input.lane_groups={group};
        const auto mouths=laneMouthBoundaries(input);REQUIRE(mouths.size()==1);
        REQUIRE(mouths.front().geometry.points.size()==3);
        CHECK(mouths.front().geometry.points[1]==lane.geometry.points.front());
        BezierCurve curve;BezierSegment s;s.ctrl={{{0,5},{0,4},{0,1},{0,offset}}};curve.segs.push_back(s);
        CHECK_FALSE(curveBoundarySafety(curve,mouths,{0,3},128).intersects);
        curve.segs.front().ctrl[3]={0,-1};
        CHECK(curveBoundarySafety(curve,mouths,{0,3},128).intersects);
    }
}


// 物理避让必须两段的成员仍须能向阻塞邻居传播同通道候选，保留端点与内部G1。
TEST_CASE("reference channels propagate an existing two-segment safe route", "[fan-gates][reference]") {
    using namespace isg;
    BezierCurve reference;BezierSegment a,b;
    a.ctrl={{{0,0},{0,4},{4,8},{8,8}}};b.ctrl={{{8,8},{12,8},{16,4},{16,0}}};reference.segs={a,b};
    for(double offset:{-1.,0.,1.}) {
        const auto c=buildReferenceChannelCandidate(reference,{0,0},{0,1},{18,0},{0,-1},.5,offset,.4);
        REQUIRE(c.numSegments()==2);CHECK((c.startPt()-Vec2d(0,0)).norm()<1e-9);
        CHECK((c.endPt()-Vec2d(18,0)).norm()<1e-9);
        CHECK(c.startTan().normalized().dot(Vec2d(0,1))>0.999);
        CHECK(c.endTan().normalized().dot(Vec2d(0,-1))>0.999);
        CHECK(c.segs[0].evalDeriv1(1).normalized().dot(c.segs[1].evalDeriv1(0).normalized())>0.999);
    }
    reference.segs[1].ctrl[0]={9,8};
    CHECK(buildReferenceChannelCandidate(reference,{0,0},{0,1},{18,0},{0,-1},.5,0,.4).empty());
}

// 平滑端点传播保持真实端部和内部G1；零位移应精确保留参考通道几何。
TEST_CASE("endpoint warped reference channels preserve route and endpoint G1", "[fan-gates][reference][warp]") {
    using namespace isg;
    BezierCurve reference;BezierSegment segment;
    segment.ctrl={{{0,0},{0,12},{12,12},{12,0}}};reference.segs={segment};
    for(double cut:{0.25,0.5,0.75}) {
        const auto unchanged=warpReferenceChannelEndpoints(reference,{0,0},{0,1},{12,0},{0,-1},cut);
        REQUIRE(unchanged.numSegments()==2);
        const double u=1-cut;
        const Vec2d expected=u*u*u*segment.ctrl[0]+3*u*u*cut*segment.ctrl[1]+
            3*u*cut*cut*segment.ctrl[2]+cut*cut*cut*segment.ctrl[3];
        CHECK((unchanged.segs[0].ctrl[3]-expected).norm()<1e-9);
        // arcLength默认离散采样会随分段数改变误差；直接验证相同参数的几何，
        // 不能把采样误差当作通道变形，也不通过放宽几何容差隐藏回归。
        const auto point=[](const BezierSegment& s,double t) {
            const double u=1-t;
            return Vec2d(u*u*u*s.ctrl[0]+3*u*u*t*s.ctrl[1]+3*u*t*t*s.ctrl[2]+t*t*t*s.ctrl[3]);
        };
        for(int i=0;i<=100;++i) {
            const double t=i/100.0;
            const Vec2d actual=t<=cut ? point(unchanged.segs[0],t/cut) :
                point(unchanged.segs[1],(t-cut)/(1-cut));
            CHECK((actual-point(segment,t)).norm()<1e-8);
        }
        const auto changed=warpReferenceChannelEndpoints(unchanged,{-1,0},{0.1,1},{15,-2},{-0.1,-1},0.5,0.5,1.4);
        REQUIRE(changed.numSegments()==2);
        CHECK((changed.startPt()-Vec2d(-1,0)).norm()<1e-9);
        CHECK((changed.endPt()-Vec2d(15,-2)).norm()<1e-9);
        CHECK(changed.startTan().normalized().dot(Vec2d(0.1,1).normalized())>0.999999);
        CHECK(changed.endTan().normalized().dot(Vec2d(-0.1,-1).normalized())>0.999999);
        CHECK((changed.segs[0].ctrl[3]-changed.segs[1].ctrl[0]).norm()<1e-9);
        CHECK(changed.segs[0].evalDeriv1(1).normalized().dot(changed.segs[1].evalDeriv1(0).normalized())>0.999999);
        CHECK_FALSE(curveSelfIntersectsBusiness(changed,0.15));
    }
    CHECK(warpReferenceChannelEndpoints(reference,{0,0},{0,0},{12,0},{0,-1}).empty());
    CHECK(warpReferenceChannelEndpoints(reference,{0,0},{0,1},{12,0},{0,-1},0).empty());
    auto disconnected=warpReferenceChannelEndpoints(reference,{0,0},{0,1},{12,0},{0,-1});
    disconnected.segs[1].ctrl[0].x()+=1;
    CHECK(warpReferenceChannelEndpoints(disconnected,{0,0},{0,1},{12,0},{0,-1}).empty());
}

// 最终联合选择必须拿到整族已审计的候选域；容量截断不能被误报成完整单段覆盖。
TEST_CASE("ordered fans retain audited pools and distinguish complete from capped coverage", "[fan-gates][candidate-pool]") {
    using namespace isg;
    IntersectionInput input;
    Lane entry;entry.id="entry";entry.geometry.points={{0,-5},{0,0}};
    Lane a;a.id="a";a.geometry.points={{10,20},{10,25}};
    Lane b;b.id="b";b.geometry.points={{12,20},{12,25}};input.lanes={entry,a,b};
    for(const auto& lane:std::vector<Lane>{a,b}) {
        Connectivity c;c.id=lane.id;c.entry_lane_id="entry";c.exit_lane_id=lane.id;
        c.enterGroupId="in";c.exitGroupId="out";c.turn_type=ConnTurnType::TurnRight;input.connectivities.push_back(c);
    }
    std::map<ConnId,std::vector<BezierCurve>> pools;std::set<ConnId> complete;
    initializeOrderedFans(input,[](const Connectivity&,const BezierCurve& c) {
        return !c.empty() && (c.segs.front().ctrl[1]-c.startPt()).norm()<2;
    },[](const Connectivity*) {return false;},&pools,&complete);
    REQUIRE(pools.size()==2);CHECK_FALSE(pools.at("a").empty());CHECK_FALSE(pools.at("b").empty());
    CHECK(complete.count("a")==1);CHECK(complete.count("b")==1);
    pools.clear();complete.clear();
    initializeOrderedFans(input,[](const Connectivity&,const BezierCurve& c) {
        return !c.empty() && (c.segs.front().ctrl[1]-c.startPt()).norm()>0.45*(c.endPt()-c.startPt()).norm();
    },[](const Connectivity*) {return false;},&pools,&complete);
    // 稀疏单段域已联合可行时立即停止，不再为了填满容量做无意义的30×30扫描；
    // 这种提前完成也不得误报为完整细网格覆盖。
    REQUIRE(pools.size()==2);CHECK(pools.at("a").size()<256);CHECK(pools.at("b").size()<256);
    CHECK_FALSE(pools.at("a").empty());CHECK_FALSE(pools.at("b").empty());
    CHECK(complete.empty());
}

// 族内没有物理阻塞时，直行/左转不能再被逐条优化成不同表达；固定成员保持原策略。
TEST_CASE("ordinary entry families preserve a coherent safe natural template", "[fan-gates][family-shape]") {
    using namespace isg;
    for(const auto turn:{ConnTurnType::TurnLeft,ConnTurnType::Straight}) {
        IntersectionInput input;Lane entry;entry.id="entry";entry.geometry.points={{-5,0},{0,0}};
        input.lanes.push_back(entry);
        for(int i=0;i<3;++i) {
            Lane lane;lane.id="exit"+std::to_string(i);
            lane.geometry.points=turn==ConnTurnType::TurnLeft ? std::vector<Vec3d>{{12.+i,20.},{12.+i,25.}} :
                std::vector<Vec3d>{{40.,2.+i},{45.,2.+i}};
            input.lanes.push_back(lane);Connectivity c;c.id=lane.id;c.entry_lane_id="entry";
            c.exit_lane_id=lane.id;c.exitGroupId="out";c.turn_type=turn;input.connectivities.push_back(c);
        }
        std::map<ConnId,std::vector<BezierCurve>> pools;std::set<ConnId> complete;
        const auto seeds=initializeOrderedFans(input,[](const Connectivity&,const BezierCurve&){return true;},
            [](const Connectivity*){return false;},&pools,&complete);
        REQUIRE(seeds.size()==3);CHECK(complete.empty());
        bool natural_compatible=true;
        std::vector<BezierCurve> references;
        for(const auto& conn:input.connectivities) {
            const auto e=input.entryPtDir(conn.entry_lane_id),x=input.exitPtDir(conn.exit_lane_id);
            references.push_back(OrdinaryCurveInitializer().buildPreferredSingleCubic(e.first,e.second,x.first,x.second,turn));
        }
        for(std::size_t i=0;i<references.size();++i)for(std::size_t j=i+1;j<references.size();++j)
            natural_compatible=natural_compatible && !parallelFanHandlesOutOfOrder(references[i],references[j]) &&
                !curvesIntersectBusiness(references[i],references[j],0.15) &&
                !curvesHaveForbiddenAdherenceForAudit(references[i],references[j],0.15,1e-4);
        for(const auto& conn:input.connectivities) {
            const auto e=input.entryPtDir(conn.entry_lane_id),x=input.exitPtDir(conn.exit_lane_id);
            const auto expected=OrdinaryCurveInitializer().buildPreferredSingleCubic(e.first,e.second,x.first,x.second,turn);
            const auto& actual=seeds.at(conn.id);REQUIRE(actual.numSegments()==1);
            if(natural_compatible)for(int k=0;k<4;++k)CHECK((actual.segs[0].ctrl[k]-expected.segs[0].ctrl[k]).norm()<1e-8);
        }
        for(auto a=seeds.begin();a!=seeds.end();++a)for(auto b=std::next(a);b!=seeds.end();++b) {
            CHECK_FALSE(curvesIntersectBusiness(a->second,b->second,0.15));
            CHECK_FALSE(curvesHaveForbiddenAdherenceForAudit(a->second,b->second,0.15,1e-4));
        }
        CHECK(initializeOrderedFans(input,[](const Connectivity&,const BezierCurve&){return true;},
            [](const Connectivity* c){return c->id=="exit1";}).empty());
    }
}

// 满单段池不能阻断必要多段的传播；相同首尾的共线族没有不贴合的单段组合。
TEST_CASE("saturated single domains still admit bounded avoidance channels", "[fan-gates][candidate-pool]") {
    using namespace isg;
    IntersectionInput input;Lane entry;entry.id="entry";entry.geometry.points={{-5,0},{0,0}};
    Lane a;a.id="a";a.geometry.points={{20,0},{25,0}};Lane b=a;b.id="b";input.lanes={entry,a,b};
    for(const auto& lane:std::vector<Lane>{a,b}) {
        Connectivity c;c.id=lane.id;c.entry_lane_id="entry";c.exit_lane_id=lane.id;
        c.exitGroupId="out";c.turn_type=ConnTurnType::Straight;input.connectivities.push_back(c);
    }
    std::map<ConnId,std::vector<BezierCurve>> pools;
    initializeOrderedFans(input,[](const Connectivity&,const BezierCurve& c){return !c.empty();},
        [](const Connectivity*){return false;},&pools);
    REQUIRE(pools.size()==2);
    for(const auto& item:pools) {
        const auto single=std::count_if(item.second.begin(),item.second.end(),[](const BezierCurve& c){return c.numSegments()==1;});
        const auto multi=item.second.size()-single;
        CHECK(single==256);CHECK(multi>0);CHECK(multi<=128);
    }
}

// 折点候选须保持合法段数和精确G1；道路朝向、平移旋转、重复点不能改变候选域。
TEST_CASE("road edge bend candidates keep two-segment G1 and invariant local geometry", "[road640][boundary]") {
    using namespace isg;
    Boundary edge; edge.type=Boundary::Type::RoadEdge;
    edge.geometry.points={{0,0},{8,0},{13,-4},{14,-12}};
    const Vec2d start(-4,3),end(18,-16),t0(1,0),t1(0,-1);
    const auto candidates=buildRoadEdgeBendCandidates(edge,start,t0,end,t1,1.0);
    REQUIRE_FALSE(candidates.empty());CHECK(candidates.size()<=1440);
    const double angle=0.71;const Vec2d offset(35,-21);
    const auto rotate=[&](const Vec2d& p) {return Vec2d(std::cos(angle)*p.x()-std::sin(angle)*p.y(),std::sin(angle)*p.x()+std::cos(angle)*p.y());};
    auto transformed=edge;
    for(auto& p:transformed.geometry.points) {const Vec2d q=rotate(p.xy())+offset;p.x()=q.x();p.y()=q.y();}
    const auto moved=buildRoadEdgeBendCandidates(transformed,rotate(start)+offset,rotate(t0),rotate(end)+offset,rotate(t1),1.0);
    REQUIRE(moved.size()==candidates.size());
    for(std::size_t i=0;i<candidates.size();++i) {
        const auto& c=candidates[i];REQUIRE(c.numSegments()==2);
        CHECK((c.startPt()-start).norm()<1e-10);CHECK((c.endPt()-end).norm()<1e-10);
        CHECK(c.startTan().normalized().dot(t0)>1.-1e-10);CHECK(c.endTan().normalized().dot(t1)>1.-1e-10);
        CHECK((c.segs[0].ctrl[3]-c.segs[1].ctrl[0]).norm()<1e-10);
        CHECK(c.segs[0].evalDeriv1(1).normalized().dot(c.segs[1].evalDeriv1(0).normalized())>1.-1e-10);
        for(int j=0;j<2;++j)for(int k=0;k<4;++k)CHECK((moved[i].segs[j].ctrl[k]-rotate(c.segs[j].ctrl[k])-offset).norm()<1e-9);
    }
    auto reversed=edge;std::reverse(reversed.geometry.points.begin(),reversed.geometry.points.end());
    const auto back=buildRoadEdgeBendCandidates(reversed,start,t0,end,t1,1.0);
    REQUIRE(back.size()==candidates.size());
    for(const auto& c:candidates)CHECK(std::any_of(back.begin(),back.end(),[&](const BezierCurve& b) {
        for(int j=0;j<2;++j)for(int k=0;k<4;++k)if((c.segs[j].ctrl[k]-b.segs[j].ctrl[k]).norm()>1e-9)return false;
        return true;
    }));
    auto repeated=edge;repeated.geometry.points.insert(repeated.geometry.points.begin()+1,repeated.geometry.points[1]);
    CHECK(buildRoadEdgeBendCandidates(repeated,start,t0,end,t1,1.0).size()==candidates.size());
    edge.geometry.points={{0,0},{5,0},{10,0}};
    CHECK(buildRoadEdgeBendCandidates(edge,start,t0,end,t1,1.0).empty());
    edge.geometry.points={{0,0},{5,0},{8,4}};edge.type=Boundary::Type::Other;
    CHECK(buildRoadEdgeBendCandidates(edge,start,t0,end,t1,1.0).empty());
    edge.type=Boundary::Type::RoadEdge;
    CHECK(buildRoadEdgeBendCandidates(edge,start,Vec2d::Zero(),end,t1,1.0).empty());
    CHECK(buildRoadEdgeBendCandidates(edge,start,t0,start,t1,1.0).empty());
    // 超长锯齿边仍只取12个显著内部折点，不随边线点数无界扩域。
    edge.geometry.points.clear();for(int i=0;i<50;++i)edge.geometry.points.push_back(Vec3d(i*2.,i%2,0));
    CHECK(buildRoadEdgeBendCandidates(edge,start,t0,end,t1,1.0).size()<=1440);
}
