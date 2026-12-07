#include "constraints/shape_constraint.h"

#include "constraints/boundary_safety.h"
#include "constraints/cluster_order.h"
#include "constraints/fence_check.h"
#include "constraints/road_edge_clearance.h"
#include "curve/curve_utils.h"
#include "geometry/predicates.h"
#include "optimizer/sdf_field.h"
#include "preprocessing/crosswalk_clearance_calculator.h"
#include "preprocessing/uturn_family_builder.h"
#include "generation/straight_family_template.h"
#include "utils.h"

#include <algorithm>
#include <cmath>

namespace isg {
namespace {

ConstraintResult satisfied(const char* id) {
    ConstraintResult result;
    result.id = id;
    result.severity = ConstraintSeverity::Hard;
    result.state = ConstraintState::Satisfied;
    return result;
}

ConstraintResult violated(const char* id, const char* reason, double amount = 1.0) {
    ConstraintResult result;
    result.id = id;
    result.severity = ConstraintSeverity::Hard;
    result.state = ConstraintState::Violated;
    result.violation = amount;
    result.reason = reason;
    return result;
}

bool isGeometricUTurn(const CurveGenerationContext& context) {
    return context.connectivity && isGeometricUTurnByTurnType(
        context.connectivity->turn_type, context.entry.second,
        context.exit.second);
}

// 仅同入、同退出组、至少三条近同向直行的避让族使用共同入口契约。
// 不完整候选状态不作族判定；最终状态和单段必要性复算都使用同一完整族快照。
bool straightEntryFamilyCompatible(const BezierCurve& curve,
    const CurveGenerationContext& context,const GenerationState& state) {
    if(!context.scene || !context.connectivity ||
        !usesStraightEntryFamilyContract(context.scene->view.input(),*context.connectivity))return true;
    const auto& input=context.scene->view.input();std::vector<BezierCurve> family;
    const auto& member=*context.connectivity;
    for(const auto& c:input.connectivities) {
        if(c.entry_lane_id!=member.entry_lane_id || c.exitGroupId!=member.exitGroupId ||
            c.turn_type!=ConnTurnType::Straight)continue;
        if(c.id==member.id)family.push_back(curve);
        else {
            const auto it=state.accepted_curves.find(c.id);
            if(it==state.accepted_curves.end())return true;
            family.push_back(it->second);
        }
    }
    return family.size()<3 || family.size()>8 || straightFamilyEntrySpreadBalanced(family);
}

bool signFlip(const BezierCurve& curve, double eps = 0.10) {
    int sign = 0;
    for (const auto& segment : curve.segs) {
        for (int i = 1; i < 20; ++i) {
            const double t = static_cast<double>(i) / 20.0;
            const Vec2d d1 = segment.evalDeriv1(t);
            const Vec2d d2 = segment.evalDeriv2(t);
            const double denominator = std::pow(d1.squaredNorm(), 1.5);
            if (denominator < 1e-12) continue;
            const double k = cross2d(d1, d2) / denominator;
            if (std::abs(k) <= eps) continue;
            const int current = k > 0.0 ? 1 : -1;
            if (sign != 0 && current != sign) return true;
            sign = current;
        }
    }
    return false;
}

bool segmentStraight(const BezierSegment& segment) {
    const Vec2d chord = segment.ctrl[3] - segment.ctrl[0];
    const double length = chord.norm();
    if (length < 1e-6) return false;
    return pointToSegment(segment.ctrl[1], segment.ctrl[0], segment.ctrl[3]).first <=
               std::max(0.05, length * 0.03) &&
           pointToSegment(segment.ctrl[2], segment.ctrl[0], segment.ctrl[3]).first <=
               std::max(0.05, length * 0.03);
}

// 端点切向夹角(弧度)。它是 arc/chord 下限的唯一自变量，见
// ordinaryTurnArcChordFloor。切向缺失时退化用弦向，此时夹角为 0，
// 下限落到绝对地板。
double endpointTurnAngle(const CurveGenerationContext& context,
                         const Vec2d& chord) {
    const Vec2d fallback =
        chord.norm() > 1e-8 ? chord.normalized() : Vec2d(1.0, 0.0);
    const Vec2d t0 = context.entry.second.norm() > 1e-8
        ? context.entry.second.normalized() : fallback;
    const Vec2d t1 = context.exit.second.norm() > 1e-8
        ? context.exit.second.normalized() : t0;
    return std::atan2(std::abs(cross2d(t0, t1)), t0.dot(t1));
}

// 少段必要性复核：寻找同时满足形态、物理及当前整图同簇关系的单段替代。
// 它只证明给定最终邻居下存在可替代单段，不代表全图单段域的几何可解性证明。
// 候选建池期间可关闭该表达检查，由联合求解按总附加段数选择；最终审计开启。
bool singleCubicAvoidanceIsPossible(const CurveGenerationContext& context,
                                    const GenerationState& state,
                                    const Vec2d& chord) {
    if (context.scene == nullptr || chord.norm() < 1e-6)
        return true;  // 无场景可复算时按"单段可行"处理，两段仍属多余。
    const IntersectionInput& input = context.scene->view.input();
    const ConstraintProfile& profile = context.profile;
    const Vec2d p0 = context.entry.first;
    const Vec2d p1 = context.exit.first;
    const Vec2d t0 = context.entry.second.norm() > 1e-8
        ? context.entry.second.normalized() : chord.normalized();
    const Vec2d t1 = context.exit.second.norm() > 1e-8
        ? context.exit.second.normalized() : t0;
    const Polygon2d* fence =
        profile.enforce_fence && !input.area.geometry.outer.empty()
            ? &input.area.geometry : nullptr;
    // 左右转存在方向交点时按该交点限幅，显式直行仍使用弦长联合预算；
    // 两侧采用有限非对称网格，避免只检查对称 alpha 而漏掉窄物理通道。
    const OrdinarySingleCubicHandleBounds bounds =
        ordinarySingleCubicHandleBounds(p0, t0, p1, t1, true,
                                       context.connectivity->turn_type);
    static const double kHandleFractions[] = {
        0.20, 1.0 / 3.0, 0.50, 2.0 / 3.0, 0.80, 1.0};
    for (double start_fraction : kHandleFractions) {
      for (double end_fraction : kHandleFractions) {
        const double start_handle = std::max(
            bounds.start_min,
            std::min(bounds.start_max, start_fraction * bounds.start_max));
        const double end_handle = std::max(
            bounds.end_min,
            std::min(bounds.end_max, end_fraction * bounds.end_max));
        BezierCurve single;
        BezierSegment segment;
        segment.ctrl[0] = p0;
        segment.ctrl[1] = p0 + bounds.start_dir * start_handle;
        segment.ctrl[2] = p1 - bounds.end_dir * end_handle;
        segment.ctrl[3] = p1;
        single.segs.push_back(segment);
        if (single.empty())
            continue;
        if (!ordinarySingleCubicControlsValid(
                single, p0, t0, p1, t1, 1e-5, true,
                context.connectivity->turn_type) ||
            curveSelfIntersectsBusiness(single, 1.0))
            continue;
        // 只递归审计一段分支，不会再次进入两段必要性扫描。与候选准入使用
        // 同一形态口径，避免急转向可行域只剩过平单段时把两段域错误清空。
        if (evaluateOrdinaryShape(single, context, state).state ==
            ConstraintState::Violated)
            continue;
        if (fence != nullptr && !curveInsideFence(single, *fence, 64))
            continue;
        if (profile.check_obstacle) {
            if (!input.obstacles.empty() &&
                curveIntersectsObstaclesForAudit(single, input.obstacles, nullptr))
                continue;
            const SDFField* sdf = context.scene->sdf;
            if (sdf != nullptr && sdf->valid()) {
                bool clear = true;
                for (const Vec2d& point :
                     single.sampleByArcLength(std::max(32, profile.samples))) {
                    if (sdf->queryWithGrad(point).first <
                        profile.obstacle_clearance) {
                        clear = false;
                        break;
                    }
                }
                if (!clear)
                    continue;
            }
        }
        if (profile.check_boundary && !input.boundaries.empty()) {
            const BoundarySafetyResult safety = curveBoundarySafetyForInput(
                single, input, std::max(32, profile.samples * 2), 0.75, 0.10, 0.05);
            if (safety.intersects || safety.outside_road_edge)
                continue;
            // BoundarySafety 只判断真实穿越/中心侧越界；mode=2 的 1m
            // RoadEdge 净距是另一条硬约束。两段候选的“单段可行性”复算
            // 必须与生成期和最终审计使用同一清距口径，否则会把仅仅避开
            // 边缘折线、却仍违反 1m 净距的单段误判成两段化无必要。
            if (profile.road_edge_clearance > 0.0) {
                const RoadEdgeClearanceMeasure measure =
                    measureCurveRoadEdgeClearanceForAudit(
                        single, input.boundaries, Boundary::Type::RoadEdge,
                        profile.road_edge_clearance,
                        std::max(32, profile.samples * 2),
                        kConnectionPointTolerance);
                if (roadEdgeClearanceDeficit(
                        measure, profile.road_edge_clearance) >
                    kRoadEdgeClearanceRoundingTol)
                    continue;
            }
        }

        // 同簇也是硬约束：物理上可过、却与最终邻居相交的单段不能
        // 单独否决联合求出的必要两段。结构性交叉豁免仍不允许重叠。
        bool cluster_conflict = false;
        if (context.scene->cluster_topology && context.connectivity)
            for (const auto& pair : context.scene->cluster_topology->pairs) {
                ConnId sibling;
                if (pair.id_a == context.connectivity->id) sibling = pair.id_b;
                else if (pair.id_b == context.connectivity->id) sibling = pair.id_a;
                else continue;
                const auto other = state.accepted_curves.find(sibling);
                if (other == state.accepted_curves.end()) continue;
                if (curvesHaveForbiddenAdherenceForAudit(single, other->second, 0.15, 1e-4) ||
                    (pair.exempt != CrossExemption::StructuralCross &&
                     curvesIntersectBusiness(single, other->second, 0.15))) {
                    cluster_conflict = true;
                    break;
                }
            }
        if (cluster_conflict) continue;
        return true;  // 找到一条联合约束合格的直接单段替代。

      }
    }
    return false;
}

bool ordinaryAvoidanceShapeAcceptable(const BezierCurve& curve,
                                       const CurveGenerationContext& context,
                                       const Vec2d& chord,
                                       double turn_strength) {
    if ((curve.numSegments() != 2 && curve.numSegments() != 3) || chord.norm() < 1e-6 ||
        context.entry.second.norm() < 1e-8 || context.exit.second.norm() < 1e-8)
        return false;
    const Vec2d start_tan = curve.startTan();
    const Vec2d end_tan = curve.endTan();
    if (start_tan.norm() < 1e-8 || end_tan.norm() < 1e-8 ||
        start_tan.normalized().dot(context.entry.second.normalized()) < 0.95 ||
        end_tan.normalized().dot(context.exit.second.normalized()) < 0.95)
        return false;

    if (curve.numSegments() == 3 &&
        (!segmentStraight(curve.segs.front()) || !segmentStraight(curve.segs.back())))
        return false;
    for (std::size_t i = 0; i < curve.segs.size(); ++i) {
        const auto& segment = curve.segs[i];
        if ((segment.ctrl[3] - segment.ctrl[0]).norm() < 0.05 ||
            !cubicControlPolygonMonotone(segment)) return false;
        if (i == 0) continue;
        const auto& previous = curve.segs[i - 1];
        const auto left = previous.evalDeriv1(1.0), right = segment.evalDeriv1(0.0);
        if ((previous.ctrl[3] - segment.ctrl[0]).norm() > 1e-8 ||
            left.norm() < 1e-8 || right.norm() < 1e-8 ||
            left.normalized().dot(right.normalized()) < 0.999) return false;
    }
    // 两段路点保留原来的最小段长，三段首尾仅表达实际需要的短直行。
    if (curve.numSegments() == 2 &&
        ((curve.segs[0].ctrl[3] - curve.segs[0].ctrl[0]).norm() < 0.30 ||
         (curve.segs[1].ctrl[3] - curve.segs[1].ctrl[0]).norm() < 0.30)) return false;

    const double ratio = curve.arcLength() / chord.norm();
    double max_lateral = 0.0;
    const Vec2d chord_dir = chord.normalized();
    for (const Vec2d& point : curve.sampleByArcLength(96))
        max_lateral = std::max(
            max_lateral,
            std::abs(cross2d(chord_dir, point - context.entry.first)));

    if (turn_strength <= 0.25)
        return ratio <= 1.12 && max_lateral / chord.norm() <= 0.12 &&
               curve.maxCurvature(kOrdinaryStraightCurvatureSamples) <= kOrdinaryStraightMaxCurvature;
    return ratio >= ordinaryTurnArcChordFloor(
                        endpointTurnAngle(context, chord), chord.norm()) &&
           ratio <= 1.45 && max_lateral / chord.norm() <= 0.45 &&
           curve.maxCurvature(40) <= 2.5 &&
           curveTurningSpan(curve) <= 200.0 * M_PI / 180.0 &&
           !signFlip(curve);
}

bool pointInCrosswalks(const Vec2d& point, const std::vector<Crosswalk>& crosswalks) {
    for (const auto& crosswalk : crosswalks)
        if (polygonContains(crosswalk.geometry, point)) return true;
    return false;
}

double requiredCrosswalkLead(const Vec2d& origin, const Vec2d& direction,
                             const std::vector<Crosswalk>& crosswalks,
                             const Vec2d* turn_exit = nullptr,
                             bool apply_turn_corridor_filter = false,
                             const CrosswalkClearanceResult* paired_choice = nullptr) {
    if (direction.norm() < 1e-8) return 0.0;
    const Vec2d forward = direction.normalized();
    const Vec2d lateral(-forward.y(), forward.x());
    double best_near = 1e18;
    double best_far = 0.0;
    for (const auto& crosswalk : crosswalks) {
        double near = 1e18;
        double far = 0.0;
        bool found = false;
        const std::vector<Vec2d> points = toVec2dArray(crosswalk.geometry.outer);
        for (size_t i = 0; i + 1 < points.size(); ++i) {
            const double a_forward = (points[i] - origin).dot(forward);
            const double b_forward = (points[i + 1] - origin).dot(forward);
            const double edge_near = std::min(a_forward, b_forward);
            const double edge_far = std::max(a_forward, b_forward);
            if (edge_far <= 0.0 || edge_near > 12.0)
                continue;
            const double a_lateral = (points[i] - origin).dot(lateral);
            const double b_lateral = (points[i + 1] - origin).dot(lateral);
            const double minimum_lateral = a_lateral * b_lateral <= 0.0 ? 0.0 :
                std::min(std::abs(a_lateral), std::abs(b_lateral));
            if (minimum_lateral > 4.0) continue;
            near = std::min(near, std::max(0.0, edge_near));
            far = std::max(far, edge_far);
            found = true;
        }
        if (found && apply_turn_corridor_filter && turn_exit) {
            CrosswalkClearanceResult candidate;
            candidate.found = true;
            candidate.crosswalk_id = crosswalk.id;
            candidate.near = near;
            candidate.far = far;
            if (!crosswalkRelevantToUTurn(
                    crosswalk, origin, *turn_exit, candidate,
                    paired_choice, 4.0, 1.0))
                continue;
        }
        if (found && (near < best_near - 1e-6 ||
                      (std::abs(near - best_near) <= 1e-6 && far < best_far))) {
            best_near = near;
            best_far = far;
        }
    }
    return best_near == 1e18 ? 0.0 : best_far + 0.30;
}

}  // namespace

ConstraintResult evaluateOrdinaryShape(const BezierCurve& curve,
                                       const CurveGenerationContext& context,
                                       const GenerationState& state) {
    if (!context.connectivity || isGeometricUTurn(context))
        return satisfied("shape.ordinary.not_applicable");
    if (curve.empty()) return violated("shape.ordinary", "ordinary curve is empty");
    if(!straightEntryFamilyCompatible(curve,context,state))
        return violated("shape.ordinary.straight_family",
            "shared-entry avoidance family has crossing handles or unbalanced local spread");
    const Vec2d chord = context.exit.first - context.entry.first;
    if (curve.numSegments() == 2 || curve.numSegments() == 3) {
        const Vec2d t0 = context.entry.second.norm() > 1e-8
            ? context.entry.second.normalized() : chord.normalized();
        // 端部近同向的显式直行不能因整体横向错位改走高曲率转弯门禁。
        const double geometric_strength = std::abs(cross2d(t0, chord.normalized()));
        const double turn_strength = ordinaryShapeTurnStrength(
            context.connectivity->turn_type, geometric_strength,
            context.exit.second.norm() > 1e-8
                ? (context.exit.second.normalized() - t0).norm() : 1.0);
        if (!ordinaryAvoidanceShapeAcceptable(
                curve, context, chord, turn_strength))
            return violated("shape.ordinary.waypoint",
                            "ordinary avoidance curve is not a smooth legal arch");
        // 形态合法还不够：需求 1.3 只在单段确实表达不出来时才允许多段。
        if (context.profile.check_ordinary_min_segments &&
            singleCubicAvoidanceIsPossible(context, state, chord))
            return violated("shape.ordinary.single_segment",
                            "ordinary curve uses multiple segments while a single cubic is feasible");
        return satisfied("shape.ordinary.waypoint");
    }
    if (curve.numSegments() != 1)
        return violated("shape.ordinary.single_segment", "ordinary curve must be one cubic segment");
    if (chord.norm() < 1e-6) return violated("shape.ordinary.chord", "ordinary curve has degenerate chord");
    const Vec2d t0 = context.entry.second.norm() > 1e-8 ? context.entry.second.normalized() : chord.normalized();
    const double geometric_strength = std::abs(cross2d(t0, chord.normalized()));
    const double turn_strength = ordinaryShapeTurnStrength(
        context.connectivity->turn_type, geometric_strength,
        context.exit.second.norm() > 1e-8
            ? (context.exit.second.normalized() - t0).norm() : 1.0);
    // 左右转按方向交点限制把手，显式直行按弦长联合预算验收。
    // 道路方向偏斜不能把直行误限成极短把手；端点轴、G1和形态门禁保持有效。
    if (!ordinarySingleCubicControlsValid(curve, context.entry.first, t0,
                                          context.exit.first, context.exit.second,
                                          1e-5, true, context.connectivity->turn_type))
        return violated("shape.ordinary.controls", "ordinary cubic controls leave endpoint tangent axes");
    const Vec2d start_tangent = curve.startTan();
    const Vec2d end_tangent = curve.endTan();
    if (start_tangent.norm() < 1e-8 || end_tangent.norm() < 1e-8 ||
        context.entry.second.norm() < 1e-8 || context.exit.second.norm() < 1e-8 ||
        start_tangent.normalized().dot(context.entry.second.normalized()) < 0.95 ||
        end_tangent.normalized().dot(context.exit.second.normalized()) < 0.95)
        return violated("shape.ordinary.g1", "ordinary curve endpoint tangents do not match lane frames");
    const double ratio = curve.arcLength() / chord.norm();
    if (turn_strength <= 0.25) {
        // 横偏只参与直行门禁；普通左右转不使用该值，避免宽候选域中
        // 为每次转弯形态审计重复构造无效的64点弧长采样。
        const double lateral = [&]() {
            double maximum = 0.0;
            for (const auto& point : curve.sampleByArcLength(64))
                maximum = std::max(maximum, std::abs(cross2d(chord.normalized(), point - context.entry.first)));
            return maximum / chord.norm();
        }();
        // 弧长和横偏很小也可能在端点形成尖钩；段数不能改变平滑门槛。
        if (ratio > 1.08 || lateral > 0.08 ||
            curve.maxCurvature(kOrdinaryStraightCurvatureSamples) > kOrdinaryStraightMaxCurvature)
            return violated("shape.ordinary.straight", "straight curve is not sufficiently straight");
    } else {
        // 与生成侧 isNonUTurnTurnShapeAcceptable() 的短急弯例外保持一致。
        // 短连接的合法单段可以有较高局部曲率，但仍须是单侧、无 S 形的可行驶弧；
        // 不能因为端点转角很大而被普通弧长地板重复拒绝。
        if (chord.norm() <= 10.0 && curve.arcLength() <= 10.5 &&
            ratio >= 1.005 && ratio <= 1.08 &&
            curve.maxCurvature(40) <= 6.0 && !signFlip(curve))
            return satisfied("shape.ordinary");
        // 与生成侧共用端点几何基准：浅转及方向交点两侧不等长时，
        // 不用等半径圆弧的门槛强迫单段鼓包或拆段。
        const double minimum_ratio = ordinaryCurveArcChordFloor(
            curve, chord.norm());
        const double maximum_ratio = chord.norm() <= 15.0 ? 1.40 : 1.35;
        if (ratio < minimum_ratio || ratio > maximum_ratio ||
            curve.maxCurvature(40) > 2.5 || signFlip(curve))
            return violated("shape.ordinary.turn", "turn curve is not a single smooth arch");
    }
    return satisfied("shape.ordinary");
}

ConstraintResult evaluateUTurnShape(const BezierCurve& curve,
                                    const CurveGenerationContext& context) {
    if (!context.connectivity || !isGeometricUTurn(context))
        return satisfied("shape.uturn.not_applicable");
    if (curve.numSegments() != 3)
        return violated("shape.uturn.segments", "U-turn must use straight-arc-straight");
    const Vec2d first_chord = curve.segs.front().ctrl[3] - curve.segs.front().ctrl[0];
    const Vec2d last_chord = curve.segs.back().ctrl[3] - curve.segs.back().ctrl[0];
    if (!segmentStraight(curve.segs.front()) || !segmentStraight(curve.segs.back()) ||
        first_chord.norm() < 0.05 || last_chord.norm() < 0.05 ||
        first_chord.normalized().dot(context.entry.second.normalized()) < 0.98 ||
        last_chord.normalized().dot(context.exit.second.normalized()) < 0.98)
        return violated("shape.uturn.leads", "U-turn lead segments are not straight and lane-aligned");
    const std::vector<Crosswalk>* crosswalks = context.scene ?
        &context.scene->view.input().crosswalks : nullptr;
    const bool apply_turn_corridor_filter = context.scene &&
        context.scene->view.input().mode == 2;
    CrosswalkClearanceCalculator calculator;
    const CrosswalkClearanceResult entry_choice = crosswalks
        ? calculator.ahead(context.entry.first, context.entry.second,
                           context.scene->view.input())
        : CrosswalkClearanceResult();
    const CrosswalkClearanceResult exit_choice = crosswalks
        ? calculator.behind(context.exit.first, context.exit.second,
                            context.scene->view.input())
        : CrosswalkClearanceResult();
    const double required0 = crosswalks ?
        requiredCrosswalkLead(context.entry.first, context.entry.second, *crosswalks,
                              &context.exit.first,
                              apply_turn_corridor_filter, &exit_choice) : 0.0;
    const double required1 = crosswalks ?
        requiredCrosswalkLead(context.exit.first, -context.exit.second, *crosswalks,
                              &context.entry.first,
                              apply_turn_corridor_filter, &entry_choice) : 0.0;
    if (required0 <= 0.0 && required1 <= 0.0 &&
        (first_chord.norm() < 2.0 || last_chord.norm() < 2.0))
        return violated("shape.uturn.leads", "U-turn without Crosswalk needs 2m straight leads");
    Vec2d axis = context.entry.second.normalized() - context.exit.second.normalized();
    if (axis.norm() < 1e-8) axis = context.entry.second.normalized();
    axis.normalize();
    if (axis.dot(context.entry.second) < 0.0) axis = -axis;
    const Vec2d q0 = curve.segs.front().ctrl[3];
    const Vec2d q1 = curve.segs.back().ctrl[0];
    if (std::abs((q0 - q1).dot(axis)) > 0.10)
        return violated("shape.uturn.alignment", "U-turn arc endpoints are not axially aligned");
    if (curve.segs[1].maxCurvature(30) <= 0.03)
        return violated("shape.uturn.arc", "U-turn middle segment is not a turn arc");
    return satisfied("shape.uturn");
}

ConstraintResult evaluateUTurnCrosswalk(const BezierCurve& curve,
                                        const CurveGenerationContext& context) {
    if (!context.connectivity || !isGeometricUTurn(context) || context.scene == nullptr ||
        context.scene->view.input().crosswalks.empty())
        return satisfied("shape.crosswalk.not_applicable");
    if (curve.numSegments() != 3)
        return violated("shape.crosswalk.segments", "Crosswalk rule requires segmented U-turn");
    const BezierCurve& arc = curve;
    for (int i = 0; i <= 48; ++i) {
        const Vec2d point = arc.segs[1].evaluate(static_cast<double>(i) / 48.0);
        if (pointInCrosswalks(point, context.scene->view.input().crosswalks))
            return violated("shape.crosswalk.arc", "U-turn middle arc enters Crosswalk");
    }
    CrosswalkClearanceCalculator calculator;
    const CrosswalkClearanceResult entry_choice = calculator.ahead(
        context.entry.first, context.entry.second,
        context.scene->view.input());
    const CrosswalkClearanceResult exit_choice = calculator.behind(
        context.exit.first, context.exit.second,
        context.scene->view.input());
    const double required0 = requiredCrosswalkLead(
        context.entry.first, context.entry.second,
        context.scene->view.input().crosswalks, &context.exit.first,
        context.scene->view.input().mode == 2, &exit_choice);
    const double required1 = requiredCrosswalkLead(
        context.exit.first, -context.exit.second,
        context.scene->view.input().crosswalks, &context.entry.first,
        context.scene->view.input().mode == 2, &entry_choice);
    if ((curve.segs.front().ctrl[3] - curve.segs.front().ctrl[0]).norm() + 1e-6 < required0 ||
        (curve.segs.back().ctrl[3] - curve.segs.back().ctrl[0]).norm() + 1e-6 < required1)
        return violated("shape.crosswalk.lead", "U-turn straight lead does not clear Crosswalk");
    return satisfied("shape.crosswalk");
}

}  // 命名空间 isg
