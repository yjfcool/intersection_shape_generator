// Focused diagnostic for conn 74|76 (100000643.json) and conn 26 (intersection_jd.json)
// - For 74|76: dump full geometry, find ALL interior intersections, check crosswalk position
// - For 26: dump geometry, check G1, self-intersection, fence overflow
#include "constraints/boundary_safety.h"
#include "constraints/cluster_order.h"
#include "constraints/fence_check.h"
#include "curve/curve_utils.h"
#include "geometry/predicates.h"
#include "intersection_shape_generator.h"
#include "io/iodata_json.h"
#include "optimizer/sdf_field.h"
#include "utils.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <unordered_map>
#include <unordered_set>

using namespace isg;

static std::unordered_map<ConnId, const ConnectivityCurve*> curveMap(const IntersectionOutput& output) {
    std::unordered_map<ConnId, const ConnectivityCurve*> curves;
    for (const auto& cc : output.connectivity_curves) curves[cc.id] = &cc;
    return curves;
}

static const char* boundaryTypeName(Boundary::Type t) {
    switch (t) {
        case Boundary::Type::RoadEdge: return "RoadEdge";
        case Boundary::Type::MedianStrip: return "MedianStrip";
        case Boundary::Type::GreenBelt: return "GreenBelt";
        default: return "Other";
    }
}

// 逐条 Boundary 列出与曲线的非端点接触点，用于区分"真实穿越"与"端点附近贴合"。
// 审计的 physical.boundary 只给布尔量，定位违约来源时需要知道是哪条边缘、
// 交点离曲线首尾多远：离端点很近说明是连接点贴合，深入中段才是真正穿行。
static void dumpBoundaryContacts(const BezierCurve& c, const IntersectionInput& input) {
    if (input.boundaries.empty())
        return;
    const BoundarySafetyResult safety = curveBoundarySafetyForInput(c, input, 240, 0.75, 0.10, 0.05);
    printf("  boundary_safety: intersects=%s outside_road_edge=%s penalty=%.3f\n",
           safety.intersects ? "YES" : "no",
           safety.outside_road_edge ? "YES" : "no", safety.outside_penalty);
    if (!safety.intersects && !safety.outside_road_edge)
        return;
    auto pts = c.sampleByArcLength(240);
    for (const auto& b : input.boundaries) {
        const auto& bp = b.geometry.points;
        if (bp.size() < 2) continue;
        int n_hit = 0;
        double deepest = -1.0;
        Vec2d deepest_pt(0, 0);
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            for (size_t j = 0; j + 1 < bp.size(); ++j) {
                Vec2d ba(bp[j].x(), bp[j].y()), bb(bp[j + 1].x(), bp[j + 1].y());
                Vec2d ipt;
                if (!segmentsIntersect(pts[i], pts[i + 1], ba, bb, &ipt)) continue;
                double d = std::min((ipt - c.startPt()).norm(), (ipt - c.endPt()).norm());
                if (d <= 0.10) continue;  // 真实连接点的浮点误差
                ++n_hit;
                if (d > deepest) { deepest = d; deepest_pt = ipt; }
            }
        }
        if (n_hit > 0)
            printf("    boundary %s [%s] hits=%d deepest_from_endpoint=%.2fm at (%.2f,%.2f)\n",
                   b.id.c_str(), boundaryTypeName(b.type), n_hit, deepest,
                   deepest_pt.x(), deepest_pt.y());
    }
}

static void dumpConn(const char* id, const IntersectionInput& input, const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    auto it = cmap.find(id);
    if (it == cmap.end() || !it->second->curve) {
        printf("  %s: missing\n", id);
        return;
    }
    const auto& c = *it->second->curve;
    auto entry = input.entryPtDir(it->second->entry_lane_id);
    auto exit_ = input.exitPtDir(it->second->exit_lane_id);
    Vec2d p0 = entry.first; Vec2d T0 = entry.second.norm() > 1e-8 ? entry.second.normalized() : Vec2d(1,0);
    Vec2d p1 = exit_.first;  Vec2d T1 = exit_.second.norm() > 1e-8 ? exit_.second.normalized() : Vec2d(1,0);
    printf("\n==== %s ====\n", id);
    printf("  entry_lane=%s exit_lane=%s\n", it->second->entry_lane_id.c_str(), it->second->exit_lane_id.c_str());
    printf("  p0=(%.2f,%.2f) T0=(%.3f,%.3f)\n", p0.x(), p0.y(), T0.x(), T0.y());
    printf("  p1=(%.2f,%.2f) T1=(%.3f,%.3f)\n", p1.x(), p1.y(), T1.x(), T1.y());
    printf("  chord=%.3f arc=%.3f arc/chord=%.3f maxk=%.3f\n",
           (p1-p0).norm(), c.arcLength(),
           (p1-p0).norm()>1e-6 ? c.arcLength()/(p1-p0).norm() : 0.0,
           c.maxCurvature(40));
    Vec2d st = c.startTan().norm() > 1e-8 ? c.startTan().normalized() : Vec2d(1,0);
    Vec2d et = c.endTan().norm()   > 1e-8 ? c.endTan().normalized()   : Vec2d(1,0);
    printf("  G1 cos0=%.4f cos1=%.4f\n", st.dot(T0), et.dot(T1));
    printf("  status=%d reason=%s\n", (int)it->second->status, it->second->violation.reason.c_str());
    printf("  max_obstacle_pen=%.3f max_fence_overflow=%.3f exempt_crosses=%zu\n",
           it->second->violation.max_obstacle_penetration,
           it->second->violation.max_fence_overflow,
           it->second->violation.exempt_crosses.size());
    // Control points
    for (size_t s = 0; s < c.segs.size(); ++s) {
        printf("  seg[%zu] ctrl: ", s);
        for (int k = 0; k < 4; ++k)
            printf("(%.2f,%.2f)%s", c.segs[s].ctrl[k].x(), c.segs[s].ctrl[k].y(), k<3?" ":"");
        printf("\n");
    }
    // Self-intersection check
    bool self_x = curveSelfIntersectsBusiness(c, 1.0);
    printf("  self_intersects(ep=1.0): %s\n", self_x ? "YES" : "no");
    // Fence overflow
    if (!input.area.geometry.outer.empty()) {
        auto pts = c.sampleByArcLength(80);
        double max_out = 0; int n_out = 0;
        for (auto& pt : pts) {
            if (!polygonContains(input.area.geometry, pt)) {
                double d = pointToPolygonDist(pt, input.area.geometry);
                if (d > 0.10) { max_out = std::max(max_out, d); ++n_out; }
            }
        }
        printf("  fence_overflow: max=%.3f n_out_pts=%d/%zu\n", max_out, n_out, pts.size());
    }
    dumpBoundaryContacts(c, input);
}

static void findAllIntersections(const char* a_id, const char* b_id,
                                  const IntersectionInput& input, const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    auto ia = cmap.find(a_id);
    auto ib = cmap.find(b_id);
    if (ia == cmap.end() || ib == cmap.end() || !ia->second->curve || !ib->second->curve) {
        printf("  %s-%s: missing\n", a_id, b_id);
        return;
    }
    const auto& a = *ia->second->curve;
    const auto& b = *ib->second->curve;
    printf("\n  ---- Intersections %s <-> %s ----\n", a_id, b_id);
    printf("  a: start=(%.2f,%.2f) end=(%.2f,%.2f)\n", a.startPt().x(), a.startPt().y(), a.endPt().x(), a.endPt().y());
    printf("  b: start=(%.2f,%.2f) end=(%.2f,%.2f)\n", b.startPt().x(), b.startPt().y(), b.endPt().x(), b.endPt().y());
    auto pa = a.sampleByArcLength(120);
    auto pb = b.sampleByArcLength(120);
    int n_interior = 0, n_endpoint = 0;
    double min_interior_d = 1e18, max_interior_d = 0;
    for (size_t i = 0; i+1 < pa.size(); ++i) {
        for (size_t j = 0; j+1 < pb.size(); ++j) {
            Vec2d ipt;
            if (!segmentsIntersect(pa[i], pa[i+1], pb[j], pb[j+1], &ipt)) continue;
            double da = std::min((ipt - a.startPt()).norm(), (ipt - a.endPt()).norm());
            double db = std::min((ipt - b.startPt()).norm(), (ipt - b.endPt()).norm());
            double dmin = std::min(da, db);
            if (dmin > 1.5) {
                ++n_interior;
                min_interior_d = std::min(min_interior_d, dmin);
                max_interior_d = std::max(max_interior_d, dmin);
                if (n_interior <= 6)
                    printf("    interior isect at (%.2f,%.2f)  d_to_a=%.2f d_to_b=%.2f\n",
                           ipt.x(), ipt.y(), da, db);
            } else {
                ++n_endpoint;
            }
        }
    }
    printf("    total: %d interior (d_min=%.2f, d_max=%.2f), %d endpoint-zone\n",
           n_interior, min_interior_d==1e18?0.0:min_interior_d, max_interior_d, n_endpoint);
    // Cluster pair info
    ClusterOrderSolver solver;
    solver.build(input.connectivities, input.lanes, input.lane_groups, input.crosswalks);
    const CurvePair* pair = nullptr;
    for (auto& p : solver.pairs()) {
        if ((p.id_a==a_id && p.id_b==b_id) || (p.id_a==b_id && p.id_b==a_id)) { pair = &p; break; }
    }
    if (pair) {
        printf("    pair: exempt=%d shared_ep=%d expected_side=%d ref_perp=(%.3f,%.3f)\n",
               (int)pair->exempt, (int)pair->shared_endpoint, pair->expected_side,
               pair->ref_perp.x(), pair->ref_perp.y());
        printf("    pair_ids: id_a=%s id_b=%s\n",
               pair->id_a.c_str(), pair->id_b.c_str());
    }
}

// 打印某连接"朴素单段候选"（若干 alpha）与各条 Boundary 的接触情况。
// 生成侧的物理否决只给计数，定位"是哪条边缘把自然直行挤走"时需要逐 alpha、
// 逐 Boundary 的明细：参数前缀 `~` 触发本模式。
static void dumpNaturalCandidates(const char* id, const IntersectionInput& input,
                                  const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    auto it = cmap.find(id);
    if (it == cmap.end()) { printf("  ~%s: missing\n", id); return; }
    auto entry = input.entryPtDir(it->second->entry_lane_id);
    auto exit_ = input.exitPtDir(it->second->exit_lane_id);
    if (entry.second.norm() < 1e-8 || exit_.second.norm() < 1e-8) return;
    Vec2d p0 = entry.first, p1 = exit_.first;
    Vec2d T0 = entry.second.normalized(), T1 = exit_.second.normalized();
    printf("\n==== ~%s natural single-cubic candidates ====\n", id);
    for (double alpha : {0.08, 0.12, 0.18, 0.24, 0.30, 0.36, 0.40, 0.46, 0.52, 0.60}) {
        BezierCurve cand;
        cand.segs.push_back(makeCubicG1(p0, T0, p1, T1, alpha));
        printf("  alpha=%.2f arc/chord=%.4f maxk=%.4f\n", alpha,
               cand.arcLength() / std::max(1e-9, (p1 - p0).norm()), cand.maxCurvature(40));
        dumpBoundaryContacts(cand, input);
    }
}

// Sweep independent endpoint handle lengths to determine whether a constrained
// single cubic exists before adding more waypoint segments to a repair.
static void dumpSingleCubicHandleGrid(const char* id,
                                      const IntersectionInput& input,
                                      const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    auto it = cmap.find(id);
    if (it == cmap.end()) return;
    const auto entry = input.entryPtDir(it->second->entry_lane_id);
    const auto exit_ = input.exitPtDir(it->second->exit_lane_id);
    const Vec2d p0 = entry.first, p1 = exit_.first;
    const Vec2d chord = p1 - p0;
    if (chord.norm() < 1e-8) return;
    const Vec2d t0 = entry.second.norm() > 1e-8
        ? entry.second.normalized() : chord.normalized();
    const Vec2d t1 = exit_.second.norm() > 1e-8
        ? exit_.second.normalized() : chord.normalized();
    const auto bounds = ordinarySingleCubicHandleBounds(
        p0, t0, p1, t1, true);
    std::vector<const ConnectivityCurve*> siblings;
    ClusterOrderSolver solver;
    solver.build(input.connectivities, input.lanes, input.lane_groups,
                 input.crosswalks);
    for (const auto& pair : solver.pairs()) {
        const ConnId other = pair.id_a == id ? pair.id_b
                           : pair.id_b == id ? pair.id_a : ConnId();
        auto sibling = cmap.find(other);
        if (!other.empty() && sibling != cmap.end() && sibling->second->curve)
            siblings.push_back(sibling->second);
    }
    int control_valid = 0, shape_safe = 0, physical_safe = 0, sibling_safe = 0;
    int obstacle_reject = 0, boundary_reject = 0, road_edge_reject = 0;
    int fence_reject = 0;
    std::unordered_map<std::string, int> nearest_boundary_hits;
    bool found = false;
    double best_score = std::numeric_limits<double>::infinity();
    double best_f0 = 0.0, best_f1 = 0.0;
    BezierCurve best_candidate;
    SDFField sdf;
    if (!input.obstacles.empty())
        sdf.build(input.area.geometry.bbox(), input.obstacles, 0.2,
                  obstacleAvoidanceClearanceForMode(input.mode));
    printf("\n==== ^%s independent single-cubic handle grid ====\n", id);
    printf("  bounds h0=[%.3f,%.3f] h1=[%.3f,%.3f] cluster_siblings=%zu\n",
           bounds.start_min, bounds.start_max, bounds.end_min,
           bounds.end_max, siblings.size());
    for (int i = 1; i <= 50; ++i) {
        const double f0 = i * 0.02;
        const double h0 = std::max(bounds.start_min,
                                   f0 * bounds.start_max);
        for (int j = 1; j <= 50; ++j) {
            const double f1 = j * 0.02;
            const double h1 = std::max(bounds.end_min,
                                       f1 * bounds.end_max);
            BezierSegment segment;
            segment.ctrl[0] = p0;
            segment.ctrl[1] = p0 + bounds.start_dir * h0;
            segment.ctrl[2] = p1 - bounds.end_dir * h1;
            segment.ctrl[3] = p1;
            BezierCurve candidate;
            candidate.segs.push_back(segment);
            if (!ordinarySingleCubicControlsValid(
                    candidate, p0, t0, p1, t1, 1e-5, true) ||
                curveSelfIntersectsBusiness(candidate, 1.0))
                continue;
            ++control_valid;
            const double ratio = candidate.arcLength() / chord.norm();
            if (ratio > 1.08 || candidate.maxCurvature(40) > 3.0)
                continue;
            ++shape_safe;
            const BoundarySafetyResult boundary =
                curveBoundarySafetyForInput(candidate, input, 96, 0.75);
            const auto samples = candidate.sampleByArcLength(96);
            const bool outside_fence =
                !input.area.geometry.outer.empty() &&
                !curveInsideFence(candidate, input.area.geometry, 64);
            const bool obstacle_hit = sdf.valid() && std::any_of(
                samples.begin(), samples.end(), [&](const Vec2d& point) {
                    return sdf.queryWithGrad(point).first < 0.0;
                }) || curveIntersectsObstaclesForAudit(candidate, input.obstacles);
            const bool boundary_hit = boundary.intersects ||
                                      boundary.outside_road_edge;
            const double road_edge_clearance =
                roadEdgeAvoidanceClearanceForMode(input.mode);
            const RoadEdgeClearanceMeasure road_edge =
                measureCurveRoadEdgeClearanceForAudit(
                    candidate, input.boundaries, Boundary::Type::RoadEdge,
                    road_edge_clearance, 128, 1e-4);
            const bool road_edge_hit = road_edge_clearance > 0.0 &&
                road_edge.deficit > kRoadEdgeClearanceRoundingTol;
            const bool fence_hit = outside_fence ||
                (!input.area.geometry.outer.empty() &&
                 std::any_of(samples.begin(), samples.end(),
                             [&](const Vec2d& point) {
                                 return !polygonContains(input.area.geometry, point);
                             }));
            obstacle_reject += obstacle_hit ? 1 : 0;
            boundary_reject += boundary_hit ? 1 : 0;
            road_edge_reject += road_edge_hit ? 1 : 0;
            fence_reject += fence_hit ? 1 : 0;
            if (boundary_hit) {
                double nearest = std::numeric_limits<double>::infinity();
                std::string nearest_id;
                for (const auto& bnd : input.boundaries) {
                    double d = std::numeric_limits<double>::infinity();
                    for (std::size_t k = 0; k + 1 < bnd.geometry.points.size(); ++k) {
                        const Vec2d a = xyOf(bnd.geometry.points[k]);
                        const Vec2d b = xyOf(bnd.geometry.points[k + 1]);
                        for (const auto& point : samples)
                            d = std::min(d, pointToSegment(point, a, b).first);
                    }
                    if (d < nearest) { nearest = d; nearest_id = bnd.id; }
                }
                if (!nearest_id.empty()) ++nearest_boundary_hits[nearest_id];
                for (const auto& bnd : input.boundaries) {
                    bool hit = false;
                    double min_dist = std::numeric_limits<double>::infinity();
                    const auto& bp = bnd.geometry.points;
                    for (std::size_t si = 0; si + 1 < samples.size() && !hit; ++si) {
                        for (std::size_t bi = 0; bi + 1 < bp.size(); ++bi) {
                            min_dist = std::min(min_dist,
                                pointToSegment(samples[si], xyOf(bp[bi]), xyOf(bp[bi + 1])).first);
                            min_dist = std::min(min_dist,
                                pointToSegment(samples[si + 1], xyOf(bp[bi]), xyOf(bp[bi + 1])).first);
                            if (segmentsIntersect(samples[si], samples[si + 1],
                                                  xyOf(bp[bi]), xyOf(bp[bi + 1]))) {
                                hit = true;
                                break;
                            }
                        }
                    }
                    if (hit) ++nearest_boundary_hits[std::string("hit:") + bnd.id];
                    if (bnd.type == Boundary::Type::RoadEdge && min_dist < 1.0)
                        ++nearest_boundary_hits[std::string("near:") + bnd.id];
                }
            }
            if (obstacle_hit || boundary_hit || road_edge_hit || fence_hit)
                continue;
            ++physical_safe;
            bool cross = false;
            for (const auto* sibling : siblings) {
                if (curvesIntersectBusiness(candidate, *sibling->curve, 1.5)) {
                    cross = true;
                    break;
                }
            }
            if (cross) continue;
            ++sibling_safe;
            const double score = std::abs(ratio - 1.0) +
                                 0.01 * candidate.maxCurvature(40);
            if (!found || score < best_score) {
                found = true;
                best_score = score;
                best_f0 = f0;
                best_f1 = f1;
                best_candidate = candidate;
            }
        }
    }
    printf("  valid controls=%d shape-safe=%d physical-safe=%d no-sibling-cross=%d\n",
           control_valid, shape_safe, physical_safe, sibling_safe);
    printf("  rejected by obstacle=%d boundary=%d road-edge-clearance=%d fence=%d (overlapping counts)\n",
           obstacle_reject, boundary_reject, road_edge_reject, fence_reject);
    if (!nearest_boundary_hits.empty()) {
        printf("  nearest boundary among rejected candidates:");
        for (const auto& pair : nearest_boundary_hits)
            printf(" %s=%d", pair.first.c_str(), pair.second);
        printf("\n");
    }
    if (found) {
        printf("  best feasible f0=%.2f f1=%.2f arc/chord=%.4f maxk=%.4f\n",
               best_f0, best_f1,
               best_candidate.arcLength() / chord.norm(),
               best_candidate.maxCurvature(40));
        for (int k = 0; k < 4; ++k)
            printf("    P%d=(%.3f,%.3f)\n", k,
                   best_candidate.segs.front().ctrl[k].x(),
                   best_candidate.segs.front().ctrl[k].y());
    }
}

// 诊断严格普通单段控制域之外是否存在几何可行解。该模式不改变生产规则，
// 仅回答“把手放宽到弦长数倍后，四控制点一段是否能绕过边缘”的可行性问题。
static void dumpBroadSingleCubicHandleGrid(const char* id,
                                           const IntersectionInput& input,
                                           const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    auto it = cmap.find(id);
    if (it == cmap.end()) return;
    const auto entry = input.entryPtDir(it->second->entry_lane_id);
    const auto exit_ = input.exitPtDir(it->second->exit_lane_id);
    const Vec2d p0 = entry.first, p1 = exit_.first;
    const double chord_len = (p1 - p0).norm();
    if (chord_len < 1e-8 || entry.second.norm() < 1e-8 || exit_.second.norm() < 1e-8)
        return;
    const Vec2d t0 = entry.second.normalized();
    const Vec2d t1 = exit_.second.normalized();
    SDFField sdf;
    if (!input.obstacles.empty())
        sdf.build(input.area.geometry.bbox(), input.obstacles, 0.2,
                  obstacleAvoidanceClearanceForMode(input.mode));
    int valid = 0, physical = 0, shape = 0;
    double best_score = std::numeric_limits<double>::infinity();
    BezierCurve best;
    for (int i = 1; i <= 80; ++i) {
        const double h0 = chord_len * (0.01 * i);
        for (int j = 1; j <= 80; ++j) {
            const double h1 = chord_len * (0.01 * j);
            BezierSegment seg;
            seg.ctrl[0] = p0;
            seg.ctrl[1] = p0 + h0 * t0;
            seg.ctrl[2] = p1 - h1 * t1;
            seg.ctrl[3] = p1;
            BezierCurve candidate;
            candidate.segs.push_back(seg);
            ++valid;
            const double ratio = candidate.arcLength() / chord_len;
            double max_lateral = 0.0;
            const Vec2d chord_dir = (p1 - p0).normalized();
            for (const auto& point : candidate.sampleByArcLength(96))
                max_lateral = std::max(max_lateral,
                    std::abs(cross2d(chord_dir, point - p0)));
            if (ratio > 1.20 || max_lateral / chord_len > 0.25 ||
                candidate.maxCurvature(80) > 2.0 || curveSelfIntersectsBusiness(candidate, 1.0)) {
                ++shape;
                continue;
            }
            const BoundarySafetyResult boundary =
                curveBoundarySafetyForInput(candidate, input, 160, 0.75);
            const bool outside_fence = !input.area.geometry.outer.empty() &&
                !curveInsideFence(candidate, input.area.geometry, 128);
            const auto samples = candidate.sampleByArcLength(160);
            const bool obstacle_hit = sdf.valid() && std::any_of(
                samples.begin(), samples.end(), [&](const Vec2d& point) {
                    return sdf.queryWithGrad(point).first < 0.0;
                });
            if (boundary.intersects || boundary.outside_road_edge || outside_fence || obstacle_hit)
                continue;
            ++physical;
            const double score = candidate.arcLength() + 10.0 * candidate.maxCurvature(80);
            if (score < best_score) { best_score = score; best = candidate; }
        }
    }
    printf("\n==== ^broad%s single-cubic handle grid ====\n", id);
    printf("  valid=%d shape_safe=%d physical_safe=%d max_handle=%.3fm\n",
           valid, shape, physical, 0.80 * chord_len);
    if (!best.empty()) {
        printf("  best arc/chord=%.4f maxk=%.4f\n",
               best.arcLength() / chord_len, best.maxCurvature(80));
        for (int k = 0; k < 4; ++k)
            printf("    P%d=(%.3f,%.3f)\n", k,
                   best.segs.front().ctrl[k].x(), best.segs.front().ctrl[k].y());
    }
}

// 在 56/57/58 共享入口族中联合枚举非对称单段候选。该诊断把 58 的当前
// 避让曲线作为固定兄弟，回答 56/57 是否能同时改为单段且不产生同簇相交；
// 它只用于确认生产候选池的缺口，不改变生成规则。
static void dumpJointBroad56Family(const IntersectionInput& input,
                                   const IntersectionOutput& output) {
    auto cmap = curveMap(output);
    const std::array<std::string, 2> ids = {"56", "57"};
    struct CandidateSet { std::vector<BezierCurve> curves; } sets[2];
    SDFField sdf;
    if (!input.obstacles.empty())
        sdf.build(input.area.geometry.bbox(), input.obstacles, 0.2,
                  obstacleAvoidanceClearanceForMode(input.mode));
    auto physical = [&](const BezierCurve& c) {
        const auto boundary = curveBoundarySafetyForInput(c, input, 180, 0.75);
        const bool outside = !input.area.geometry.outer.empty() &&
            !curveInsideFence(c, input.area.geometry, 128);
        const auto samples = c.sampleByArcLength(180);
        const bool obstacle = sdf.valid() && std::any_of(
            samples.begin(), samples.end(), [&](const Vec2d& p) {
                return sdf.queryWithGrad(p).first < 0.0;
            });
        return !boundary.intersects && !boundary.outside_road_edge &&
               !outside && !obstacle && !curveSelfIntersectsBusiness(c, 1.0);
    };
    for (int si = 0; si < 2; ++si) {
        auto it = cmap.find(ids[si]);
        if (it == cmap.end() || !it->second->curve)
            continue;
        const auto entry = input.entryPtDir(it->second->entry_lane_id);
        const auto exit_ = input.exitPtDir(it->second->exit_lane_id);
        const Vec2d p0 = entry.first, p1 = exit_.first;
        const double chord = (p1 - p0).norm();
        const Vec2d t0 = entry.second.normalized();
        const Vec2d t1 = exit_.second.normalized();
        for (int i = 1; i <= 80; ++i) {
            for (int j = 1; j <= 80; ++j) {
                BezierSegment seg;
                seg.ctrl[0] = p0;
                seg.ctrl[1] = p0 + (0.01 * i * chord) * t0;
                seg.ctrl[2] = p1 - (0.01 * j * chord) * t1;
                seg.ctrl[3] = p1;
                BezierCurve c;
                c.segs.push_back(seg);
                if (c.arcLength() / chord > 1.20 || c.maxCurvature(80) > 2.0 ||
                    !physical(c))
                    continue;
                sets[si].curves.push_back(std::move(c));
            }
        }
    }
    const auto fixed58 = cmap.find("58");
    std::size_t pairs = 0;
    double best = std::numeric_limits<double>::infinity();
    BezierCurve best56, best57;
    if (fixed58 != cmap.end() && fixed58->second->curve) {
        for (const auto& a : sets[0].curves) {
            if (curvesIntersectBusiness(a, *fixed58->second->curve, 1.5))
                continue;
            for (const auto& b : sets[1].curves) {
                if (curvesIntersectBusiness(b, *fixed58->second->curve, 1.5) ||
                    curvesIntersectBusiness(a, b, 1.5))
                    continue;
                ++pairs;
                const double score = a.arcLength() + b.arcLength() +
                    10.0 * (a.maxCurvature(80) + b.maxCurvature(80));
                if (score < best) {
                    best = score; best56 = a; best57 = b;
                }
            }
        }
    }
    printf("\n==== ^joint56/57 with fixed 58 ====\n");
    printf("  physical candidates: 56=%zu 57=%zu compatible pairs=%zu\n",
           sets[0].curves.size(), sets[1].curves.size(), pairs);
    if (pairs > 0) {
        for (const auto* item : {&best56, &best57}) {
            printf("  best: ");
            for (const auto& p : item->segs.front().ctrl)
                printf("(%.3f,%.3f) ", p.x(), p.y());
            printf("\n");
        }
    }
}

static void dumpCrosswalks(const IntersectionInput& input) {
    printf("\n  ---- Crosswalks (count=%zu) ----\n", input.crosswalks.size());
    for (auto& cw : input.crosswalks) {
        printf("  cw %s: outer_pts=%zu\n", cw.id.c_str(), cw.geometry.outer.size());
        for (auto& p : cw.geometry.outer)
            printf("    (%.2f,%.2f)\n", p.x(), p.y());
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <data.json>\n", argv[0]);
        return 1;
    }
    std::string path = argv[1];
    IntersectionInput input = IntersectionIO::loadFromFile(path);
    // This opt-in diagnostic keeps the three shared-entry straight connections
    // so the single-cubic feasibility check can run without generating all 91
    // unrelated curves in the full intersection.
    if (argc >= 3 && std::string(argv[2]) == "--straight-56-family") {
        const std::unordered_set<ConnId> family = {"56", "57", "58"};
        input.connectivities.erase(
            std::remove_if(input.connectivities.begin(),
                           input.connectivities.end(),
                           [&](const Connectivity& conn) {
                               return family.count(conn.id) == 0;
                           }),
            input.connectivities.end());
    }
    fprintf(stderr, "Loaded %s: %zu conns, %zu lanes, %zu crosswalks\n",
            path.c_str(), input.connectivities.size(), input.lanes.size(), input.crosswalks.size());

    IntersectionShapeGenerator gen;
    IntersectionOutput output;
    if (!gen.generate(input, output)) {
        fprintf(stderr, "Generation failed\n");
        return 1;
    }
    fprintf(stderr, "Generated %zu curves\n", output.connectivity_curves.size());
    // 可选精确快照用于离线复现配对与候选域，不改变生成输入或输出。
    if (std::getenv("ISG_DUMP_CURVE_SNAPSHOT")) {
        for (const auto& result : output.connectivity_curves) {
            if (!result.curve) continue;
            printf("SNAPSHOT %s %zu", result.id.c_str(), result.curve->segs.size());
            for (const auto& segment : result.curve->segs)
                for (const auto& point : segment.ctrl)
                    printf(" %.17g %.17g", point.x(), point.y());
            printf("\n");
        }
    }


    // 临时需求允许机动穿行安全岛，独立审计同步暂停安全岛障碍合并。
    // for (const auto& island : input.safety_islands)
    //     input.obstacles.push_back(Obstacle{island.id, island.geometry});

    dumpCrosswalks(input);

    // Pick which conns to inspect from argv[2..], skipping the optional subset selector.
    if (argc >= 3) {
        for (int i = 2; i < argc; ++i) {
            if (std::string(argv[i]) == "--straight-56-family") continue;
            const char* target = argv[i];
            // If it contains a |, treat as a pair
            std::string s(target);
            auto bar = s.find('|');
            if (bar != std::string::npos) {
                std::string a = s.substr(0, bar);
                std::string b = s.substr(bar+1);
                findAllIntersections(a.c_str(), b.c_str(), input, output);
            } else if (!s.empty() && s[0] == '~') {
                dumpNaturalCandidates(s.substr(1).c_str(), input, output);
            } else if (!s.empty() && s[0] == '^') {
                if (s.rfind("^broad", 0) == 0)
                    dumpBroadSingleCubicHandleGrid(s.substr(6).c_str(), input, output);
                else if (s == "^joint56")
                    dumpJointBroad56Family(input, output);
                else
                    dumpSingleCubicHandleGrid(s.substr(1).c_str(), input, output);
            } else {
                dumpConn(target, input, output);
            }
        }
    }
    return 0;
}
