#pragma once

#include "types.h"
#include "curve/curve_utils.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

namespace isg {

// 避让约束唯一允许的端点误差。该误差只用于识别曲线自身的真实首点/尾点，
// 不用于放宽 Boundary 端点，也不允许把端点后的贴合、重叠或穿越隐藏掉。
static constexpr double kConnectionPointTolerance = 1e-4;

// 临时对照开关：设置 ISG_LEGACY_SHAPE=1 时，端点擦碰豁免与转角超量门禁全部退回
// 旧行为，用于在同一个二进制里对比回归基线。
inline bool isgLegacyShapeGates() {
    static const bool legacy = std::getenv("ISG_LEGACY_SHAPE") != nullptr;
    return legacy;
}

// 临时归因开关：单独退回三项改动之一，用于定位回归来源。
inline bool isgLegacyExcess() {
    static const bool legacy = std::getenv("ISG_LEGACY_EXCESS") != nullptr;
    return legacy || isgLegacyShapeGates();
}
inline bool isgLegacySegTie() {
    static const bool legacy = std::getenv("ISG_LEGACY_SEGTIE") != nullptr;
    return legacy || isgLegacyShapeGates();
}

struct BoundarySafetySegment {
    Vec2d a{0, 0};
    Vec2d b{0, 0};
    BoundingBox2d bbox;
    double len = 0.0;
    double center_signed = 0.0;
    bool road_edge = false;
    bool center_side_reliable = true;
    bool a_is_boundary_endpoint = false;
    bool b_is_boundary_endpoint = false;
    Vec2d boundary_front{0, 0};
    Vec2d boundary_back{0, 0};
    double distance_from_front = 0.0;
    double distance_to_back = 0.0;
};

struct BoundarySafetyResult {
    bool intersects = false;
    bool outside_road_edge = false;
    double outside_penalty = 0.0;
};

// 判断曲线采样线段与 Boundary 线段的接触是否超出曲线真实首/尾连接点。
// 非平行线段只有一个交点；共线时必须检查完整重叠区间，否则仅用
// segmentsIntersect 返回的中点可能把“从首点开始的贴合/重叠”错误当成合法连接。
inline bool segmentHasForbiddenBoundaryContact(
        const Vec2d& curve_a, const Vec2d& curve_b,
        const Vec2d& boundary_a, const Vec2d& boundary_b,
        const Vec2d& curve_start, const Vec2d& curve_end,
        double endpoint_tol = kConnectionPointTolerance) {
    const double tol = std::min(
        std::max(0.0, endpoint_tol), kConnectionPointTolerance);
    Vec2d curve_delta = curve_b - curve_a;
    Vec2d boundary_delta = boundary_b - boundary_a;
    if (curve_delta.norm() < 1e-10 || boundary_delta.norm() < 1e-10)
        return false;
    if (!segmentsIntersect(
            curve_a, curve_b, boundary_a, boundary_b, nullptr))
        return false;

    auto outside_endpoint_tolerance = [&](const Vec2d& point) {
        return (point - curve_start).norm() > tol &&
               (point - curve_end).norm() > tol;
    };

    const double denominator = cross2d(curve_delta, boundary_delta);
    if (std::abs(denominator) > 1e-12) {
        Vec2d intersection;
        if (!segmentsIntersect(
                curve_a, curve_b, boundary_a, boundary_b, &intersection))
            return false;
        return outside_endpoint_tolerance(intersection);
    }

    const double curve_len2 = curve_delta.squaredNorm();
    const double t0 = (boundary_a - curve_a).dot(curve_delta) / curve_len2;
    const double t1 = (boundary_b - curve_a).dot(curve_delta) / curve_len2;
    const double lo = std::max(0.0, std::min(t0, t1));
    const double hi = std::min(1.0, std::max(t0, t1));
    if (lo > hi + 1e-9)
        return false;
    // Five probes cover both ends and the interior of the overlap interval.
    // The interval is at most one sampled curve segment, so this also catches
    // a contact that starts at a curve endpoint and continues beyond it.
    for (int i = 0; i <= 4; ++i) {
        const double t = lo + (hi - lo) * static_cast<double>(i) / 4.0;
        if (outside_endpoint_tolerance(curve_a + t * curve_delta))
            return true;
    }
    return false;
}

/// RoadEdge 若整条折线都贴着精细 area.outer，则它只是围栏轮廓的重复报告，
/// 不能再以路口中心侧把有限边外推成无限半平面。逐段采样避免仅端点贴近围栏、
/// 中间却横穿路口的长边被误分类；该判据只影响中心侧，真实相交和净距仍照常检查。
inline bool roadEdgeDuplicatesFenceOutline(
        const Boundary& boundary, const Polygon2d* fence_outline,
        double max_distance = 0.60, double sample_spacing = 0.25) {
    if (boundary.type != Boundary::Type::RoadEdge || !fence_outline ||
        fence_outline->outer.size() < 2 || boundary.geometry.points.size() < 2)
        return false;

    const auto& edge = boundary.geometry.points;
    const auto& ring = fence_outline->outer;
    const double spacing = std::max(0.05, sample_spacing);
    for (int i = 0; i + 1 < (int)edge.size(); ++i) {
        const Vec2d a = edge[i];
        const Vec2d b = edge[i + 1];
        const double length = (b - a).norm();
        if (length < 1e-8)
            continue;
        const int samples = std::max(1, (int)std::ceil(length / spacing));
        for (int s = 0; s <= samples; ++s) {
            const Vec2d point = a + (double)s / (double)samples * (b - a);
            double distance = std::numeric_limits<double>::infinity();
            for (int r = 0; r < (int)ring.size(); ++r) {
                const Vec2d ra = ring[r];
                const Vec2d rb = ring[(r + 1) % ring.size()];
                distance = std::min(distance, pointToSegment(point, ra, rb).first);
            }
            if (distance > max_distance)
                return false;
        }
    }
    return true;
}

template <typename SegmentT>
inline bool roadEdgeAdherentContactAllowed(
        const Vec2d& curve_a, const Vec2d& curve_b,
        const SegmentT& boundary_seg, double min_abs_dot = 0.92,
        double adherent_tol = 0.12) {
    if (!boundary_seg.road_edge)
        return false;
    Vec2d cd = curve_b - curve_a;
    Vec2d bd = boundary_seg.b - boundary_seg.a;
    if (cd.norm() < 1e-8 || bd.norm() < 1e-8)
        return false;
    if (std::abs(cd.normalized().dot(bd.normalized())) < min_abs_dot)
        return false;
    return pointToSegment(curve_a, boundary_seg.a, boundary_seg.b).first <= adherent_tol &&
           pointToSegment(curve_b, boundary_seg.a, boundary_seg.b).first <= adherent_tol;
}

template <typename SegmentT>
inline double signedDistanceToBoundarySegmentLine(
        const Vec2d& pt, const SegmentT& boundary_seg) {
    Vec2d bd = boundary_seg.b - boundary_seg.a;
    double len = bd.norm();
    if (len < 1e-8)
        return 0.0;
    return cross2d(bd, pt - boundary_seg.a) / len;
}

template <typename SegmentT>
inline bool roadEdgeVertexTangentialContactAllowed(
        const std::vector<Vec2d>& pts, int seg_index, const Vec2d& isect,
        const SegmentT& boundary_seg, double min_abs_dot = 0.90,
        double curve_cut_tol = 0.12, double adherent_tol = 0.12,
        double side_tol = 1e-3) {
    if (!boundary_seg.road_edge)
        return false;
    Vec2d bd = boundary_seg.b - boundary_seg.a;
    if (bd.norm() < 1e-8)
        return false;

    int vertex = -1;
    if ((isect - pts[seg_index]).norm() <= curve_cut_tol)
        vertex = seg_index;
    if ((isect - pts[seg_index + 1]).norm() <= curve_cut_tol)
        vertex = seg_index + 1;
    if (vertex < 0)
        return false;

    bool prev_adherent = vertex > 0 &&
        roadEdgeAdherentContactAllowed(
            pts[vertex - 1], pts[vertex], boundary_seg, min_abs_dot, adherent_tol);
    bool next_adherent = vertex + 1 < (int)pts.size() &&
        roadEdgeAdherentContactAllowed(
            pts[vertex], pts[vertex + 1], boundary_seg, min_abs_dot, adherent_tol);

    int prev_idx = -1;
    int next_idx = -1;
    double prev_signed = 0.0;
    double next_signed = 0.0;
    for (int k = vertex - 1; k >= 0; --k) {
        double s = signedDistanceToBoundarySegmentLine(pts[k], boundary_seg);
        if (std::abs(s) > side_tol) {
            prev_idx = k;
            prev_signed = s;
            break;
        }
    }
    for (int k = vertex + 1; k < (int)pts.size(); ++k) {
        double s = signedDistanceToBoundarySegmentLine(pts[k], boundary_seg);
        if (std::abs(s) > side_tol) {
            next_idx = k;
            next_signed = s;
            break;
        }
    }

    bool has_parallel_leg = false;
    if (vertex > 0) {
        Vec2d d = pts[vertex] - pts[vertex - 1];
        has_parallel_leg = has_parallel_leg ||
            (d.norm() > 1e-8 && std::abs(d.normalized().dot(bd.normalized())) >= min_abs_dot);
    }
    if (vertex + 1 < (int)pts.size()) {
        Vec2d d = pts[vertex + 1] - pts[vertex];
        has_parallel_leg = has_parallel_leg ||
            (d.norm() > 1e-8 && std::abs(d.normalized().dot(bd.normalized())) >= min_abs_dot);
    }
    if (!has_parallel_leg && !prev_adherent && !next_adherent)
        return false;

    if (prev_idx >= 0 && next_idx >= 0 &&
        prev_signed * next_signed < -side_tol * side_tol) {
        bool adherent_join = prev_adherent || next_adherent;
        if (!adherent_join)
            return false;
    }

    if (prev_idx < 0 || next_idx < 0)
        return prev_adherent || next_adherent;

    return pointToSegment(isect, boundary_seg.a, boundary_seg.b).first <=
           adherent_tol;
}

inline Vec2d boundarySafetyCenter(const IntersectionInput& input) {
    Vec2d center(0, 0);
    int count = 0;
    for (const auto& conn : input.connectivities) {
        auto entry = input.entryPtDir(conn.entry_lane_id);
        auto exit_ = input.exitPtDir(conn.exit_lane_id);
        center += entry.first;
        center += exit_.first;
        count += 2;
    }
    if (count > 0)
        return center / (double)count;

    for (const auto& lane : input.lanes) {
        for (const auto& pt : lane.geometry.points) {
            center += xyOf(pt);
            ++count;
        }
    }
    if (count > 0)
        return center / (double)count;

    BoundingBox2d box;
    for (const auto& bnd : input.boundaries)
        for (const auto& pt : bnd.geometry.points)
            box.expand(pt);
    if (!box.empty())
        return 0.5 * (box.min_pt + box.max_pt);
    return center;
}

inline std::vector<BoundarySafetySegment> buildBoundarySafetySegments(
        const std::vector<Boundary>& boundaries, const Vec2d& center,
        const std::vector<std::vector<bool>>* /*exempt_masks*/ = nullptr,
        const Polygon2d* fence_outline = nullptr,
        const std::vector<Lane>* road_lanes = nullptr) {
    auto endpointTouchesOtherBoundary = [&](size_t boundary_index,
                                             const Vec2d& point) {
        constexpr double kJunctionTolerance = 1e-3;
        for (size_t other_index = 0; other_index < boundaries.size(); ++other_index) {
            if (other_index == boundary_index)
                continue;
            // 车道开口横断面是新增禁穿门禁，不是原RoadEdge链的延伸见证。
            // 不能因追加横断面而关闭原道路边缘的中心侧安全判定。
            if (boundaries[other_index].id.compare(0,11,"lane_mouth:")==0) continue;
            const auto& other_points = boundaries[other_index].geometry.points;
            for (int i = 0; i + 1 < (int)other_points.size(); ++i) {
                if (pointToSegment(point, other_points[i], other_points[i + 1]).first <=
                    kJunctionTolerance)
                    return true;
            }
        }
        return false;
    };

    std::vector<BoundarySafetySegment> segments;
    for (size_t bi = 0; bi < boundaries.size(); ++bi) {
        const auto& bnd = boundaries[bi];
        const auto& pts = bnd.geometry.points;
        const bool duplicate_fence_outline =
            roadEdgeDuplicatesFenceOutline(bnd, fence_outline);
        std::vector<BoundarySafetySegment> boundary_segments;
        std::vector<double> stations(pts.size(), 0.0);
        for (std::size_t i = 1; i < pts.size(); ++i)
            stations[i] = stations[i - 1] + (pts[i] - pts[i - 1]).norm();
        for (int i = 0; i + 1 < (int)pts.size(); ++i) {
            Vec2d d = pts[i + 1] - pts[i];
            double len = d.norm();
            if (len < 1e-8)
                continue;
            BoundarySafetySegment seg;
            seg.a = pts[i];
            seg.b = pts[i + 1];
            seg.bbox.expand(seg.a);
            seg.bbox.expand(seg.b);
            seg.len = len;
            seg.center_signed = cross2d(d, center - pts[i]) / len;
            seg.road_edge = (bnd.type == Boundary::Type::RoadEdge);
            // RoadEdge 与 Connector/其它 Boundary 端点相接后已经是有限的
            // 连续链，单段的中心侧不能再向无穷半平面外推。这里仅关闭“外侧”
            // 推断；真实相交、共线贴合、重叠和 mode=2 净距仍由线段检查执行。
            const bool chain_junction = seg.road_edge &&
                (endpointTouchesOtherBoundary(bi, seg.a) ||
                 endpointTouchesOtherBoundary(bi, seg.b));
            seg.center_side_reliable = !duplicate_fence_outline && !chain_junction;
            seg.a_is_boundary_endpoint = (i == 0);
            seg.b_is_boundary_endpoint = (i + 1 == (int)pts.size() - 1);
            seg.boundary_front = pts.front();
            seg.boundary_back = pts.back();
            seg.distance_from_front = stations[i];
            seg.distance_to_back = stations.back() - stations[i + 1];
            boundary_segments.push_back(seg);
        }
        // 凹形连续 RoadEdge 的不同段可能把全局中心分到两侧；靠近真实
        // 车道的开口段应以局部车道为行驶侧依据。仅在中心侧沿整条边发生反号、
        // 且附近平行车道提供单侧明确见证时校正；两侧均有近车道则保留原推断。
        // 这里只校正侧向参考，真实线段接触、端点规则及净距判定不变。
        bool positive = false, negative = false;
        for (const auto& seg : boundary_segments) {
            positive = positive || seg.center_signed > 1e-6;
            negative = negative || seg.center_signed < -1e-6;
        }
        if (positive && negative && road_lanes && bnd.type == Boundary::Type::RoadEdge)
            for (auto& seg : boundary_segments) {
                if (!seg.center_side_reliable || seg.len < 2.0) continue;
                const Vec2d axis = (seg.b - seg.a) / seg.len;
                const Vec2d midpoint = 0.5 * (seg.a + seg.b);
                double nearest[2] = {1e18, 1e18};
                double nearest_width[2] = {0.0, 0.0};
                for (const auto& lane : *road_lanes)
                    for (std::size_t k = 1; k < lane.geometry.points.size(); ++k) {
                        const Vec2d a = lane.geometry.points[k - 1];
                        const Vec2d b = lane.geometry.points[k];
                        const Vec2d direction = b - a;
                        if (direction.norm() < 1e-8 ||
                            std::abs(direction.normalized().dot(axis)) < 0.85) continue;
                        const auto distance = pointToSegment(midpoint, a, b);
                        const double width = std::max(0.5, lane.width);
                        if (distance.first > std::max(3.0, 2.0 * width)) continue;
                        const Vec2d witness = a + std::max(0.0, std::min(1.0,
                            (midpoint - a).dot(direction) / direction.squaredNorm())) * direction;
                        const double side = cross2d(axis, witness - seg.a);
                        if (std::abs(side) < 0.05) continue;
                        const int sign = side > 0 ? 1 : 0;
                        if (distance.first < nearest[sign]) {
                            nearest[sign] = distance.first;
                            nearest_width[sign] = width;
                        }
                    }
                const int side = nearest[1] < nearest[0] ? 1 : 0;
                if (nearest[side] < 1e17 &&
                    nearest[1 - side] > nearest[side] + 0.5 * nearest_width[side])
                    seg.center_signed = (side ? 1.0 : -1.0) *
                        std::max(1e-6, std::abs(seg.center_signed));
            }
        for (auto& seg : boundary_segments)
            segments.push_back(seg);
    }
    return segments;
}

// ── 端点贴合 RoadEdge 的共线擦碰豁免 ─────────────────────────────────────
// 背景：路口臂的 RoadEdge 折线端点常常正好落在车道端点上（中央分隔带鼻端、
// 渠化岛边缘、非机动车道外侧路缘）。连接曲线必须从该点出发或到达，于是在与
// 折线共线的那一小段上以厘米级横向摆动跨过折线一到两次。这是共享端点造成的
// 数值退化，不是切进路缘。
//
// 豁免判据（三条必须同时成立）：
//   1. boundary 折线的首点或末点落在曲线端点 pos_tol 内；
//   2. 从该端点沿折线走出的连续"共线段区间"覆盖了违规接触。区间的走法是：
//      逐段比较段方向与该端点侧车道切向，|dot| >= dir_min_dot 则纳入，遇到
//      第一个不共线的段立即停止。发夹形鼻端折回的另一条腿因此留在区间外，
//      仍按穿越判定——这正是整条折线首尾弦方向判据（首尾弦近乎垂直于两条腿）
//      失效的地方。
//   3. 曲线从该端点到区间内最远交点之间，相对区间折线的最大横向偏移不超过
//      graze_tol。真正切进路缘会偏离数米，远超该阈值。
inline bool boundarySegmentAlignsWithTangent(
        const Vec2d& a, const Vec2d& b, const Vec2d& tangent, double min_dot) {
    Vec2d d = b - a;
    if (d.norm() < 1e-9 || tangent.norm() < 1e-9)
        return false;
    return std::abs(d.normalized().dot(tangent.normalized())) >= min_dot;
}

// 从折线的首端（tip_at_front）或末端向内标记连续共线段，遇首个不共线段停止。
inline void markBoundaryTipAlignedRun(
        const std::vector<Vec2d>& bpts, bool tip_at_front, const Vec2d& tangent,
        double min_dot, std::vector<bool>& mask) {
    const int nseg = (int)bpts.size() - 1;
    if (nseg <= 0 || (int)mask.size() < nseg)
        return;
    if (tip_at_front) {
        for (int s = 0; s < nseg; ++s) {
            if (!boundarySegmentAlignsWithTangent(bpts[s], bpts[s + 1], tangent, min_dot))
                break;
            mask[s] = true;
        }
    } else {
        for (int s = nseg - 1; s >= 0; --s) {
            if (!boundarySegmentAlignsWithTangent(bpts[s], bpts[s + 1], tangent, min_dot))
                break;
            mask[s] = true;
        }
    }
}

template <typename SkipFn>
inline double roadEdgeOutsidePenaltyWithSkip(
        const Vec2d& pt, const std::vector<BoundarySafetySegment>& segments,
        double tol, double max_influence_dist, SkipFn&& skip) {
    double max_penalty = 0.0;
    for (const auto& seg : segments) {
        if (skip(seg) || !seg.road_edge || !seg.center_side_reliable ||
            std::abs(seg.center_signed) < 1e-6)
            continue;
        // 很短的 RoadEdge 通常是车道端点/鼻端的连接片段，有限线段附近
        // 不足以支持稳定的“无限中心侧半平面”推断；真实接触和 mode=2
        // 净距仍由独立检查负责。仅对长度至少 2m 的边段启用外侧判定。
        if (seg.len < 2.0)
            continue;
        const double dx = pt.x() < seg.bbox.min_pt.x()
            ? seg.bbox.min_pt.x() - pt.x()
            : (pt.x() > seg.bbox.max_pt.x()
                ? pt.x() - seg.bbox.max_pt.x() : 0.0);
        const double dy = pt.y() < seg.bbox.min_pt.y()
            ? seg.bbox.min_pt.y() - pt.y()
            : (pt.y() > seg.bbox.max_pt.y()
                ? pt.y() - seg.bbox.max_pt.y() : 0.0);
        if (dx * dx + dy * dy > max_influence_dist * max_influence_dist)
            continue;
        Vec2d d = seg.b - seg.a;
        double len2 = d.squaredNorm();
        if (len2 < 1e-12)
            continue;
        double t = std::max(0.0, std::min(1.0, (pt - seg.a).dot(d) / len2));
        if (t <= 0.02 || t >= 0.98)
            continue;
        Vec2d closest = seg.a + t * d;
        double dist2 = (pt - closest).squaredNorm();
        const double center_sign = seg.center_signed > 0.0 ? 1.0 : -1.0;
        const double signed_distance = cross2d(d, pt - seg.a) / seg.len;
        max_penalty = std::max(
            max_penalty, std::max(0.0, -center_sign * signed_distance - tol));
    }
    return max_penalty;
}

inline double roadEdgeOutsidePenalty(
        const Vec2d& pt, const std::vector<BoundarySafetySegment>& segments,
        double tol = 0.05, double max_influence_dist = 3.0) {
    return roadEdgeOutsidePenaltyWithSkip(
        pt, segments, tol, max_influence_dist,
        [](const BoundarySafetySegment&) { return false; });
}

inline BoundarySafetyResult curveBoundarySafety(
        const BezierCurve& curve, const std::vector<BoundarySafetySegment>& segments,
        int min_samples = 64, double curve_endpoint_tol = kConnectionPointTolerance,
        double /*boundary_endpoint_tol*/ = 0.10, double outside_tol = 0.05,
        double sample_spacing = 0.18) {
    const double endpoint_tol = std::min(
        std::max(0.0, curve_endpoint_tol), kConnectionPointTolerance);
    BoundarySafetyResult result;
    if (segments.empty() || curve.empty())
        return result;

    std::vector<Vec2d> pts;
    pts.reserve(std::max(min_samples, 2));
    for (int si = 0; si < (int)curve.segs.size(); ++si) {
        const auto& curve_seg = curve.segs[si];
        int seg_samples = std::max(
            2, (int)std::ceil(curve_seg.arcLength(12) /
                              std::max(0.05, sample_spacing)) + 1);
        seg_samples = std::min(seg_samples, 80);
        for (int i = 0; i < seg_samples; ++i) {
            if (si > 0 && i == 0)
                continue;
            double t = seg_samples == 1 ? 0.0 : (double)i / (double)(seg_samples - 1);
            pts.push_back(curve_seg.evaluate(t));
        }
    }
    if (pts.size() < 2)
        return result;

    BoundingBox2d curve_box;
    for (const auto& pt : pts)
        curve_box.expand(pt);

    // 采样折线 × 边界安全段同样是 O(Ns×Nseg) 的双层循环。先算好每个采样段的
    // 包围盒，逐段拒绝掉与 seg.bbox 不相交的配对：
    // segmentHasForbiddenBoundaryContact 的首个判据是 segmentsIntersect，
    // 包围盒不相交时必然返回 false，因此剪枝不改变判定结果。
    // 1e-9 的余量对应 segmentsIntersect 共线重叠判据里的参数容差。
    const double box_slack = 1e-9;
    const std::size_t sample_segs = pts.size() - 1;
    std::vector<BoundingBox2d> sample_box(sample_segs);
    for (std::size_t i = 0; i < sample_segs; ++i) {
        sample_box[i].expand(pts[i]);
        sample_box[i].expand(pts[i + 1]);
    }
    const auto boxesApart = [box_slack](const BoundingBox2d& x,
                                       const BoundingBox2d& y) {
        return x.max_pt[0] < y.min_pt[0] - box_slack ||
               y.max_pt[0] < x.min_pt[0] - box_slack ||
               x.max_pt[1] < y.min_pt[1] - box_slack ||
               y.max_pt[1] < x.min_pt[1] - box_slack;
    };

    bool boundary_contact = false;
    for (const auto& seg : segments) {
        if (!curve_box.intersects(seg.bbox))
            continue;
        for (std::size_t i = 0; i < sample_segs; ++i) {
            if (boxesApart(sample_box[i], seg.bbox))
                continue;
            if (segmentHasForbiddenBoundaryContact(
                    pts[i], pts[i + 1], seg.a, seg.b,
                    pts.front(), pts.back(), endpoint_tol)) {
                result.intersects = true;
                boundary_contact = true;
                break;
            }
        }
        if (result.intersects)
            break;
    }

    // RoadEdge 端点在连接点前方约一个车道宽度内时，端点外侧并不代表
    // 曲线已经驶出道路：斜向入口常见“边缘先到、车道中心后到”的数据。
    // 豁免只作用于中心侧半平面罚分，真实线段相交仍由上面的严格检查负责。
    const Vec2d curve_start = curve.startPt();
    const Vec2d curve_end = curve.endPt();
    const Vec2d start_tan = curve.startTan().norm() > 1e-8
        ? curve.startTan().normalized() : Vec2d(1, 0);
    const Vec2d end_tan = curve.endTan().norm() > 1e-8
        ? curve.endTan().normalized() : Vec2d(1, 0);
    const auto skip_center_side = [&](const BoundarySafetySegment& seg) {
        if (!seg.road_edge || seg.len < 2.0)
            return false;
        const Vec2d dir = (seg.b - seg.a).normalized();
        const Vec2d mid = 0.5 * (seg.a + seg.b);
        const auto start_edge_ends_before_curve = [&]() {
            const double edge_span =
                (seg.boundary_back - seg.boundary_front).dot(start_tan);
            const double curve_span = (curve_end - curve_start).dot(start_tan);
            // 仅当有限 RoadEdge 在曲线到达另一端前结束，才可能是“边缘
            // 先到、车道中心后到”的入口开口；一条仍延伸到曲线末端之后
            // 的长边不能仅凭平行切向获得豁免（outside_only）。
            return edge_span >= -1.0 && edge_span <= curve_span + 1.0;
        };
        const auto aligned_departure = [](const Vec2d& origin,
                                          const Vec2d& tangent,
                                          const Vec2d& point,
                                          const Vec2d& edge_dir) {
            const Vec2d delta = point - origin;
            const double longitudinal = delta.dot(tangent);
            const double lateral = std::abs(cross2d(tangent, delta));
            return longitudinal >= -1.0 && longitudinal <= 16.0 &&
                   lateral <= 3.0 && std::abs(edge_dir.dot(tangent)) >= 0.85;
        };
        const bool start_departure =
            (seg.boundary_front - curve_start).norm() <= 4.0 &&
            seg.distance_from_front <= 30.0 &&
            start_edge_ends_before_curve() &&
            aligned_departure(curve_start, start_tan, mid, dir);
        const bool end_departure =
            (seg.boundary_back - curve_end).norm() <= 4.0 &&
            seg.distance_to_back <= 30.0 &&
            aligned_departure(curve_end, end_tan, mid, dir);
        return start_departure || end_departure;
    };

    for (int i = 1; i + 1 < (int)pts.size(); ++i) {
        if ((pts[i] - pts.front()).norm() <= endpoint_tol ||
            (pts[i] - pts.back()).norm() <= endpoint_tol)
            continue;
        double p = roadEdgeOutsidePenaltyWithSkip(
            pts[i], segments, outside_tol, 3.0, skip_center_side);
        if (p > 1e-3) {
            result.outside_road_edge = true;
            result.intersects = true;
            result.outside_penalty += p * p;
        }
    }
    if (result.outside_road_edge && !boundary_contact) {
        bool departure = false;
        for (const auto& seg : segments) {
            if (!seg.road_edge || seg.len < 2.0)
                continue;
            const Vec2d dir = (seg.b - seg.a).normalized();
            const Vec2d mid = 0.5 * (seg.a + seg.b);
            const Vec2d ds = mid - curve_start;
            const Vec2d de = mid - curve_end;
            const auto start_edge_ends_before_curve = [&]() {
                const double edge_span =
                    (seg.boundary_back - seg.boundary_front).dot(start_tan);
                const double curve_span =
                    (curve_end - curve_start).dot(start_tan);
                return edge_span >= -1.0 && edge_span <= curve_span + 1.0;
            };
            if (((seg.boundary_front - curve_start).norm() <= 4.0 &&
                 seg.distance_from_front <= 30.0 && ds.dot(start_tan) >= -1.0 &&
                 ds.dot(start_tan) <= 30.0 && std::abs(cross2d(start_tan, ds)) <= 5.0 &&
                 std::abs(dir.dot(start_tan)) >= 0.85 &&
                 start_edge_ends_before_curve()) ||
                ((seg.boundary_back - curve_end).norm() <= 4.0 &&
                 seg.distance_to_back <= 30.0 && de.dot(end_tan) >= -1.0 &&
                 de.dot(end_tan) <= 30.0 && std::abs(cross2d(end_tan, de)) <= 5.0 &&
                 std::abs(dir.dot(end_tan)) >= 0.85)) {
                departure = true;
                break;
            }
        }
        if (departure) {
            result.outside_road_edge = false;
            result.intersects = false;
            result.outside_penalty = 0.0;
        }
    }
    return result;
}

// ── buildBoundarySafetySegments 结果缓存 ─────────────────────────────────
// 该函数的输出只取决于 boundaries 内容、center 与 fence_outline
// （exempt_masks 未参与计算）。它为每个 RoadEdge 段的两个端点扫描其它所有
// boundary 的全部线段，复杂度 O(S²)：110004764 有 91 条 boundary，单次重建
// 就要做数百万次点到线段距离，而候选评估会对同一批 boundary 反复调用它，
// 实测占该数据集 62% 的自身耗时。
//
// 这里按内容指纹缓存结果。指纹覆盖全部 boundary 类型与坐标、center 和围栏
// 外环，代价与点数成正比，相对 O(S²) 重建可以忽略；只要内容不变就复用，
// 返回的线段集合与每次重建逐位一致。
inline std::uint64_t boundarySafetyFingerprint(
        const std::vector<Boundary>& boundaries, const Vec2d& center,
        const Polygon2d* fence_outline,
        const std::vector<Lane>* road_lanes = nullptr) {
    std::uint64_t h = 1469598103934665603ULL;
    const auto mix = [&h](double v) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &v, sizeof(bits));
        // 逐字节混合，避免两个坐标同时翻转符号位时，64位整字FNV的
        // 最高位异或相互抵消（会把反射后的车道误当作同一快照）。
        for (int byte = 0; byte < 8; ++byte) {
            h = (h ^ (bits & 255u)) * 1099511628211ULL;
            bits >>= 8;
        }
    };
    const auto mixSize = [&h](std::size_t v) {
        h = (h ^ static_cast<std::uint64_t>(v)) * 1099511628211ULL;
    };
    mixSize(boundaries.size());
    for (const auto& bnd : boundaries) {
        mixSize(static_cast<std::size_t>(bnd.type));
        mixSize(bnd.geometry.points.size());
        for (const auto& pt : bnd.geometry.points) {
            mix(pt[0]);
            mix(pt[1]);
        }
    }
    mix(center[0]);
    mix(center[1]);
    if (fence_outline) {
        mixSize(fence_outline->outer.size() + 1);
        for (const auto& pt : fence_outline->outer) {
            mix(pt[0]);
            mix(pt[1]);
        }
    } else {
        mixSize(0);
    }
    mixSize(road_lanes ? road_lanes->size() + 1 : 0);
    if (road_lanes)
        for (const auto& lane : *road_lanes) {
            mix(lane.width);
            mixSize(lane.geometry.points.size());
            for (const auto& point : lane.geometry.points) { mix(point[0]); mix(point[1]); }
        }
    return h;
}

inline const std::vector<BoundarySafetySegment>& cachedBoundarySafetySegments(
        const std::vector<Boundary>& boundaries, const Vec2d& center,
        const Polygon2d* fence_outline,
        const std::vector<Lane>* road_lanes = nullptr) {
    struct Entry {
        std::uint64_t key = 0;
        bool valid = false;
        std::vector<BoundarySafetySegment> segments;
    };
    // 同一轮生成里只会交替使用少量 (center, fence) 组合，8 槽轮转足够。
    static thread_local std::vector<Entry> cache(8);
    static thread_local std::size_t next_slot = 0;
    const std::uint64_t key =
        boundarySafetyFingerprint(boundaries, center, fence_outline, road_lanes);
    for (const Entry& entry : cache) {
        if (entry.valid && entry.key == key)
            return entry.segments;
    }
    Entry& slot = cache[next_slot];
    next_slot = (next_slot + 1) % cache.size();
    slot.segments =
        buildBoundarySafetySegments(boundaries, center, nullptr, fence_outline, road_lanes);
    slot.key = key;
    slot.valid = true;
    return slot.segments;
}

inline BoundarySafetyResult curveBoundarySafety(
        const BezierCurve& curve, const std::vector<Boundary>& boundaries,
        const Vec2d& center, int min_samples = 64,
        double curve_endpoint_tol = kConnectionPointTolerance,
        double boundary_endpoint_tol = 0.10,
        double outside_tol = 0.05,
        const Polygon2d* fence_outline = nullptr,
        double sample_spacing = 0.18,
        const std::vector<Lane>* road_lanes = nullptr) {
    const std::vector<BoundarySafetySegment>& all_segments =
        cachedBoundarySafetySegments(boundaries, center, fence_outline, road_lanes);
    // 候选检查通常只涉及密集 Boundary 集合中的局部区域。
    // 保留 3 米缓冲带，因为 roadEdgeOutsidePenalty 会使用该范围；
    // 先过滤可避免每个采样点都扫描完整集合，同时保持结果不变。
    std::vector<BoundarySafetySegment> segments;
    if (!curve.empty() && !all_segments.empty()) {
        BoundingBox2d query_box = curve.bbox();
        query_box.min_pt -= Vec2d(3.05, 3.05);
        query_box.max_pt += Vec2d(3.05, 3.05);
        segments.reserve(all_segments.size());
        for (const auto& seg : all_segments) {
            if (query_box.intersects(seg.bbox))
                segments.push_back(seg);
        }
    } else {
        segments = all_segments;
    }
    return curveBoundarySafety(
        curve, segments, min_samples, curve_endpoint_tol,
        boundary_endpoint_tol, outside_tol, sample_spacing);
}

// 曲线相对折线中被标记区间的最大横向偏移（"擦碰深度"）。
// 采样范围限定在贴合端点与区间内最远交点之间；区间内无交点时返回 0。
inline double endpointGrazeDepth(
        const std::vector<Vec2d>& pts, bool from_start,
        const std::vector<Vec2d>& bpts, const std::vector<bool>& mask) {
    const int nseg = (int)bpts.size() - 1;
    int far = -1;
    for (int i = 0; i + 1 < (int)pts.size(); ++i)
        for (int j = 0; j < nseg; ++j) {
            if (j >= (int)mask.size() || !mask[j])
                continue;
            if (!segmentsIntersect(pts[i], pts[i + 1], bpts[j], bpts[j + 1], nullptr))
                continue;
            const int idx = from_start ? i + 1 : i;
            if (far < 0 || (from_start ? idx > far : idx < far))
                far = idx;
        }
    if (far < 0)
        return 0.0;
    const int lo = from_start ? 0 : far;
    const int hi = from_start ? far : (int)pts.size() - 1;
    double depth = 0.0;
    for (int i = lo; i <= hi; ++i) {
        double d = std::numeric_limits<double>::infinity();
        for (int j = 0; j < nseg; ++j)
            if (j < (int)mask.size() && mask[j])
                d = std::min(d, pointToSegment(pts[i], bpts[j], bpts[j + 1]).first);
        if (std::isfinite(d))
            depth = std::max(depth, d);
    }
    return depth;
}

// 为每条 boundary 计算可豁免的段掩码；未命中豁免判据的 boundary 掩码为空。
// 切向直接取自曲线端点，因此对已修复的多段曲线同样成立（端点 G1 保持不变）。
// 曲线采样是延迟的：只有确实存在"端点贴合"的 boundary 时才做，避免在没有贴合
// 关系的绝大多数调用上白付采样代价。
inline std::vector<std::vector<bool>> endpointGrazeExemptSegmentMasks(
        const BezierCurve& curve, const std::vector<Boundary>& boundaries,
        double pos_tol = 0.60, double dir_min_dot = 0.70, double graze_tol = 0.25) {
    std::vector<std::vector<bool>> masks(boundaries.size());
    if (curve.empty() || boundaries.empty())
        return masks;
    Vec2d t0 = curve.startTan();
    Vec2d t1 = curve.endTan();
    if (t0.norm() < 1e-9 || t1.norm() < 1e-9)
        return masks;
    t0.normalize();
    t1.normalize();
    const Vec2d p0 = curve.startPt();
    const Vec2d p1 = curve.endPt();
    std::vector<Vec2d> pts;

    for (size_t bi = 0; bi < boundaries.size(); ++bi) {
        const auto& bgeom = boundaries[bi].geometry.points;
        if (bgeom.size() < 2)
            continue;
        const Vec2d bfront = xyOf(bgeom.front());
        const Vec2d bback = xyOf(bgeom.back());
        if ((bfront - p0).norm() > pos_tol && (bback - p0).norm() > pos_tol &&
            (bfront - p1).norm() > pos_tol && (bback - p1).norm() > pos_tol)
            continue;
        if (pts.empty()) {
            pts = curve.sampleByArcLength(std::max(
                64, std::min(240, (int)std::ceil(curve.arcLength() / 0.18) + 1)));
            if (pts.size() < 2)
                return masks;
        }
        const std::vector<Vec2d> bpts = toVec2dArray(bgeom);
        const int nseg = (int)bpts.size() - 1;
        for (int side = 0; side < 2; ++side) {
            const Vec2d& cp = side == 0 ? p0 : p1;
            const Vec2d& ct = side == 0 ? t0 : t1;
            const bool tip_front = (bfront - cp).norm() <= pos_tol;
            const bool tip_back = (bback - cp).norm() <= pos_tol;
            if (!tip_front && !tip_back)
                continue;
            std::vector<bool> run(nseg, false);
            if (tip_front)
                markBoundaryTipAlignedRun(bpts, true, ct, dir_min_dot, run);
            if (tip_back)
                markBoundaryTipAlignedRun(bpts, false, ct, dir_min_dot, run);
            if (std::find(run.begin(), run.end(), true) == run.end())
                continue;
            if (endpointGrazeDepth(pts, side == 0, bpts, run) > graze_tol)
                continue;
            if (masks[bi].empty())
                masks[bi].assign(nseg, false);
            for (int s = 0; s < nseg; ++s)
                if (run[s])
                    masks[bi][s] = true;
        }
    }
    return masks;
}

// 掩码集合是否为空（没有任何段被豁免）。空掩码意味着豁免判定不会改变结论，
// 调用方可以直接沿用严格判定结果。
inline bool boundaryExemptMasksEmpty(const std::vector<std::vector<bool>>& masks) {
    for (const auto& m : masks)
        if (!m.empty())
            return false;
    return true;
}

// 忽略端点贴合共线擦碰后重新判定边界安全性。豁免段完全退出判违集合，
// 其余段（含发夹形鼻端折回的另一条腿）仍按原规则参与穿越与路缘外侧判定。
//
// 性能：先跑一次严格判定；只有严格判定报违时才计算豁免掩码并复判。绝大多数
// 候选曲线本来就不碰边界，因此这条快路径让豁免逻辑几乎不产生额外开销。
inline BoundarySafetyResult curveBoundarySafetyIgnoringEndpointGraze(
        const BezierCurve& curve, const std::vector<Boundary>& boundaries,
        const Vec2d& center, int min_samples = 64,
        double curve_endpoint_tol = kConnectionPointTolerance,
        double boundary_endpoint_tol = 0.10, double outside_tol = 0.05,
        double /*pos_tol*/ = 0.60, double /*dir_min_dot*/ = 0.70,
        double /*graze_tol*/ = 0.25,
        const Polygon2d* fence_outline = nullptr) {
    // 保留旧函数名以兼容已有调用方，但“忽略端点擦碰”已不再是产品规则：
    // 只有曲线真实首/尾连接点允许浮点误差，端点后的贴合、重叠和穿越一律保留。
    return curveBoundarySafety(
        curve, boundaries, center, min_samples, curve_endpoint_tol,
        boundary_endpoint_tol, outside_tol, fence_outline);
}

/// 输入级边界口径的严格判定部分（不含离开楔形豁免）。
inline BoundarySafetyResult curveBoundaryStrictSafetyForInput(
        const BezierCurve& curve, const IntersectionInput& input,
        int min_samples, double curve_endpoint_tol,
        double boundary_endpoint_tol, double outside_tol,
        const Polygon2d* fence_outline) {
    return curveBoundarySafety(
        curve, input.boundaries, boundarySafetyCenter(input), min_samples,
        curve_endpoint_tol, boundary_endpoint_tol, outside_tol, fence_outline, 0.18, &input.lanes);
}

// ── 共享连接点的"离开楔形"豁免 ────────────────────────────────────────────
//
// 数据里的 RoadEdge 常以连接的**连接点本身**为折线端点（路口四角的路缘从车道
// 停止点起画，甚至与某条右转连接的固有形态逐位相同）。这样一条 Boundary 与该
// 连接的任何曲线都从同一点出发：两者初始方向哪怕只差不到 1°，也会先分开厘米级、
// 再随路缘弯折发生**一次**穿越。这一次穿越是"折线锚在连接点上"的拓扑后果，
// 不是产品要禁止的贴合（沿路缘走一段）或穿行（切过路缘进入不可行驶区）。
//
// 100000385-u 的直行 59 与 RoadEdge 929910 就是如此：929910 的折线首点正是 59 的
// 进入连接点，两者夹角 0.9°，59 最大只越界 0.037m、3.58m 后就穿回路口一侧并越拉越
// 远（6.8m 处 0.72m、9.9m 处 1.93m）。这 3.7cm 却否决了 59 全部 11 个自然单段候选
// （实测 phys_obs=0 phys_fence=0 phys_bnd=11），迫使 59 向南鼓出约 6m 的 S 形。
// 直行 41(0.018m)、23(0.003m)、56(0.0001m) 同因同源。
//
// 豁免要求三件事同时成立，任一不满足即照常判违：
//   1. Boundary 折线的某个端点与曲线自身的首/尾连接点重合（anchor_tol 内）；
//   2. 自该连接点到最远接触点之间，曲线到该 Boundary 的最大距离 <= wedge_tol；
//   3. 该窗口的弧长 <= wedge_span。
//
// wedge_tol 取 0.05m，与 roadEdgeOutsidePenalty 的 outside_tol 同值：路缘"中心侧
// 越界"判定本来就容忍 5cm，穿越判定没有理由对同一个 5cm 更严。实测语料里 66 处
// 锚定接触的深度分布把两类清楚分开——真正的贴合/穿行是 0.10~4.22m、窗口 8~36m，
// 楔形是 0.0001~0.087m、窗口 0.6~4.0m，相差一个量级以上。
//
// 这不是恢复已被废止的 endpointGraze 豁免：那一条按"切向共线段"豁免、容差 0.25m，
// 会放过真实的沿缘贴合，因此被改为一律判违。本判据不看切向、容差小 5 倍，并且
// 窗口以最远接触点为界——曲线只要在窗口内偏离超过 5cm 再穿回来，深度判据就会失败。

// 曲线采样区间 [lo,hi] 到折线的最大距离。
inline double curveToPolylineMaxDistance(
        const std::vector<Vec2d>& pts, const std::vector<Vec2d>& bpts,
        int lo, int hi) {
    double worst = 0.0;
    const int n = (int)pts.size();
    for (int i = std::max(0, lo); i <= hi && i < n; ++i) {
        double d = std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j + 1 < bpts.size(); ++j)
            d = std::min(d, pointToSegment(pts[i], bpts[j], bpts[j + 1]).first);
        if (std::isfinite(d))
            worst = std::max(worst, d);
    }
    return worst;
}

/// 曲线与 Boundary 的**全部**判违接触是否都属于共享连接点的离开楔形。
/// 只有确实找到接触且逐条都被豁免时返回 true；调用方只在严格判定已经报违时
/// 才调用它，因此常见路径不付任何代价。
inline bool curveBoundaryContactsAreDepartureWedges(
        const BezierCurve& curve, const std::vector<Boundary>& boundaries,
        bool road_edges_only = false,
        double curve_endpoint_tol = kConnectionPointTolerance,
        double wedge_tol = 0.05, double wedge_span = 6.0,
        double anchor_tol = 0.20) {
    if (curve.empty() || boundaries.empty())
        return false;
    // 快路径：豁免的必要条件是"某条 Boundary 的折线端点落在曲线自身的连接点上"。
    // 先用 O(B) 次端点距离筛掉不满足的整批调用，避免采样和 O(Ns×Nb) 扫描。
    // 110004764 有 91 条 boundary，绝大多数候选一条也锚不上，这一步直接返回。
    const Vec2d q0 = curve.startPt();
    const Vec2d q1 = curve.endPt();
    bool has_anchor = false;
    for (const auto& bnd : boundaries) {
        if (road_edges_only && bnd.type != Boundary::Type::RoadEdge)
            continue;
        if (bnd.geometry.points.size() < 2)
            continue;
        const Vec2d bf = xyOf(bnd.geometry.points.front());
        const Vec2d bb = xyOf(bnd.geometry.points.back());
        if ((bf - q0).norm() <= anchor_tol || (bb - q0).norm() <= anchor_tol ||
            (bf - q1).norm() <= anchor_tol || (bb - q1).norm() <= anchor_tol) {
            has_anchor = true;
            break;
        }
    }
    if (!has_anchor)
        return false;
    const double endpoint_tol = std::min(
        std::max(0.0, curve_endpoint_tol), kConnectionPointTolerance);
    const std::vector<Vec2d> pts = curve.sampleByArcLength(std::max(
        64, std::min(240, (int)std::ceil(curve.arcLength() / 0.18) + 1)));
    if (pts.size() < 2)
        return false;
    std::vector<double> station(pts.size(), 0.0);
    for (std::size_t i = 1; i < pts.size(); ++i)
        station[i] = station[i - 1] + (pts[i] - pts[i - 1]).norm();
    const double total = station.back();
    const Vec2d p0 = pts.front();
    const Vec2d p1 = pts.back();

    // 与 curveRawIntersectsBoundariesImpl 同样的包围盒剪枝：
    // segmentHasForbiddenBoundaryContact 的首个判据是 segmentsIntersect，
    // 包围盒不相交时必然返回 false，因此剪枝不改变任何结论。
    const double box_slack = 1e-9;
    const std::size_t nseg = pts.size() - 1;
    std::vector<BoundingBox2d> sample_box(nseg);
    BoundingBox2d curve_box;
    for (std::size_t i = 0; i < nseg; ++i) {
        sample_box[i].expand(pts[i]);
        sample_box[i].expand(pts[i + 1]);
        curve_box.expand(pts[i]);
    }
    curve_box.expand(pts.back());
    const auto boxesApart = [box_slack](const BoundingBox2d& x,
                                       const BoundingBox2d& y) {
        return x.max_pt[0] < y.min_pt[0] - box_slack ||
               y.max_pt[0] < x.min_pt[0] - box_slack ||
               x.max_pt[1] < y.min_pt[1] - box_slack ||
               y.max_pt[1] < x.min_pt[1] - box_slack;
    };

    bool any_contact = false;
    std::vector<BoundingBox2d> bnd_box;
    for (const auto& bnd : boundaries) {
        if (road_edges_only && bnd.type != Boundary::Type::RoadEdge)
            continue;
        if (bnd.geometry.points.size() < 2)
            continue;
        if (!curve_box.intersects(bnd.geometry.bbox()))
            continue;
        const std::vector<Vec2d> bpts = toVec2dArray(bnd.geometry.points);
        const std::size_t nbseg = bpts.size() - 1;
        bnd_box.assign(nbseg, BoundingBox2d());
        for (std::size_t j = 0; j < nbseg; ++j) {
            bnd_box[j].expand(bpts[j]);
            bnd_box[j].expand(bpts[j + 1]);
        }
        int first_hit = -1;
        int last_hit = -1;
        for (std::size_t i = 0; i < nseg; ++i) {
            bool hit = false;
            for (std::size_t j = 0; j < nbseg && !hit; ++j) {
                if (boxesApart(sample_box[i], bnd_box[j]))
                    continue;
                hit = segmentHasForbiddenBoundaryContact(
                    pts[i], pts[i + 1], bpts[j], bpts[j + 1], p0, p1, endpoint_tol);
            }
            if (!hit)
                continue;
            if (first_hit < 0)
                first_hit = (int)i;
            last_hit = (int)i + 1;
        }
        if (first_hit < 0)
            continue;
        any_contact = true;
        const bool anchor_start = (bpts.front() - p0).norm() <= anchor_tol ||
                                  (bpts.back() - p0).norm() <= anchor_tol;
        const bool anchor_end = (bpts.front() - p1).norm() <= anchor_tol ||
                                (bpts.back() - p1).norm() <= anchor_tol;
        bool covered = false;
        if (anchor_start && station[last_hit] <= wedge_span &&
            curveToPolylineMaxDistance(pts, bpts, 0, last_hit) <= wedge_tol)
            covered = true;
        if (!covered && anchor_end && total - station[first_hit] <= wedge_span &&
            curveToPolylineMaxDistance(pts, bpts, first_hit,
                                       (int)pts.size() - 1) <= wedge_tol)
            covered = true;
        // 整条曲线与该 Boundary 逐点重合、且首尾连接点都落在折线端点上：这条
        // Boundary 就是这条连接自身的几何。100000385-u / 100000012* 的输入把同一
        // 条折线同时声明为 RoadEdge 和右转连接的固有形态（ID 也相同，坐标逐位
        // 一致：929910/929913/929914/929916、43285424/25/26），于是这些连接"穿越"
        // 的正是自己。曲线不可能穿越自身，这类接触必须豁免；否则这些连接永远
        // status=Degraded，且它们作为"边缘"还会把同簇邻居（直行 59）挤出自然形态。
        // 判据要求两端连接点都落在折线端点上、且全程偏差 <= wedge_tol，普通连接
        // 不可能满足，因此不会放宽任何真实路缘约束。
        if (!covered && anchor_start && anchor_end &&
            curveToPolylineMaxDistance(pts, bpts, 0, (int)pts.size() - 1) <= wedge_tol)
            covered = true;
        if (!covered)
            return false;
    }
    return any_contact;
}

/// 生成、优化后审计与公共约束验证共用的输入级边界口径。粗糙面同样是输入给出的
/// 可行域；它只影响几何精度说明，不得关闭 RoadEdge 与路口面外溢检查。
inline BoundarySafetyResult curveBoundarySafetyForInput(
        const BezierCurve& curve, const IntersectionInput& input,
        int min_samples = 64, double curve_endpoint_tol = kConnectionPointTolerance,
        double boundary_endpoint_tol = 0.10, double outside_tol = 0.05) {
    const Polygon2d* fence_outline =
        !input.area.geometry.outer.empty()
            ? &input.area.geometry : nullptr;
    BoundarySafetyResult result = curveBoundaryStrictSafetyForInput(
        curve, input, min_samples, curve_endpoint_tol, boundary_endpoint_tol,
        outside_tol, fence_outline);
    // 只在严格判定报"穿越"且不涉及路缘中心侧越界时，才检查离开楔形豁免。
    // outside_road_edge 表示曲线确实落到路缘的不可行驶一侧，那是真实物理违约，
    // 不参与豁免。
    if (result.intersects && !result.outside_road_edge &&
        curveBoundaryContactsAreDepartureWedges(
            curve, input.boundaries, false, curve_endpoint_tol))
        result.intersects = false;
    return result;
}

} // 命名空间 isg
