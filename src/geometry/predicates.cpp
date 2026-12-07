#include "geometry/predicates.h"

#include "curve/curve_utils.h"
#include "utils.h"

#include <algorithm>
#include <limits>

namespace isg {
namespace {

bool pointInRing(const std::vector<Vec3d>& ring, const Vec2d& p) {
    if (ring.size() < 3) return false;
    bool inside = false;
    for (size_t i = 0, j = ring.size() - 1; i < ring.size(); j = i++) {
        const Vec2d a = ring[i].xy();
        const Vec2d b = ring[j].xy();
        if (((a.y() > p.y()) != (b.y() > p.y())) &&
            (p.x() < (b.x() - a.x()) * (p.y() - a.y()) /
                         (b.y() - a.y() + 1e-20) + a.x()))
            inside = !inside;
    }
    return inside;
}

bool pointInPolygon(const Polygon2d& polygon, const Vec2d& p) {
    if (!pointInRing(polygon.outer, p)) return false;
    for (const auto& hole : polygon.holes)
        if (pointInRing(hole, p)) return false;
    return true;
}

const Polygon2d& hardObstacleGeometry(const Obstacle& obstacle) {
    return obstacle.geometry.outer.empty() ? obstacle.buffered_geometry : obstacle.geometry;
}

}  // namespace

std::vector<Vec2d> sampleCurveForAudit(const BezierCurve& curve, int samples) {
    if (curve.empty()) return std::vector<Vec2d>();
    return curve.sample(std::max(2, samples));
}

bool curveSelfIntersectsForAudit(const BezierCurve& curve, double endpoint_tol) {
    return curveSelfIntersectsBusiness(curve, endpoint_tol);
}

bool curveIntersectsPolygonForAudit(const BezierCurve& curve, const Polygon2d& polygon,
                                    int samples, Vec2d* location) {
    if (curve.empty() || polygon.outer.size() < 3) return false;
    const std::vector<Vec2d> points = sampleCurveForAudit(curve, samples);
    if (points.size() < 2) return false;
    for (size_t i = 0; i < points.size(); ++i) {
        if (i != 0 && i + 1 != points.size() && pointInPolygon(polygon, points[i])) {
            if (location) *location = points[i];
            return true;
        }
    }
    for (size_t i = 0; i + 1 < points.size(); ++i) {
        for (size_t j = 0; j < polygon.outer.size(); ++j) {
            Vec2d hit;
            if (segmentsIntersect(points[i], points[i + 1], polygon.outer[j],
                                   polygon.outer[(j + 1) % polygon.outer.size()], &hit)) {
                if (location) *location = hit;
                return true;
            }
        }
    }
    return false;
}

bool curveIntersectsObstaclesForAudit(const BezierCurve& curve,
                                      const std::vector<Obstacle>& obstacles,
                                      Vec2d* location) {
    for (const auto& obstacle : obstacles) {
        if (curveIntersectsPolygonForAudit(curve, hardObstacleGeometry(obstacle), 64, location))
            return true;
    }
    return false;
}

bool curvesHaveForbiddenAdherenceForAudit(const BezierCurve& a,
                                          const BezierCurve& b,
                                          double endpoint_tol,
                                          double adherence_tol) {
    return polylinesHaveForbiddenAdherenceForAudit(
        sampleCurveForAudit(a, 64), sampleCurveForAudit(b, 64), endpoint_tol, adherence_tol);
}

bool polylinesHaveForbiddenAdherenceForAudit(const std::vector<Vec2d>& ap,
                                             const std::vector<Vec2d>& bp,
                                             double endpoint_tol,
                                             double adherence_tol) {
    if (ap.size() < 2 || bp.size() < 2) return false;
    // 先按连续8段建立保守包围盒。候选配对通常仅在少数近邻段接近，
    // 避免每条64点曲线都完整扫描另一条的全部64段。
    constexpr std::size_t block_size = 8;
    const std::size_t segment_count = bp.size() - 1;
    std::vector<BoundingBox2d> blocks((segment_count + block_size - 1) / block_size);
    for (std::size_t j = 0; j < segment_count; ++j) {
        blocks[j / block_size].expand(bp[j]);
        blocks[j / block_size].expand(bp[j + 1]);
    }
    for (size_t i = 0; i + 1 < ap.size(); ++i) {
        // 共线带宽及投影端点各允许 adherence_tol，故任一坐标分离超过
        // 2*tol 的线段对必不满足原判据。只作保守剪枝，保留原循环和见证点口径。
        const double margin = 2.0 * std::max(0.0, adherence_tol);
        const Vec2d low = ap[i].cwiseMin(ap[i + 1]) - Vec2d(margin, margin);
        const Vec2d high = ap[i].cwiseMax(ap[i + 1]) + Vec2d(margin, margin);
        const Vec2d ad = ap[i + 1] - ap[i];
        if (ad.norm() < 1e-8) continue;
        const Vec2d au = ad.normalized();
        for (size_t block = 0; block < blocks.size(); ++block) {
            const auto& box = blocks[block];
            if (box.max_pt.x() < low.x() || box.min_pt.x() > high.x() ||
                box.max_pt.y() < low.y() || box.min_pt.y() > high.y()) continue;
            for (size_t j = block * block_size;
                 j < std::min(segment_count, (block + 1) * block_size); ++j) {
            if (std::max(bp[j].x(), bp[j + 1].x()) < low.x() ||
                std::min(bp[j].x(), bp[j + 1].x()) > high.x() ||
                std::max(bp[j].y(), bp[j + 1].y()) < low.y() ||
                std::min(bp[j].y(), bp[j + 1].y()) > high.y()) continue;
            const Vec2d bd = bp[j + 1] - bp[j];
            if (bd.norm() < 1e-8 || std::abs(au.dot(bd.normalized())) < 0.96)
                continue;
            if (std::abs(cross2d(au, bp[j] - ap[i])) > adherence_tol ||
                std::abs(cross2d(au, bp[j + 1] - ap[i])) > adherence_tol)
                continue;
            const double s0 = (bp[j] - ap[i]).dot(au);
            const double s1 = (bp[j + 1] - ap[i]).dot(au);
            const double lo = std::max(0.0, std::min(s0, s1));
            const double hi = std::min(ad.norm(), std::max(s0, s1));
            if (lo > hi + adherence_tol) continue;
            const Vec2d witness = ap[i] + 0.5 * (lo + hi) * au;
            if ((witness - ap.front()).norm() <= endpoint_tol ||
                (witness - ap.back()).norm() <= endpoint_tol ||
                (witness - bp.front()).norm() <= endpoint_tol ||
                (witness - bp.back()).norm() <= endpoint_tol)
                continue;
            return true;
            }
        }
    }
    return false;
}

AdherencePolylineIndex buildAdherencePolylineIndex(const std::vector<Vec2d>& points) {
    AdherencePolylineIndex index;
    index.points = points;
    for (const auto& p : points) index.bbox.expand(p);
    if (points.size() < 2) return index;
    const std::size_t count = points.size() - 1;
    index.block_boxes.resize((count + 7) / 8);
    index.segment_boxes.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
        const Vec2d d = points[i + 1] - points[i];
        const double length = d.norm();
        index.lengths.push_back(length);
        index.directions.push_back(length < 1e-8 ? Vec2d(0, 0) : Vec2d(d / length));
        index.segment_boxes[i].expand(points[i]);
        index.segment_boxes[i].expand(points[i + 1]);
        index.block_boxes[i / 8].expand(points[i]);
        index.block_boxes[i / 8].expand(points[i + 1]);
    }
    return index;
}

bool indexedPolylinesHaveForbiddenAdherenceForAudit(
    const AdherencePolylineIndex& a, const AdherencePolylineIndex& b,
    double endpoint_tol, double adherence_tol) {
    if (a.points.size() < 2 || b.points.size() < 2) return false;
    const double margin = 2.0 * std::max(0.0, adherence_tol);
    const auto separated = [&](const BoundingBox2d& x, const BoundingBox2d& y) {
        return y.min_pt.x() > x.max_pt.x() + margin || y.max_pt.x() < x.min_pt.x() - margin ||
            y.min_pt.y() > x.max_pt.y() + margin || y.max_pt.y() < x.min_pt.y() - margin;
    };
    if (separated(a.bbox, b.bbox)) return false;
    // 先按两侧8段块保守剪枝。块内仍按原i/j顺序、同一平行/共线/投影判据
    // 查找见证点；包围盒仅跳过原逐段检查必然拒绝的区域。
    std::vector<std::size_t> blocks;
    blocks.reserve(b.block_boxes.size());
    for (std::size_t ab = 0; ab < a.block_boxes.size(); ++ab) {
        blocks.clear();
        for (std::size_t bb = 0; bb < b.block_boxes.size(); ++bb)
            if (!separated(a.block_boxes[ab], b.block_boxes[bb])) blocks.push_back(bb);
        if (blocks.empty()) continue;
        for (std::size_t i = ab * 8; i < std::min(a.lengths.size(), (ab + 1) * 8); ++i) {
            if (a.lengths[i] < 1e-8) continue;
            const auto& au = a.directions[i];
            for (const auto bb : blocks) {
                if (separated(a.segment_boxes[i], b.block_boxes[bb])) continue;
                for (std::size_t j = bb * 8; j < std::min(b.lengths.size(), (bb + 1) * 8); ++j) {
                    if (separated(a.segment_boxes[i], b.segment_boxes[j]) ||
                        b.lengths[j] < 1e-8 || std::abs(au.dot(b.directions[j])) < 0.96) continue;
                    if (std::abs(cross2d(au, b.points[j] - a.points[i])) > adherence_tol ||
                        std::abs(cross2d(au, b.points[j + 1] - a.points[i])) > adherence_tol) continue;
                    const double s0 = (b.points[j] - a.points[i]).dot(au);
                    const double s1 = (b.points[j + 1] - a.points[i]).dot(au);
                    const double lo = std::max(0.0, std::min(s0, s1));
                    const double hi = std::min(a.lengths[i], std::max(s0, s1));
                    if (lo > hi + adherence_tol) continue;
                    const Vec2d witness = a.points[i] + 0.5 * (lo + hi) * au;
                    if ((witness - a.points.front()).norm() <= endpoint_tol ||
                        (witness - a.points.back()).norm() <= endpoint_tol ||
                        (witness - b.points.front()).norm() <= endpoint_tol ||
                        (witness - b.points.back()).norm() <= endpoint_tol) continue;
                    return true;
                }
            }
        }
    }
    return false;
}

double minimumCurveBoundaryDistanceForAudit(const BezierCurve& curve,
                                            const std::vector<Boundary>& boundaries,
                                            Boundary::Type type,
                                            int samples,
                                            double endpoint_exclusion,
                                            Vec2d* location) {
    const std::vector<Vec2d> points = sampleCurveForAudit(curve, samples);
    if (points.size() < 3) return 1e18;
    const double endpoint_tol = std::min(
        std::max(0.0, endpoint_exclusion), 1e-4);
    double minimum = 1e18;
    for (size_t i = 1; i + 1 < points.size(); ++i) {
        if ((points[i] - points.front()).norm() <= endpoint_tol ||
            (points[i] - points.back()).norm() <= endpoint_tol)
            continue;
        for (const auto& boundary : boundaries) {
            if (boundary.type != type) continue;
            const double distance = pointToPolyline(points[i], boundary.geometry.points);
            if (distance < minimum) {
                minimum = distance;
                if (location) *location = points[i];
            }
        }
    }
    return minimum;
}

RoadEdgeClearanceMeasure measureCurveRoadEdgeClearanceForAudit(
    const BezierCurve& curve, const std::vector<Boundary>& boundaries,
    Boundary::Type type, double clearance, int samples,
    double endpoint_exclusion) {
    RoadEdgeClearanceMeasure measure;
    const std::vector<Vec2d> points = sampleCurveForAudit(curve, samples);
    if (points.size() < 3) return measure;
    auto nearestEdge = [&](const Vec2d& p) -> double {
        double best = std::numeric_limits<double>::infinity();
        for (const auto& boundary : boundaries) {
            if (boundary.type != type) continue;
            best = std::min(best, pointToPolyline(p, boundary.geometry.points));
        }
        return best;
    };
    measure.start_distance = nearestEdge(points.front());
    measure.end_distance = nearestEdge(points.back());
    measure.required_clearance = roadEdgeClearanceForEndpoints(
        clearance, measure.start_distance, measure.end_distance);
    const double endpoint_tol = std::min(
        std::max(0.0, endpoint_exclusion), 1e-4);
    for (size_t i = 1; i + 1 < points.size(); ++i) {
        const double to_start = (points[i] - points.front()).norm();
        const double to_end = (points[i] - points.back()).norm();
        if (to_start <= endpoint_tol || to_end <= endpoint_tol)
            continue;
        const double distance = nearestEdge(points[i]);
        if (!std::isfinite(distance))
            continue;
        measure.valid = true;
        if (distance < measure.minimum) {
            measure.minimum = distance;
            measure.location = points[i];
        }
        if (measure.required_clearance - distance > measure.deficit) {
            measure.deficit = measure.required_clearance - distance;
            measure.deficit_location = points[i];
        }
    }
    return measure;
}

}  // 命名空间 isg
