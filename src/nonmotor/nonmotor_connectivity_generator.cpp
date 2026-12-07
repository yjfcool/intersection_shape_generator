#include "nonmotor/nonmotor_connectivity_generator.h"
#include "nonmotor/nonmotor_utils.h"
#include "nonmotor/nonmotor_corner_rounding.h"
#include "nonmotor/nonmotor_surface_constraints.h"
#include "nonmotor/nonmotor_point_thinning.h"
#include "utils.h"
#include "curve/curve_utils.h"
#include "constraints/fence_check.h"
#include "utils/clipper.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <tuple>

namespace isg {
namespace {

struct Attachment {
    Vec3d point;
    // ring_segment is the synthetic segment index in ring_geometry for ring hits.
    size_t ring_segment = std::numeric_limits<size_t>::max();
    // Branch hits retain their source edge and local geometry segment so the
    // entry/exit connector can follow the actual branch back to the ring.
    size_t backbone_edge = std::numeric_limits<size_t>::max();
    size_t geometry_segment = std::numeric_limits<size_t>::max();
    double t = 0.0;
    double distance = std::numeric_limits<double>::infinity();

    bool onRing() const {
        return ring_segment != std::numeric_limits<size_t>::max();
    }
};

struct SegmentRef {
    Vec3d a, b;
    size_t edge;
    SegmentRef(const Vec3d& first, const Vec3d& last, size_t index)
        : a(first), b(last), edge(index) {}
};

struct BranchSegment {
    size_t edge_index;
    size_t geometry_segment;
    Vec3d a;
    Vec3d b;
};

const size_t kInvalidIndex = std::numeric_limits<size_t>::max();

double clamp01(double value) { return std::max(0.0, std::min(1.0, value)); }

Vec3d lerp3(const Vec3d& a, const Vec3d& b, double t) { return a + (b - a) * t; }

void appendUnique(std::vector<Vec3d>& points, const Vec3d& point);

double laneEndpointZ(const IntersectionInput& input, const LaneId& lane_id, bool entry) {
    const Lane* lane = input.findLane(lane_id);
    if (!lane || lane->geometry.points.empty()) return 0.0;
    return entry ? lane->geometry.points.back().z() : lane->geometry.points.front().z();
}

// 由车道端点切向与骨干边求挂接点；平行时退化为线段最近投影点。
Vec3d lineSegmentAttachment(const Vec2d& origin, const Vec2d& direction,
                            const Vec3d& a, const Vec3d& b, double* t_out,
                            double* line_station_out = nullptr) {
    const Vec2d d = direction.norm() > EPS ? direction.normalized() : Vec2d(1, 0);
    const Vec2d s = b.xy() - a.xy();
    const double denominator = cross2d(d, s);
    double u = 0.0;
    if (std::abs(denominator) > 1e-10) {
        u = cross2d(a.xy() - origin, d) / denominator;
    } else {
        u = (origin - a.xy()).dot(s) / std::max(1e-12, s.squaredNorm());
    }
    u = clamp01(u);
    if (t_out) *t_out = u;
    const Vec3d result = lerp3(a, b, u);
    if (line_station_out) *line_station_out = (result.xy() - origin).dot(d);
    return result;
}

std::vector<SegmentRef> ringSegments(const NonMotorBackbone& backbone) {
    std::vector<SegmentRef> result;
    const auto& points = backbone.ring_geometry.points;
    if (points.size() < 2) return result;
    for (size_t i = 0; i + 1 < points.size(); ++i) {
        if ((points[i].xy() - points[i + 1].xy()).norm() > 1e-8)
            result.push_back(SegmentRef{points[i], points[i + 1], i});
    }
    return result;
}

std::vector<BranchSegment> branchSegments(const NonMotorBackbone& backbone) {
    std::vector<BranchSegment> result;
    for (size_t edge_index = 0; edge_index < backbone.edges.size(); ++edge_index) {
        const NonMotorBackboneEdge& edge = backbone.edges[edge_index];
        if (edge.ring || edge.geometry.points.size() < 2) continue;
        for (size_t i = 1; i < edge.geometry.points.size(); ++i) {
            if ((edge.geometry.points[i - 1].xy() - edge.geometry.points[i].xy()).norm() < 1e-8)
                continue;
            result.push_back(BranchSegment{edge_index, i - 1,
                                           edge.geometry.points[i - 1], edge.geometry.points[i]});
        }
    }
    return result;
}

bool lineSegmentIntersection(const Vec2d& origin, const Vec2d& direction,
                             const Vec3d& a, const Vec3d& b,
                             Vec3d* point, double* t_out,
                             double* line_station_out = nullptr) {
    if (!origin.allFinite() || !direction.allFinite() || direction.norm() <= EPS) return false;
    const Vec2d d = direction.normalized();
    const Vec2d s = b.xy() - a.xy();
    const double denominator = cross2d(d, s);
    // 共线重合也是真实交集，取有限段上距射线起点最近的点；平行错位仍不算命中。
    if (s.squaredNorm() <= 1e-16) return false;
    const bool parallel = std::abs(denominator) <= 1e-10;
    if (parallel && std::abs(cross2d(a.xy() - origin, d)) > 1e-8) return false;
    const double u = parallel ? clamp01((origin - a.xy()).dot(s) / s.squaredNorm())
                              : cross2d(a.xy() - origin, d) / denominator;
    if (u < -1e-9 || u > 1.0 + 1e-9) return false;
    const double clamped = clamp01(u);
    const Vec3d result = lerp3(a, b, clamped);
    if (point) *point = result;
    if (t_out) *t_out = clamped;
    if (line_station_out) *line_station_out = (result.xy() - origin).dot(d);
    return true;
}

// 沿传入方向的延长射线寻找原始最近骨干交点；退出车道传入反向切向。
// 此方向约束用于截取原始骨干路径，交点在后续布局中参与偏移，最终仅车道端点固定。
Attachment attachToBackbone(const NonMotorBackbone& backbone, const Vec2d& point,
                            const Vec2d& direction, bool require_forward,
                            bool allow_projection = true) {
    Attachment best;
    const std::vector<SegmentRef> ring = ringSegments(backbone);
    const std::vector<BranchSegment> branches = branchSegments(backbone);

    // First use real intersections of the forward lane extension ray with every
    // backbone segment. This is the required nearest-backbone attachment.
    for (const BranchSegment& segment : branches) {
        double t = 0.0;
        double station = 0.0;
        Vec3d candidate;
        if (!lineSegmentIntersection(point, direction, segment.a, segment.b,
                                     &candidate, &t, &station) ||
            (require_forward && station < -1e-9))
            continue;
        const double distance = (candidate.xy() - point).norm();
        if (distance < best.distance) {
            best.point = candidate;
            best.backbone_edge = segment.edge_index;
            best.geometry_segment = segment.geometry_segment;
            best.t = t;
            best.distance = distance;
        }
    }
    for (size_t i = 0; i < ring.size(); ++i) {
        double t = 0.0;
        double station = 0.0;
        Vec3d candidate;
        if (!lineSegmentIntersection(point, direction, ring[i].a, ring[i].b,
                                     &candidate, &t, &station) ||
            (require_forward && station < -1e-9))
            continue;
        const double distance = (candidate.xy() - point).norm();
        if (distance < best.distance) {
            best.point = candidate;
            best.ring_segment = i;
            best.t = t;
            best.distance = distance;
        }
    }

    // If no exact intersection exists, retain a bounded projection fallback so
    // malformed or parallel inputs still produce a deterministic path.
    if (!std::isfinite(best.distance) && allow_projection) {
        for (const BranchSegment& segment : branches) {
            double t = 0.0;
            double station = 0.0;
            const Vec3d candidate = lineSegmentAttachment(point, direction, segment.a, segment.b,
                                                          &t, &station);
            if (require_forward && station < -1e-9) continue;
            const double distance = (candidate.xy() - point).norm();
            if (distance < best.distance) {
                best.point = candidate;
                best.backbone_edge = segment.edge_index;
                best.geometry_segment = segment.geometry_segment;
                best.t = t;
                best.distance = distance;
            }
        }
        for (size_t i = 0; i < ring.size(); ++i) {
            double t = 0.0;
            double station = 0.0;
            const Vec3d candidate = lineSegmentAttachment(point, direction, ring[i].a, ring[i].b,
                                                          &t, &station);
            if (require_forward && station < -1e-9) continue;
            const double distance = (candidate.xy() - point).norm();
            if (distance < best.distance) {
                best.point = candidate;
                best.ring_segment = i;
                best.t = t;
                best.distance = distance;
            }
        }
    }
    return best;
}

struct RingPathResult {
    std::vector<Vec3d> points;
};

double pathLength(const std::vector<Vec3d>& points) {
    double length = 0.0;
    for (size_t i = 1; i < points.size(); ++i)
        length += (points[i].xy() - points[i - 1].xy()).norm();
    return length;
}

RingPathResult ringPathDirected(const NonMotorBackbone& backbone, const Attachment& from,
                                const Attachment& to, int direction) {
    const std::vector<SegmentRef> ring = ringSegments(backbone);
    if (ring.empty()) return RingPathResult();
    const size_t n = ring.size();
    RingPathResult result;
    result.points.push_back(from.point);
    if (!from.onRing() || !to.onRing()) return RingPathResult();
    size_t edge = from.ring_segment;
    double t = from.t;
    const int step_direction = direction >= 0 ? 1 : -1;
    // 正向沿提取器给出的逆时针环序；反向沿相邻骨干边反向行走。
    for (size_t step = 0; step <= n; ++step) {
        const bool reaches_target = edge == to.ring_segment &&
            (step_direction > 0 ? to.t >= t - 1e-9 : to.t <= t + 1e-9);
        if (reaches_target) {
            appendUnique(result.points, to.point);
            return result;
        }
        if (step_direction > 0) {
            appendUnique(result.points, ring[edge].b);
            edge = (edge + 1) % n;
            t = 0.0;
        } else {
            appendUnique(result.points, ring[edge].a);
            edge = (edge + n - 1) % n;
            t = 1.0;
        }
    }
    return RingPathResult();
}

RingPathResult ringPath(const NonMotorBackbone& backbone, const Attachment& from,
                        const Attachment& to) {
    // 普通直行/左转保持需求规定的逆时针截取。
    return ringPathDirected(backbone, from, to, 1);
}

RingPathResult shortestRingPath(const NonMotorBackbone& backbone, const Attachment& from,
                                const Attachment& to) {
    const RingPathResult counter_clockwise = ringPathDirected(backbone, from, to, 1);
    const RingPathResult clockwise = ringPathDirected(backbone, from, to, -1);
    if (counter_clockwise.points.empty()) return clockwise;
    if (clockwise.points.empty()) return counter_clockwise;
    // 长度相同保留逆时针结果，保证普通场景和历史输出稳定。
    return pathLength(clockwise.points) + 1e-9 < pathLength(counter_clockwise.points)
               ? clockwise : counter_clockwise;
}

struct BranchRoute {
    std::vector<Vec3d> points;
    std::string ring_node;
};

struct BranchParent {
    std::string previous;
    size_t edge;
    bool forward;
    BranchParent() : edge(kInvalidIndex), forward(true) {}
    BranchParent(const std::string& previous_node, size_t edge_index, bool is_forward)
        : previous(previous_node), edge(edge_index), forward(is_forward) {}
};

double backboneEdgeLength(const NonMotorBackboneEdge& edge) {
    return pathLength(edge.geometry.points);
}

std::vector<std::string> ringNodeIds(const NonMotorBackbone& backbone) {
    if (backbone.ring_nodes.size() >= 3) return backbone.ring_nodes;
    std::vector<std::string> result;
    const size_t count = backbone.ring_geometry.points.size() > 1
                             ? backbone.ring_geometry.points.size() - 1 : 0;
    for (size_t i = 0; i < count; ++i) {
        std::string id = "ring_" + std::to_string(i);
        double best = std::numeric_limits<double>::infinity();
        for (const auto& node : backbone.nodes) {
            const double distance = (node.point.xy() - backbone.ring_geometry.points[i].xy()).norm();
            if (distance < best && distance <= 1e-6) {
                best = distance;
                id = node.id;
            }
        }
        result.push_back(id);
    }
    return result;
}

size_t ringNodeIndex(const std::vector<std::string>& ids, const std::string& id) {
    for (size_t i = 0; i < ids.size(); ++i)
        if (ids[i] == id) return i;
    return kInvalidIndex;
}

void appendOrientedEdge(std::vector<Vec3d>& points, const NonMotorBackboneEdge& edge,
                        bool forward) {
    if (edge.geometry.points.empty()) return;
    if (forward) {
        for (size_t i = 1; i < edge.geometry.points.size(); ++i)
            appendUnique(points, edge.geometry.points[i]);
    } else {
        for (size_t i = edge.geometry.points.size() - 1; i > 0; --i)
            appendUnique(points, edge.geometry.points[i - 1]);
    }
}

bool shortestBranchToRing(const NonMotorBackbone& backbone, const std::string& start,
                          const std::set<std::string>& ring_nodes,
                          std::vector<Vec3d>& points,
                          std::string* ring_node, double* route_length) {
    std::map<std::string, std::vector<std::pair<std::string, BranchParent>>> adjacency;
    for (size_t i = 0; i < backbone.edges.size(); ++i) {
        const NonMotorBackboneEdge& edge = backbone.edges[i];
        if (edge.ring || edge.from.empty() || edge.to.empty()) continue;
        adjacency[edge.from].push_back(std::make_pair(
            edge.to, BranchParent{edge.from, i, true}));
        adjacency[edge.to].push_back(std::make_pair(
            edge.from, BranchParent{edge.to, i, false}));
    }

    std::map<std::string, double> distances;
    std::map<std::string, BranchParent> parents;
    typedef std::pair<double, std::string> QueueEntry;
    std::priority_queue<QueueEntry, std::vector<QueueEntry>, std::greater<QueueEntry>> queue;
    distances[start] = 0.0;
    queue.push(std::make_pair(0.0, start));
    std::string target;
    while (!queue.empty()) {
        const QueueEntry current = queue.top();
        queue.pop();
        if (current.first > distances[current.second] + 1e-9) continue;
        if (ring_nodes.count(current.second) != 0) {
            target = current.second;
            break;
        }
        const auto neighbors = adjacency.find(current.second);
        if (neighbors == adjacency.end()) continue;
        for (const auto& item : neighbors->second) {
            const NonMotorBackboneEdge& edge = backbone.edges[item.second.edge];
            const double candidate = current.first + backboneEdgeLength(edge);
            auto known = distances.find(item.first);
            if (known == distances.end() || candidate + 1e-9 < known->second) {
                distances[item.first] = candidate;
                parents[item.first] = item.second;
                queue.push(std::make_pair(candidate, item.first));
            }
        }
    }
    if (target.empty()) return false;

    std::vector<std::pair<size_t, bool>> route_edges;
    std::string node = target;
    while (node != start) {
        const auto parent = parents.find(node);
        if (parent == parents.end()) return false;
        route_edges.push_back(std::make_pair(parent->second.edge, parent->second.forward));
        node = parent->second.previous;
    }
    std::reverse(route_edges.begin(), route_edges.end());
    for (const auto& route_edge : route_edges) {
        appendOrientedEdge(points, backbone.edges[route_edge.first], route_edge.second);
    }
    if (ring_node) *ring_node = target;
    if (route_length) *route_length = distances[target];
    return true;
}

BranchRoute branchToRing(const NonMotorBackbone& backbone, const Attachment& attachment,
                         const std::set<std::string>& ring_nodes) {
    BranchRoute best;
    if (attachment.onRing() || attachment.backbone_edge >= backbone.edges.size()) return best;
    const NonMotorBackboneEdge& edge = backbone.edges[attachment.backbone_edge];
    if (edge.geometry.points.size() < 2) return best;

    for (int side = 0; side < 2; ++side) {
        const bool toward_from = side == 0;
        const std::string start_node = toward_from ? edge.from : edge.to;
        if (start_node.empty()) continue;
        BranchRoute candidate;
        candidate.points.push_back(attachment.point);
        if (toward_from) {
            for (size_t i = attachment.geometry_segment + 1; i > 0; --i)
                appendUnique(candidate.points, edge.geometry.points[i - 1]);
        } else {
            for (size_t i = attachment.geometry_segment + 1; i < edge.geometry.points.size(); ++i)
                appendUnique(candidate.points, edge.geometry.points[i]);
        }
        if (ring_nodes.count(start_node) != 0) {
            candidate.ring_node = start_node;
        } else if (!shortestBranchToRing(backbone, start_node, ring_nodes,
                                         candidate.points,
                                         &candidate.ring_node, nullptr)) {
            continue;
        }
        const double length = pathLength(candidate.points);
        if (best.points.empty() || length + 1e-9 < pathLength(best.points)) best = candidate;
    }
    return best;
}

Attachment ringNodeAnchor(const NonMotorBackbone& backbone, size_t node_index, int direction) {
    Attachment anchor;
    const std::vector<SegmentRef> ring = ringSegments(backbone);
    const auto ids = ringNodeIds(backbone);
    if (ring.empty() || node_index >= ids.size()) return anchor;
    // ring_nodes是拓扑节点序，RoadEdge Gap可含多个形态点，不能当作几何段序。
    const auto node = std::find_if(backbone.nodes.begin(), backbone.nodes.end(),
        [&](const NonMotorBackboneNode& value) { return value.id == ids[node_index]; });
    if (node != backbone.nodes.end()) {
        size_t segment = 0;
        while (segment < ring.size() && (ring[segment].a.xy() - node->point.xy()).norm() > 1e-6) ++segment;
        if (segment == ring.size()) return anchor;
        node_index = segment;
    } else if (node_index >= ring.size()) return anchor;
    anchor.point = ring[node_index].a;
    if (direction >= 0) {
        anchor.ring_segment = node_index;
        anchor.t = 0.0;
    } else {
        anchor.ring_segment = (node_index + ring.size() - 1) % ring.size();
        anchor.point = ring[anchor.ring_segment].b;
        anchor.t = 1.0;
    }
    anchor.distance = 0.0;
    return anchor;
}

void appendReversed(std::vector<Vec3d>& target, const std::vector<Vec3d>& source) {
    if (source.empty()) return;
    for (size_t i = source.size(); i > 1; --i) appendUnique(target, source[i - 2]);
}

RingPathResult backbonePath(const NonMotorBackbone& backbone, const Attachment& from,
                            const Attachment& to, bool shortest) {
    // 同一分段短距离合并后两端代表同一个公共交点，不再输出零长度骨干段。
    if ((from.point.xy() - to.point.xy()).norm() < 1e-8) {
        RingPathResult result;
        result.points.push_back(from.point);
        return result;
    }
    if (from.onRing() && to.onRing())
        return shortest ? shortestRingPath(backbone, from, to) : ringPath(backbone, from, to);

    // 同一分支上的两个挂接点直接截取边内区间，不能先到主环再原路返回。
    if (!from.onRing() && !to.onRing() && from.backbone_edge == to.backbone_edge &&
        from.backbone_edge < backbone.edges.size()) {
        const auto& geometry = backbone.edges[from.backbone_edge].geometry.points;
        const bool forward = from.geometry_segment < to.geometry_segment ||
            (from.geometry_segment == to.geometry_segment && from.t <= to.t);
        RingPathResult result; result.points.push_back(from.point);
        if (forward) {
            for (size_t i = from.geometry_segment + 1; i <= to.geometry_segment; ++i)
                appendUnique(result.points, geometry[i]);
        } else {
            for (size_t i = from.geometry_segment; i > to.geometry_segment; --i)
                appendUnique(result.points, geometry[i]);
        }
        appendUnique(result.points, to.point);
        return result;
    }

    const std::vector<std::string> node_ids = ringNodeIds(backbone);
    const std::set<std::string> ring_nodes(node_ids.begin(), node_ids.end());
    const BranchRoute start_branch = from.onRing() ? BranchRoute() : branchToRing(backbone, from, ring_nodes);
    const BranchRoute end_branch = to.onRing() ? BranchRoute() : branchToRing(backbone, to, ring_nodes);
    if ((!from.onRing() && start_branch.points.empty()) || (!to.onRing() && end_branch.points.empty()))
        return RingPathResult();

    const size_t start_index = from.onRing() ? kInvalidIndex : ringNodeIndex(node_ids, start_branch.ring_node);
    const size_t end_index = to.onRing() ? kInvalidIndex : ringNodeIndex(node_ids, end_branch.ring_node);
    if ((!from.onRing() && start_index == kInvalidIndex) || (!to.onRing() && end_index == kInvalidIndex))
        return RingPathResult();

    auto make_candidate = [&](int direction) {
        RingPathResult result;
        const Attachment start_anchor = from.onRing() ? from : ringNodeAnchor(backbone, start_index, direction);
        const Attachment end_anchor = to.onRing() ? to : ringNodeAnchor(backbone, end_index, direction);
        const RingPathResult middle = ringPathDirected(backbone, start_anchor, end_anchor, direction);
        if (middle.points.empty()) return result;
        if (from.onRing()) result.points.push_back(from.point);
        else result.points = start_branch.points;
        for (size_t i = 1; i < middle.points.size(); ++i) appendUnique(result.points, middle.points[i]);
        if (!to.onRing()) appendReversed(result.points, end_branch.points);
        return result;
    };

    const RingPathResult counter_clockwise = make_candidate(1);
    if (!shortest) return counter_clockwise;
    const RingPathResult clockwise = make_candidate(-1);
    if (counter_clockwise.points.empty()) return clockwise;
    if (clockwise.points.empty()) return counter_clockwise;
    return pathLength(clockwise.points) + 1e-9 < pathLength(counter_clockwise.points)
               ? clockwise : counter_clockwise;
}

// 无主环时，以骨干节点中心为绕行中心判定整条边的角度增量，
// 不把输入from/to或点列顺序误当成逆时针方向；径向边允许双向接入。
Vec2d openBackboneCenter(const NonMotorBackbone& backbone) {
    Vec2d center = Vec2d::Zero();
    if (!backbone.nodes.empty()) {
        for (const auto& node : backbone.nodes) center += node.point.xy();
        return center / static_cast<double>(backbone.nodes.size());
    }
    BoundingBox2d bounds;
    for (const auto& edge : backbone.edges)
        for (const auto& point : edge.geometry.points) bounds.expand(point);
    return backbone.edges.empty() ? center : (bounds.min_pt + bounds.max_pt) * 0.5;
}

double openBackboneEdgeSweep(const NonMotorBackboneEdge& edge, const Vec2d& center) {
    double sweep = 0.0;
    for (size_t i = 1; i < edge.geometry.points.size(); ++i) {
        const Vec2d a = edge.geometry.points[i - 1].xy() - center;
        const Vec2d b = edge.geometry.points[i].xy() - center;
        sweep += std::atan2(cross2d(a, b), a.dot(b));
    }
    return sweep;
}

// 开链在真实节点间做一次最短路：直行/左转沿逆时针，掉头允许双向取较短路径。
// 只连接拓扑及坐标同时连续的边，保留全部内部形态点；不会跨缺口补直线，也不枚举全局路线。
RingPathResult openBackbonePath(const NonMotorBackbone& backbone,
                               const Attachment& from, const Attachment& to, bool bidirectional) {
    if (!backbone.ring_geometry.points.empty()) return backbonePath(backbone, from, to, bidirectional);
    if (from.backbone_edge >= backbone.edges.size() || to.backbone_edge >= backbone.edges.size())
        return {};
    struct Arc { size_t to; double length; };
    std::vector<Vec3d> points;
    std::vector<std::vector<Arc>> graph;
    std::map<std::string, size_t> nodes;
    const auto addPoint = [&](const Vec3d& point) {
        points.push_back(point); graph.emplace_back(); return points.size() - 1;
    };
    const auto endpoint = [&](const std::string& id, const Vec3d& point) {
        const auto found = nodes.find(id);
        if (!id.empty() && found != nodes.end() &&
            (points[found->second].xy() - point.xy()).norm() <= 1e-6)
            return found->second;
        const size_t index = addPoint(point);
        if (!id.empty() && found == nodes.end()) nodes[id] = index;
        return index;
    };
    const size_t source = addPoint(from.point), target = addPoint(to.point);
    const Vec2d center = openBackboneCenter(backbone);
    for (size_t e = 0; e < backbone.edges.size(); ++e) {
        const auto& edge = backbone.edges[e];
        const auto& geometry = edge.geometry.points;
        if (geometry.size() < 2) continue;
        std::vector<std::pair<double, size_t>> ordered;
        for (size_t i = 0; i < geometry.size(); ++i) {
            const size_t index = i == 0 ? endpoint(edge.from, geometry[i]) :
                (i + 1 == geometry.size() ? endpoint(edge.to, geometry[i]) : addPoint(geometry[i]));
            ordered.emplace_back(static_cast<double>(i), index);
        }
        if (from.backbone_edge == e) ordered.emplace_back(from.geometry_segment + from.t, source);
        if (to.backbone_edge == e) ordered.emplace_back(to.geometry_segment + to.t, target);
        std::sort(ordered.begin(), ordered.end());
        const double sweep = openBackboneEdgeSweep(edge, center);
        for (size_t i = 1; i < ordered.size(); ++i) {
            const size_t a = ordered[i - 1].second, b = ordered[i].second;
            const double length = (points[a].xy() - points[b].xy()).norm();
            if (bidirectional || sweep >= -1e-9 || length <= 1e-8) graph[a].push_back({b, length});
            if (bidirectional || sweep <= 1e-9 || length <= 1e-8) graph[b].push_back({a, length});
        }
    }
    std::vector<double> distances(points.size(), std::numeric_limits<double>::infinity());
    std::vector<size_t> parents(points.size(), kInvalidIndex);
    typedef std::pair<double, size_t> QueueEntry;
    std::priority_queue<QueueEntry, std::vector<QueueEntry>, std::greater<QueueEntry>> pending;
    distances[source] = 0.0; pending.push({0.0, source});
    while (!pending.empty()) {
        const auto current = pending.top(); pending.pop();
        if (current.first > distances[current.second] + 1e-9) continue;
        if (current.second == target) break;
        for (const auto& arc : graph[current.second]) {
            const double distance = current.first + arc.length;
            if (distance + 1e-9 >= distances[arc.to]) continue;
            distances[arc.to] = distance; parents[arc.to] = current.second;
            pending.push({distance, arc.to});
        }
    }
    if (!std::isfinite(distances[target])) return {};
    std::vector<size_t> reverse_path;
    for (size_t node = target; node != kInvalidIndex; node = parents[node]) {
        reverse_path.push_back(node);
        if (node == source) break;
    }
    RingPathResult result;
    for (auto it = reverse_path.rbegin(); it != reverse_path.rend(); ++it)
        appendUnique(result.points, points[*it]);
    return result;
}

// 保留普通直行/左转及严格预检的原有逆时针截取语义。
RingPathResult counterClockwiseBackbonePath(const NonMotorBackbone& backbone,
                                           const Attachment& from, const Attachment& to) {
    return openBackbonePath(backbone,from,to,false);
}

void appendUnique(std::vector<Vec3d>& points, const Vec3d& point) {
    if (points.empty() || (points.back().xy() - point.xy()).norm() > 1e-7) points.push_back(point);
}

bool isUTurn(ConnTurnType turn_type) {
    return turn_type == ConnTurnType::UTurnLeft || turn_type == ConnTurnType::UTurnRight;
}

/// 非掉头两端若命中同一条骨干的同一几何分段，且两交点间有效长度很短，
/// 将两个交点收敛到其间骨干中点，避免短段偏移和端部圆角叠加成异常形态。
/// @param backbone 骨干图，用于读取命中分段长度。
/// @param from 进入车道延长线的骨干交点，成功时改写为公共交点。
/// @param to 退出车道延长线的骨干交点，成功时改写为公共交点。
/// @param max_length 允许合并的最大有效骨干长度，非正值禁用该规则。
/// @return 是否完成了公共交点合并。
bool collapseShortSameSegmentAttachments(const NonMotorBackbone& backbone,
                                         Attachment& from, Attachment& to,
                                         double max_length) {
    if (max_length <= 0.0 || from.onRing() != to.onRing()) return false;

    double segment_length = 0.0;
    bool same_segment = false;
    if (from.onRing()) {
        const auto segments = ringSegments(backbone);
        if (from.ring_segment < segments.size() &&
            from.ring_segment == to.ring_segment) {
            segment_length = (segments[from.ring_segment].b.xy() -
                              segments[from.ring_segment].a.xy()).norm();
            same_segment = true;
        }
    } else if (from.backbone_edge == to.backbone_edge &&
               from.backbone_edge < backbone.edges.size() &&
               from.geometry_segment == to.geometry_segment) {
        const auto& geometry = backbone.edges[from.backbone_edge].geometry.points;
        if (from.geometry_segment + 1 < geometry.size()) {
            segment_length = (geometry[from.geometry_segment + 1].xy() -
                              geometry[from.geometry_segment].xy()).norm();
            same_segment = true;
        }
    }
    if (!same_segment || segment_length < 1e-9) return false;

    const double effective_length = std::abs(from.t - to.t) * segment_length;
    if (!std::isfinite(effective_length) || effective_length > max_length + 1e-9)
        return false;

    const Vec3d midpoint = (from.point + to.point) * 0.5;
    const double middle_t = 0.5 * (from.t + to.t);
    from.point = midpoint;
    to.point = midpoint;
    from.t = middle_t;
    to.t = middle_t;
    return true;
}

// 某些数据的骨干提取结果可能没有填充 ring_geometry，但所有复合边按节点仍构成
// 一个简单闭环。若不恢复该拓扑，两个不同分支挂接点无法回溯到环，会退化为
// 进入段直接连接退出段。这里只在所有边端点无向度均为2且图连通时恢复环序，
// 不把含真实分支的图误判为主环。
bool recoverClosedRingFromEdgeGraph(NonMotorBackbone& backbone) {
    if (!backbone.ring_geometry.points.empty() || backbone.edges.size() < 3) return false;
    std::map<std::string, std::vector<size_t>> adjacency;
    for (size_t i = 0; i < backbone.edges.size(); ++i) {
        const auto& edge = backbone.edges[i];
        if (edge.from.empty() || edge.to.empty() || edge.geometry.points.size() < 2 || edge.from == edge.to)
            return false;
        adjacency[edge.from].push_back(i);
        adjacency[edge.to].push_back(i);
    }
    for (const auto& item : adjacency)
        if (item.second.size() != 2) return false;

    std::vector<bool> visited(backbone.edges.size(), false);
    std::vector<size_t> edge_order;
    std::vector<std::string> node_order;
    std::string start_node = backbone.edges.front().from;
    std::string current_node = start_node;
    size_t current_edge = 0;
    for (size_t step = 0; step < backbone.edges.size(); ++step) {
        if (visited[current_edge]) return false;
        visited[current_edge] = true;
        const auto& edge = backbone.edges[current_edge];
        const bool forward = edge.from == current_node;
        if (!forward && edge.to != current_node) return false;
        node_order.push_back(current_node);
        edge_order.push_back(current_edge);
        const std::string next_node = forward ? edge.to : edge.from;
        const auto& neighbors = adjacency[next_node];
        current_edge = neighbors[0] == current_edge ? neighbors[1] : neighbors[0];
        current_node = next_node;
    }
    if (current_node != start_node || std::any_of(visited.begin(), visited.end(), [](bool value) { return !value; }))
        return false;

    std::vector<Vec3d> ring_points;
    for (size_t i = 0; i < edge_order.size(); ++i) {
        const auto& edge = backbone.edges[edge_order[i]];
        const bool forward = edge.from == node_order[i];
        if (forward) {
            for (const auto& point : edge.geometry.points) appendUnique(ring_points, point);
        } else {
            for (size_t j = edge.geometry.points.size(); j > 0; --j)
                appendUnique(ring_points, edge.geometry.points[j - 1]);
        }
    }
    if (ring_points.size() < 3) return false;
    appendUnique(ring_points, ring_points.front());
    if (ring_points.size() < 4) return false;

    // 主环方向必须与普通左转的逆时针截取约定一致。边图首条边的输入方向
    // 不稳定，因此恢复后显式检查有向面积，必要时反转几何和节点序列。
    double signed_area_twice = 0.0;
    for (size_t i = 1; i < ring_points.size(); ++i)
        signed_area_twice += cross2d(ring_points[i - 1].xy(), ring_points[i].xy());
    if (signed_area_twice < -1e-9) {
        std::vector<Vec3d> counter_clockwise;
        counter_clockwise.reserve(ring_points.size());
        counter_clockwise.push_back(ring_points.front());
        for (size_t i = ring_points.size() - 1; i > 1; --i)
            counter_clockwise.push_back(ring_points[i - 1]);
        counter_clockwise.push_back(counter_clockwise.front());
        ring_points.swap(counter_clockwise);

        std::vector<std::string> counter_clockwise_nodes;
        counter_clockwise_nodes.reserve(node_order.size());
        counter_clockwise_nodes.push_back(node_order.front());
        for (size_t i = node_order.size(); i > 1; --i)
            counter_clockwise_nodes.push_back(node_order[i - 1]);
        node_order.swap(counter_clockwise_nodes);
    }
    backbone.ring_nodes = node_order;
    backbone.ring_geometry.points = ring_points;
    backbone.closed = true;
    backbone.ring_edges.clear();
    backbone.branch_edges.clear();
    for (auto& edge : backbone.edges) {
        edge.ring = true;
        edge.branch = false;
        backbone.ring_edges.push_back(edge.id);
    }
    return true;
}

bool segmentHitsPolygon(const Vec2d& a, const Vec2d& b, const Polygon2d& polygon) {
    if (polygonContains(polygon, a) || polygonContains(polygon, b)) return true;
    if (polygon.outer.size() < 2) return false;
    for (size_t i = 0; i < polygon.outer.size(); ++i) {
        const Vec2d c = polygon.outer[i].xy();
        const Vec2d d = polygon.outer[(i + 1) % polygon.outer.size()].xy();
        if (segmentsIntersect(a, b, c, d, nullptr)) return true;
    }
    return false;
}

bool pathHitsObstacle(const LineString2d& path, const std::vector<Obstacle>& obstacles) {
    for (size_t i = 1; i < path.points.size(); ++i)
        for (const auto& obstacle : obstacles)
            if (segmentHitsPolygon(path.points[i - 1].xy(), path.points[i].xy(), obstacle.geometry))
                return true;
    return false;
}

// 线段净距同时考虑内部相交和双方端点；只检查顶点会漏掉跨越短边的长段。
double segmentDistance(const Vec3d& a, const Vec3d& b, const Vec3d& c, const Vec3d& d) {
    if (segmentsIntersect(a.xy(), b.xy(), c.xy(), d.xy(), nullptr)) return 0;
    return std::min(std::min(pointToSegment(a.xy(), c, d).first, pointToSegment(b.xy(), c, d).first),
                    std::min(pointToSegment(c.xy(), a, b).first, pointToSegment(d.xy(), a, b).first));
}

bool pathOutsideFence(const LineString2d& path, const Polygon2d& fence) {
    if (fence.outer.empty()) return false;
    for (size_t i = 0; i < path.points.size(); ++i) {
        if (!polygonContains(fence, path.points[i].xy())) {
            const bool endpoint = i == 0 || i + 1 == path.points.size();
            if (!endpoint || pointToPolygonDist(path.points[i].xy(), fence) > 0.05) return true;
        }
        if (i == 0) continue;
        const Vec2d a = path.points[i - 1].xy();
        const Vec2d b = path.points[i].xy();
        for (int sample = 1; sample < 4; ++sample) {
            const Vec2d point = a + (b - a) * (sample / 4.0);
            if (polygonContains(fence, point)) continue;
            const double endpoint_distance = std::min((point - path.points.front().xy()).norm(),
                                                      (point - path.points.back().xy()).norm());
            if (endpoint_distance > 0.20 || pointToPolygonDist(point, fence) > 0.0025) return true;
        }
    }
    return false;
}

bool pathHitsBoundary(const LineString2d& path, const std::vector<Boundary>& boundaries) {
    if (path.points.size() < 2) return false;
    for (const auto& boundary : boundaries) {
        // Other、隔离带、绿化带同样是不可穿越边界；type不能成为绕行/验收的豁免。
        if (boundary.geometry.points.size() < 2) continue;
        for (size_t i = 1; i < path.points.size(); ++i)
            for (size_t j = 1; j < boundary.geometry.points.size(); ++j) {
                Vec2d intersection;
                if (!segmentsIntersect(path.points[i - 1].xy(), path.points[i].xy(),
                                       boundary.geometry.points[j - 1].xy(),
                                       boundary.geometry.points[j].xy(), &intersection))
                    continue;
                const bool endpoint = (intersection - path.points.front().xy()).norm() < 1e-4 ||
                                      (intersection - path.points.back().xy()).norm() < 1e-4;
                if (!endpoint) return true;
            }
    }
    return false;
}

double minimumPolylineDistance(const LineString2d& first, const LineString2d& second) {
    double result = std::numeric_limits<double>::infinity();
    if (first.points.empty() || second.points.size() < 2) return result;
    // 包围盒间距是线段间距的下界；下界不优于当前最小值时无需精算，
    // 保持全局最小距离的原始语义，不能以采样点距离或阈值截断替代。
    for (size_t i = 1; i < first.points.size(); ++i) {
        const auto& a = first.points[i - 1]; const auto& b = first.points[i];
        const double minx = std::min(a.x(), b.x()), maxx = std::max(a.x(), b.x());
        const double miny = std::min(a.y(), b.y()), maxy = std::max(a.y(), b.y());
        for (size_t j = 1; j < second.points.size(); ++j) {
            const auto& c = second.points[j - 1]; const auto& d = second.points[j];
            const double dx = std::max(0.0, std::max(minx - std::max(c.x(), d.x()),
                std::min(c.x(), d.x()) - maxx));
            const double dy = std::max(0.0, std::max(miny - std::max(c.y(), d.y()),
                std::min(c.y(), d.y()) - maxy));
            if (dx * dx + dy * dy >= result * result) continue;
            result = std::min(result, segmentDistance(a, b, c, d));
            if (result == 0.0) return result;
        }
    }
    return result;
}

double minimumRoadEdgeDistance(const LineString2d& path, const std::vector<Boundary>& boundaries) {
    double result = std::numeric_limits<double>::infinity();
    for (size_t i = 1; i < path.points.size(); ++i)
        for (const auto& boundary : boundaries) {
            if (boundary.type != Boundary::Type::RoadEdge || boundary.geometry.points.size() < 2) continue;
            for (size_t j = 1; j < boundary.geometry.points.size(); ++j)
                result = std::min(result, segmentDistance(path.points[i - 1], path.points[i],
                                                         boundary.geometry.points[j - 1], boundary.geometry.points[j]));
        }
    return result;
}

// 后续布局以实际有效路径段为占用记录，不能再通过点下标猜测边引用。
#include "nonmotor/nonmotor_path_layout.inc"

}  // namespace

namespace {

bool segmentSupportedByBackbone(const Vec3d& a, const Vec3d& b,
                                const NonMotorBackbone& backbone) {
    const auto supported = [&](const Vec3d& first, const Vec3d& last) {
        const Vec2d delta = last.xy() - first.xy();
        const double length2 = delta.squaredNorm();
        if (length2 < 1e-16) return false;
        const double ta = (a.xy() - first.xy()).dot(delta) / length2;
        const double tb = (b.xy() - first.xy()).dot(delta) / length2;
        const double tolerance = 1e-6 / std::sqrt(length2);
        if (ta < -tolerance || ta > 1.0 + tolerance ||
            tb < -tolerance || tb > 1.0 + tolerance) return false;
        return pointToSegment(a.xy(), first, last).first <= 1e-6 &&
               pointToSegment(b.xy(), first, last).first <= 1e-6;
    };
    for (size_t i = 1; i < backbone.ring_geometry.points.size(); ++i)
        if (supported(backbone.ring_geometry.points[i - 1], backbone.ring_geometry.points[i]))
            return true;
    for (const auto& edge : backbone.edges)
        for (size_t i = 1; i < edge.geometry.points.size(); ++i)
            if (supported(edge.geometry.points[i - 1], edge.geometry.points[i]))
                return true;
    return false;
}

bool routeIsContinuousAndCounterClockwise(const std::vector<Vec3d>& route,
                                          const NonMotorBackbone& backbone) {
    if (route.size() < 2) return false;
    bool follows_ring = false;
    const auto ring_segments = ringSegments(backbone);
    for (size_t i = 1; i < route.size(); ++i) {
        if ((route[i].xy() - route[i - 1].xy()).norm() <= 1e-8 ||
            !segmentSupportedByBackbone(route[i - 1], route[i], backbone))
            return false;
        for (const auto& segment : ring_segments) {
            const Vec2d forward = segment.b.xy() - segment.a.xy();
            if (pointToSegment(route[i - 1].xy(), segment.a, segment.b).first <= 1e-6 &&
                pointToSegment(route[i].xy(), segment.a, segment.b).first <= 1e-6 &&
                (route[i].xy() - route[i - 1].xy()).dot(forward) < -1e-8)
                return false;
            if (pointToSegment(route[i - 1].xy(), segment.a, segment.b).first <= 1e-6 &&
                pointToSegment(route[i].xy(), segment.a, segment.b).first <= 1e-6)
                follows_ring = true;
        }
    }
    if (!follows_ring) {
        // 无环的连续开链也允许截取；边向由绕行角度决定，与输入点列方向无关。
        const Vec2d center = openBackboneCenter(backbone);
        for (size_t i = 1; i < route.size(); ++i) {
            bool forward = false;
            for (const auto& edge : backbone.edges)
                for (size_t j = 1; j < edge.geometry.points.size(); ++j) {
                    const auto& a = edge.geometry.points[j - 1];
                    const auto& b = edge.geometry.points[j];
                    if (pointToSegment(route[i - 1].xy(), a, b).first <= 1e-6 &&
                        pointToSegment(route[i].xy(), a, b).first <= 1e-6 &&
                        (route[i].xy() - route[i - 1].xy()).dot(b.xy() - a.xy()) *
                            openBackboneEdgeSweep(edge, center) >= -1e-9)
                        forward = true;
                }
            if (!forward) return false;
        }
        return true;
    }
    const auto& ring = backbone.ring_geometry.points;
    if (!backbone.closed || ring.size() < 4 ||
        (ring.front().xy() - ring.back().xy()).norm() > 1e-6)
        return false;
    double signed_area_twice = 0.0;
    for (size_t i = 1; i < ring.size(); ++i)
        signed_area_twice += cross2d(ring[i - 1].xy(), ring[i].xy());
    return signed_area_twice > 1e-8;
}

}  // namespace

std::vector<NonMotorBackboneRouteFailure> findNonMotorBackboneRouteFailures(
    const IntersectionInput& input, NonMotorBackbone backbone) {
    recoverClosedRingFromEdgeGraph(backbone);
    std::vector<NonMotorBackboneRouteFailure> failures;
    for (const auto& connection : input.connectivities) {
        if ((connection.turn_type != ConnTurnType::Straight &&
             connection.turn_type != ConnTurnType::TurnLeft))
            continue;
        // 缺失或退化车道不能借entryPtDir/exitPtDir的默认切向伪造有效延长线。
        const Lane* entry_lane = input.findLane(connection.entry_lane_id);
        const Lane* exit_lane = input.findLane(connection.exit_lane_id);
        const bool valid_entry = entry_lane && entry_lane->geometry.points.size() >= 2 &&
            (entry_lane->geometry.points.back().xy() -
             entry_lane->geometry.points[entry_lane->geometry.points.size() - 2].xy()).norm() > EPS;
        const bool valid_exit = exit_lane && exit_lane->geometry.points.size() >= 2 &&
            (exit_lane->geometry.points[1].xy() - exit_lane->geometry.points[0].xy()).norm() > EPS;
        if (!valid_entry || !valid_exit) {
            failures.push_back({connection.id, "lane endpoint has no valid extension direction"});
            continue;
        }
        const auto entry = input.entryPtDir(connection.entry_lane_id);
        const auto exit = input.exitPtDir(connection.exit_lane_id);
        const auto from = attachToBackbone(backbone, entry.first, entry.second, true, false);
        const auto to = attachToBackbone(backbone, exit.first, -exit.second, true, false);
        if (!std::isfinite(from.distance) || !std::isfinite(to.distance)) {
            failures.push_back({connection.id,
                "forward lane extension does not intersect an effective backbone segment"});
            continue;
        }
        const std::vector<Vec3d> route = counterClockwiseBackbonePath(backbone, from, to).points;
        if (!routeIsContinuousAndCounterClockwise(route, backbone)) {
            failures.push_back({connection.id,
                "backbone cut cannot form a continuous counterclockwise route"});
        }
    }
    return failures;
}

void auditPrioritizedNonmotorConflicts(const IntersectionInput& input,
    const std::vector<ConnectivityCurve>& nonmotor_curves,
    std::vector<ConnectivityCurve>& motor_curves, const NonmotorConifg& config) {
    // 先生成的非机动几何保持不变；机动车生成结束后仍按原规则复验重叠及适用的机非净距。
    for (auto& motor : motor_curves) for (const auto& nonmotor : nonmotor_curves) {
        const auto issue = [&](const std::string& reason, bool hard) {
            if (motor.violation.reason.find(reason) != std::string::npos) return;
            if (!motor.violation.reason.empty()) motor.violation.reason += "; ";
            motor.violation.reason += reason;
            if (hard) {
                motor.status = CurveStatus::Infeasible;
                motor.violation.type = ViolationInfo::InfeasibilityType::TopologicalBlock;
            } else if (motor.status == CurveStatus::OK) {
                motor.status = CurveStatus::Degraded;
                motor.violation.type = ViolationInfo::InfeasibilityType::NarrowPassage;
            }
        };
        const Lane* entry = input.findLane(nonmotor.entry_lane_id);
        const Lane* exit = input.findLane(nonmotor.exit_lane_id);
        if (entry && exit && entry->motor_lane == MotorLaneType::MotorLane &&
            exit->motor_lane == MotorLaneType::NonMotorLane &&
            minimumPolylineDistance(motor.geometry, nonmotor.geometry) + 1e-9 < config.motor_to_nm_clearance)
            issue("nonmotor clearance conflict: " + nonmotor.id, false);
        bool overlap = false;
        for (size_t i = 1; i < motor.geometry.points.size() && !overlap; ++i)
            for (size_t j = 1; j < nonmotor.geometry.points.size() && !overlap; ++j)
                overlap = overlapLength(motor.geometry.points[i - 1].xy(), motor.geometry.points[i].xy(),
                    nonmotor.geometry.points[j - 1].xy(), nonmotor.geometry.points[j].xy()) > 1e-6;
        if (overlap) issue("nonmotor overlap conflict: " + nonmotor.id, true);
    }
}

NonMotorConnectivityGenerator::NonMotorConnectivityGenerator(const NonmotorConifg& cfg)
    : config_(cfg) {}

std::vector<ConnectivityCurve> NonMotorConnectivityGenerator::generate(
    const IntersectionInput& input, const std::vector<ConnectivityCurve>& motor_curves,
    NonMotorBackbone& backbone) {
    // 外围机动直行既是骨干来源，也是已占用的真实挂接；合并去重后参与原重叠/适用净距检查。
    // 继续由有界轨位选择共同求解，不通过允许重叠或移动来源曲线来消除冲突。
    auto reserved=motor_curves;
    for (const auto& source:backbone.straight_gap_sources)
        if (std::none_of(reserved.begin(),reserved.end(),[&](const ConnectivityCurve& c){return c.id==source.id;}))
            reserved.push_back(source);
    return layoutNonMotorPaths(input,reserved,backbone,config_);
}

}  // namespace isg
