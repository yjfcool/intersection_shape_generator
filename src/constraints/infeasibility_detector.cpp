#include "infeasibility_detector.h"
#include "fence_check.h"
#include "optimizer/sdf_field.h"
#include "utils.h"
#include "utils/clipper.hpp"
#include <queue>
#include <unordered_set>
#include <cmath>
#include <algorithm>

namespace isg {

bool segmentsIntersect2(const Vec2d& a, const Vec2d& b, const Vec2d& c, const Vec2d& d) {
    Vec2d r = b - a, s = d - c;
    double den = cross2d(r, s);
    if (std::abs(den) < 1e-12)
        return false;
    Vec2d ac = c - a;
    double t = cross2d(ac, s) / den, u = cross2d(ac, r) / den;
    return t >= 0 && t <= 1 && u >= 0 && u <= 1;
}

bool isSimplePolygon(const Polygon2d& poly) {
    auto ring = poly.outer;
    if (ring.front() == ring.back())
        ring.pop_back();
    int n = (int)ring.size();
    if (n < 4)
        return true;
    for (int i = 0; i < n; ++i)
        for (int j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1)
                continue;
            if (segmentsIntersect2(ring[i], ring[(i + 1) % n], ring[j], ring[(j + 1) % n]))
                return false;
        }
    return true;
}

bool bfsReachable(const SDFField& sdf, const Polygon2d& fence,
                  const Vec2d& start, const Vec2d& goal, double mc) {
    if (!sdf.valid())
        return true;
    // 同一网格/围栏/净距只标记一次八邻域自由连通分量。原实现每条连接
    // 都完整洪泛同一通道，且重复哈希访问格点；这里惰性标记所查询的分量，
    // 路径判据与原BFS完全一致。两槽只缓存近期场景，SDF内容版本和完整
    // 围栏比较共同保证重建、局部更新、复制和围栏修改时准确失效。
    struct Components {
        std::uint64_t revision = 0;
        double clearance = 0.0;
        Polygon2d fence;
        int rows = 0, cols = 0, next_label = 0;
        std::vector<int> labels;  // 0未知，-1不可通行，正数为自由分量。
        std::vector<int> queue;
    };
    static thread_local std::vector<Components> cache(2);
    static thread_local std::size_t next_slot = 0;
    Components* components = nullptr;
    for (auto& entry : cache) {
        if (entry.revision == sdf.revision() && entry.clearance == mc &&
            entry.fence.outer == fence.outer && entry.fence.holes == fence.holes) {
            components = &entry;
            break;
        }
    }
    if (!components) {
        components = &cache[next_slot];
        next_slot = (next_slot + 1) % cache.size();
        components->revision = sdf.revision();
        components->clearance = mc;
        components->fence = fence;
        components->rows = sdf.rows();
        components->cols = sdf.cols();
        components->next_label = 0;
        components->labels.assign(components->rows * components->cols, 0);
    }
    Components& grid = *components;
    const auto start_cell = sdf.worldToCell(start), goal_cell = sdf.worldToCell(goal);
    const int sr = start_cell.first, sc = start_cell.second;
    const int gr = goal_cell.first, gc = goal_cell.second;
    const auto inside = [&](int r, int c) {
        return r >= 0 && r < grid.rows && c >= 0 && c < grid.cols;
    };
    if (!inside(sr, sc) || !inside(gr, gc)) return false;
    // 原BFS将首尾两格强制纳入可行域，因此同格/相邻端点无须经过自由格。
    if (std::abs(sr - gr) <= 1 && std::abs(sc - gc) <= 1) return true;
    const auto visit = [&](int r, int c, int label) {
        if (!inside(r, c)) return;
        const int index = r * grid.cols + c;
        if (grid.labels[index] != 0) return;
        const Vec2d world = sdf.cellToWorld(r, c);
        if (sdf.queryWithGrad(world).first < mc ||
            (!fence.outer.empty() && !polygonContains(fence, world))) {
            grid.labels[index] = -1;
            return;
        }
        grid.labels[index] = label;
        grid.queue.push_back(index);
    };
    const int dr[] = {0, 0, 1, -1, 1, 1, -1, -1};
    const int dc[] = {1, -1, 0, 0, 1, -1, 1, -1};
    const auto component_at = [&](int r, int c) {
        if (!inside(r, c)) return -1;
        const int index = r * grid.cols + c;
        if (grid.labels[index] != 0) return grid.labels[index];
        grid.queue.clear();
        const int label = ++grid.next_label;
        visit(r, c, label);
        for (std::size_t front = 0; front < grid.queue.size(); ++front) {
            const int current = grid.queue[front];
            const int row = current / grid.cols, col = current % grid.cols;
            for (int d = 0; d < 8; ++d) visit(row + dr[d], col + dc[d], label);
        }
        return grid.labels[index];
    };
    const auto endpoint_components = [&](int r, int c) {
        std::vector<int> labels;
        const int direct = component_at(r, c);
        if (direct > 0) labels.push_back(direct);
        else {
            // 连接点格心可能在面外或障碍/净距内；原语义允许从该格迈入
            // 任一相邻自由分量，但不能把其它不通行格当作桥梁。
            for (int d = 0; d < 8; ++d) {
                const int label = component_at(r + dr[d], c + dc[d]);
                if (label > 0 && std::find(labels.begin(), labels.end(), label) == labels.end())
                    labels.push_back(label);
            }
        }
        return labels;
    };
    const auto from = endpoint_components(sr, sc);
    const auto to = endpoint_components(gr, gc);
    for (int label : from)
        if (std::find(to.begin(), to.end(), label) != to.end()) return true;
    return false;
}

bool detectSandwich(const SDFField& sdf, const Polygon2d& fence, double cl) {
    if (!sdf.valid() || fence.outer.empty())
        return false;
    auto& ring = fence.outer;
    int n = (int)ring.size();
    // 内法向依赖环绕方向：CCW 环（有符号面积 > 0）的内法向是 (-e_y, e_x)，
    // CW 环取反。早期实现固定用 (e_y, -e_x)，在 CCW 输入上探到围栏外侧，
    // 使贴住围栏的障碍物永远检不出夹断。
    const double inward_sign = polygonSignedArea(ring) >= 0.0 ? 1.0 : -1.0;
    for (int i = 0; i < n; ++i) {
        Vec2d a = ring[i], b = ring[(i + 1) % n], mid = 0.5 * (a + b);
        if ((b - a).norm() < 1e-12)
            continue;
        Vec2d edge = (b - a).normalized();
        Vec2d inward = inward_sign * Vec2d(-edge[1], edge[0]);
        Vec2d inner = mid + cl * inward;
        std::pair<double, Vec2d> _q2 = sdf.queryWithGrad(inner);
        if (_q2.first < cl)
            return true;
    }
    return false;
}

FenceRelaxResult tryRelaxFence(const Polygon2d& orig, const std::vector<Boundary>& edges,
                               const Vec2d&, double mx) {
    if (orig.outer.empty())
        return {false, {}, 0};
    Polygon2d relaxed;
    auto pths = ClipperUtil::InflatePaths({toArray(orig.outer)}, mx, ClipperLib::jtMiter, ClipperLib::etClosedPolygon);
    relaxed.outer = toArray(pths[0]);
    for (auto& bnd : edges) {
        if (bnd.type != Boundary::Type::RoadEdge)
            continue;
        auto& pts = bnd.geometry.points;
        auto& ring = relaxed.outer;
        int nr = (int)ring.size(), nb = (int)pts.size();
        for (int i = 0; i < nr; ++i)
            for (int j = 0; j + 1 < nb; ++j)
                if (segmentsIntersect2(ring[i], ring[(i + 1) % nr], pts[j], pts[j + 1]))
                    return {false, {}, 0};
    }
    return {true, relaxed, mx};
}

PreCheckResult preCheck(const SDFField& sdf, const Polygon2d& fence,
                        const Vec2d& ep, const Vec2d& xp, double rw, const std::vector<Boundary>&) {
    PreCheckResult r;
    r.topological_block = !bfsReachable(sdf, fence, ep, xp, 0.3);
    double minW = 1e18;
    for (int i = 1; i < 20; ++i) {
        double t = (double)i / 20;
        Vec2d pt = (1 - t) * ep + t * xp;
        if (!fence.outer.empty() && !polygonContains(fence, pt))
            continue;
        std::pair<double, Vec2d> _q3 = sdf.queryWithGrad(pt);
        minW = std::min(minW, _q3.first * 2.0);
    }
    r.min_corridor_width = minW;
    r.narrow_passage = (minW < rw * 1.2);
    r.fence_sandwich = detectSandwich(sdf, fence, 0.5);
    if (r.topological_block)
        r.type = ViolationInfo::InfeasibilityType::TopologicalBlock;
    else if (r.fence_sandwich)
        r.type = ViolationInfo::InfeasibilityType::Sandwich;
    else if (r.narrow_passage)
        r.type = ViolationInfo::InfeasibilityType::NarrowPassage;
    return r;
}

ConnectivityCurve makeFallbackCurve(const PreCheckResult& pre, const Connectivity& conn,
                                    const Vec2d& p0, const Vec2d& p1) {
    ConnectivityCurve out;
    out.id = conn.id;
    out.entry_lane_id = conn.entry_lane_id;
    out.exit_lane_id = conn.exit_lane_id;
    out.turn_type = conn.turn_type;
    out.motor_lane = conn.motor_lane;
    out.violation.type = pre.type;
    out.fixed_shape = conn.fixed_shape;
    if (pre.type == ViolationInfo::InfeasibilityType::TopologicalBlock) {
        out.curve = nullptr;
        out.status = CurveStatus::Infeasible;
        out.violation.reason = "No obstacle-free path (BFS unreachable)";
    } else {
        Vec2d dir = (p1 - p0);
        double d = dir.norm();
        if (d > 1e-6)
            dir.normalize();
        else
            dir = Vec2d(1, 0);
        BezierSegment seg;
        seg.ctrl[0] = p0;
        seg.ctrl[1] = p0 + dir * (d / 3);
        seg.ctrl[2] = p1 - dir * (d / 3);
        seg.ctrl[3] = p1;
        BezierCurve c;
        c.segs.push_back(seg);
        out.curve = std::make_shared<BezierCurve>(c);
        out.geometry.points = {p0, p1};
        out.status = CurveStatus::Degraded;
        out.violation.reason = "Sandwich or narrow; degraded to straight";
    }
    return out;
}

}
