#pragma once

#include "types.h"
#include <set>

namespace isg {

/// 进出车道的真实横断面是路口可行域的开口边界。逐车道使用左右边线的近端点和真实车道端点，
/// 不用整组凸包封住弯曲组内的空隙；缺少边线时不凭宽度猜测额外禁区。
inline std::vector<Boundary> laneMouthBoundaries(const IntersectionInput& input) {
    std::vector<Boundary> result;
    std::set<std::pair<LaneId, GroupRole>> seen;
    for (const auto& group : input.lane_groups) for (const auto& id : group.lanes) {
        if (!seen.emplace(id, group.role).second) continue;
        const auto* lane = input.findLane(id);
        if (!lane || lane->geometry.points.empty()) continue;
        const auto* left = input.findEdge(lane->left_edge_id);
        const auto* right = input.findEdge(lane->right_edge_id);
        if (!left || !right || left->geometry.points.empty() || right->geometry.points.empty()) continue;
        const Vec3d point = group.role == GroupRole::Entry
            ? lane->geometry.points.back() : lane->geometry.points.front();
        const auto near = [&](const LaneEdge& edge) -> Vec3d {
            const auto& points = edge.geometry.points;
            return (points.front().xy()-point.xy()).squaredNorm() <=
                (points.back().xy()-point.xy()).squaredNorm() ? points.front() : points.back();
        };
        const Vec3d a = near(*left), b = near(*right);
        if ((a.xy()-b.xy()).norm() < 1e-6) continue;
        Boundary boundary;
        boundary.id = "lane_mouth:" + group.id + ":" + id;
        boundary.type = Boundary::Type::Other;
        // 车道端点可能较左右边线端头连线错开毫米至米级；开口前沿必须
        // 经过该真实锚点。否则自身合法末端会先穿一条伪横断面再到终点。
        // 保留真实左右角点，仅分成两条有限前沿，不扩大任何接触容差。
        boundary.geometry.points = {a,point,b};
        result.push_back(std::move(boundary));
    }
    return result;
}

/// 只在会话副本追加一次，接入原 Boundary 候选、优化和审计流水线；输入文件不变。
/// 自身首尾仅使用统一0.0001m真实连接点容差，不豁免整条进入/退出组。
inline void appendLaneMouthBoundaries(IntersectionInput& input) {
    const auto mouths = laneMouthBoundaries(input);
    std::set<std::string> ids;
    for (const auto& boundary : input.boundaries) ids.insert(boundary.id);
    for (const auto& boundary : mouths)
        if (ids.insert(boundary.id).second) input.boundaries.push_back(boundary);
}

}  // namespace isg
