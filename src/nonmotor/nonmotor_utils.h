#pragma once

#include "types.h"
#include "utils.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <set>
#include <string>

namespace isg {

// ─────────────────────────────────────────────────────────────────────────────
// 安全岛辅助
// ─────────────────────────────────────────────────────────────────────────────

/// 安全岛边界（各边段）到指定点的最短距离（Q4：边界到端点，非顶点到端点）
inline double distIslandBoundaryToPoint(const SafetyIsland& island, const Vec2d& pt) {
    double min_dist = std::numeric_limits<double>::infinity();
    const auto& outer = island.geometry.outer;
    for (int i = 0; i + 1 < (int)outer.size(); ++i) {
        double d = pointToSegment(pt, outer[i], outer[i + 1]).first;
        min_dist = std::min(min_dist, d);
    }
    // 处理最后一条闭合边
    if (outer.size() >= 2) {
        double d = pointToSegment(pt, outer.back(), outer.front()).first;
        min_dist = std::min(min_dist, d);
    }
    return min_dist;
}

/// 查找与指定车道端点最近的安全岛（Q6：距进入车道端点最近原则）
/// 返回 nullptr 表示无安全岛
inline const SafetyIsland* findNearestSafetyIsland(
    const Vec2d& lane_endpoint,
    const std::vector<SafetyIsland>& safety_islands)
{
    const SafetyIsland* nearest = nullptr;
    double min_dist = std::numeric_limits<double>::infinity();
    for (const auto& si : safety_islands) {
        double d = distIslandBoundaryToPoint(si, lane_endpoint);
        if (d < min_dist) {
            min_dist = d;
            nearest = &si;
        }
    }
    return nearest;
}

// ─────────────────────────────────────────────────────────────────────────────
// 人行横道辅助
// ─────────────────────────────────────────────────────────────────────────────

/// 按 crosswalk_id 查找人行横道
inline const Crosswalk* findCrosswalk(
    const std::string& cw_id, const IntersectionInput& input)
{
    for (const auto& cw : input.crosswalks) {
        if (cw.id == cw_id) return &cw;
    }
    return nullptr;
}

// ─────────────────────────────────────────────────────────────────────────────
// 车道辅助
// ─────────────────────────────────────────────────────────────────────────────

/// 判断车道是否为非机动车道
inline bool isNonMotorLane(const LaneId& lane_id, const IntersectionInput& input) {
    const Lane* lane = input.findLane(lane_id);
    return lane && lane->motor_lane==MotorLaneType::NonMotorLane;
}

/// 统计组内非机动车道数量
inline int countNonMotorLanesInGroup(
    const LaneGroupId& gid, const IntersectionInput& input)
{
    const LaneGroup* grp = input.findGroup(gid);
    if (!grp) return 0;
    int cnt = 0;
    for (const auto& lid : grp->lanes) {
        const Lane* lane = input.findLane(lid);
        if (lane && lane->motor_lane==MotorLaneType::NonMotorLane) ++cnt;
    }
    return cnt;
}

/// 按车道ID判断提右标记：CON_NUM必须存在且可解析为严格大于0的数值，进入/退出端均适用。
inline bool isYieldRightLane(const LaneId& lane_id, const IntersectionInput& input) {
    const Lane* lane = input.findLane(lane_id);
    if (!lane) return false;
    const auto it = lane->attrs.find("CON_NUM");
    if (it == lane->attrs.end() || it->second.empty()) return false;
    char* end = nullptr;
    const double value = std::strtod(it->second.c_str(), &end);
    if (end == it->second.c_str() || !std::isfinite(value) || value <= 0.0) return false;
    while (*end != '\0') {
        if (!std::isspace(static_cast<unsigned char>(*end))) return false;
        ++end;
    }
    return true;
}

/// 连通级提右判断仍仅检查进入车道，保留左转等原有调用语义。
inline bool isYieldRightLane(const Connectivity& conn, const IntersectionInput& input) {
    return isYieldRightLane(conn.entry_lane_id, input);
}

/// 命中提右特例的端点必须在同一车道同时满足非机动车属性和 CON_NUM>0。
/// 进入端或退出端任一满足即可；不能把一端的非机动车属性与另一端的提右标记拼接。
inline bool hasYieldRightNonmotorEndpoint(
    const Connectivity& conn, const IntersectionInput& input) {
    return (isNonMotorLane(conn.entry_lane_id, input) &&
            isYieldRightLane(conn.entry_lane_id, input)) ||
           (isNonMotorLane(conn.exit_lane_id, input) &&
            isYieldRightLane(conn.exit_lane_id, input));
}

/// 统计路口内机动车道的往返总数（所有车道组的机动车道数之和）
inline int countMotorLanesTotalIntersection(const IntersectionInput& input) {
    int cnt = 0;
    for (const auto& lane : input.lanes) {
        if (lane.motor_lane == MotorLaneType::MotorLane) ++cnt;
    }
    return cnt;
}

/// 优先使用完整且有唯一最大值的非负laneOrder；缺失、负数或并列时，
/// 按唯一车道的平均行驶切向，将端点向右侧投影取最大者，避免依赖全局原点。
/// 相同横向位置按ID稳定选取；无有效切向/端点时返回nullptr，由计数器保守处理。
inline const Lane* getRightmostLane(
    const LaneGroupId& gid, const IntersectionInput& input)
{
    const LaneGroup* grp = input.findGroup(gid);
    if (!grp || grp->lanes.empty()) return nullptr;
    std::vector<const Lane*> lanes;
    std::set<LaneId> seen;
    Vec2d direction = Vec2d::Zero();
    bool complete_order = true;
    int max_order = -1, max_count = 0;
    const Lane* ordered = nullptr;
    for (const auto& lid : grp->lanes) {
        if (!seen.insert(lid).second) continue;
        const Lane* lane = input.findLane(lid);
        if (!lane || lane->geometry.points.empty()) continue;
        lanes.push_back(lane);
        complete_order = complete_order && lane->laneOrder >= 0;
        if (lane->laneOrder > max_order) {
            max_order = lane->laneOrder;
            ordered = lane;
            max_count = 1;
        } else if (lane->laneOrder == max_order) {
            ++max_count;
        }
        const Vec2d tangent = grp->role == GroupRole::Entry
            ? input.entryPtDir(lid).second : input.exitPtDir(lid).second;
        if (tangent.norm() > 1e-10) direction += tangent.normalized();
    }
    if (complete_order && max_count == 1) return ordered;
    if (lanes.empty() || direction.norm() < 1e-10) return nullptr;
    direction.normalize();
    const Vec2d right(direction.y(), -direction.x());
    const Vec2d origin = grp->role == GroupRole::Entry
        ? input.entryPtDir(lanes.front()->id).first : input.exitPtDir(lanes.front()->id).first;
    const Lane* result = nullptr;
    double furthest = -std::numeric_limits<double>::infinity();
    for (const Lane* lane : lanes) {
        const Vec2d point = grp->role == GroupRole::Entry
            ? input.entryPtDir(lane->id).first : input.exitPtDir(lane->id).first;
        const double lateral = (point - origin).dot(right);
        if (lateral > furthest + 1e-8 ||
            (std::abs(lateral - furthest) <= 1e-8 && (!result || lane->id < result->id))) {
            result = lane;
            furthest = lateral;
        }
    }
    return result;
}

// ─────────────────────────────────────────────────────────────────────────────
// 右侧途经组：沿路口外环的逆时针开区间，不用进出端点弦的半平面代替周边顺序。
// ─────────────────────────────────────────────────────────────────────────────

/// 周边顺序的有效性与途经组分开返回：无法定位不能被当成“右侧无组”的证明。
struct RightSideGroupTraversal {
    bool valid = false;
    std::vector<LaneGroupId> groups;
};

/// 有输入面时，将各组唯一车道的路口端点重心投影到外环，以逆时针弧长排序。
/// 此顺序保留凹凸边界，不受弦的半平面、外环首点/方向或重复车道影响。
/// 无输入面时仅为无面调用保留组中心角度排序；已有但退化的面不会回退为角度猜测。
inline RightSideGroupTraversal rightSideGroupTraversal(
    const Connectivity& conn, const IntersectionInput& input) {
    RightSideGroupTraversal result;
    struct Position { LaneGroupId id; Vec2d point; double station; };
    std::vector<Position> groups;
    std::set<LaneGroupId> seen_groups;
    Vec2d center = Vec2d::Zero();
    for (const auto& group : input.lane_groups) {
        if (!seen_groups.insert(group.id).second) continue;
        Vec2d point = Vec2d::Zero(); size_t count = 0;
        std::set<LaneId> seen_lanes;
        for (const auto& lid : group.lanes) {
            if (!seen_lanes.insert(lid).second) continue;
            const auto* lane = input.findLane(lid);
            if (!lane || lane->geometry.points.empty()) continue;
            const Vec2d endpoint = group.role == GroupRole::Entry
                ? input.entryPtDir(lid).first : input.exitPtDir(lid).first;
            if (!endpoint.allFinite()) return result;
            point += endpoint; ++count;
        }
        if (!count) continue;
        point /= static_cast<double>(count);
        groups.push_back({group.id, point, 0}); center += point;
    }
    const auto* entry_group = input.findGroup(conn.enterGroupId);
    const auto* exit_group = input.findGroup(conn.exitGroupId);
    if (groups.size() < 2 || !entry_group || !exit_group ||
        entry_group->role != GroupRole::Entry || exit_group->role != GroupRole::Exit ||
        conn.enterGroupId == conn.exitGroupId) return result;

    const auto& ring = input.area.geometry.outer;
    double period = 2 * PI, tolerance = 1e-8;
    if (!ring.empty()) {
        // 用相对坐标计算面积，避免平移到大地坐标后发生相消。
        if (ring.size() < 3) return result;
        double area = 0, perimeter = 0;
        for (size_t i = 0; i < ring.size(); ++i) {
            const Vec2d a = ring[i].xy(), b = ring[(i+1)%ring.size()].xy();
            if (!a.allFinite() || !b.allFinite()) return result;
            area += cross2d(a-ring.front().xy(), b-ring.front().xy());
            perimeter += (b-a).norm();
        }
        if (perimeter < 1e-8 || std::abs(area) < 1e-10 * perimeter * perimeter) return result;
        period = perimeter; tolerance = std::max(1e-8, 1e-9 * perimeter);
        for (auto& group : groups) {
            double nearest = std::numeric_limits<double>::infinity(), distance = 0;
            double station = 0; bool ambiguous = false;
            for (size_t i = 0; i < ring.size(); ++i) {
                const Vec2d a = ring[i].xy(), delta = ring[(i+1)%ring.size()].xy()-a;
                const double length = delta.norm();
                if (length < 1e-10) continue;
                const double t = std::max(0.0, std::min(1.0, (group.point-a).dot(delta)/(length*length)));
                const double d = (group.point-a-t*delta).norm();
                const double candidate = distance + t*length;
                if (d < nearest-1e-8) {
                    nearest = d; station = candidate; ambiguous = false;
                } else if (std::abs(d-nearest) <= 1e-8) {
                    const double gap = std::abs(candidate-station);
                    if (std::min(gap, perimeter-gap) > tolerance) ambiguous = true;
                }
                distance += length;
            }
            // 等距投影到两个不同边界位置时顺序不确定，不能任意选取其中一个。
            if (ambiguous) return result;
            group.station = area > 0 ? station : perimeter-station;
        }
    } else {
        center /= static_cast<double>(groups.size());
        for (auto& group : groups) {
            const Vec2d radial = group.point-center;
            if (radial.norm() < 1e-8) {
                if (group.id == conn.enterGroupId || group.id == conn.exitGroupId) return result;
                group.station = std::numeric_limits<double>::quiet_NaN();
            } else group.station = std::atan2(radial.y(), radial.x());
        }
    }
    const auto phase = [period](double value) {
        value = std::fmod(value, period); return value < 0 ? value+period : value;
    };
    double entry = 0, exit = 0; bool has_entry = false, has_exit = false;
    for (const auto& group : groups) {
        if (group.id == conn.enterGroupId) { entry = group.station; has_entry = true; }
        if (group.id == conn.exitGroupId) { exit = group.station; has_exit = true; }
    }
    if (!has_entry || !has_exit) return result;
    const double sweep = phase(exit-entry);
    if (sweep <= tolerance || period-sweep <= tolerance) return result;
    std::vector<std::pair<double,LaneGroupId>> ordered;
    for (const auto& group : groups) {
        if (group.id == conn.enterGroupId || group.id == conn.exitGroupId || !std::isfinite(group.station)) continue;
        const double offset = phase(group.station-entry);
        if (offset > tolerance && offset < sweep-tolerance) ordered.emplace_back(offset, group.id);
    }
    std::sort(ordered.begin(), ordered.end());
    for (const auto& group : ordered) result.groups.push_back(group.second);
    result.valid = true;
    return result;
}

/// 按同一周边开区间分别统计进入/退出组，每组ID只计一次；定位无效时返回0。
/// 需要证明“无组”的调用者必须同时检查rightSideGroupTraversal().valid。
inline int countRightSideGroups(const Connectivity& conn, GroupRole role, const IntersectionInput& input) {
    const auto traversal = rightSideGroupTraversal(conn, input);
    int count = 0;
    for (const auto& id : traversal.groups) {
        const auto* group = input.findGroup(id);
        if (group && group->role == role) ++count;
    }
    return count;
}

/// 两端非机动、直行、无任一端提右且周边右侧确定无组时，使用机动直行形态补骨干。
/// 提右非机动车端点的直行/左转另按周边右侧途经组分流，不属于该骨干缝隙来源。
/// 缺失组/车道、退化面或投影歧义不能被计数0当作“右侧空旷”的证明。
inline bool usesMotorStraightBackboneGap(const Connectivity& conn, const IntersectionInput& input) {
    if (conn.motor_lane != MotorLaneType::NonMotorLane || conn.turn_type != ConnTurnType::Straight ||
        !isNonMotorLane(conn.entry_lane_id,input) || !isNonMotorLane(conn.exit_lane_id,input) ||
        isYieldRightLane(conn.entry_lane_id,input) || isYieldRightLane(conn.exit_lane_id,input)) return false;
    const auto* entry=input.findGroup(conn.enterGroupId);
    const auto* exit=input.findGroup(conn.exitGroupId);
    const auto* entry_lane=input.findLane(conn.entry_lane_id);
    const auto* exit_lane=input.findLane(conn.exit_lane_id);
    if (!entry || !exit || entry->role!=GroupRole::Entry || exit->role!=GroupRole::Exit ||
        !entry_lane || !exit_lane || entry_lane->geometry.points.size()<2 || exit_lane->geometry.points.size()<2 ||
        std::find(entry->lanes.begin(),entry->lanes.end(),conn.entry_lane_id)==entry->lanes.end() ||
        std::find(exit->lanes.begin(),exit->lanes.end(),conn.exit_lane_id)==exit->lanes.end() ||
        input.entryPtDir(conn.entry_lane_id).second.norm()<1e-10 || input.exitPtDir(conn.exit_lane_id).second.norm()<1e-10)
        return false;
    const auto traversal = rightSideGroupTraversal(conn, input);
    return traversal.valid && traversal.groups.empty();
}

/// 返回与右侧计数相同的周边逆时针途经组；有面时沿真实外环，无面时沿组中心角度。
inline std::vector<LaneGroupId> interveningRightTurnGroups(
    const Connectivity& conn, const IntersectionInput& input) {
    return rightSideGroupTraversal(conn, input).groups;
}

// ─────────────────────────────────────────────────────────────────────────────
// 两线段交点（无穷延长线）
// ─────────────────────────────────────────────────────────────────────────────

/// 计算两条直线（由点+方向定义）的交点。
/// 若近乎平行则返回两起点的中点作兜底。
inline Vec2d lineIntersection(
    const Vec2d& p1, const Vec2d& d1,
    const Vec2d& p2, const Vec2d& d2)
{
    double denom = cross2d(d1, d2);
    if (std::abs(denom) < 1e-10) {
        // 近乎平行，返回中点
        return 0.5 * (p1 + p2);
    }
    double t = cross2d(p2 - p1, d2) / denom;
    return p1 + t * d1;
}

// ─────────────────────────────────────────────────────────────────────────────
// 微偏移辅助（Q5：消除折线重叠）
// ─────────────────────────────────────────────────────────────────────────────

/// 检查两条 polyline 是否在中间段（非端点）存在重叠（近乎平行且距离 < tol）
inline bool polylinesHaveOverlap(
    const LineString2d& a,
    const LineString2d& b,
    double tol)
{
    if (a.points.size() < 2 || b.points.size() < 2) return false;
    const auto& ap = a.points;
    const auto& bp = b.points;
    // 简化检查：取各线段中点到另一折线的距离
    for (size_t i = 1; i < ap.size(); ++i) {
        Vec2d mid = 0.5 * (ap[i - 1].xy() + ap[i].xy());
        double d = pointToPolyline(mid, toVec2dArray(bp));
        if (d < tol) return true;
    }
    return false;
}

/// 对 polyline 的中间点（非首尾）施加向左侧法向的偏移（消重叠）
inline void applyOverlapOffsetToMiddle(
    LineString2d& path,
    double offset)
{
    auto& pts = path.points;
    if (pts.size() < 3) return;
    // 只偏移中间点，保持首尾端点不变
    for (size_t i = 1; i + 1 < pts.size(); ++i) {
        Vec2d d = pts[i + 1].xy() - pts[i - 1].xy();
        if (d.norm() < 1e-10) continue;
        d.normalize();
        Vec2d left_normal{-d.y(), d.x()};  // 左侧法向
        pts[i] = offsetXY(pts[i], left_normal * offset);
    }
}

}  // namespace isg
