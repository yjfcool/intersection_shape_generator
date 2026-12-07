// RoadEdge 非端点净距的统一判定口径。
// mode=2 默认要求 1m；若挂接首尾端点距 RoadEdge 的较小值低于 1m，整条曲线
// 使用 max(0m, 端点最小距离 - 0.1m) 作为非端点阈值，不再按曲线位置逐点豁免。
#ifndef ISG_ROAD_EDGE_CLEARANCE_H
#define ISG_ROAD_EDGE_CLEARANCE_H

#pragma once

#include "types.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace isg {

/// 净距判定的舍入容差（米）。吸收采样落位与折线离散误差。
static constexpr double kRoadEdgeClearanceRoundingTol = 0.0025;
/// mode=2 的默认 RoadEdge 净距；仅此默认值会根据挂接端点距离动态调整。
static constexpr double kDefaultRoadEdgeClearance = 1.0;
/// 端点靠近 RoadEdge 时，非端点阈值比最近端点距离低 0.1m。
static constexpr double kRoadEdgeEndpointClearanceMargin = 0.1;

/// 曲线对 RoadEdge 的净距测量结果。首尾连接点只用于确定整条曲线的有效阈值，
/// 曲线内部采样点则统一按该阈值统计最小距离和最大亏欠。
struct RoadEdgeClearanceMeasure {
    /// 全曲线非端点采样的最小净距。
    double minimum = std::numeric_limits<double>::infinity();
    /// 超过有效净距阈值的最大亏欠。
    double deficit = 0.0;
    /// 首/尾连接点自身到 RoadEdge 的距离。
    double start_distance = std::numeric_limits<double>::infinity();
    double end_distance = std::numeric_limits<double>::infinity();
    /// 根据名义净距及首尾距离计算出的整条曲线有效阈值。
    double required_clearance = 0.0;
    /// minimum 与 deficit 的取值位置，用于报告。
    Vec2d location{0, 0};
    Vec2d deficit_location{0, 0};
    /// 是否至少有一个有效采样点参与测量。
    bool valid = false;
};

/// 根据连接点到 RoadEdge 的距离确定整条曲线的非端点净距阈值。
/// 只有默认 1m 净距按本规则动态调整；其它专用净距（例如 0.9m）保持原值。
inline double roadEdgeClearanceForEndpoints(
        double clearance, double start_distance, double end_distance) {
    if (clearance <= 0.0 || std::abs(clearance - kDefaultRoadEdgeClearance) > 1e-9)
        return clearance;
    const double nearest_endpoint = std::min(start_distance, end_distance);
    if (!std::isfinite(nearest_endpoint) || nearest_endpoint >= clearance)
        return clearance;
    return std::max(0.0, nearest_endpoint - kRoadEdgeEndpointClearanceMargin);
}

/// 测量阶段已用有效阈值计算亏欠；此处统一处理关闭条件，保证生成侧与审计侧口径一致。
inline double roadEdgeClearanceDeficit(
        const RoadEdgeClearanceMeasure& measure, double clearance) {
    if (clearance <= 0.0 || !measure.valid)
        return 0.0;
    return measure.deficit;
}

}  // namespace isg

#endif  // ISG_ROAD_EDGE_CLEARANCE_H
