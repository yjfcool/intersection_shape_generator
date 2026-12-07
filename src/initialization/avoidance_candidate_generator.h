#pragma once

#include "types.h"

namespace isg {

/// 物理避让候选的无状态几何构造器。
/// 场景分析、约束审计和候选评分由生成会话负责。
class AvoidanceCandidateGenerator {
public:
    /// 沿障碍凸包的外偏移轮廓生成两侧最短可见折线路径。
    /// clearance 是几何外扩量；平滑后的 Boundary、面、障碍和同簇门禁由调用方复核。
    std::vector<std::vector<Vec2d>> buildObstacleBypassPaths(
        const Vec2d& start, const Vec2d& end,
        const Polygon2d& obstacle, double clearance) const;

    BezierCurve buildWaypointCurve(const std::vector<Vec2d>& points,
                                   const Vec2d& start_tangent,
                                   const Vec2d& end_tangent,
                                   double alpha = 0.34) const;
};

}  // 命名空间 isg
