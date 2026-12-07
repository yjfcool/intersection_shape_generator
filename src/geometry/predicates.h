#pragma once

#include "types.h"
#include "constraints/road_edge_clearance.h"

namespace isg {

/// 统一的曲线采样，供约束审计和诊断使用。
std::vector<Vec2d> sampleCurveForAudit(const BezierCurve& curve, int samples = 64);

/// 曲线是否存在排除端点后的自交。
bool curveSelfIntersectsForAudit(const BezierCurve& curve, double endpoint_tol = 0.01);

/// 曲线是否穿过多边形（包含内部点和边界交叉）。
bool curveIntersectsPolygonForAudit(const BezierCurve& curve, const Polygon2d& polygon,
                                    int samples = 64, Vec2d* location = nullptr);

/// 曲线是否穿过任一障碍物；硬碰撞优先使用原始 geometry，与旧生成器语义一致。
bool curveIntersectsObstaclesForAudit(const BezierCurve& curve,
                                      const std::vector<Obstacle>& obstacles,
                                      Vec2d* location = nullptr);

/// 两条曲线是否存在非端点的平行贴合/重叠。
bool curvesHaveForbiddenAdherenceForAudit(const BezierCurve& a,
                                          const BezierCurve& b,
                                          double endpoint_tol = 0.15,
                                          double adherence_tol = 0.18);

/// 与曲线贴合审计相同的折线内核；传入 curve.sample(64) 可缓存候选采样，
/// 首尾点仍作为业务端点。仅避免重复采样，不改变容差或见证点判据。
bool polylinesHaveForbiddenAdherenceForAudit(
    const std::vector<Vec2d>& a, const std::vector<Vec2d>& b,
    double endpoint_tol = 0.15, double adherence_tol = 0.18);

/// 按内容构造的只读贴合采样索引。候选几何改变后必须重新构造；索引预存
/// 线段长度/方向及连续8段包围盒，重复配对保持原见证点与端点豁免口径。
struct AdherencePolylineIndex {
    std::vector<Vec2d> points;
    std::vector<Vec2d> directions;
    std::vector<double> lengths;
    std::vector<BoundingBox2d> segment_boxes;
    std::vector<BoundingBox2d> block_boxes;
    BoundingBox2d bbox;
};
AdherencePolylineIndex buildAdherencePolylineIndex(const std::vector<Vec2d>& points);
bool indexedPolylinesHaveForbiddenAdherenceForAudit(
    const AdherencePolylineIndex& a, const AdherencePolylineIndex& b,
    double endpoint_tol = 0.15, double adherence_tol = 0.18);

/// 曲线非端点采样到指定类型边界折线的最小距离。
double minimumCurveBoundaryDistanceForAudit(const BezierCurve& curve,
                                            const std::vector<Boundary>& boundaries,
                                            Boundary::Type type,
                                            int samples = 64,
                                            double endpoint_exclusion = 1e-4,
                                            Vec2d* location = nullptr);

/// 测量曲线对指定类型边界的净距。首尾连接点只用于确定整条曲线的有效阈值；内部采样
/// 点按该阈值统一统计最小净距和最大亏欠。clearance 必须与调用方的名义净距一致。
RoadEdgeClearanceMeasure measureCurveRoadEdgeClearanceForAudit(
    const BezierCurve& curve, const std::vector<Boundary>& boundaries,
    Boundary::Type type, double clearance, int samples = 64,
    double endpoint_exclusion = 1e-4);

}  // 命名空间 isg
