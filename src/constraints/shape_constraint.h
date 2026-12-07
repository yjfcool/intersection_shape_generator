#pragma once

#include <algorithm>

#include "domain/generation_types.h"
#include "generation/connectivity_generation_context.h"

namespace isg {

/// 普通直行的最小平滑半径为4m，单段与少段回退共用同一曲率门禁。
/// 不能通过改成单段表达放行端部尖钩；128点复核与真实输入回归一致。
constexpr double kOrdinaryStraightMaxCurvature = 0.25;
constexpr int kOrdinaryStraightCurvatureSamples = 128;

/// 显式左右转保留转向语义；端部方向近似一致的显式直行使用直行门禁。
/// 有明显端部转角的直行沿用弦方向分类，避免把弯曲道路连接强制压平。
/// 未提供端部转角时保留原弦方向回退，调用最终门禁时须传入真实端部方向。
inline double ordinaryShapeTurnStrength(ConnTurnType declared_turn,
                                        double geometric_strength,
                                        double endpoint_turn_strength = 1.0) {
    if (declared_turn == ConnTurnType::Straight && endpoint_turn_strength <= 0.25)
        return 0.0;
    if (declared_turn == ConnTurnType::TurnLeft || declared_turn == ConnTurnType::TurnRight)
        return std::max(0.250001, geometric_strength);
    return geometric_strength;
}

/// 检查普通直行/转向曲线的端点、控制轴和形态；严格避让回退允许两段
/// G1 路点曲线；最终表达检查会寻找满足物理、形态及最终邻居关系的
/// 单段替代。候选建池可关闭表达检查，由联合搜索最小化总附加段数。
/// 显式左右转和端部近同向直行使用对应门禁；其余连接回退到弦方向分类。
ConstraintResult evaluateOrdinaryShape(const BezierCurve& curve,
                                       const CurveGenerationContext& context,
                                       const GenerationState& state);

/// 检查几何 U 型调头的三段式、平齐和首尾直行段。
ConstraintResult evaluateUTurnShape(const BezierCurve& curve,
                                    const CurveGenerationContext& context);

/// 检查 U 型首尾跨越相关 Crosswalk 且中弧不侵入。
ConstraintResult evaluateUTurnCrosswalk(const BezierCurve& curve,
                                        const CurveGenerationContext& context);

}  // 命名空间 isg
