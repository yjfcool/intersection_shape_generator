#pragma once

#include "types.h"

namespace isg {

/// 普通曲线的无状态单段候选构造器。
/// 物理、簇和形态约束由 ConstraintEvaluator/选择器负责。
class OrdinaryCurveInitializer {
public:
    /// 无避让普通曲线的首选基础表达：直行按半弦长沿两端方向轴取把手；
    /// 仅当两轴与弦共线时，两个内部控制点重合于等弦中点 M。
    /// 左右转在前向方向交点稳定且不过远时使用交点距离的 2/3。
    /// 同族混用升阶/0.4回退时，最终自然参照可显式启用连续过渡：升阶
    /// 弧弦比从 1.25 接近 1.35 时平滑过渡到 0.4 倍弦长，避免族内跳变。
    /// 默认保留单条初始化规则，避免无族内跳变时改变既有避让搜索起点。
    BezierCurve buildPreferredSingleCubic(
        const Vec2d& entry_point, const Vec2d& entry_tangent,
        const Vec2d& exit_point, const Vec2d& exit_tangent,
        ConnTurnType declared_turn = ConnTurnType::Unknown,
        bool smooth_arc_chord_transition = false) const;

    BezierCurve buildSingleCubic(const Vec2d& entry_point,
                                 const Vec2d& entry_tangent,
                                 const Vec2d& exit_point,
                                 const Vec2d& exit_tangent,
                                 double alpha = 0.4) const;

    std::vector<BezierCurve> buildAlphaCandidates(
        const Vec2d& entry_point, const Vec2d& entry_tangent,
        const Vec2d& exit_point, const Vec2d& exit_tangent,
        const std::vector<double>& alphas) const;
};

}  // 命名空间 isg
