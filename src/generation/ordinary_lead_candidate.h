#pragma once

#include "curve/curve_utils.h"
#include <algorithm>

namespace isg {

/// 三段少段回退：显式模拟进入/退出直行段，在其端点间构造一个切向对齐的中弧。
/// 不拆分已有单段来伪装必要性；候选仍须通过联合段数选择和完整硬审计。
inline BezierCurve buildOrdinaryLeadArcLeadCandidate(
    const Vec2d& start, const Vec2d& start_tangent,
    const Vec2d& end, const Vec2d& end_tangent,
    double entry_lead, double exit_lead,
    double start_fraction = 2.0 / 3.0, double end_fraction = 2.0 / 3.0) {
    if (start_tangent.norm() < 1e-8 || end_tangent.norm() < 1e-8 ||
        entry_lead < 0.05 || exit_lead < 0.05 ||
        start_fraction <= 0.0 || end_fraction <= 0.0) return {};
    const Vec2d t0 = start_tangent.normalized(), t1 = end_tangent.normalized();
    const Vec2d a = start + entry_lead * t0, b = end - exit_lead * t1;
    if ((b - a).norm() < 0.30) return {};
    const auto bounds = ordinarySingleCubicHandleBounds(a, t0, b, t1, true);
    BezierSegment first, middle, last;
    first.ctrl = {{start, start + (entry_lead / 3.0) * t0,
        start + (2.0 * entry_lead / 3.0) * t0, a}};
    middle.ctrl = {{a,
        a + std::max(bounds.start_min, std::min(1.0, start_fraction) * bounds.start_max) * t0,
        b - std::max(bounds.end_min, std::min(1.0, end_fraction) * bounds.end_max) * t1, b}};
    last.ctrl = {{b, b + (exit_lead / 3.0) * t1,
        b + (2.0 * exit_lead / 3.0) * t1, end}};
    BezierCurve result;
    result.segs = {first, middle, last};
    return result;
}

}  // namespace isg
