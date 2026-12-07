#pragma once

#include "types.h"

namespace isg {

/// 将显式固定形态的输入折线精确转换为逐边三次 Bezier。
/// 该模块只负责表达转换；hasGeometry仅检查点列，是否保留由生成入口结合
/// fixed_shape=1、障碍物、Boundary和同簇等规则判断，不从geometry非空推断固定标志。
class FixedShapeInitializer {
public:
    BezierCurve build(const Connectivity& connectivity) const;
    bool hasGeometry(const Connectivity& connectivity) const;
};

}  // 命名空间 isg
