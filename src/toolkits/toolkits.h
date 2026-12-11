//
// Created by yuanjinfa on 2026/8/14.
//

#ifndef ISG_TOOLKITS_H
#define ISG_TOOLKITS_H

#pragma once

#include "types.h"

namespace isg {

    /// 插值曲线z值：根据输入数据的z值
    void ElevationInterpolator(std::vector<ConnectivityCurve>& curves, const IntersectionInput& input);

    /// 根据端点切向计算转向元数据，同时保持输入转向类型兼容。
    ConnTurnType TurnPreprocessor(const Connectivity& connectivity, const IntersectionInput& input);

    /// 完善输入数据缺失信息：复制输入并补齐兼容的组引用(负责groupID补全和可配置方向统一)，不修改调用方原对象
    IntersectionInput InputNormalizer(const IntersectionInput& input);

    /// 跨臂误并保护的阈值与抗抖动基线定义在 `types.h`
    /// （`kGroupDirectionForceLimitDeg` / `kGroupDirectionRobustBaselineM`，可经
    /// `ConnectivityDirectionConfig` 覆盖）。corpus 定标见 `tests/diag_group_dir.cpp`，
    /// 判定理由见实现处注释与架构设计文档 §6.8.9。

    /// 按配置统一同组车道的路口端切向，不修改车道端点位置。
    void ConnectivityDirectionNormalizer(IntersectionInput& input, const ConnectivityDirectionConfig& config);

    /// 初筛机动/非机动挂接；常规非机动逻辑要求进出均为非机动车道。
    /// 声明非机动的直行/左转若进入端或退出端本身是提右非机动车道，右侧途经有组时可例外走非机动。
    /// 顶层生成器随后先提取并处理非机动骨干，骨干路由不成立的直行/左转再回退到机动。
    /// 右转非机动车声明须保留非机动逻辑；右侧途经其它组时走非机动，不要求提右；无组（含任一端提右）或无法定位时先走机动。
    /// 机动曲线因Boundary/RoadEdge失败时，顶层仅在全批非机动骨干回退合格后才切换逻辑；两端机动车道的连接不得由非机动生成器接管。
    /// 右侧组按输入路口外环的逆时针开区间统计，支持凹凸边界；定位无效不能证明右侧空旷。
    /// 两端非机动、任一端均非提右且右侧无进/出组的直行走机动，其形态参与骨干补缝。
    /// 直行/左转任一端是提右非机动车道时，仅右侧途经存在其它组才走非机动，无组或定位无效走机动。
    /// 普通左转的进入机动/退出非机动/非提右候选先参加骨干预检，成功走非机动、失败由顶层回退机动。
    IntersectionInput ConnectivityMotorLogicFilter(const IntersectionInput& raw_input, bool is_motorlogic = true);

};


#endif //ISG_TOOLKITS_H
