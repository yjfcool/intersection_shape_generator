#pragma once

#include "types.h"

namespace isg {

/// 拓扑校验报告：包含错误与警告列表
struct ValidationReport {
    std::vector<std::string> errors;
    std::vector<std::string> warnings;
    bool is_valid() const { return errors.empty(); }
};

/// 路口形态生成器：顶层入口，负责调度连通曲线生成、车道边线生成与路口面生成
class IntersectionShapeGenerator {
public:
    struct Config {
        double sdf_cell_size = 0.2;       ///< SDF网格单元尺寸（米）
        double obstacle_buffer = 1.0;     ///< mode=2障碍物绕行清距（米）；其他mode固定为0m
        double kappa_max = 0.25;          ///< 最大允许曲率
        LBFGSConfig lbfgs;                ///< LBFGS优化器配置
        ConnectivityDirectionConfig connectivity_direction;  ///< 连通方向配置
    };

    IntersectionShapeGenerator();
    explicit IntersectionShapeGenerator(const Config& config);

    /// 生成路口形态：先预检并生成非机动，再生成机动（含预检失败的直行/左转）；
    /// 声明非机动的右转若机动初解真实违反RoadEdge约束，则与既有非机动连接作一次有界联合骨干回退，整批合格后才切换逻辑。
    /// 外围非机动直行补骨干时先生成机动集合并复用其最终几何；预检回退改变集合时有界重建骨干，非机动布局避开来源占位。
    /// 预检失败只改变输出motor_logic及分流统计，输入motor_lane/fixed_shape保持原义；原因写入lastReport().warnings。
    bool generate(const IntersectionInput& input, IntersectionOutput& output, std::string out_dir="");

    /// 获取最近一次校验报告
    const ValidationReport& lastReport() const { return report_; }

private:
    Config config_;
    ValidationReport report_;
};

}  // 命名空间 isg
