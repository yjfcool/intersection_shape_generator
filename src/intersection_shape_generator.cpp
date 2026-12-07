#include "intersection_shape_generator.h"
#include "utils.h"
#include "generator/connectivity_generator.h"
#include "constraints/infeasibility_detector.h"
#include "generator/polygon_builder.h"
#include "toolkits/toolkits.h"
#include "optimizer/sdf_field.h"
#include "nonmotor/nonmotor_connectivity_generator.h"
#include "nonmotor/nonmotor_backbone_extractor.h"
#include "nonmotor/nonmotor_utils.h"
#include "io/iodata_shapefile.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <unordered_set>


namespace isg {

IntersectionShapeGenerator::IntersectionShapeGenerator(): config_{} {
}

IntersectionShapeGenerator::IntersectionShapeGenerator(const Config& config): config_(config) {
}

/// 拓扑校验：检查车道组边界数量、连通关系转向类型与几何方位是否一致等
static ValidationReport validateTopology(const IntersectionInput& input) {
    auto turnTypeName = [&](ConnTurnType t) -> const char*  {
        switch (t) {
            case ConnTurnType::UTurnLeft: return "UTurnLeft";
            case ConnTurnType::TurnLeft: return "TurnLeft";
            case ConnTurnType::Straight: return "Straight";
            case ConnTurnType::TurnRight: return "TurnRight";
            case ConnTurnType::UTurnRight: return "UTurnRight";
            default: return "Unknown";
        }
    };
    ValidationReport r;
    for (auto& conn : input.connectivities) {
        ConnTurnType inf = TurnPreprocessor(conn, input);
        if (std::abs((int)conn.turn_type - (int)inf) > 1)
            r.warnings.push_back("Connectivity " + conn.id + ": declared=" + turnTypeName(conn.turn_type)
                + " geometry=" + turnTypeName(inf));
    }
    if (!input.area.geometry.outer.empty() && !isSimplePolygon(input.area.geometry))
        r.errors.push_back("Coarse intersection area is self-intersecting");
    for (auto& sl : input.stop_lines)
        if (!sl.associated_group_id.empty() && !input.laneGroupExists(sl.associated_group_id))
            r.warnings.push_back("StopLine " + sl.id + ": group '" + sl.associated_group_id + "' not found");
    return r;
}

/// 获取数据外轮廓矩形框
static BoundingBox2d getOuterBoundingBox(const IntersectionInput& norm_input) {
    BoundingBox2d roi;
    if (!norm_input.area.geometry.outer.empty())
        roi = norm_input.area.geometry.bbox();
    else {
        for (auto& l : norm_input.lanes) {
            for (auto& p : l.geometry.points)
                roi.expand(p);
        }
        roi.min_pt -= Vec2d(20, 20);
        roi.max_pt += Vec2d(20, 20);
    }
    return roi;
}

bool IntersectionShapeGenerator::generate(
    const IntersectionInput& input, IntersectionOutput& output, std::string out_dir) {
    report_ = ValidationReport{};
    try {
        output.connectivity_curves.clear();
        output.lane_edges.clear();
        output.area = IntersectionArea();
        output.perf = IntersectionOutput::PerfStats{};
        IntersectionInput norm_input = InputNormalizer(input);
        report_ = validateTopology(norm_input);
        if (!report_.is_valid())
            return false;

        // 外围直行骨干需要先取得机动联合结果；SDF只构建一次，所有轮次使用同一物理场景。
        const auto sdf_started=std::chrono::steady_clock::now();
        SDFField sdf;
        if (!norm_input.obstacles.empty()) {
            double clearance=obstacleAvoidanceClearanceForMode(norm_input.mode);
            if (norm_input.mode==2) clearance=std::max(clearance,config_.obstacle_buffer);
            sdf.build(getOuterBoundingBox(norm_input),norm_input.obstacles,config_.sdf_cell_size,clearance);
        }
        output.perf.sdf_build_ms=std::chrono::duration<double,std::milli>(
            std::chrono::steady_clock::now()-sdf_started).count();
        ConnectivityGenerator cgen(config_.lbfgs,config_.connectivity_direction);
        std::vector<ConnectivityCurve> generated_curves;
        double opt_ms=0,early_motor_ms=0;
        bool motor_ready=false;
        std::unordered_set<ConnId> motor_connection_ids;

        auto nonmotor_input = ConnectivityMotorLogicFilter(norm_input, false);
        const IntersectionInput initially_motor_input = ConnectivityMotorLogicFilter(norm_input, true);
        output.perf.motor_count = initially_motor_input.connectivities.size();
        for (const auto& connection:initially_motor_input.connectivities) motor_connection_ids.insert(connection.id);
        const bool has_straight_gap=std::any_of(norm_input.connectivities.begin(),norm_input.connectivities.end(),
            [&](const Connectivity& c) {return usesMotorStraightBackboneGap(c,norm_input);});
        const auto prepare_motor=[&]() {
            auto motor_input=norm_input;
            motor_input.connectivities.erase(std::remove_if(motor_input.connectivities.begin(),motor_input.connectivities.end(),
                [&](const Connectivity& c) {return !motor_connection_ids.count(c.id);}),motor_input.connectivities.end());
            const auto started=std::chrono::steady_clock::now();
            double elapsed=0;
            generated_curves=cgen.generate(motor_input,sdf,&elapsed);
            ElevationInterpolator(generated_curves,motor_input);
            opt_ms+=elapsed;
            early_motor_ms+=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-started).count();
            motor_ready=true;
        };
        // 即使当前所有连通都按机动车逻辑处理，也保留声明非机动车的骨干输出。
        const bool has_nonmotor_declaration =
            std::any_of(input.connectivities.begin(), input.connectivities.end(),
                [](const Connectivity& connection) {
                    return connection.motor_lane == MotorLaneType::NonMotorLane;
                }) ||
            std::any_of(input.lanes.begin(), input.lanes.end(),
                [](const Lane& lane) { return lane.motor_lane == MotorLaneType::NonMotorLane; });

        NonMotorBackbone nonmotor_backbone;
        std::vector<ConnectivityCurve> nonmotor_curves;
        std::vector<NonMotorBackboneRouteFailure> route_failures;
        const auto nonmotor_started = std::chrono::steady_clock::now();
        if (has_nonmotor_declaration) {
            NonMotorBackboneExtractor extractor(out_dir);
            if (has_straight_gap) prepare_motor();
            for (int pass=0;;++pass) {
                nonmotor_backbone=extractor.run(norm_input,generated_curves);
                const auto failures=findNonMotorBackboneRouteFailures(nonmotor_input,nonmotor_backbone);
                if (failures.empty()) break;
                std::unordered_set<ConnId> failed_ids;
                for (const auto& failure:failures) {
                    failed_ids.insert(failure.connectivity_id); motor_connection_ids.insert(failure.connectivity_id);
                    route_failures.push_back(failure);
                }
                nonmotor_input.connectivities.erase(std::remove_if(nonmotor_input.connectivities.begin(),nonmotor_input.connectivities.end(),
                    [&](const Connectivity& c) {return failed_ids.count(c.id)>0;}),nonmotor_input.connectivities.end());
                if (!has_straight_gap) break;
                // 回退改变机动联合集合后重建来源和骨干；最终输出复用同一几何，禁止保留旧骨干。
                // 最多三轮且12秒后不再启动新一轮，不引入无界生成/路由迭代。
                if (pass>=2 || std::chrono::duration<double>(std::chrono::steady_clock::now()-nonmotor_started).count()>12)
                    throw std::runtime_error("straight backbone routing did not stabilize within bounded generation passes");
                prepare_motor();
            }
            extractor.output(nonmotor_backbone,out_dir);
            for (const auto& diagnostic:nonmotor_backbone.diagnostics) report_.warnings.push_back(diagnostic);
            output.perf.motor_count=motor_connection_ids.size();
            output.perf.nonmotor_count = nonmotor_input.connectivities.size();

            if (!nonmotor_input.connectivities.empty()) {
                NonMotorConnectivityGenerator nmgen;
                nonmotor_curves = nmgen.generate(nonmotor_input, {}, nonmotor_backbone);
                ElevationInterpolator(nonmotor_curves, nonmotor_input);
            }
        } else {
            output.perf.nonmotor_count = nonmotor_input.connectivities.size();
        }
        output.perf.nonmotor_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - nonmotor_started).count()-early_motor_ms;

        // 通常非机动先完成；外围直行依赖机动形态时复用预生成结果，不重复生成或改变来源。
        // 机非仍沿用原有重叠/适用净距规则，在最终检查中将冲突记在后生成的机动结果上。
        for (const auto& failure : route_failures) {
            report_.warnings.push_back("Connectivity " + failure.connectivity_id +
                " reassigned to motor logic: " + failure.reason);
        }
        norm_input.connectivities.erase(
            std::remove_if(norm_input.connectivities.begin(), norm_input.connectivities.end(),
                [&](const Connectivity& connection) {
                    return motor_connection_ids.count(connection.id) == 0;
                }),
            norm_input.connectivities.end());
        // 按既有临时策略，机动挂接允许穿行安全岛；保留原障碍合并代码，显式obstacles仍生效。
        // if (!norm_input.safety_islands.empty()) {
        //     for (const auto& si : norm_input.safety_islands) {
        //         Obstacle obstacle = {si.id, si.geometry};
        //         norm_input.obstacles.emplace_back(obstacle);
        //     }
        // }
        if (!motor_ready) {
            generated_curves=cgen.generate(norm_input,sdf,&opt_ms);
            ElevationInterpolator(generated_curves,norm_input);
        }
        auditPrioritizedNonmotorConflicts(input, nonmotor_curves, generated_curves);
        output.perf.optimize_ms = opt_ms;
        output.connectivity_curves = std::move(generated_curves);
        output.connectivity_curves.insert(
            output.connectivity_curves.end(), nonmotor_curves.begin(), nonmotor_curves.end());

        output.perf.edge_gen_ms = 0.0;

        /// 路口面生成
        auto ta = std::chrono::steady_clock::now();
        IntersectionAreaBuilder areabuilder(intersectionAreaExtendDistance(input.mode), 4.0);
        output.area = areabuilder.build(input, output.connectivity_curves, output.lane_edges);
        output.perf.area_gen_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - ta).count();

    } catch (const std::exception& error) {
        report_.errors.push_back(std::string("generation failed: ") + error.what());
        output.connectivity_curves.clear();
        output.lane_edges.clear();
        output.area = IntersectionArea();
        return false;
    } catch (...) {
        report_.errors.push_back("generation failed: unknown exception");
        output.connectivity_curves.clear();
        output.lane_edges.clear();
        output.area = IntersectionArea();
        return false;
    }
    return true;
}

}
