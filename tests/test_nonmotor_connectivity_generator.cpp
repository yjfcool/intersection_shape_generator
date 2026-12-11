#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <algorithm>
#include <array>
#include <string>
#include <chrono>
#include <iostream>
#include <map>
#include <limits>
#include <set>

#include "io/iodata_json.h"
#include "nonmotor/nonmotor_backbone_extractor.h"
#include "nonmotor/nonmotor_connectivity_generator.h"
#include "nonmotor/nonmotor_corner_rounding.h"
#include "nonmotor/nonmotor_surface_constraints.h"
#include "nonmotor/nonmotor_utils.h"
#include "nonmotor/nonmotor_point_thinning.h"
#include "toolkits/toolkits.h"
#include "curve/curve_utils.h"
#include "intersection_shape_generator.h"
#include "constraints/cluster_order.h"
#include "constraints/constraint_evaluator.h"
#include "optimizer/sdf_field.h"

namespace {

isg::Lane makeLane(const std::string& id, const isg::Vec2d& a, const isg::Vec2d& b) {
    isg::Lane lane;
    lane.id = id;
    lane.geometry.points.push_back(isg::Vec3d(a, 1.0));
    lane.geometry.points.push_back(isg::Vec3d(b, 2.0));
    return lane;
}

// 几何回归显式覆盖全部非机动声明；业务分流由专用门禁用例独立验证。
isg::IntersectionInput declaredNonmotorInput(const isg::IntersectionInput& input) {
    auto selected = input;
    selected.connectivities.erase(std::remove_if(selected.connectivities.begin(),
        selected.connectivities.end(), [](const isg::Connectivity& c) {
            return c.motor_lane != isg::MotorLaneType::NonMotorLane;
        }), selected.connectivities.end());
    return selected;
}

bool hasPoint(const isg::LineString2d& line, const isg::Vec2d& point) {
    for (const auto& candidate : line.points)
        if ((candidate.xy() - point).norm() < 1e-7) return true;
    return false;
}

}  // namespace

namespace {

// 进入端(0,0)到退出端(10,0)朝东，右侧为南；分别构造两种角色的额外组。
isg::IntersectionInput rightTurnRoutingInput(int entry_groups, int exit_groups) {
    isg::IntersectionInput input;
    auto entry = makeLane("entry", {0,-10}, {0,0});
    auto exit = makeLane("exit", {10,0}, {20,0});
    entry.motor_lane = exit.motor_lane = isg::MotorLaneType::NonMotorLane;
    entry.laneOrder = exit.laneOrder = -1;
    input.lanes = {entry,exit};
    isg::LaneGroup eg; eg.id="entry-group"; eg.role=isg::GroupRole::Entry; eg.lanes={entry.id};
    isg::LaneGroup xg; xg.id="exit-group"; xg.role=isg::GroupRole::Exit; xg.lanes={exit.id};
    input.lane_groups={eg,xg};
    for (int role=0; role<2; ++role) {
        const int count=role==0 ? entry_groups : exit_groups;
        for (int i=0; i<count; ++i) {
            const std::string id="extra-"+std::to_string(role)+"-"+std::to_string(i);
            auto lane=makeLane(id, {3.0+i,-3.0}, {3.0+i,-2.0});
            lane.laneOrder=-1; input.lanes.push_back(lane);
            isg::LaneGroup g; g.id=id; g.role=role==0 ? isg::GroupRole::Entry : isg::GroupRole::Exit;
            g.lanes={id}; input.lane_groups.push_back(g);
        }
    }
    isg::Connectivity c; c.id="right"; c.entry_lane_id=entry.id; c.exit_lane_id=exit.id;
    c.enterGroupId=eg.id; c.exitGroupId=xg.id; c.turn_type=isg::ConnTurnType::TurnRight;
    c.motor_lane=isg::MotorLaneType::NonMotorLane; input.connectivities.push_back(c);
    return input;
}

// 同一刚体变换作用于车道及路口外环，辅助验证周边顺序与坐标原点/朝向无关。
void transformRoutingLanes(isg::IntersectionInput& input, double angle, const isg::Vec2d& shift) {
    const double cs=std::cos(angle), sn=std::sin(angle);
    const auto transform = [&](isg::Vec3d& p) {
        const double x=p.x(),y=p.y();
        p.x()=cs*x-sn*y+shift.x(); p.y()=sn*x+cs*y+shift.y();
    };
    for (auto& lane:input.lanes) for (auto& p:lane.geometry.points) transform(p);
    for (auto& p:input.area.geometry.outer) transform(p);
}

} // namespace

TEST_CASE("right-turn routing uses perimeter groups independently of yield", "[routing]") {
    for (int entries=0; entries<=2; ++entries) for (int exits=0; exits<=2; ++exits) {
        INFO("right-side entries="<<entries<<" exits="<<exits);
        const auto input=rightTurnRoutingInput(entries,exits);
        CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Entry,input)==entries);
        CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Exit,input)==exits);
        const auto motor=isg::ConnectivityMotorLogicFilter(input,true);
        const auto nm=isg::ConnectivityMotorLogicFilter(input,false);
        // 右侧有组即准入非机动，不要求提右；无组时走机动。
        CHECK(nm.connectivities.size()==size_t(entries+exits>0));
        CHECK(motor.connectivities.size()+nm.connectivities.size()==1);
        // 无输入面的调用沿组中心角度排序；远处候选不在逆时针开区间内。
        auto isolated=input;
        for(size_t i=2;i<isolated.lanes.size();++i) for(auto& p:isolated.lanes[i].geometry.points) p.x()+=30;
        isolated.lanes.push_back(makeLane("north",{100,99},{100,100}));
        isg::LaneGroup north; north.id="north"; north.role=isg::GroupRole::Entry; north.lanes={"north"};
        isolated.lane_groups.push_back(north);
        CHECK(isg::interveningRightTurnGroups(isolated.connectivities[0],isolated).empty());
        CHECK(isg::countRightSideGroups(isolated.connectivities[0],isg::GroupRole::Entry,isolated)==0);
        CHECK(isg::countRightSideGroups(isolated.connectivities[0],isg::GroupRole::Exit,isolated)==0);
        CHECK(isg::ConnectivityMotorLogicFilter(isolated,false).connectivities.empty());
        for (bool entry_yield : {false, true}) for (bool exit_yield : {false, true}) {
            auto yield = input;
            yield.lanes[0].attrs["CON_NUM"] = entry_yield ? "2" : "0";
            yield.lanes[1].attrs["CON_NUM"] = exit_yield ? "3" : "-1";
            const bool expected_motor = entries+exits==0; // 由真实途经组决定，提右两端组合不改变分流。
            CHECK(isg::ConnectivityMotorLogicFilter(yield,true).connectivities.size() == size_t(expected_motor));
            CHECK(isg::ConnectivityMotorLogicFilter(yield,false).connectivities.size() == size_t(!expected_motor));
        }
        // 机动车声明始终优先，不能被特殊右转规则送入非机动生成器。
        auto declared_motor=input; declared_motor.connectivities[0].motor_lane=isg::MotorLaneType::MotorLane;
        CHECK(isg::ConnectivityMotorLogicFilter(declared_motor,false).connectivities.empty());
    }
}

// 右侧没有途经组时全部按机动，不论是单端提右、两端提右还是无提右。
TEST_CASE("right-turn routing sends isolated yield-right endpoints to motor logic", "[routing][right-special]") {
    for(bool entry_yield:{false,true}) for(bool exit_yield:{false,true}) {
        auto input=rightTurnRoutingInput(0,0);
        if(entry_yield) input.lanes[0].attrs["CON_NUM"]="1";
        if(exit_yield) input.lanes[1].attrs["CON_NUM"]="1";
        CHECK(isg::interveningRightTurnGroups(input.connectivities[0],input).empty());
        CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
        auto missing=input; missing.connectivities[0].exit_lane_id="missing";
        CHECK_FALSE(isg::isYieldRightLane(missing.connectivities[0].exit_lane_id,missing));
        CHECK(isg::ConnectivityMotorLogicFilter(missing,false).connectivities.empty());
        input.connectivities[0].motor_lane=isg::MotorLaneType::MotorLane;
        CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
    }
}

TEST_CASE("nonmotor logic requires nonmotor lanes at both endpoints", "[routing][nonmotor-endpoints]") {
    using namespace isg;
    for(const auto turn:{ConnTurnType::Straight,ConnTurnType::TurnLeft,ConnTurnType::TurnRight,
                         ConnTurnType::UTurnLeft,ConnTurnType::UTurnRight}) {
        auto input=rightTurnRoutingInput(1,0);
        input.connectivities[0].turn_type=turn;
        input.lanes[0].attrs["CON_NUM"]="1";
        input.lanes[0].motor_lane=MotorLaneType::MotorLane;
        REQUIRE(ConnectivityMotorLogicFilter(input,false).connectivities.empty());
        const auto motor=ConnectivityMotorLogicFilter(input,true);
        REQUIRE(motor.connectivities.size()==1);
        CHECK(motor.connectivities.front().id=="right");
    }
    auto both_nonmotor=rightTurnRoutingInput(1,0);
    both_nonmotor.connectivities.front().turn_type=ConnTurnType::TurnRight;
    CHECK(ConnectivityMotorLogicFilter(both_nonmotor,false).connectivities.size()==1);
}

TEST_CASE("straight and left nonmotor routes require forward backbone hits and a CCW path",
          "[routing][backbone-route]") {
    auto input=rightTurnRoutingInput(0,0);
    input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    input.area.geometry.outer={{-10,-10},{10,-10},{10,10},{-10,10}};
    isg::NonMotorBackbone backbone;
    backbone.closed=true;
    backbone.ring_geometry.points={{-5,-5},{5,-5},{5,5},{-5,5},{-5,-5}};
    CHECK(isg::findNonMotorBackboneRouteFailures(input,backbone).empty());

    // 仅最近投影能贴到骨干但没有射线交点时，路由预检必须回退为机动。
    auto no_hit=input;
    no_hit.lanes[0].geometry.points={{-10,10},{0,10}};
    auto failures=isg::findNonMotorBackboneRouteFailures(no_hit,backbone);
    REQUIRE(failures.size()==1);
    CHECK(failures[0].connectivity_id=="right");
    CHECK(failures[0].reason.find("does not intersect")!=std::string::npos);

    // 环顺序反向虽能截到几何，但不能作为按逆时针连续截取的路径。
    auto clockwise=backbone;
    std::reverse(clockwise.ring_geometry.points.begin(),clockwise.ring_geometry.points.end());
    failures=isg::findNonMotorBackboneRouteFailures(input,clockwise);
    REQUIRE(failures.size()==1);
    CHECK(failures[0].reason.find("counterclockwise")!=std::string::npos);

    // 未闭合环不能支撑跨环路径；同一几何仍有交点，但截取串不合格。
    auto open=backbone;
    open.closed=false;
    failures=isg::findNonMotorBackboneRouteFailures(input,open);
    REQUIRE(failures.size()==1);
    CHECK(failures[0].reason.find("counterclockwise")!=std::string::npos);

    input.connectivities[0].turn_type=isg::ConnTurnType::TurnLeft;
    CHECK(isg::findNonMotorBackboneRouteFailures(input,backbone).empty());
    // 仅一端命中也必须回退；右转和掉头不受这项直行/左转门禁影响。
    auto bad_exit=input;
    bad_exit.lanes[1].geometry.points={{10,10},{20,10}};
    CHECK(isg::findNonMotorBackboneRouteFailures(bad_exit,backbone).size()==1);
    for (const auto turn : {isg::ConnTurnType::TurnRight,isg::ConnTurnType::UTurnLeft}) {
        no_hit.connectivities[0].turn_type=turn;
        CHECK(isg::findNonMotorBackboneRouteFailures(no_hit,backbone).empty());
    }

    // 共线有限段上的最近前向交点、重复环顶点都不能被误判为未命中或断路。
    auto collinear=input;
    collinear.lanes[0].geometry.points={{-10,-5},{-8,-5}};
    CHECK(isg::findNonMotorBackboneRouteFailures(collinear,backbone).empty());
    auto repeated=backbone;
    repeated.ring_geometry.points.insert(repeated.ring_geometry.points.begin()+2,{5,-5});
    CHECK(isg::findNonMotorBackboneRouteFailures(input,repeated).empty());
    auto missing=input;
    missing.connectivities[0].entry_lane_id="missing";
    CHECK(isg::findNonMotorBackboneRouteFailures(missing,backbone).size()==1);
    missing=input;
    missing.lanes[1].geometry.points={missing.lanes[1].geometry.points.front()};
    CHECK(isg::findNonMotorBackboneRouteFailures(missing,backbone).size()==1);
}

TEST_CASE("nonmotor CCW cuts follow continuous open chains independently of edge direction",
          "[routing][backbone-route]") {
    auto input=rightTurnRoutingInput(0,0);
    input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    input.lanes[0].geometry.points={{0,-10},{0,-8}};
    input.lanes[1].geometry.points={{0,8},{0,10}};
    isg::NonMotorBackbone backbone;
    const std::vector<isg::Vec3d> corners={{-5,-5},{5,-5},{5,5},{-5,5}};
    for(size_t i=0;i<corners.size();++i) {
        isg::NonMotorBackboneNode n; n.id=std::to_string(i); n.point=corners[i];
        backbone.nodes.push_back(n);
        if(i+1==corners.size()) continue;
        isg::NonMotorBackboneEdge e;
        e.id="edge-"+std::to_string(i); e.from=std::to_string(i); e.to=std::to_string(i+1);
        e.geometry.points={corners[i],corners[i+1]}; e.branch=true;
        if(i==1) e.geometry.points.insert(e.geometry.points.begin()+1,{6,0});
        backbone.edges.push_back(e);
    }
    CHECK(isg::findNonMotorBackboneRouteFailures(input,backbone).empty());
    // 实际生成必须使用同一开链截取，不能预检准入后退化成两交点直连。
    auto generated_backbone=backbone;
    auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},generated_backbone);
    REQUIRE(curves.size()==1);
    CHECK(curves[0].violation.reason.find("no connected backbone route")==std::string::npos);
    auto reversed=backbone;
    std::reverse(reversed.edges.begin(),reversed.edges.end());
    for(auto& e:reversed.edges) {
        std::swap(e.from,e.to); std::reverse(e.geometry.points.begin(),e.geometry.points.end());
    }
    CHECK(isg::findNonMotorBackboneRouteFailures(input,reversed).empty());
    auto broken=backbone; broken.edges[1].from="unconnected";
    CHECK(isg::findNonMotorBackboneRouteFailures(input,broken).size()==1);
    broken=backbone; broken.edges[1].geometry.points.front().x()+=1;
    CHECK(isg::findNonMotorBackboneRouteFailures(input,broken).size()==1);
    auto clockwise=input;
    clockwise.lanes[0].geometry.points={{0,10},{0,8}};
    clockwise.lanes[1].geometry.points={{0,-8},{0,-10}};
    CHECK(isg::findNonMotorBackboneRouteFailures(clockwise,backbone).size()==1);
}

// 掉头允许沿开链双向取短路，但拓扑断缝、坐标断缝都不能用几何直连掩盖。
TEST_CASE("nonmotor Uturns cut continuous open chains in either direction without bridging gaps",
          "[uturn-group][backbone-route]") {
    using namespace isg;
    auto input=rightTurnRoutingInput(0,0);
    auto& c=input.connectivities[0];c.turn_type=ConnTurnType::UTurnLeft;
    input.lanes[0].geometry.points={{-4,-8},{-4,-4}};
    input.lanes[1].geometry.points={{4,-4},{4,-8}};
    NonMotorBackbone backbone;
    const std::vector<Vec3d> corners={{-6,0},{0,0},{6,0}};
    for (size_t i=0;i<corners.size();++i) {
        NonMotorBackboneNode n;n.id=std::to_string(i);n.point=corners[i];backbone.nodes.push_back(n);
        if (i+1==corners.size()) continue;
        NonMotorBackboneEdge e;e.id="part"+std::to_string(i);e.from=std::to_string(i);e.to=std::to_string(i+1);
        e.geometry.points={corners[i],corners[i+1]};e.branch=true;backbone.edges.push_back(e);
    }
    for (bool reverse:{false,true}) {
        auto bb=backbone;
        if (reverse) for (auto& e:bb.edges) {std::swap(e.from,e.to);std::reverse(e.geometry.points.begin(),e.geometry.points.end());}
        const auto curves=NonMotorConnectivityGenerator().generate(input,{},bb);
        REQUIRE(curves.size()==1);CHECK(curves[0].status==CurveStatus::OK);
        CHECK(curves[0].geometry.points.front()==input.lanes[0].geometry.points.back());
        CHECK(curves[0].geometry.points.back()==input.lanes[1].geometry.points.front());
    }
    for (bool coordinate_gap:{false,true}) {
        auto bb=backbone;
        if (coordinate_gap) bb.edges[1].geometry.points.front().x()+=0.1;
        else bb.edges[1].from="gap";
        const auto curves=NonMotorConnectivityGenerator().generate(input,{},bb);
        REQUIRE(curves.size()==1);CHECK(curves[0].status==CurveStatus::Infeasible);
        CHECK(curves[0].violation.reason.find("no connected backbone route")!=std::string::npos);
    }
}

TEST_CASE("216919975 route preflight keeps the available CCW chain and rejects the missing arc",
          "[routing][backbone-route]") {
    const auto input=isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216919975_100001191.json");
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    auto backbone=isg::NonMotorBackboneExtractor("").run(input);
    CHECK_FALSE(backbone.closed);
    const auto failures=isg::findNonMotorBackboneRouteFailures(nonmotor,backbone);
    std::set<std::string> failed_ids;
    for(const auto& failure:failures) failed_ids.insert(failure.connectivity_id);
    CHECK((failed_ids==std::set<std::string>{"14","22","40"}));
    // 56可经底部横道、道路Gap、右侧横道及43101034道路Gap连续逆时针截取。
    // 48是掉头，不受本次直行/左转预检影响。
    for(auto& edge:backbone.edges) {
        std::swap(edge.from,edge.to); std::reverse(edge.geometry.points.begin(),edge.geometry.points.end());
    }
    const auto reversed_failures=isg::findNonMotorBackboneRouteFailures(nonmotor,backbone);
    std::set<std::string> reversed_ids;
    for(const auto& failure:reversed_failures) reversed_ids.insert(failure.connectivity_id);
    CHECK(reversed_ids==failed_ids);
}

// 没有骨干的直行/左转按机动真实生成，保留机非声明；重复调用不能残留旧曲线或分流告警。
TEST_CASE("top-level nonmotor route failure is generated once by motor logic",
          "[routing][backbone-route][priority]") {
    for (const auto turn : {isg::ConnTurnType::Straight,isg::ConnTurnType::TurnLeft})
    for (bool fixed : {false,true}) {
        auto input=rightTurnRoutingInput(1,0);
        input.connectivities[0].turn_type=turn;
        input.lanes[0].attrs["CON_NUM"]="1";
        if (turn==isg::ConnTurnType::Straight) {
            input.lanes[0].geometry.points={{-10,0,1},{0,0,2}};
            input.lanes[1].geometry.points={{10,0,3},{20,0,4}};
        } else {
            input.lanes[1].geometry.points={{-10,10,3},{-20,10,4}};
            isg::SafetyIsland island;
            island.geometry.outer={{1,1},{2,1},{2,2},{1,2}};
            input.safety_islands.push_back(island);
        }
        input.connectivities[0].fixed_shape=fixed;
        if(fixed) {
            input.connectivities[0].geometry.points={input.lanes[0].geometry.points.back()};
            if(turn==isg::ConnTurnType::TurnLeft)
                input.connectivities[0].geometry.points.push_back({0,10,2.5});
            input.connectivities[0].geometry.points.push_back(input.lanes[1].geometry.points.front());
        }
        REQUIRE(isg::ConnectivityMotorLogicFilter(input,false).connectivities.size()==1);
        const auto before=input.connectivities[0];
        isg::IntersectionShapeGenerator generator;
        isg::IntersectionOutput output;
        const auto started=std::chrono::steady_clock::now();
        REQUIRE(generator.generate(input,output,std::string(PROJECT_ROOT_DIR)+"/cmake-build-fast/nonmotor-priority-test"));
        CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<15);
        REQUIRE(output.connectivity_curves.size()==1);
        const auto& curve=output.connectivity_curves[0];
        CHECK(curve.motor_lane==isg::MotorLaneType::NonMotorLane);
        CHECK(curve.motor_logic==isg::MotorLogicType::MotorLogic);
        CHECK(curve.fixed_shape==fixed);
        CHECK(output.perf.motor_count==1);
        CHECK(output.perf.nonmotor_count==0);
        REQUIRE(curve.curve);
        CHECK((curve.curve->startPt()-input.entryPtDir(before.entry_lane_id).first).norm()<1e-8);
        CHECK((curve.curve->endPt()-input.exitPtDir(before.exit_lane_id).first).norm()<1e-8);
        CHECK(curve.curve->startTan().normalized().dot(input.entryPtDir(before.entry_lane_id).second)>0.999);
        CHECK(curve.curve->endTan().normalized().dot(input.exitPtDir(before.exit_lane_id).second)>0.999);
        CHECK_FALSE(isg::curveSelfIntersectsBusiness(*curve.curve,1.0));
        if(fixed) CHECK(curve.geometry.points==before.geometry.points);
        CHECK_FALSE(generator.lastReport().warnings.empty());
        CHECK(input.connectivities[0].motor_lane==before.motor_lane);
        CHECK(input.connectivities[0].fixed_shape==before.fixed_shape);
        REQUIRE(generator.generate(input,output,std::string(PROJECT_ROOT_DIR)+"/cmake-build-fast/nonmotor-priority-test"));
        CHECK(output.connectivity_curves.size()==1);
    }
}

// 混合端部普通左转先进入候选；前向射线未命中、缺骨干或方向退化仍由顶层只回退一次。
TEST_CASE("motor-to-nonmotor ordinary left turns use backbone preflight before motor fallback",
          "[routing][backbone-route][left-preflight]") {
    using namespace isg;
    auto input=rightTurnRoutingInput(0,0);
    auto& connection=input.connectivities[0]; connection.turn_type=ConnTurnType::TurnLeft;
    input.lanes[0].motor_lane=MotorLaneType::MotorLane;
    input.lanes[1].geometry.points={{0,10,2},{0,20,3}};
    input.lanes[0].geometry.points={{-20,0,1},{-10,0,2}};
    const auto before=input;
    REQUIRE(ConnectivityMotorLogicFilter(input,false).connectivities.size()==1);
    CHECK(ConnectivityMotorLogicFilter(input,true).connectivities.empty());
    // 机动声明优先，提右/小路口特殊规则保持原口径，不将本次策略外推到其它分流分支。
    auto motor_declared=input; motor_declared.connectivities[0].motor_lane=MotorLaneType::MotorLane;
    CHECK(ConnectivityMotorLogicFilter(motor_declared,false).connectivities.empty());
    auto yielding=input; yielding.lanes[0].attrs["CON_NUM"]="1";
    CHECK(ConnectivityMotorLogicFilter(yielding,false).connectivities.empty());
    auto small=input;
    Lane extra=makeLane("small-nm",{-21,0},{-11,0}); extra.motor_lane=MotorLaneType::NonMotorLane;
    small.lanes.push_back(extra); small.lane_groups[0].lanes.push_back(extra.id);
    CHECK(ConnectivityMotorLogicFilter(small,false).connectivities.empty());

    NonMotorBackbone ring; ring.closed=true;
    ring.ring_geometry.points={{-5,-5},{5,-5},{5,5},{-5,5},{-5,-5}};
    CHECK(findNonMotorBackboneRouteFailures(ConnectivityMotorLogicFilter(input,false),ring).empty());
    for (int scenario:{0,1,2}) {
        auto failed=input;
        NonMotorBackbone empty;
        if (scenario==1) failed.lanes[0].geometry.points={{-20,8},{-10,8}};
        if (scenario==2) failed.lanes[0].geometry.points={failed.lanes[0].geometry.points.back()};
        const auto errors=findNonMotorBackboneRouteFailures(ConnectivityMotorLogicFilter(failed,false),
            scenario==0?empty:ring);
        REQUIRE(errors.size()==1); CHECK(errors[0].connectivity_id==connection.id);
        CHECK(errors[0].reason.find(scenario==2?"no valid extension":"does not intersect")!=std::string::npos);
    }
    for (bool fixed:{false,true}) {
        auto failed=input;
        failed.connectivities[0].fixed_shape=fixed;
        if (fixed) failed.connectivities[0].geometry.points={{-10,0,2},{0,0,2},{0,10,2}};
        IntersectionShapeGenerator generator; IntersectionOutput output;
        for (int repeat=0;repeat<2;++repeat) {
            REQUIRE(generator.generate(failed,output,"./cmake-build-fast/left-preflight-fallback/"));
            REQUIRE(output.connectivity_curves.size()==1);
            const auto& curve=output.connectivity_curves[0];
            CHECK(curve.id==connection.id); CHECK(curve.motor_lane==MotorLaneType::NonMotorLane);
            CHECK(curve.motor_logic==MotorLogicType::MotorLogic);
            CHECK(curve.fixed_shape==fixed);
            if (fixed) CHECK(curve.geometry.points==failed.connectivities[0].geometry.points);
            CHECK(output.perf.motor_count==1); CHECK(output.perf.nonmotor_count==0);
            CHECK(std::count_if(generator.lastReport().warnings.begin(),generator.lastReport().warnings.end(),
                [&](const std::string& warning) {return warning.find("Connectivity "+connection.id+" reassigned to motor logic:")!=std::string::npos;})==1);
        }
    }
    CHECK(input.connectivities[0].motor_lane==before.connectivities[0].motor_lane);
    CHECK(input.lanes[0].motor_lane==before.lanes[0].motor_lane);
    CHECK(input.lanes[1].motor_lane==before.lanes[1].motor_lane);
}

// 优先非机动几何保持不变；最终检查只将原有重叠/适用净距冲突记在后生成的机动结果上。
TEST_CASE("prioritized nonmotor geometry stays immutable during final conflict checks",
          "[routing][priority]") {
    auto input=rightTurnRoutingInput(0,0);
    input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    input.connectivities[0].motor_lane=isg::MotorLaneType::MotorLane;
    input.lanes[0].geometry.points={{-10,0},{0,0}};
    input.lanes[1].geometry.points={{10,0},{20,0}};
    isg::ConnectivityCurve reserved;
    reserved.id="reserved-nonmotor";
    reserved.entry_lane_id="entry"; reserved.exit_lane_id="exit";
    reserved.motor_logic=isg::MotorLogicType::NonMotorLogic;
    reserved.geometry.points={{0,10,1},{5,10,2},{10,10,3}};
    const auto original=reserved.geometry.points;
    isg::ConnectivityCurve motor;
    motor.id="motor"; motor.geometry.points=original;
    std::vector<isg::ConnectivityCurve> motors{motor};
    isg::auditPrioritizedNonmotorConflicts(input,{reserved},motors);
    CHECK(motors[0].status==isg::CurveStatus::Infeasible);
    CHECK(motors[0].violation.reason.find("nonmotor overlap conflict")!=std::string::npos);
    CHECK(motors[0].geometry.points==original);

    input.lanes[0].motor_lane=isg::MotorLaneType::MotorLane;
    input.lanes[1].motor_lane=isg::MotorLaneType::NonMotorLane;
    motor.geometry.points={{0,10.5},{10,10.5}}; motors={motor};
    isg::auditPrioritizedNonmotorConflicts(input,{reserved},motors);
    CHECK(motors[0].status==isg::CurveStatus::Degraded);
    CHECK(motors[0].violation.reason.find("nonmotor clearance conflict")!=std::string::npos);
    CHECK(reserved.geometry.points==original);

    // 单点机非交叉不是原有重叠规则的禁行对象，不应新增“一律不交叉”的门禁。
    input.lanes[0].motor_lane=isg::MotorLaneType::NonMotorLane;
    motor.geometry.points={{5,9},{5,11}}; motors={motor};
    isg::auditPrioritizedNonmotorConflicts(input,{reserved},motors);
    CHECK(motors[0].status==isg::CurveStatus::OK);
}

// 全路口生成单独执行，避免与其他测试并发时污染15秒单路口计时。
TEST_CASE("216919975 generates nonmotor first and emits each final routing exactly once",
          "[.][priority-full]") {
    const auto input=isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216919975_100001191.json");
    const auto input_copy=input;
    isg::IntersectionOutput output;
    isg::IntersectionShapeGenerator generator;
    const auto started=std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,std::string(PROJECT_ROOT_DIR)+
                               "/cmake-build-fast/nonmotor-priority-full"));
    const double milliseconds=std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-started).count();
    INFO("full intersection milliseconds="<<milliseconds);
    CHECK(milliseconds<15000.0);
    CHECK(output.perf.motor_count==46);
    CHECK(output.perf.nonmotor_count==2);
    REQUIRE(output.connectivity_curves.size()==input.connectivities.size());
    std::set<std::string> ids, nonmotor_ids;
    for(const auto& curve:output.connectivity_curves) {
        CHECK(ids.insert(curve.id).second);
        if(curve.motor_logic==isg::MotorLogicType::NonMotorLogic) nonmotor_ids.insert(curve.id);
    }
    CHECK((nonmotor_ids==std::set<std::string>{"48","56"}));
    for(const auto* id:{"14","22","40"}) {
        const auto curve=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const isg::ConnectivityCurve& c){return c.id==id;});
        REQUIRE(curve!=output.connectivity_curves.end());
        CHECK(curve->motor_logic==isg::MotorLogicType::MotorLogic);
        CHECK(curve->motor_lane==isg::MotorLaneType::NonMotorLane);
        CHECK(std::any_of(generator.lastReport().warnings.begin(),generator.lastReport().warnings.end(),
            [&](const std::string& warning){return warning.find("Connectivity "+std::string(id)+
                " reassigned to motor logic:")!=std::string::npos;}));
    }
    // 与不传入机动曲线的独立生成逐点对照，证明后续机动处理没有改写优先非机动几何。
    auto nonmotor=input;
    nonmotor.connectivities.erase(std::remove_if(nonmotor.connectivities.begin(),nonmotor.connectivities.end(),
        [&](const isg::Connectivity& c){return nonmotor_ids.count(c.id)==0;}),nonmotor.connectivities.end());
    auto backbone=isg::NonMotorBackboneExtractor("").run(input);
    auto expected=isg::NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    isg::ElevationInterpolator(expected,nonmotor);
    for(const auto& curve:expected) {
        const auto actual=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const isg::ConnectivityCurve& c){return c.id==curve.id;});
        REQUIRE(actual!=output.connectivity_curves.end());
        CHECK(actual->geometry.points==curve.geometry.points);
    }
    for(size_t i=0;i<input.connectivities.size();++i) {
        CHECK(input.connectivities[i].motor_lane==input_copy.connectivities[i].motor_lane);
        CHECK(input.connectivities[i].fixed_shape==input_copy.connectivities[i].fixed_shape);
    }
}

TEST_CASE("216919975 right-turn yield endpoints without right-side groups use motor logic",
          "[routing][right-special]") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216919975_100001191.json");
    const auto motor = isg::ConnectivityMotorLogicFilter(input, true);
    const auto nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    // 29没有提右端，也必须进入机动；固定完整分区，避免只覆盖8/27/43。
    std::set<std::string> nonmotor_ids;
    for (const auto& conn : nonmotor.connectivities) nonmotor_ids.insert(conn.id);
    CHECK((nonmotor_ids == std::set<std::string>{"14", "22", "40", "48", "56"}));
    CHECK(motor.connectivities.size() + nonmotor.connectivities.size() == input.connectivities.size());
    for (const auto* id : {"8", "27", "43"}) {
        const auto original = std::find_if(input.connectivities.begin(), input.connectivities.end(),
            [&](const isg::Connectivity& conn) { return conn.id == id; });
        REQUIRE(original != input.connectivities.end());
        REQUIRE(original->turn_type == isg::ConnTurnType::TurnRight);
        CHECK(original->motor_lane == isg::MotorLaneType::NonMotorLane);
        CHECK(isg::isYieldRightLane(original->entry_lane_id, input) !=
              isg::isYieldRightLane(original->exit_lane_id, input));
        CHECK((isg::isYieldRightLane(original->entry_lane_id, input) ||
               isg::isYieldRightLane(original->exit_lane_id, input)));
        CHECK(isg::countRightSideGroups(*original, isg::GroupRole::Entry, input) +
              isg::countRightSideGroups(*original, isg::GroupRole::Exit, input) == 0);
        CHECK(std::any_of(motor.connectivities.begin(), motor.connectivities.end(),
            [&](const isg::Connectivity& conn) { return conn.id == id; }));
        CHECK(std::none_of(nonmotor.connectivities.begin(), nonmotor.connectivities.end(),
            [&](const isg::Connectivity& conn) { return conn.id == id; }));
    }
}

TEST_CASE("CON_NUM is yield-right only when its numeric value is positive", "[routing][right-special]") {
    auto input = rightTurnRoutingInput(0, 0);
    const auto check = [&](const std::string& value, bool expected) {
        input.lanes[0].attrs["CON_NUM"] = value;
        CHECK(isg::isYieldRightLane(input.lanes[0].id, input) == expected);
    };
    check("1", true);
    check("2.5", true);
    check(" 0.5 ", true);
    check("0", false);
    check("-1", false);
    check("nan", false);
    check("invalid", false);
    input.lanes[0].attrs.erase("CON_NUM");
    CHECK_FALSE(isg::isYieldRightLane(input.lanes[0].id, input));
}

// 等角周边构型给出独立已知顺序，同时覆盖进入/退出两类中间组及跨角度零点。
TEST_CASE("right-turn intervening groups follow the counter-clockwise open interval", "[routing][right-special]") {
    isg::IntersectionInput input;
    for(int i=0;i<8;++i) {
        const isg::Vec2d point(10*std::cos(i*isg::PI/4),10*std::sin(i*isg::PI/4));
        const auto id="ring-"+std::to_string(i);
        const bool entry=i%2==0;
        input.lanes.push_back(makeLane(id,entry ? point*1.1 : point,entry ? point : point*1.1));
        isg::LaneGroup group; group.id=id; group.role=entry ? isg::GroupRole::Entry : isg::GroupRole::Exit;
        group.lanes={id}; input.lane_groups.push_back(group);
    }
    isg::Connectivity c; c.id="right"; c.enterGroupId="ring-0"; c.exitGroupId="ring-3";
    c.entry_lane_id="ring-0"; c.exit_lane_id="ring-3";
    c.turn_type=isg::ConnTurnType::TurnRight; c.motor_lane=isg::MotorLaneType::NonMotorLane;
    input.connectivities={c};
    for(double angle:{0.0,0.7,2.4,5.9}) {
        auto changed=input; transformRoutingLanes(changed,angle,{230,-170});
        std::reverse(changed.lanes.begin(),changed.lanes.end());
        std::reverse(changed.lane_groups.begin(),changed.lane_groups.end());
        // 重复车道和完全重复组不改变中心权重及周边顺序。
        for(auto& g:changed.lane_groups) g.lanes.push_back(g.lanes[0]);
        changed.lane_groups.push_back(changed.lane_groups[0]);
        CHECK((isg::interveningRightTurnGroups(c,changed)==std::vector<isg::LaneGroupId>{"ring-1","ring-2"}));
        // 右侧途经组存在时直接走非机动，不要求提右。
        CHECK(isg::ConnectivityMotorLogicFilter(changed,false).connectivities.size()==1);
    }
    c.enterGroupId="ring-6"; c.exitGroupId="ring-1";
    CHECK((isg::interveningRightTurnGroups(c,input)==std::vector<isg::LaneGroupId>{"ring-7","ring-0"}));
    c.enterGroupId="ring-0";
    CHECK(isg::interveningRightTurnGroups(c,input).empty());
    c.exitGroupId="missing"; CHECK(isg::interveningRightTurnGroups(c,input).empty());
    c.exitGroupId=c.enterGroupId; CHECK(isg::interveningRightTurnGroups(c,input).empty());
    // 同位置组不能充当途经组，空组或位于中心的组不能制造角度。
    input.lane_groups.push_back(input.lane_groups[0]); input.lane_groups.back().id="same-position";
    c.exitGroupId="same-position"; CHECK(isg::interveningRightTurnGroups(c,input).empty());
    isg::LaneGroup empty; empty.id="empty"; empty.lanes={"missing"}; input.lane_groups.push_back(empty);
    CHECK(isg::interveningRightTurnGroups(c,input).empty());
    auto degenerate=rightTurnRoutingInput(0,0);
    degenerate.lanes.push_back(makeLane("center",{4,-1},{5,0}));
    isg::LaneGroup center; center.id="center"; center.role=isg::GroupRole::Entry; center.lanes={"center"};
    degenerate.lane_groups.push_back(center);
    CHECK(isg::interveningRightTurnGroups(degenerate.connectivities[0],degenerate).empty());
    degenerate.connectivities[0].enterGroupId="center";
    CHECK(isg::interveningRightTurnGroups(degenerate.connectivities[0],degenerate).empty());
}

// 非提右外围直行走机动；提右端点仍要求右侧有途经组，任意角色的途经组均可准入。
TEST_CASE("perimeter nonmotor straights reserve motor geometry while yield endpoints keep their routing",
          "[routing][straight-gap]") {
    using namespace isg;
    for (int entries:{0,1}) for (int exits:{0,1}) for (bool yield:{false,true}) {
        auto input=rightTurnRoutingInput(entries,exits);
        auto& c=input.connectivities.front(); c.turn_type=ConnTurnType::Straight;
        if (yield) input.lanes[0].attrs["CON_NUM"]="1";
        SafetyIsland island; island.geometry.outer={{1,1},{2,1},{2,2},{1,2}};
        input.safety_islands.push_back(island);
        CHECK(usesMotorStraightBackboneGap(c,input)==(!yield && entries+exits==0));
        CHECK(ConnectivityMotorLogicFilter(input,true).connectivities.size()==size_t(entries+exits==0));
        CHECK(ConnectivityMotorLogicFilter(input,false).connectivities.size()==size_t(entries+exits>0));
        auto moved=input; transformRoutingLanes(moved,0.81,{400,-260});
        CHECK(usesMotorStraightBackboneGap(moved.connectivities[0],moved)==(!yield && entries+exits==0));
        auto exit_yield=input;exit_yield.lanes[1].attrs["CON_NUM"]="1";
        CHECK_FALSE(usesMotorStraightBackboneGap(exit_yield.connectivities[0],exit_yield));
        CHECK(ConnectivityMotorLogicFilter(exit_yield,false).connectivities.size()==size_t(entries+exits>0));
        auto missing=input; missing.connectivities[0].enterGroupId="missing";
        CHECK_FALSE(usesMotorStraightBackboneGap(missing.connectivities[0],missing));
        auto mixed=input; mixed.lanes[0].motor_lane=MotorLaneType::MotorLane;
        CHECK_FALSE(usesMotorStraightBackboneGap(mixed.connectivities[0],mixed));
        auto motor=input; motor.connectivities[0].motor_lane=MotorLaneType::MotorLane;
        CHECK_FALSE(usesMotorStraightBackboneGap(motor.connectivities[0],motor));
    }
}

// 提右前提必须落在同一端；右侧有途经组才进入非机动，右侧无组按机动处理。
TEST_CASE("straight yield-right routing requires a same-end nonmotor lane and a traversed group",
          "[routing][straight-yield]") {
    for(bool entry_nm:{false,true}) for(bool exit_nm:{false,true})
        for(bool entry_yield:{false,true}) for(bool exit_yield:{false,true}) {
        INFO("entry nm/yield="<<entry_nm<<'/'<<entry_yield<<" exit="<<exit_nm<<'/'<<exit_yield);
        auto no_group=rightTurnRoutingInput(0,0);
        auto with_group=rightTurnRoutingInput(1,0);
        for(auto* input:{&no_group,&with_group}) {
            input->connectivities[0].turn_type=isg::ConnTurnType::Straight;
            input->lanes[0].motor_lane=entry_nm ? isg::MotorLaneType::NonMotorLane : isg::MotorLaneType::MotorLane;
            input->lanes[1].motor_lane=exit_nm ? isg::MotorLaneType::NonMotorLane : isg::MotorLaneType::MotorLane;
            if(entry_yield) input->lanes[0].attrs["CON_NUM"]="1";
            if(exit_yield) input->lanes[1].attrs["CON_NUM"]="1";
        }
        const bool qualifying=(entry_nm && entry_yield) || (exit_nm && exit_yield);
        CHECK(isg::ConnectivityMotorLogicFilter(no_group,false).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(no_group,true).connectivities.size()==1);
        CHECK(isg::ConnectivityMotorLogicFilter(with_group,false).connectivities.size()==size_t(qualifying));
        CHECK(isg::ConnectivityMotorLogicFilter(with_group,true).connectivities.size()==size_t(!qualifying));
        CHECK(isg::hasYieldRightNonmotorEndpoint(with_group.connectivities[0],with_group)==qualifying);
        CHECK(isg::isYieldRightLane(with_group.connectivities[0],with_group)==entry_yield);
        CHECK(isg::isYieldRightLane(with_group.connectivities[0].exit_lane_id,with_group)==exit_yield);
        // 连通声明为机动车时仍优先走机动，不被端部非机动属性覆盖。
        with_group.connectivities[0].motor_lane=isg::MotorLaneType::MotorLane;
        CHECK(isg::ConnectivityMotorLogicFilter(with_group,false).connectivities.empty());
    }
    auto missing=rightTurnRoutingInput(0,0);
    missing.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    missing.connectivities[0].exit_lane_id="missing";
    CHECK_FALSE(isg::isYieldRightLane(missing.connectivities[0].exit_lane_id,missing));
    CHECK(isg::ConnectivityMotorLogicFilter(missing,false).connectivities.empty());
}

TEST_CASE("left-turn yield-right routing uses the same right-side group rule",
          "[routing][left-yield]") {
    for(bool yield_entry:{true,false}) {
        auto with_group=rightTurnRoutingInput(1,0);
        auto no_group=rightTurnRoutingInput(0,0);
        for(auto* input:{&with_group,&no_group}) {
            input->connectivities[0].turn_type=isg::ConnTurnType::TurnLeft;
            input->lanes[yield_entry?0:1].attrs["CON_NUM"]="2";
        }
        CHECK(isg::hasYieldRightNonmotorEndpoint(with_group.connectivities[0],with_group));
        CHECK(isg::ConnectivityMotorLogicFilter(with_group,false).connectivities.size()==1);
        CHECK(isg::ConnectivityMotorLogicFilter(with_group,true).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(no_group,false).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(no_group,true).connectivities.size()==1);

        // 提右标记只落在机动车端时，不满足非机动车提右前提，即使右侧有组也走机动。
        auto motor_yield=with_group;
        motor_yield.lanes[yield_entry?1:0].attrs["CON_NUM"]="0";
        motor_yield.lanes[yield_entry?0:1].motor_lane=isg::MotorLaneType::MotorLane;
        CHECK_FALSE(isg::hasYieldRightNonmotorEndpoint(motor_yield.connectivities[0],motor_yield));
        CHECK(isg::ConnectivityMotorLogicFilter(motor_yield,false).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(motor_yield,true).connectivities.size()==1);
    }
}

TEST_CASE("straight yield-right routing requires right-side groups before island gates", "[routing][straight-yield]") {
    for(bool qualifying_entry:{true,false}) {
        auto input=rightTurnRoutingInput(0,0);
        input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
        input.lanes[qualifying_entry ? 0 : 1].attrs["CON_NUM"]="1";
        isg::SafetyIsland distant; distant.geometry.outer={{100,100},{105,100},{105,105},{100,105}};
        input.safety_islands.push_back(distant);
        CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(input,true).connectivities.size()==1);
        // 任一端机动车且右侧无组时仍按机动处理。
        auto mixed=input;mixed.lanes[qualifying_entry ? 1 : 0].motor_lane=isg::MotorLaneType::MotorLane;
        CHECK(isg::ConnectivityMotorLogicFilter(mixed,false).connectivities.empty());
        CHECK(isg::ConnectivityMotorLogicFilter(mixed,true).connectivities.size()==1);
        // CON_NUM为零不满足提右条件，普通直行继续按原有机非/安全岛门槛分流。
        input.lanes[qualifying_entry ? 0 : 1].attrs["CON_NUM"]="0";
        CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
        input.lanes[qualifying_entry ? 0 : 1].attrs.clear();
        CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
    }
    auto ordinary=rightTurnRoutingInput(0,0);
    ordinary.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    isg::SafetyIsland nearby; nearby.geometry.outer={{1,1},{2,1},{2,2},{1,2}};
    ordinary.safety_islands.push_back(nearby);
    CHECK(isg::ConnectivityMotorLogicFilter(ordinary,false).connectivities.empty());
    auto with_right_group=rightTurnRoutingInput(1,0);
    with_right_group.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    with_right_group.safety_islands.push_back(nearby);
    CHECK(isg::ConnectivityMotorLogicFilter(with_right_group,false).connectivities.size()==1);
    ordinary.safety_islands.clear();
    CHECK(isg::ConnectivityMotorLogicFilter(ordinary,false).connectivities.empty());
    // 右转两端均提右且没有右侧途经组时按机动。
    ordinary.connectivities[0].turn_type=isg::ConnTurnType::TurnRight;
    for(auto& lane:ordinary.lanes) lane.attrs["CON_NUM"]="1";
    CHECK(isg::ConnectivityMotorLogicFilter(ordinary,false).connectivities.empty());
}

TEST_CASE("216863072 yield-right routing includes straight 6/31 and left 13/19",
          "[routing][yield-right-perimeter]") {
    const auto input=isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216863072_100002096.json");
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    const auto motor=isg::ConnectivityMotorLogicFilter(input,true);
    std::set<std::string> ids;
    for(const auto& c:nonmotor.connectivities) ids.insert(c.id);
    CHECK((ids==std::set<std::string>{"6","13","14","19","23","27","28","31","37","40","43"}));
    CHECK(motor.connectivities.size()==32);
    for(const auto& c:motor.connectivities) CHECK(ids.count(c.id)==0);
    CHECK(motor.connectivities.size()+nonmotor.connectivities.size()==input.connectivities.size());
    // 非机动声明和共享端部车道属性原样保留，由新优先条件负责选择生成器。
    CHECK(input.findLane("43192027")->motor_lane==isg::MotorLaneType::MotorLane);
    CHECK(input.findLane("43191717")->motor_lane==isg::MotorLaneType::MotorLane);
    for(const auto* id:{"6","31","13","19"}) {
        const auto connection=std::find_if(input.connectivities.begin(),input.connectivities.end(),
            [&](const isg::Connectivity& c) {return c.id==id;});
        REQUIRE(connection!=input.connectivities.end());
        CHECK(isg::hasYieldRightNonmotorEndpoint(*connection,input));
        const auto traversal=isg::rightSideGroupTraversal(*connection,input);
        REQUIRE(traversal.valid);
        CHECK_FALSE(traversal.groups.empty());
        const auto found=std::find_if(nonmotor.connectivities.begin(),nonmotor.connectivities.end(),
            [&](const isg::Connectivity& c) {return c.id==id;});
        REQUIRE(found!=nonmotor.connectivities.end());
        CHECK(found->motor_lane==isg::MotorLaneType::NonMotorLane);
        if(id==std::string("6") || id==std::string("31"))
            CHECK(found->turn_type==isg::ConnTurnType::Straight);
        else CHECK(found->turn_type==isg::ConnTurnType::TurnLeft);

        auto without_intervening_groups=input;
        without_intervening_groups.lane_groups.erase(std::remove_if(
            without_intervening_groups.lane_groups.begin(),without_intervening_groups.lane_groups.end(),
            [&](const isg::LaneGroup& group) {
                return group.id!=connection->enterGroupId && group.id!=connection->exitGroupId;
            }),without_intervening_groups.lane_groups.end());
        const auto no_group_connection=std::find_if(without_intervening_groups.connectivities.begin(),
            without_intervening_groups.connectivities.end(),[&](const isg::Connectivity& c) {return c.id==id;});
        REQUIRE(no_group_connection!=without_intervening_groups.connectivities.end());
        CHECK(isg::rightSideGroupTraversal(*no_group_connection,without_intervening_groups).valid);
        CHECK(isg::rightSideGroupTraversal(*no_group_connection,without_intervening_groups).groups.empty());
        const auto no_group_nonmotor=isg::ConnectivityMotorLogicFilter(without_intervening_groups,false);
        CHECK(std::none_of(no_group_nonmotor.connectivities.begin(),no_group_nonmotor.connectivities.end(),
            [&](const isg::Connectivity& c) {return c.id==id;}));
        const auto no_group_motor=isg::ConnectivityMotorLogicFilter(without_intervening_groups,true);
        CHECK(std::any_of(no_group_motor.connectivities.begin(),no_group_motor.connectivities.end(),
            [&](const isg::Connectivity& c) {return c.id==id;}));
    }
}

TEST_CASE("yield-right straight falls back to motor when perimeter order cannot be located",
          "[routing][yield-right-perimeter]") {
    auto input=rightTurnRoutingInput(1,0);
    input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    input.lanes[0].attrs["CON_NUM"]="1";
    input.area.geometry.outer={{0,0},{1,0}};
    CHECK_FALSE(isg::rightSideGroupTraversal(input.connectivities[0],input).valid);
    CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
    CHECK(isg::ConnectivityMotorLogicFilter(input,true).connectivities.size()==1);
}

// 使用解析圆弧和独立线段距离检查形态；不能仅验证抽稀器自己的误差估计。
TEST_CASE("nonmotor point thinning adapts to curvature and removes short tails", "[thinning]") {
    const auto allow=[](const isg::Vec3d&,const isg::Vec3d&) {return true;};
    double previous_average=0;
    for(double radius:{1.0,3.0,10.0}) {
        isg::LineString2d dense;
        for(int i=0;i<=400;++i) {
            const double angle=isg::PI*0.5*i/400;
            dense.points.push_back({radius*std::cos(angle),radius*std::sin(angle),2.0+i/400.0});
        }
        const auto result=isg::nonmotor_detail::thinNonmotorPolyline(dense,0.2,0.01,{0,1},{-1,0},true,allow);
        REQUIRE(result.feasible); REQUIRE(result.geometry.points.size()<dense.points.size());
        CHECK(result.geometry.points.front()==dense.points.front());
        CHECK(result.geometry.points.back()==dense.points.back());
        // 半径越大曲率越小，允许的平均弦长应增大，不能退化成固定间隔重采样。
        const double average=radius*isg::PI*0.5/(result.geometry.points.size()-1);
        CHECK(average>previous_average); previous_average=average;
        for(size_t i=1;i<result.geometry.points.size();++i)
            CHECK((result.geometry.points[i].xy()-result.geometry.points[i-1].xy()).norm()>0.2);
        for(const auto& point:dense.points) {
            double distance=1e100;
            for(size_t i=1;i<result.geometry.points.size();++i)
                distance=std::min(distance,isg::pointToSegment(point.xy(),result.geometry.points[i-1],result.geometry.points[i]).first);
            CHECK(distance<=0.010001);
        }
    }
    isg::LineString2d tail; tail.points={{0,0,1},{0.2,0,2},{0.4,0,3},{0.6,0,4},{0.61,0,4.05}};
    const auto short_tail=isg::nonmotor_detail::thinNonmotorPolyline(tail,0.2,0.01,{1,0},{1,0},true,allow);
    REQUIRE(short_tail.feasible); REQUIRE(short_tail.geometry.points.size()<tail.points.size());
    CHECK(short_tail.geometry.points.front()==tail.points.front()); CHECK(short_tail.geometry.points.back()==tail.points.back());
    for(size_t i=1;i<short_tail.geometry.points.size();++i)
        CHECK((short_tail.geometry.points[i].xy()-short_tail.geometry.points[i-1].xy()).norm()>0.2);
    // 固定端点本身相距不足20cm且没有中间路径时，不能谎报满足点距要求。
    tail.points={{0,0},{0.15,0}};
    CHECK_FALSE(isg::nonmotor_detail::thinNonmotorPolyline(tail,0.2,0.01,{1,0},{1,0},true,allow).feasible);
}

TEST_CASE("nonmotor thinning respects candidate segment constraints", "[thinning]") {
    isg::LineString2d line; line.points={{0,0},{0.4,0},{0.4,0.4},{0.8,0.4}};
    // 关闭允许偏离的捷径后，原始折角仍可保留，且不能跨过障碍禁区抄近路。
    const auto axis_only=[](const isg::Vec3d& a,const isg::Vec3d& b) {
        return std::abs(a.x()-b.x())<1e-9 || std::abs(a.y()-b.y())<1e-9;
    };
    const auto result=isg::nonmotor_detail::thinNonmotorPolyline(line,0.2,0.1,{1,0},{1,0},false,axis_only);
    REQUIRE(result.feasible); CHECK(result.geometry.points==line.points);
}

TEST_CASE("right-side counting handles invalid ordering duplicate lanes and rigid transforms", "[routing]") {
    auto input=rightTurnRoutingInput(2,0);
    input.lanes[0].attrs["CON_NUM"]="1";
    auto left=makeLane("left",{-2,-10},{-2,0}); left.laneOrder=-1;
    input.lanes.push_back(left); input.lane_groups[0].lanes={"left","entry","left","entry"};
    auto exit_left=makeLane("exit-left",{10,2},{20,2}); exit_left.laneOrder=-1;
    input.lanes.push_back(exit_left); input.lane_groups[1].lanes={"exit-left","exit"};
    // 额外候选组重心在连线上方；重复南侧车道不能把它错误加权到右侧。
    auto a=makeLane("weighted-a",{8,-2},{8,-1}), b=makeLane("weighted-b",{8,3},{8,4});
    input.lanes.push_back(a); input.lanes.push_back(b);
    isg::LaneGroup weighted; weighted.id="weighted"; weighted.role=isg::GroupRole::Entry;
    weighted.lanes={a.id,a.id,a.id,a.id,a.id,a.id,b.id}; input.lane_groups.push_back(weighted);
    for (int order : {-1,0,1}) {
        auto ordered=input;
        for (auto& lane:ordered.lanes) lane.laneOrder=order;
        for (double angle:{0.0,0.7,2.4}) {
            auto changed=ordered; transformRoutingLanes(changed,angle,{230,-170});
            std::reverse(changed.lanes.begin(),changed.lanes.end());
            for(auto& g:changed.lane_groups) std::reverse(g.lanes.begin(),g.lanes.end());
            REQUIRE(isg::getRightmostLane("entry-group",changed));
            REQUIRE(isg::getRightmostLane("exit-group",changed));
            CHECK(isg::getRightmostLane("entry-group",changed)->id=="entry");
            CHECK(isg::getRightmostLane("exit-group",changed)->id=="exit");
            CHECK(isg::countRightSideGroups(changed.connectivities[0],isg::GroupRole::Entry,changed)==2);
            CHECK(isg::countRightSideGroups(changed.connectivities[0],isg::GroupRole::Exit,changed)==0);
            CHECK(isg::ConnectivityMotorLogicFilter(changed,false).connectivities.size()==1);
        }
    }
    // 非负有效且唯一最大的显式序号优先于几何回退。
    for(auto& lane:input.lanes) if(lane.id=="entry" || lane.id=="left")
        lane.laneOrder=lane.id=="left" ? 2 : 0;
    CHECK(isg::getRightmostLane("entry-group",input)->id=="left");
}

TEST_CASE("right-side counting excludes the baseline and handles missing references", "[routing]") {
    auto input=rightTurnRoutingInput(1,0);
    input.lanes[0].attrs["CON_NUM"]="1";
    auto on=makeLane("on-baseline",{4,-1},{4,0}); input.lanes.push_back(on);
    isg::LaneGroup g; g.id="on-group"; g.role=isg::GroupRole::Entry; g.lanes={on.id}; input.lane_groups.push_back(g);
    CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Entry,input)==1);
    // 有右侧途经组时走非机动，同一周边位置不另算途经组。
    CHECK_FALSE(isg::interveningRightTurnGroups(input.connectivities[0],input).empty());
    CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.size()==1);
    input.connectivities[0].enterGroupId="missing";
    CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Entry,input)==0);
    CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
    input=rightTurnRoutingInput(2,0);
    input.lanes[0].attrs["CON_NUM"]="1";
    input.lanes[1].geometry.points={{0,0},{10,0}};
    CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Entry,input)==0);
    CHECK(isg::ConnectivityMotorLogicFilter(input,false).connectivities.empty());
}

// U形凹口两侧的组位于进出端点弦的左侧，但沿真实周边必须经过，中心角排序也会漏组。
TEST_CASE("right-side traversal follows concave perimeter independently of chord and radial order",
          "[routing][right-perimeter]") {
    auto input=rightTurnRoutingInput(0,0);
    input.area.geometry.outer={{0,0},{12,0},{12,12},{8,12},{8,4},{4,4},{4,12},{0,12}};
    input.lanes[0].geometry.points={{10,14},{10,12}};
    input.lanes[1].geometry.points={{2,12},{2,14}};
    const auto add=[&](const std::string& id,isg::GroupRole role,const isg::Vec2d& point) {
        auto lane=makeLane(id,point,point+isg::Vec2d(0,1));
        if(role==isg::GroupRole::Entry) std::reverse(lane.geometry.points.begin(),lane.geometry.points.end());
        input.lanes.push_back(lane);
        isg::LaneGroup g; g.id=id; g.role=role; g.lanes={id,id}; input.lane_groups.push_back(g);
    };
    add("notch-right",isg::GroupRole::Exit,{8,8});
    add("notch-left",isg::GroupRole::Entry,{4,8});
    add("outside",isg::GroupRole::Entry,{6,0});
    const std::vector<isg::LaneGroupId> expected={"notch-right","notch-left"};
    for(double angle:{0.0,0.7,2.4}) for(bool reverse:{false,true}) for(int start:{0,3,7}) {
        auto changed=input; transformRoutingLanes(changed,angle,{10000,-25000});
        auto& ring=changed.area.geometry.outer;
        std::rotate(ring.begin(),ring.begin()+start,ring.end());
        if(reverse) std::reverse(ring.begin(),ring.end());
        ring.push_back(ring.front()); // 允许显式闭环和相邻重复顶点。
        ring.insert(ring.begin()+2,ring[1]);
        std::reverse(changed.lane_groups.begin(),changed.lane_groups.end());
        changed.lane_groups.push_back(changed.lane_groups.front());
        const auto traversal=isg::rightSideGroupTraversal(changed.connectivities[0],changed);
        REQUIRE(traversal.valid); CHECK(traversal.groups==expected);
        CHECK(isg::countRightSideGroups(changed.connectivities[0],isg::GroupRole::Entry,changed)==1);
        CHECK(isg::countRightSideGroups(changed.connectivities[0],isg::GroupRole::Exit,changed)==1);
        for(bool entry_yield:{false,true}) for(bool exit_yield:{false,true}) {
            changed.lanes[0].attrs["CON_NUM"]=entry_yield ? "1" : "0";
            changed.lanes[1].attrs["CON_NUM"]=exit_yield ? "1" : "0";
            CHECK(isg::ConnectivityMotorLogicFilter(changed,false).connectivities.size()==1);
            CHECK(isg::ConnectivityMotorLogicFilter(changed,true).connectivities.empty());
        }
        changed.connectivities[0].turn_type=isg::ConnTurnType::Straight;
        changed.lanes[0].attrs.clear(); changed.lanes[1].attrs.clear();
        CHECK_FALSE(isg::usesMotorStraightBackboneGap(changed.connectivities[0],changed));
    }
    // 缺少输入面时才使用角度回退；凹形有面数据不能走该回退。
    auto without_area=input; without_area.area.geometry.outer.clear();
    CHECK(isg::interveningRightTurnGroups(without_area.connectivities[0],without_area)!=expected);
    // 凹口中线到两侧等距，顺序不确定；不允许用无效的0计数选入外围直行补缝。
    add("ambiguous",isg::GroupRole::Entry,{6,8});
    CHECK_FALSE(isg::rightSideGroupTraversal(input.connectivities[0],input).valid);
    input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
    CHECK_FALSE(isg::usesMotorStraightBackboneGap(input.connectivities[0],input));
    input.area.geometry.outer={{0,0},{6,0},{12,0}};
    CHECK_FALSE(isg::rightSideGroupTraversal(input.connectivities[0],input).valid);
}

TEST_CASE("216784982 right-turn routing is invariant under translation and rotation", "[routing]") {
    const auto input=isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    std::set<std::string> expected;
    for(const auto& c:nonmotor.connectivities) expected.insert(c.id);
    // 六条直行及右侧有组的22/106走非机动，不再要求提右。
    CHECK((expected==std::set<std::string>{"9","22","36","39","50","59","74","106"}));
    for(const auto& c:input.connectivities) if(c.motor_lane==isg::MotorLaneType::NonMotorLane &&
        c.turn_type==isg::ConnTurnType::TurnRight) {
        INFO("right turn="<<c.id);
        const auto traversal=isg::rightSideGroupTraversal(c,input);
        CHECK(expected.count(c.id)==size_t(traversal.valid && !traversal.groups.empty()));
        if(c.id=="22" || c.id=="106") {
            const auto traversal=isg::rightSideGroupTraversal(c,input);
            REQUIRE(traversal.valid);
            CHECK(traversal.groups==(c.id=="22" ? std::vector<isg::LaneGroupId>{"43103036","43107602"} :
                std::vector<isg::LaneGroupId>{"415","429"}));
            CHECK(isg::countRightSideGroups(c,isg::GroupRole::Entry,input)==1);
            CHECK(isg::countRightSideGroups(c,isg::GroupRole::Exit,input)==1);
            for(bool yield:{false,true}) {
                auto changed=input;
                for(auto& lane:changed.lanes) lane.attrs.erase("CON_NUM");
                for(auto& lane:changed.lanes) if(lane.id==c.entry_lane_id && yield) lane.attrs["CON_NUM"]="1";
                changed.connectivities={c};
                CHECK(isg::ConnectivityMotorLogicFilter(changed,false).connectivities.size()==1);
                CHECK(isg::ConnectivityMotorLogicFilter(changed,true).connectivities.empty());
            }
        }
    }
    for(double angle:{0.0,0.7,2.4}) {
        auto changed=input;
        transformRoutingLanes(changed,angle,{100,-250});
        // 安全岛也随车道刚体移动，以保持直行门槛距离。
        const double cs=std::cos(angle),sn=std::sin(angle);
        for(auto& island:changed.safety_islands) for(auto& p:island.geometry.outer) {
            const double x=p.x(),y=p.y();p.x()=cs*x-sn*y+100;p.y()=sn*x+cs*y-250;
        }
        std::reverse(changed.lanes.begin(),changed.lanes.end());
        for(auto& group:changed.lane_groups) std::reverse(group.lanes.begin(),group.lanes.end());
        std::set<std::string> actual;
        for(const auto& c:isg::ConnectivityMotorLogicFilter(changed,false).connectivities) actual.insert(c.id);
        CHECK(actual==expected);
        CHECK(isg::ConnectivityMotorLogicFilter(changed,true).connectivities.size()+actual.size()==input.connectivities.size());
    }
}

TEST_CASE("nonmotor connectivity follows the counter-clockwise backbone") {
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry", isg::Vec2d(-10, 5), isg::Vec2d(-1, 5)));
    input.lanes.push_back(makeLane("exit", isg::Vec2d(11, 5), isg::Vec2d(20, 5)));
    isg::Connectivity connection;
    connection.id = "nm-1";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    input.connectivities.push_back(connection);

    isg::NonMotorBackbone backbone;
    backbone.closed = true;
    backbone.ring_geometry.points = {
        isg::Vec3d(0, 0, 0), isg::Vec3d(10, 0, 0), isg::Vec3d(10, 10, 0),
        isg::Vec3d(0, 10, 0), isg::Vec3d(0, 0, 0)};

    isg::NonMotorConnectivityGenerator generator;
    const std::vector<isg::ConnectivityCurve> curves = generator.generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    REQUIRE(curves.front().geometry.points.size() >= 5);
    CHECK(curves.front().geometry.points.front().xy().isApprox(isg::Vec2d(-1, 5)));
    CHECK(curves.front().geometry.points.back().xy().isApprox(isg::Vec2d(11, 5)));
    CHECK(curves.front().geometry.points.front().z() == Catch::Approx(2.0));
    CHECK(curves.front().geometry.points.back().z() == Catch::Approx(1.0));
}

TEST_CASE("nonmotor U-turn selects the shorter backbone direction") {
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry-u", isg::Vec2d(-10, 2), isg::Vec2d(-1, 2)));
    input.lanes.push_back(makeLane("exit-u", isg::Vec2d(11, 9), isg::Vec2d(20, 9)));
    isg::Connectivity connection;
    connection.id = "nm-u-short";
    connection.entry_lane_id = "entry-u";
    connection.exit_lane_id = "exit-u";
    connection.turn_type = isg::ConnTurnType::UTurnLeft;
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    input.connectivities.push_back(connection);

    isg::NonmotorConifg config;
    config.overlap_offset = 0.0;
    config.corner_radius = 0.0;
    isg::NonMotorBackbone backbone;
    backbone.closed = true;
    backbone.ring_geometry.points = {
        isg::Vec3d(0, 0), isg::Vec3d(10, 0), isg::Vec3d(10, 10),
        isg::Vec3d(0, 10), isg::Vec3d(0, 0)};

    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    const auto& path = curves.front().geometry;
    CHECK(hasPoint(path, isg::Vec2d(0, 10)));
    CHECK(hasPoint(path, isg::Vec2d(10, 10)));
    CHECK_FALSE(hasPoint(path, isg::Vec2d(10, 0)));
}

TEST_CASE("nonmotor attachment uses the nearest branch intersection when offsets are disabled") {
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry-branch", isg::Vec2d(20, 4), isg::Vec2d(16, 4)));
    input.lanes.push_back(makeLane("exit-ring", isg::Vec2d(5, 11), isg::Vec2d(5, 20)));
    isg::Connectivity connection;
    connection.id = "nm-branch-attachment";
    connection.entry_lane_id = "entry-branch";
    connection.exit_lane_id = "exit-ring";
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    input.connectivities.push_back(connection);

    isg::NonmotorConifg config;
    config.overlap_offset = 0.0;
    config.corner_radius = 0.0;
    isg::NonMotorBackbone backbone;
    backbone.closed = true;
    backbone.ring_nodes = {"n0", "n1", "n2", "n3"};
    backbone.ring_geometry.points = {
        isg::Vec3d(0, 0), isg::Vec3d(10, 0), isg::Vec3d(10, 10),
        isg::Vec3d(0, 10), isg::Vec3d(0, 0)};
    isg::NonMotorBackboneEdge branch;
    branch.id = "branch";
    branch.from = "n1";
    branch.to = "n4";
    branch.branch = true;
    branch.geometry.points = {isg::Vec3d(10, 0), isg::Vec3d(15, 5)};
    backbone.edges.push_back(branch);

    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    const auto& path = curves.front().geometry.points;
    REQUIRE(path.size() >= 4);
    CHECK(path.front().xy().isApprox(isg::Vec2d(16, 4)));
    CHECK(path[1].xy().isApprox(isg::Vec2d(14, 4)));
    CHECK(path[path.size() - 2].xy().isApprox(isg::Vec2d(5, 10)));
    CHECK(path.back().xy().isApprox(isg::Vec2d(5, 11)));
}

TEST_CASE("nonmotor attachment ignores backbone intersections behind the lane endpoint") {
    isg::IntersectionInput input;
    // The entry ray points +X and the exit ray points +X out of the junction.
    input.lanes.push_back(makeLane("entry-ray", isg::Vec2d(-20, 5), isg::Vec2d(-10, 5)));
    input.lanes.push_back(makeLane("exit-ray", isg::Vec2d(20, 5), isg::Vec2d(30, 5)));
    isg::Connectivity connection;
    connection.id = "nm-ray-direction";
    connection.entry_lane_id = "entry-ray";
    connection.exit_lane_id = "exit-ray";
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    input.connectivities.push_back(connection);

    isg::NonmotorConifg config;
    config.overlap_offset = 0.0;
    config.corner_radius = 0.0;
    isg::NonMotorBackbone backbone;
    backbone.closed = true;
    backbone.ring_nodes = {"n0", "n1", "n2", "n3"};
    backbone.ring_geometry.points = {
        isg::Vec3d(0, 0), isg::Vec3d(10, 0), isg::Vec3d(10, 10),
        isg::Vec3d(0, 10), isg::Vec3d(0, 0)};
    isg::NonMotorBackboneEdge behind_entry;
    behind_entry.from = "n0";
    behind_entry.to = "be";
    behind_entry.branch = true;
    behind_entry.geometry.points = {isg::Vec3d(0, 0), isg::Vec3d(-20, 5)};
    backbone.edges.push_back(behind_entry);
    isg::NonMotorBackboneEdge ahead_exit;
    ahead_exit.from = "n1";
    ahead_exit.to = "ae";
    ahead_exit.branch = true;
    ahead_exit.geometry.points = {isg::Vec3d(10, 0), isg::Vec3d(30, 5)};
    backbone.edges.push_back(ahead_exit);

    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    const auto& points = curves.front().geometry.points;
    REQUIRE(points.size() >= 4);
    CHECK(points[1].xy().isApprox(isg::Vec2d(0, 5)));
    CHECK(points[points.size() - 2].xy().isApprox(isg::Vec2d(10, 5)));
}

TEST_CASE("216863072 connectivity 43 uses both nearest branch intersections") {
    const std::string input_path = std::string(PROJECT_ROOT_DIR) +
                                    "/datas/216863072_100002096.json";
    const isg::IntersectionInput input = isg::IntersectionIO::loadFromFile(input_path);
    const isg::IntersectionInput nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug");
    isg::NonMotorBackbone backbone = extractor.run(input);
    // 关闭偏移和圆角验证原始挂接来源；圆角会截去原始公共点，不再用点下标验证挂接来源。
    isg::NonmotorConifg config;
    config.overlap_offset = 0.0;
    config.corner_radius = 0.0;
    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(nonmotor, {}, backbone);
    const auto connection = std::find_if(
        input.connectivities.begin(), input.connectivities.end(),
        [](const isg::Connectivity& item) { return item.id == "43"; });
    const auto curve = std::find_if(
        curves.begin(), curves.end(),
        [](const isg::ConnectivityCurve& item) { return item.id == "43"; });
    REQUIRE(connection != input.connectivities.end());
    REQUIRE(curve != curves.end());
    REQUIRE(curve->geometry.points.size() >= 4);
    const isg::Vec2d entry = input.entryPtDir(connection->entry_lane_id).first;
    const isg::Vec2d entry_direction = input.entryPtDir(connection->entry_lane_id).second;
    const isg::Vec2d exit = input.exitPtDir(connection->exit_lane_id).first;
    const isg::Vec2d exit_direction = input.exitPtDir(connection->exit_lane_id).second;
    CHECK((curve->geometry.points.front().xy() - entry).norm() < 1e-6);
    CHECK((curve->geometry.points[1].xy() - isg::Vec2d(31.3557180103, -17.1196837422)).norm() < 1e-5);
    CHECK((curve->geometry.points[curve->geometry.points.size() - 2].xy() -
           isg::Vec2d(-18.8567008966, -32.6911107410)).norm() < 1e-4);
    CHECK((curve->geometry.points.back().xy() - exit).norm() < 1e-6);
    CHECK(std::abs(isg::cross2d(curve->geometry.points[1].xy() - curve->geometry.points.front().xy(),
                                entry_direction)) < 1e-5);
    CHECK(std::abs(isg::cross2d(curve->geometry.points.back().xy() -
                                curve->geometry.points[curve->geometry.points.size() - 2].xy(),
                                exit_direction)) < 1e-5);
    CHECK((curve->geometry.points[1].xy() - curve->geometry.points.front().xy()).dot(entry_direction) > 0.0);
    CHECK((curve->geometry.points.back().xy() -
           curve->geometry.points[curve->geometry.points.size() - 2].xy()).dot(exit_direction) > 0.0);
}

TEST_CASE("nonmotor connectivity reports obstacle and fence violations") {
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry", isg::Vec2d(-10, 5), isg::Vec2d(-1, 5)));
    input.lanes.push_back(makeLane("exit", isg::Vec2d(11, 5), isg::Vec2d(20, 5)));
    isg::Connectivity connection;
    connection.id = "nm-2";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    input.connectivities.push_back(connection);
    isg::Obstacle obstacle;
    obstacle.geometry.outer = {isg::Vec3d(4, -1), isg::Vec3d(6, -1), isg::Vec3d(6, 1), isg::Vec3d(4, 1)};
    input.obstacles.push_back(obstacle);
    input.area.geometry.outer = {isg::Vec3d(-2, -2), isg::Vec3d(12, -2), isg::Vec3d(12, 12), isg::Vec3d(-2, 12)};

    isg::NonMotorBackbone backbone;
    backbone.ring_geometry.points = {
        isg::Vec3d(0, 0), isg::Vec3d(10, 0), isg::Vec3d(10, 10),
        isg::Vec3d(0, 10), isg::Vec3d(0, 0)};
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    CHECK(curves.front().status == isg::CurveStatus::WarnA2);
    CHECK(curves.front().violation.type == isg::ViolationInfo::InfeasibilityType::ForcedCross);
}

TEST_CASE("nonmotor connectivity preserves an explicitly fixed shape") {
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry", isg::Vec2d(-10, 5), isg::Vec2d(-1, 5)));
    input.lanes.push_back(makeLane("exit", isg::Vec2d(11, 5), isg::Vec2d(20, 5)));
    isg::Connectivity connection;
    connection.id = "nm-fixed";
    connection.entry_lane_id = "entry";
    connection.exit_lane_id = "exit";
    connection.motor_lane = isg::MotorLaneType::NonMotorLane;
    connection.fixed_shape = true;
    connection.geometry.points = {isg::Vec3d(-1, 5, 7), isg::Vec3d(11, 5, 8)};
    input.connectivities.push_back(connection);

    isg::NonMotorBackbone backbone;
    backbone.ring_geometry.points = {isg::Vec3d(0, 0), isg::Vec3d(10, 0),
                                     isg::Vec3d(10, 10), isg::Vec3d(0, 10), isg::Vec3d(0, 0)};
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    REQUIRE(curves.front().geometry.points.size() == 2);
    CHECK(curves.front().geometry.points[0] == connection.geometry.points[0]);
    CHECK(curves.front().geometry.points[1] == connection.geometry.points[1]);
}

namespace {
// 独立按共线投影交集验收实际输出，覆盖短段落在长段任意位置的部分重叠。
double sharedLength(const isg::LineString2d& a, const isg::LineString2d& b) {
    double sum = 0;
    for (size_t i=1;i<a.points.size();++i) for (size_t j=1;j<b.points.size();++j) {
        const auto p=a.points[i-1].xy(), q=a.points[i].xy(), r=b.points[j-1].xy(), s=b.points[j].xy();
        const isg::Vec2d d=q-p; const double length=d.norm(); if (length<1e-7 || (s-r).norm()<1e-7) continue;
        const isg::Vec2d t=d/length;
        if (std::abs(isg::cross2d(t,(s-r).normalized()))>1e-7 || std::abs(isg::cross2d(t,r-p))>1e-7 || std::abs(isg::cross2d(t,s-p))>1e-7) continue;
        const double x=(r-p).dot(t), y=(s-p).dot(t);
        sum+=std::max(0.0,std::min(length,std::max(x,y))-std::max(0.0,std::min(x,y)));
    } return sum;
}
isg::LineString2d effectiveBody(const isg::ConnectivityCurve& curve) {
    isg::LineString2d body=curve.geometry;
    if (!curve.fixed_shape && body.points.size()>=4) { body.points.erase(body.points.begin()); body.points.pop_back(); }
    return body;
}
isg::NonMotorBackbone layoutRing() {
    isg::NonMotorBackbone b; b.closed=true; b.ring_nodes={"n0","n1","n2","n3"};
    b.ring_geometry.points={isg::Vec3d(0,0),isg::Vec3d(20,0),isg::Vec3d(20,20),isg::Vec3d(0,20),isg::Vec3d(0,0)}; return b;
}
void addBottomConnection(isg::IntersectionInput& input,const std::string& id,double start,double end) {
    const auto en="entry-"+id, ex="exit-"+id;
    input.lanes.push_back(makeLane(en,{start,-10},{start,-1}));
    input.lanes.push_back(makeLane(ex,{end,-1},{end,-10}));
    isg::Connectivity c; c.id=id; c.entry_lane_id=en; c.exit_lane_id=ex; c.motor_lane=isg::MotorLaneType::NonMotorLane;
    if (start>end) c.turn_type=isg::ConnTurnType::UTurnLeft; input.connectivities.push_back(c);
}

// 在固定X剖面插值实际输出，不依赖轨位分配实现或采样点下标。
double ordinateAtX(const isg::LineString2d& line, double x) {
    for (size_t i = 1; i < line.points.size(); ++i) {
        const auto a = line.points[i-1].xy(), b = line.points[i].xy();
        if (std::abs(b.x()-a.x()) < 1e-9 || x < std::min(a.x(), b.x())-1e-9 || x > std::max(a.x(), b.x())+1e-9) continue;
        return a.y()+(b.y()-a.y())*((x-a.x())/(b.x()-a.x()));
    }
    return std::numeric_limits<double>::quiet_NaN();
}
}

// 单条普通非机动使用者也必须避开已保留的机动直行来源，且不能改变来源或固定形态。
TEST_CASE("a sole nonmotor backbone consumer avoids the reserved motor straight without moving its source",
          "[straight-gap][routing][priority]") {
    using namespace isg;
    IntersectionInput input; addBottomConnection(input,"consumer",4,16);
    auto backbone=layoutRing();
    ConnectivityCurve source;source.id="source";source.geometry.points={{0,0,2},{20,0,3}};
    source.motor_lane=MotorLaneType::NonMotorLane;
    backbone.straight_gap_sources.push_back(source);
    const auto curves=NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==1);CHECK(curves[0].status==CurveStatus::OK);
    CHECK(sharedLength(curves[0].geometry,source.geometry)<1e-6);
    CHECK(std::abs(ordinateAtX(curves[0].geometry,10))>0.1);
    CHECK(backbone.straight_gap_sources[0].geometry.points==source.geometry.points);
    CHECK(curves[0].geometry.points.front()==input.lanes[0].geometry.points.back());
    CHECK(curves[0].geometry.points.back()==input.lanes[1].geometry.points.front());
    const auto repeated=NonMotorConnectivityGenerator().generate(input,{source},backbone);
    REQUIRE(repeated.size()==1);CHECK(repeated[0].geometry.points==curves[0].geometry.points);
    auto fixed=input;fixed.connectivities[0].fixed_shape=true;fixed.connectivities[0].geometry=curves[0].geometry;
    const auto kept=NonMotorConnectivityGenerator().generate(fixed,{},backbone);
    REQUIRE(kept.size()==1);CHECK(kept[0].status==CurveStatus::OK);
    CHECK(kept[0].geometry.points==fixed.connectivities[0].geometry.points);
    fixed.connectivities[0].geometry.points={{4,-1,2},{4,0,2},{16,0,3},{16,-1,3}};
    const auto blocked=NonMotorConnectivityGenerator().generate(fixed,{},backbone);
    REQUIRE(blocked.size()==1);CHECK(blocked[0].status==CurveStatus::Infeasible);
    CHECK(blocked[0].geometry.points==fixed.connectivities[0].geometry.points);
    CHECK(blocked[0].violation.reason.find("motor overlap conflict: source")!=std::string::npos);
}

// 长直共享骨干中部必须保持左右居中，不能被首尾切向整段拉向路口内侧。
TEST_CASE("nonmotor shared straight backbone stays balanced after smoothing") {
    isg::IntersectionInput input;
    for (const auto& id : {"a", "b", "c"}) addBottomConnection(input, id, 4, 16);
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 3);
    std::vector<double> offsets;
    for (const auto& curve : curves) {
        const double y = ordinateAtX(curve.geometry, 10);
        REQUIRE(std::isfinite(y)); offsets.push_back(y);
        CHECK(curve.status == isg::CurveStatus::OK);
    }
    std::sort(offsets.begin(), offsets.end());
    for (size_t i = 0; i < offsets.size(); ++i)
        CHECK(offsets[i] == Catch::Approx((static_cast<double>(i)-1)*0.3).margin(1e-6));
}

// 连通分量有3条路径，但两个局部共享区间各只有2条；两处都应使用±0.15米，而非全局序号。
TEST_CASE("nonmotor partial occupancy is centered independently on each shared interval") {
    isg::IntersectionInput input;
    addBottomConnection(input, "a", 2, 10);
    addBottomConnection(input, "b", 6, 14);
    addBottomConnection(input, "c", 12, 18);
    auto backbone = layoutRing();
    isg::NonmotorConifg config; config.corner_radius = 0;
    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
    REQUIRE(curves.size() == 3);
    CHECK(ordinateAtX(curves[0].geometry, 8) == Catch::Approx(-0.15));
    CHECK(ordinateAtX(curves[1].geometry, 8) == Catch::Approx(0.15));
    CHECK(ordinateAtX(curves[1].geometry, 13) == Catch::Approx(-0.15));
    CHECK(ordinateAtX(curves[2].geometry, 13) == Catch::Approx(0.15));
    for (size_t i = 0; i < curves.size(); ++i) for (size_t j = i+1; j < curves.size(); ++j)
        CHECK(sharedLength(effectiveBody(curves[i]), effectiveBody(curves[j])) < 1e-6);
}

// 下侧/上侧路口边及相反行驶方向均按进出车道组所在侧安排掉头；单独掉头同样可向外偏移。
TEST_CASE("nonmotor Uturn tracks prefer the lane group side independently of direction") {
    for (bool rotate : {false, true}) for (double radius : {0.0, 2.0}) {
        isg::IntersectionInput input;
        addBottomConnection(input, "a", 4, 16);
        addBottomConnection(input, "z", 16, 4);
        if (rotate) for (auto& lane : input.lanes) for (auto& point : lane.geometry.points)
            point = isg::Vec3d(20-point.x(), 20-point.y(), point.z());
        auto backbone = layoutRing();
        isg::NonmotorConifg config; config.corner_radius = radius;
        const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
        REQUIRE(curves.size() == 2);
        const double ordinary = ordinateAtX(curves[0].geometry, 10);
        const double uturn = ordinateAtX(curves[1].geometry, 10);
        CHECK((rotate ? uturn-20 : -uturn) > 0);
        CHECK((rotate ? ordinary-20 : -ordinary) < 0);
        for (const auto& curve : curves) CHECK(curve.status == isg::CurveStatus::OK);
        std::reverse(input.connectivities.begin(), input.connectivities.end());
        const auto reversed = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
        for (size_t i = 0; i < curves.size(); ++i)
            CHECK(curves[i].geometry.points == reversed[1-i].geometry.points);
    }
    isg::IntersectionInput input; addBottomConnection(input, "u", 16, 4);
    auto backbone = layoutRing();
    isg::NonmotorConifg config; config.corner_radius = 0;
    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    CHECK(ordinateAtX(curves[0].geometry, 10) < 0);
}

// 外侧被障碍完全阻断时可选择内侧可行轨位，不能为满足均衡或掉头偏好穿越障碍。
TEST_CASE("nonmotor distribution preferences yield to obstacle avoidance") {
    isg::IntersectionInput input;
    addBottomConnection(input, "a", 4, 16); addBottomConnection(input, "z", 16, 4);
    isg::Obstacle obstacle; obstacle.id = "outside-block";
    obstacle.geometry.outer = {isg::Vec3d(8,-5), isg::Vec3d(12,-5), isg::Vec3d(12,0), isg::Vec3d(8,0)};
    input.obstacles.push_back(obstacle);
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 2);
    for (const auto& curve : curves) {
        CHECK(curve.status == isg::CurveStatus::OK);
        CHECK(ordinateAtX(curve.geometry, 10) > 0);
    }
    CHECK(sharedLength(effectiveBody(curves[0]), effectiveBody(curves[1])) < 1e-6);
}

TEST_CASE("nonmotor layout separates three identical two-anchor backbone paths") {
    isg::IntersectionInput input; for (const auto& id:{"a","b","c"}) addBottomConnection(input,id,4,16);
    auto backbone=layoutRing(); const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==3);
    for (const auto& c:curves) { const auto& p=c.geometry.points; REQUIRE(p.size()>6);
        CHECK(p.front().xy().isApprox(isg::Vec2d(4,-1))); CHECK(p.back().xy().isApprox(isg::Vec2d(16,-1)));
        const auto first=(p[1].xy()-p[0].xy()).normalized(),last=(p.back().xy()-p[p.size()-2].xy()).normalized();
        // 最终抽稀弦只近似解析切向；解析G1由圆角控制点专项验证。
        CHECK(first.dot(isg::Vec2d(0,1))>0.0); CHECK(last.dot(isg::Vec2d(0,-1))>0.0);
    }
    for (size_t i=0;i<curves.size();++i) for (size_t j=i+1;j<curves.size();++j) CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j]))<1e-6);
}

// 两条共享路径的轨位为±0.15米：骨干首尾交点与中间点采用相同偏移，仅车道端点固定。
TEST_CASE("nonmotor layout offsets attachment anchors together with the entire backbone") {
    isg::IntersectionInput input;
    addBottomConnection(input, "a", 4, 16);
    addBottomConnection(input, "b", 4, 16);
    auto backbone = layoutRing();
    for (double radius : {0.0, 2.0}) {
        isg::NonmotorConifg config; config.corner_radius = radius;
        const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
        REQUIRE(curves.size() == 2);
        for (size_t i = 0; i < curves.size(); ++i) {
            INFO("corner_radius=" << radius << " path=" << curves[i].id);
            const double offset = i == 0 ? -0.15 : 0.15;
            const auto& geometry = curves[i].geometry;
            CHECK(geometry.points.front() == isg::Vec3d(4, -1, 2));
            CHECK(geometry.points.back() == isg::Vec3d(16, -1, 1));
            if (radius == 0) {
                CHECK(hasPoint(geometry, isg::Vec2d(4, offset)));
                CHECK(hasPoint(geometry, isg::Vec2d(16, offset)));
            } else {
                // 进出公共点按统一圆角截去；骨干中部仍保持原定偏移量。
                CHECK(ordinateAtX(geometry, 10) == Catch::Approx(offset));
            }
            CHECK_FALSE(hasPoint(geometry, isg::Vec2d(4, 0)));
            CHECK_FALSE(hasPoint(geometry, isg::Vec2d(16, 0)));
            CHECK(curves[i].status == isg::CurveStatus::OK);
            if (radius == 0)
                for (const auto& point : effectiveBody(curves[i]).points)
                    CHECK(point.y() == Catch::Approx(offset));
        }
        CHECK(sharedLength(effectiveBody(curves[0]), effectiveBody(curves[1])) < 1e-6);
    }
}

// 斜向车道连接偏移后的骨干交点，首尾坐标与高程固定，抽稀后保留车道切向及直段轨位。
TEST_CASE("nonmotor layout connects shifted anchors to fixed oblique lane endpoints") {
    isg::IntersectionInput input;
    for (const auto& id : {"a", "b"}) addBottomConnection(input, id, 4, 16);
    for (size_t i = 0; i < 2; ++i) {
        input.lanes[2*i].geometry.points = {isg::Vec3d(1,-14,1), isg::Vec3d(4,-5,2)};
        input.lanes[2*i+1].geometry.points = {isg::Vec3d(16,-5,1), isg::Vec3d(19,-14,2)};
    }
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 2);
    for (size_t i = 0; i < curves.size(); ++i) {
        INFO(curves[i].id);
        const auto& points = curves[i].geometry.points;
        REQUIRE(points.size() > 2);
        const double offset = i == 0 ? -0.15 : 0.15;
        CHECK(points.front() == isg::Vec3d(4,-5,2));
        CHECK(points.back() == isg::Vec3d(16,-5,1));
        CHECK(ordinateAtX(curves[i].geometry, 10) == Catch::Approx(offset));
        const auto incoming = input.entryPtDir(curves[i].entry_lane_id).second.normalized();
        const auto outgoing = input.exitPtDir(curves[i].exit_lane_id).second.normalized();
        CHECK((points[1].xy()-points.front().xy()).normalized().dot(incoming) > std::cos(2*isg::DEG2RAD));
        CHECK((points.back().xy()-points[points.size()-2].xy()).normalized().dot(outgoing) > std::cos(2*isg::DEG2RAD));
        // 最终输出使用曲率抽稀，内部圆角仍按0.2米弧长采样；输出相邻点须严格超过20cm。
        for (size_t j = 1; j < points.size(); ++j)
            CHECK((points[j].xy()-points[j-1].xy()).norm() > 0.2);
        CHECK(curves[i].status == isg::CurveStatus::OK);
    }
    // 车道共用端点的直线连接允许重用，有效骨干与转角仍不能正长度重叠。
    CHECK(sharedLength(effectiveBody(curves[0]), effectiveBody(curves[1])) < 1e-6);
}

// 单条路径自交仍禁止；与非机动不同曲线之间允许同簇交叉的规则区分。
TEST_CASE("nonmotor layout reports self intersection without altering fixed geometry") {
    isg::IntersectionInput input;
    addBottomConnection(input, "self", 4, 16);
    auto& connection = input.connectivities.front();
    connection.fixed_shape = true;
    connection.geometry.points = {isg::Vec3d(-2,-2), isg::Vec3d(2,2),
                                  isg::Vec3d(-2,2), isg::Vec3d(2,-2)};
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 1);
    CHECK(curves[0].geometry.points == connection.geometry.points);
    CHECK(curves[0].status == isg::CurveStatus::Infeasible);
    CHECK(curves[0].violation.reason.find("non-motor path self-intersection") != std::string::npos);
}

TEST_CASE("nonmotor layout separates partial and reverse occupancy deterministically") {
    isg::IntersectionInput input; addBottomConnection(input,"a",2,14); addBottomConnection(input,"b",4,18); addBottomConnection(input,"u",17,3);
    auto backbone=layoutRing(); const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==3);
    for (size_t i=0;i<curves.size();++i) for (size_t j=i+1;j<curves.size();++j) CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j]))<1e-6);
    std::reverse(input.connectivities.begin(),input.connectivities.end());
    const auto reverse=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (size_t i=0;i<curves.size();++i) { const auto& a=curves[i].geometry.points; const auto& b=reverse[curves.size()-1-i].geometry.points;
        REQUIRE(a.size()==b.size()); for (size_t j=0;j<a.size();++j) REQUIRE((a[j]-b[j]).norm()<1e-10); }
}

TEST_CASE("nonmotor layout reserves immutable geometry and reports immutable overlap") {
    isg::IntersectionInput input; addBottomConnection(input,"fixed",2,18); addBottomConnection(input,"movable",4,16);
    input.connectivities[0].fixed_shape=true; input.connectivities[0].geometry.points={isg::Vec3d(6,0,7),isg::Vec3d(14,0,9)};
    auto backbone=layoutRing(); auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==2); CHECK(curves[0].geometry.points==input.connectivities[0].geometry.points);
    CHECK(sharedLength(effectiveBody(curves[0]),effectiveBody(curves[1]))<1e-6);
    input.connectivities[1].fixed_shape=true; input.connectivities[1].geometry.points={isg::Vec3d(10,0),isg::Vec3d(18,0)};
    curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (const auto& c:curves) { CHECK(c.status==isg::CurveStatus::Infeasible); CHECK(c.violation.reason.find("effective backbone overlap")!=std::string::npos); }
}

TEST_CASE("nonmotor layout audits residual overlap when offsets are disabled") {
    isg::IntersectionInput input; addBottomConnection(input,"a",2,18); addBottomConnection(input,"b",4,16);
    isg::NonmotorConifg config; config.overlap_offset=0; config.corner_radius=0; auto backbone=layoutRing();
    const auto curves=isg::NonMotorConnectivityGenerator(config).generate(input,{},backbone);
    for (const auto& c:curves) { CHECK(c.status==isg::CurveStatus::Infeasible); CHECK(c.violation.reason.find("effective backbone overlap")!=std::string::npos); }
}

TEST_CASE("216863072 all effective nonmotor backbone segments are separated") {
    const auto input=isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216863072_100002096.json");
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug"); auto backbone=extractor.run(input);
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    const auto route_failures=isg::findNonMotorBackboneRouteFailures(nonmotor,backbone);
    for(const auto* id:{"6","31","13","19"})
        CHECK(std::none_of(route_failures.begin(),route_failures.end(),[&](const auto& failure) {
            return failure.connectivity_id==id;
        }));
    const auto started=std::chrono::steady_clock::now();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-started).count();
    std::cout << "Layout generation: " << elapsed << " ms\n";
    CHECK(elapsed<15000);
    for (const auto& c:curves) std::cout << "Layout status " << c.id << " " << static_cast<int>(c.status) << " " << c.violation.reason << "\n";
    // 6/31直行与13/19左转均有提右非机动车端点及右侧途经组，非机动集合由9条扩展为11条。
    REQUIRE(curves.size()==11);
    for (const auto& curve : curves) {
        INFO("fixed lane endpoints: " << curve.id);
        const auto* entry_lane = nonmotor.findLane(curve.entry_lane_id);
        const auto* exit_lane = nonmotor.findLane(curve.exit_lane_id);
        REQUIRE(entry_lane != nullptr);
        REQUIRE(exit_lane != nullptr);
        CHECK(curve.geometry.points.front() == entry_lane->geometry.points.back());
        CHECK(curve.geometry.points.back() == exit_lane->geometry.points.front());
        CHECK(curve.violation.reason.find("self-intersection") == std::string::npos);
        CHECK(curve.violation.reason.find("intersects") == std::string::npos);
    }
    for (size_t i=0;i<curves.size();++i) for (size_t j=i+1;j<curves.size();++j) {
        INFO(curves[i].id << "/" << curves[j].id); CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j]))<1e-6);
    }

    // 退出43191714的两条曲线在cw_100000309_spine末端必须单调离开偏移骨干，
    // 不能在轨位事件短段处先向骨干回退再转向车道。
    const isg::Vec2d branch_origin(-16.9197850411, -25.9174886856);
    const isg::Vec2d branch_tangent =
        (isg::Vec2d(-19.8204175878, -36.0612574968)-branch_origin).normalized();
    for (const auto* id : {"13", "43"}) {
        const auto curve = std::find_if(curves.begin(), curves.end(), [&](const auto& item) { return item.id == id; });
        REQUIRE(curve != curves.end());
        size_t last_parallel = 0;
        for (size_t i=1; i<curve->geometry.points.size(); ++i) {
            const auto d = curve->geometry.points[i].xy()-curve->geometry.points[i-1].xy();
            if (d.norm()>0.05 && d.normalized().dot(branch_tangent)>1.0-1e-3) last_parallel=i;
        }
        REQUIRE(last_parallel>0);
        const auto signed_distance = [&](const isg::Vec3d& point) {
            return isg::cross2d(branch_tangent, point.xy()-branch_origin);
        };
        double previous=signed_distance(curve->geometry.points[last_parallel]);
        for (size_t i=last_parallel+1; i<curve->geometry.points.size(); ++i) {
            const double distance=signed_distance(curve->geometry.points[i]);
            CHECK(distance>=previous-1e-6);
            previous=distance;
        }

        // 反鼓肚修正不能以删除有效骨干为代价：两条43191714挂接都必须
        // 经过cw_100000309_spine及其上游si_100000506_spine_2的截取范围。
        const auto projection_range = [&](const isg::Vec2d& a, const isg::Vec2d& b) {
            double min_station=std::numeric_limits<double>::infinity(), max_station=-std::numeric_limits<double>::infinity();
            double nearest=std::numeric_limits<double>::infinity();
            const auto direction=b-a; const double length2=direction.squaredNorm();
            for (const auto& point : curve->geometry.points) {
                const double station=(point.xy()-a).dot(direction)/length2;
                const auto projected=a+direction*station;
                nearest=std::min(nearest,(point.xy()-projected).norm());
                if ((point.xy()-projected).norm()<0.5) {
                    min_station=std::min(min_station,station); max_station=std::max(max_station,station);
                }
            }
            return std::array<double,3>{{min_station,max_station,nearest}};
        };
        const auto cw309=projection_range(isg::Vec2d(-16.9197850411,-25.9174886856),
            isg::Vec2d(-19.8204175878,-36.0612574968));
        const auto si506=projection_range(isg::Vec2d(-16.8592182048,-17.3944587992),
            isg::Vec2d(-16.9197850411,-25.9174886856));
        CHECK(cw309[2] < 0.5);
        CHECK(cw309[0] < 0.0);
        CHECK(cw309[1] > 0.5);
        CHECK(si506[2] < 0.5);
        CHECK(si506[0] < 0.3);
        CHECK(si506[1] > 0.9);
    }

    // si_100000458_spine_1/cw_100000304_spine附近的真实折点必须由圆角连续
    // 通过；短站距不能留下单个大于30度的采样折角。
    for (const auto* id : {"14", "19", "28"}) {
        const auto curve = std::find_if(curves.begin(), curves.end(), [&](const auto& item) { return item.id == id; });
        REQUIRE(curve != curves.end());
        double maximum_turn=0;
        for (size_t i=1; i+1<curve->geometry.points.size(); ++i) {
            const auto a=curve->geometry.points[i].xy()-curve->geometry.points[i-1].xy();
            const auto b=curve->geometry.points[i+1].xy()-curve->geometry.points[i].xy();
            if (a.norm()<0.05 || b.norm()<0.05) continue;
            maximum_turn=std::max(maximum_turn, std::acos(std::max(-1.0,std::min(1.0,a.normalized().dot(b.normalized()))))*180.0/isg::PI);
        }
        CHECK(maximum_turn<30.0);
    }
}

TEST_CASE("216863736 left turns recover the missing backbone ring") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216863736_100000844.json");
    const auto nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug");
    auto backbone = extractor.run(input);
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    CHECK(curves.size() == 8);
    CHECK(backbone.closed);
    REQUIRE(backbone.ring_geometry.points.size() >= 4);
    REQUIRE(backbone.ring_nodes.size() + 1 == backbone.ring_geometry.points.size());
    double ring_area_twice = 0.0;
    for (size_t i = 1; i < backbone.ring_geometry.points.size(); ++i)
        ring_area_twice += isg::cross2d(backbone.ring_geometry.points[i - 1].xy(),
                                        backbone.ring_geometry.points[i].xy());
    CHECK(ring_area_twice > 0.0);
    CHECK(backbone.ring_edges.size() == backbone.edges.size());
    CHECK(backbone.branch_edges.empty());
    for (const auto& edge : backbone.edges) {
        CHECK(edge.ring);
        CHECK_FALSE(edge.branch);
    }
    const auto distanceToSegment = [](const isg::Vec2d& point,
                                      const isg::Vec2d& a, const isg::Vec2d& b) {
        return isg::pointToSegment(point, a, b).first;
    };
    for (const auto* id : {"14", "18", "35", "52"}) {
        const auto curve = std::find_if(curves.begin(), curves.end(),
            [&](const isg::ConnectivityCurve& item) { return item.id == id; });
        REQUIRE(curve != curves.end());
        CHECK(curve->status == isg::CurveStatus::OK);
        REQUIRE(curve->geometry.points.size() > 100);
        size_t covered_edges = 0;
        for (size_t i = 1; i < backbone.ring_geometry.points.size(); ++i) {
            const auto a = backbone.ring_geometry.points[i - 1].xy();
            const auto b = backbone.ring_geometry.points[i].xy();
            const bool covered = std::any_of(curve->geometry.points.begin(),
                                             curve->geometry.points.end(),
                [&](const isg::Vec3d& point) {
                    return distanceToSegment(point, a, b) < 0.8;
                });
            if (covered) ++covered_edges;
        }
        CHECK(covered_edges >= 4);
    }
}

TEST_CASE("216784982 declared nonmotor geometry remains covered independently of routing") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216784982_110004764.json");
    const auto nonmotor = declaredNonmotorInput(input);
    REQUIRE(nonmotor.connectivities.size() == 13);
    CHECK(std::all_of(nonmotor.connectivities.begin(), nonmotor.connectivities.end(),
        [](const isg::Connectivity& connection) {
            return connection.motor_lane == isg::MotorLaneType::NonMotorLane;
        }));
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug");
    auto backbone = extractor.run(input);
    REQUIRE(backbone.closed);
    REQUIRE(backbone.ring_geometry.points.size() >= 4);
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    REQUIRE(curves.size() == nonmotor.connectivities.size());
    CHECK(std::all_of(curves.begin(), curves.end(), [](const isg::ConnectivityCurve& curve) {
        return curve.motor_logic == isg::MotorLogicType::NonMotorLogic &&
               curve.geometry.points.size() >= 2;
    }));
}

TEST_CASE("nonmotor layout preserves multi-segment branches without detouring to the ring") {
    auto backbone=layoutRing();
    isg::NonMotorBackboneEdge branch;
    branch.id="multi-branch"; branch.from="n0"; branch.to="tip"; branch.branch=true;
    branch.geometry.points={isg::Vec3d(0,0),isg::Vec3d(-5,0),isg::Vec3d(-10,0)};
    backbone.edges.push_back(branch);
    isg::IntersectionInput input;
    for (const auto& id:{"a","b","c"}) addBottomConnection(input,id,-8,-2);
    const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==3);
    for (const auto& c:curves) {
        REQUIRE(c.geometry.points.size()>4);
        CHECK(c.geometry.points.front().xy().isApprox(isg::Vec2d(-8,-1)));
        CHECK(c.geometry.points.back().xy().isApprox(isg::Vec2d(-2,-1)));
        for (const auto& p:effectiveBody(c).points) CHECK(p.x() < -1.9);
    }
    for (size_t i=0;i<curves.size();++i) for (size_t j=i+1;j<curves.size();++j)
        CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j]))<1e-6);
}

TEST_CASE("nonmotor layout validates fence obstacle and RoadEdge after separation") {
    isg::IntersectionInput input;
    addBottomConnection(input,"a",2,18); addBottomConnection(input,"b",4,16);
    auto backbone=layoutRing();
    input.area.geometry.outer={isg::Vec3d(-2,-2),isg::Vec3d(22,-2),isg::Vec3d(22,4),isg::Vec3d(-2,4)};
    isg::Boundary edge; edge.id="outside"; edge.type=isg::Boundary::Type::RoadEdge;
    edge.geometry.points={isg::Vec3d(-1,-2),isg::Vec3d(21,-2)};
    input.boundaries.push_back(edge);
    isg::Obstacle obstacle; obstacle.id="outside";
    obstacle.geometry.outer={isg::Vec3d(6,2),isg::Vec3d(12,2),isg::Vec3d(12,3),isg::Vec3d(6,3)};
    input.obstacles.push_back(obstacle);
    auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (const auto& c:curves) { INFO(c.violation.reason); CHECK(c.status==isg::CurveStatus::OK); }
    CHECK(sharedLength(effectiveBody(curves[0]),effectiveBody(curves[1]))<1e-6);

    // 固定端点被横穿的RoadEdge与不可避让障碍包围时必须报告，不能以偏移完成冒充成功。
    input.boundaries[0].geometry.points={isg::Vec3d(-1,-0.5),isg::Vec3d(21,-0.5)};
    curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (const auto& c:curves) CHECK(c.violation.reason.find("RoadEdge")!=std::string::npos);
    input.boundaries.clear();
    input.area.geometry.outer={isg::Vec3d(-2,0.5),isg::Vec3d(22,0.5),isg::Vec3d(22,4),isg::Vec3d(-2,4)};
    curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (const auto& c:curves) CHECK(c.violation.reason.find("fence")!=std::string::npos);
    input.area.geometry.outer.clear();
    // 覆盖允许的全部横向轨位和圆角范围，保证该场景确实不可避让。
    input.obstacles[0].geometry.outer={isg::Vec3d(8,-10),isg::Vec3d(12,-10),isg::Vec3d(12,10),isg::Vec3d(8,10)};
    curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    for (const auto& c:curves) CHECK(c.violation.reason.find("obstacle")!=std::string::npos);
}

TEST_CASE("nonmotor layout allows shared lane endpoints without cluster intersection validation") {
    isg::IntersectionInput input; addBottomConnection(input,"a",4,16); addBottomConnection(input,"b",4,16);
    for (auto& c:input.connectivities) c.enterGroupId="same-entry";
    auto backbone=layoutRing();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    CHECK(sharedLength(effectiveBody(curves[0]),effectiveBody(curves[1]))<1e-6);
    for (const auto& c:curves) {
        INFO(c.violation.reason); CHECK(c.status==isg::CurveStatus::OK);
        CHECK(c.violation.reason.find("same-cluster")==std::string::npos);
    }
}

// 非机动同簇曲线可在内部交叉；零长度交集不能误报为骨干重叠。
TEST_CASE("nonmotor layout permits interior crossings of same-cluster fixed curves") {
    isg::IntersectionInput input;
    addBottomConnection(input, "horizontal", 2, 18);
    addBottomConnection(input, "vertical", 4, 16);
    for (auto& c : input.connectivities) {
        c.fixed_shape = true;
        c.enterGroupId = "shared-entry";
        c.exitGroupId = "shared-exit";
    }
    input.connectivities[0].geometry.points = {isg::Vec3d(-3, 0, 7), isg::Vec3d(3, 0, 8)};
    input.connectivities[1].geometry.points = {isg::Vec3d(0, -3, 9), isg::Vec3d(0, 3, 10)};
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {}, backbone);
    REQUIRE(curves.size() == 2);
    CHECK(sharedLength(curves[0].geometry, curves[1].geometry) == Catch::Approx(0));
    for (size_t i = 0; i < curves.size(); ++i) {
        CHECK(curves[i].status == isg::CurveStatus::OK);
        CHECK(curves[i].violation.reason.empty());
        CHECK(curves[i].geometry.points == input.connectivities[i].geometry.points);
    }
}

// 固定形态参与机动车重叠审计，但不能为了消重叠移动任何固定输入点。
TEST_CASE("nonmotor layout preserves fixed geometry when auditing overlapping motor curves") {
    isg::IntersectionInput input;
    addBottomConnection(input, "fixed", 4, 16);
    input.connectivities[0].fixed_shape = true;
    input.connectivities[0].geometry.points = {isg::Vec3d(4, 0, 7), isg::Vec3d(16, 0, 8)};
    isg::ConnectivityCurve motor;
    motor.id = "motor-reserved";
    motor.geometry.points = {isg::Vec3d(8, 0), isg::Vec3d(18, 0)};
    auto backbone = layoutRing();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input, {motor}, backbone);
    REQUIRE(curves.size() == 1);
    CHECK(curves[0].geometry.points == input.connectivities[0].geometry.points);
    CHECK(curves[0].status == isg::CurveStatus::Infeasible);
    CHECK(curves[0].violation.reason.find("motor overlap conflict: motor-reserved") != std::string::npos);
}

// 独立比较圆角前后线段净距：允许在合规范围内变化，但不能新增净距违规或穿越告警。
TEST_CASE("nonmotor corner rounding preserves RoadEdge clearance on 216863072") {
    const auto input = isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR) + "/datas/216863072_100002096.json");
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug");
    auto backbone = extractor.run(input);
    const auto nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    std::map<std::string, double> raw_clearance;
    std::map<std::string, isg::LineString2d> raw_geometry;
    for (double radius : {0.0, 2.0}) {
        isg::NonmotorConifg config; config.corner_radius = radius;
        const auto curves = isg::NonMotorConnectivityGenerator(config).generate(nonmotor, {}, backbone);
        for (const auto& curve : curves) {
            INFO("corner_radius=" << radius << " connectivity=" << curve.id);
            double nearest = 1e100;
            for (size_t i = 1; i < curve.geometry.points.size(); ++i) {
                const auto a = curve.geometry.points[i-1], b = curve.geometry.points[i];
                for (const auto& boundary : input.boundaries) {
                    if (boundary.type != isg::Boundary::Type::RoadEdge) continue;
                    for (size_t j = 1; j < boundary.geometry.points.size(); ++j) {
                        const auto c = boundary.geometry.points[j-1], d = boundary.geometry.points[j];
                        double distance = std::min({isg::pointToSegment(a.xy(), c, d).first,
                            isg::pointToSegment(b.xy(), c, d).first, isg::pointToSegment(c.xy(), a, b).first,
                            isg::pointToSegment(d.xy(), a, b).first});
                        // 非平行段按有向参数检查内部相交；共线重叠已由端点投影给出零距离。
                        const auto ab = b.xy()-a.xy(), cd = d.xy()-c.xy(), ca = c.xy()-a.xy();
                        const double determinant = isg::cross2d(ab, cd);
                        if (std::abs(determinant) > 1e-12) {
                            const double t = isg::cross2d(ca, cd)/determinant;
                            const double u = isg::cross2d(ca, ab)/determinant;
                            if (t >= 0 && t <= 1 && u >= 0 && u <= 1) distance = 0;
                        }
                        nearest = std::min(nearest, distance);
                    }
                }
            }
            if (radius == 0) {
                raw_clearance[curve.id] = nearest;
                raw_geometry[curve.id] = curve.geometry;
                continue;
            }
            if (raw_clearance.at(curve.id) + 1e-9 >= config.road_edge_clearance)
                CHECK(nearest + 1e-9 >= config.road_edge_clearance);
            const auto& raw = raw_geometry.at(curve.id).points;
            const auto& rounded = curve.geometry.points;
            REQUIRE(rounded.size() >= 4);
            CHECK(rounded.front() == raw.front());
            CHECK(rounded.back() == raw.back());
            if (nearest + 1e-9 < config.road_edge_clearance) {
                CHECK(curve.status == isg::CurveStatus::Degraded);
                CHECK(curve.violation.reason == "non-motor path is too close to RoadEdge");
            } else CHECK(curve.status == isg::CurveStatus::OK);
        }
    }
}

// 独立验证90度转角的截距、三次圆弧形态、解析G1和0.2米弧长采样。
TEST_CASE("nonmotor corner radius trims both incident segments and samples at 0.2 metres") {
    const std::vector<isg::Vec3d> source = {
        isg::Vec3d(0, 0, 2), isg::Vec3d(10, 0, 12), isg::Vec3d(10, 10, 22)};
    const auto rounded = isg::nonmotor_detail::roundPolylineCorners(source, 2.0);
    REQUIRE(rounded.points.size() > 10);
    CHECK(rounded.points.front() == source.front());
    CHECK(rounded.points.back() == source.back());
    CHECK((rounded.points[1] - isg::Vec3d(8, 0, 10)).norm() < 1e-9);
    CHECK((rounded.points[rounded.points.size() - 2] - isg::Vec3d(10, 2, 14)).norm() < 1e-9);
    CHECK_FALSE(hasPoint(rounded, isg::Vec2d(10, 0)));
    const auto curve = isg::nonmotor_detail::fitCornerBezier(
        isg::Vec3d(8, 0, 10), source[1], isg::Vec3d(10, 2, 14));
    const double handle = 8.0 / 3.0 * std::tan(isg::PI / 8.0);
    CHECK(curve.ctrl[1].x() == Catch::Approx(8 + handle));
    CHECK(curve.ctrl[1].y() == Catch::Approx(0));
    CHECK(curve.ctrl[2].x() == Catch::Approx(10));
    CHECK(curve.ctrl[2].y() == Catch::Approx(2 - handle));
    CHECK(curve.tangent(0).xy().normalized().isApprox(isg::Vec2d(1, 0)));
    CHECK(curve.tangent(1).xy().normalized().isApprox(isg::Vec2d(0, 1)));
    double arc_chords = 0;
    for (size_t i = 2; i + 1 < rounded.points.size(); ++i) {
        const double chord = (rounded.points[i].xy() - rounded.points[i - 1].xy()).norm();
        CHECK(chord > 0);
        CHECK(chord <= 0.20001);
        if (i + 2 < rounded.points.size()) CHECK(chord > 0.1995);
        arc_chords += chord;
        // 这是标准圆弧三次近似，不是以等参数间隔采样的折线。
        CHECK((rounded.points[i].xy() - isg::Vec2d(8, 2)).norm() == Catch::Approx(2).margin(0.0007));
        CHECK(rounded.points[i].z() >= 10);
        CHECK(rounded.points[i].z() <= 14);
    }
    CHECK(arc_chords == Catch::Approx(isg::PI).margin(0.003));
}

// 左右转、浅转与锐转都保留两端方向和坐标，高程随圆角插值。
TEST_CASE("nonmotor corner fitting respects signed turn directions and elevation") {
    for (double angle : {30.0, -30.0, 90.0, -90.0, 150.0, -150.0}) {
        const isg::Vec3d vertex(0, 0, 10);
        const isg::Vec3d before(-2, 0, 8);
        const isg::Vec2d outgoing(std::cos(angle * isg::DEG2RAD), std::sin(angle * isg::DEG2RAD));
        const isg::Vec3d after(outgoing * 2, 12);
        const auto curve = isg::nonmotor_detail::fitCornerBezier(before, vertex, after);
        CHECK(curve.tangent(0).xy().normalized().isApprox(isg::Vec2d(1, 0)));
        CHECK(curve.tangent(1).xy().normalized().isApprox(outgoing));
        const auto samples = isg::nonmotor_detail::sampleCornerBezier(curve);
        REQUIRE(samples.size() > 2);
        CHECK(samples.front() == before);
        CHECK(samples.back() == after);
        for (size_t i = 1; i < samples.size(); ++i) {
            CHECK(std::isfinite(samples[i].x()));
            CHECK(std::isfinite(samples[i].y()));
            CHECK(std::isfinite(samples[i].z()));
            CHECK((samples[i].xy() - samples[i-1].xy()).norm() <= 0.20001);
            CHECK(samples[i].z() >= samples[i-1].z());
        }
    }
}

// 相邻圆角共享短段时同比缩短截距，避免重叠；禁用、重复点和直线确定性退化。
TEST_CASE("nonmotor corner rounding bounds adjacent trims and handles degenerate input") {
    const std::vector<isg::Vec3d> short_segments = {
        isg::Vec3d(0, 0), isg::Vec3d(2, 0), isg::Vec3d(2, 1), isg::Vec3d(4, 1)};
    const auto rounded = isg::nonmotor_detail::roundPolylineCorners(short_segments, 2.0);
    CHECK(rounded.points.front() == short_segments.front());
    CHECK(rounded.points.back() == short_segments.back());
    CHECK(hasPoint(rounded, isg::Vec2d(2, 0.5)));
    CHECK_FALSE(hasPoint(rounded, isg::Vec2d(2, 0)));
    CHECK_FALSE(hasPoint(rounded, isg::Vec2d(2, 1)));
    for (size_t i = 1; i < rounded.points.size(); ++i) {
        CHECK(std::isfinite(rounded.points[i].x()));
        CHECK(std::isfinite(rounded.points[i].y()));
        CHECK(std::isfinite(rounded.points[i].z()));
        CHECK(rounded.points[i].x() >= rounded.points[i-1].x() - 1e-9);
        CHECK(rounded.points[i].y() >= rounded.points[i-1].y() - 1e-9);
        CHECK((rounded.points[i] - rounded.points[i-1]).norm() > 1e-9);
    }
    CHECK(isg::nonmotor_detail::roundPolylineCorners(short_segments, 0).points == short_segments);
    CHECK(isg::nonmotor_detail::roundPolylineCorners({}, 2).points.empty());
    const std::vector<isg::Vec3d> straight = {
        isg::Vec3d(0, 0), isg::Vec3d(0, 0), isg::Vec3d(1, 0), isg::Vec3d(2, 0)};
    const auto line = isg::nonmotor_detail::roundPolylineCorners(straight, 2);
    REQUIRE(line.points.size() == 2);
    CHECK(line.points.front() == straight.front());
    CHECK(line.points.back() == straight.back());
    const std::vector<isg::Vec3d> reversal = {
        isg::Vec3d(0, 0), isg::Vec3d(1, 0), isg::Vec3d(0, 0)};
    CHECK(isg::nonmotor_detail::roundPolylineCorners(reversal, 2).points == reversal);
}

// 切向过渡保持调用者给定的端点坐标，可用于固定车道端点或已偏移的骨干交点。
TEST_CASE("nonmotor corner transitions preserve supplied positions and tangents") {
    const isg::Vec3d first(0, 0, 3), last(10, 0, 8);
    const isg::Vec2d incoming(0, 1), outgoing(0, -1);
    const auto curve = isg::nonmotor_detail::fitAttachmentTransition(first, incoming, last, outgoing, 2);
    CHECK(curve.tangent(0).xy().normalized().isApprox(incoming));
    CHECK(curve.tangent(1).xy().normalized().isApprox(outgoing));
    const auto rounded = isg::nonmotor_detail::roundPolylineCorners({first, last}, 2, &incoming, &outgoing);
    REQUIRE(rounded.points.size() > 3);
    CHECK(rounded.points.front() == first);
    CHECK(rounded.points.back() == last);
    for (size_t i = 1; i < rounded.points.size(); ++i) {
        CHECK((rounded.points[i].xy()-rounded.points[i-1].xy()).norm() <= 0.20001);
        CHECK(rounded.points[i].y() >= 0);
    }
}

// 切向过渡局部化：20米直骨干仅前后2米发生过渡，中间保持原直线轨位。
TEST_CASE("nonmotor corner endpoint transitions preserve long straight interiors") {
    const isg::Vec2d first(0,1), last(0,-1);
    const auto line = isg::nonmotor_detail::roundPolylineCorners(
        {isg::Vec3d(0,0), isg::Vec3d(20,0)}, 2, &first, &last);
    REQUIRE(hasPoint(line, isg::Vec2d(10,0)));
    for (const auto& point : line.points)
        if (point.x() > 2+1e-7 && point.x() < 18-1e-7) CHECK(point.y() == Catch::Approx(0).margin(1e-9));
    CHECK(line.points.front() == isg::Vec3d(0,0));
    CHECK(line.points.back() == isg::Vec3d(20,0));
}

// 出骨干转角在偏移骨干侧相切：从最后一段平行直线开始，法向距离只能朝退出车道单调变化。
// 旧实现强制骨干末点取车道切向，会出现先减小法向距离再返回偏移轨位的局部鼓肚。
TEST_CASE("216863072 conn19 exit corner leaves the offset backbone without a bulge") {
    const auto input = isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216863072_100002096.json");
    const auto nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug");
    auto backbone = extractor.run(input);
    const auto edge = std::find_if(backbone.edges.begin(), backbone.edges.end(), [](const isg::NonMotorBackboneEdge& item) {
        return item.id == "smooth_cw_100000307_spine_si_100000711_spine_1";
    });
    REQUIRE(edge != backbone.edges.end());
    REQUIRE(edge->geometry.points.size() == 2);
    const auto origin = edge->geometry.points.front().xy();
    const isg::Vec2d tangent = (edge->geometry.points.back().xy()-origin).normalized();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    const auto curve = std::find_if(curves.begin(), curves.end(), [](const isg::ConnectivityCurve& item) { return item.id == "19"; });
    REQUIRE(curve != curves.end());
    CHECK(curve->exit_lane_id == "43191717");
    CHECK(curve->status == isg::CurveStatus::OK);
    const auto& points = curve->geometry.points;
    size_t last_parallel = 0;
    for (size_t i=1; i<points.size(); ++i) {
        const isg::Vec2d direction = points[i].xy()-points[i-1].xy();
        if (direction.norm() > 0.05 && direction.normalized().dot(tangent) > 1-1e-9)
            last_parallel = i;
    }
    REQUIRE(last_parallel > 0);
    REQUIRE(last_parallel+4 < points.size());
    const auto signed_distance = [&](const isg::Vec3d& point) { return isg::cross2d(tangent, point.xy()-origin); };
    double previous = signed_distance(points[last_parallel]);
    const double sign = signed_distance(points.back()) > previous ? 1 : -1;
    const double offset = previous;
    CHECK(std::abs(offset) > 0.05);
    for (size_t i=last_parallel+1; i<points.size(); ++i) {
        INFO("conn19 exit corner sample=" << i << " offset=" << offset);
        const double distance = signed_distance(points[i]);
        CHECK(sign*(distance-previous) >= -1e-6);
        CHECK(sign*(distance-offset) >= -1e-6);
        previous = distance;
    }
    const auto* exit_lane = nonmotor.findLane(curve->exit_lane_id);
    REQUIRE(exit_lane != nullptr);
    CHECK(points.back() == exit_lane->geometry.points.front());
}

// 左右/旋转几何和正负偏移都不允许末端过渡向骨干鼓出再回到轨位。
TEST_CASE("nonmotor attached corners remain tangent and monotone on both offset sides") {
    for (double offset : {-0.3, 0.3}) for (double sign : {-1.0, 1.0}) for (bool rotate : {false, true}) {
        const auto transform = [&](const isg::Vec3d& point) {
            const isg::Vec2d xy = rotate ? isg::Vec2d(-point.y()*sign, point.x()) : isg::Vec2d(point.x(), point.y()*sign);
            return isg::Vec3d(xy, point.z());
        };
        const auto first = transform(isg::Vec3d(0,offset,2)), last = transform(isg::Vec3d(12,offset,2));
        const auto entry = transform(isg::Vec3d(0,-6,1)), exit = transform(isg::Vec3d(16,4,3));
        const isg::Vec2d incoming = (first.xy()-entry.xy()).normalized();
        const isg::Vec2d outgoing = (exit.xy()-transform(isg::Vec3d(12,0,2)).xy()).normalized();
        const auto line = isg::nonmotor_detail::roundAttachedPolyline({first,last},entry,incoming,exit,outgoing,2);
        REQUIRE(line.points.size() > 6);
        CHECK(line.points.front() == entry); CHECK(line.points.back() == exit);
        const isg::Vec2d tangent = (last.xy()-first.xy()).normalized();
        size_t straight_end = 0;
        for (size_t i=1; i<line.points.size(); ++i) {
            const isg::Vec2d d = line.points[i].xy()-line.points[i-1].xy();
            if (d.norm()>0.05 && d.normalized().dot(tangent)>1-1e-9) straight_end=i;
        }
        REQUIRE(straight_end>0);
        REQUIRE(straight_end+2<line.points.size());
        double previous=0;
        const double side = isg::cross2d(tangent,exit.xy()-first.xy())>0 ? 1 : -1;
        for (size_t i=straight_end; i<line.points.size(); ++i) {
            const double distance=side*isg::cross2d(tangent,line.points[i].xy()-first.xy());
            CHECK(distance>=previous-1e-6);
            previous=distance;
        }
    }
}

// 内部骨干折角以偏移支撑线求交，不能用两端点均值破坏两侧等距平行关系。
TEST_CASE("nonmotor offset segment joins preserve both parallel supports with bounded miters") {
    for (double degrees : {-150.0,-90.0,-30.0,30.0,90.0,150.0}) for (double offset : {-0.3,0.3}) {
        const double angle=degrees*isg::DEG2RAD;
        const isg::Vec2d incoming(1,0), outgoing(std::cos(angle),std::sin(angle));
        const isg::Vec3d vertex(0,0,7), a(0,offset,7), b(isg::Vec2d(-outgoing.y(),outgoing.x())*offset,7);
        const auto joined=isg::nonmotor_detail::joinOffsetSegments(isg::Vec3d(a.xy()-incoming*10,6),a,b,
            isg::Vec3d(b.xy()+outgoing*10,8),vertex);
        CHECK(isg::cross2d(incoming,joined.xy()-a.xy())==Catch::Approx(0).margin(1e-9));
        CHECK(isg::cross2d(outgoing,joined.xy()-b.xy())==Catch::Approx(0).margin(1e-9));
        CHECK((joined.xy()-vertex.xy()).norm()<=4*std::abs(offset)+1e-9);
        CHECK(joined.z()==Catch::Approx(7));
    }
    const auto bounded=isg::nonmotor_detail::joinOffsetSegments(isg::Vec3d(-10,0.3),isg::Vec3d(0,0.3),
        isg::Vec3d(0,-0.3),isg::Vec3d(-10,-0.29999),isg::Vec3d(0,0));
    CHECK(bounded.xy().norm()<1);
}

// 用独立的Simpson速度积分验收实际站距，避免仅用相邻采样弦长冒充0.2米弧长。
TEST_CASE("nonmotor corner samples match integrated Bezier arc length") {
    for (double scale : {0.5, 2.0, 10.0}) {
        for (double degrees : {30.0, -30.0, 90.0, -90.0, 150.0, -150.0}) {
            INFO("trim=" << scale << " angle=" << degrees);
            const double angle = degrees * isg::DEG2RAD;
            const auto curve = isg::nonmotor_detail::fitCornerBezier(
                isg::Vec3d(-scale, 0, 1), isg::Vec3d(0, 0, 2),
                isg::Vec3d(scale*std::cos(angle), scale*std::sin(angle), 3));
            const auto samples = isg::nonmotor_detail::sampleCornerBezier(curve);
            const auto arc_length = [&](double t) {
                constexpr int steps = 512;
                double sum = curve.tangent(0).xy().norm() + curve.tangent(t).xy().norm();
                for (int j = 1; j < steps; ++j)
                    sum += (j % 2 ? 4 : 2) * curve.tangent(t*j/steps).xy().norm();
                return sum*t/(3*steps);
            };
            REQUIRE(samples.size() >= 2);
            double previous_arc = 0;
            for (size_t i = 1; i+1 < samples.size(); ++i) {
                // 本组有符号转角的Y单调，二分反解参数，与生产采样查找表独立。
                double low = 0, high = 1;
                const double sign = degrees > 0 ? 1 : -1;
                for (int j = 0; j < 50; ++j) {
                    const double middle = (low+high)*0.5;
                    if (sign*curve.evaluate(middle).y() < sign*samples[i].y()) low = middle;
                    else high = middle;
                }
                const double t = (low+high)*0.5, arc = arc_length(t);
                CHECK((curve.evaluate(t)-samples[i]).norm() < 0.0002);
                CHECK(arc == Catch::Approx(i*0.2).margin(0.0002));
                previous_arc = arc;
            }
            CHECK(arc_length(1)-previous_arc > 0);
            CHECK(arc_length(1)-previous_arc <= 0.2002);
        }
    }
}

// 图节点在多点Gap之后的几何段序号不同；分支挂接必须按节点坐标映射到主环。
TEST_CASE("nonmotor branch anchors preserve a multi-point road gap ring") {
    auto backbone = layoutRing();
    backbone.ring_geometry.points = {isg::Vec3d(0, 0), isg::Vec3d(5, -2), isg::Vec3d(15, -2),
        isg::Vec3d(20, 0), isg::Vec3d(20, 20), isg::Vec3d(0, 20), isg::Vec3d(0, 0)};
    for (size_t i = 0; i < 4; ++i) {
        isg::NonMotorBackboneNode node; node.id = "n" + std::to_string(i);
        node.point = i == 0 ? isg::Vec3d(0, 0) : i == 1 ? isg::Vec3d(20, 0) :
                     i == 2 ? isg::Vec3d(20, 20) : isg::Vec3d(0, 20);
        backbone.nodes.push_back(node);
    }
    isg::NonMotorBackboneEdge branch;
    branch.id = "branch"; branch.from = "n1"; branch.to = "tip"; branch.branch = true;
    branch.geometry.points = {isg::Vec3d(20, 0), isg::Vec3d(25, 5)};
    backbone.edges.push_back(branch);
    isg::IntersectionInput input;
    input.lanes.push_back(makeLane("entry", {30, 4}, {26, 4}));
    input.lanes.push_back(makeLane("exit", {10, 21}, {10, 30}));
    isg::Connectivity c; c.id = "multi-gap"; c.entry_lane_id = "entry"; c.exit_lane_id = "exit";
    c.motor_lane = isg::MotorLaneType::NonMotorLane; input.connectivities.push_back(c);
    for (auto turn : {isg::ConnTurnType::TurnLeft, isg::ConnTurnType::UTurnLeft}) {
        input.connectivities.front().turn_type = turn;
        isg::NonmotorConifg config; config.corner_radius = 0; config.overlap_offset = 0;
        const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input, {}, backbone);
        REQUIRE(curves.size() == 1);
        CHECK(hasPoint(curves.front().geometry, {24, 4}));
        CHECK(hasPoint(curves.front().geometry, {20, 0}));
        CHECK(hasPoint(curves.front().geometry, {20, 20}));
        CHECK(hasPoint(curves.front().geometry, {10, 20}));
        CHECK_FALSE(hasPoint(curves.front().geometry, {5, -2}));
        CHECK(curves.front().geometry.points.front() == input.lanes.front().geometry.points.back());
        CHECK(curves.front().geometry.points.back() == input.lanes.back().geometry.points.front());
    }
}

// 回归：216784982中用户标记的九条挂接曾由偏移miter/圆角二次处理形成局部尖折或自交。
TEST_CASE("216784982 selected nonmotor attachments have bounded local turns") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216784982_110004764.json");
    const auto nonmotor = declaredNonmotorInput(input);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug");
    auto backbone = extractor.run(input);
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    for (const auto* id : {"36", "22", "30", "59", "9", "74", "67", "19", "106"}) {
        const auto curve = std::find_if(curves.begin(), curves.end(),
            [&](const isg::ConnectivityCurve& value) { return value.id == id; });
        REQUIRE(curve != curves.end());
        CHECK(curve->geometry.points.size() >= 2);
        CHECK(curve->violation.reason.find("self-intersection") == std::string::npos);
        double maximum_turn = 0.0;
        for (size_t i = 1; i + 1 < curve->geometry.points.size(); ++i) {
            const auto first = curve->geometry.points[i].xy() - curve->geometry.points[i - 1].xy();
            const auto second = curve->geometry.points[i + 1].xy() - curve->geometry.points[i].xy();
            if (first.norm() < 0.05 || second.norm() < 0.05) continue;
            maximum_turn = std::max(maximum_turn,
                std::acos(std::max(-1.0, std::min(1.0,
                    first.normalized().dot(second.normalized())))) * 180.0 / isg::PI);
        }
        INFO("attachment=" << id << " max_turn=" << maximum_turn);
        CHECK(maximum_turn < 50.0);
    }
}

// 真实回归：挂接窗口须合并临近骨干转角，不能用加密采样掩盖短弦上的近反向尖头。
TEST_CASE("216798546 110003449 attachments merge adjacent turns without a needle U-turn") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216798546_110003449.json");
    const auto nonmotor = isg::ConnectivityMotorLogicFilter(input, false);
    auto backbone = isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug").run(input);
    const auto start = std::chrono::steady_clock::now();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() < 15.0);
    for (const auto* id : {"25", "3", "7", "28", "51"}) {
        const auto curve = std::find_if(curves.begin(),curves.end(),
            [&](const isg::ConnectivityCurve& c) { return c.id == id; });
        REQUIRE(curve != curves.end());
        const auto& points = curve->geometry.points;
        REQUIRE(points.size() > 2);
        const auto* entry = nonmotor.findLane(curve->entry_lane_id);
        const auto* exit = nonmotor.findLane(curve->exit_lane_id);
        REQUIRE(entry); REQUIRE(exit);
        CHECK(points.front() == entry->geometry.points.back());
        CHECK(points.back() == exit->geometry.points.front());
        double length = 0, maximum_turn = 0, maximum_curvature = 0;
        std::vector<double> stations(points.size(),0);
        for (size_t i=1; i<points.size(); ++i)
            stations[i]=stations[i-1]+(points[i].xy()-points[i-1].xy()).norm();
        length=stations.back();
        for (size_t i=1; i+1<points.size(); ++i) {
            const bool entering = std::string(id)=="25" || std::string(id)=="3";
            if ((entering ? stations[i] : length-stations[i]) > 18.0) continue;
            const isg::Vec2d a=points[i].xy()-points[i-1].xy(), b=points[i+1].xy()-points[i].xy();
            if (a.norm()<1e-7 || b.norm()<1e-7 || (a+b).norm()<1e-7) continue;
            maximum_turn=std::max(maximum_turn,std::acos(std::max(-1.0,std::min(1.0,a.normalized().dot(b.normalized()))))*180/isg::PI);
            maximum_curvature=std::max(maximum_curvature,2*std::abs(a.x()*b.y()-a.y()*b.x())/(a.norm()*b.norm()*(a+b).norm()));
        }
        INFO("attachment=" << id << " turn=" << maximum_turn << " curvature=" << maximum_curvature);
        CHECK(maximum_turn < 15.0);
        CHECK(maximum_curvature < 1.05);
        CHECK(curve->violation.reason.find("self-intersection") == std::string::npos);
        CHECK(curve->violation.reason.find("source surface") == std::string::npos);
        if (std::string(id)=="3" || std::string(id)=="7") {
            CHECK(curve->status == isg::CurveStatus::Infeasible);
            CHECK(curve->violation.reason.find("Boundary avoidance clearance") != std::string::npos);
        }
    }
}

// 同一骨干同一分段上的短非掉头挂接必须收敛为一个公共交点，避免两端短段分别偏移后形成异常折角。
TEST_CASE("216784982 short same-segment nonmotor attachments share one backbone point") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216784982_110004764.json");
    const auto nonmotor = declaredNonmotorInput(input);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug");
    auto backbone = extractor.run(input);
    isg::NonmotorConifg config;
    config.corner_radius = 0.0;
    config.overlap_offset = 0.0;
    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(nonmotor, {}, backbone);
    config.short_same_segment_max_length = 0.0;
    const auto unmerged = isg::NonMotorConnectivityGenerator(config).generate(nonmotor, {}, backbone);
    for (const auto* id : {"30", "67"}) {
        const auto curve = std::find_if(curves.begin(), curves.end(),
            [&](const isg::ConnectivityCurve& value) { return value.id == id; });
        const auto original = std::find_if(unmerged.begin(), unmerged.end(),
            [&](const isg::ConnectivityCurve& value) { return value.id == id; });
        REQUIRE(curve != curves.end());
        REQUIRE(original != unmerged.end());
        REQUIRE(curve->geometry.points.size() == 3);
        CHECK(original->geometry.points.size() > curve->geometry.points.size());
    }
}

// 局部尖折修复只能替换受限窗口，不能遗漏此前的弯曲前缀、两个窗口之间的骨干或后缀。
TEST_CASE("nonmotor sharp corner repair preserves all geometry outside local windows") {
    isg::LineString2d source;
    source.points = {isg::Vec3d(0,0,1), isg::Vec3d(5,0.5,2), isg::Vec3d(10,0,3),
        isg::Vec3d(20,0,4), isg::Vec3d(20,10,5), isg::Vec3d(21,15,6),
        isg::Vec3d(20,20,7), isg::Vec3d(30,20,8), isg::Vec3d(35,21,9)};
    const auto rounded = isg::nonmotor_detail::smoothSharpCorners(source, 0.8);
    REQUIRE(rounded.points.size() > source.points.size());
    CHECK(rounded.points.front() == source.points.front());
    CHECK(rounded.points.back() == source.points.back());
    for (size_t i : {size_t(1),size_t(2),size_t(4),size_t(5),size_t(7)}) {
        INFO("unmodified source index=" << i);
        CHECK(std::find(rounded.points.begin(), rounded.points.end(), source.points[i]) != rounded.points.end());
    }
    // 长直线内精确截取0.8米，而不是吞掉整条10米邻段；切线段和插值高程均保留。
    CHECK(hasPoint(rounded, {19.2,0}));
    CHECK(hasPoint(rounded, {20,0.8}));
    CHECK(hasPoint(rounded, {20.8,20}));
    CHECK_FALSE(hasPoint(rounded, {20,0}));
    CHECK_FALSE(hasPoint(rounded, {20,20}));
    CHECK(isg::nonmotor_detail::smoothSharpCorners(source, 0).points == source.points);
    for (size_t i = 1; i+1 < rounded.points.size(); ++i) {
        const auto& point = rounded.points[i];
        if ((point.xy()-isg::Vec2d(19.2,0)).norm() < 1e-9) {
            CHECK(point.z() == Catch::Approx(3.92));
            const isg::Vec2d tangent = (rounded.points[i+1].xy()-point.xy()).normalized();
            CHECK(tangent.dot(isg::Vec2d(1,0)) > std::cos(15*isg::DEG2RAD));
        }
        if ((point.xy()-isg::Vec2d(20,0.8)).norm() < 1e-9) {
            CHECK(point.z() == Catch::Approx(4.08));
            const isg::Vec2d tangent = (point.xy()-rounded.points[i-1].xy()).normalized();
            CHECK(tangent.dot(isg::Vec2d(0,1)) > std::cos(15*isg::DEG2RAD));
        }
    }
}

// conn59需经过南侧、东侧和东北侧长骨干，不能以一条入口到末端转角的直连线替代这些段。
TEST_CASE("216784982 conn59 follows the offset backbone through its middle sections") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nonmotor = declaredNonmotorInput(input);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug");
    auto backbone = extractor.run(input);
    const auto started = std::chrono::steady_clock::now();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nonmotor, {}, backbone);
    const double elapsed = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-started).count();
    std::cout << "conn59 route regression generation: " << elapsed << " ms\n";
    CHECK(elapsed < 15000);
    const auto curve = std::find_if(curves.begin(), curves.end(), [](const auto& c) { return c.id == "59"; });
    REQUIRE(curve != curves.end());
    REQUIRE(curve->geometry.points.size() > 3);
    INFO(curve->violation.reason);
    CHECK(curve->status == isg::CurveStatus::OK);
    CHECK(curve->geometry.points.front() == nonmotor.findLane(curve->entry_lane_id)->geometry.points.back());
    CHECK(curve->geometry.points.back() == nonmotor.findLane(curve->exit_lane_id)->geometry.points.front());
    // 从原始有效骨干长段取独立检验点，远离圆角窗口；2米容差覆盖轨位分配变化。
    for (const auto& point : {isg::Vec2d(25.2446663212,-27.0936451814),
                             isg::Vec2d(32.0190442820,-2.4913494480),
                             isg::Vec2d(31.2237951241,19.2529395952)}) {
        double nearest = std::numeric_limits<double>::infinity();
        for (size_t i = 1; i < curve->geometry.points.size(); ++i)
            nearest = std::min(nearest, isg::pointToSegment(point,
                curve->geometry.points[i-1],curve->geometry.points[i]).first);
        INFO("backbone checkpoint=" << point.transpose() << " distance=" << nearest);
        CHECK(nearest < 2.0);
    }
    CHECK(curve->violation.reason.find("self-intersection") == std::string::npos);
    for (size_t i = 0; i < curves.size(); ++i) for (size_t j = i+1; j < curves.size(); ++j)
        CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j])) < 1e-6);

}

// 来源面凹口/细洞必须按精确交点切开有效范围，不能只检查采样点或两端点。
TEST_CASE("nonmotor source surface intervals reject holes and retain shifted boundary intersections") {
    isg::Polygon2d polygon;
    polygon.outer = {{0,-1},{10,-1},{10,1},{0,1}};
    isg::nonmotor_detail::SourceSurfaceSpan span;
    span.polygon = &polygon; span.origin = {0,0}; span.tangent = {1,0};
    span.first = 2; span.last = 8; span.clearance = 0.3;
    CHECK(isg::nonmotor_detail::sourceOffsetFits(span,0.6));
    CHECK_FALSE(isg::nonmotor_detail::sourceOffsetFits(span,0.8));
    auto intervals = isg::nonmotor_detail::sourceSurfaceIntervals({0,0.6},{1,0},polygon);
    REQUIRE(intervals.size() == 1);
    CHECK(intervals[0].first == Catch::Approx(0));
    CHECK(intervals[0].second == Catch::Approx(10));
    polygon.holes.push_back({{4.501,0.4},{4.509,0.4},{4.509,0.7},{4.501,0.7}});
    CHECK_FALSE(isg::nonmotor_detail::sourceOffsetFits(span,0.6));
    CHECK(isg::nonmotor_detail::sourceOffsetFits(span,0));
    polygon.holes.clear();
    polygon.outer = {{0,-1},{10,-1},{10,1},{5.01,1},{5.01,0.2},{4.99,0.2},{4.99,1},{0,1}};
    CHECK_FALSE(isg::nonmotor_detail::sourceOffsetFits(span,0.6));
}

// 窄来源面内整组缩小轨距，左右分布且不重叠；面外Gap可以存在，不能以面范围裁掉它们。
TEST_CASE("nonmotor tracks fit a narrow owned surface without clamping onto the same boundary") {
    isg::IntersectionInput input;
    for (const auto& id : {"a","b","c"}) addBottomConnection(input,id,2,18);
    isg::Crosswalk crosswalk; crosswalk.id = "narrow";
    crosswalk.geometry.outer = {{0,-0.2},{20,-0.2},{20,0.2},{0,0.2}};
    input.crosswalks.push_back(crosswalk);
    auto backbone = layoutRing();
    isg::NonMotorBackboneEdge edge;
    edge.id = "owned"; edge.from = "n0"; edge.to = "n1"; edge.ring = true;
    edge.source_surface_ids = {"narrow"}; edge.geometry.points = {{0,0},{20,0}};
    backbone.edges.push_back(edge);
    isg::NonmotorConifg config; config.source_surface_clearance = 0.05;
    const auto curves = isg::NonMotorConnectivityGenerator(config).generate(input,{},backbone);
    REQUIRE(curves.size() == 3);
    std::vector<double> offsets;
    for (const auto& c : curves) {
        const double offset = ordinateAtX(c.geometry,10); offsets.push_back(offset);
        CHECK(std::isfinite(offset)); CHECK(std::abs(offset) <= 0.15001);
        INFO(c.violation.reason);
        CHECK(c.status == isg::CurveStatus::OK);
    }
    std::sort(offsets.begin(),offsets.end());
    CHECK(offsets[1]-offsets[0] > 0.1);
    CHECK(offsets[2]-offsets[1] > 0.1);
    for (size_t i = 0; i < curves.size(); ++i) for (size_t j = i+1; j < curves.size(); ++j)
        CHECK(sharedLength(effectiveBody(curves[i]),effectiveBody(curves[j])) < 1e-6);
    std::reverse(input.connectivities.begin(),input.connectivities.end());
    const auto reordered = isg::NonMotorConnectivityGenerator(config).generate(input,{},backbone);
    for (size_t i = 0; i < curves.size(); ++i)
        CHECK(curves[i].geometry.points == reordered[curves.size()-1-i].geometry.points);
    // 固定形态继续保留原始XYZ并占零轨位，其余轨位在剩余面宽内同比缩小。
    input.connectivities[1].fixed_shape = true;
    input.connectivities[1].geometry.points = {{4,0,7},{16,0,8}};
    const auto fixed = isg::NonMotorConnectivityGenerator(config).generate(input,{},backbone);
    CHECK(fixed[1].geometry.points == input.connectivities[1].geometry.points);
    for (const auto& c : fixed) {
        INFO(c.violation.reason);
        CHECK(c.status == isg::CurveStatus::OK);
        CHECK(std::abs(ordinateAtX(c.geometry,10)) <= 0.15001);
    }
}

// 22/36/39在弯曲横道110003312中部必须在面内、保持边界净距且靠近原骨干。
TEST_CASE("216784982 nonmotor tracks remain inside source crosswalk 110003312") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nm = declaredNonmotorInput(input);
    isg::NonMotorBackboneExtractor extractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug");
    auto backbone = extractor.run(input);
    CHECK(std::any_of(backbone.edges.begin(),backbone.edges.end(),[](const auto& edge) {
        return std::find(edge.source_surface_ids.begin(),edge.source_surface_ids.end(),"110003312") != edge.source_surface_ids.end();
    }));
    const auto surface = std::find_if(input.crosswalks.begin(),input.crosswalks.end(),[](const auto& cw) {return cw.id == "110003312";});
    REQUIRE(surface != input.crosswalks.end());
    const auto started = std::chrono::steady_clock::now();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nm,{},backbone);
    const double elapsed = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-started).count();
    std::cout << "source surface regression generation: " << elapsed << " ms\n";
    CHECK(elapsed < 15000);
    const isg::Vec2d origin(-35.268492190613,12.575000561881);
    const isg::Vec2d tangent = (isg::Vec2d(-32.297546653549,-34.678553996475)-origin).normalized();
    for (const auto* id : {"22","36","39"}) {
        const auto c = std::find_if(curves.begin(),curves.end(),[&](const auto& curve) {return curve.id == id;});
        REQUIRE(c != curves.end()); INFO("conn=" << id);
        INFO(c->violation.reason);
        CHECK(c->status == isg::CurveStatus::OK);
        for (double station : {4.,12.,20.,28.,36.,42.}) {
            double nearest = 1e100; isg::Vec2d point(0,0);
            for (size_t i = 1; i < c->geometry.points.size(); ++i) {
                const auto a = c->geometry.points[i-1].xy(), b = c->geometry.points[i].xy();
                const double sa = (a-origin).dot(tangent), sb = (b-origin).dot(tangent);
                if (std::abs(sa-sb) < 1e-9 || station < std::min(sa,sb) || station > std::max(sa,sb)) continue;
                const isg::Vec2d p = a+(b-a)*((station-sa)/(sb-sa));
                const double distance = std::abs(isg::cross2d(tangent,p-origin));
                if (distance < nearest) {nearest = distance; point = p;}
            }
            INFO("station=" << station << " offset=" << nearest);
            REQUIRE(nearest < 1.3);
            CHECK(isg::nonmotor_detail::insideSourceSurface(point,surface->geometry));
            CHECK(isg::nonmotor_detail::surfaceBoundaryDistance(point,surface->geometry) >= 0.299);
        }
    }
}

// 面内靠近原骨干的偏好不能阻止合法避障：首轮受阻时才使用仍在原面内的横向候选。
TEST_CASE("nonmotor source surface tracks can avoid an obstacle within their safe width") {
    isg::IntersectionInput input; addBottomConnection(input,"owned",2,18);
    isg::Crosswalk crosswalk; crosswalk.id = "wide";
    crosswalk.geometry.outer = {{0,-2},{20,-2},{20,2},{0,2}};
    input.crosswalks.push_back(crosswalk);
    isg::Obstacle obstacle; obstacle.geometry.outer = {{8,-0.1},{12,-0.1},{12,0.1},{8,0.1}};
    input.obstacles.push_back(obstacle);
    auto backbone = layoutRing();
    isg::NonMotorBackboneEdge edge; edge.id = "owned"; edge.ring = true;
    edge.source_surface_ids = {"wide"}; edge.geometry.points = {{0,0},{20,0}};
    backbone.edges.push_back(edge);
    const auto curves = isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size() == 1); INFO(curves[0].violation.reason);
    CHECK(curves[0].status == isg::CurveStatus::OK);
    CHECK(std::abs(ordinateAtX(curves[0].geometry,10)) > 0.1);
    CHECK(std::abs(ordinateAtX(curves[0].geometry,10)) < 1.7);
}

namespace {
// 独立验收所有Boundary类型，既检查横穿，也检查共线重叠；只允许精确车道端点接触。
std::set<std::string> crossedNonmotorBoundaries(const isg::LineString2d& line,
    const std::vector<isg::Boundary>& boundaries) {
    std::set<std::string> result;
    if (line.points.size() < 2) return result;
    for (const auto& boundary : boundaries)
        for (size_t i = 1; i < line.points.size(); ++i)
            for (size_t j = 1; j < boundary.geometry.points.size(); ++j) {
                isg::Vec2d hit;
                if (isg::segmentsIntersect(line.points[i-1].xy(),line.points[i].xy(),
                    boundary.geometry.points[j-1].xy(),boundary.geometry.points[j].xy(),&hit) &&
                    (hit-line.points.front().xy()).norm() > 1e-5 &&
                    (hit-line.points.back().xy()).norm() > 1e-5) result.insert(boundary.id);
            }
    return result;
}

// 独立线段间最短距离：检查内部交点及双方端点，避免仅测曲线采样点漏掉贴边。
double nonmotorBoundaryMinimum(const isg::LineString2d& line, const std::vector<isg::Boundary>& boundaries) {
    double nearest=std::numeric_limits<double>::infinity();
    for (const auto& edge:boundaries) for (size_t i=1;i<line.points.size();++i)
        for (size_t j=1;j<edge.geometry.points.size();++j) {
            const auto& a=line.points[i-1]; const auto& b=line.points[i];
            const auto& c=edge.geometry.points[j-1]; const auto& d=edge.geometry.points[j];
            if (isg::segmentsIntersect(a.xy(),b.xy(),c.xy(),d.xy(),nullptr)) return 0;
            nearest=std::min(nearest,std::min({isg::pointToSegment(a.xy(),c,d).first,
                isg::pointToSegment(b.xy(),c,d).first,isg::pointToSegment(c.xy(),a,b).first,
                isg::pointToSegment(d.xy(),a,b).first}));
        }
    return nearest;
}
}

// 当前真实分流的八条共同轨位分配（含22/106），联合核验边界/fence/障碍、端点/G1/点距、骨干重叠及固定形态。
TEST_CASE("216784982 routed nonmotor subset satisfies final constraints", "[routing][right-special]") {
    const auto input=isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    auto backbone=isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug").run(input);
    const auto start=std::chrono::steady_clock::now();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"routed nonmotor subset generation: "<<elapsed<<" ms\n";
    CHECK(elapsed<15000); REQUIRE(curves.size()==8);
    for(const auto& c:curves) {
        INFO("connection="<<c.id<<" reason="<<c.violation.reason);
        CHECK(c.motor_logic==isg::MotorLogicType::NonMotorLogic);
        REQUIRE(c.status==isg::CurveStatus::OK);
        REQUIRE(c.geometry.points.size()>3);
        CHECK(c.geometry.points.front()==input.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(c.geometry.points.back()==input.findLane(c.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1);
        const auto entry=input.entryPtDir(c.entry_lane_id),exit=input.exitPtDir(c.exit_lane_id);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*isg::DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*isg::DEG2RAD));
        // 逐段核验完整fence区间和显式障碍，避免只查采样点而跨过凹口或洞。
        for(size_t i=1;i<c.geometry.points.size();++i) {
            const auto a=c.geometry.points[i-1].xy(), b=c.geometry.points[i].xy();
            const auto delta=(b-a).eval();
            CHECK(delta.norm()>0.2);
            const auto intervals=isg::nonmotor_detail::sourceSurfaceIntervals(a,delta.normalized(),input.area.geometry);
            CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
                return interval.first<=1e-7 && interval.second>=delta.norm()-1e-7;
            }));
            for(const auto& obstacle:input.obstacles) {
                CHECK_FALSE(isg::nonmotor_detail::insideSourceSurface(b,obstacle.geometry));
                const auto check_ring=[&](const std::vector<isg::Vec3d>& ring) {
                    for(size_t j=0;j<ring.size();++j)
                        CHECK_FALSE(isg::segmentsIntersect(a,b,ring[j].xy(),ring[(j+1)%ring.size()].xy(),nullptr));
                };
                check_ring(obstacle.geometry.outer);
                for(const auto& hole:obstacle.geometry.holes) check_ring(hole);
            }
        }
        bool self_intersects=false;
        for(size_t i=1;i<c.geometry.points.size();++i) for(size_t j=i+2;j<c.geometry.points.size();++j)
            if(isg::segmentsIntersect(c.geometry.points[i-1].xy(),c.geometry.points[i].xy(),
                c.geometry.points[j-1].xy(),c.geometry.points[j].xy(),nullptr)) self_intersects=true;
        CHECK_FALSE(self_intersects);
        for(const auto& other:curves) if(other.id!=c.id)
            CHECK(sharedLength(effectiveBody(c),effectiveBody(other))<1e-6);
        if(c.id=="22" || c.id=="106") {
            // 真实新准入右转也必须保留固定形态，并在机动车占用相同路径时显式报冲突。
            auto fixed=nonmotor;
            fixed.connectivities.erase(std::remove_if(fixed.connectivities.begin(),fixed.connectivities.end(),
                [&](const isg::Connectivity& conn) {return conn.id!=c.id;}),fixed.connectivities.end());
            REQUIRE(fixed.connectivities.size()==1);
            fixed.connectivities.front().fixed_shape=true; fixed.connectivities.front().geometry=c.geometry;
            const auto kept=isg::NonMotorConnectivityGenerator().generate(fixed,{},backbone);
            REQUIRE(kept.size()==1); CHECK(kept.front().status==isg::CurveStatus::OK);
            CHECK(kept.front().geometry.points==c.geometry.points);
            isg::ConnectivityCurve occupied; occupied.id="occupied"; occupied.geometry=c.geometry;
            const auto blocked=isg::NonMotorConnectivityGenerator().generate(fixed,{occupied},backbone);
            REQUIRE(blocked.size()==1); CHECK(blocked.front().status!=isg::CurveStatus::OK);
            CHECK(blocked.front().geometry.points==c.geometry.points);
        }
    }
}

// 真实6/31/13/19参与共同轨位分配；其他回归继续审查完整非机动集合。
TEST_CASE("216863072 yield-right straight attachments 6 and 31 satisfy final constraints",
          "[routing][straight-yield]") {
    const auto input=isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216863072_100002096.json");
    const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
    auto backbone=isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug").run(input);
    const auto start=std::chrono::steady_clock::now();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"straight yield-right generation: "<<elapsed<<" ms\n";
    CHECK(elapsed<15000); REQUIRE(curves.size()==11);
    for(const auto* id:{"6","31"}) {
        const auto found=std::find_if(curves.begin(),curves.end(),[&](const isg::ConnectivityCurve& c) {return c.id==id;});
        REQUIRE(found!=curves.end()); const auto& c=*found; INFO("connection="<<id<<" reason="<<c.violation.reason);
        REQUIRE(c.status==isg::CurveStatus::OK);
        CHECK(c.motor_lane==isg::MotorLaneType::NonMotorLane);
        CHECK(c.motor_logic==isg::MotorLogicType::NonMotorLogic);
        REQUIRE(c.geometry.points.size()>3);
        CHECK(c.geometry.points.front()==input.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(c.geometry.points.back()==input.findLane(c.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1);
        const auto entry=input.entryPtDir(c.entry_lane_id),exit=input.exitPtDir(c.exit_lane_id);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*isg::DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*isg::DEG2RAD));
        for(size_t i=1;i<c.geometry.points.size();++i)
            CHECK((c.geometry.points[i].xy()-c.geometry.points[i-1].xy()).norm()>0.2);
        for(const auto& other:curves) if(other.id!=c.id)
            CHECK(sharedLength(effectiveBody(c),effectiveBody(other))<1e-6);
    }
}

// 任一端提右的非机动直行进入生成器后，仍须验收空间、切向、固定形态和机动车占用。
TEST_CASE("routed straight yield-right preserves generation constraints", "[routing][straight-yield]") {
    for(bool entry_yield:{true,false}) {
        auto input=rightTurnRoutingInput(1,0);
        input.connectivities[0].turn_type=isg::ConnTurnType::Straight;
        input.lanes[0].geometry.points={{-6,4,1},{-1,4,2}};
        input.lanes[1].geometry.points={{21,4,3},{26,4,4}};
        input.lanes[entry_yield ? 0 : 1].attrs["CON_NUM"]="1";
        input.lanes[entry_yield ? 1 : 0].motor_lane=isg::MotorLaneType::MotorLane;
        input.area.geometry.outer={{-10,-10},{30,-10},{30,25},{-10,25}};
        isg::Boundary boundary; boundary.type=isg::Boundary::Type::RoadEdge;
        boundary.geometry.points={{-8,-8},{-8,22}}; input.boundaries.push_back(boundary);
        isg::Obstacle obstacle; obstacle.geometry.outer={{22,22},{24,22},{24,24},{22,24}};
        input.obstacles.push_back(obstacle);
        const auto nonmotor=isg::ConnectivityMotorLogicFilter(input,false);
        REQUIRE(nonmotor.connectivities.size()==1);
        auto backbone=layoutRing();
        isg::ConnectivityCurve motor; motor.id="reserved"; motor.geometry.points={{0,23},{20,23}};
        const auto curves=isg::NonMotorConnectivityGenerator().generate(nonmotor,{motor},backbone);
        REQUIRE(curves.size()==1); const auto& c=curves.front(); INFO(c.violation.reason);
        REQUIRE(c.status==isg::CurveStatus::OK);
        CHECK(c.motor_logic==isg::MotorLogicType::NonMotorLogic);
        REQUIRE(c.geometry.points.size()>3);
        CHECK(c.geometry.points.front()==input.lanes[0].geometry.points.back());
        CHECK(c.geometry.points.back()==input.lanes[1].geometry.points.front());
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1);
        for(size_t i=1;i<c.geometry.points.size();++i)
            CHECK((c.geometry.points[i].xy()-c.geometry.points[i-1].xy()).norm()>0.2);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(isg::Vec2d(1,0))>std::cos(5*isg::DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(isg::Vec2d(1,0))>std::cos(5*isg::DEG2RAD));
        auto fixed=nonmotor; fixed.connectivities[0].fixed_shape=true; fixed.connectivities[0].geometry=c.geometry;
        const auto preserved=isg::NonMotorConnectivityGenerator().generate(fixed,{motor},backbone);
        REQUIRE(preserved.size()==1);
        CHECK(preserved[0].status==isg::CurveStatus::OK);
        CHECK(preserved[0].geometry.points==c.geometry.points);
        // 新准入的机动→非机动直行仍须保持机动车净距；优先分流不能豁免几何验收。
        // 另一方向沿用现有不施加此额外净距的规则，两者均保留固定输入形态。
        const auto origin=c.geometry.points.front();
        motor.geometry.points={origin+isg::Vec3d(0,0.4,0),origin+isg::Vec3d(0,0.6,0)};
        const auto nearby=isg::NonMotorConnectivityGenerator().generate(fixed,{motor},backbone);
        REQUIRE(nearby.size()==1);
        CHECK(nearby[0].geometry.points==c.geometry.points);
        if(!entry_yield) {
            CHECK(nearby[0].status==isg::CurveStatus::Degraded);
            CHECK(nearby[0].violation.reason.find("motor clearance conflict: reserved")!=std::string::npos);
        } else CHECK(nearby[0].status==isg::CurveStatus::OK);
        motor.geometry=c.geometry;
        const auto occupied=isg::NonMotorConnectivityGenerator().generate(fixed,{motor},backbone);
        REQUIRE(occupied.size()==1);
        CHECK(occupied[0].status==isg::CurveStatus::Infeasible);
        CHECK(occupied[0].violation.reason.find("motor overlap conflict")!=std::string::npos);
        CHECK(occupied[0].geometry.points==c.geometry.points);
    }
}

// 有效周边右侧组准入的右转，继续联合验收空间、切向、固定形态和机动车占用。
TEST_CASE("routed special right turn preserves generation constraints", "[routing][right-special]") {
    for(int mode=0;mode<3;++mode) {
    INFO("routing mode="<<mode);
    auto input=rightTurnRoutingInput(mode==0 ? 2 : 1,0);
    if(mode!=1) input.lanes[0].attrs["CON_NUM"]="1";
    if(mode!=0) input.lanes[1].attrs["CON_NUM"]="2";
    input.lanes[0].geometry.points={{-6,4,1},{-1,4,2}};
    input.lanes[1].geometry.points={{4,-1,3},{4,-6,4}};
    for(size_t i=2;i<input.lanes.size();++i)
        input.lanes[i].geometry.points={{-10,-5},{-10,-4}};
    input.area.geometry.outer={{-10,-10},{25,-10},{25,25},{-10,25}};
    isg::Boundary boundary; boundary.type=isg::Boundary::Type::RoadEdge;
    boundary.geometry.points={{-8,-8},{-8,22}}; input.boundaries.push_back(boundary);
    isg::Obstacle obstacle; obstacle.geometry.outer={{22,22},{24,22},{24,24},{22,24}};
    input.obstacles.push_back(obstacle);
    const auto nm=isg::ConnectivityMotorLogicFilter(input,false);
    REQUIRE(nm.connectivities.size()==1);
    REQUIRE(isg::rightSideGroupTraversal(input.connectivities[0],input).valid);
    CHECK(isg::countRightSideGroups(input.connectivities[0],isg::GroupRole::Entry,input)==(mode==0 ? 2 : 1));
    auto backbone=layoutRing();
    isg::ConnectivityCurve motor; motor.geometry.points={{0,23},{20,23}};
    const auto start=std::chrono::steady_clock::now();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(nm,{motor},backbone);
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<15);
    REQUIRE(curves.size()==1); const auto& c=curves.front(); INFO(c.violation.reason);
    CHECK(c.motor_logic==isg::MotorLogicType::NonMotorLogic);
    INFO(c.violation.reason); CHECK(c.status==isg::CurveStatus::OK);
    REQUIRE(c.geometry.points.size()>3);
    CHECK(c.geometry.points.front()==input.lanes[0].geometry.points.back());
    CHECK(c.geometry.points.back()==input.lanes[1].geometry.points.front());
    CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
    CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1.0);
    CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(isg::Vec2d(1,0))>std::cos(5*isg::DEG2RAD));
    CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(isg::Vec2d(0,-1))>std::cos(5*isg::DEG2RAD));
    auto fixed=nm; fixed.connectivities[0].fixed_shape=true; fixed.connectivities[0].geometry=c.geometry;
    const auto unchanged=isg::NonMotorConnectivityGenerator().generate(fixed,{motor},backbone);
    REQUIRE(unchanged.size()==1);
    CHECK(unchanged[0].status==isg::CurveStatus::OK);
    CHECK(unchanged[0].geometry.points==c.geometry.points);
    // 相同固定几何被机动车占用时必须报告冲突，不能因新右转分流而跳过审计。
    motor.geometry=c.geometry;
    const auto occupied=isg::NonMotorConnectivityGenerator().generate(fixed,{motor},backbone);
    REQUIRE(occupied.size()==1);
    CHECK(occupied[0].status!=isg::CurveStatus::OK);
    CHECK(occupied[0].geometry.points==c.geometry.points);
    }
}

// 原数据目标边缘全部为Other，不能只以RoadEdge枚举过滤；所有13条曲线均独立验收全部边缘。
TEST_CASE("216784982 nonmotor attachments never cross any boundary type") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nm = declaredNonmotorInput(input);
    auto backbone = isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug").run(input);
    const auto start = std::chrono::steady_clock::now();
    const auto curves = isg::NonMotorConnectivityGenerator().generate(nm,{},backbone);
    const double elapsed = std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    std::cout << "boundary avoidance regression generation: " << elapsed << " ms\n";
    CHECK(elapsed < 15000); REQUIRE(curves.size() == 13);
    for (const auto& c : curves) {
        INFO("attachment=" << c.id << " violation=" << c.violation.reason);
        REQUIRE(c.geometry.points.size() >= 2);
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        const double clearance=nonmotorBoundaryMinimum(c.geometry,input.boundaries);
        INFO("minimum Boundary clearance="<<clearance);
        std::cout<<"attachment "<<c.id<<" minimum Boundary clearance: "<<clearance<<" m\n";
        CHECK(clearance > 1.0);
        CHECK(c.status == isg::CurveStatus::OK);
        CHECK(c.geometry.points.front() == nm.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(c.geometry.points.back() == nm.findLane(c.exit_lane_id)->geometry.points.front());
        const auto entry = nm.entryPtDir(c.entry_lane_id), exit = nm.exitPtDir(c.exit_lane_id);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(entry.second.normalized()) > std::cos(5*isg::DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized()) > std::cos(5*isg::DEG2RAD));
    }
    for (const auto* id : {"43101498","43101499","43100890","43100892","43100992","43100993","43100472"}) {
        const auto edge = std::find_if(input.boundaries.begin(),input.boundaries.end(),[&](const auto& value) {return value.id == id;});
        REQUIRE(edge != input.boundaries.end()); CHECK(edge->type == isg::Boundary::Type::Other);
    }
}

TEST_CASE("216784982 final nonmotor spacing exceeds twenty centimetres", "[thinning]") {
    const auto input=isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216784982_110004764.json");
    const auto nm=declaredNonmotorInput(input);
    auto backbone=isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR)+"/cmake-build-debug").run(input);
    isg::NonmotorConifg dense_config; dense_config.point_min_spacing=0;
    const auto dense=isg::NonMotorConnectivityGenerator(dense_config).generate(nm,{},backbone);
    const auto start=std::chrono::steady_clock::now();
    const auto sparse=isg::NonMotorConnectivityGenerator().generate(nm,{},backbone);
    const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"point thinning generation: "<<elapsed<<" ms\n"; CHECK(elapsed<15000);
    REQUIRE(sparse.size()==13); REQUIRE(dense.size()==sparse.size());
    size_t old_count=0,new_count=0;
    double minimum_spacing=1e100,maximum_error=0;
    for(size_t k=0;k<sparse.size();++k) {
        const auto& curve=sparse[k]; INFO("connection="<<curve.id<<" reason="<<curve.violation.reason);
        CHECK(curve.status==isg::CurveStatus::OK);
        CHECK(curve.geometry.points.front()==dense[k].geometry.points.front());
        CHECK(curve.geometry.points.back()==dense[k].geometry.points.back());
        for(size_t i=1;i<curve.geometry.points.size();++i) {
            const double spacing=(curve.geometry.points[i].xy()-curve.geometry.points[i-1].xy()).norm();
            minimum_spacing=std::min(minimum_spacing,spacing); CHECK(spacing>0.2);
        }
        // 用独立的点到最终折线距离检查形态误差，不依赖抽稀器的内部评分。
        double error=0;
        for(const auto& point:dense[k].geometry.points) {
            double nearest=1e100;
            for(size_t i=1;i<curve.geometry.points.size();++i)
                nearest=std::min(nearest,isg::pointToSegment(point.xy(),curve.geometry.points[i-1],curve.geometry.points[i]).first);
            error=std::max(error,nearest);
        }
        CHECK(error<=isg::NonmotorConifg().point_simplification_error+1e-6);
        maximum_error=std::max(maximum_error,error);
        CHECK(crossedNonmotorBoundaries(curve.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(curve.geometry,input.boundaries)>1.0);
        old_count+=dense[k].geometry.points.size(); new_count+=curve.geometry.points.size();
        std::cout<<"point thinning "<<curve.id<<" "<<dense[k].geometry.points.size()<<" -> "<<curve.geometry.points.size()<<"\n";
    }
    CHECK(new_count<old_count);
    std::cout<<"point thinning total "<<old_count<<" -> "<<new_count
        <<" minimum spacing="<<minimum_spacing<<" m maximum error="<<maximum_error<<" m\n";
    // fixed_shape属于输入约束，不能为了点距重写；生成的短路径则明确返回无解。
    isg::IntersectionInput fixed; addBottomConnection(fixed,"fixed-spacing",4,16);
    fixed.connectivities[0].fixed_shape=true; fixed.connectivities[0].geometry.points={{4,-1,2},{4.1,-1,2},{16,-1,1}};
    auto ring=layoutRing();
    const auto kept=isg::NonMotorConnectivityGenerator().generate(fixed,{},ring);
    REQUIRE(kept.size()==1); CHECK(kept[0].geometry.points==fixed.connectivities[0].geometry.points);
}

// 进入、退出和骨干中部同时受阻；绕行保留来源面、XYZ端点及进出切向，不允许跨洞抄近路。
TEST_CASE("nonmotor local boundary avoidance covers entry exit and owned backbone") {
    isg::IntersectionInput input; addBottomConnection(input,"local",4,16);
    input.lanes[0].geometry.points.back() = {4,-6,3};
    input.lanes[1].geometry.points.front() = {16,-6,5};
    input.area.geometry.outer = {{-5,-10},{25,-10},{25,25},{-5,25}};
    isg::Crosswalk cw; cw.id = "owned"; cw.geometry.outer = {{0,-2},{20,-2},{20,2},{0,2}};
    input.crosswalks.push_back(cw);
    auto backbone = layoutRing();
    isg::NonMotorBackboneEdge owned; owned.id="owned"; owned.source_surface_ids={"owned"};
    owned.from="n0"; owned.to="n1"; owned.ring=true; owned.geometry.points={{0,0},{20,0}};
    backbone.edges.push_back(owned);
    for (size_t k = 0; k < 3; ++k) {
        isg::Boundary boundary; boundary.id=std::to_string(k);
        boundary.type = k == 0 ? isg::Boundary::Type::RoadEdge : isg::Boundary::Type::Other;
        boundary.geometry.points = k == 0 ? std::vector<isg::Vec3d>{{3,-3},{5,-3}} :
            k == 1 ? std::vector<isg::Vec3d>{{15,-3},{17,-3}} : std::vector<isg::Vec3d>{{10,-0.5},{10,0.5}};
        input.boundaries.push_back(boundary);
    }
    auto curves = isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size() == 1); INFO(curves[0].violation.reason);
    CHECK(curves[0].status == isg::CurveStatus::OK);
    CHECK(crossedNonmotorBoundaries(curves[0].geometry,input.boundaries).empty());
    CHECK(curves[0].geometry.points.front() == input.lanes[0].geometry.points.back());
    CHECK(curves[0].geometry.points.back() == input.lanes[1].geometry.points.front());
    CHECK(std::abs(ordinateAtX(curves[0].geometry,10)) < 1.7);
    // 边缘下侧被障碍封住时必须选择上侧合法绕行，不能为避边缘新增穿障。
    isg::Obstacle obstacle; obstacle.geometry.outer={{8,-2},{12,-2},{12,-0.1},{8,-0.1}};
    input.obstacles.push_back(obstacle);
    curves = isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    INFO(curves[0].violation.reason);
    CHECK(curves[0].status == isg::CurveStatus::OK);
    CHECK(crossedNonmotorBoundaries(curves[0].geometry,input.boundaries).empty());
    CHECK(ordinateAtX(curves[0].geometry,10) > 0.5);
    input.obstacles.clear();
    // 圆角关闭仍能绕行且不越界，不以强制开启圆角改写配置语义。
    isg::NonmotorConifg sharp; sharp.corner_radius=0;
    curves = isg::NonMotorConnectivityGenerator(sharp).generate(input,{},backbone);
    CHECK(crossedNonmotorBoundaries(curves[0].geometry,input.boundaries).empty());
    // 固定形态是原始数据约束：不改写它，但穿越必须作为硬失败明确报告。
    input.connectivities[0].fixed_shape=true;
    input.connectivities[0].geometry.points={{4,-6,3},{4,0,4},{16,0,4},{16,-6,5}};
    curves = isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    CHECK(curves[0].geometry.points == input.connectivities[0].geometry.points);
    CHECK(curves[0].status == isg::CurveStatus::Infeasible);
    CHECK(curves[0].violation.reason.find("Boundary") != std::string::npos);
}

// 横跨整个fence的边界没有合法绕行：有界搜索必须结束并明确硬失败，不能降级为正常穿越。
TEST_CASE("nonmotor boundary blocking the complete fence is infeasible") {
    isg::IntersectionInput input; addBottomConnection(input,"blocked",4,16);
    input.area.geometry.outer={{0,-2},{20,-2},{20,22},{0,22}};
    isg::Boundary wall; wall.id="wall"; wall.type=isg::Boundary::Type::Other;
    wall.geometry.points={{10,-2},{10,22}}; input.boundaries.push_back(wall);
    auto backbone=layoutRing();
    const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    REQUIRE(curves.size()==1);
    CHECK(curves[0].status==isg::CurveStatus::Infeasible);
    CHECK(curves[0].violation.reason.find("Boundary")!=std::string::npos);
    CHECK(curves[0].geometry.points.front()==input.lanes[0].geometry.points.back());
    CHECK(curves[0].geometry.points.back()==input.lanes[1].geometry.points.front());
}

// 未相交但贴边也应触发绕行；所有类型使用配置净距，最终测量完整平滑线段。
TEST_CASE("nonmotor boundary avoidance clearance is configurable and detects near misses") {
    isg::IntersectionInput input; addBottomConnection(input,"clearance",4,16);
    input.lanes[0].geometry.points.back()={4,-6,3};
    input.lanes[1].geometry.points.front()={16,-6,5};
    isg::Boundary edge; edge.id="nearby-other"; edge.type=isg::Boundary::Type::Other;
    edge.geometry.points={{8,0.6},{12,0.6}}; input.boundaries.push_back(edge);
    auto backbone=layoutRing();
    CHECK(isg::NonmotorConifg().boundary_avoidance_clearance==1.0);
    for (double minimum:{0.4,1.0,1.4}) {
        isg::NonmotorConifg config; config.boundary_avoidance_clearance=minimum;
        const auto curves=isg::NonMotorConnectivityGenerator(config).generate(input,{},backbone);
        REQUIRE(curves.size()==1); INFO("configured minimum="<<minimum<<" violation="<<curves[0].violation.reason);
        CHECK(curves[0].status==isg::CurveStatus::OK);
        CHECK(nonmotorBoundaryMinimum(curves[0].geometry,input.boundaries)>minimum);
        CHECK(curves[0].geometry.points.front()==input.lanes[0].geometry.points.back());
        CHECK(curves[0].geometry.points.back()==input.lanes[1].geometry.points.front());
    }
    // RoadEdge原净距设置更大时，绕行不能用新参数较小值覆盖更严格的要求。
    auto road_input=input; road_input.boundaries[0].type=isg::Boundary::Type::RoadEdge;
    isg::NonmotorConifg road_config; road_config.boundary_avoidance_clearance=0.4; road_config.road_edge_clearance=1.6;
    const auto road_curves=isg::NonMotorConnectivityGenerator(road_config).generate(road_input,{},backbone);
    REQUIRE(road_curves.size()==1);
    CHECK(road_curves[0].status==isg::CurveStatus::OK);
    CHECK(nonmotorBoundaryMinimum(road_curves[0].geometry,road_input.boundaries)>1.6);
    // 固定端点距边缘不足时不能偷偷移动端点或按旧0.05米兜底。
    input.lanes[0].geometry.points.back()={4,0.2,3};
    input.boundaries[0].geometry.points={{3,0.6},{5,0.6}};
    const auto curves=isg::NonMotorConnectivityGenerator().generate(input,{},backbone);
    CHECK(curves[0].status==isg::CurveStatus::Infeasible);
    CHECK(curves[0].geometry.points.front()==input.lanes[0].geometry.points.back());
    CHECK(curves[0].violation.reason.find("Boundary avoidance clearance")!=std::string::npos);
}

// 真实无人行横道路口必须先补组骨干，再沿原非机动流程生成6/11，不能回退成空骨干直连。
TEST_CASE("216919972 110001174 no-crosswalk U-turns use the synthesized group backbone",
          "[no-crosswalk][routing][110001174]") {
    using namespace isg;
    const auto input = IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216919972_110001174.json");
    REQUIRE(input.crosswalks.empty());
    auto nonmotor = ConnectivityMotorLogicFilter(input,false);
    // D2候选19先预检；直行来源截短组骨干后若射线未命中就回退，不能直接送入布局。
    std::set<std::string> admitted_ids;
    for (const auto& c:nonmotor.connectivities) admitted_ids.insert(c.id);
    CHECK((admitted_ids==std::set<std::string>{"6","8","11","19"}));
    auto backbone = NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    const auto route_failures=findNonMotorBackboneRouteFailures(nonmotor,backbone);
    REQUIRE(route_failures.size()==1); CHECK(route_failures.front().connectivity_id=="19");
    nonmotor.connectivities.erase(std::remove_if(nonmotor.connectivities.begin(),nonmotor.connectivities.end(),
        [&](const Connectivity& c){return c.id==route_failures.front().connectivity_id;}),nonmotor.connectivities.end());
    const auto started = std::chrono::steady_clock::now();
    const auto curves = NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    const double elapsed_ms = std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-started).count();
    INFO("nonmotor ms=" << elapsed_ms);
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count() < 15);
    REQUIRE(curves.size() == nonmotor.connectivities.size());
    // 道路骨干替换补环直线后，除重点掉头外，其余非机动挂接也必须保持完整边界验收。
    for (const auto& curve : curves) {
        INFO("nonmotor="<<curve.id<<" reason="<<curve.violation.reason);
        CHECK(curve.status == CurveStatus::OK);
        CHECK(crossedNonmotorBoundaries(curve.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(curve.geometry,input.boundaries) > 1.0);
    }
    for (const std::string id : {"6","11"}) {
        const auto found = std::find_if(curves.begin(),curves.end(),[&](const ConnectivityCurve& c) {return c.id == id;});
        REQUIRE(found != curves.end());
        const auto& curve = *found;
        INFO("curve=" << id << " reason=" << curve.violation.reason);
        CHECK(curve.motor_logic == MotorLogicType::NonMotorLogic);
        CHECK(curve.status == CurveStatus::OK);
        REQUIRE(curve.geometry.points.size() > 3);
        CHECK(curve.geometry.points.front() == input.findLane(curve.entry_lane_id)->geometry.points.back());
        CHECK(curve.geometry.points.back() == input.findLane(curve.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(curve.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(curve.geometry,input.boundaries) > 1.0);
        const auto entry = input.entryPtDir(curve.entry_lane_id), exit = input.exitPtDir(curve.exit_lane_id);
        CHECK((curve.geometry.points[1].xy()-curve.geometry.points.front().xy()).normalized().dot(entry.second.normalized()) > std::cos(5*DEG2RAD));
        CHECK((curve.geometry.points.back().xy()-curve.geometry.points[curve.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized()) > std::cos(5*DEG2RAD));
        for (size_t i=1;i<curve.geometry.points.size();++i) {
            CHECK((curve.geometry.points[i].xy()-curve.geometry.points[i-1].xy()).norm() > 0.2);
            for (size_t j=i+2;j<curve.geometry.points.size();++j)
                CHECK_FALSE(segmentsIntersect(curve.geometry.points[i-1].xy(),curve.geometry.points[i].xy(),
                    curve.geometry.points[j-1].xy(),curve.geometry.points[j].xy(),nullptr));
            for (const auto& obstacle : input.obstacles) {
                CHECK_FALSE(nonmotor_detail::insideSourceSurface(curve.geometry.points[i].xy(),obstacle.geometry));
                const auto check_ring = [&](const std::vector<Vec3d>& ring) {
                    for (size_t k=0;k<ring.size();++k)
                        CHECK_FALSE(segmentsIntersect(curve.geometry.points[i-1].xy(),curve.geometry.points[i].xy(),
                            ring[k].xy(),ring[(k+1)%ring.size()].xy(),nullptr));
                };
                check_ring(obstacle.geometry.outer);
                for (const auto& hole : obstacle.geometry.holes) check_ring(hole);
            }
            const Vec2d delta = curve.geometry.points[i].xy()-curve.geometry.points[i-1].xy();
            const auto intervals = nonmotor_detail::sourceSurfaceIntervals(
                curve.geometry.points[i-1].xy(),delta.normalized(),input.area.geometry);
            CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
                return interval.first <= 1e-7 && interval.second >= delta.norm()-1e-7;
            }));
        }
        for (const auto& other : curves) if (other.id != id)
            CHECK(sharedLength(effectiveBody(curve),effectiveBody(other)) < 1e-6);
        auto fixed = nonmotor;
        fixed.connectivities.erase(std::remove_if(fixed.connectivities.begin(),fixed.connectivities.end(),
            [&](const Connectivity& c) {return c.id != id;}),fixed.connectivities.end());
        REQUIRE(fixed.connectivities.size() == 1);
        fixed.connectivities.front().fixed_shape = true;
        fixed.connectivities.front().geometry = curve.geometry;
        const auto kept = NonMotorConnectivityGenerator().generate(fixed,{},backbone);
        REQUIRE(kept.size() == 1);
        CHECK(kept.front().status == CurveStatus::OK);
        CHECK(kept.front().geometry.points == curve.geometry.points);
        ConnectivityCurve occupied; occupied.id = "occupied"; occupied.geometry = curve.geometry;
        const auto blocked = NonMotorConnectivityGenerator().generate(fixed,{occupied},backbone);
        REQUIRE(blocked.size() == 1);
        CHECK(blocked.front().status == CurveStatus::Infeasible);
        CHECK(blocked.front().geometry.points == curve.geometry.points);
    }
    IntersectionShapeGenerator generator;
    IntersectionOutput output;
    const auto full_started = std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,"./cmake-build-fast/no-crosswalk-110001174/regression/"));
    const double full_ms = std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-full_started).count();
    std::cout << "110001174 full=" << full_ms << "ms nonmotor=" << output.perf.nonmotor_ms << "ms\n";
    CHECK(full_ms < 15000);
    // 直行取代外围道路后仍执行严格准入；19的退出反向射线未命中有效骨干，唯一回退机动。
    CHECK(output.perf.nonmotor_count == 3);
    CHECK(output.perf.motor_count == 19);
    CHECK(output.connectivity_curves.size() == input.connectivities.size());
    std::set<std::string> output_ids;
    for (const auto& curve:output.connectivity_curves) CHECK(output_ids.insert(curve.id).second);
    for (const std::string id:{"3","19"}) {
        const auto found=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const ConnectivityCurve& c){return c.id==id;});
        REQUIRE(found!=output.connectivity_curves.end());
        CHECK(found->motor_logic==MotorLogicType::MotorLogic);
        CHECK(found->motor_lane==MotorLaneType::NonMotorLane);
        CHECK(found->status==CurveStatus::OK);
    }
    const auto final_backbone=NonMotorBackboneExtractor("./cmake-build-fast").run(input,output.connectivity_curves);
    REQUIRE(std::any_of(final_backbone.edges.begin(),final_backbone.edges.end(),[](const NonMotorBackboneEdge& e) {
        return e.id=="gap_straight_3";
    }));
    REQUIRE(final_backbone.straight_gap_sources.size()==1);
    const auto final_source=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
        [](const ConnectivityCurve& c){return c.id=="3";});
    REQUIRE(final_source!=output.connectivity_curves.end());
    CHECK(final_backbone.straight_gap_sources[0].geometry.points==final_source->geometry.points);
    for (const auto& c:output.connectivity_curves) if (c.motor_logic==MotorLogicType::NonMotorLogic)
        CHECK(sharedLength(c.geometry,final_source->geometry)<1e-6);
    CHECK(findNonMotorBackboneRouteFailures(ConnectivityMotorLogicFilter(input,false),final_backbone).size()==1);
    CHECK(std::count_if(generator.lastReport().warnings.begin(),generator.lastReport().warnings.end(),
        [](const std::string& warning){return warning.find("Connectivity 19 reassigned to motor logic:")==0;})==1);
    for (const auto& curve : output.connectivity_curves)
        if (curve.motor_logic == MotorLogicType::NonMotorLogic) {
            INFO("full nonmotor="<<curve.id<<" reason="<<curve.violation.reason);
            CHECK(curve.status == CurveStatus::OK);
        }
    for (const std::string id : {"6","11"}) {
        const auto found = std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const ConnectivityCurve& c) {return c.id == id;});
        REQUIRE(found != output.connectivity_curves.end());
        CHECK(found->motor_logic == MotorLogicType::NonMotorLogic);
        CHECK(found->status == CurveStatus::OK);
    }
    CHECK(input.crosswalks.empty());
}

// 混合端部左转5/16与20/28共同预检；道路转折、固定形态及最终机非关系均须继续验收。
TEST_CASE("110001175 anchored road gaps preserve final nonmotor constraints",
          "[road_gap][110001175][routing][left-preflight]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216919972_110001175.json");
    const auto nm=ConnectivityMotorLogicFilter(input,false);
    REQUIRE(nm.connectivities.size()==6);
    std::set<std::string> ids;
    for (const auto& c:nm.connectivities) ids.insert(c.id);
    CHECK((ids==std::set<std::string>{"5","16","20","23","28","36"}));
    auto bb=NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    REQUIRE(findNonMotorBackboneRouteFailures(nm,bb).empty());
    const auto curves=NonMotorConnectivityGenerator().generate(nm,{},bb);
    REQUIRE(curves.size()==nm.connectivities.size());
    for (const auto& c:curves) {
        INFO("connection="<<c.id<<" reason="<<c.violation.reason);
        CHECK(c.status==CurveStatus::OK);
        REQUIRE(c.geometry.points.size()>3);
        CHECK(c.geometry.points.front()==input.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(c.geometry.points.back()==input.findLane(c.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1.0);
        const auto entry=input.entryPtDir(c.entry_lane_id),exit=input.exitPtDir(c.exit_lane_id);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*DEG2RAD));
        for (size_t i=1;i<c.geometry.points.size();++i) {
            const auto& a=c.geometry.points[i-1]; const auto& b=c.geometry.points[i];
            const Vec2d d=b.xy()-a.xy();
            CHECK(d.norm()>0.2);
            const auto intervals=nonmotor_detail::sourceSurfaceIntervals(a.xy(),d.normalized(),input.area.geometry);
            CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
                return interval.first<=1e-7 && interval.second>=d.norm()-1e-7;
            }));
            for (size_t j=i+2;j<c.geometry.points.size();++j)
                CHECK_FALSE(segmentsIntersect(a.xy(),b.xy(),c.geometry.points[j-1].xy(),c.geometry.points[j].xy(),nullptr));
        }
        for (const auto& other:curves) if (other.id!=c.id)
            CHECK(sharedLength(effectiveBody(c),effectiveBody(other))<1e-6);
        auto fixed=nm;
        fixed.connectivities.erase(std::remove_if(fixed.connectivities.begin(),fixed.connectivities.end(),
            [&](const Connectivity& v) {return v.id!=c.id;}),fixed.connectivities.end());
        REQUIRE(fixed.connectivities.size()==1);
        fixed.connectivities.front().fixed_shape=true; fixed.connectivities.front().geometry=c.geometry;
        const auto kept=NonMotorConnectivityGenerator().generate(fixed,{},bb);
        REQUIRE(kept.size()==1); CHECK(kept.front().geometry.points==c.geometry.points);
        CHECK(kept.front().status==CurveStatus::OK);
    }
    IntersectionShapeGenerator generator; IntersectionOutput output;
    const auto started=std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,"./cmake-build-fast/road-110001175-regression/"));
    const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-started).count();
    std::cout<<"110001175 full="<<elapsed<<"ms nonmotor="<<output.perf.nonmotor_ms<<"ms\n";
    CHECK(elapsed<15000);
    CHECK(output.connectivity_curves.size()==input.connectivities.size());
    CHECK(output.perf.nonmotor_count==curves.size());
    CHECK(output.perf.motor_count==30);
    for (const auto& c:curves) {
        const auto final=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const ConnectivityCurve& v){return v.id==c.id;});
        REQUIRE(final!=output.connectivity_curves.end());
        CHECK(final->motor_logic==MotorLogicType::NonMotorLogic);
        CHECK(final->status==CurveStatus::OK);
    }

    // 按最终机动集合和生产方向归一化复验全部物理/形态/同簇约束。
    // 机非全线1米净距冲突仍须如实标记，不能因骨干预检通过而将整个路口误报为零违约。
    auto motor_input=InputNormalizer(input);
    motor_input.connectivities.erase(std::remove_if(motor_input.connectivities.begin(),motor_input.connectivities.end(),
        [&](const Connectivity& c) {return ids.count(c.id)>0;}),motor_input.connectivities.end());
    ConnectivityDirectionNormalizer(motor_input,ConnectivityDirectionConfig());
    ClusterOrderSolver solver;
    solver.build(motor_input.connectivities,motor_input.lanes,motor_input.lane_groups,motor_input.crosswalks);
    const auto topology=solver.topology();
    SDFField sdf;
    sdf.build(motor_input.area.geometry.bbox(),motor_input.obstacles,0.2,obstacleAvoidanceClearanceForMode(motor_input.mode));
    SceneContext scene(motor_input); scene.bindSdf(&sdf); scene.bindClusterTopology(&topology);
    GenerationState state;
    std::map<std::string,const ConnectivityCurve*> final_by_id;
    for (const auto& c:output.connectivity_curves) {
        CHECK(final_by_id.emplace(c.id,&c).second);
        if (c.motor_logic==MotorLogicType::MotorLogic && c.curve) state.accepted_curves[c.id]=*c.curve;
    }
    for (const auto& c:motor_input.connectivities) {
        const auto& final=*final_by_id.at(c.id);
        INFO("motor="<<c.id<<" reason="<<final.violation.reason);
        REQUIRE(final.curve);
        auto context=CurveGenerationContextBuilder().build(scene,c,
            ConnectivityDirectionConfig().uturn_alignment_scope,&solver);
        context.profile.samples=256;
        context.profile.check_g1=true; context.profile.check_ordinary_shape=true;
        context.profile.check_uturn_shape=true; context.profile.check_crosswalk=true;
        context.profile.check_cluster=true; context.profile.allow_structural_cross=true;
        context.profile.road_edge_clearance=roadEdgeAvoidanceClearanceForMode(motor_input.mode);
        const auto report=ConstraintEvaluator().evaluate(*final.curve,context,state);
        for (const auto& result:report.results) {
            INFO(result.id<<": "<<result.reason);
            CHECK(result.state!=ConstraintState::Violated);
        }
        CHECK(final.status!=CurveStatus::Infeasible);
        if (final.violation.reason.find("nonmotor clearance conflict")!=std::string::npos)
            CHECK(final.status==CurveStatus::Degraded);
        CHECK(final.violation.reason.find("nonmotor overlap conflict")==std::string::npos);
    }
}

// 43121655有限偏移截取补环后，新增可路由的3/6/18及其余非机动挂接仍须全部满足最终约束。
// 原始XYZ端点、端部切向、逐弦fence/洞、全部Boundary、障碍、自交、有效范围占用和固定形态均独立复验。
TEST_CASE("216997312 finite road clipping preserves final nonmotor constraints",
          "[road_gap][finite_clip][216997312]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216997312_100000531.json");
    const auto nm=ConnectivityMotorLogicFilter(input,false);
    REQUIRE(nm.connectivities.size()==6);
    auto bb=NonMotorBackboneExtractor("./cmake-build-debug").run(input,{});
    REQUIRE(bb.closed);REQUIRE(findNonMotorBackboneRouteFailures(nm,bb).empty());
    const auto curves=NonMotorConnectivityGenerator().generate(nm,{},bb);
    REQUIRE(curves.size()==nm.connectivities.size());
    // 顶层生成还会规范化输入、重分流并插值高程；必须验证原6条非机动折线及右转13回退输出。
    // 非机动以geometry折线保存，不要求机动车专用的Bezier curve指针存在。
    IntersectionShapeGenerator generator;IntersectionOutput output;
    const auto started=std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,"./cmake-build-debug/finite-road-216997312/"));
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<15);
    CHECK(output.perf.nonmotor_count==7);CHECK(output.connectivity_curves.size()==input.connectivities.size());
    for(const auto& c:curves) {
        INFO("connection="<<c.id<<" reason="<<c.violation.reason);
        const auto final=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
            [&](const ConnectivityCurve& value){return value.id==c.id;});
        REQUIRE(final!=output.connectivity_curves.end());CHECK(final->status==CurveStatus::OK);
        CHECK(final->motor_logic==MotorLogicType::NonMotorLogic);REQUIRE(final->geometry.points.size()>3);
        CHECK(crossedNonmotorBoundaries(final->geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(final->geometry,input.boundaries)>1.0);
        CHECK(final->geometry.points.front()==input.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(final->geometry.points.back()==input.findLane(c.exit_lane_id)->geometry.points.front());
        CHECK(c.status==CurveStatus::OK);REQUIRE(c.geometry.points.size()>3);
        CHECK(c.geometry.points.front()==input.findLane(c.entry_lane_id)->geometry.points.back());
        CHECK(c.geometry.points.back()==input.findLane(c.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(c.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(c.geometry,input.boundaries)>1.0);
        const auto entry=input.entryPtDir(c.entry_lane_id),exit=input.exitPtDir(c.exit_lane_id);
        CHECK((c.geometry.points[1].xy()-c.geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*DEG2RAD));
        CHECK((c.geometry.points.back().xy()-c.geometry.points[c.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*DEG2RAD));
        for(size_t i=1;i<c.geometry.points.size();++i) {
            const auto& a=c.geometry.points[i-1];const auto& b=c.geometry.points[i];
            const Vec2d d=b.xy()-a.xy();CHECK(d.norm()>0.2);
            const auto intervals=nonmotor_detail::sourceSurfaceIntervals(a.xy(),d.normalized(),input.area.geometry);
            CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
                return interval.first<=1e-7 && interval.second>=d.norm()-1e-7;
            }));
            for(size_t j=i+2;j<c.geometry.points.size();++j)
                CHECK_FALSE(segmentsIntersect(a.xy(),b.xy(),c.geometry.points[j-1].xy(),c.geometry.points[j].xy(),nullptr));
            for(const auto& obstacle:input.obstacles)
                CHECK(nonmotor_detail::sourceSurfaceIntervals(a.xy(),d.normalized(),obstacle.geometry).empty());
        }
        for(const auto& other:curves)if(other.id!=c.id)
            CHECK(sharedLength(effectiveBody(c),effectiveBody(other))<1e-6);
        auto fixed=nm;
        fixed.connectivities.erase(std::remove_if(fixed.connectivities.begin(),fixed.connectivities.end(),
            [&](const Connectivity& v){return v.id!=c.id;}),fixed.connectivities.end());
        REQUIRE(fixed.connectivities.size()==1);
        fixed.connectivities.front().fixed_shape=true;fixed.connectivities.front().geometry=c.geometry;
        const auto kept=NonMotorConnectivityGenerator().generate(fixed,{},bb);
        REQUIRE(kept.size()==1);CHECK(kept.front().status==CurveStatus::OK);
        CHECK(kept.front().geometry.points==c.geometry.points);
        ConnectivityCurve occupied;occupied.geometry=c.geometry;
        const auto conflict=NonMotorConnectivityGenerator().generate(fixed,{occupied},bb);
        REQUIRE(conflict.size()==1);CHECK(conflict.front().status!=CurveStatus::OK);
        CHECK(conflict.front().geometry.points==c.geometry.points);
    }
}

TEST_CASE("216997312 right turn 13 falls back to a safe backbone route",
          "[routing][right-special][216997312]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216997312_100000531.json");
    IntersectionOutput output;IntersectionShapeGenerator generator;
    const auto started=std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,"./cmake-build-debug/right-13-fallback/"));
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<15);
    const auto curve=std::find_if(output.connectivity_curves.begin(),output.connectivity_curves.end(),
        [](const ConnectivityCurve& value){return value.id=="13";});
    REQUIRE(curve!=output.connectivity_curves.end());
    CHECK(curve->motor_lane==MotorLaneType::NonMotorLane);
    CHECK(curve->motor_logic==MotorLogicType::NonMotorLogic);
    CHECK(curve->status==CurveStatus::OK);
    CHECK(curve->violation.reason.empty());
    REQUIRE(curve->geometry.points.size()>3);
    CHECK(curve->geometry.points.front()==input.findLane(curve->entry_lane_id)->geometry.points.back());
    CHECK(curve->geometry.points.back()==input.findLane(curve->exit_lane_id)->geometry.points.front());
    CHECK(crossedNonmotorBoundaries(curve->geometry,input.boundaries).empty());
    CHECK(nonmotorBoundaryMinimum(curve->geometry,input.boundaries)>1.0);
    const auto road=std::find_if(input.boundaries.begin(),input.boundaries.end(),
        [](const Boundary& boundary){return boundary.id=="43121629";});
    REQUIRE(road!=input.boundaries.end());
    CHECK(nonmotorBoundaryMinimum(curve->geometry,std::vector<Boundary>{*road})>1.0);
    const auto entry=input.entryPtDir(curve->entry_lane_id),exit=input.exitPtDir(curve->exit_lane_id);
    CHECK((curve->geometry.points[1].xy()-curve->geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*DEG2RAD));
    CHECK((curve->geometry.points.back().xy()-curve->geometry.points[curve->geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*DEG2RAD));
    for(std::size_t i=1;i<curve->geometry.points.size();++i) {
        const auto& a=curve->geometry.points[i-1];const auto& b=curve->geometry.points[i];
        const Vec2d delta=b.xy()-a.xy();CHECK(delta.norm()>0.2);
        const auto intervals=nonmotor_detail::sourceSurfaceIntervals(a.xy(),delta.normalized(),input.area.geometry);
        CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
            return interval.first<=1e-7 && interval.second>=delta.norm()-1e-7;
        }));
        for(std::size_t j=i+2;j<curve->geometry.points.size();++j)
            CHECK_FALSE(segmentsIntersect(a.xy(),b.xy(),curve->geometry.points[j-1].xy(),curve->geometry.points[j].xy(),nullptr));
        for(const auto& obstacle:input.obstacles)
            CHECK(nonmotor_detail::sourceSurfaceIntervals(a.xy(),delta.normalized(),obstacle.geometry).empty());
    }
    const auto nm=ConnectivityMotorLogicFilter(input,false);
    CHECK(output.perf.nonmotor_count==nm.connectivities.size()+1);
    for(const auto& other:output.connectivity_curves)
        if(other.motor_logic==MotorLogicType::NonMotorLogic)CHECK(other.status==CurveStatus::OK);
}


// 局部缺横道的22须沿190/175组骨干生成，25/43沿真实横道；完整挂接继续执行原空间/形态约束。
TEST_CASE("110001165 partial crosswalk Uturns preserve complete nonmotor constraints",
          "[uturn-group][partial-crosswalk][110001165]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216919971_110001165.json");
    auto nonmotor=ConnectivityMotorLogicFilter(input,false);
    auto backbone=NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    const auto failures=findNonMotorBackboneRouteFailures(nonmotor,backbone);
    nonmotor.connectivities.erase(std::remove_if(nonmotor.connectivities.begin(),nonmotor.connectivities.end(),
        [&](const Connectivity& c){return std::any_of(failures.begin(),failures.end(),
            [&](const NonMotorBackboneRouteFailure& f){return f.connectivity_id==c.id;});}),nonmotor.connectivities.end());
    const auto curves=NonMotorConnectivityGenerator().generate(nonmotor,{},backbone);
    REQUIRE(curves.size()==3);
    for (const auto& curve:curves) {
        INFO("connection="<<curve.id<<" reason="<<curve.violation.reason);
        CHECK((std::set<std::string>{"22","25","43"}.count(curve.id)==1));
        CHECK(curve.motor_logic==MotorLogicType::NonMotorLogic);
        CHECK(curve.status==CurveStatus::OK);
        REQUIRE(curve.geometry.points.size()>3);
        CHECK(curve.geometry.points.front()==input.findLane(curve.entry_lane_id)->geometry.points.back());
        CHECK(curve.geometry.points.back()==input.findLane(curve.exit_lane_id)->geometry.points.front());
        CHECK(crossedNonmotorBoundaries(curve.geometry,input.boundaries).empty());
        CHECK(nonmotorBoundaryMinimum(curve.geometry,input.boundaries)>1.0);
        const auto entry=input.entryPtDir(curve.entry_lane_id),exit=input.exitPtDir(curve.exit_lane_id);
        CHECK((curve.geometry.points[1].xy()-curve.geometry.points.front().xy()).normalized().dot(entry.second.normalized())>std::cos(5*DEG2RAD));
        CHECK((curve.geometry.points.back().xy()-curve.geometry.points[curve.geometry.points.size()-2].xy()).normalized().dot(exit.second.normalized())>std::cos(5*DEG2RAD));
        for (size_t i=1;i<curve.geometry.points.size();++i) {
            const Vec2d delta=curve.geometry.points[i].xy()-curve.geometry.points[i-1].xy();
            CHECK(delta.norm()>0.2);
            for (size_t j=i+2;j<curve.geometry.points.size();++j)
                CHECK_FALSE(segmentsIntersect(curve.geometry.points[i-1].xy(),curve.geometry.points[i].xy(),
                    curve.geometry.points[j-1].xy(),curve.geometry.points[j].xy(),nullptr));
            const auto intervals=nonmotor_detail::sourceSurfaceIntervals(curve.geometry.points[i-1].xy(),delta.normalized(),input.area.geometry);
            CHECK(std::any_of(intervals.begin(),intervals.end(),[&](const std::pair<double,double>& interval) {
                return interval.first<=1e-7 && interval.second>=delta.norm()-1e-7;
            }));
            for (const auto& obstacle:input.obstacles) {
                CHECK_FALSE(nonmotor_detail::insideSourceSurface(curve.geometry.points[i].xy(),obstacle.geometry));
                for (size_t j=0;j<obstacle.geometry.outer.size();++j)
                    CHECK_FALSE(segmentsIntersect(curve.geometry.points[i-1].xy(),curve.geometry.points[i].xy(),
                        obstacle.geometry.outer[j].xy(),obstacle.geometry.outer[(j+1)%obstacle.geometry.outer.size()].xy(),nullptr));
            }
        }
        for (const auto& other:curves) if (other.id!=curve.id)
            CHECK(sharedLength(effectiveBody(curve),effectiveBody(other))<1e-6);
        auto fixed=nonmotor;
        fixed.connectivities.erase(std::remove_if(fixed.connectivities.begin(),fixed.connectivities.end(),
            [&](const Connectivity& c){return c.id!=curve.id;}),fixed.connectivities.end());
        REQUIRE(fixed.connectivities.size()==1);
        fixed.connectivities[0].fixed_shape=true;fixed.connectivities[0].geometry=curve.geometry;
        const auto kept=NonMotorConnectivityGenerator().generate(fixed,{},backbone);
        REQUIRE(kept.size()==1);CHECK(kept[0].status==CurveStatus::OK);
        CHECK(kept[0].geometry.points==curve.geometry.points);
        ConnectivityCurve occupied;occupied.id="occupied";occupied.geometry=curve.geometry;
        const auto blocked=NonMotorConnectivityGenerator().generate(fixed,{occupied},backbone);
        REQUIRE(blocked.size()==1);CHECK(blocked[0].status==CurveStatus::Infeasible);
        CHECK(blocked[0].geometry.points==curve.geometry.points);
    }
    IntersectionShapeGenerator generator;IntersectionOutput output;
    const auto started=std::chrono::steady_clock::now();
    REQUIRE(generator.generate(input,output,"./cmake-build-fast/local-uturn-regression/"));
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<15);
    CHECK(output.connectivity_curves.size()==input.connectivities.size());
    CHECK(output.perf.nonmotor_count==3);
    std::set<std::string> ids;
    for (const auto& curve:output.connectivity_curves) {
        CHECK(ids.insert(curve.id).second);
        if (curve.motor_logic==MotorLogicType::NonMotorLogic) {
            CHECK(curve.status==CurveStatus::OK);
            CHECK(crossedNonmotorBoundaries(curve.geometry,input.boundaries).empty());
            CHECK(nonmotorBoundaryMinimum(curve.geometry,input.boundaries)>1.0);
        }
    }
    CHECK(input.crosswalks.size()==4);
}
