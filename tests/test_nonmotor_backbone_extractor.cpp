#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <algorithm>
#include <chrono>
#include <set>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#include "io/iodata_json.h"
#include "nonmotor/nonmotor_backbone_extractor.h"
#include "nonmotor/nonmotor_utils.h"
#include "toolkits/toolkits.h"
#include "curve/curve_utils.h"
#include "utils/filesystem.hpp"
#include "generator/connectivity_generator.h"
#include "optimizer/sdf_field.h"

// 完全无横道时从两侧边线补组骨干，不能依赖边线点序、重复引用或组顺序。
TEST_CASE("No-crosswalk group spines use the outer mouth edges and an inward normal offset",
          "[no-crosswalk][backbone]") {
    using namespace isg;
    IntersectionInput input;
    Lane lane; lane.id = "lane";
    lane.geometry.points = {{0, -12, 2}, {0, -4, 3}};
    lane.left_edge_id = "left"; lane.right_edge_id = "right";
    input.lanes.push_back(lane);
    LaneGroup group; group.id = "approach"; group.role = GroupRole::Entry;
    group.lanes = {lane.id, lane.id};
    group.boundaries = {"right", "middle", "left", "right", "missing"};
    input.lane_groups.push_back(group);
    LaneEdge left; left.id = "left"; left.lineOrder = -1;
    left.geometry.points = {{-3,-11,5},{-3,-5,7}};
    LaneEdge right; right.id = "right"; right.lineOrder = -1;
    right.geometry.points = {{4,-3,9},{4,-12,4}}; // 反序边线，口端存在纵向错位。
    LaneEdge middle; middle.id = "middle";
    middle.geometry.points = {{0,-12,2},{0,-4,3}};
    input.lane_edges = {left,right,middle};
    NonMotorGapOptions options; options.search_radius = 0;
    const auto check = [&](const IntersectionInput& scene, double angle = 0.0,
                           const Vec2d& shift = Vec2d::Zero()) {
        const auto transformed = [&](const Vec2d& p) -> Vec2d {
            return Vec2d(std::cos(angle)*p.x()-std::sin(angle)*p.y(),
                         std::sin(angle)*p.x()+std::cos(angle)*p.y()) + shift;
        };
        const auto bb = NonMotorBackboneExtractor("./cmake-build-fast", options).run(scene);
        REQUIRE(bb.edges.size() == 1);
        CHECK(bb.diagnostics.empty());
        CHECK(bb.edges[0].type == NonMotorBackboneEdgeType::CrosswalkSpine);
        CHECK(bb.edges[0].source_surface_ids == std::vector<std::string>{"group_approach"});
        Vec2d across(7,2); across.normalize();
        const Vec2d normal(-across.y(),across.x());
        const auto& pts = bb.edges[0].geometry.points;
        REQUIRE(pts.size() == 2);
        CHECK((pts[0].xy() - transformed(Vec2d(-3,-5)+2.0*normal)).norm() < 1e-8);
        CHECK((pts[1].xy() - transformed(Vec2d(4,-3)+2.0*normal)).norm() < 1e-8);
        CHECK(pts[0].z() == Catch::Approx(7));
        CHECK(pts[1].z() == Catch::Approx(9));
    };
    check(input);
    for (auto& edge : input.lane_edges) std::reverse(edge.geometry.points.begin(),edge.geometry.points.end());
    std::reverse(input.lane_edges.begin(),input.lane_edges.end());
    input.lane_groups.push_back(group); // 重复组不得多生成骨干。
    check(input);
    input.lane_groups.resize(1);
    input.lane_groups[0].role = GroupRole::Exit;
    std::reverse(input.lanes[0].geometry.points.begin(),input.lanes[0].geometry.points.end());
    check(input); // 退出组沿行驶反向内移，世界坐标结果不变。
    const double angle = 0.73;
    const Vec2d shift(450,-920);
    for (auto& lane : input.lanes) for (auto& p : lane.geometry.points) {
        const Vec2d rotated(std::cos(angle)*p.x()-std::sin(angle)*p.y(),
                            std::sin(angle)*p.x()+std::cos(angle)*p.y());
        p.x() = rotated.x()+shift.x(); p.y() = rotated.y()+shift.y();
    }
    for (auto& edge : input.lane_edges) for (auto& p : edge.geometry.points) {
        const Vec2d rotated(std::cos(angle)*p.x()-std::sin(angle)*p.y(),
                            std::sin(angle)*p.x()+std::cos(angle)*p.y());
        p.x() = rotated.x()+shift.x(); p.y() = rotated.y()+shift.y();
    }
    check(input,angle,shift);
    CHECK(input.crosswalks.empty());
}

TEST_CASE("No-crosswalk fallback skips missing edges and does not supplement a real crosswalk scene",
          "[no-crosswalk][backbone]") {
    using namespace isg;
    IntersectionInput input;
    Lane lane; lane.id = "lane"; lane.geometry.points = {{0,-10},{0,-4}};
    lane.left_edge_id = "edge";
    input.lanes.push_back(lane);
    LaneGroup group; group.id = "g"; group.role = GroupRole::Entry;
    group.lanes = {lane.id}; input.lane_groups.push_back(group);
    LaneEdge edge; edge.id = "edge"; edge.geometry.points = {{-3,-10},{-3,-4}};
    input.lane_edges.push_back(edge);
    auto bb = NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    CHECK(bb.edges.empty());
    REQUIRE(bb.diagnostics.size() == 1);
    CHECK(bb.diagnostics.front().find("missing outer edges") != std::string::npos);
    edge.id = "right"; edge.geometry.points = {{3,-10},{3,-4}};
    input.lane_edges.push_back(edge); input.lanes[0].right_edge_id = edge.id;
    Crosswalk cw; cw.id = "real";
    cw.geometry.outer = {{-4,-3},{4,-3},{4,-1},{-4,-1}};
    input.crosswalks.push_back(cw);
    bb = NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    REQUIRE(bb.edges.size() == 1);
    CHECK(bb.edges[0].source_surface_ids == std::vector<std::string>{"real"});
    CHECK(input.crosswalks.size() == 1);
}

// 局部缺横道仅补非机动掉头关联组；深于2m的组间道路需要增加偏移，真实横道不重复补线。
TEST_CASE("Partial crosswalk Uturn groups use missing mouth spines beyond the intervening road",
          "[partial-crosswalk][uturn-group][backbone]") {
    using namespace isg;
    IntersectionInput input;
    for (bool entry:{true,false}) {
        const double x=entry?-4:4;
        Lane lane;lane.id=entry?"in":"out";lane.motor_lane=MotorLaneType::NonMotorLane;
        lane.geometry.points=entry?std::vector<Vec3d>{{x,-8,2},{x,0,3}}:std::vector<Vec3d>{{x,0,4},{x,-8,5}};
        lane.left_edge_id=lane.id+"-left";lane.right_edge_id=lane.id+"-right";input.lanes.push_back(lane);
        LaneGroup group;group.id=lane.id;group.role=entry?GroupRole::Entry:GroupRole::Exit;group.lanes={lane.id,lane.id};
        input.lane_groups.push_back(group);
        for (bool left:{true,false}) {
            LaneEdge edge;edge.id=left?lane.left_edge_id:lane.right_edge_id;
            const double dx=left?-2:2;edge.geometry.points={{x+dx,-8,6},{x+dx,0,7}};
            input.lane_edges.push_back(edge);
        }
    }
    Connectivity c;c.id="uturn";c.turn_type=ConnTurnType::UTurnLeft;c.motor_lane=MotorLaneType::NonMotorLane;
    c.entry_lane_id="in";c.exit_lane_id="out";c.enterGroupId="in";c.exitGroupId="out";input.connectivities.push_back(c);
    Crosswalk unrelated;unrelated.id="unrelated";unrelated.geometry.outer={{25,0},{30,0},{30,2},{25,2}};
    input.crosswalks.push_back(unrelated);
    NonMotorGapOptions options;options.search_radius=0;
    const auto group_edges=[](const NonMotorBackbone& bb) {
        std::vector<const NonMotorBackboneEdge*> result;
        for (const auto& edge:bb.edges) if (edge.id.find("cw_group_")==0) result.push_back(&edge);
        return result;
    };
    auto nominal=NonMotorBackboneExtractor("./cmake-build-fast",options).run(input);
    REQUIRE(group_edges(nominal).size()==2);
    for (const auto* edge:group_edges(nominal)) for (const auto& p:edge->geometry.points) {
        CHECK(p.y()==Catch::Approx(2));CHECK(p.z()==Catch::Approx(7));
    }
    Boundary road;road.id="median-head";road.type=Boundary::Type::RoadEdge;
    road.geometry.points={{-2,0,7},{-2,3,7},{0,4,7},{2,3,7},{2,0,7}};input.boundaries.push_back(road);
    for (bool reversed:{false,true}) {
        auto scene=input;
        if (reversed) {
            std::reverse(scene.lane_groups.begin(),scene.lane_groups.end());
            std::reverse(scene.lane_edges.begin(),scene.lane_edges.end());
            for (auto& edge:scene.lane_edges) std::reverse(edge.geometry.points.begin(),edge.geometry.points.end());
            std::reverse(scene.boundaries[0].geometry.points.begin(),scene.boundaries[0].geometry.points.end());
        }
        const auto bb=NonMotorBackboneExtractor("./cmake-build-fast",options).run(scene);
        REQUIRE(group_edges(bb).size()==2);
        for (const auto* edge:group_edges(bb)) for (const auto& p:edge->geometry.points)
            CHECK(p.y()==Catch::Approx(4+options.inward_offset+1e-4));
    }
    // 进入组有真实横道时只补退出组，不能移动或复制真实横道；退出角色的射线仍向路口内。
    Crosswalk real;real.id="real-in";real.geometry.outer={{-7,0.5},{-1,0.5},{-1,1.5},{-7,1.5}};
    auto one_missing=input;one_missing.crosswalks.push_back(real);
    const auto partial=NonMotorBackboneExtractor("./cmake-build-fast",options).run(one_missing);
    REQUIRE(group_edges(partial).size()==1);
    CHECK(group_edges(partial)[0]->source_surface_ids==std::vector<std::string>{"group_out"});
    auto ordinary=input;ordinary.connectivities[0].turn_type=ConnTurnType::TurnLeft;
    CHECK(group_edges(NonMotorBackboneExtractor("./cmake-build-fast",options).run(ordinary)).empty());
    ordinary=input;ordinary.connectivities[0].motor_lane=MotorLaneType::MotorLane;
    CHECK(group_edges(NonMotorBackboneExtractor("./cmake-build-fast",options).run(ordinary)).empty());
    auto unbounded=input;unbounded.boundaries[0].geometry.points={{-2,0,7},{-2,30,7},{2,30,7},{2,0,7}};
    const auto rejected=NonMotorBackboneExtractor("./cmake-build-fast",options).run(unbounded);
    CHECK(group_edges(rejected).empty());
    CHECK(std::count_if(rejected.diagnostics.begin(),rejected.diagnostics.end(),[](const std::string& message) {
        return message.find("road front exceeds offset search radius")!=std::string::npos;
    })==2);
    CHECK(input.crosswalks.size()==1);
}

// 真实22两端190/175无横道；25/43关联组已有真实横道，不能补出重复组骨干。
TEST_CASE("216919971 110001165 adds only the missing Uturn 22 group spines",
          "[partial-crosswalk][uturn-group][110001165]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+"/datas/216919971_110001165.json");
    NonMotorGapOptions options;options.search_radius=0;
    const auto bb=NonMotorBackboneExtractor("./cmake-build-fast",options).run(input);
    std::set<std::string> groups;
    for (const auto& edge:bb.edges) for (const auto& source:edge.source_surface_ids)
        if (source.find("group_")==0) groups.insert(source);
    CHECK(groups==std::set<std::string>{"group_190","group_175"});
    for (const auto& edge:bb.edges) if (edge.id.find("cw_group_")==0) {
        REQUIRE(edge.geometry.points.size()==2);
        for (const auto& boundary:input.boundaries) for (size_t j=1;j<boundary.geometry.points.size();++j)
            CHECK_FALSE(segmentsIntersect(edge.geometry.points[0].xy(),edge.geometry.points[1].xy(),
                boundary.geometry.points[j-1].xy(),boundary.geometry.points[j].xy(),nullptr));
    }
    CHECK(input.crosswalks.size()==4);
}

TEST_CASE("216919972 110001174 no-crosswalk fallback builds a connected group backbone",
          "[no-crosswalk][backbone][110001174]") {
    using namespace isg;
    const auto input = IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR)+"/datas/216919972_110001174.json");
    REQUIRE(input.crosswalks.empty());
    const auto started = std::chrono::steady_clock::now();
    const auto bb = NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    const double elapsed_ms = std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-started).count();
    INFO("backbone ms=" << elapsed_ms);
    CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count() < 15);
    REQUIRE_FALSE(bb.edges.empty());
    CHECK(bb.connected_components == 1);
    CHECK(bb.closed);
    CHECK(bb.diagnostics.empty());
    std::set<std::string> sources;
    for (const auto& edge : bb.edges) {
        for (const auto& id : edge.source_surface_ids) sources.insert(id);
        REQUIRE(edge.geometry.points.size() >= 2);
        const auto from = std::find_if(bb.nodes.begin(),bb.nodes.end(),[&](const NonMotorBackboneNode& n) {return n.id == edge.from;});
        const auto to = std::find_if(bb.nodes.begin(),bb.nodes.end(),[&](const NonMotorBackboneNode& n) {return n.id == edge.to;});
        REQUIRE(from != bb.nodes.end()); REQUIRE(to != bb.nodes.end());
        CHECK(edge.geometry.points.front() == from->point);
        CHECK(edge.geometry.points.back() == to->point);
    }
    for (const auto& group : input.lane_groups) CHECK(sources.count("group_"+group.id) == 1);
    CHECK(input.crosswalks.empty());
}

// 外围直行取代202偏移段，其余道路仍保留0.9m偏移形态；反序不改变来源和有效范围。
TEST_CASE("216919972 110001174 perimeter straight replaces the RoadEdge 202 gap",
          "[no-crosswalk][road_gap][straight-gap][110001174]") {
    using namespace isg;
    for (bool reverse_input : {false,true}) {
        auto input = IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
            "/datas/216919972_110001174.json");
        if (reverse_input) {
            std::reverse(input.lane_groups.begin(),input.lane_groups.end());
            std::reverse(input.lanes.begin(),input.lanes.end());
            std::reverse(input.lane_edges.begin(),input.lane_edges.end());
            std::reverse(input.boundaries.begin(),input.boundaries.end());
            for (auto& edge : input.lane_edges) std::reverse(edge.geometry.points.begin(),edge.geometry.points.end());
            for (auto& edge : input.boundaries) std::reverse(edge.geometry.points.begin(),edge.geometry.points.end());
        }
        const auto started = std::chrono::steady_clock::now();
        auto motor=InputNormalizer(ConnectivityMotorLogicFilter(input,true));
        SDFField sdf;
        auto motor_curves=ConnectivityGenerator().generate(motor,sdf);
        ElevationInterpolator(motor_curves,motor);
        const auto source=std::find_if(motor_curves.begin(),motor_curves.end(),[](const ConnectivityCurve& c){return c.id=="3";});
        REQUIRE(source!=motor_curves.end()); REQUIRE(source->status==CurveStatus::OK);
        const auto bb = NonMotorBackboneExtractor("./cmake-build-fast").run(input,motor_curves);
        CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count() < 15);
        CHECK(bb.connected_components == 1);
        CHECK(bb.closed);
        CHECK(bb.diagnostics.empty());
        std::vector<const NonMotorBackboneEdge*> gaps;
        for (const auto& edge : bb.edges) {
            if (edge.id.find("gap_road_") == 0) gaps.push_back(&edge);
            CHECK(edge.id.find("gap_ring_") != 0);
            const auto from = std::find_if(bb.nodes.begin(),bb.nodes.end(),[&](const NonMotorBackboneNode& n) {return n.id==edge.from;});
            const auto to = std::find_if(bb.nodes.begin(),bb.nodes.end(),[&](const NonMotorBackboneNode& n) {return n.id==edge.to;});
            REQUIRE(from != bb.nodes.end()); REQUIRE(to != bb.nodes.end());
            CHECK(edge.geometry.points.front() == from->point);
            CHECK(edge.geometry.points.back() == to->point);
        }
        REQUIRE(gaps.size() == 2);
        const auto straight=std::find_if(bb.edges.begin(),bb.edges.end(),[](const NonMotorBackboneEdge& e) {
            return e.id=="gap_straight_3";
        });
        REQUIRE(straight!=bb.edges.end()); REQUIRE(straight->geometry.points.size()>3);
        CHECK(straight->source_surface_ids.empty());
        double previous=-1;
        for (const auto& p:straight->geometry.points) {
            double nearest=std::numeric_limits<double>::infinity(),station=0,z=0;
            for (size_t i=1;i<source->geometry.points.size();++i) {
                const auto& a=source->geometry.points[i-1]; const auto& b=source->geometry.points[i];
                const auto projection=pointToSegment(p,a,b);
                if (projection.first<nearest) {
                    nearest=projection.first; const double t=projection.second;
                    station=double(i-1)+t; z=a.z()+t*(b.z()-a.z());
                }
            }
            CHECK(nearest<1e-8); CHECK(std::abs(p.z()-z)<1e-8);
            CHECK(station>previous); previous=station;
        }
        Vec2d center = Vec2d::Zero();
        for (const auto& p : input.area.geometry.outer) center += p.xy();
        center /= double(input.area.geometry.outer.size());
        for (const std::string id : {"43100825","43100893"}) {
            const auto road = std::find_if(input.boundaries.begin(),input.boundaries.end(),
                [&](const Boundary& b) {return b.id==id;});
            REQUIRE(road != input.boundaries.end());
            const NonMotorBackboneEdge* selected = nullptr;
            for (const auto* gap : gaps) {
                double length=0, matched=0;
                const auto& pts=gap->geometry.points;
                for (size_t i=1;i<pts.size();++i) {
                    const Vec2d d=pts[i].xy()-pts[i-1].xy(), mid=0.5*(pts[i].xy()+pts[i-1].xy());
                    length+=d.norm();
                    for (size_t j=1;j<road->geometry.points.size();++j) {
                        const Vec2d a=road->geometry.points[j-1].xy(), r=road->geometry.points[j].xy()-a;
                        const double t=(mid-a).dot(r)/r.squaredNorm();
                        const Vec2d delta=mid-(a+t*r);
                        if (t>=-1e-6 && t<=1+1e-6 && std::abs(cross2d(d.normalized(),r.normalized()))<1e-7 &&
                            std::abs(delta.norm()-0.9)<1e-6 && delta.dot(center-(a+t*r))>0) {
                            matched+=d.norm(); break;
                        }
                    }
                }
                if (length>1 && matched>=length-1e-6) selected=gap;
            }
            INFO("RoadEdge="<<id<<" reverse="<<reverse_input);
            REQUIRE(selected != nullptr);
            CHECK(selected->geometry.points.size() > 2);
            // 新增道路段必须完整安全；组横向骨干上的既有车道边线交叉由挂接阶段处理。
            const auto& pts=selected->geometry.points;
            for (size_t i=1;i<pts.size();++i) {
                for (const auto& boundary : input.boundaries)
                    for (size_t j=1;j<boundary.geometry.points.size();++j)
                        CHECK_FALSE(segmentsIntersect(pts[i-1].xy(),pts[i].xy(),
                            boundary.geometry.points[j-1].xy(),boundary.geometry.points[j].xy(),nullptr));
                for (size_t j=i+2;j<pts.size();++j)
                    CHECK_FALSE(segmentsIntersect(pts[i-1].xy(),pts[i].xy(),pts[j-1].xy(),pts[j].xy(),nullptr));
                const auto samples=size_t(std::ceil(dist(pts[i-1],pts[i])/0.2));
                for (size_t s=0;s<=samples;++s) {
                    const auto p=pts[i-1]+double(s)/samples*(pts[i]-pts[i-1]);
                    CHECK(pointInPolygon(p.xy(),input.area.geometry.outer));
                    for (const auto& hole : input.area.geometry.holes) CHECK_FALSE(pointInPolygon(p.xy(),hole));
                    for (const auto& obstacle : input.obstacles) CHECK_FALSE(pointInPolygon(p.xy(),obstacle.geometry.outer));
                }
            }
        }
        CHECK(input.crosswalks.empty());
    }
}

// 外围直行只截取实际来源；没有可用来源或新增空间被阻断时不偷换为道路偏移或历史geometry。
TEST_CASE("straight backbone gaps preserve source bends and reject unavailable or blocked sources",
          "[straight-gap][backbone]") {
    using namespace isg;
    IntersectionInput input;
    input.area.geometry.outer={{-10,-5},{10,-5},{10,25},{-10,25}};
    for (bool entry:{true,false}) {
        Lane lane; lane.id=entry?"in":"out"; lane.motor_lane=MotorLaneType::NonMotorLane;
        lane.geometry.points=entry?std::vector<Vec3d>{{2,-10},{2,-2}}:std::vector<Vec3d>{{2,22},{2,30}};
        lane.left_edge_id=lane.id+"-left";lane.right_edge_id=lane.id+"-right";
        input.lanes.push_back(lane);
        LaneGroup group;group.id=lane.id;group.role=entry?GroupRole::Entry:GroupRole::Exit;group.lanes={lane.id};
        input.lane_groups.push_back(group);
        for (int side:{-1,1}) {
            LaneEdge edge;edge.id=side<0?lane.right_edge_id:lane.left_edge_id;
            edge.geometry.points=entry?std::vector<Vec3d>{{3.0*side,-10},{3.0*side,-2}}
                :std::vector<Vec3d>{{3.0*side,22},{3.0*side,30}};
            input.lane_edges.push_back(edge);
        }
    }
    Connectivity c;c.id="outer";c.entry_lane_id="in";c.exit_lane_id="out";
    c.enterGroupId="in";c.exitGroupId="out";c.turn_type=ConnTurnType::Straight;c.motor_lane=MotorLaneType::NonMotorLane;
    c.geometry.points={{5,-2},{5,22}}; // 历史参考几何不得冒充本次机动生成结果。
    input.connectivities.push_back(c);
    Boundary road;road.id="outer-road";road.type=Boundary::Type::RoadEdge;
    road.geometry.points={{4,-2},{4,22}};input.boundaries.push_back(road);
    ConnectivityCurve source;source.id=c.id;source.entry_lane_id="in";source.exit_lane_id="out";
    source.geometry.points={{2,-2,0},{2,0,1},{1.6,10,2},{2,20,3},{2,22,4}};
    const auto extract=[&](const IntersectionInput& scene,const std::vector<ConnectivityCurve>& sources) {
        return NonMotorBackboneExtractor("./cmake-build-fast").run(scene,sources);
    };
    const auto has_straight=[](const NonMotorBackbone& bb) {
        return std::any_of(bb.edges.begin(),bb.edges.end(),[](const NonMotorBackboneEdge& e){return e.id=="gap_straight_outer";});
    };
    for (bool real_crosswalk:{false,true}) {
        auto scene=input;
        if (real_crosswalk) for (double y:{0,20}) {
            Crosswalk cw;cw.id="cw-"+std::to_string(y);
            cw.geometry.outer={{-3,y-1},{3,y-1},{3,y+1},{-3,y+1}};scene.crosswalks.push_back(cw);
        }
        const auto bb=extract(scene,{source});
        REQUIRE(has_straight(bb));
        const auto gap=std::find_if(bb.edges.begin(),bb.edges.end(),[](const NonMotorBackboneEdge& e){return e.id=="gap_straight_outer";});
        REQUIRE(gap!=bb.edges.end());
        auto points=gap->geometry.points;
        if (points.front().y()>points.back().y()) std::reverse(points.begin(),points.end());
        INFO("real="<<real_crosswalk<<" first="<<points.front().xy().transpose()<<" last="<<points.back().xy().transpose());
        REQUIRE(points.size()==3);
        const std::vector<Vec3d> expected={{2,0,1},{1.6,10,2},{2,20,3}};
        for (size_t i=0;i<points.size();++i) CHECK((points[i]-expected[i]).norm()<1e-8);
        CHECK(gap->source_surface_ids.empty());
        CHECK(bb.connected_components==1); CHECK(bb.closed);
    }
    for (int blocked:{0,1,2,3,4}) {
        auto scene=input;auto sources=std::vector<ConnectivityCurve>{source};
        if (blocked==0) sources.clear();
        if (blocked==1) {sources[0].status=CurveStatus::Infeasible;sources[0].violation.reason="blocked source";}
        if (blocked==2) {Boundary barrier;barrier.geometry.points={{2,10},{-1,10}};scene.boundaries.push_back(barrier);}
        if (blocked==3) {Obstacle obstacle;obstacle.geometry.outer={{1.4,9.9},{1.8,9.9},{1.8,10.1},{1.4,10.1}};scene.obstacles.push_back(obstacle);}
        if (blocked==4) scene.area.geometry.holes.push_back({{1.4,9.9},{1.8,9.9},{1.8,10.1},{1.4,10.1}});
        const auto bb=extract(scene,sources);
        CHECK_FALSE(has_straight(bb));
        CHECK(std::none_of(bb.edges.begin(),bb.edges.end(),[](const NonMotorBackboneEdge& e){return e.id.find("gap_road_")==0;}));
        CHECK_FALSE(bb.diagnostics.empty());
    }
    auto audited=source;audited.status=CurveStatus::Degraded;audited.violation.reason="nonmotor clearance conflict: reserved";
    CHECK(has_straight(extract(input,{audited})));
    audited.violation.reason+="; ordinary shape violation";
    CHECK_FALSE(has_straight(extract(input,{audited})));
    // 本策略暂不适用于提右：任一端有提右标记时，显式提供同一来源也不能启用替换。
    for (size_t endpoint:{size_t(0),size_t(1)}) {
        auto yield=input;yield.lanes[endpoint].attrs["CON_NUM"]="1";
        const auto bb=extract(yield,{source});
        CHECK_FALSE(has_straight(bb));CHECK(bb.straight_gap_sources.empty());
    }
}

// 既有横向组骨干穿车道边线不应否决道路；新增Gap及骨干延长仍必须避Boundary、障碍和fence洞。
TEST_CASE("No-crosswalk road gap validates newly added spine extensions and barriers",
          "[no-crosswalk][road_gap]") {
    using namespace isg;
    IntersectionInput input;
    input.area.geometry.outer={{-10,-5},{10,-5},{10,25},{-10,25}};
    for (bool entry : {true,false}) {
        Lane lane; lane.id=entry?"in":"out";
        lane.geometry.points=entry?std::vector<Vec3d>{{0,-10},{0,-2}}:std::vector<Vec3d>{{0,22},{0,30}};
        lane.left_edge_id=lane.id+"-left"; lane.right_edge_id=lane.id+"-right";
        input.lanes.push_back(lane);
        LaneGroup group; group.id=lane.id; group.role=entry?GroupRole::Entry:GroupRole::Exit;
        group.lanes={lane.id}; input.lane_groups.push_back(group);
        for (int side : {-1,1}) {
            LaneEdge edge; edge.id=side<0?lane.left_edge_id:lane.right_edge_id;
            edge.geometry.points=entry?std::vector<Vec3d>{{3.0*side,-10},{3.0*side,-2}}
                                      :std::vector<Vec3d>{{3.0*side,22},{3.0*side,30}};
            input.lane_edges.push_back(edge);
        }
    }
    Boundary road; road.id="road"; road.type=Boundary::Type::RoadEdge;
    road.geometry.points={{-4,-2},{-4,22}}; input.boundaries.push_back(road);
    Boundary inherited; inherited.id="lane-divider"; inherited.type=Boundary::Type::Other;
    inherited.geometry.points={{0,-1},{0,1}}; input.boundaries.push_back(inherited);
    const auto count_roads = [&](const IntersectionInput& scene) {
        const auto bb=NonMotorBackboneExtractor("./cmake-build-fast").run(scene);
        return std::count_if(bb.edges.begin(),bb.edges.end(),[](const NonMotorBackboneEdge& e) {
            return e.id.find("gap_road_")==0;
        });
    };
    CHECK(count_roads(input)==1);
    // 内偏移后道路位于x=-3.1；组骨干需从x=-3向外延长0.1m。以下只阻断该延长段，
    // 与道路Gap本身相离，验证不能漏验新增骨干范围。
    const std::vector<Vec3d> block={{-3.07,-0.01},{-3.04,-0.01},{-3.04,0.01},{-3.07,0.01}};
    auto with_boundary=input;
    Boundary barrier; barrier.id="new-extension-barrier"; barrier.type=Boundary::Type::Other;
    barrier.geometry.points={{-3.055,-0.05},{-3.055,0.05}};
    with_boundary.boundaries.push_back(barrier);
    CHECK(count_roads(with_boundary)==0);
    auto with_obstacle=input; Obstacle obstacle; obstacle.geometry.outer=block;
    with_obstacle.obstacles.push_back(obstacle);
    CHECK(count_roads(with_obstacle)==0);
    auto with_hole=input; with_hole.area.geometry.holes.push_back(block);
    CHECK(count_roads(with_hole)==0);
    auto gap_blocked=input; barrier.geometry.points={{-3.2,10},{-3.0,10}};
    gap_blocked.boundaries.push_back(barrier);
    CHECK(count_roads(gap_blocked)==0);
}

namespace {

/// 构造由两个端点定义的三维车道中心线，供非机动车骨干提取测试使用。
/// @param id 车道 ID。
/// @param a 车道几何起点的平面坐标。
/// @param b 车道几何终点的平面坐标。
/// @return 高程为零、几何点为 a 到 b 的车道。
isg::Lane lane(const std::string& id, const isg::Vec2d& a, const isg::Vec2d& b) {
    isg::Lane result;
    result.id = id;
    result.geometry.points.push_back(isg::Vec3d(a, 0.0));
    result.geometry.points.push_back(isg::Vec3d(b, 0.0));
    return result;
}

/// 创建一个按逆时针顶点顺序描述的闭合矩形面。
/// @param xmin 矩形最小 X 坐标。
/// @param ymin 矩形最小 Y 坐标。
/// @param xmax 矩形最大 X 坐标。
/// @param ymax 矩形最大 Y 坐标。
/// @return 外环四个顶点高程均为零的矩形多边形。
isg::Polygon2d rectangle(double xmin, double ymin, double xmax, double ymax) {
    isg::Polygon2d result;
    result.outer = {isg::Vec3d(xmin, ymin, 0.0), isg::Vec3d(xmax, ymin, 0.0),
                    isg::Vec3d(xmax, ymax, 0.0), isg::Vec3d(xmin, ymax, 0.0)};
    return result;
}

/// 构造沿 y=x 方向布置的窄矩形，便于测试斜向横道骨干线。
/// @param center_x 矩形中心 X 坐标。
/// @param center_y 矩形中心 Y 坐标。
/// @return 长轴沿 y=x 的四边形面。
isg::Polygon2d diagonalRectangle(double center_x, double center_y) {
    isg::Polygon2d result;
    result.outer = {isg::Vec3d(center_x - 2.9, center_y - 3.3, 0.0),
                    isg::Vec3d(center_x + 3.1, center_y + 2.7, 0.0),
                    isg::Vec3d(center_x + 2.9, center_y + 3.3, 0.0),
                    isg::Vec3d(center_x - 3.1, center_y - 2.7, 0.0)};
    return result;
}

/// 构造给定中心、方向及半长的窄矩形，长轴用于产生测试横道骨干线。
isg::Polygon2d orientedRectangle(const isg::Vec2d& center, const isg::Vec2d& direction,
                                 double half_length) {
    const isg::Vec2d along = direction.normalized() * half_length;
    const isg::Vec2d across(-direction.normalized().y() * 0.2,
                             direction.normalized().x() * 0.2);
    isg::Polygon2d result;
    result.outer = {isg::Vec3d(center - along - across, 0),
                    isg::Vec3d(center + along - across, 0),
                    isg::Vec3d(center + along + across, 0),
                    isg::Vec3d(center - along + across, 0)};
    return result;
}

/// 向测试输入中添加一组进入/退出车道及其直行连通关系。
/// @param input 接收测试车道组、车道和连通关系的路口输入对象。
/// @param entry_id 进入车道 ID。
/// @param exit_id 退出车道 ID。
/// @param x 两条车道中心线共用的 X 坐标。
void addStraightPair(isg::IntersectionInput& input, const std::string& entry_id,
                     const std::string& exit_id, double x) {
    input.lanes.push_back(lane(entry_id, isg::Vec2d(x, -20), isg::Vec2d(x, -5)));
    input.lanes.push_back(lane(exit_id, isg::Vec2d(x, 5), isg::Vec2d(x, 20)));
    isg::LaneGroup entry;
    entry.id = entry_id + "_group";
    entry.role = isg::GroupRole::Entry;
    entry.lanes.push_back(entry_id);
    input.lane_groups.push_back(entry);
    isg::LaneGroup exit;
    exit.id = exit_id + "_group";
    exit.role = isg::GroupRole::Exit;
    exit.lanes.push_back(exit_id);
    input.lane_groups.push_back(exit);
    isg::Connectivity connection;
    connection.id = entry_id + "_straight";
    connection.entry_lane_id = entry_id;
    connection.exit_lane_id = exit_id;
    connection.turn_type = isg::ConnTurnType::Straight;
    input.connectivities.push_back(connection);
}

/// 向测试输入中添加一组沿 X 方向通行的直行进入/退出车道。
/// @param input 接收测试车道组、车道和连通关系的路口输入对象。
/// @param entry_id 进入车道 ID。
/// @param exit_id 退出车道 ID。
/// @param y 两条车道中心线共用的 Y 坐标。
void addHorizontalStraightPair(isg::IntersectionInput& input, const std::string& entry_id,
                               const std::string& exit_id, double y) {
    input.lanes.push_back(lane(entry_id, isg::Vec2d(-20, y), isg::Vec2d(-5, y)));
    input.lanes.push_back(lane(exit_id, isg::Vec2d(5, y), isg::Vec2d(20, y)));
    isg::LaneGroup entry;
    entry.id = entry_id + "_group";
    entry.role = isg::GroupRole::Entry;
    entry.lanes.push_back(entry_id);
    input.lane_groups.push_back(entry);
    isg::LaneGroup exit;
    exit.id = exit_id + "_group";
    exit.role = isg::GroupRole::Exit;
    exit.lanes.push_back(exit_id);
    input.lane_groups.push_back(exit);
    isg::Connectivity connection;
    connection.id = entry_id + "_straight";
    connection.entry_lane_id = entry_id;
    connection.exit_lane_id = exit_id;
    connection.turn_type = isg::ConnTurnType::Straight;
    input.connectivities.push_back(connection);
}

/// 添加一个指定进入/退出角色及固定北向切向的直行车道组。
void addRoleDirection(isg::IntersectionInput& input, const std::string& id,
                      isg::GroupRole role, double endpoint_y, double direction_sign = 1.0) {
    const isg::Vec2d direction(0, direction_sign);
    const isg::Vec2d endpoint(0, endpoint_y);
    const isg::Vec2d a = role == isg::GroupRole::Entry
                             ? endpoint - 10.0 * direction : endpoint;
    const isg::Vec2d b = role == isg::GroupRole::Entry
                             ? endpoint : endpoint + 10.0 * direction;
    input.lanes.push_back(lane(id, a, b));
    isg::LaneGroup group;
    group.id = id + "_group";
    group.role = role;
    group.lanes.push_back(id);
    input.lane_groups.push_back(group);
    isg::Connectivity connection;
    connection.id = id + "_straight";
    connection.entry_lane_id = id;
    connection.exit_lane_id = id;
    connection.turn_type = isg::ConnTurnType::Straight;
    input.connectivities.push_back(connection);
}

/// 返回线段首尾点按指定方向观察时的有符号侧向关系。
double orientedSide(const isg::NonMotorBackboneEdge& edge, const isg::Vec2d& group_direction) {
    const isg::Vec2d first_from_last = edge.geometry.points.front().xy() -
                                       edge.geometry.points.back().xy();
    const isg::Vec2d direction = group_direction.normalized();
    return direction.x() * first_from_last.y() - direction.y() * first_from_last.x();
}

bool hasEndpoint(const isg::NonMotorBackboneEdge& edge, const isg::Vec2d& point) {
    return (edge.geometry.points.front().xy() - point).norm() < 1e-7 ||
           (edge.geometry.points.back().xy() - point).norm() < 1e-7;
}

/// 按边 ID 中包含的来源骨干 ID 查找原始边或平滑合并后的 Composite 边。
const isg::NonMotorBackboneEdge* edgeContainingId(
    const isg::NonMotorBackbone& backbone, const std::string& id_part) {
    const auto found = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [&](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find(id_part) != std::string::npos;
        });
    return found == backbone.edges.end() ? nullptr : &*found;
}

/// 统计包含指定来源 ID 的原始或 Composite 骨干边数量。
size_t countEdgesContainingId(const isg::NonMotorBackbone& backbone,
                              const std::string& id_part) {
    return static_cast<size_t>(std::count_if(backbone.edges.begin(), backbone.edges.end(),
        [&](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find(id_part) != std::string::npos;
        }));
}

}  // namespace

// 横道面覆盖道路转角时，最短桥段会丢掉靠近骨干的弯折；补一次真实道路锚点路径，
// 保持原3m端点调整上限、0.9m内偏移、公共节点和完整空间门禁，禁止直接补环代替。
TEST_CASE("110001175 keeps road turns between crosswalks 704 352 and 286",
          "[road_gap][110001175]") {
    using namespace isg;
    std::vector<std::vector<Vec3d>> reference;
    for (bool reverse_input : {false,true}) {
        auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
            "/datas/216919972_110001175.json");
        if (reverse_input) {
            std::reverse(input.crosswalks.begin(),input.crosswalks.end());
            std::reverse(input.boundaries.begin(),input.boundaries.end());
            std::reverse(input.lane_groups.begin(),input.lane_groups.end());
            std::reverse(input.lanes.begin(),input.lanes.end());
            for (auto& b:input.boundaries) std::reverse(b.geometry.points.begin(),b.geometry.points.end());
        }
        NonMotorGapOptions disabled; disabled.search_radius=0;
        const auto before=NonMotorBackboneExtractor("./cmake-build-fast",disabled).run(input);
        const auto start=std::chrono::steady_clock::now();
        const auto bb=NonMotorBackboneExtractor("./cmake-build-fast").run(input);
        CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<15);
        CHECK(bb.connected_components==1); CHECK(bb.closed); CHECK(bb.diagnostics.empty());
        Vec2d center=Vec2d::Zero();
        for (const auto& p:input.area.geometry.outer) center+=p.xy();
        center/=double(input.area.geometry.outer.size());
        size_t pair_index=0;
        for (const auto& ids:std::vector<std::vector<std::string>>{
            {"110000704","110000352","117"},{"110000352","110000286","95"}}) {
            const auto* first=edgeContainingId(bb,"cw_"+ids[0]+"_spine");
            const auto* second=edgeContainingId(bb,"cw_"+ids[1]+"_spine");
            const auto* original_first=edgeContainingId(before,"cw_"+ids[0]+"_spine");
            const auto* original_second=edgeContainingId(before,"cw_"+ids[1]+"_spine");
            REQUIRE(first); REQUIRE(second); REQUIRE(original_first); REQUIRE(original_second);
            const auto gap=std::find_if(bb.edges.begin(),bb.edges.end(),[&](const NonMotorBackboneEdge& e) {
                return e.id.find("gap_road_")==0 && e.from==first->to && e.to==second->from;
            });
            INFO("RoadEdge="<<ids[2]<<" reverse="<<reverse_input);
            REQUIRE(gap!=bb.edges.end());
            const auto& pts=gap->geometry.points;
            REQUIRE(pts.size()>=5);
            CHECK(pts.front()==first->geometry.points.back()); CHECK(pts.back()==second->geometry.points.front());
            CHECK(dist(pts.front(),original_first->geometry.points.back())<=3.0);
            CHECK(dist(pts.back(),original_second->geometry.points.front())<=3.0);
            const auto road=std::find_if(input.boundaries.begin(),input.boundaries.end(),[&](const Boundary& b) {return b.id==ids[2];});
            REQUIRE(road!=input.boundaries.end());
            for (size_t i=1;i<pts.size();++i) {
                const Vec2d mid=0.5*(pts[i-1].xy()+pts[i].xy()), d=pts[i].xy()-pts[i-1].xy();
                bool inward_parallel=false;
                for (size_t j=1;j<road->geometry.points.size();++j) {
                    const Vec2d a=road->geometry.points[j-1].xy(), r=road->geometry.points[j].xy()-a;
                    const double t=(mid-a).dot(r)/r.squaredNorm();
                    const Vec2d delta=mid-(a+t*r);
                    if (t>=-1e-7 && t<=1+1e-7 && std::abs(cross2d(d.normalized(),r.normalized()))<1e-7 &&
                        std::abs(delta.norm()-0.9)<1e-7 && delta.dot(center-(a+t*r))>0) inward_parallel=true;
                }
                CHECK(inward_parallel);
                for (const auto& boundary:input.boundaries)
                    for (size_t j=1;j<boundary.geometry.points.size();++j)
                        CHECK_FALSE(segmentsIntersect(pts[i-1].xy(),pts[i].xy(),
                            boundary.geometry.points[j-1].xy(),boundary.geometry.points[j].xy(),nullptr));
                for (size_t j=i+2;j<pts.size();++j)
                    CHECK_FALSE(segmentsIntersect(pts[i-1].xy(),pts[i].xy(),pts[j-1].xy(),pts[j].xy(),nullptr));
                const auto samples=size_t(std::ceil(dist(pts[i-1],pts[i])/0.2));
                for (size_t s=0;s<=samples;++s) {
                    const auto p=pts[i-1]+double(s)/samples*(pts[i]-pts[i-1]);
                    CHECK(pointInPolygon(p.xy(),input.area.geometry.outer));
                    for (const auto& hole:input.area.geometry.holes) CHECK_FALSE(pointInPolygon(p.xy(),hole));
                }
            }
            if (!reverse_input) reference.push_back(pts);
            else {
                REQUIRE(pts.size()==reference[pair_index].size());
                for (size_t i=0;i<pts.size();++i) CHECK(dist(pts[i],reference[pair_index][i])<1e-7);
            }
            ++pair_index;
        }
        for (const auto& e:bb.edges) {
            CHECK(e.id.find("gap_ring_")!=0);
            for (const auto& n:bb.nodes) {
                if (n.id==e.from) CHECK(n.point==e.geometry.points.front());
                if (n.id==e.to) CHECK(n.point==e.geometry.points.back());
            }
        }
    }
}

// 道路锚点补候选必须服从同一物理约束；不能因为最短桥段失败就跳过新增范围验收。
TEST_CASE("110001175 anchored road gaps still reject barriers obstacles and fence holes",
          "[road_gap][110001175]") {
    using namespace isg;
    const auto input=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216919972_110001175.json");
    const auto baseline=NonMotorBackboneExtractor("./cmake-build-fast").run(input);
    for (const auto& ids:std::vector<std::vector<std::string>>{
        {"110000704","110000352"},{"110000352","110000286"}}) {
        const auto* first=edgeContainingId(baseline,"cw_"+ids[0]+"_spine");
        const auto* second=edgeContainingId(baseline,"cw_"+ids[1]+"_spine");
        REQUIRE(first); REQUIRE(second);
        const auto gap=std::find_if(baseline.edges.begin(),baseline.edges.end(),[&](const NonMotorBackboneEdge& e) {
            return e.id.find("gap_road_")==0 && e.from==first->to && e.to==second->from;
        });
        REQUIRE(gap!=baseline.edges.end()); REQUIRE(gap->geometry.points.size()>=5);
        const auto& pts=gap->geometry.points;
        const Vec2d mid=0.5*(pts[2].xy()+pts[3].xy()), along=(pts[3].xy()-pts[2].xy()).normalized();
        const Vec2d normal(-along.y(),along.x());
        for (int kind:{0,1,2}) {
            auto blocked=input;
            if (kind==0) {
                Boundary wall; wall.id="anchored-road-blocker"; wall.type=Boundary::Type::Other;
                wall.geometry.points={Vec3d(mid-0.15*normal,0),Vec3d(mid+0.15*normal,0)};
                blocked.boundaries.push_back(wall);
            } else {
                Polygon2d box;
                box.outer={Vec3d(mid+0.1*normal+0.1*along,0),Vec3d(mid-0.1*normal+0.1*along,0),
                           Vec3d(mid-0.1*normal-0.1*along,0),Vec3d(mid+0.1*normal-0.1*along,0)};
                if (kind==1) {Obstacle obstacle; obstacle.geometry=box; blocked.obstacles.push_back(obstacle);}
                else blocked.area.geometry.holes.push_back(box.outer);
            }
            const auto bb=NonMotorBackboneExtractor("./cmake-build-fast").run(blocked);
            const auto* from=edgeContainingId(bb,"cw_"+ids[0]+"_spine");
            const auto* to=edgeContainingId(bb,"cw_"+ids[1]+"_spine");
            REQUIRE(from); REQUIRE(to);
            INFO("pair="<<ids[0]<<"/"<<ids[1]<<" blocker="<<kind);
            CHECK(std::none_of(bb.edges.begin(),bb.edges.end(),[&](const NonMotorBackboneEdge& e) {
                return e.id.find("gap_road_")==0 && e.from==from->to && e.to==to->from;
            }));
        }
    }
}

// 回归覆盖 toolkits 与提取器共同链接时的车道方向样本类型隔离，并核对射线定向结果。
TEST_CASE("NonMotorBackboneExtractor builds a crosswalk spine from straight rays",
          "[crosswalk][odr-regression]") {
    isg::IntersectionInput input;
    input.id = "crosswalk";
    addStraightPair(input, "e_left", "x_left", -1.0);
    addStraightPair(input, "e_right", "x_right", 1.0);
    isg::Crosswalk crosswalk;
    crosswalk.id = "cw";
    crosswalk.geometry = rectangle(-2.0, -1.0, 2.0, 1.0);
    // 故意与车道垂向冲突，确认骨干方向由直行车道射线中点确定。
    crosswalk.crossing_direction = isg::Vec2d(1, 0);
    input.crosswalks.push_back(crosswalk);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    REQUIRE(backbone.edges.size() == 1);
    REQUIRE(backbone.edges.front().type == isg::NonMotorBackboneEdgeType::CrosswalkSpine);
    REQUIRE(backbone.edges.front().geometry.points.size() == 2);
    CHECK(std::min(backbone.edges.front().geometry.points.front().x(),
                   backbone.edges.front().geometry.points.back().x()) == Catch::Approx(-2.0));
    CHECK(std::max(backbone.edges.front().geometry.points.front().x(),
                   backbone.edges.front().geometry.points.back().x()) == Catch::Approx(2.0));
    CHECK(backbone.edges.front().geometry.points.front().y() == Catch::Approx(0.0));
    CHECK(backbone.edges.front().geometry.points.back().y() == Catch::Approx(0.0));
}

// 验证进入组与退出组分别按矢量左侧、右侧约定统一横道骨干首尾点。
TEST_CASE("NonMotorBackboneExtractor orients crosswalk spines by lane group role") {
    for (isg::GroupRole role : {isg::GroupRole::Entry, isg::GroupRole::Exit}) {
        for (double direction_sign : {-1.0, 1.0}) {
            isg::IntersectionInput input;
            input.id = role == isg::GroupRole::Entry ? "entry_oriented_cw" : "exit_oriented_cw";
            isg::Crosswalk crosswalk;
            crosswalk.id = "cw";
            crosswalk.geometry = rectangle(-2, -1, 2, 1);
            input.crosswalks.push_back(crosswalk);
            const double endpoint_y = (role == isg::GroupRole::Entry ? -5.0 : 5.0) * direction_sign;
            addRoleDirection(input, "lane", role, endpoint_y, direction_sign);

            const auto backbone = isg::NonMotorBackboneExtractor().run(input);
            REQUIRE(backbone.edges.size() == 1);
            const double side = orientedSide(backbone.edges.front(), isg::Vec2d(0, direction_sign));
            if (role == isg::GroupRole::Entry) CHECK(side > 0.0);
            else CHECK(side < 0.0);
        }
    }
}

// 验证只有转弯车道时仍用组角色定向，且首尾不受横道外环顶点绕向影响。
TEST_CASE("NonMotorBackboneExtractor orients crosswalks without straight lanes") {
    for (isg::GroupRole role : {isg::GroupRole::Entry, isg::GroupRole::Exit}) {
        for (double direction_sign : {-1.0, 1.0}) {
            for (bool reverse_ring : {false, true}) {
                isg::IntersectionInput input;
                input.id = "turn_only_oriented_cw";
                isg::Crosswalk crosswalk;
                crosswalk.id = "cw";
                crosswalk.geometry = rectangle(-2, -1, 2, 1);
                if (reverse_ring)
                    std::reverse(crosswalk.geometry.outer.begin(), crosswalk.geometry.outer.end());
                input.crosswalks.push_back(crosswalk);
                const double endpoint_y =
                    (role == isg::GroupRole::Entry ? -5.0 : 5.0) * direction_sign;
                addRoleDirection(input, "lane", role, endpoint_y, direction_sign);
                input.connectivities.front().turn_type = isg::ConnTurnType::TurnLeft;

                const auto backbone = isg::NonMotorBackboneExtractor().run(input);
                REQUIRE(backbone.edges.size() == 1);
                const auto& spine = backbone.edges.front();
                const double side = orientedSide(spine, isg::Vec2d(0, direction_sign));
                if (role == isg::GroupRole::Entry) CHECK(side > 0.0);
                else CHECK(side < 0.0);
                CHECK(hasEndpoint(spine, isg::Vec2d(-2.0, 0.0)));
                CHECK(hasEndpoint(spine, isg::Vec2d(2.0, 0.0)));
            }
        }
    }
}

// 验证直行基准优先于转弯候选；回退时排除延长线不穿横道或不近似垂直的邻路车道。
TEST_CASE("NonMotorBackboneExtractor filters fallback orientation candidates") {
    isg::IntersectionInput input;
    input.id = "filtered_orientation_basis";
    isg::Crosswalk crosswalk;
    crosswalk.id = "cw";
    crosswalk.geometry = rectangle(-2, -1, 2, 1);
    input.crosswalks.push_back(crosswalk);
    addRoleDirection(input, "valid_exit", isg::GroupRole::Exit, 5.0);

    SECTION("valid straight group has priority") {
        addRoleDirection(input, "turning_entry", isg::GroupRole::Entry, -2.0);
        input.connectivities.back().turn_type = isg::ConnTurnType::TurnLeft;
    }
    SECTION("turn-only fallback ignores irrelevant nearby groups") {
        input.connectivities.front().turn_type = isg::ConnTurnType::TurnRight;
        input.lanes.push_back(lane("misses_surface", isg::Vec2d(3, -10), isg::Vec2d(3, 0)));
        isg::LaneGroup missed;
        missed.id = "missed_group";
        missed.role = isg::GroupRole::Entry;
        missed.lanes.push_back("misses_surface");
        input.lane_groups.push_back(missed);
        input.lanes.push_back(lane("along_spine", isg::Vec2d(-10, -1), isg::Vec2d(0, 0)));
        isg::LaneGroup parallel;
        parallel.id = "parallel_group";
        parallel.role = isg::GroupRole::Entry;
        parallel.lanes.push_back("along_spine");
        input.lane_groups.push_back(parallel);
    }

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    REQUIRE(backbone.edges.size() == 1);
    CHECK(orientedSide(backbone.edges.front(), isg::Vec2d(0, 1)) < 0.0);
    CHECK(hasEndpoint(backbone.edges.front(), isg::Vec2d(-2.0, 0.0)));
    CHECK(hasEndpoint(backbone.edges.front(), isg::Vec2d(2.0, 0.0)));
}

// T 形路口横道110000601附近没有直行连通；使用进入/退出组统一方向，端点随后接入道路Gap公共点。
TEST_CASE("NonMotorBackboneExtractor orients crosswalk 110000601 in the T junction") {
    const std::string path = std::string(PROJECT_ROOT_DIR) +
                             "/datas/216798546_110003457.json";
    for (bool reverse_input : {false, true}) {
        isg::IntersectionInput input = isg::IntersectionIO::loadFromFile(path);
        if (reverse_input) {
            for (auto& crosswalk : input.crosswalks)
                std::reverse(crosswalk.geometry.outer.begin(), crosswalk.geometry.outer.end());
            std::reverse(input.lane_groups.begin(), input.lane_groups.end());
        }
        const auto backbone = isg::NonMotorBackboneExtractor().run(input);
        const auto* spine = edgeContainingId(backbone, "cw_110000601_spine");
        REQUIRE(spine != nullptr);
        REQUIRE(spine->geometry.points.size() == 2);
        CHECK(backbone.closed);
        CHECK(backbone.ring_edges.size() == 6);
        CHECK(backbone.branch_edges.empty());
        // 进入组向东，首点应在北侧；退出组向西，首点应在右侧（同为北侧）。
        CHECK(orientedSide(*spine, input.entryPtDir("43106113").second) > 0.0);
        CHECK(orientedSide(*spine, input.exitPtDir("43106024").second) < 0.0);
        // 左侧两段道路Gap仍为0.9米内移线；右侧外围直行39不改变本横道的公共点。
        CHECK((spine->geometry.points.front().xy() -
               isg::Vec2d(-21.6942217829, 14.2306013037)).norm() < 1e-7);
        CHECK((spine->geometry.points.back().xy() -
               isg::Vec2d(-32.7433199376, -17.6723321047)).norm() < 1e-7);
        CHECK(spine->geometry.points.front().z() == Catch::Approx(446.785581821));
        CHECK(spine->geometry.points.back().z() == Catch::Approx(446.671696357));
    }
}

// 110003457 的外围直行39取代43247810偏移段；其余两段长道路仍保留真实偏移形态，
// 不能因端点距离较长、中段远离端点或合法公共接触而退化为gap_ring直线。
TEST_CASE("NonMotorBackboneExtractor combines perimeter straight and long road gaps in 110003457",
          "[straight-gap][road_gap]") {
    const auto input = isg::IntersectionIO::loadFromFile(
        std::string(PROJECT_ROOT_DIR) + "/datas/216798546_110003457.json");
    const auto backbone = isg::NonMotorBackboneExtractor(
        std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug").run(input);
    std::vector<const isg::NonMotorBackboneEdge*> road_gaps;
    for (const auto& edge : backbone.edges)
        if (edge.id.find("gap_road_") == 0) road_gaps.push_back(&edge);
    REQUIRE(road_gaps.size() == 2);
    CHECK(backbone.connected_components == 1);
    CHECK(backbone.closed);
    CHECK(backbone.edges.size() == 6);
    CHECK(backbone.diagnostics.empty());
    for (const auto* boundary_id : {"43102449", "288"}) {
        const auto boundary = std::find_if(input.boundaries.begin(), input.boundaries.end(),
            [&](const isg::Boundary& value) { return value.id == boundary_id; });
        REQUIRE(boundary != input.boundaries.end());
        double nearest_gap = std::numeric_limits<double>::infinity();
        for (const auto* gap : road_gaps) {
            for (size_t i = 1; i < gap->geometry.points.size(); ++i) {
                const auto midpoint = 0.5 * (gap->geometry.points[i - 1] + gap->geometry.points[i]);
                for (size_t j = 1; j < boundary->geometry.points.size(); ++j)
                    nearest_gap = std::min(nearest_gap,
                        isg::pointToSegment(midpoint, boundary->geometry.points[j - 1],
                                            boundary->geometry.points[j]).first);
            }
        }
        INFO("road edge=" << boundary_id << " nearest inward gap distance=" << nearest_gap);
        CHECK(nearest_gap == Catch::Approx(0.9).margin(0.08));
    }
    const auto* straight = edgeContainingId(backbone, "gap_straight_39");
    REQUIRE(straight != nullptr);
    REQUIRE(straight->geometry.points.size() > 2);
    REQUIRE(backbone.straight_gap_sources.size() == 1);
    const auto& source = backbone.straight_gap_sources.front();
    REQUIRE(source.id == "39");
    REQUIRE(source.status == isg::CurveStatus::OK);
    double previous = -1;
    // 使用本次机动来源的有限截取段，逐点核实来源、Z和沿线顺序，不能只改Gap名称。
    for (const auto& point : straight->geometry.points) {
        double nearest = std::numeric_limits<double>::infinity(), station = 0, z = 0;
        for (size_t i = 1; i < source.geometry.points.size(); ++i) {
            const auto& a = source.geometry.points[i - 1];
            const auto& b = source.geometry.points[i];
            const auto projection = isg::pointToSegment(point, a, b);
            if (projection.first < nearest) {
                nearest = projection.first;
                station = double(i - 1) + projection.second;
                z = a.z() + projection.second * (b.z() - a.z());
            }
        }
        CHECK(nearest < 1e-8);
        CHECK(std::abs(point.z() - z) < 1e-8);
        CHECK(station > previous);
        previous = station;
    }
    const auto* from = edgeContainingId(backbone, "cw_110002691_spine");
    const auto* to = edgeContainingId(backbone, "cw_110000202_spine");
    REQUIRE(from != nullptr);
    REQUIRE(to != nullptr);
    CHECK(straight->from == from->to);
    CHECK(straight->to == to->from);
    CHECK(straight->geometry.points.front() == from->geometry.points.back());
    CHECK(straight->geometry.points.back() == to->geometry.points.front());
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_ring_") == 0; }));
}

// 凹形43101034的局部支撑线会把中心置于反侧，但实际偏移段安全；必须使用道路Gap并避免从cw079另一端补环。
TEST_CASE("NonMotorBackboneExtractor follows concave road 43101034 without a redundant ring", "[gap_216919975]") {
    std::vector<isg::Vec3d> reference_gap;
    for (bool reverse_input : {false, true}) {
        auto input = isg::IntersectionIO::loadFromFile(
            std::string(PROJECT_ROOT_DIR) + "/datas/216919975_100001191.json");
        if (reverse_input) {
            std::reverse(input.crosswalks.begin(), input.crosswalks.end());
            std::reverse(input.safety_islands.begin(), input.safety_islands.end());
            std::reverse(input.lanes.begin(), input.lanes.end());
            std::reverse(input.lane_groups.begin(), input.lane_groups.end());
            std::reverse(input.boundaries.begin(), input.boundaries.end());
            for (auto& boundary : input.boundaries)
                std::reverse(boundary.geometry.points.begin(), boundary.geometry.points.end());
        }
        const auto started = std::chrono::steady_clock::now();
        const auto backbone = isg::NonMotorBackboneExtractor(
            std::string(PROJECT_ROOT_DIR) + "/cmake-build-fast/gap_216919975").run(input);
        CHECK(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count() < 15000);
        REQUIRE(backbone.connected_components == 1);
        CHECK(backbone.diagnostics.empty());
        CHECK_FALSE(backbone.closed);
        CHECK(backbone.ring_edges.empty());
        CHECK(backbone.edges.size() + 1 == backbone.nodes.size());
        CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(), [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("gap_ring_") == 0;
        }));
        const auto* crosswalk = edgeContainingId(backbone, "cw_100000079_spine");
        const auto* upper = edgeContainingId(backbone, "cw_100000773_spine");
        REQUIRE(crosswalk != nullptr);
        REQUIRE(upper != nullptr);
        const auto gap = std::find_if(backbone.edges.begin(), backbone.edges.end(),
            [&](const isg::NonMotorBackboneEdge& edge) {
                return edge.id.find("gap_road_") == 0 && edge.from == crosswalk->to && edge.to == upper->from;
            });
        REQUIRE(gap != backbone.edges.end());
        REQUIRE(gap->geometry.points.size() > 10);
        const auto road = std::find_if(input.boundaries.begin(), input.boundaries.end(),
            [](const isg::Boundary& boundary) { return boundary.id == "43101034"; });
        REQUIRE(road != input.boundaries.end());
        // 中间有效段逐段保持0.9米偏移；首尾按既有规则延长支撑线，与原骨干求公共点。
        for (size_t i = 2; i + 1 < gap->geometry.points.size(); ++i) {
            const isg::Vec3d midpoint = 0.5 * (gap->geometry.points[i - 1] + gap->geometry.points[i]);
            double distance = std::numeric_limits<double>::infinity();
            for (size_t j = 1; j < road->geometry.points.size(); ++j)
                distance = std::min(distance, isg::pointToSegment(midpoint,
                    road->geometry.points[j - 1], road->geometry.points[j]).first);
            CHECK(distance == Catch::Approx(0.9).margin(1e-6));
        }
        CHECK(isg::dist(gap->geometry.points.front(), crosswalk->geometry.points.back()) < 1e-7);
        CHECK(isg::dist(gap->geometry.points.back(), upper->geometry.points.front()) < 1e-7);
        CHECK(hasEndpoint(*upper, {-40.4066996913546, 36.5080871169945}));
        for (const auto& source : input.crosswalks)
            CHECK(countEdgesContainingId(backbone, "cw_" + source.id + "_spine") == 1);
        for (const auto& edge : backbone.edges) {
            CHECK(edge.ring != edge.branch);
            for (const auto& node : backbone.nodes) {
                if (node.id == edge.from) CHECK(isg::dist(node.point, edge.geometry.points.front()) < 1e-7);
                if (node.id == edge.to) CHECK(isg::dist(node.point, edge.geometry.points.back()) < 1e-7);
            }
        }
        bool boundary_crossing = false, obstacle_crossing = false, self_crossing = false, outside_fence = false;
        // 测试独立检查面及洞，不复用道路候选的内部验收函数。
        const auto inside_surface = [](const isg::Vec2d& point, const isg::Polygon2d& surface) {
            if (!isg::pointInPolygon(point, surface.outer)) return false;
            for (const auto& hole : surface.holes) if (isg::pointInPolygon(point, hole)) return false;
            return true;
        };
        const auto& points = gap->geometry.points;
        for (size_t i = 1; i < points.size(); ++i) {
            for (const auto& boundary : input.boundaries)
                for (size_t j = 1; j < boundary.geometry.points.size(); ++j)
                    boundary_crossing = boundary_crossing || isg::segmentsIntersect(points[i - 1].xy(), points[i].xy(),
                        boundary.geometry.points[j - 1].xy(), boundary.geometry.points[j].xy(), nullptr);
            for (const auto& obstacle : input.obstacles) {
                const auto& polygon = obstacle.buffered_geometry.outer.empty() ? obstacle.geometry : obstacle.buffered_geometry;
                obstacle_crossing = obstacle_crossing || inside_surface(points[i].xy(), polygon);
                for (size_t j = 0; j < polygon.outer.size(); ++j)
                    obstacle_crossing = obstacle_crossing || isg::segmentsIntersect(points[i - 1].xy(), points[i].xy(),
                        polygon.outer[j].xy(), polygon.outer[(j + 1) % polygon.outer.size()].xy(), nullptr);
            }
            for (size_t j = i + 2; j < points.size(); ++j)
                self_crossing = self_crossing || isg::segmentsIntersect(points[i - 1].xy(), points[i].xy(), points[j - 1].xy(), points[j].xy(), nullptr);
            const size_t samples = static_cast<size_t>(std::ceil(isg::dist(points[i - 1], points[i]) / 0.2));
            for (size_t sample = 0; sample <= samples; ++sample)
                outside_fence = outside_fence || !inside_surface(
                    (points[i - 1] + double(sample) / samples * (points[i] - points[i - 1])).xy(), input.area.geometry);
        }
        CHECK_FALSE(boundary_crossing);
        CHECK_FALSE(obstacle_crossing);
        CHECK_FALSE(self_crossing);
        CHECK_FALSE(outside_fence);
        if (!reverse_input) reference_gap = points;
        else {
            REQUIRE(points.size() == reference_gap.size());
            for (size_t i = 0; i < points.size(); ++i) CHECK(isg::dist(points[i], reference_gap[i]) < 1e-7);
        }
    }
}

// 仅关闭43101034的道路候选，保留cw079另一端既有道路挂接；旋转半周交换角度起点以验证真正按距离补连。
TEST_CASE("NonMotorBackboneExtractor accepts the shorter ring gap before rejecting the longer cycle", "[gap_216919975]") {
    for (bool rotate_input : {false, true}) {
        auto input = isg::IntersectionIO::loadFromFile(
            std::string(PROJECT_ROOT_DIR) + "/datas/216919975_100001191.json");
        for (auto& boundary : input.boundaries)
            if (boundary.id == "43101034") boundary.type = isg::Boundary::Type::Other;
        if (rotate_input) {
            const auto rotate_points = [](std::vector<isg::Vec3d>& points) {
                for (auto& point : points) { point.x() = -point.x(); point.y() = -point.y(); }
            };
            const auto rotate_polygon = [&](isg::Polygon2d& polygon) {
                rotate_points(polygon.outer);
                for (auto& hole : polygon.holes) rotate_points(hole);
            };
            rotate_polygon(input.area.geometry);
            for (auto& crosswalk : input.crosswalks) {
                rotate_polygon(crosswalk.geometry);
                crosswalk.crossing_direction = -crosswalk.crossing_direction;
            }
            for (auto& island : input.safety_islands) rotate_polygon(island.geometry);
            for (auto& obstacle : input.obstacles) { rotate_polygon(obstacle.geometry); rotate_polygon(obstacle.buffered_geometry); }
            for (auto& boundary : input.boundaries) rotate_points(boundary.geometry.points);
            for (auto& lane : input.lanes) rotate_points(lane.geometry.points);
        }
        const auto backbone = isg::NonMotorBackboneExtractor(
            std::string(PROJECT_ROOT_DIR) + "/cmake-build-fast/gap_216919975").run(input);
        const auto* crosswalk = edgeContainingId(backbone, "cw_100000079_spine");
        const auto* upper = edgeContainingId(backbone, "cw_100000773_spine");
        REQUIRE(crosswalk != nullptr);
        REQUIRE(upper != nullptr);
        REQUIRE(backbone.connected_components == 1);
        CHECK_FALSE(backbone.closed);
        CHECK(backbone.edges.size() + 1 == backbone.nodes.size());
        std::vector<const isg::NonMotorBackboneEdge*> ring_gaps;
        for (const auto& edge : backbone.edges)
            if (edge.id.find("gap_ring_") == 0) ring_gaps.push_back(&edge);
        REQUIRE(ring_gaps.size() == 1);
        CHECK(ring_gaps.front()->from == crosswalk->to);
        CHECK(ring_gaps.front()->to == upper->from);
        CHECK(isg::dist(ring_gaps.front()->geometry.points.front(), ring_gaps.front()->geometry.points.back()) <
              isg::dist(upper->geometry.points.back(), crosswalk->geometry.points.front()));
    }
}

// 验证安全岛单方向组骨干同样按进入/退出组方向确定首尾。
TEST_CASE("NonMotorBackboneExtractor orients island spines by lane group role") {
    for (isg::GroupRole role : {isg::GroupRole::Entry, isg::GroupRole::Exit}) {
        for (double direction_sign : {-1.0, 1.0}) {
            isg::IntersectionInput input;
            input.id = role == isg::GroupRole::Entry ? "entry_oriented_island" : "exit_oriented_island";
            isg::SafetyIsland island;
            island.id = "island";
            island.geometry = rectangle(-2, -1, 2, 1);
            input.safety_islands.push_back(island);
            const double endpoint_y = (role == isg::GroupRole::Entry ? -2.0 : 2.0) * direction_sign;
            addRoleDirection(input, "lane", role, endpoint_y, direction_sign);

            const auto backbone = isg::NonMotorBackboneExtractor().run(input);
            const auto spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
                [](const isg::NonMotorBackboneEdge& edge) {
                    return edge.type == isg::NonMotorBackboneEdgeType::SafetyIslandSpine;
                });
            REQUIRE(spine != backbone.edges.end());
            const double side = orientedSide(*spine, isg::Vec2d(0, direction_sign));
            if (role == isg::GroupRole::Entry) CHECK(side > 0.0);
            else CHECK(side < 0.0);
        }
    }
}

// 验证连接岛线沿来源横道骨干向量排列；若环平滑合并，则检查合并路径仍保留该方向。
TEST_CASE("NonMotorBackboneExtractor orients connected island spines along their source spine") {
    isg::IntersectionInput input;
    input.id = "source_oriented_island";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1, -1, 1, 1);
    input.safety_islands.push_back(island);
    isg::Crosswalk crosswalk;
    crosswalk.id = "cw";
    crosswalk.geometry = orientedRectangle(isg::Vec2d(3.5, 0), isg::Vec2d(1, 0), 1.5);
    input.crosswalks.push_back(crosswalk);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const isg::NonMotorBackboneEdge* crosswalk_spine = edgeContainingId(backbone, "cw_cw_spine");
    const isg::NonMotorBackboneEdge* island_spine = edgeContainingId(backbone, "si_island_spine");
    REQUIRE(crosswalk_spine != nullptr);
    REQUIRE(island_spine != nullptr);
    const isg::Vec2d source_direction = crosswalk_spine->geometry.points.back().xy() -
                                        crosswalk_spine->geometry.points.front().xy();
    const isg::Vec2d island_direction = island_spine->geometry.points.back().xy() -
                                        island_spine->geometry.points.front().xy();
    CHECK(island_direction.dot(source_direction) > 0.0);
}

// 验证多个骨干端点按逆时针顺序组织，并由 Gap 边闭合主环。
TEST_CASE("NonMotorBackboneExtractor orders multiple spines and closes the gap ring") {
    isg::IntersectionInput input;
    input.id = "ring";
    addStraightPair(input, "e_left", "x_left", -1.0);
    addStraightPair(input, "e_right", "x_right", 1.0);
    isg::Crosswalk lower;
    lower.id = "lower";
    lower.geometry = rectangle(-2.0, -1.0, 2.0, 1.0);
    lower.crossing_direction = isg::Vec2d(0, 1);
    input.crosswalks.push_back(lower);
    isg::Crosswalk upper;
    upper.id = "upper";
    upper.geometry = rectangle(-2.0, 7.0, 2.0, 9.0);
    upper.crossing_direction = isg::Vec2d(0, 1);
    input.crosswalks.push_back(upper);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    REQUIRE(backbone.closed);
    REQUIRE(backbone.ring_nodes.size() == 4);
    CHECK(backbone.ring_edges.size() == 4);
    CHECK(std::count_if(backbone.edges.begin(), backbone.edges.end(),
                        [](const isg::NonMotorBackboneEdge& edge) {
                            return edge.type == isg::NonMotorBackboneEdgeType::Gap;
                        }) == 2);
    REQUIRE(backbone.ring_edges.size() == backbone.ring_nodes.size());
    for (size_t i = 0; i < backbone.ring_edges.size(); ++i) {
        const auto edge = std::find_if(backbone.edges.begin(), backbone.edges.end(),
            [&](const isg::NonMotorBackboneEdge& candidate) {
                return candidate.id == backbone.ring_edges[i];
            });
        REQUIRE(edge != backbone.edges.end());
        CHECK(edge->from == backbone.ring_nodes[i]);
    }
    REQUIRE(backbone.ring_geometry.points.size() == 5);
    CHECK((backbone.ring_geometry.points.front().xy() -
           backbone.ring_geometry.points.back().xy()).norm() < 1e-9);
}

// 验证孤立端点延长交点落在来源对象面内时，用交点合并两个骨干端点。
TEST_CASE("NonMotorBackboneExtractor snaps a nearby gap to an in-surface spine intersection") {
    isg::IntersectionInput input;
    input.id = "nearby_gap_in_surface";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-3.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(-0.5, 1.0, 0.5, 3.5);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto horizontal_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_horizontal_spine"; });
    const auto vertical_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_vertical_spine"; });
    REQUIRE(horizontal_spine != backbone.edges.end());
    REQUIRE(vertical_spine != backbone.edges.end());

    std::string shared_node;
    for (const std::string& horizontal_node : {horizontal_spine->from, horizontal_spine->to}) {
        if (horizontal_node == vertical_spine->from || horizontal_node == vertical_spine->to)
            shared_node = horizontal_node;
    }
    REQUIRE_FALSE(shared_node.empty());
    const auto joint = std::find_if(backbone.nodes.begin(), backbone.nodes.end(),
        [&](const isg::NonMotorBackboneNode& node) { return node.id == shared_node; });
    REQUIRE(joint != backbone.nodes.end());
    CHECK((joint->point.xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7);
    CHECK(backbone.ring_nodes.size() == 3);
}

// 验证长度超过2米且延长交点不在任一来源面内时用最近端点直接连接，并按骨干方向定向。
TEST_CASE("NonMotorBackboneExtractor keeps the directed endpoint gap when extensions miss both surfaces") {
    isg::IntersectionInput input;
    input.id = "nearby_gap_outside_surfaces";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-3.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(1.2, 1.5, 1.8, 4.0);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto gap = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            if (edge.type != isg::NonMotorBackboneEdgeType::Gap || edge.geometry.points.size() != 2)
                return false;
            if (edge.id.find("gap_near_") != 0) return false;
            const isg::Vec2d first = edge.geometry.points.front().xy();
            const isg::Vec2d last = edge.geometry.points.back().xy();
            return ((first - isg::Vec2d(0.0, 0.0)).norm() < 1e-7 &&
                    (last - isg::Vec2d(1.5, 1.5)).norm() < 1e-7) ||
                   ((last - isg::Vec2d(0.0, 0.0)).norm() < 1e-7 &&
                    (first - isg::Vec2d(1.5, 1.5)).norm() < 1e-7);
        });
    REQUIRE(gap != backbone.edges.end());
    CHECK((gap->geometry.points.front().xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7);
    CHECK((gap->geometry.points.back().xy() - isg::Vec2d(1.5, 1.5)).norm() < 1e-7);
    CHECK(gap->from != gap->to);
}

// 验证端点连线严格小于1米时，直接用两条骨干端点延长线交点合并公共节点，
// 即使交点落在两个来源面外也不再生成过短的局部 Gap。
TEST_CASE("NonMotorBackboneExtractor snaps a submeter gap to the extension intersection") {
    isg::IntersectionInput input;
    input.id = "submeter_gap_extension_intersection";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-3.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(0.2, 0.2, 0.8, 3.0);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto horizontal_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_horizontal_spine"; });
    const auto vertical_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_vertical_spine"; });
    REQUIRE(horizontal_spine != backbone.edges.end());
    REQUIRE(vertical_spine != backbone.edges.end());
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; }));

    std::string shared_node;
    for (const std::string& horizontal_node : {horizontal_spine->from, horizontal_spine->to}) {
        if (horizontal_node == vertical_spine->from || horizontal_node == vertical_spine->to)
            shared_node = horizontal_node;
    }
    REQUIRE_FALSE(shared_node.empty());
    const auto joint = std::find_if(backbone.nodes.begin(), backbone.nodes.end(),
        [&](const isg::NonMotorBackboneNode& node) { return node.id == shared_node; });
    REQUIRE(joint != backbone.nodes.end());
    CHECK((joint->point.xy() - isg::Vec2d(0.5, 0.0)).norm() < 1e-7);
}

// 验证2米边界：略小于2米时合并面外交点，恰好2米时保留原有局部 Gap。
TEST_CASE("NonMotorBackboneExtractor applies a strict two meter gap threshold") {
    const double endpoint_y = GENERATE(1.59, 1.6);
    isg::IntersectionInput input;
    input.id = "two_meter_gap_extension_intersection";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-3.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(0.9, endpoint_y, 1.5, 4.0);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const bool has_gap = std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; });
    CHECK(has_gap == (endpoint_y == 1.6));
    const auto* horizontal_spine = edgeContainingId(backbone, "cw_horizontal_spine");
    const auto* vertical_spine = edgeContainingId(backbone, "cw_vertical_spine");
    REQUIRE(horizontal_spine != nullptr);
    REQUIRE(vertical_spine != nullptr);
    if (endpoint_y < 1.6) {
        CHECK(horizontal_spine->to == vertical_spine->from);
        CHECK(hasEndpoint(*horizontal_spine, isg::Vec2d(1.2, 0.0)));
        CHECK(hasEndpoint(*vertical_spine, isg::Vec2d(1.2, 0.0)));
    }
}

// 验证短于2米时允许单侧或双侧反向交点，且高程沿两条原骨干线外推后取均值。
TEST_CASE("NonMotorBackboneExtractor allows reverse intersections for short gaps") {
    const double vertical_x = GENERATE(-0.8, 1.5);
    isg::IntersectionInput input;
    input.id = "short_gap_reverse_intersection";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-5.0, -0.1, 0.0, 0.1);
    for (auto& point : horizontal.geometry.outer) point.z() = 10.0 + point.x();
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(vertical_x - 0.2, -0.4, vertical_x + 0.2, 3.0);
    for (auto& point : vertical.geometry.outer) point.z() = 20.0 + 2.0 * point.y();
    input.crosswalks.push_back(vertical);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto* first = edgeContainingId(backbone, "cw_horizontal_spine");
    const auto* second = edgeContainingId(backbone, "cw_vertical_spine");
    REQUIRE(first != nullptr);
    REQUIRE(second != nullptr);
    CHECK(first->to == second->from);
    CHECK(hasEndpoint(*first, isg::Vec2d(vertical_x, 0.0)));
    CHECK(hasEndpoint(*second, isg::Vec2d(vertical_x, 0.0)));
    CHECK(first->geometry.points.back().z() == Catch::Approx(15.0 + 0.5 * vertical_x));
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; }));
}

// 验证超过短Gap阈值后，原有面内交点仍必须满足两端向外延长的方向限制。
TEST_CASE("NonMotorBackboneExtractor keeps long gaps with reverse intersections") {
    isg::IntersectionInput input;
    input.id = "long_gap_reverse_intersection";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-5.0, -0.1, 0.0, 0.1);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(1.9, -0.4, 2.3, 3.0);
    input.crosswalks.push_back(vertical);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto* first = edgeContainingId(backbone, "cw_horizontal_spine");
    const auto* second = edgeContainingId(backbone, "cw_vertical_spine");
    REQUIRE(first != nullptr);
    REQUIRE(second != nullptr);
    CHECK(first->to != second->from);
    CHECK(hasEndpoint(*first, isg::Vec2d(0.0, 0.0)));
    CHECK(hasEndpoint(*second, isg::Vec2d(2.1, -0.4)));
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; }));
}

// 验证对侧端点仅空间接近但没有骨干端点连通路径时，仍按原逻辑生成局部Gap。
TEST_CASE("NonMotorBackboneExtractor keeps a gap when the opposite endpoint is only spatially nearby") {
    isg::IntersectionInput input;
    input.id = "skip_redundant_local_gap";
    isg::Crosswalk first;
    first.id = "first";
    first.geometry = rectangle(-2.0, -0.2, 0.0, 0.2);
    input.crosswalks.push_back(first);
    isg::Crosswalk second;
    second.id = "second";
    second.geometry = rectangle(0.0, 0.3, 2.0, 0.7);
    input.crosswalks.push_back(second);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto first_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_first_spine"; });
    const auto second_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_second_spine"; });
    REQUIRE(first_spine != backbone.edges.end());
    REQUIRE(second_spine != backbone.edges.end());
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; }));
    CHECK((first_spine->geometry.points.back().xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7);
    CHECK((second_spine->geometry.points.front().xy() - isg::Vec2d(0.0, 0.5)).norm() < 1e-7);
}

// 验证对侧端点可经多条骨干线和共用端点到达最近候选点时，跳过局部Gap并保留原端点。
TEST_CASE("NonMotorBackboneExtractor skips a gap reachable through multiple connected spines") {
    isg::IntersectionInput input;
    input.id = "skip_gap_through_spine_connectivity";
    isg::Crosswalk first;
    first.id = "first";
    first.geometry = rectangle(-2.0, -0.2, 0.0, 0.2);
    input.crosswalks.push_back(first);

    isg::Crosswalk first_bridge;
    first_bridge.id = "first_bridge";
    first_bridge.geometry = orientedRectangle(isg::Vec2d(-1.5, 0.5), isg::Vec2d(1.0, 1.0),
                                              std::sqrt(2.0) / 2.0);
    input.crosswalks.push_back(first_bridge);
    isg::Crosswalk second_bridge;
    second_bridge.id = "second_bridge";
    second_bridge.geometry = rectangle(-1.0, 0.8, 0.0, 1.2);
    input.crosswalks.push_back(second_bridge);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const isg::NonMotorBackboneEdge* first_spine = edgeContainingId(backbone, "cw_first_spine");
    const isg::NonMotorBackboneEdge* first_bridge_spine =
        edgeContainingId(backbone, "cw_first_bridge_spine");
    const isg::NonMotorBackboneEdge* second_bridge_spine =
        edgeContainingId(backbone, "cw_second_bridge_spine");
    REQUIRE(first_spine != nullptr);
    REQUIRE(first_bridge_spine != nullptr);
    REQUIRE(second_bridge_spine != nullptr);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_near_") == 0; }));
    CHECK(hasEndpoint(*first_spine, isg::Vec2d(0.0, 0.0)));
    CHECK(hasEndpoint(*first_bridge_spine, isg::Vec2d(-1.0, 1.0)));
    CHECK(hasEndpoint(*second_bridge_spine, isg::Vec2d(0.0, 1.0)));
}

// 验证真实路口短Gap反向求交合并后保持闭环、端点一致与环/分支互斥，且不补出重复环Gap。
TEST_CASE("NonMotorBackboneExtractor does not duplicate connected endpoint ring gaps") {
    const std::string path = std::string(PROJECT_ROOT_DIR) +
                             "/datas/216784982_110004764.json";
    const isg::IntersectionInput input = isg::IntersectionIO::loadFromFile(path);
    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("gap_near_") == 0;
        }));
    const auto* right_lower = edgeContainingId(backbone, "cw_110001585_spine");
    const auto* right_upper = edgeContainingId(backbone, "cw_110000726_spine");
    const auto* left = edgeContainingId(backbone, "cw_110003312_spine");
    const auto* lower = edgeContainingId(backbone, "cw_110002216_spine");
    REQUIRE(right_lower != nullptr);
    REQUIRE(right_upper != nullptr);
    REQUIRE(left != nullptr);
    REQUIRE(lower != nullptr);
    // 10度共点合并阈值和道路Gap可保留更多有效分段；不再绑定旧30度配置的Composite ID。
    REQUIRE(edgeContainingId(backbone, "si_110004263_spine_1") != nullptr);
    REQUIRE(edgeContainingId(backbone, "si_110004294_spine_2") != nullptr);
    CHECK(backbone.connected_components == 1);
    CHECK(backbone.diagnostics.empty());
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(), [](const isg::NonMotorBackboneEdge& e) {
        return e.id.find("gap_road_component_") == 0;
    }));
    CHECK(right_lower->to == right_upper->from);
    CHECK(hasEndpoint(*right_lower, isg::Vec2d(35.0731030380, 12.7233487584)));
    CHECK(hasEndpoint(*right_upper, isg::Vec2d(35.0731030380, 12.7233487584)));
    CHECK(backbone.ring_edges.size() >= 7);
    REQUIRE(backbone.ring_edges.size() == backbone.ring_nodes.size());
    REQUIRE(backbone.ring_geometry.points.size() >= backbone.ring_nodes.size() + 1);
    // 拓扑节点序与完整边几何分别核查，多点Gap不可被当作单段压平。
    for (size_t i = 0; i < backbone.ring_nodes.size(); ++i) {
        const auto edge = std::find_if(backbone.edges.begin(), backbone.edges.end(), [&](const isg::NonMotorBackboneEdge& e) {
            return e.id == backbone.ring_edges[i];
        });
        REQUIRE(edge != backbone.edges.end());
        const auto& from = backbone.ring_nodes[i];
        const auto& to = backbone.ring_nodes[(i + 1) % backbone.ring_nodes.size()];
        CHECK(((edge->from == from && edge->to == to) || (edge->from == to && edge->to == from)));
        CHECK_FALSE(edge->branch);
        for (const auto& p : edge->geometry.points)
            CHECK(std::any_of(backbone.ring_geometry.points.begin(), backbone.ring_geometry.points.end(),
                [&](const isg::Vec3d& q) { return isg::dist(p, q) < 1e-6; }));
    }
    double twice_area = 0;
    const auto& ring = backbone.ring_geometry.points;
    for (size_t i = 1; i < ring.size(); ++i) {
        twice_area += isg::cross2d(ring[i - 1].xy(), ring[i].xy());
        for (size_t j = i + 2; j < ring.size(); ++j) {
            if (i == 1 && j + 1 == ring.size()) continue;
            CHECK_FALSE(isg::segmentsIntersectStrict(ring[i - 1], ring[i], ring[j - 1], ring[j]));
        }
    }
    CHECK(twice_area > 0.0);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("gap_ring_") == 0;
        }));
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id == "cw_110001923_spine";
        }));
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id == "cw_110003312_spine";
        }));
    CHECK(backbone.closed);
    CHECK(std::all_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.ring != edge.branch && edge.branch == !edge.ring;
        }));
    CHECK(std::all_of(backbone.branch_edges.begin(), backbone.branch_edges.end(),
        [&](const std::string& id) {
            return std::find(backbone.ring_edges.begin(), backbone.ring_edges.end(), id) ==
                   backbone.ring_edges.end();
        }));
    CHECK(std::none_of(backbone.ring_edges.begin(), backbone.ring_edges.end(),
        [](const std::string& id) {
            return id == "si_110004294_spine_2" || id == "cw_110001993_spine" ||
                   id == "si_110004294_spine_1" || id == "cw_110001923_spine" ||
                   id == "si_110004265_spine_0" || id == "cw_110000067_spine" ||
                   id == "si_110004263_spine_2" || id == "cw_110004685_spine";
        }));
    CHECK(backbone.ring_geometry.points.size() == backbone.ring_nodes.size() + 1);
}

// 验证孤立端点超过3米搜索半径时不生成局部连接线。
TEST_CASE("NonMotorBackboneExtractor skips isolated endpoints outside the three meter radius") {
    isg::IntersectionInput input;
    input.id = "isolated_gap_outside_radius";
    isg::Crosswalk horizontal;
    horizontal.id = "horizontal";
    horizontal.geometry = rectangle(-3.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(horizontal);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = rectangle(-0.5, 3.1, 0.5, 5.1);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto horizontal_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_horizontal_spine"; });
    const auto vertical_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_vertical_spine"; });
    REQUIRE(horizontal_spine != backbone.edges.end());
    REQUIRE(vertical_spine != backbone.edges.end());
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("gap_near_") == 0;
        }));
    CHECK(backbone.ring_nodes.size() == 4);
}

// 验证仅两条骨干共用且夹角小于30度时删除共点并合并线段。
TEST_CASE("NonMotorBackboneExtractor merges a shallow shared spine endpoint when boundary edges stay stable") {
    isg::IntersectionInput input;
    input.id = "smooth_shared_spine_endpoint";
    isg::Crosswalk left;
    left.id = "left";
    left.geometry = rectangle(-10.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right";
    right.geometry = rectangle(0.0, -0.5, 10.0, 0.5);
    input.crosswalks.push_back(right);
    isg::Crosswalk far;
    far.id = "far";
    far.geometry = rectangle(29.5, -10.0, 30.5, 10.0);
    input.crosswalks.push_back(far);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id == "cw_left_spine" || edge.id == "cw_right_spine";
        }));
    const auto merged = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.type == isg::NonMotorBackboneEdgeType::Composite &&
                   edge.id.find("cw_left_spine") != std::string::npos &&
                   edge.id.find("cw_right_spine") != std::string::npos;
        });
    REQUIRE(merged != backbone.edges.end());
    CHECK(backbone.ring_nodes.size() == 4);
    CHECK(std::none_of(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7;
        }));
}

// 验证只有两条骨干线共点且夹角小于30度时，即使合并线改变来源面边界交点也删除共点。
TEST_CASE("NonMotorBackboneExtractor merges a shallow shared endpoint regardless of boundary edges") {
    isg::IntersectionInput input;
    input.id = "preserve_shared_spine_endpoint";
    isg::Crosswalk left;
    left.id = "left";
    left.geometry = rectangle(-10.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right";
    const double angle = 10.0 * isg::DEG2RAD;
    right.geometry = orientedRectangle(
        isg::Vec2d(5.0 * std::cos(angle), 5.0 * std::sin(angle)),
        isg::Vec2d(std::cos(angle), std::sin(angle)), 5.0);
    input.crosswalks.push_back(right);
    isg::Crosswalk far;
    far.id = "far";
    far.geometry = rectangle(29.5, -10.0, 30.5, 10.0);
    input.crosswalks.push_back(far);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id == "cw_left_spine" || edge.id == "cw_right_spine";
        }));
    const auto merged = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.type == isg::NonMotorBackboneEdgeType::Composite &&
                   edge.id.find("cw_left_spine") != std::string::npos &&
                   edge.id.find("cw_right_spine") != std::string::npos;
        });
    REQUIRE(merged != backbone.edges.end());
    CHECK(backbone.nodes.end() == std::find_if(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7;
        }));
}

// 验证共端点夹角达到30度以上时保留原始两条骨干线，不递归合并。
TEST_CASE("NonMotorBackboneExtractor keeps a shared endpoint at thirty degrees or more") {
    isg::IntersectionInput input;
    input.id = "preserve_shared_spine_at_large_angle";
    isg::Crosswalk left;
    left.id = "left";
    left.geometry = rectangle(-10.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right";
    const double angle = 35.0 * isg::DEG2RAD;
    right.geometry = orientedRectangle(
        isg::Vec2d(5.0 * std::cos(angle), 5.0 * std::sin(angle)),
        isg::Vec2d(std::cos(angle), std::sin(angle)), 5.0);
    input.crosswalks.push_back(right);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_left_spine"; }));
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id == "cw_right_spine"; }));
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.type == isg::NonMotorBackboneEdgeType::Composite;
        }));
}

// 验证三条骨干线共用的主环端点不进入两线平滑，即使其中两线夹角小于30度。
TEST_CASE("NonMotorBackboneExtractor leaves a three-spine shared endpoint unchanged") {
    isg::IntersectionInput input;
    input.id = "three_spines_shared_endpoint";
    isg::Crosswalk left;
    left.id = "left";
    left.geometry = rectangle(-10.0, -0.5, 0.0, 0.5);
    input.crosswalks.push_back(left);
    isg::Crosswalk shallow;
    shallow.id = "shallow";
    const double angle = 10.0 * isg::DEG2RAD;
    shallow.geometry = orientedRectangle(
        isg::Vec2d(5.0 * std::cos(angle), 5.0 * std::sin(angle)),
        isg::Vec2d(std::cos(angle), std::sin(angle)), 5.0);
    input.crosswalks.push_back(shallow);
    isg::Crosswalk vertical;
    vertical.id = "vertical";
    vertical.geometry = orientedRectangle(isg::Vec2d(0.0, 5.0), isg::Vec2d(0.0, 1.0), 5.0);
    input.crosswalks.push_back(vertical);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    REQUIRE(std::count_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.type == isg::NonMotorBackboneEdgeType::CrosswalkSpine;
        }) == 3);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.type == isg::NonMotorBackboneEdgeType::Composite;
        }));
    CHECK(std::count_if(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7;
        }) == 1);
}

// 验证安全岛优先连接相邻横道，并在没有横道时按附近直行方向提取骨干线。
TEST_CASE("NonMotorBackboneExtractor creates island branch and fallback spine") {
    SECTION("island connects to the nearest crosswalk endpoint") {
        isg::IntersectionInput input;
        input.id = "island_branch";
        isg::SafetyIsland island;
        island.id = "island";
        island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
        input.safety_islands.push_back(island);
        isg::Crosswalk crosswalk;
        crosswalk.id = "cw";
        crosswalk.geometry = rectangle(-2.0, 2.0, 2.0, 4.0);
        crosswalk.crossing_direction = isg::Vec2d(0, 1);
        input.crosswalks.push_back(crosswalk);
        addStraightPair(input, "e", "x", 0.0);

        const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
        REQUIRE(backbone.edges.size() == 2);
        CHECK(std::count_if(backbone.edges.begin(), backbone.edges.end(),
                            [](const isg::NonMotorBackboneEdge& edge) {
                                return edge.type == isg::NonMotorBackboneEdgeType::SafetyIslandSpine && edge.branch;
                            }) == 1);
    }

    SECTION("island without crosswalk uses a perpendicular lane direction") {
        isg::IntersectionInput input;
        input.id = "island_fallback";
        isg::SafetyIsland island;
        island.id = "island";
        island.geometry = rectangle(-2.0, -1.0, 2.0, 1.0);
        input.safety_islands.push_back(island);
        addStraightPair(input, "e", "x", 8.0);

        const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
        REQUIRE(backbone.edges.size() == 1);
        CHECK(backbone.edges.front().type == isg::NonMotorBackboneEdgeType::SafetyIslandSpine);
        CHECK(std::min(backbone.edges.front().geometry.points.front().x(),
                       backbone.edges.front().geometry.points.back().x()) == Catch::Approx(-2.0));
        CHECK(std::max(backbone.edges.front().geometry.points.front().x(),
                       backbone.edges.front().geometry.points.back().x()) == Catch::Approx(2.0));
        CHECK(backbone.edges.front().geometry.points.front().y() == Catch::Approx(0.0));
        CHECK(backbone.edges.front().geometry.points.back().y() == Catch::Approx(0.0));
    }
}

// 验证单横道从两侧向安全岛延伸至远侧交点；递归平滑可继续合并共点的 Composite 路径。
TEST_CASE("NonMotorBackboneExtractor extends a single crosswalk through the island") {
    for (double side : {-1.0, 1.0}) {
        isg::IntersectionInput input;
        input.id = side < 0 ? "single_island_left" : "single_island_right";
        isg::SafetyIsland island;
        island.id = "island";
        island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
        input.safety_islands.push_back(island);
        isg::Crosswalk crosswalk;
        crosswalk.id = "cw";
        crosswalk.geometry = orientedRectangle(isg::Vec2d(3.5 * side, 0), isg::Vec2d(1, 0), 1.5);
        input.crosswalks.push_back(crosswalk);

        const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
        const isg::NonMotorBackboneEdge* island_path = edgeContainingId(backbone, "si_island_spine");
        REQUIRE(island_path != nullptr);
        REQUIRE(island_path->geometry.points.size() == 2);
        const double min_x = std::min(island_path->geometry.points.front().x(),
                                      island_path->geometry.points.back().x());
        const double max_x = std::max(island_path->geometry.points.front().x(),
                                      island_path->geometry.points.back().x());
        CHECK(min_x == Catch::Approx(side < 0 ? -5.0 : -1.0));
        CHECK(max_x == Catch::Approx(side < 0 ? 1.0 : 5.0));
        CHECK(island_path->geometry.points.front().y() == Catch::Approx(0.0).margin(1e-9));
        CHECK(island_path->geometry.points.back().y() == Catch::Approx(0.0).margin(1e-9));
    }
}

// 验证双横道缺少有效交点中心时，仅在近似平行且最近端点连线接触安全岛时直接连接。
TEST_CASE("NonMotorBackboneExtractor connects parallel crosswalk endpoints through island") {
    isg::IntersectionInput input;
    input.id = "parallel_island";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);
    double y = 0.0;
    double slope = 0.0;
    bool expect_direct = true;
    SECTION("missing intersection area") {}
    SECTION("parallel spines have no intersection") {
        input.area.geometry = rectangle(-1, -1, 1, 1);
    }
    SECTION("the endpoint segment misses the island") {
        y = 2.0;
        expect_direct = false;
    }
    SECTION("near parallel intersection is outside the island") {
        input.area.geometry = rectangle(-1, -1, 1, 1);
        y = 2.0;
        slope = 0.4;
    }
    SECTION("angle exceeds the parallel threshold") {
        slope = 0.8;
        expect_direct = false;
    }
    isg::Crosswalk left;
    left.id = "left";
    left.geometry = orientedRectangle(isg::Vec2d(-3.5, slope == 0.0 ? y : 0.0),
                                      isg::Vec2d(1, 0), 1.5);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right";
    right.geometry = orientedRectangle(isg::Vec2d(3.5, y), isg::Vec2d(1, slope), 1.5);
    input.crosswalks.push_back(right);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    std::vector<const isg::NonMotorBackboneEdge*> island_spines;
    for (const auto& edge : backbone.edges)
        if (edge.id.find("si_island_spine") != std::string::npos)
            island_spines.push_back(&edge);
    if (expect_direct) {
        REQUIRE_FALSE(island_spines.empty());
        const auto direct_path = std::find_if(island_spines.begin(), island_spines.end(),
            [](const isg::NonMotorBackboneEdge* edge) {
                const double min_x = std::min(edge->geometry.points.front().x(),
                                              edge->geometry.points.back().x());
                const double max_x = std::max(edge->geometry.points.front().x(),
                                              edge->geometry.points.back().x());
                return min_x <= -2.0 + 1e-7 && max_x >= 2.0 - 1e-7;
            });
        REQUIRE(direct_path != island_spines.end());
        // 直接岛路径的生成阈值为30度，共点合并阈值为10度；较大夹角允许左横道单独保留。
        CHECK((*direct_path)->type == isg::NonMotorBackboneEdgeType::Composite);
        CHECK(edgeContainingId(backbone, "cw_left_spine") != nullptr);
        CHECK(edgeContainingId(backbone, "cw_right_spine") != nullptr);
    } else {
        REQUIRE(island_spines.size() == 2);
        CHECK(island_spines.front()->branch);
        CHECK(island_spines.back()->branch);
    }
}

// 验证两块横道间隔小于 1 米时，外扩相交且距离安全岛更远的横道被过滤。
TEST_CASE("NonMotorBackboneExtractor filters farther crosswalk within one meter gap") {
    isg::IntersectionInput input;
    input.id = "filter_overlapping_candidates";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk near_crosswalk;
    near_crosswalk.id = "near";
    near_crosswalk.geometry = rectangle(-2.1, -0.2, -1.5, 0.2);
    input.crosswalks.push_back(near_crosswalk);

    isg::Crosswalk farther_crosswalk;
    farther_crosswalk.id = "farther";
    farther_crosswalk.geometry = rectangle(-3.8, -0.2, -2.7, 0.2);
    input.crosswalks.push_back(farther_crosswalk);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const isg::NonMotorBackboneEdge* island_path = edgeContainingId(backbone, "si_island_spine");
    REQUIRE(island_path != nullptr);
    const double min_x = std::min(island_path->geometry.points.front().x(),
                                  island_path->geometry.points.back().x());
    const double max_x = std::max(island_path->geometry.points.front().x(),
                                  island_path->geometry.points.back().x());
    CHECK(min_x == Catch::Approx(-2.1));
    CHECK(max_x == Catch::Approx(1.0));
}

// 验证两块横道间隔超过 1 米时，不因外扩相交规则而过滤较远横道。
TEST_CASE("NonMotorBackboneExtractor keeps farther crosswalk beyond one meter gap") {
    isg::IntersectionInput input;
    input.id = "keep_beyond_merge_gap";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk near_crosswalk;
    near_crosswalk.id = "near";
    near_crosswalk.geometry = rectangle(-1.8, -0.2, -1.2, 0.2);
    input.crosswalks.push_back(near_crosswalk);
    isg::Crosswalk farther_crosswalk;
    farther_crosswalk.id = "farther";
    farther_crosswalk.geometry = rectangle(-0.2, 2.5, 0.2, 3.5);
    input.crosswalks.push_back(farther_crosswalk);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::count_if(backbone.edges.begin(), backbone.edges.end(),
                        [](const isg::NonMotorBackboneEdge& edge) {
                            return edge.id.find("si_island_spine") != std::string::npos;
                        }) == 2);
}

// 四条分离横道使安全岛骨干追加期间触发 primitives 扩容；来源几何必须保持有效并逐条保留。
TEST_CASE("NonMotorBackboneExtractor keeps separated adjacent crosswalk candidates across growth",
          "[island][lifetime-regression]") {
    isg::IntersectionInput input;
    input.id = "keep_separated_candidates";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk left;
    left.id = "left";
    left.geometry = rectangle(-3.0, -0.2, -1.5, 0.2);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right";
    right.geometry = rectangle(1.5, -0.2, 3.0, 0.2);
    input.crosswalks.push_back(right);
    isg::Crosswalk upper;
    upper.id = "upper";
    upper.geometry = rectangle(-0.2, 1.5, 0.2, 3.0);
    input.crosswalks.push_back(upper);
    isg::Crosswalk lower;
    lower.id = "lower";
    lower.geometry = rectangle(-0.2, -3.0, 0.2, -1.5);
    input.crosswalks.push_back(lower);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(std::count_if(backbone.edges.begin(), backbone.edges.end(),
                        [](const isg::NonMotorBackboneEdge& edge) {
                            return edge.id.find("si_island_spine") != std::string::npos;
                        }) == 4);
}

// 验证两条近似平行横道的延长交点在岛内时，中心逻辑保留且浅角公共端点合并为 Composite。
TEST_CASE("NonMotorBackboneExtractor prefers a valid intersection center over a parallel link") {
    isg::IntersectionInput input;
    input.id = "valid_parallel_intersection";
    input.area.geometry = rectangle(-1, -1, 1, 1);
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1, -1, 1, 1);
    input.safety_islands.push_back(island);
    isg::Crosswalk first;
    first.id = "first";
    first.geometry = orientedRectangle(isg::Vec2d(-3.5, 0), isg::Vec2d(1, 0), 1.5);
    input.crosswalks.push_back(first);
    isg::Crosswalk second;
    second.id = "second";
    second.geometry = orientedRectangle(isg::Vec2d(3.5, 0.35), isg::Vec2d(1, 0.1), 1.5);
    input.crosswalks.push_back(second);
    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    size_t count = 0;
    for (const auto& edge : backbone.edges) {
        if (edge.id.find("si_island_spine") == std::string::npos) continue;
        ++count;
        CHECK(edge.branch);
        CHECK(edge.type == isg::NonMotorBackboneEdgeType::Composite);
    }
    CHECK(count == 2);
}

// 验证缺少路口面时，相邻横道骨干线无法按路口中心筛选，安全岛中心回退逻辑仍生成 Composite。
TEST_CASE("NonMotorBackboneExtractor falls back to island centroid without intersection area") {
    isg::IntersectionInput input;
    isg::SafetyIsland island;
    island.id = "offset_centroid_island";
    island.geometry.outer = {isg::Vec3d(-2.0, -1.0, 0.0), isg::Vec3d(2.0, -1.0, 0.0),
                             isg::Vec3d(1.0, 1.0, 0.0), isg::Vec3d(-1.0, 1.0, 0.0)};
    input.safety_islands.push_back(island);

    isg::Crosswalk horizontal_crosswalk;
    horizontal_crosswalk.id = "horizontal_crosswalk";
    horizontal_crosswalk.geometry = rectangle(-3.0, -0.5, 3.0, 0.5);
    input.crosswalks.push_back(horizontal_crosswalk);

    isg::Crosswalk vertical_crosswalk;
    vertical_crosswalk.id = "vertical_crosswalk";
    vertical_crosswalk.geometry = rectangle(-0.5, -3.0, 0.5, 3.0);
    input.crosswalks.push_back(vertical_crosswalk);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto island_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("si_offset_centroid_island_spine") != std::string::npos;
        });
    REQUIRE(island_spine != backbone.edges.end());
    REQUIRE(island_spine->geometry.points.size() == 2);
    CHECK(island_spine->type == isg::NonMotorBackboneEdgeType::Composite);
}

// 验证从所有邻接横道中按路口面中心距离选取最近两条，并保留其交点中心对应的 Composite 来源。
TEST_CASE("NonMotorBackboneExtractor uses the two crosswalk spines nearest the intersection center") {
    isg::IntersectionInput input;
    input.area.geometry = rectangle(-0.5, -0.3, 0.5, 0.7);
    isg::SafetyIsland island;
    island.id = "nearest_intersection_island";
    island.geometry.outer = {isg::Vec3d(-2.0, -1.0, 0.0), isg::Vec3d(2.0, -1.0, 0.0),
                             isg::Vec3d(1.0, 1.0, 0.0), isg::Vec3d(-1.0, 1.0, 0.0)};
    input.safety_islands.push_back(island);

    isg::Crosswalk horizontal_crosswalk;
    horizontal_crosswalk.id = "nearest_horizontal_crosswalk";
    horizontal_crosswalk.geometry = rectangle(-3.0, -0.5, 3.0, 0.5);
    input.crosswalks.push_back(horizontal_crosswalk);

    isg::Crosswalk vertical_crosswalk;
    vertical_crosswalk.id = "nearest_vertical_crosswalk";
    vertical_crosswalk.geometry = rectangle(0.0, -3.0, 1.0, 3.0);
    input.crosswalks.push_back(vertical_crosswalk);

    isg::Crosswalk diagonal_crosswalk;
    diagonal_crosswalk.id = "nearest_diagonal_crosswalk";
    diagonal_crosswalk.geometry = diagonalRectangle(0.0, 0.3);
    input.crosswalks.push_back(diagonal_crosswalk);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(countEdgesContainingId(backbone, "si_nearest_intersection_island_spine") == 3);
    CHECK(std::any_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("si_nearest_intersection_island_spine") != std::string::npos &&
                   edge.type == isg::NonMotorBackboneEdgeType::Composite;
        }));
}

// 验证过滤后仍有至少三条横道时，近似平行横道对的最近端点连线中点优先作为安全岛中心，公共端点按浅角规则合并。
TEST_CASE("NonMotorBackboneExtractor centers island on a near-parallel pair among three crosswalks") {
    isg::IntersectionInput input;
    input.id = "three_crosswalks_parallel_pair";
    input.area.geometry = rectangle(-0.1, -0.1, 0.1, 0.1);
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk first_parallel;
    first_parallel.id = "first_parallel";
    first_parallel.geometry = rectangle(-3.0, 0.1, -1.0, 0.3);
    input.crosswalks.push_back(first_parallel);
    isg::Crosswalk second_parallel;
    second_parallel.id = "second_parallel";
    second_parallel.geometry = rectangle(1.2, 0.3, 3.0, 0.5);
    input.crosswalks.push_back(second_parallel);
    isg::Crosswalk perpendicular;
    perpendicular.id = "perpendicular";
    perpendicular.geometry = rectangle(-0.1, -3.0, 0.1, -1.2);
    input.crosswalks.push_back(perpendicular);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(countEdgesContainingId(backbone, "si_island_spine") == 3);
    CHECK(std::any_of(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.1, 0.3)).norm() < 1e-7;
        }));
}

// 验证最近端点连线中点离安全岛边界不足0.5米时，改用岛中心在连线上的最近安全投影点，并保留中心节点。
TEST_CASE("NonMotorBackboneExtractor projects an unsafe parallel-pair midpoint onto the segment") {
    isg::IntersectionInput input;
    input.id = "parallel_pair_center_projection";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-2.0, -2.0, 2.0, 2.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk first_parallel;
    first_parallel.id = "first_parallel";
    first_parallel.geometry = rectangle(-1.5, 0.9, 0.2, 1.1);
    input.crosswalks.push_back(first_parallel);
    isg::Crosswalk second_parallel;
    second_parallel.id = "second_parallel";
    second_parallel.geometry = rectangle(0.2, 2.4, 1.5, 2.6);
    input.crosswalks.push_back(second_parallel);
    isg::Crosswalk perpendicular;
    perpendicular.id = "perpendicular";
    perpendicular.geometry = rectangle(-3.2, -1.0, -3.0, 1.0);
    input.crosswalks.push_back(perpendicular);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    size_t crosswalk_spine_count = 0;
    for (const auto& edge : backbone.edges) {
        if (edge.type == isg::NonMotorBackboneEdgeType::CrosswalkSpine)
            ++crosswalk_spine_count;
    }
    CHECK(crosswalk_spine_count == 3);
    CHECK(countEdgesContainingId(backbone, "si_island_spine") == 2);
    CHECK(std::any_of(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.2, 1.0)).norm() < 1e-7;
        }));
}

// 验证连线中点落在安全岛外时，将岛中心投影到线段内部并作为安全岛中心，公共端点按浅角规则合并。
TEST_CASE("NonMotorBackboneExtractor projects an outside parallel-pair midpoint into the island") {
    isg::IntersectionInput input;
    input.id = "outside_parallel_pair_midpoint_projection";
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk left;
    left.id = "left_parallel";
    left.geometry = rectangle(-5.0, -0.1, -3.5, 0.1);
    input.crosswalks.push_back(left);
    isg::Crosswalk right;
    right.id = "right_parallel";
    right.geometry = rectangle(1.0, -0.1, 2.5, 0.1);
    input.crosswalks.push_back(right);
    isg::Crosswalk upper;
    upper.id = "upper_perpendicular";
    upper.geometry = rectangle(-0.1, -3.5, 0.1, -2.5);
    input.crosswalks.push_back(upper);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(countEdgesContainingId(backbone, "si_island_spine") == 3);
    CHECK(std::any_of(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.0, 0.0)).norm() < 1e-7;
        }));
}

// 验证三条及以上邻接横道的骨干夹角达到10度时不触发平行对中心规则，仍按来源保留 Composite。
TEST_CASE("NonMotorBackboneExtractor keeps the original center logic for a fifteen degree pair") {
    isg::IntersectionInput input;
    input.id = "fifteen_degree_pair_uses_original_center";
    input.area.geometry = rectangle(-0.1, -0.1, 0.1, 0.1);
    isg::SafetyIsland island;
    island.id = "island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    isg::Crosswalk first_parallel;
    first_parallel.id = "first_parallel";
    first_parallel.geometry = rectangle(-3.0, 0.1, -1.0, 0.3);
    input.crosswalks.push_back(first_parallel);
    isg::Crosswalk second_parallel;
    second_parallel.id = "second_parallel";
    second_parallel.geometry = orientedRectangle(
        isg::Vec2d(2.1, 0.4),
        isg::Vec2d(1.0, std::tan(15.0 * 3.14159265358979323846 / 180.0)), 0.9);
    input.crosswalks.push_back(second_parallel);
    isg::Crosswalk perpendicular;
    perpendicular.id = "perpendicular";
    perpendicular.geometry = rectangle(-0.1, -3.0, 0.1, -1.2);
    input.crosswalks.push_back(perpendicular);

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    CHECK(countEdgesContainingId(backbone, "si_island_spine") == 3);
    CHECK(std::any_of(backbone.nodes.begin(), backbone.nodes.end(),
        [](const isg::NonMotorBackboneNode& node) {
            return (node.point.xy() - isg::Vec2d(0.0, 0.2)).norm() < 1e-7;
        }));
}

// 验证任一横道骨干延长线交点落在安全岛面外时，中心回退到安全岛面质心并合并浅角公共端点。
TEST_CASE("NonMotorBackboneExtractor falls back when a spine intersection is outside island") {
    isg::IntersectionInput input;
    input.area.geometry = rectangle(-1, -1, 1, 1);
    isg::SafetyIsland island;
    island.id = "outside_intersection_island";
    island.geometry.outer = {isg::Vec3d(-2.0, -1.0, 0.0), isg::Vec3d(2.0, -1.0, 0.0),
                             isg::Vec3d(1.0, 1.0, 0.0), isg::Vec3d(-1.0, 1.0, 0.0)};
    input.safety_islands.push_back(island);

    isg::Crosswalk horizontal_crosswalk;
    horizontal_crosswalk.id = "outside_horizontal_crosswalk";
    horizontal_crosswalk.geometry = rectangle(-3.0, -0.5, 3.0, 0.5);
    input.crosswalks.push_back(horizontal_crosswalk);

    isg::Crosswalk vertical_crosswalk;
    vertical_crosswalk.id = "outside_vertical_crosswalk";
    vertical_crosswalk.geometry = rectangle(2.5, -3.0, 3.5, 3.0);
    input.crosswalks.push_back(vertical_crosswalk);

    const isg::NonMotorBackbone backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto island_spine = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) {
            return edge.id.find("si_outside_intersection_island_spine") != std::string::npos;
        });
    REQUIRE(island_spine != backbone.edges.end());
    REQUIRE(island_spine->geometry.points.size() == 2);
    CHECK(island_spine->type == isg::NonMotorBackboneEdgeType::Composite);
}

// 验证横道和安全岛骨干线均写入带Z的调试CSV；不依赖控制台调试开关。
TEST_CASE("NonMotorBackboneExtractor logs crosswalk and island spine WKT") {
    isg::IntersectionInput input;
    addStraightPair(input, "entry", "exit", 0.0);
    isg::Crosswalk crosswalk;
    crosswalk.id = "debug_cw";
    crosswalk.geometry = rectangle(-2.0, 2.0, 2.0, 4.0);
    crosswalk.crossing_direction = isg::Vec2d(0, 1);
    input.crosswalks.push_back(crosswalk);
    isg::SafetyIsland island;
    island.id = "debug_island";
    island.geometry = rectangle(-1.0, -1.0, 1.0, 1.0);
    input.safety_islands.push_back(island);

    const std::string out_dir = std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug/road_gap_csv_test";
    ghc::filesystem::create_directories(out_dir);
    const auto backbone = isg::NonMotorBackboneExtractor(out_dir).run(input);
    std::ifstream csv(out_dir + "/nonmotor_backbone.csv");
    std::ostringstream debug_output; debug_output << csv.rdbuf();
    REQUIRE_FALSE(backbone.edges.empty());
    CHECK(debug_output.str().find("人行横道骨干线, debug_cw, \"LINESTRING Z (") != std::string::npos);
    CHECK(debug_output.str().find("安全岛骨干线, debug_island, \"LINESTRING Z (") != std::string::npos);
}


// 连续RoadEdge可来自多条反向数字化的边；偏移后的折线和公共节点必须完整入图。
TEST_CASE("NonMotorBackboneExtractor preserves inward road gap geometry and shared endpoints") {
    isg::IntersectionInput input;
    input.id = "road_gap_polyline";
    input.area.geometry = rectangle(-5, -2, 15, 15);
    isg::Crosswalk left, right;
    left.id = "left"; left.geometry = rectangle(-0.2, 0, 0.2, 5);
    right.id = "right"; right.geometry = rectangle(9.8, 0, 10.2, 5);
    // 两侧骨干按环序取相反方向，顶部沿原Gap闭合；底部采用多点道路Gap。
    std::rotate(right.geometry.outer.begin(), right.geometry.outer.begin() + 2, right.geometry.outer.end());
    for (auto* crosswalk : {&left, &right})
        for (auto& p : crosswalk->geometry.outer) p.z() = 4.0;
    input.crosswalks = {left, right};
    isg::Boundary a, b;
    a.type = b.type = isg::Boundary::Type::RoadEdge;
    a.geometry.points = {isg::Vec3d(-1, 0, 4), isg::Vec3d(4, 0, 4), isg::Vec3d(5, -0.5, 4)};
    b.geometry.points = {isg::Vec3d(11, 0, 4), isg::Vec3d(6, 0, 4), isg::Vec3d(5, -0.5, 4)};
    input.boundaries = {a, b};
    SECTION("reversed fragments") {}
    SECTION("endpoint connects to a segment interior") {
        input.boundaries[0].geometry.points.back() = isg::Vec3d(6, -1, 4);
    }
    SECTION("fragment input order does not matter") { std::reverse(input.boundaries.begin(), input.boundaries.end()); }
    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto gap = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_road_") == 0; });
    REQUIRE(gap != backbone.edges.end());
    REQUIRE(gap->geometry.points.size() >= 5);
    CHECK(backbone.connected_components == 1);
    CHECK(backbone.diagnostics.empty());
    REQUIRE(backbone.closed);
    double signed_area = 0;
    for (size_t i = 1; i < backbone.ring_geometry.points.size(); ++i)
        signed_area += isg::cross2d(backbone.ring_geometry.points[i - 1].xy(), backbone.ring_geometry.points[i].xy());
    CHECK(signed_area > 0);
    CHECK(gap->geometry.points.front().y() == Catch::Approx(0.9));
    CHECK(gap->geometry.points.back().y() == Catch::Approx(0.9));
    for (const auto& p : gap->geometry.points) CHECK(p.z() == Catch::Approx(4.0));
    // 每个实际Gap直段的中点与来源RoadEdge保持0.9米法向间距，不能只平移首尾。
    for (size_t i = 1; i < gap->geometry.points.size(); ++i) {
        const auto midpoint = 0.5 * (gap->geometry.points[i - 1] + gap->geometry.points[i]);
        double distance = std::numeric_limits<double>::infinity();
        for (const auto& road : input.boundaries)
            for (size_t j = 1; j < road.geometry.points.size(); ++j)
                distance = std::min(distance, isg::pointToSegment(midpoint, road.geometry.points[j - 1], road.geometry.points[j]).first);
        CHECK(distance == Catch::Approx(0.9).margin(1e-6));
    }
    for (const auto& node : backbone.nodes) {
        if (node.id == gap->from) CHECK(isg::dist(node.point, gap->geometry.points.front()) < 1e-7);
        if (node.id == gap->to) CHECK(isg::dist(node.point, gap->geometry.points.back()) < 1e-7);
    }
    // 原骨干的公共端点随Gap交点移动，另一端仍保留，不允许变成跳接车道端点。
    for (const auto& edge : backbone.edges) if (edge.type == isg::NonMotorBackboneEdgeType::CrosswalkSpine) {
        CHECK(std::max(edge.geometry.points.front().y(), edge.geometry.points.back().y()) == Catch::Approx(5.0));
        CHECK(std::min(edge.geometry.points.front().y(), edge.geometry.points.back().y()) == Catch::Approx(0.9));
    }
    if (gap->ring) {
        REQUIRE(backbone.closed);
        CHECK(backbone.ring_geometry.points.size() > backbone.ring_nodes.size() + 1);
        for (const auto& p : gap->geometry.points)
            CHECK(std::any_of(backbone.ring_geometry.points.begin(), backbone.ring_geometry.points.end(),
                [&](const isg::Vec3d& q) { return isg::dist(p, q) < 1e-7; }));
    }
}

// 目标43121655默认2m外扩须接入闭环；显式1.1m另覆盖原末段支撑线回折，验证有限交点截取。
// 逐段验内偏移、XYZ公共节点、端点调整、fence/洞、Boundary和自交；道路反序及刚体变换不改形态。
TEST_CASE("216997312 clips road 43121655 into the crosswalk backbone ring",
          "[road_gap][finite_clip][216997312]") {
    using namespace isg;
    const auto original=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216997312_100000531.json");
    CHECK(NonMotorGapOptions().surface_expansion==Catch::Approx(2.0));
    for(double expansion:{1.1,2.0}) {
        std::vector<Vec3d> reference;
        for(int variant:{0,1,2}) {
            auto input=original;
            const double angle=variant==2?0.63:0.0;
            const Vec2d shift=variant==2?Vec2d(120,-83):Vec2d::Zero().eval();
            const auto map=[&](const Vec3d& p) {return Vec3d(
                Vec2d(std::cos(angle)*p.x()-std::sin(angle)*p.y(),
                      std::sin(angle)*p.x()+std::cos(angle)*p.y())+shift,p.z());};
            if(variant==2) {
                for(auto& p:input.area.geometry.outer)p=map(p);
                for(auto& b:input.boundaries)for(auto& p:b.geometry.points)p=map(p);
                for(auto& cw:input.crosswalks)for(auto& p:cw.geometry.outer)p=map(p);
                for(auto& l:input.lanes)for(auto& p:l.geometry.points)p=map(p);
                for(auto& e:input.lane_edges)for(auto& p:e.geometry.points)p=map(p);
            }
            if(variant==1) {
                std::reverse(input.crosswalks.begin(),input.crosswalks.end());
                std::reverse(input.boundaries.begin(),input.boundaries.end());
                for(auto& b:input.boundaries)std::reverse(b.geometry.points.begin(),b.geometry.points.end());
            }
            NonMotorGapOptions disabled;disabled.search_radius=0;
            const auto before=NonMotorBackboneExtractor("./cmake-build-debug",disabled).run(input,{});
            NonMotorGapOptions options;options.surface_expansion=expansion;
            const auto started=std::chrono::steady_clock::now();
            const auto bb=NonMotorBackboneExtractor("./cmake-build-debug",options).run(input,{});
            INFO("expansion="<<expansion<<" variant="<<variant);
            CHECK(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<15);
            REQUIRE(bb.closed);CHECK(bb.connected_components==1);CHECK(bb.diagnostics.empty());
            CHECK(bb.edges.size()==8);CHECK(bb.ring_edges.size()==8);CHECK(bb.branch_edges.empty());
            const auto* a=edgeContainingId(bb,"cw_100000449_spine");
            const auto* b=edgeContainingId(bb,"cw_100000461_spine");
            const auto* old_a=edgeContainingId(before,"cw_100000449_spine");
            const auto* old_b=edgeContainingId(before,"cw_100000461_spine");
            REQUIRE(a);REQUIRE(b);REQUIRE(old_a);REQUIRE(old_b);
            const auto gap=std::find_if(bb.edges.begin(),bb.edges.end(),[&](const NonMotorBackboneEdge& e) {
                return e.id.find("gap_road_")==0 && e.from==a->to && e.to==b->from;
            });
            REQUIRE(gap!=bb.edges.end());const auto& points=gap->geometry.points;
            REQUIRE(points.size()>=8);
            CHECK(points.front()==a->geometry.points.back());CHECK(points.back()==b->geometry.points.front());
            CHECK(dist(points.front(),old_a->geometry.points.back())<3);
            CHECK(dist(points.back(),old_b->geometry.points.front())<3);
            const auto road=std::find_if(input.boundaries.begin(),input.boundaries.end(),
                [](const Boundary& r){return r.id=="43121655";});REQUIRE(road!=input.boundaries.end());
            for(size_t i=1;i<points.size();++i) {
                const Vec3d mid=0.5*(points[i-1]+points[i]);
                const Vec2d d=points[i].xy()-points[i-1].xy();
                bool offset_segment=false;
                for(size_t j=1;j<road->geometry.points.size();++j) {
                    const Vec2d r=road->geometry.points[j].xy()-road->geometry.points[j-1].xy();
                    if(std::abs(cross2d(d.normalized(),r.normalized()))<1e-7 &&
                        std::abs(pointToSegment(mid,road->geometry.points[j-1],road->geometry.points[j]).first-0.9)<1e-7)
                        offset_segment=true;
                }
                CHECK(offset_segment);
                for(const auto& boundary:input.boundaries)for(size_t j=1;j<boundary.geometry.points.size();++j)
                    CHECK_FALSE(segmentsIntersect(points[i-1].xy(),points[i].xy(),
                        boundary.geometry.points[j-1].xy(),boundary.geometry.points[j].xy(),nullptr));
                for(size_t j=i+2;j<points.size();++j)
                    CHECK_FALSE(segmentsIntersect(points[i-1].xy(),points[i].xy(),points[j-1].xy(),points[j].xy(),nullptr));
                const size_t samples=size_t(std::ceil(d.norm()/0.1));
                for(size_t j=0;j<=samples;++j) {
                    const Vec2d p=(points[i-1]+double(j)/samples*(points[i]-points[i-1])).xy();
                    CHECK(pointInPolygon(p,input.area.geometry.outer));
                    for(const auto& hole:input.area.geometry.holes)CHECK_FALSE(pointInPolygon(p,hole));
                }
            }
            for(const auto& e:bb.edges) {
                CHECK(e.id.find("gap_ring_")!=0);
                for(const auto& n:bb.nodes) {
                    if(n.id==e.from)CHECK(n.point==e.geometry.points.front());
                    if(n.id==e.to)CHECK(n.point==e.geometry.points.back());
                }
            }
            if(variant==0)reference=points;
            else {
                REQUIRE(reference.size()==points.size());
                for(size_t i=0;i<points.size();++i) {
                    CHECK(dist(points[i],map(reference[i]))<1e-3);
                    CHECK(std::abs(points[i].z()-reference[i].z())<1e-5);
                }
            }
        }
    }
}

// 新有限截取路径仍执行原空间与拓扑门禁，不因有真实交点而接受断缝、跨层或新增障碍。
TEST_CASE("216997312 finite road clipping rejects blockers and broken source roads",
          "[road_gap][finite_clip][216997312]") {
    using namespace isg;
    const auto original=IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR)+
        "/datas/216997312_100000531.json");
    for(int kind:{0,1,2,3,4}) {
        auto input=original;
        const Vec2d midpoint(-32.52,-20.63),normal(0.655,0.755),along(-0.755,0.655);
        if(kind==0) {
            Boundary wall;wall.id="finite-clip-wall";wall.type=Boundary::Type::Other;
            wall.geometry.points={Vec3d(midpoint-1.5*normal),Vec3d(midpoint+1.5*normal)};
            input.boundaries.push_back(wall);
        } else if(kind<=2) {
            Polygon2d box;box.outer={Vec3d(midpoint-normal-along),Vec3d(midpoint+normal-along),
                Vec3d(midpoint+normal+along),Vec3d(midpoint-normal+along)};
            if(kind==1){Obstacle o;o.geometry=box;input.obstacles.push_back(o);}
            else input.area.geometry.holes.push_back(box.outer);
        } else {
            auto road=std::find_if(input.boundaries.begin(),input.boundaries.end(),
                [](const Boundary& b){return b.id=="43121655";});REQUIRE(road!=input.boundaries.end());
            auto tail=*road;tail.id+="-tail";
            tail.geometry.points.erase(tail.geometry.points.begin(),tail.geometry.points.begin()+8);
            road->geometry.points.resize(8);
            if(kind==4) {
                tail.geometry.points.insert(tail.geometry.points.begin(),road->geometry.points.back());
                for(auto& p:tail.geometry.points)p.z()+=2.0;
            }
            input.boundaries.push_back(tail);
        }
        const auto bb=NonMotorBackboneExtractor("./cmake-build-debug").run(input,{});
        const auto* a=edgeContainingId(bb,"cw_100000449_spine");
        const auto* b=edgeContainingId(bb,"cw_100000461_spine");REQUIRE(a);REQUIRE(b);
        INFO("blocker="<<kind);
        CHECK(std::none_of(bb.edges.begin(),bb.edges.end(),[&](const NonMotorBackboneEdge& e) {
            return e.id.find("gap_road_")==0 && e.from==a->to && e.to==b->from;
        }));
        CHECK_FALSE(bb.closed);
    }
}

// 道路边缘连接可跨过普通20米端点搜索范围；最终仍沿道路有效段内移，并保持公共节点一致。
TEST_CASE("NonMotorBackboneExtractor uses an inward road edge for a long backbone gap") {
    isg::IntersectionInput input;
    input.id = "long_road_gap";
    input.area.geometry = rectangle(-5, -2, 30, 15);
    isg::Crosswalk left, right;
    left.id = "left"; left.geometry = rectangle(-0.2, 0, 0.2, 5);
    right.id = "right"; right.geometry = rectangle(24.8, 0, 25.2, 5);
    input.crosswalks = {left, right};
    isg::Boundary road;
    road.type = isg::Boundary::Type::RoadEdge;
    road.id = "long-road-edge";
    road.geometry.points = {isg::Vec3d(-1, 0, 2), isg::Vec3d(26, 0, 2)};
    input.boundaries = {road};

    const auto backbone = isg::NonMotorBackboneExtractor().run(input);
    const auto gap = std::find_if(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_road_") == 0; });
    REQUIRE(gap != backbone.edges.end());
    REQUIRE(gap->geometry.points.size() >= 2);
    CHECK(backbone.connected_components == 1);
    CHECK(backbone.diagnostics.empty());
    for (const auto& point : gap->geometry.points)
        CHECK(point.y() == Catch::Approx(0.9).margin(1e-6));
    // 道路内部点沿RoadEdge保留高程；两端为与骨干求交后的公共点，沿骨干插值。
    for (size_t i = 1; i + 1 < gap->geometry.points.size(); ++i)
        CHECK(gap->geometry.points[i].z() == Catch::Approx(2.0).margin(1e-6));
    for (const auto& node : backbone.nodes) {
        if (node.id == gap->from) CHECK(isg::dist(node.point, gap->geometry.points.front()) < 1e-7);
        if (node.id == gap->to) CHECK(isg::dist(node.point, gap->geometry.points.back()) < 1e-7);
    }
}

// 断缝、外扩面不相交、平行无交点、搜索超限及障碍必须回退，不得伪造道路连续。
TEST_CASE("NonMotorBackboneExtractor rejects invalid road gap candidates") {
    isg::IntersectionInput input;
    input.area.geometry = rectangle(-5, -5, 15, 15);
    isg::Crosswalk left, right;
    left.id = "left"; left.geometry = rectangle(-0.2, 0, 0.2, 5);
    right.id = "right"; right.geometry = rectangle(9.8, 0, 10.2, 5);
    input.crosswalks = {left, right};
    isg::Boundary road; road.type = isg::Boundary::Type::RoadEdge;
    road.geometry.points = {isg::Vec3d(-1, 0), isg::Vec3d(11, 0)};
    input.boundaries = {road};
    isg::NonMotorGapOptions options;
    SECTION("disconnected digitization") {
        input.boundaries[0].geometry.points.back() = isg::Vec3d(4.99, 0);
        road.geometry.points.front() = isg::Vec3d(5.01, 0); input.boundaries.push_back(road);
    }
    SECTION("expanded surface misses road") {
        // 默认外扩现为2m，本节保持道路严格位于外扩面外，避免将边界接触误作未命中。
        for (auto& p : input.boundaries[0].geometry.points) p.y() = -2.1;
    }
    SECTION("search radius") {
        options.search_radius = 9;
        // 普通端点搜索和道路边缘搜索是独立上限；本节同时收紧道路上限以验证超限回退。
        options.road_edge_search_radius = 9;
    }
    SECTION("endpoint adjustment is bounded") { options.endpoint_adjustment = 0.1; }
    SECTION("grade separated road fragments") {
        input.boundaries[0].geometry.points.back() = isg::Vec3d(5, 0);
        road.geometry.points.front() = isg::Vec3d(5, 0, 2);
        road.geometry.points.back().z() = 2;
        input.boundaries.push_back(road);
    }
    SECTION("parallel support") {
        input.boundaries[0].geometry.points = {isg::Vec3d(0, 0), isg::Vec3d(0, -1),
            isg::Vec3d(10, -1), isg::Vec3d(10, 0)};
    }
    SECTION("obstacle") {
        isg::Obstacle obstacle; obstacle.geometry = rectangle(4, 0.5, 6, 1.3);
        input.obstacles.push_back(obstacle);
    }
    SECTION("fence hole") { input.area.geometry.holes.push_back(rectangle(4, 0.7, 6, 1.1).outer); }
    SECTION("other boundary") {
        isg::Boundary wall; wall.geometry.points = {isg::Vec3d(5, 0.5), isg::Vec3d(5, 1.5)};
        input.boundaries.push_back(wall);
    }
    const auto backbone = isg::NonMotorBackboneExtractor("./", options).run(input);
    CHECK(std::none_of(backbone.edges.begin(), backbone.edges.end(),
        [](const isg::NonMotorBackboneEdge& edge) { return edge.id.find("gap_road_") == 0; }));
    CHECK_FALSE(backbone.edges.empty());
}

// 原数据留下两个连通分量：补连后应为一个；阻挡/搜索超限时保留明确诊断，不能穿障假连通。
TEST_CASE("NonMotorBackboneExtractor audits disconnected components without breaking the original ring") {
    auto input = isg::IntersectionIO::loadFromFile(std::string(PROJECT_ROOT_DIR) + "/datas/216784982_110004764.json");
    isg::NonMotorGapOptions options;
    bool expect_connected = true;
    SECTION("road priority joins the isolated crosswalk") {}
    SECTION("legacy straight gap fallback") { input.boundaries.clear(); }
    SECTION("boundary prevents any safe repair") {
        isg::Boundary wall;
        wall.geometry.points = {isg::Vec3d(-45, -100), isg::Vec3d(-45, 100)};
        input.boundaries.push_back(wall);
        expect_connected = false;
    }
    SECTION("disabled search does not fake connectivity") { options.search_radius = 0; expect_connected = false; }
    const auto started = std::chrono::steady_clock::now();
    const auto backbone = isg::NonMotorBackboneExtractor(std::string(PROJECT_ROOT_DIR) + "/cmake-build-debug", options).run(input);
    const double elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    std::cout << "Backbone road-gap generation: " << elapsed << " ms\n";
    CHECK(elapsed < 15000);
    REQUIRE(backbone.closed);
    CHECK(backbone.connected_components == (expect_connected ? 1 : 2));
    CHECK(backbone.diagnostics.empty() == expect_connected);
    // 用实际边图独立遍历核对计数，诊断字段不能掩盖残余孤立骨干。
    std::set<std::string> visited;
    size_t components = 0;
    for (const auto& node : backbone.nodes) {
        if (visited.count(node.id)) continue;
        ++components;
        std::vector<std::string> pending{node.id}; visited.insert(node.id);
        for (size_t cursor = 0; cursor < pending.size(); ++cursor)
            for (const auto& edge : backbone.edges) {
                const auto other = edge.from == pending[cursor] ? edge.to : edge.to == pending[cursor] ? edge.from : "";
                if (!other.empty() && visited.insert(other).second) pending.push_back(other);
            }
    }
    CHECK(components == backbone.connected_components);
}
