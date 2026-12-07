#include <catch2/catch_test_macros.hpp>

#include "constraints/fence_check.h"
#include "constraints/boundary_safety.h"
#include "curve/curve_utils.h"
#include "generator/connectivity_generator.h"
#include "geometry/predicates.h"
#include "io/iodata_json.h"
#include "optimizer/sdf_field.h"
#include "toolkits/toolkits.h"

#include <chrono>

namespace {

// 同一份历史点列只改变fixed_shape，分别覆盖普通生成与显式固定保留。
isg::IntersectionInput policyInput() {
    isg::IntersectionInput input;
    input.area.geometry.outer = {isg::Vec3d(-20, -20), isg::Vec3d(40, -20),
                                isg::Vec3d(40, 40), isg::Vec3d(-20, 40)};
    isg::Lane entry, exit;
    entry.id = "entry"; entry.groupId = "eg";
    entry.geometry.points = {isg::Vec3d(-10, 0, 4), isg::Vec3d(0, 0, 4)};
    exit.id = "exit"; exit.groupId = "xg";
    exit.geometry.points = {isg::Vec3d(20, 20, 6), isg::Vec3d(20, 30, 6)};
    input.lanes = {entry, exit};
    isg::LaneGroup eg, xg;
    eg.id = "eg"; eg.role = isg::GroupRole::Entry; eg.lanes = {entry.id};
    xg.id = "xg"; xg.role = isg::GroupRole::Exit; xg.lanes = {exit.id};
    input.lane_groups = {eg, xg};
    isg::Connectivity connection;
    connection.id = "historical";
    connection.entry_lane_id = entry.id; connection.exit_lane_id = exit.id;
    connection.enterGroupId = eg.id; connection.exitGroupId = xg.id;
    connection.turn_type = isg::ConnTurnType::TurnLeft;
    connection.geometry.points = {isg::Vec3d(0, 0, 4), isg::Vec3d(3, 0, 4.5),
                                  isg::Vec3d(3, 12, 5), isg::Vec3d(20, 20, 6)};
    input.connectivities.push_back(connection);
    return input;
}

std::vector<isg::ConnectivityCurve> generate(const isg::IntersectionInput& input) {
    isg::SDFField sdf;
    if (!input.obstacles.empty()) sdf.build(input.area.geometry.bbox(), input.obstacles, 0.1, 0.0);
    return isg::ConnectivityGenerator().generate(isg::InputNormalizer(input), sdf);
}

}  // namespace

TEST_CASE("Only explicit JSON fixed_shape enables motor input shape preservation",
          "[fixed-shape-policy][shape][g1]") {
    auto input = policyInput();
    bool fixed = false;
    bool missing = false;
    SECTION("zero regenerates despite historical geometry") {}
    SECTION("missing fixed_shape defaults to regeneration") { missing = true; }
    SECTION("one preserves original XYZ geometry") {
        input.connectivities[0].fixed_shape = true;
        fixed = true;
    }
    // 经实际JSON编解码再生成，防止只测内存标志而遗漏输入解析。
    auto json = nlohmann::json::parse(isg::IntersectionIO::toJsonString(input));
    if (missing) json["connectivities"][0].erase("fixed_shape");
    const auto decoded = isg::IntersectionIO::fromJsonString(json.dump());
    CHECK(decoded.connectivities[0].fixed_shape == fixed);
    const auto before = decoded.connectivities[0].geometry.points;
    const auto start = std::chrono::steady_clock::now();
    const auto output = generate(decoded);
    CHECK(std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - start).count() < 15000.0);
    REQUIRE(output.size() == 1);
    REQUIRE(output[0].curve);
    CHECK(decoded.connectivities[0].geometry.points == before);
    if (fixed) {
        CHECK(output[0].fixed_shape);
        CHECK(output[0].geometry.points == before);
        REQUIRE(output[0].curve->numSegments() == 3);
        for (std::size_t i = 0; i < 3; ++i) {
            CHECK(output[0].curve->segs[i].ctrl[0].isApprox(before[i].xy()));
            CHECK(output[0].curve->segs[i].ctrl[3].isApprox(before[i + 1].xy()));
        }
    } else {
        REQUIRE(output[0].curve->numSegments() == 1);
        CHECK_FALSE(output[0].fixed_shape);
        auto empty = decoded;
        empty.connectivities[0].geometry.points.clear();
        const auto reference = generate(empty);
        REQUIRE(reference.size() == 1);
        REQUIRE(reference[0].curve);
        REQUIRE(reference[0].curve->numSegments() == 1);
        for (int i = 0; i < 4; ++i)
            CHECK(output[0].curve->segs[0].ctrl[i].isApprox(reference[0].curve->segs[0].ctrl[i], 1e-12));
        CHECK(output[0].curve->startTan().normalized().dot(isg::Vec2d(1, 0)) > 1.0 - 1e-10);
        CHECK(output[0].curve->endTan().normalized().dot(isg::Vec2d(0, 1)) > 1.0 - 1e-10);
    }
    CHECK_FALSE(isg::curveSelfIntersectsBusiness(*output[0].curve, 0.15));
    CHECK(isg::curveInsideFence(*output[0].curve, decoded.area.geometry, 128));
}

TEST_CASE("Nonfixed history cannot bypass obstacles boundaries fence or cluster generation",
          "[fixed-shape-policy][obstacle][boundary][fence][cluster]") {
    auto input = policyInput();
    SECTION("history crossing explicit obstacle and Boundary is ignored") {
        isg::Obstacle obstacle;
        obstacle.id = "blocker";
        obstacle.geometry.outer = {isg::Vec3d(2, 8), isg::Vec3d(5, 8),
                                   isg::Vec3d(5, 15), isg::Vec3d(2, 15)};
        input.obstacles.push_back(obstacle);
        isg::Boundary boundary;
        boundary.id = "boundary";
        boundary.geometry.points = {isg::Vec3d(2, 8), isg::Vec3d(5, 8)};
        input.boundaries.push_back(boundary);
    }
    SECTION("history outside input fence is ignored") {
        input.connectivities[0].geometry.points[1] = isg::Vec3d(-100, 100, 4.5);
    }
    SECTION("history does not become a fixed blocker for another same-entry member") {
        auto exit = input.lanes.back();
        exit.id = "exit2";
        exit.geometry.points = {isg::Vec3d(24, 20, 6), isg::Vec3d(24, 30, 6)};
        input.lanes.push_back(exit);
        input.lane_groups.back().lanes.push_back(exit.id);
        auto other = input.connectivities[0];
        other.id = "other"; other.exit_lane_id = exit.id;
        other.geometry.points.clear();
        input.connectivities.push_back(other);
    }
    auto empty = input;
    empty.connectivities[0].geometry.points.clear();
    const auto actual = generate(input), reference = generate(empty);
    REQUIRE(actual.size() == reference.size());
    for (std::size_t i = 0; i < actual.size(); ++i) {
        REQUIRE(actual[i].curve);
        REQUIRE(reference[i].curve);
        REQUIRE(actual[i].curve->numSegments() == reference[i].curve->numSegments());
        for (std::size_t s = 0; s < actual[i].curve->segs.size(); ++s)
            for (int p = 0; p < 4; ++p)
                CHECK(actual[i].curve->segs[s].ctrl[p].isApprox(reference[i].curve->segs[s].ctrl[p], 1e-12));
        CHECK(actual[i].status == reference[i].status);
        CHECK(isg::curveInsideFence(*actual[i].curve, input.area.geometry, 128));
        CHECK_FALSE(isg::curveSelfIntersectsBusiness(*actual[i].curve, 0.15));
        CHECK(actual[i].violation.max_obstacle_penetration == 0.0);
        CHECK_FALSE(isg::curveIntersectsObstaclesForAudit(*actual[i].curve, input.obstacles));
        const auto safety = isg::curveBoundarySafetyForInput(*actual[i].curve, input, 128);
        CHECK_FALSE(safety.intersects);
        CHECK_FALSE(safety.outside_road_edge);
    }
    if (actual.size() == 2)
        CHECK_FALSE(isg::curvesIntersectBusiness(*actual[0].curve, *actual[1].curve, 0.15));
}
