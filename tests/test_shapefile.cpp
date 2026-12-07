#include <catch2/catch_test_macros.hpp>

#include "io/iodata_shapefile.h"
#include "utils/shapefile.hpp"

// 读回实际 SHP/DBF，而非只检查导出辅助函数，覆盖分段、点序和属性的一致性。
TEST_CASE("Control layer preserves every cubic control and never exports samples",
          "[shapefile][ctrlpts]") {
    const std::string dir = std::string(PROJECT_ROOT_DIR) +
        "/cmake-build-fast/ctrlpts-regression/export";
    isg::IntersectionOutput output;
    isg::ConnectivityCurve connection;
    connection.id = "curved";
    connection.curve = std::make_shared<isg::BezierCurve>();
    isg::BezierSegment first, second, disconnected;
    first.ctrl = {{isg::Vec2d(0, 0), isg::Vec2d(3, 0),
                   isg::Vec2d(3, 0), isg::Vec2d(6, 4)}};
    // 第二段再次经过旧控制点；全局去重会丢失该点，错误连接至终点。
    second.ctrl = {{isg::Vec2d(6, 4), isg::Vec2d(9, 8),
                    isg::Vec2d(3, 0), isg::Vec2d(0, 0)}};
    disconnected.ctrl = {{isg::Vec2d(20, 0), isg::Vec2d(21, 1),
                          isg::Vec2d(22, 1), isg::Vec2d(23, 0)}};
    connection.curve->segs = {first, second, disconnected};
    connection.geometry.points = {isg::Vec3d(0, 0, 7),
                                  isg::Vec3d(2, 1, 8), isg::Vec3d(6, 4, 9)};
    output.connectivity_curves.push_back(connection);
    isg::ConnectivityCurve polyline;
    polyline.id = "polyline-only";
    polyline.motor_logic = isg::MotorLogicType::NonMotorLogic;
    polyline.geometry = connection.geometry;
    output.connectivity_curves.push_back(polyline);
    polyline.id = "empty-bezier";
    polyline.motor_logic = isg::MotorLogicType::MotorLogic;
    polyline.curve = std::make_shared<isg::BezierCurve>();
    output.connectivity_curves.push_back(polyline);

    REQUIRE(isg::save(output, dir, "test"));
    std::vector<IsgDbfField> fields;
    std::vector<ShapeRecord> records;
    int32_t type = 0;
    double box[6] = {};
    REQUIRE(ShapefileEngine::read(dir, "test_ctrlpts", fields, records, type, box));
    REQUIRE(type == SHP_POLYLINEZ);
    REQUIRE(records.size() == 1);
    REQUIRE(records[0].attributes[0] == "curved");
    REQUIRE(records[0].attributes[1] == "3");
    REQUIRE(records[0].parts == std::vector<int32_t>{0, 4, 8});
    REQUIRE(records[0].points.size() == 12);
    for (std::size_t s = 0; s < connection.curve->segs.size(); ++s) {
        for (std::size_t p = 0; p < 4; ++p) {
            const auto& expected = connection.curve->segs[s].ctrl[p];
            CHECK(records[0].points[s * 4 + p][0] == expected.x());
            CHECK(records[0].points[s * 4 + p][1] == expected.y());
        }
    }

    // 控制点导出不改中心线，geometry-only 记录仍在中心线图层且保留原始 Z。
    REQUIRE(ShapefileEngine::read(dir, "test_lanes", fields, records, type, box));
    REQUIRE(records.size() == 3);
    for (const auto& record : records) {
        REQUIRE(record.points.size() == connection.geometry.points.size());
        for (std::size_t p = 0; p < record.points.size(); ++p) {
            CHECK(record.points[p][0] == connection.geometry.points[p].x());
            CHECK(record.points[p][1] == connection.geometry.points[p].y());
            CHECK(record.points[p][2] == connection.geometry.points[p].z());
        }
    }
}
