#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
// 专项验证内部道路偏移/截取工具；包含实现避免为测试扩大生产公共API。
// 本目标链接静态库时使用本翻译单元的提取器定义，不重复提取库内同名对象。
#include "nonmotor/nonmotor_backbone_extractor.cpp"

namespace {

/// 两侧骨干Z各自线性变化；道路末尾越过目标骨干，用于验证内部段求交和尾部删除。
struct Fixture {
    isg::Primitive first{"first","first",isg::NonMotorBackboneEdgeType::CrosswalkSpine,
        {0,10,20},{0,0,10},true,true};
    isg::Primitive second{"second","second",isg::NonMotorBackboneEdgeType::CrosswalkSpine,
        {8,-3,30},{14,-3,36},true,true};
    std::vector<isg::Vec3d> road{{-2,0,4},{0,0,5},{4,0,7},{8,-4,9},{8,-8,11},{8,-10,12}};
    isg::Vec2d center{10,10};
    isg::NonMotorGapOptions options;
};

} // namespace

// 原末段无限线回接会保留回折尾巴；有限交点截取必须保留原内部拐点和Z、公共点沿骨干插值。
TEST_CASE("Road gap clips internal finite offset intersections without terminal reversal",
          "[road_gap][finite_clip]") {
    using namespace isg;
    Fixture f;
    const bool reverse = GENERATE(false,true);
    if(reverse)std::reverse(f.road.begin(),f.road.end());
    auto points=f.road;
    REQUIRE(shiftedRoadGap(points,f.center,reverse?f.second:f.first,reverse,
                          reverse?f.first:f.second,!reverse,f.options));
    if(reverse)std::reverse(points.begin(),points.end());
    REQUIRE(points.size()==3);
    const double corner=0.9*(std::sqrt(2.0)-1.0);
    CHECK(dist(points[0],Vec3d(0,0.9))<1e-9);
    CHECK(points[0].z()==Catch::Approx(10.9));
    CHECK(dist(points[1],Vec3d(4+corner,0.9))<1e-9);
    CHECK(points[1].z()==Catch::Approx(7));
    CHECK(dist(points[2],Vec3d(7.9+corner,-3))<1e-9);
    CHECK(points[2].z()==Catch::Approx(29.9+corner));
    CHECK(simpleRoadGapPath(points));
    for(size_t i=1;i<points.size();++i) CHECK(points[i].x()>points[i-1].x());
}

// 来源面裁剪只留下中段时，首尾向外延长仍可接入；不能向内使用末段支撑线跳过真实转折。
TEST_CASE("Road gap retains bounded outward terminal extensions",
          "[road_gap][finite_clip]") {
    using namespace isg;
    Fixture f;
    f.road={{1,0,4},{4,0,7},{8,-4,9}};
    f.second.first={10,-5,30};f.second.last={15,-5,35};
    REQUIRE(shiftedRoadGap(f.road,f.center,f.first,false,f.second,true,f.options));
    REQUIRE(f.road.size()==3);
    CHECK(f.road.front().x()==Catch::Approx(0));
    CHECK(f.road.front().y()==Catch::Approx(0.9));
    CHECK(f.road.back().y()==Catch::Approx(-5));
    CHECK(f.road.back().x()>10);
    CHECK(simpleRoadGapPath(f.road));
}

// 失败不改写调用方道路；覆盖调整超限、反转骨干、无真实交点、交点逆序及过长尖角。
TEST_CASE("Finite road clipping keeps endpoint ordering and geometric rejection gates",
          "[road_gap][finite_clip]") {
    using namespace isg;
    Fixture f;
    SECTION("bounded adjustment") {f.options.endpoint_adjustment=0.1;}
    SECTION("would reverse the first spine") {f.first.first={0,0.5,20};}
    SECTION("parallel with no finite intersection") {
        f.first.first={-10,-20,20};f.first.last={-10,-10,10};
        f.road={{0,-2,4},{0,-4,5},{0,-8,7}};
    }
    SECTION("the first intersection lies after the second") {
        std::swap(f.first,f.second);
    }
    SECTION("the first terminal ray would need an inward extrapolation") {
        f.first.first={20,10,20};f.first.last={20,0,10};
    }
    SECTION("near reversal has an excessive miter") {
        f.road={{-2,0,4},{4,0,7},{-1,0.01,9},{8,-10,12}};
    }
    const auto original=f.road;
    CHECK_FALSE(shiftedRoadGap(f.road,f.center,f.first,false,f.second,true,f.options));
    CHECK(f.road==original);
}
