#pragma once

#include "curve/bezier.h"
#include "curve/curve_utils.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace isg {

/// 沿真正RoadEdge内折点构造合法段数的两段G1候选。
/// 旧的局部顶点链有4—6段，普通形态门禁会在物理审计前拒绝整条链；
/// 此处每次只选一个内折点作路点，并独立保留该点两侧切向，覆盖回折走廊。
/// 最多12个显著折点×两侧×4偏移×3切向×5把手档，物理/形态/同簇由调用方审计。
inline std::vector<BezierCurve> buildRoadEdgeBendCandidates(
    const Boundary& boundary,const Vec2d& start,const Vec2d& start_tangent,
    const Vec2d& end,const Vec2d& end_tangent,double clearance) {
    std::vector<BezierCurve> result;
    if(boundary.type!=Boundary::Type::RoadEdge || start_tangent.norm()<1e-8 ||
        end_tangent.norm()<1e-8 || (end-start).norm()<1e-6)return result;
    std::vector<Vec2d> points;
    for(const auto& p:boundary.geometry.points)
        if(points.empty() || (p.xy()-points.back()).norm()>1e-8)points.push_back(p.xy());
    if(points.size()<3)return result;
    struct Bend {std::size_t index;double strength;};std::vector<Bend> bends;
    for(std::size_t i=1;i+1<points.size();++i) {
        const Vec2d in=(points[i]-points[i-1]).normalized(),out=(points[i+1]-points[i]).normalized();
        const double strength=1.-in.dot(out);
        if(strength>=1.-std::cos(10.*DEG2RAD))bends.push_back({i,strength});
    }
    std::stable_sort(bends.begin(),bends.end(),[](const Bend& a,const Bend& b){return a.strength>b.strength;});
    if(bends.size()>12)bends.resize(12);
    const Vec2d forward=end-start,T0=start_tangent.normalized(),T1=end_tangent.normalized();
    const double base=std::max(0.30,clearance);
    for(const auto& bend:bends) {
        const auto i=bend.index;const Vec2d in=(points[i]-points[i-1]).normalized(),out=(points[i+1]-points[i]).normalized();
        Vec2d tangent=in+out;if(tangent.norm()<1e-8)tangent=in;tangent.normalize();
        const Vec2d normal(-tangent.y(),tangent.x());
        std::vector<Vec2d> directions;
        for(auto direction:std::vector<Vec2d>{in,out,tangent}) {
            if(direction.dot(forward)<0)direction=-direction;
            bool duplicate=false;for(const auto& d:directions)if(d.dot(direction)>1.-1e-10)duplicate=true;
            if(!duplicate)directions.push_back(direction);
        }
        for(double side:{-1.,1.})for(double extra:{0.05,0.30,0.60,1.0}) {
            const Vec2d knot=points[i]+side*(base+extra)*normal;
            if((knot-start).norm()<0.30 || (end-knot).norm()<0.30)continue;
            for(const auto& middle:directions)for(double alpha:{0.24,0.32,0.40,0.50,0.60})
                result.push_back(makeCurveFromKnots({start,knot,end},{T0,middle,T1},alpha));
        }
    }
    return result;
}

} // namespace isg
