#pragma once

#include "curve/bezier.h"

namespace isg {

/// 在整条参考通道上平滑分配端点位移，而非只移动一个路点。
/// 三次smoothstep的端部导数为零；目标端部把手再投影到真实切向，
/// 内部把手共用一个切向。仅构造候选，物理、形态和配对仍须独立审计。
inline BezierCurve warpReferenceChannelEndpoints(
    const BezierCurve& reference, const Vec2d& start, const Vec2d& start_tangent,
    const Vec2d& end, const Vec2d& end_tangent, double cut = 0.5,
    double start_scale = 1.0, double end_scale = 1.0) {
    if ((reference.numSegments()!=1 && reference.numSegments()!=2) ||
        start_tangent.norm()<1e-8 || end_tangent.norm()<1e-8 ||
        cut<=0 || cut>=1 || start_scale<=0 || end_scale<=0) return {};
    if(reference.numSegments()==2 &&
        (reference.segs[0].ctrl[3]-reference.segs[1].ctrl[0]).norm()>1e-8)return {};
    BezierCurve result=reference;
    if(reference.numSegments()==1) {
        const auto& p=reference.segs[0].ctrl;
        const Vec2d a=(1-cut)*p[0]+cut*p[1], b=(1-cut)*p[1]+cut*p[2],
            c=(1-cut)*p[2]+cut*p[3];
        const Vec2d d=(1-cut)*a+cut*b,e=(1-cut)*b+cut*c,k=(1-cut)*d+cut*e;
        BezierSegment first,last;first.ctrl={{p[0],a,d,k}};last.ctrl={{k,e,c,p[3]}};
        result.segs={first,last};
    } else cut=0.5;
    const Vec2d delta0=start-reference.startPt(),delta1=end-reference.endPt();
    const auto value=[](double t){return t*t*(3-2*t);};
    const auto derivative=[](double t){return 6*t*(1-t);};
    const double stations[]={0,cut,1};
    for(int s=0;s<2;++s) {
        const double u=stations[s],v=stations[s+1],span=v-u;
        const double weights[]={value(u),value(u)+span*derivative(u)/3,
            value(v)-span*derivative(v)/3,value(v)};
        for(int k=0;k<4;++k)result.segs[s].ctrl[k]+=(1-weights[k])*delta0+weights[k]*delta1;
    }
    auto& first=result.segs[0].ctrl;auto& last=result.segs[1].ctrl;
    first[1]=start+start_scale*(first[1]-first[0]).norm()*start_tangent.normalized();first[0]=start;
    last[2]=end-end_scale*(last[3]-last[2]).norm()*end_tangent.normalized();last[3]=end;
    const Vec2d incoming=first[3]-first[2],outgoing=last[1]-last[0];
    if(incoming.norm()<1e-8 || outgoing.norm()<1e-8)return {};
    Vec2d tangent=incoming.normalized()+outgoing.normalized();
    if(tangent.norm()<1e-8)return {};
    tangent.normalize();first[2]=first[3]-incoming.norm()*tangent;
    last[1]=last[0]+outgoing.norm()*tangent;
    return result;
}

/// 从安全的一段或两段参考曲线构造两段共通道候选。路点及其切向来自参考几何，并按目标曲线
/// 两端相对参考曲线的位移线性平移；新成员端点与端点G1保持不变。侧移和把手长度
/// 只是候选参数，不能替代硬约束审计。
inline BezierCurve buildReferenceChannelCandidate(
    const BezierCurve& reference, const Vec2d& start, const Vec2d& start_tangent,
    const Vec2d& end, const Vec2d& end_tangent, double cut,
    double lateral_offset, double start_fraction, double join_scale = 1.0) {
    if ((reference.numSegments() != 1 && reference.numSegments() != 2) || cut <= 0.0 || cut >= 1.0 ||
        start_tangent.norm() < 1e-8 || end_tangent.norm() < 1e-8)
        return {};
    if (reference.numSegments() == 2) {
        // 已找到的安全两段通道也可为阻塞邻居提供参考，不能只允许单段作参考：
        // 否则A因物理约束必须两段，B又因A而必须同通道时，候选传播会永久断开。
        const auto& first=reference.segs.front().ctrl;
        const auto& last=reference.segs.back().ctrl;
        const Vec2d incoming=first[3]-first[2],outgoing=last[1]-last[0];
        if((first[3]-last[0]).norm()>1e-6 || incoming.norm()<1e-8 || outgoing.norm()<1e-8 ||
            incoming.normalized().dot(outgoing.normalized())<0.98) return {};
        const Vec2d tangent=(incoming.normalized()+outgoing.normalized()).normalized();
        const Vec2d normal(-tangent.y(),tangent.x());
        const Vec2d knot=first[3]+(cut-0.5)*0.5*reference.arcLength()*tangent+
            (1.0-cut)*(start-first[0])+cut*(end-last[3])+lateral_offset*normal;
        const double length=(knot-start).norm();
        if(length<0.30 || (end-knot).norm()<0.30) return {};
        BezierSegment a,b;
        a.ctrl={{start,start+start_fraction*length*start_tangent.normalized(),
            knot-join_scale*incoming.norm()*tangent,knot}};
        b.ctrl={{knot,knot+outgoing.norm()*tangent,
            end-(last[3]-last[2]).norm()*end_tangent.normalized(),end}};
        BezierCurve result;result.segs={a,b};return result;
    }
    const auto& c = reference.segs.front().ctrl;
    const Vec2d a = (1.0 - cut) * c[0] + cut * c[1];
    const Vec2d b = (1.0 - cut) * c[1] + cut * c[2];
    const Vec2d d = (1.0 - cut) * c[2] + cut * c[3];
    const Vec2d e = (1.0 - cut) * a + cut * b;
    const Vec2d f = (1.0 - cut) * b + cut * d;
    const Vec2d original_knot = (1.0 - cut) * e + cut * f;
    const Vec2d derivative = f - original_knot;
    if (derivative.norm() < 1e-8) return {};
    const Vec2d tangent = derivative.normalized();
    const Vec2d normal(-tangent.y(), tangent.x());
    const Vec2d start_delta = start - c[0];
    const Vec2d end_delta = end - c[3];
    const Vec2d knot = original_knot + (1.0 - cut) * start_delta +
        cut * end_delta + lateral_offset * normal;
    const double first_length = (knot - start).norm();
    const double second_length = (end - knot).norm();
    if (first_length < 0.30 || second_length < 0.30) return {};
    BezierSegment first, second;
    first.ctrl = {{start, start + start_fraction * first_length * start_tangent.normalized(),
        knot - join_scale * (original_knot - e).norm() * tangent, knot}};
    second.ctrl = {{knot, knot + derivative.norm() * tangent,
        end - (c[3] - d).norm() * end_tangent.normalized(), end}};
    BezierCurve result;
    result.segs = {first, second};
    return result;
}

/// 平移两段曲线的内部路点及相邻把手，保持端点、端点切向和内部G1不变。
/// 该局部变体用于联合搜索在已有安全 waypoint 附近连续调整通道位置。
inline BezierCurve offsetTwoSegmentWaypoint(
    const BezierCurve& source, double longitudinal_offset,
    double lateral_offset) {
    if (source.numSegments() != 2) return {};
    const Vec2d tangent = source.segs.front().evalDeriv1(1.0);
    if (tangent.norm() < 1e-8) return {};
    const Vec2d direction = tangent.normalized();
    const Vec2d normal(-direction.y(), direction.x());
    const Vec2d delta = longitudinal_offset * direction +
        lateral_offset * normal;
    BezierCurve result = source;
    result.segs[0].ctrl[2] += delta;
    result.segs[0].ctrl[3] += delta;
    result.segs[1].ctrl[0] += delta;
    result.segs[1].ctrl[1] += delta;
    return result;
}

}  // namespace isg
