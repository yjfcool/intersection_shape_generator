#pragma once

#include "curve/bezier.h"
#include "curve/curve_utils.h"
#include "utils.h"
#include <algorithm>
#include <vector>

namespace isg {

/// 同向共享入口族的端点契约。固定形态成员由调用方留作不可变邻居。
struct StraightFamilyFrame {
    Vec2d start, start_tangent, end, end_tangent;
};

/// 至少三条共享真实入口、同退出组、端部方向近同向的普通直行构成避让形态族。
/// 固定形态、短连接、相异出口方向不套用共同把手契约。
inline bool usesStraightEntryFamilyContract(const IntersectionInput& input,const Connectivity& member) {
    if(member.turn_type!=ConnTurnType::Straight || member.fixed_shape || member.exitGroupId.empty())return false;
    const auto entry=input.entryPtDir(member.entry_lane_id),reference=input.exitPtDir(member.exit_lane_id);
    if(entry.second.norm()<1e-8 || reference.second.norm()<1e-8 ||
        entry.second.normalized().dot(reference.second.normalized())<0.90)return false;
    std::size_t count=0;
    for(const auto& c:input.connectivities) {
        if(c.entry_lane_id!=member.entry_lane_id || c.exitGroupId!=member.exitGroupId || c.turn_type!=ConnTurnType::Straight)continue;
        const auto exit=input.exitPtDir(c.exit_lane_id);
        if(c.fixed_shape || exit.second.norm()<1e-8 || (exit.first-entry.first).norm()<15. ||
            reference.second.normalized().dot(exit.second.normalized())<0.995)return false;
        ++count;
    }
    return count>=3 && count<=8;
}

/// 共享入口的避让直行族采用共同第二控制点(P1)，第三控制点(P2)按出口左右序展开。
/// 不以控制折线代替真实曲线审计；本项只限制把手形态，实际不交/贴合和物理另行验证。
/// 全单段族不强制这一避让模板；存在两段成员时，单段替代也须与当前族模板兼容。
inline bool straightFamilyEntryPairCompatible(const BezierCurve& a,const BezierCurve& b) {
    if(a.empty() || b.empty())return false;
    if(a.numSegments()==1 && b.numSegments()==1)return true;
    if((a.startPt()-b.startPt()).norm()>1e-6 || a.startTan().norm()<1e-8 ||
        b.startTan().norm()<1e-8)return false;
    if((a.segs.front().ctrl[1]-b.segs.front().ctrl[1]).norm()>0.01)return false;
    const Vec2d along=a.startTan().normalized(),left(-along.y(),along.x());
    const double end_gap=(b.endPt()-a.endPt()).dot(left);
    if(std::abs(end_gap)<0.20)return false;
    const double control_gap=(b.segs.front().ctrl[2]-a.segs.front().ctrl[2]).dot(left);
    const double spread=control_gap/end_gap;
    return spread>=0.10 && spread<=0.90;
}

/// 完整控制链的真交叉检查；控制顶点0.01m邻域内相接不作为真交叉，
/// 共线首把手是模板的有意共用。两者都不作为真实曲线重合/交叉的豁免。
inline bool straightFamilyControlChainsCross(const BezierCurve& a,const BezierCurve& b) {
    const auto vertices=[](const BezierCurve& c) {
        std::vector<Vec2d> result;
        for(const auto& s:c.segs)for(const auto& p:s.ctrl)
            if(result.empty() || (p-result.back()).norm()>1e-9)result.push_back(p);
        return result;
    };
    const auto x=vertices(a),y=vertices(b);
    for(std::size_t i=1;i<x.size();++i)for(std::size_t j=1;j<y.size();++j) {
        const Vec2d u=x[i]-x[i-1],v=y[j]-y[j-1];
        if(std::abs(cross2d(u,v))<=1e-9*u.norm()*v.norm())continue;
        Vec2d p;
        if(!segmentsIntersect(x[i-1],x[i],y[j-1],y[j],&p))continue;
        if((p-x[i-1]).norm()<0.01 || (p-x[i]).norm()<0.01 ||
            (p-y[j-1]).norm()<0.01 || (p-y[j]).norm()<0.01)continue;
        return true;
    }
    return false;
}

/// 共同两段模板：路点使用同一纵向位置和展开比例，两侧把手共用长度。
/// 同切向、同横断面出口时，各成员的横向差仅由非负Bernstein权重展开，
/// 避免各条独立绕障产生扇出次序反转。物理和簇内外准入仍由调用方完成。
inline std::vector<BezierCurve> buildStraightFamilyWaypointTemplate(
    const std::vector<StraightFamilyFrame>& frames, double station,
    double lateral_offset, double spread, double alpha) {
    if (frames.size() < 2)
        return {};
    Vec2d start = Vec2d::Zero(), end = Vec2d::Zero();
    for (const auto& frame : frames) {
        if (frame.start_tangent.norm() < 1e-8 ||
            frame.end_tangent.norm() < 1e-8 ||
            (frame.start - frames.front().start).norm() > 1e-4 ||
            frame.start_tangent.normalized().dot(
                frames.front().start_tangent.normalized()) < 0.995 ||
            frame.end_tangent.normalized().dot(
                frames.front().end_tangent.normalized()) < 0.995)
            return {};
        start += frame.start;
        end += frame.end;
    }
    start /= static_cast<double>(frames.size());
    end /= static_cast<double>(frames.size());
    const Vec2d chord = end - start;
    if (chord.norm() < 15.0)
        return {};
    const Vec2d along = chord.normalized();
    const Vec2d normal(-along.y(), along.x());
    const Vec2d knot = start + station * chord + lateral_offset * normal;
    if ((knot - start).norm() < 0.3 || (end - knot).norm() < 0.3)
        return {};
    const Vec2d middle_tangent = (end - knot).normalized();
    const double first_handle = alpha * (knot - start).norm();
    const double second_handle = alpha * (end - knot).norm();
    std::vector<BezierCurve> curves;
    for (const auto& frame : frames) {
        const Vec2d member_knot = knot + spread * (frame.end - end);
        BezierSegment first, second;
        first.ctrl = {{frame.start,
            frame.start + first_handle * frame.start_tangent.normalized(),
            member_knot - first_handle * middle_tangent, member_knot}};
        second.ctrl = {{member_knot, member_knot + second_handle * middle_tangent,
            frame.end - second_handle * frame.end_tangent.normalized(), frame.end}};
        BezierCurve curve;
        curve.segs = {first, second};
        curves.push_back(std::move(curve));
    }
    return curves;
}

/// 在共同纵向断面复核扇出顺序；相同参数t的左右序不能替代此项检查。
/// 单调性保证断面插值唯一，精确业务相交及贴合审计仍须单独执行。
inline bool straightFamilyCrossSectionsOrdered(
    const std::vector<BezierCurve>& curves, const Vec2d& forward) {
    if (curves.size() < 2 || forward.norm() < 1e-8)
        return false;
    const Vec2d along = forward.normalized();
    const Vec2d normal(-along.y(), along.x());
    std::vector<std::vector<Vec2d>> projected;
    double low = -1e30, high = 1e30;
    for (const auto& curve : curves) {
        std::vector<Vec2d> points;
        for (const auto& point : curve.sampleByArcLength(96)) {
            const Vec2d p(point.dot(along), point.dot(normal));
            if (!points.empty() && p.x() < points.back().x() - 1e-6)
                return false;
            points.push_back(p);
        }
        if (points.size() < 2)
            return false;
        low = std::max(low, points.front().x());
        high = std::min(high, points.back().x());
        projected.push_back(std::move(points));
    }
    if (high <= low)
        return false;
    const auto lateral = [](const std::vector<Vec2d>& points, double station) {
        auto it = std::lower_bound(points.begin(), points.end(), station,
            [](const Vec2d& point, double value) { return point.x() < value; });
        if (it == points.begin()) return it->y();
        if (it == points.end()) return points.back().y();
        const Vec2d& before = *(it - 1);
        const double t = (station - before.x()) /
            std::max(1e-12, it->x() - before.x());
        return before.y() + t * (it->y() - before.y());
    };
    for (std::size_t i = 0; i < curves.size(); ++i) {
        for (std::size_t j = i + 1; j < curves.size(); ++j) {
            const double expected = (curves[j].endPt() - curves[i].endPt()).dot(normal);
            if (std::abs(expected) < 1e-4)
                return false;
            for (int k = 1; k < 48; ++k) {
                const double station = low + (high - low) * k / 48.0;
                const double delta = lateral(projected[j], station) -
                                     lateral(projected[i], station);
                if (delta * expected < -1e-6)
                    return false;
            }
        }
    }
    return true;
}

/// 避让直行族的局部分布按出口车道间距归一化；同一纵向断面相邻间距的
/// 展开比例不得相差超过2倍。共同入口处间距自然趋零，不设置绝对最小间距。
/// 该检验同时限制控制链交叉，避免只看Bezier曲线不交而保留互穿把手。
inline bool straightFamilyEntrySpreadBalanced(const std::vector<BezierCurve>& curves) {
    if(curves.empty())return false;
    if(curves.size()<2)return true;
    bool avoidance=false;
    for(const auto& c:curves){if(c.empty())return false;avoidance=avoidance||c.numSegments()>1;}
    if(!avoidance)return true;
    const Vec2d along=curves.front().startTan().normalized(),left(-along.y(),along.x());
    if(!straightFamilyCrossSectionsOrdered(curves,along))return false;
    for(std::size_t i=0;i<curves.size();++i)for(std::size_t j=i+1;j<curves.size();++j)
        if(!straightFamilyEntryPairCompatible(curves[i],curves[j]) ||
            straightFamilyControlChainsCross(curves[i],curves[j]))return false;
    std::vector<std::size_t> order;
    std::vector<std::vector<Vec2d>> projected;
    double low=-1e30,high=1e30;
    for(std::size_t i=0;i<curves.size();++i) {
        order.push_back(i);projected.emplace_back();
        for(const auto& p:curves[i].sampleByArcLength(96))projected.back().push_back({p.dot(along),p.dot(left)});
        low=std::max(low,projected.back().front().x());high=std::min(high,projected.back().back().x());
    }
    std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){
        return curves[a].endPt().dot(left)<curves[b].endPt().dot(left);
    });
    const auto at=[](const std::vector<Vec2d>& points,double s) {
        auto it=std::lower_bound(points.begin(),points.end(),s,[](const Vec2d& p,double v){return p.x()<v;});
        if(it==points.begin())return it->y();if(it==points.end())return points.back().y();
        const auto& p=*(it-1);return p.y()+(it->y()-p.y())*(s-p.x())/std::max(1e-12,it->x()-p.x());
    };
    for(int k=2;k<=40;++k) {
        const double s=low+(high-low)*k/48.;double minimum=1e30,maximum=0;
        for(std::size_t i=1;i<order.size();++i) {
            const auto a=order[i-1],b=order[i];
            const double expected=(curves[b].endPt()-curves[a].endPt()).dot(left);
            if(expected<0.20)return false;
            const double ratio=(at(projected[b],s)-at(projected[a],s))/expected;
            minimum=std::min(minimum,ratio);maximum=std::max(maximum,ratio);
        }
        if(minimum<1e-7 || maximum>2.0*minimum+1e-5)return false;
    }
    return true;
}

}  // namespace isg
