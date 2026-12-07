#pragma once

#include "types.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace isg {
namespace nonmotor_detail {

struct ThinnedPolyline {
    LineString2d geometry;
    bool feasible = false;
};

/// 沿最终拟合折线作有界、保序抽稀。曲率大的位置使用更细的候选站距，
/// 弦的形态误差及高程误差均受error限制；每个输出弦的XY长度严格大于minimum。
/// 最短段数动态规划每站最多回看96个候选，不枚举点组合；最多32768个候选。
/// 候选允许在线性段内插值，以消除各圆角独立采样的短尾段；首尾XYZ不变。
/// accept检查完整候选弦的物理约束，返回不可行时保留原几何供调用方明确诊断。
template<class Accept>
ThinnedPolyline thinNonmotorPolyline(const LineString2d& source, double minimum, double error,
    const Vec2d& entry_direction, const Vec2d& exit_direction, bool preserve_tangents, Accept accept) {
    ThinnedPolyline result; result.geometry = source;
    if (minimum <= 0) { result.feasible = true; return result; }
    if (source.points.size() < 2) return result;
    error = std::max(1e-5,error);
    const double required = minimum+1e-6;
    std::vector<double> curvature(source.points.size(),0);
    for (size_t i=1;i+1<source.points.size();++i) {
        const Vec2d a=source.points[i].xy()-source.points[i-1].xy();
        const Vec2d b=source.points[i+1].xy()-source.points[i].xy();
        const double denominator=a.norm()*b.norm()*(a+b).norm();
        if (denominator>1e-12) curvature[i]=2*std::abs(a.x()*b.y()-a.y()*b.x())/denominator;
    }
    std::vector<Vec3d> nodes{source.points.front()};
    std::vector<double> stations{0}, curves{curvature.front()};
    const size_t invalid=std::numeric_limits<size_t>::max();
    std::vector<size_t> original_edge{invalid};
    std::vector<size_t> anchors{0};
    for (size_t i=1;i<source.points.size();++i) {
        const double length=(source.points[i].xy()-source.points[i-1].xy()).norm();
        if (length<1e-10) {
            if ((source.points[i]-source.points[i-1]).norm()>error) return result;
            continue;
        }
        const double k=std::max(curvature[i-1],curvature[i]);
        const double grid=k>1.0 ? 0.01 : 0.025;
        if (nodes.size()+std::ceil(length/grid)>32768) return result;
        const size_t count=std::max(size_t(1),size_t(std::ceil(length/grid)));
        const Vec3d from=source.points[i-1]; const double start=stations.back();
        const size_t source_begin=nodes.size()-1;
        if(length>2*required) anchors.push_back(source_begin);
        for (size_t j=1;j<=count;++j) {
            const double fraction=double(j)/count;
            nodes.push_back(from+(source.points[i]-from)*fraction);
            stations.push_back(start+length*fraction); curves.push_back(k);
            original_edge.push_back(source_begin);
        }
        if(length>2*required) anchors.push_back(nodes.size()-1);
    }
    if (nodes.size()<2) return result;
    nodes.front()=source.points.front(); nodes.back()=source.points.back();
    // 短连接两侧的长直段不能同时锁定相距不足最小点距的两个端点，保留前一形态锚点。
    std::vector<size_t> separated{0};
    for(size_t index:anchors) if((nodes[index].xy()-nodes[separated.back()].xy()).norm()>required)
        separated.push_back(index);
    if(separated.size()>1 && (nodes.back().xy()-nodes[separated.back()].xy()).norm()<=required)
        separated.pop_back();
    anchors=std::move(separated);
    std::vector<size_t> cost(nodes.size(),invalid), previous(nodes.size(),invalid);
    cost[0]=0;
    // 端部以同等站距的原拟合弦作为比较基准；一般保持5度，短挂接不施加不可满足的更严门槛。
    const auto end_cos=[&](bool entering, const Vec2d& direction) {
        if(direction.norm()<1e-9) return -1.0;
        double station=0;
        const auto origin=entering ? source.points.front() : source.points.back();
        for(size_t step=1;step<source.points.size();++step) {
            const size_t a=entering ? step-1 : source.points.size()-step;
            const size_t b=entering ? step : a-1;
            const double length=(source.points[b].xy()-source.points[a].xy()).norm();
            if(station+length>=required*1.15 || step+1==source.points.size()) {
                const double fraction=std::min(1.0,(required*1.15-station)/std::max(length,1e-12));
                const Vec2d chord=(source.points[a]+(source.points[b]-source.points[a])*fraction-origin).xy();
                return std::min(std::cos(5.0*PI/180.0),(entering ? 1 : -1)*chord.normalized().dot(direction.normalized()));
            }
            station+=length;
        }
        return -1.0;
    };
    const double entry_cos=end_cos(true,entry_direction),exit_cos=end_cos(false,exit_direction);
    size_t anchor=0;
    for (size_t end=1;end<nodes.size();++end) {
        while(anchor+1<anchors.size() && anchors[anchor+1]<end) ++anchor;
        const size_t first=std::max(anchors[anchor],end>96 ? end-96 : 0);
        std::vector<size_t> starts;
        if (original_edge[end]!=invalid && std::max(original_edge[end],anchors[anchor])<first)
            starts.push_back(std::max(original_edge[end],anchors[anchor]));
        for(size_t j=first;j<end;++j) starts.push_back(j);
        for (size_t begin:starts) {
            if (cost[begin]==invalid || (cost[end]!=invalid && cost[begin]+1>=cost[end])) continue;
            const bool original_straight=original_edge[end]!=invalid && begin>=original_edge[end];
            if (!original_straight && stations[end]-stations[begin]>2.0) continue;
            const Vec2d chord=nodes[end].xy()-nodes[begin].xy(); const double length=chord.norm();
            if (length<=required) continue;
            if (preserve_tangents &&
                ((begin==0 && entry_direction.norm()>1e-9 && chord.dot(entry_direction.normalized())<length*entry_cos-1e-9) ||
                 (end+1==nodes.size() && exit_direction.norm()>1e-9 && chord.dot(exit_direction.normalized())<length*exit_cos-1e-9))) continue;
            double last_projection=0, max_curvature=0;
            bool fits=true;
            for (size_t j=begin+1;j<end;++j) {
                const Vec2d delta=nodes[j].xy()-nodes[begin].xy();
                const double projection=delta.dot(chord)/(length*length);
                const double fraction=std::max(0.0,std::min(1.0,projection));
                if ((delta-chord*fraction).norm()>error || projection<last_projection-error/length-1e-8 ||
                    std::abs(nodes[j].z()-(nodes[begin].z()+(nodes[end].z()-nodes[begin].z())*fraction))>error) {
                    fits=false; break;
                }
                last_projection=projection; max_curvature=std::max(max_curvature,curves[j]);
            }
            // 弦高近似k*L²/8提供曲率上限，最小间距处由上面的精确偏差兜底。
            const double target=max_curvature>1e-9 ? std::max(required,std::sqrt(8*error/max_curvature)) : 2.0;
            // 常规圆角再以约0.22弧度转向量限制弦长；小曲率允许更长的弦，
            // 1米半径附近保持约0.25米，防止大幅抽稀新增尖折。高曲率短折点由精确误差裁决。
            if(max_curvature>1e-5 && max_curvature<=1.05 && !original_straight &&
                length>std::max({0.25,required*1.15,0.22/max_curvature})) continue;
            if (!fits || (!original_straight && length>1.5*target) || !accept(nodes[begin],nodes[end])) continue;
            cost[end]=cost[begin]+1; previous[end]=begin;
        }
    }
    if (previous.back()==invalid) return result;
    result.geometry.points.clear();
    for (size_t index=nodes.size()-1;index!=invalid;index=previous[index])
        result.geometry.points.push_back(nodes[index]);
    std::reverse(result.geometry.points.begin(),result.geometry.points.end());
    // 保护点只约束形态，不应把原有长直进出段加密；精确共线且高程线性的点可再次合并。
    LineString2d compact;
    for(const auto& point:result.geometry.points) {
        while(compact.points.size()>=2) {
            const auto& a=compact.points[compact.points.size()-2]; const auto& b=compact.points.back();
            const Vec2d chord=point.xy()-a.xy(); const double squared=chord.squaredNorm();
            if(squared<1e-12) break;
            const double fraction=(b.xy()-a.xy()).dot(chord)/squared;
            if(fraction<=0 || fraction>=1 || (b.xy()-a.xy()-chord*fraction).norm()>1e-8 ||
                std::abs(b.z()-(a.z()+(point.z()-a.z())*fraction))>1e-8 || !accept(a,point)) break;
            compact.points.pop_back();
        }
        compact.points.push_back(point);
    }
    result.geometry=std::move(compact);
    result.feasible=true;
    return result;
}

} // namespace nonmotor_detail
} // namespace isg
