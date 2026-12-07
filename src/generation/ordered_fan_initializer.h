#pragma once

#include "generation/joint_candidate_search.h"
#include "generation/reference_channel.h"
#include "generation/straight_family_template.h"
#include "initialization/ordinary_curve_initializer.h"
#include "geometry/predicates.h"
#include "curve/curve_utils.h"
#include "utils.h"
#include <functional>
#include <map>
#include <set>
#include <unordered_set>

namespace isg {

/// 同入口、同向出口的右转横向换道扇形（两端切向近同向）不能套用90度转弯的半径排序。
/// 横移较远者先展开，其入口把手应不长于横移较近者；真正转弯仍由原半径排序约束。
/// 仅比较同侧、同切向、真实共享起点，避免把其它arm/掉头拉进同一排序链。
inline bool parallelFanHandlesOutOfOrder(const BezierCurve& a, const BezierCurve& b) {
    if (a.empty() || b.empty() || (a.startPt()-b.startPt()).norm()>1e-6 ||
        a.startTan().norm()<1e-8 || b.startTan().norm()<1e-8 ||
        a.endTan().norm()<1e-8 || b.endTan().norm()<1e-8) return false;
    const Vec2d t = a.startTan().normalized();
    if (t.dot(b.startTan().normalized())<0.999 ||
        t.dot(a.endTan().normalized())<0.90 || t.dot(b.endTan().normalized())<0.90) return false;
    const double side_a = cross2d(t,a.endPt()-a.startPt());
    const double side_b = cross2d(t,b.endPt()-b.startPt());
    if (side_a*side_b<=0) return false;
    const Vec2d delta_a=a.endPt()-a.startPt(), delta_b=b.endPt()-b.startPt();
    if(t.dot(delta_a)<=0 || t.dot(delta_b)<=0) return false;
    // 方位角而非仅横向距离决定次序，避免出口纵向错位时把物理左右序反转。
    const double bearing_a=std::atan2(std::abs(side_a),t.dot(delta_a));
    const double bearing_b=std::atan2(std::abs(side_b),t.dot(delta_b));
    if(std::abs(bearing_a-bearing_b)<1e-4) return false;
    const double h_a=(a.segs.front().ctrl[1]-a.startPt()).norm();
    const double h_b=(b.segs.front().ctrl[1]-b.startPt()).norm();
    return (bearing_a>bearing_b) ? h_a>h_b+0.01 : h_b>h_a+0.01;
}

/// 普通同入口/同出口组族共用自然参照；左右转和直行均参与，掉头保持独立语义。
/// 先审自然整族和稀疏单段域，失败才细化单段域，再按总附加段数补参考通道。
/// 每成员最多256个单段、128个两段，搜索节点/时限固定；不固定新种子或绕过最终联合审计。
inline std::map<ConnId,BezierCurve> initializeOrderedFans(
    const IntersectionInput& input,
    const std::function<bool(const Connectivity&,const BezierCurve&)>& admit,
    const std::function<bool(const Connectivity*)>& protected_member,
    std::map<ConnId,std::vector<BezierCurve>>* candidate_pools=nullptr,
    std::set<ConnId>* complete_single_coverage=nullptr) {
    std::map<std::string,std::vector<const Connectivity*>> families;
    for(const auto& c:input.connectivities) {
        if(c.turn_type!=ConnTurnType::TurnRight && c.turn_type!=ConnTurnType::TurnLeft &&
            c.turn_type!=ConnTurnType::Straight)continue;
        families[c.entry_lane_id+":"+c.exitGroupId+":"+std::to_string(int(c.turn_type))].push_back(&c);
    }
    std::map<ConnId,BezierCurve> result;
    for(auto& family:families) {
        auto& members=family.second;
        if(members.size()<2 || members.size()>8 ||
            std::any_of(members.begin(),members.end(),protected_member))continue;
        const auto entry=input.entryPtDir(members.front()->entry_lane_id);
        if(entry.second.norm()<1e-8)continue;
        const bool straight_contract=usesStraightEntryFamilyContract(input,*members.front());
        std::sort(members.begin(),members.end(),[&](const Connectivity* a,const Connectivity* b) {
            const auto x=input.exitPtDir(a->exit_lane_id),y=input.exitPtDir(b->exit_lane_id);
            const Vec2d dx=x.first-entry.first,dy=y.first-entry.first;
            const double ba=std::atan2(std::abs(cross2d(entry.second,dx)),entry.second.dot(dx));
            const double bb=std::atan2(std::abs(cross2d(entry.second,dy)),entry.second.dot(dy));
            return ba!=bb ? ba>bb : a->id<b->id;
        });
        std::vector<BezierCurve> natural;
        std::vector<std::vector<BezierCurve>> pools(members.size());
        std::vector<std::unordered_set<std::string>> seen(members.size());
        std::vector<std::size_t> singles(members.size(),0),multis(members.size(),0);
        const auto append=[&](std::size_t i,const BezierCurve& curve) {
            if(curve.empty() || (curve.numSegments()==1 ? singles[i]>=256 : multis[i]>=128))return;
            // 准入回调只依赖本成员与不变场景；失败项也精确去重，避免网格细化
            // 或参考参数退化时重复扫描相同物理几何，不以小数舍入合并不同曲线。
            std::string key;
            const std::size_t count=curve.segs.size();key.append(reinterpret_cast<const char*>(&count),sizeof(count));
            for(const auto& s:curve.segs)for(const auto& p:s.ctrl)for(int axis=0;axis<2;++axis) {
                const double v=p[axis];key.append(reinterpret_cast<const char*>(&v),sizeof(v));
            }
            if(!seen[i].insert(key).second)return;
            if(!admit(*members[i],curve))return;
            pools[i].push_back(curve);
            ++(curve.numSegments()==1 ? singles[i] : multis[i]);
        };
        for(std::size_t i=0;i<members.size();++i) {
            const auto x=input.exitPtDir(members[i]->exit_lane_id);
            natural.push_back(OrdinaryCurveInitializer().buildPreferredSingleCubic(
                entry.first,entry.second,x.first,x.second,members[i]->turn_type));
            append(i,natural.back());
        }
        std::vector<std::pair<std::size_t,std::size_t>> edges;
        for(std::size_t i=0;i<members.size();++i)for(std::size_t j=i+1;j<members.size();++j)edges.emplace_back(i,j);
        // 同段数内优先接近共同自然参照，避免按网格遍历顺序选到独立的畸变把手。
        const auto order_pools=[&]() {
            for(std::size_t i=0;i<members.size();++i) {
                const auto score=[&](const BezierCurve& c) {
                    const double length=std::max(1.0,(c.endPt()-c.startPt()).norm());
                    const auto& n=natural[i];
                    return ((c.segs.front().ctrl[1]-n.segs.front().ctrl[1]).norm()+
                        (c.segs.back().ctrl[2]-n.segs.back().ctrl[2]).norm())/length;
                };
                std::stable_sort(pools[i].begin(),pools[i].end(),[&](const BezierCurve& a,const BezierCurve& b) {
                    return a.numSegments()!=b.numSegments() ? a.numSegments()<b.numSegments() : score(a)<score(b);
                });
            }
        };
        const auto solve=[&]() {
            order_pools();
            std::vector<std::size_t> sizes;std::vector<std::vector<std::size_t>> costs;
            for(const auto& pool:pools){sizes.push_back(pool.size());costs.emplace_back();for(const auto& c:pool)costs.back().push_back(c.numSegments()-1);}
            return searchJointCandidatesByCost(sizes,edges,[&](std::size_t a,std::size_t ai,std::size_t b,std::size_t bi) {
                const auto& x=pools[a][ai];const auto& y=pools[b][bi];
                return (straight_contract && (!straightFamilyEntryPairCompatible(x,y) ||
                    straightFamilyControlChainsCross(x,y))) ||
                    parallelFanHandlesOutOfOrder(x,y) || curvesIntersectBusiness(x,y,0.15) ||
                    curvesHaveForbiddenAdherenceForAudit(x,y,0.15,1e-4);
            },costs,5000,150.0,[&](const std::vector<std::size_t>& selected) {
                if(!straight_contract)return true;
                std::vector<BezierCurve> plan;
                for(std::size_t i=0;i<selected.size();++i)plan.push_back(pools[i][selected[i]]);
                return straightFamilyEntrySpreadBalanced(plan);
            });
        };
        const auto coverage=[&](int divisions) {
            for(std::size_t i=0;i<members.size();++i) {
                const auto x=input.exitPtDir(members[i]->exit_lane_id);
                const auto b=ordinarySingleCubicHandleBounds(entry.first,entry.second,x.first,x.second,true,members[i]->turn_type);
                for(int a=1;a<=divisions;++a)for(int k=1;k<=divisions;++k) {
                    BezierCurve c;BezierSegment segment;
                    segment.ctrl={{entry.first,entry.first+b.start_dir*std::max(b.start_min,b.start_max*a/divisions),
                        x.first-b.end_dir*std::max(b.end_min,b.end_max*k/divisions),x.first}};
                    c.segs.push_back(segment);append(i,c);
                }
                // 所有网格项经过准入且没有容量截断，才能跳过后续同域重复扫描。
                if(divisions==30 && singles[i]<256 && complete_single_coverage)
                    complete_single_coverage->insert(members[i]->id);
            }
        };
        auto selection=solve();
        if(selection.status!=JointSearchStatus::Solved) {coverage(10);selection=solve();}
        if(selection.status!=JointSearchStatus::Solved) {coverage(30);selection=solve();}
        if(selection.status!=JointSearchStatus::Solved) {
            // 避让直行先给全族同一入口把手及有序P2的共同模板。只追加整族
            // 全部物理/形态合格且局部分布均衡的计划，不能逐条拿不同模板拼接。
            if(straight_contract) {
                std::vector<StraightFamilyFrame> frames;
                for(const auto* member:members) {
                    const auto x=input.exitPtDir(member->exit_lane_id);
                    frames.push_back({entry.first,entry.second,x.first,x.second});
                }
                std::size_t admitted=0;
                for(double station:{0.25,0.18,0.12,0.35})for(double offset:{2.,0.,-2.,4.})
                    for(double spread:{0.30,0.50,0.15})for(double alpha:{0.25,0.40,0.15}) {
                        if(admitted>=12)continue;
                        const auto plan=buildStraightFamilyWaypointTemplate(frames,station,offset,spread,alpha);
                        if(!straightFamilyEntrySpreadBalanced(plan))continue;
                        bool valid=true;
                        for(std::size_t i=0;i<plan.size();++i)if(!admit(*members[i],plan[i])){valid=false;break;}
                        if(!valid)continue;
                        for(std::size_t i=0;i<plan.size();++i)append(i,plan[i]);
                        ++admitted;
                    }
                selection=solve();
            }
        }
        if(selection.status!=JointSearchStatus::Solved) {
            // 每个成员的自然近邻和远端单段各给一个参考，保留障碍两侧的不同通道。
            // 单段和两段分别限额，不能因单段池已满而永久阻断必要多段的加入。
            std::vector<BezierCurve> references;
            for(const auto& pool:pools)if(!pool.empty()) {
                references.push_back(pool.front());
                if(pool.size()>1)references.push_back(pool.back());
            }
            for(std::size_t i=0;i<members.size();++i) {
                const auto x=input.exitPtDir(members[i]->exit_lane_id);
                for(const auto& reference:references) {
                    for(double cut:{0.35,0.65})for(double a:{0.5,1.0,1.5})for(double b:{0.6,1.0,1.4})
                        append(i,warpReferenceChannelEndpoints(reference,entry.first,entry.second,x.first,x.second,cut,a,b));
                    for(double cut:{0.20,0.50,0.80})for(double lateral:{-2.,0.,2.})
                        for(double alpha:{0.20,0.40,0.60})for(double join:{0.6,1.,1.4})
                            append(i,buildReferenceChannelCandidate(reference,entry.first,entry.second,x.first,x.second,cut,lateral,alpha,join));
                }
            }
            selection=solve();
        }
        if(candidate_pools)for(std::size_t i=0;i<members.size();++i)(*candidate_pools)[members[i]->id]=pools[i];
        if(selection.status==JointSearchStatus::Solved)
            for(std::size_t i=0;i<members.size();++i)result.emplace(members[i]->id,pools[i][selection.selected[i]]);
    }
    return result;
}

} // namespace isg
