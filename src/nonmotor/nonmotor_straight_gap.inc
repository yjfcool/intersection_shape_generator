// 由nonmotor_backbone_extractor.cpp在道路Gap几何工具之后包含。
namespace {

/// 外围非机动直行的机动生成结果；只接受成功几何，不使用输入中的历史参考折线。
struct StraightGapSource {
    const Connectivity* connection;
    const ConnectivityCurve* curve;
};

/// 顶层最终机非净距审计只追加告警、不改变机动来源形态；允许读取这种最终结果。
/// 其它Degraded/硬失败仍不得作为骨干来源。
bool usableStraightSourceStatus(const ConnectivityCurve& curve) {
    if (curve.status==CurveStatus::OK) return true;
    if (curve.status!=CurveStatus::Degraded || curve.violation.reason.empty()) return false;
    std::istringstream reasons(curve.violation.reason);
    std::string reason;
    while (std::getline(reasons,reason,';')) {
        const auto begin=reason.find_first_not_of(' ');
        if (begin==std::string::npos || reason.find("nonmotor clearance conflict:",begin)!=begin) return false;
    }
    return true;
}

/// 按连接ID稳定排列，避免输入数组反序改变同等候选的选择。
std::vector<StraightGapSource> straightGapSources(const IntersectionInput& input,
    const std::vector<ConnectivityCurve>& curves, std::vector<std::string>& diagnostics) {
    std::vector<StraightGapSource> sources;
    for (const auto& connection:input.connectivities) {
        if (!usesMotorStraightBackboneGap(connection,input)) continue;
        const auto curve=std::find_if(curves.begin(),curves.end(),[&](const ConnectivityCurve& c) {
            return c.id==connection.id && c.entry_lane_id==connection.entry_lane_id &&
                c.exit_lane_id==connection.exit_lane_id;
        });
        if (curve==curves.end() || curve->motor_logic!=MotorLogicType::MotorLogic ||
            !usableStraightSourceStatus(*curve) || !simpleRoadGapPath(curve->geometry.points)) {
            diagnostics.push_back("straight backbone source unavailable: "+connection.id);
            sources.push_back({&connection,nullptr});
            continue;
        }
        sources.push_back({&connection,&*curve});
    }
    std::sort(sources.begin(),sources.end(),[](const StraightGapSource& a,const StraightGapSource& b) {
        return a.connection->id<b.connection->id;
    });
    return sources;
}

/// 无横道的组骨干右端/左端有明确所属关系；来源不可用时也不得悄悄换回RoadEdge路径。
bool reservedStraightPair(const StraightGapSource& source,
    const Primitive& first,bool first_start,const Primitive& second,bool second_start) {
    const auto& c=*source.connection;
    const auto entry=[&](const Primitive& p,bool start) {return p.source_id=="group_"+c.enterGroupId && !start;};
    const auto exit=[&](const Primitive& p,bool start) {return p.source_id=="group_"+c.exitGroupId && start;};
    return (entry(first,first_start) && exit(second,second_start)) ||
        (exit(first,first_start) && entry(second,second_start));
}

/// 只截取来源折线在两骨干支撑线间的真实有限段，不外推来源曲线、不重新拟合或侧向偏移。
/// 公共点位于原骨干内部时只截短旧范围；向外延长才受原3米调整范围限制，禁止翻转/删除骨干。
std::vector<Vec3d> clippedStraightGap(const StraightGapSource& source,
    const Primitive& first, bool first_start, const Primitive& second, bool second_start,
    double adjustment) {
    if (!source.curve) return {};
    const auto& connection=*source.connection;
    // 虚拟组骨干必须对应直行的进/出组；真实横道由真实交点和端点移动范围确定关联。
    const auto belongs=[&](const Primitive& spine) {
        return spine.source_id.find("group_")!=0 ||
            spine.source_id=="group_"+connection.enterGroupId || spine.source_id=="group_"+connection.exitGroupId;
    };
    if (!belongs(first) || !belongs(second)) return {};
    if (first.source_id.find("group_")==0 && first.source_id==second.source_id) return {};
    struct Hit {double position; Vec3d point; double movement;};
    const auto& points=source.curve->geometry.points;
    const auto hits=[&](const Primitive& spine,bool start) {
        std::vector<Hit> result;
        const Vec3d endpoint=start?spine.first:spine.last, other=start?spine.last:spine.first;
        const Vec2d along=endpoint.xy()-other.xy();
        for (size_t i=1;i<points.size();++i) {
            const Vec2d direction=points[i].xy()-points[i-1].xy();
            const double denominator=cross2d(direction,along);
            if (std::abs(denominator)<1e-12) continue;
            const double t=cross2d(other.xy()-points[i-1].xy(),along)/denominator;
            if (t < -1e-9 || t > 1+1e-9) continue;
            const double fraction=std::max(0.0,std::min(1.0,t));
            const Vec3d point=points[i-1]+fraction*(points[i]-points[i-1]);
            const double movement=dist(point,endpoint);
            const double projection=(point.xy()-other.xy()).dot(along);
            if (projection<=1e-8 ||
                (projection>along.squaredNorm()+1e-8 && movement>adjustment+1e-8)) continue;
            result.push_back({double(i-1)+fraction,point,movement});
        }
        std::sort(result.begin(),result.end(),[](const Hit& a,const Hit& b) {
            return a.movement!=b.movement ? a.movement<b.movement : a.position<b.position;
        });
        // 直行与横向骨干通常唯一相交；对畸形多次穿越保持查询上界。
        if (result.size()>8) result.resize(8);
        return result;
    };
    const auto a=hits(first,first_start),b=hits(second,second_start);
    std::vector<Vec3d> best;
    double best_cost=std::numeric_limits<double>::infinity();
    for (const auto& from:a) for (const auto& to:b) {
        if (std::abs(from.position-to.position)<1e-7 || from.movement+to.movement>=best_cost) continue;
        const bool reverse=from.position>to.position;
        const auto& low=reverse?to:from; const auto& high=reverse?from:to;
        std::vector<Vec3d> clipped{low.point};
        for (size_t i=size_t(std::floor(low.position))+1;i<points.size() && double(i)<high.position-1e-9;++i)
            if (dist(clipped.back(),points[i])>1e-7) clipped.push_back(points[i]);
        if (dist(clipped.back(),high.point)>1e-7) clipped.push_back(high.point);
        if (reverse) std::reverse(clipped.begin(),clipped.end());
        if (!simpleRoadGapPath(clipped)) continue;
        best=std::move(clipped); best_cost=from.movement+to.movement;
    }
    return best;
}

} // namespace
