// 圆角和边界绕行之后、最终验收之前抽稀；完整候选弦接受同一空间约束检查。
void thinLayoutPath(LayoutPath& path, const IntersectionInput& input,
    const std::vector<ConnectivityCurve>& motors, const NonmotorConifg& config,
    const std::vector<NonmotorBoundarySegment>& barriers, const std::vector<LayoutUse>& uses,
    const std::vector<LayoutCorridor>& corridors) {
    if (path.fixed || config.point_min_spacing<=0) return;
    const auto original=path.geometry;
    const bool original_obstacle=pathHitsObstacle(original,input.obstacles);
    const bool original_fence=pathOutsideFence(original,input.area.geometry);
    const bool original_surface=layoutLeavesSourceSurface(original,path,uses,corridors);
    const auto* entry_lane=input.findLane(path.connection->entry_lane_id);
    const auto* exit_lane=input.findLane(path.connection->exit_lane_id);
    const double motor_clearance=entry_lane && exit_lane && entry_lane->motor_lane==MotorLaneType::MotorLane &&
        exit_lane->motor_lane==MotorLaneType::NonMotorLane ? config.motor_to_nm_clearance : 0;
    std::vector<double> motor_allowed;
    for(const auto& motor:motors)
        motor_allowed.push_back(motor_clearance>0 ? std::min(motor_clearance,minimumPolylineDistance(original,motor.geometry)) : 0);
    std::vector<double> allowed;
    for (const auto& edge:barriers) {
        double nearest=std::numeric_limits<double>::infinity();
        for(size_t i=1;i<original.points.size();++i)
            nearest=std::min(nearest,segmentDistance(original.points[i-1],original.points[i],edge.a,edge.b));
        allowed.push_back(std::min(edge.clearance,nearest));
    }
    const auto accept=[&](const Vec3d& a,const Vec3d& b) {
        for(size_t i=0;i<barriers.size();++i) {
            const auto& edge=barriers[i]; const double clearance=allowed[i];
            if ((a.xy().cwiseMin(b.xy()).array()>edge.a.xy().cwiseMax(edge.b.xy()).array()+clearance).any() ||
                (edge.a.xy().cwiseMin(edge.b.xy()).array()>a.xy().cwiseMax(b.xy()).array()+clearance).any()) continue;
            if (segmentDistance(a,b,edge.a,edge.b)+1e-8<clearance) return false;
        }
        LineString2d line; line.points={a,b};
        if (!original_obstacle && pathHitsObstacle(line,input.obstacles)) return false;
        if (!original_surface && layoutLeavesSourceSurface(line,path,uses,corridors)) return false;
        // 精确裁剪整段，不能让抽稀长弦跨过fence洞或凹口；原始合法端点保留原容差。
        if (!original_fence && !input.area.geometry.outer.empty()) {
            const Vec2d delta=b.xy()-a.xy(); const double length=delta.norm();
            const auto intervals=nonmotor_detail::sourceSurfaceIntervals(a.xy(),delta/length,input.area.geometry);
            const double before=(a.xy()-path.entry.xy()).norm()<1e-8 ? 0.05 : 1e-7;
            const double after=(b.xy()-path.exit.xy()).norm()<1e-8 ? 0.05 : 1e-7;
            bool covered=false;
            for(const auto& interval:intervals)
                if(interval.first<=before && interval.second>=length-after) covered=true;
            if(!covered) return false;
        }
        // 新弦不能新增与机动车的正长度重叠或净距亏欠；原有冲突继续由最终验收报告。
        for(size_t index=0;index<motors.size();++index) {
            const auto& motor=motors[index]; const double clearance=motor_allowed[index];
            for(size_t j=1;j<motor.geometry.points.size();++j) {
            const auto& c=motor.geometry.points[j-1]; const auto& d=motor.geometry.points[j];
            if ((a.xy().cwiseMin(b.xy()).array()>c.xy().cwiseMax(d.xy()).array()+clearance+1e-7).any() ||
                (c.xy().cwiseMin(d.xy()).array()>a.xy().cwiseMax(b.xy()).array()+clearance+1e-7).any()) continue;
            if(overlapLength(a.xy(),b.xy(),c.xy(),d.xy())>1e-6) return false;
            if(clearance>0 && segmentDistance(a,b,c,d)+1e-8<clearance) return false;
            }
        }
        return true;
    };
    path.spacing_feasible=false;
    for(double scale:{1.0,0.5,0.25}) {
        auto thinned=nonmotor_detail::thinNonmotorPolyline(original,config.point_min_spacing,
            config.point_simplification_error*scale,path.entry_dir,path.exit_dir,path.radius>0,accept);
        if(!thinned.feasible || layoutSelfIntersects(thinned.geometry)) continue;
        path.geometry=std::move(thinned.geometry); path.spacing_feasible=true; break;
    }
    // 重叠验收必须使用真实抽稀后的骨干，不能保留抽稀前的body冒充最终几何。
    path.body=path.geometry;
    size_t first=0,last=path.body.points.empty() ? 0 : path.body.points.size()-1;
    const auto along=[](const Vec3d& p,const Vec3d& origin,const Vec2d& direction) {
        return direction.norm()>1e-9 && std::abs(cross2d(p.xy()-origin.xy(),direction.normalized()))<1e-7;
    };
    const double entry_limit=path.raw.empty() ? 0 : (path.raw.front().xy()-path.entry.xy()).norm()+4*path.radius;
    const double exit_limit=path.raw.empty() ? 0 : (path.raw.back().xy()-path.exit.xy()).norm()+4*path.radius;
    while(first+1<last && along(path.geometry.points[first+1],path.entry,path.entry_dir) &&
        (path.geometry.points[first+1].xy()-path.entry.xy()).norm()<=entry_limit+1e-7) ++first;
    while(last>first+1 && along(path.geometry.points[last-1],path.exit,path.exit_dir) &&
        (path.geometry.points[last-1].xy()-path.exit.xy()).norm()<=exit_limit+1e-7) --last;
    if(!path.body.points.empty()) path.body.points.assign(path.geometry.points.begin()+first,path.geometry.points.begin()+last+1);
}
