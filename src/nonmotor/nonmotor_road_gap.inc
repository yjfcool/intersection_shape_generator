// 仅由nonmotor_backbone_extractor.cpp在isg命名空间内包含。
// RoadEdge按真实交点分段建图；查询只做局部多源Dijkstra，不跨道路断缝。
namespace {

/// 将线段与另一线段的真实相交位置加入参数数组；共线重叠只插入端点。
void roadGapCuts(const Vec3d& a, const Vec3d& b, const Vec3d& c, const Vec3d& d,
                 std::vector<double>& cuts) {
    const Vec2d r = b.xy() - a.xy(), s = d.xy() - c.xy();
    if (r.squaredNorm() < 1e-16) return;
    const double denominator = cross2d(r, s);
    if (std::abs(denominator) > 1e-10) {
        const double t = cross2d(c.xy() - a.xy(), s) / denominator;
        const double u = cross2d(c.xy() - a.xy(), r) / denominator;
        if (t >= -1e-8 && t <= 1 + 1e-8 && u >= -1e-8 && u <= 1 + 1e-8)
            cuts.push_back(std::max(0.0, std::min(1.0, t)));
    } else if (std::abs(cross2d(c.xy() - a.xy(), r)) < 1e-8 * r.norm()) {
        const double t0 = (c.xy() - a.xy()).dot(r) / r.squaredNorm();
        const double t1 = (d.xy() - a.xy()).dot(r) / r.squaredNorm();
        const double lo = std::max(0.0, std::min(t0, t1)), hi = std::min(1.0, std::max(t0, t1));
        if (lo <= hi + 1e-8) { cuts.push_back(lo); cuts.push_back(hi); }
    }
}

/// 排序并合并相同线段参数，避免零长图边。
void uniqueRoadGapCuts(std::vector<double>& cuts) {
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end(), [](double a, double b) {
        return std::abs(a - b) < 1e-9;
    }), cuts.end());
}

/// 使用原生Clipper按米制外扩面；外环/洞先统一方向，避免包装器的delta单位差异。
std::vector<Polygon2d> roadGapExpandedSurface(const Polygon2d& surface, double expansion) {
    constexpr double scale = 10000.0;
    ClipperLib::ClipperOffset offset(2.0, 0.001 * scale);
    const auto add_ring = [&](const std::vector<Vec3d>& ring, bool outer) {
        if (ring.size() < 3) return;
        ClipperLib::Path path;
        for (const Vec3d& p : ring) path.emplace_back(std::llround(p.x() * scale), std::llround(p.y() * scale));
        if (ClipperLib::Orientation(path) != outer) std::reverse(path.begin(), path.end());
        offset.AddPath(path, ClipperLib::jtRound, ClipperLib::etClosedPolygon);
    };
    add_ring(surface.outer, true);
    for (const auto& hole : surface.holes) add_ring(hole, false);
    ClipperLib::Paths paths;
    offset.Execute(paths, std::max(0.0, expansion) * scale);
    std::vector<Polygon2d> result;
    for (const auto& path : paths) {
        Polygon2d polygon;
        for (const auto& p : path) polygon.outer.emplace_back(p.X / scale, p.Y / scale, 0);
        result.push_back(polygon);
    }
    return result;
}

/// 外扩结果使用奇偶包含规则，保留洞；边界本身算相交。
bool roadGapInExpanded(const Vec3d& p, const std::vector<Polygon2d>& polygons) {
    bool inside = false;
    for (const auto& polygon : polygons) {
        for (size_t i = 0; i < polygon.outer.size(); ++i)
            if (pointToSegment(p, polygon.outer[i], polygon.outer[(i + 1) % polygon.outer.size()]).first < 1e-6) return true;
        if (pointInPolygon(p.xy(), polygon.outer)) inside = !inside;
    }
    return inside;
}

/// 检查折线有限、非退化且无自交/共线回折；独立于空间门禁以复核完整连接的拓扑。
bool simpleRoadGapPath(const std::vector<Vec3d>& points) {
    if (points.size() < 2) return false;
    for (size_t i = 1; i < points.size(); ++i) {
        const Vec3d& a = points[i - 1];
        const Vec3d& b = points[i];
        if (!std::isfinite(a.x()) || !std::isfinite(a.y()) || !std::isfinite(a.z()) ||
            !std::isfinite(b.x()) || !std::isfinite(b.y()) || !std::isfinite(b.z()) ||
            dist(a, b) < 1e-7) return false;
        for (size_t j = 1; j + 1 < i; ++j) {
            std::vector<double> hits;
            roadGapCuts(a, b, points[j - 1], points[j], hits);
            if (!hits.empty()) return false;
        }
        if (i >= 2) {
            const Vec2d previous = a.xy() - points[i - 2].xy(), next = b.xy() - a.xy();
            if (std::abs(cross2d(previous, next)) < 1e-8 && previous.dot(next) < 0) return false;
        }
    }
    return true;
}

/// 新增连接的空间门禁：完整线段不越fence/洞、不碰Boundary/障碍，且折线不自交。
/// fence通过边界切分后逐区间检查，避免稀疏采样漏掉窄洞。
/// @param allowed_contacts 允许与已有骨干公共端点相切的坐标；这些接触是道路Gap的合法
/// 公共节点，不应被当作新的Boundary穿越。其它边界交点仍全部拒绝。
bool safeRoadGapPath(const std::vector<Vec3d>& points, const IntersectionInput& input,
                     const std::vector<Vec3d>& allowed_contacts = {}) {
    if (!simpleRoadGapPath(points)) return false;
    for (size_t i = 1; i < points.size(); ++i) {
        const Vec3d& a = points[i - 1];
        const Vec3d& b = points[i];
        for (const auto& boundary : input.boundaries)
            for (size_t j = 1; j < boundary.geometry.points.size(); ++j) {
                std::vector<double> hits;
                roadGapCuts(a, b, boundary.geometry.points[j - 1], boundary.geometry.points[j], hits);
                for (const double t : hits) {
                    const Vec3d hit = a + t * (b - a);
                    bool allowed = false;
                    for (const auto& contact : allowed_contacts)
                        if (dist(hit, contact) <= 1e-5) { allowed = true; break; }
                    if (!allowed) return false;
                }
            }
        for (const auto& obstacle : input.obstacles) {
            const Polygon2d& polygon = obstacle.buffered_geometry.outer.empty() ? obstacle.geometry : obstacle.buffered_geometry;
            if (pointInPolygonSurface(a.xy(), polygon) || pointInPolygonSurface(b.xy(), polygon) ||
                !segmentPolygonBoundaryEdges(a, b, polygon).empty()) return false;
        }
        if (!input.area.geometry.outer.empty()) {
            std::vector<double> cuts{0, 1};
            const auto add_ring = [&](const std::vector<Vec3d>& ring) {
                for (size_t j = 0; j < ring.size(); ++j) roadGapCuts(a, b, ring[j], ring[(j + 1) % ring.size()], cuts);
            };
            add_ring(input.area.geometry.outer);
            for (const auto& hole : input.area.geometry.holes) add_ring(hole);
            uniqueRoadGapCuts(cuts);
            for (size_t j = 0; j < cuts.size(); ++j) {
                const double t = j == 0 ? cuts[j] : 0.5 * (cuts[j - 1] + cuts[j]);
                if (!pointInPolygonSurface((a + t * (b - a)).xy(), input.area.geometry)) return false;
            }
            if (!pointInPolygonSurface(b.xy(), input.area.geometry)) return false;
        }
    }
    return true;
}

/// 组骨干本身是路由参考，可能横穿组内车道边线；道路候选只新增Gap和骨干向外延长的范围。
/// 内缩端点只删除原范围，不新增空间；不能用原骨干未变部分的既有交叉否决合法道路Gap。
/// 返回的每段都必须单独执行空间门禁及与其它骨干判交，完整连接仍另验自交。
std::vector<std::vector<Vec3d>> changedRoadGapParts(const std::vector<Vec3d>& points,
    const Primitive& first, bool first_start, const Primitive& second, bool second_start) {
    std::vector<std::vector<Vec3d>> parts{points};
    const auto add_extension = [&](const Primitive& spine, bool start, const Vec3d& moved) {
        const Vec3d endpoint = start ? spine.first : spine.last;
        const Vec3d other = start ? spine.last : spine.first;
        if ((moved.xy()-endpoint.xy()).dot(endpoint.xy()-other.xy()) > 1e-8 &&
            dist(moved,endpoint) > 1e-7) parts.push_back({endpoint,moved});
    };
    if (!points.empty()) {
        add_extension(first,first_start,points.front());
        add_extension(second,second_start,points.back());
    }
    return parts;
}

/// 与其他骨干只能共享整条候选路径的端点；正长度重叠和内部交叉均须拒绝。
bool roadGapCrossesOther(const std::vector<Vec3d>& path, const std::vector<Vec3d>& other) {
    for (size_t i = 1; i < path.size(); ++i) for (size_t j = 1; j < other.size(); ++j) {
        std::vector<double> hits;
        roadGapCuts(path[i - 1], path[i], other[j - 1], other[j], hits);
        for (double t : hits) {
            const Vec3d p = path[i - 1] + t * (path[i] - path[i - 1]);
            if ((dist(p, path.front()) > 1e-6 && dist(p, path.back()) > 1e-6) ||
                (dist(p, other.front()) > 1e-6 && dist(p, other.back()) > 1e-6)) return true;
        }
    }
    return false;
}

/// 连续道路边缘网络。真实交点拆边，跨层交点不连通；所有段保留线性插值高程。
struct RoadGapNetwork {
    struct Segment { Vec3d a, b; };
    std::vector<Segment> segments;

    /// 每次路口只建立一次RoadEdge拓扑，包围盒预筛后才求精确交点。
    explicit RoadGapNetwork(const IntersectionInput& input) {
        std::vector<Segment> raw;
        for (const auto& boundary : input.boundaries) {
            if (boundary.type != Boundary::Type::RoadEdge) continue;
            for (size_t j = 1; j < boundary.geometry.points.size(); ++j)
                if (dist(boundary.geometry.points[j - 1], boundary.geometry.points[j]) > 1e-6)
                    raw.push_back({boundary.geometry.points[j - 1], boundary.geometry.points[j]});
        }
        std::vector<std::vector<double>> cuts(raw.size(), std::vector<double>{0, 1});
        for (size_t i = 0; i < raw.size(); ++i) for (size_t j = i + 1; j < raw.size(); ++j) {
            if ((raw[i].a.xy().cwiseMin(raw[i].b.xy()).array() >
                 raw[j].a.xy().cwiseMax(raw[j].b.xy()).array() + 1e-6).any() ||
                (raw[j].a.xy().cwiseMin(raw[j].b.xy()).array() >
                 raw[i].a.xy().cwiseMax(raw[i].b.xy()).array() + 1e-6).any()) continue;
            std::vector<double> first, second;
            roadGapCuts(raw[i].a, raw[i].b, raw[j].a, raw[j].b, first);
            roadGapCuts(raw[j].a, raw[j].b, raw[i].a, raw[i].b, second);
            for (double t : first) for (double u : second) {
                const Vec3d p = raw[i].a + t * (raw[i].b - raw[i].a);
                const Vec3d q = raw[j].a + u * (raw[j].b - raw[j].a);
                if ((p.xy() - q.xy()).norm() < 1e-6 && std::abs(p.z() - q.z()) < 0.1) {
                    cuts[i].push_back(t); cuts[j].push_back(u);
                }
            }
        }
        for (size_t i = 0; i < raw.size(); ++i) {
            uniqueRoadGapCuts(cuts[i]);
            for (size_t j = 1; j < cuts[i].size(); ++j)
                segments.push_back({raw[i].a + cuts[i][j - 1] * (raw[i].b - raw[i].a),
                                    raw[i].a + cuts[i][j] * (raw[i].b - raw[i].a)});
        }
    }

    /// 对两个外扩面裁剪RoadEdge；默认沿用原最短桥段，端部支撑线无法合法挂接时，
    /// 可补一次以连续道路分量内最近骨干端点投影为锚点的查询，保留来源面内的真实转折。
    std::vector<Vec3d> path(const Vec3d& from, const Vec3d& to,
                           const std::vector<Polygon2d>& first, const std::vector<Polygon2d>& second,
                           double radius, bool anchor_endpoints = false) const {
        std::vector<Vec3d> nodes;
        std::vector<std::vector<std::pair<size_t, double>>> neighbors;
        // 半径约束端点与道路网络的局部走廊，而不是要求每一条中间边同时贴近
        // 两个端点；否则长但连续的RoadEdge会在中段被剪断，无法形成有效Gap。
        const Vec2d low = from.xy().cwiseMin(to.xy()) - Vec2d(radius, radius);
        const Vec2d high = from.xy().cwiseMax(to.xy()) + Vec2d(radius, radius);
        const auto node_for = [&](const Vec3d& p) {
            for (size_t i = 0; i < nodes.size(); ++i)
                if ((nodes[i].xy() - p.xy()).norm() < 1e-6 && std::abs(nodes[i].z() - p.z()) < 0.1) return i;
            nodes.push_back(p); neighbors.emplace_back(); return nodes.size() - 1;
        };
        for (const Segment& segment : segments) {
            if ((segment.a.xy().cwiseMin(segment.b.xy()).array() > high.array()).any() ||
                (segment.a.xy().cwiseMax(segment.b.xy()).array() < low.array()).any()) continue;
            std::vector<double> cuts{0, 1};
            for (const auto* polygons : {&first, &second})
                for (const auto& polygon : *polygons)
                    for (size_t i = 0; i < polygon.outer.size(); ++i)
                        roadGapCuts(segment.a, segment.b, polygon.outer[i], polygon.outer[(i + 1) % polygon.outer.size()], cuts);
            // 只有原始顶点/面交点时，最短路会从外扩面最靠近缺口的位置出发，
            // 丢掉横道面内的道路弯折；加入骨干端点到真实有限道路段的最近投影。
            const Vec2d delta = segment.b.xy()-segment.a.xy();
            if (anchor_endpoints) for (const auto* endpoint : {&from,&to}) {
                const double t = std::max(0.0,std::min(1.0,
                    (endpoint->xy()-segment.a.xy()).dot(delta)/delta.squaredNorm()));
                cuts.push_back(t);
            }
            uniqueRoadGapCuts(cuts);
            for (size_t i = 1; i < cuts.size(); ++i) {
                const size_t a = node_for(segment.a + cuts[i - 1] * (segment.b - segment.a));
                const size_t b = node_for(segment.a + cuts[i] * (segment.b - segment.a));
                if (a == b) continue;
                const double length = (nodes[a].xy() - nodes[b].xy()).norm();
                neighbors[a].push_back({b, length}); neighbors[b].push_back({a, length});
            }
        }
        const size_t invalid = nodes.size();
        // 每个连续道路分量分别保留最近来源/目标锚点。这样既保留完整端部转折，
        // 也不会让另一条不连通但更近的道路抢占锚点；断缝/跨层仍不连通。
        std::vector<size_t> component(nodes.size(),invalid);
        std::vector<double> nearest_first, nearest_second;
        std::vector<double> first_distance(nodes.size(),std::numeric_limits<double>::infinity());
        std::vector<double> second_distance = first_distance;
        if (anchor_endpoints) for (size_t start = 0; start < nodes.size(); ++start) {
            if (component[start] != invalid) continue;
            const size_t id = nearest_first.size();
            nearest_first.push_back(std::numeric_limits<double>::infinity());
            nearest_second.push_back(std::numeric_limits<double>::infinity());
            std::vector<size_t> pending{start}; component[start] = id;
            for (size_t cursor = 0; cursor < pending.size(); ++cursor) {
                const size_t node = pending[cursor];
                if (roadGapInExpanded(nodes[node],first)) {
                    first_distance[node] = (nodes[node].xy()-from.xy()).norm();
                    nearest_first[id] = std::min(nearest_first[id],first_distance[node]);
                }
                if (roadGapInExpanded(nodes[node],second)) {
                    second_distance[node] = (nodes[node].xy()-to.xy()).norm();
                    nearest_second[id] = std::min(nearest_second[id],second_distance[node]);
                }
                for (const auto& neighbor : neighbors[node]) if (component[neighbor.first] == invalid) {
                    component[neighbor.first] = id; pending.push_back(neighbor.first);
                }
            }
        }
        std::vector<double> distances(nodes.size(), std::numeric_limits<double>::infinity());
        std::vector<size_t> previous(nodes.size(), invalid);
        std::priority_queue<std::pair<double, size_t>, std::vector<std::pair<double, size_t>>,
                            std::greater<std::pair<double, size_t>>> queue;
        if (!anchor_endpoints) for (size_t i = 0; i < nodes.size(); ++i) {
            if (roadGapInExpanded(nodes[i],first)) first_distance[i] = (nodes[i].xy()-from.xy()).norm();
            if (roadGapInExpanded(nodes[i],second)) second_distance[i] = (nodes[i].xy()-to.xy()).norm();
        }
        for (size_t i = 0; i < nodes.size(); ++i) if (std::isfinite(first_distance[i]) &&
            (!anchor_endpoints || (first_distance[i] <= nearest_first[component[i]] + 1e-8 &&
                                   std::isfinite(nearest_second[component[i]])))) {
            distances[i] = first_distance[i]; queue.push({distances[i], i});
        }
        size_t best = invalid; double best_cost = std::numeric_limits<double>::infinity();
        while (!queue.empty()) {
            const auto current = queue.top(); queue.pop();
            if (current.first > distances[current.second] + 1e-8 || current.first > 4 * radius) continue;
            if (std::isfinite(second_distance[current.second]) &&
                (!anchor_endpoints || second_distance[current.second] <= nearest_second[component[current.second]] + 1e-8)) {
                const double cost = current.first + (nodes[current.second].xy() - to.xy()).norm();
                if (cost < best_cost && previous[current.second] != invalid) { best = current.second; best_cost = cost; }
            }
            for (const auto& neighbor : neighbors[current.second]) {
                const double cost = current.first + neighbor.second;
                if (cost + 1e-8 >= distances[neighbor.first]) continue;
                distances[neighbor.first] = cost; previous[neighbor.first] = current.second;
                queue.push({cost, neighbor.first});
            }
        }
        std::vector<Vec3d> result;
        if (best == invalid) return result;
        for (size_t node = best; node != invalid; node = previous[node]) result.push_back(nodes[node]);
        std::reverse(result.begin(), result.end());
        // 去除RoadEdge拆分/裁剪引入的共线内部点，真实转折及Z变化均保留。
        for (size_t i = 1; i + 1 < result.size();) {
            const Vec3d direction = result[i + 1] - result[i - 1];
            const double t = (result[i].xy() - result[i - 1].xy()).dot(direction.xy()) / direction.xy().squaredNorm();
            if (pointToSegment(result[i], result[i - 1], result[i + 1]).first < 1e-7 &&
                std::abs(result[i].z() - (result[i - 1].z() + t * direction.z())) < 1e-6) result.erase(result.begin() + i);
            else ++i;
        }
        return result;
    }
};

/// 沿整段道路相对中心的主导内侧统一偏移；凹形道路的局部支撑线可跨过中心，不能据此翻侧或拒绝。
/// 用支撑线交点保持平行形态，过长尖角不接受；实际越界/穿障由完整路径空间门禁检查。
/// 优先在偏移后的有限折线上求骨干交点并裁掉外侧头尾；无有限交点时仅允许首端起点外、
/// 尾端终点外的道路延长，禁止末段反向回接。保留内部点XYZ，公共交点Z沿骨干插值，不吞掉/反转骨干。
bool shiftedRoadGap(std::vector<Vec3d>& points, const Vec2d& center,
                    const Primitive& first, bool first_start, const Primitive& second, bool second_start,
                    const NonMotorGapOptions& options) {
    if (points.size() < 2 || options.inward_offset <= 0) return false;
    std::vector<Vec2d> directions, normals;
    double side_score = 0;
    for (size_t i = 1; i < points.size(); ++i) {
        const Vec2d direction = (points[i].xy() - points[i - 1].xy()).normalized();
        directions.push_back(direction); normals.emplace_back(-direction.y(), direction.x());
        side_score += normals.back().dot(center - 0.5 * (points[i].xy() + points[i - 1].xy()));
    }
    if (std::abs(side_score) < 1e-8) return false;
    for (size_t i = 0; i < normals.size(); ++i) {
        normals[i] *= side_score > 0 ? options.inward_offset : -options.inward_offset;
        // 凹形道路不能按每段无限半平面判内外；统一选侧后保留全部转折，交由实际边界验收。
    }
    std::vector<Vec3d> shifted = points;
    shifted.front() = Vec3d(points.front().xy() + normals.front(), points.front().z());
    shifted.back() = Vec3d(points.back().xy() + normals.back(), points.back().z());
    for (size_t i = 1; i + 1 < points.size(); ++i) {
        const double denominator = cross2d(directions[i - 1], directions[i]);
        if (std::abs(denominator) < 1e-8) {
            if (directions[i - 1].dot(directions[i]) < 0) return false;
            shifted[i] = Vec3d(points[i].xy() + normals[i], points[i].z());
        } else {
            const double t = cross2d(normals[i] - normals[i - 1], directions[i]) / denominator;
            const Vec2d offset = normals[i - 1] + t * directions[i - 1];
            if (offset.norm() > 4 * options.inward_offset) return false;
            shifted[i] = Vec3d(points[i].xy() + offset, points[i].z());
        }
    }
    // 交点按道路折线参数排序；第一条骨干取首个合法有限交点，第二条取最后一个。
    // 只扫描各段一次，不枚举交点组合；顺序逆转、过长调整及全部空间门禁仍须拒绝。
    struct Hit { double position; Vec3d point; };
    const auto common_point = [&](const Primitive& spine, bool start, bool at_front, Hit& hit) {
        const Vec3d endpoint = start ? spine.first : spine.last;
        const Vec3d other = start ? spine.last : spine.first;
        const Vec2d along = endpoint.xy() - other.xy();
        const auto intersect = [&](size_t i, bool extension, Hit& result) {
            const Vec2d delta = shifted[i + 1].xy() - shifted[i].xy();
            const double denominator = cross2d(along, delta);
            if (std::abs(denominator) < 1e-9) return false;
            const double t = cross2d(shifted[i].xy() - other.xy(), delta) / denominator;
            double u = cross2d(shifted[i].xy() - other.xy(), along) / denominator;
            if (extension ? (at_front ? u >= 0 : u <= 1) : (u < -1e-9 || u > 1 + 1e-9)) return false;
            const Vec3d point(other.xy() + t * along, other.z() + t * (endpoint.z() - other.z()));
            if (t <= 1e-6 || dist(point, endpoint) > options.endpoint_adjustment) return false;
            if (!extension) u = std::max(0.0, std::min(1.0, u));
            result = {double(i) + u, point}; return true;
        };
        for (size_t step = 0; step + 1 < shifted.size(); ++step) {
            const size_t i = at_front ? step : shifted.size() - 2 - step;
            if (intersect(i, false, hit)) return true;
        }
        // 来源面裁剪可能截短道路；延长仅沿真正的首尾向外射线，不使用内部段无限支撑线。
        return intersect(at_front ? 0 : shifted.size() - 2, true, hit);
    };
    Hit from, to;
    if (!common_point(first, first_start, true, from) ||
        !common_point(second, second_start, false, to) || to.position <= from.position + 1e-9) return false;
    std::vector<Vec3d> clipped{from.point};
    std::vector<double> positions{from.position};
    for (size_t i = 1; i + 1 < shifted.size(); ++i)
        if (double(i) > from.position + 1e-9 && double(i) < to.position - 1e-9) {
            clipped.push_back(shifted[i]); positions.push_back(double(i));
        }
    clipped.push_back(to.point); positions.push_back(to.position);
    // 每个保留段仍须沿对应原道路方向前进；有限裁剪不能豁免尖角偏移引入的倒退。
    for (size_t i = 1; i < clipped.size(); ++i) {
        const double middle = 0.5 * (positions[i - 1] + positions[i]);
        const size_t source = static_cast<size_t>(std::max(0.0, std::min(double(directions.size() - 1), std::floor(middle))));
        if ((clipped[i].xy() - clipped[i - 1].xy()).dot(directions[source]) <= 1e-6) return false;
    }
    points.swap(clipped); return true;
}

}  // namespace
