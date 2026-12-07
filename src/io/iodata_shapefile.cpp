#include "iodata_shapefile.h"
#include "utils/filesystem.hpp"
#include "utils/shapefile.hpp"
#include <algorithm>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

namespace isg {

namespace fs = ghc::filesystem;

const std::vector<IsgDbfField> kLaneFields = {
        {"ID", 'C', 64, 0},
        {"LANE_ORDER", 'C', 64, 0},
        {"LEDGE", 'C', 64, 0},
        {"REDGE", 'C', 64, 0},
        {"GROUP_ID", 'C', 64, 0},
        {"GROUP_TYPE", 'C', 64, 0},
        {"MOTOR_LANE", 'C', 64, 0},
        {"LANE_TYPE", 'C', 64, 0},
        {"CON_NUM", 'C', 64, 0},
};
const std::vector<IsgDbfField> kConnectivityFields = {
        {"ID", 'C', 64, 0},
        {"FLANE", 'C', 64, 0},
        {"TLANE", 'C', 64, 0},
        {"TURN_TYPE", 'C', 64, 0},
        {"MOTOR_LANE", 'C', 64, 0},
        {"FIXED_SHAPE", 'C', 64, 0},
};
const std::vector<IsgDbfField> kConnectivityCurveFields = {
        {"ID", 'C', 64, 0},
        {"FLANE", 'C', 64, 0},
        {"TLANE", 'C', 64, 0},
        {"TURN_TYPE", 'C', 64, 0},
        {"MOTOR_LANE", 'C', 64, 0},
        {"MOTOR_LOGIC", 'C', 64, 0},
        {"FIXED_SHAPE", 'C', 64, 0},
        {"UPDATE_SHAPE", 'C', 64, 0},
};
const std::vector<IsgDbfField> kLaneEdgeFields = {
        {"ID", 'C', 64, 0},
        {"GROUP_ID", 'C', 64, 0},
        {"GROUP_TYPE", 'C', 64, 0},
        {"LEFT_CLINE_ID", 'C', 64, 0},
        {"RIGHT_CLINE_ID", 'C', 64, 0},
};
const std::vector<IsgDbfField> kIdTypeFields = {
        {"ID", 'C', 64, 0},
        {"TYPE", 'C', 64, 0},
};
const std::vector<IsgDbfField> kAreaFields = {
        {"ID", 'C', 64, 0},
        {"TYPE", 'C', 64, 0},
        {"TASKID", 'C', 64, 0},
};
const std::vector<IsgDbfField> kStopLineFields = {
        {"ID", 'C', 64, 0},
        {"ENTRY_GROUP_ID", 'C', 64, 0},
};
const std::vector<IsgDbfField> kControlPointFields = {
        {"ID", 'C', 64, 0},
        {"NUM_SEGS", 'C', 64, 0},
        {"TURN_TYPE", 'C', 64, 0},
        {"FLANE", 'C', 64, 0},
        {"TLANE", 'C', 64, 0},
        {"MOTOR_LANE", 'C', 64, 0},
        {"FIXED_SHAPE", 'C', 64, 0},
};

std::vector<ShapePoint> toShapePoints(const std::vector<Vec2d>& points) {
    std::vector<ShapePoint> result;
    result.reserve(points.size());
    for (const auto& point : points)
        result.push_back({point[0], point[1], 0.0});
    return result;
}

std::vector<ShapePoint> toShapePoints(const std::vector<Vec3d>& points) {
    std::vector<ShapePoint> result;
    result.reserve(points.size());
    for (const auto& point : points)
        result.push_back({point[0], point[1], point[2]});
    return result;
}

template <typename T, typename AttributeBuilder, typename GeometryBuilder>
bool writeShapes(const std::string& dir,
                 const std::string& name,
                 int shape_type,
                 const std::vector<IsgDbfField>& fields,
                 const std::vector<T>& items,
                 AttributeBuilder attributes,
                 GeometryBuilder geometry) {
    fs::create_directories(dir);
    std::vector<ShapeRecord> records;
    records.reserve(items.size());
    for (std::size_t i = 0; i < items.size(); ++i) {
        std::vector<ShapePoint> points;
        if (!geometry(items[i], points))
            continue;
        records.emplace_back(static_cast<int>(records.size()), shape_type,
                             attributes(items[i], i), points, std::vector<int32_t>{0});
    }
    return ShapefileEngine::write(dir, name, shape_type, fields, records);
}

template <typename T>
bool lineGeometry(const T& value, std::vector<ShapePoint>& points) {
    points = toShapePoints(value.geometry.points);
    return true;
}

template <typename T>
bool polygonGeometry(const T& value, std::vector<ShapePoint>& points) {
    points = toShapePoints(value.geometry.outer);
    return true;
}

void writeArea(const std::string& dir, const std::string& name, const IntersectionArea& area) {
    std::string id = area.id, taskid = area.taskid;
    const std::vector<IntersectionArea> areas{area};
    writeShapes(dir, name, SHP_POLYGONZ, kAreaFields, areas,
        [](const IntersectionArea& a, std::size_t i) {
            return std::vector<std::string>{a.id, a.is_rough?"1":"0", a.taskid};
        },
        [](const IntersectionArea& a, std::vector<ShapePoint>& points) {
            points = toShapePoints(a.geometry.outer);
            return true;
        });
}

bool save(const NonMotorBackbone& nonmotor_backbone, std::string dir, std::string prefix) {
    const std::vector<IsgDbfField> backbone_fields = {
        {"ID", 'C', 64, 0}, {"TYPE", 'C', 64, 0},
        {"RING", 'C', 8, 0}, {"BRANCH", 'C', 8, 0},
        {"FROM_ID", 'C', 64, 0}, {"TO_ID", 'C', 64, 0}
    };
    writeShapes(dir, prefix + "_nonmotor_backbone", SHP_POLYLINEZ,
        backbone_fields, nonmotor_backbone.edges,
        [](const NonMotorBackboneEdge& edge, std::size_t) {
            return std::vector<std::string>{edge.id,
                std::to_string(static_cast<int>(edge.type)),
                edge.ring ? "1" : "0", edge.branch ? "1" : "0",
                edge.from, edge.to};
        }, lineGeometry<NonMotorBackboneEdge>);

    // 单独输出完整闭合骨干环，便于 QGIS 以一条线直接检查环的连续性。
    // `_nonmotor_backbone` 保留逐边图层，用于按 TYPE/RING/BRANCH 分层查看。
    const std::vector<IsgDbfField> backbone_ring_fields = {
        {"ID", 'C', 64, 0}, {"CLOSED", 'C', 8, 0},
        {"NODE_CNT", 'N', 12, 0}, {"EDGE_CNT", 'N', 12, 0}
    };
    // 只有提取器确认存在真实闭合大环时才写入环图层；无闭环时不写空记录，
    // 避免将分支路径或不连续的排序节点误展示为主环。
    const std::vector<NonMotorBackbone> backbone_records =
        nonmotor_backbone.closed && nonmotor_backbone.ring_geometry.points.size() >= 2
            ? std::vector<NonMotorBackbone>{nonmotor_backbone}
            : std::vector<NonMotorBackbone>{};
    writeShapes(dir, prefix + "_nonmotor_backbone_ring", SHP_POLYLINEZ,
        backbone_ring_fields, backbone_records,
        [](const NonMotorBackbone& backbone, std::size_t) {
            return std::vector<std::string>{backbone.id,
                backbone.closed ? "1" : "0",
                std::to_string(backbone.ring_nodes.size()),
                std::to_string(backbone.ring_edges.size())};
        },
        [](const NonMotorBackbone& backbone, std::vector<ShapePoint>& points) {
            if (backbone.ring_geometry.points.size() < 2) return false;
            points = toShapePoints(backbone.ring_geometry.points);
            return points.size() >= 2;
        });

    // 分支单独成层，便于在 QGIS 中关闭主环后检查局部挂接。
    std::vector<NonMotorBackboneEdge> backbone_branches;
    for (const auto& edge : nonmotor_backbone.edges) {
        // 分支与主环互斥：最终未进入 ring 的骨干边全部输出到分支图层。
        if (!edge.ring) backbone_branches.push_back(edge);
    }
    writeShapes(dir, prefix + "_nonmotor_backbone_branches", SHP_POLYLINEZ,
        backbone_fields, backbone_branches,
        [](const NonMotorBackboneEdge& edge, std::size_t) {
            return std::vector<std::string>{edge.id,
                std::to_string(static_cast<int>(edge.type)),
                edge.ring ? "1" : "0", edge.branch ? "1" : "0",
                edge.from, edge.to};
        }, lineGeometry<NonMotorBackboneEdge>);
    return true;
}

bool save(const IntersectionInput& input, std::string out_dir, std::string prefix) {
    writeShapes(out_dir, prefix + "_lanes", SHP_POLYLINEZ, kLaneFields, input.lanes,
        [](const Lane& lane, std::size_t) {
            const auto it = lane.attrs.find("CON_NUM");
            std::string con_num = (it == lane.attrs.end()) ? "0" : it->second;
            return std::vector<std::string>{lane.id, std::to_string(lane.laneOrder),
                lane.left_edge_id, lane.right_edge_id, lane.groupId, "",
                std::to_string(static_cast<int>(lane.motor_lane)), std::to_string(lane.lane_type), con_num};
        }, lineGeometry<Lane>);

    writeShapes(out_dir, prefix + "_connectivities", SHP_POLYLINEZ, kConnectivityFields,
        input.connectivities,
        [](const Connectivity& connectivity, std::size_t) {
            return std::vector<std::string>{
                connectivity.id,connectivity.entry_lane_id, connectivity.exit_lane_id,
                std::to_string(static_cast<int>(connectivity.turn_type)),
                std::to_string(static_cast<int>(connectivity.motor_lane)),
                connectivity.fixed_shape ? "1" : "0"};
        },
        [](const Connectivity& connectivity, std::vector<ShapePoint>& points) {
            if (!connectivity.geometry.points.empty())
                points = toShapePoints(connectivity.geometry.points);
            return true;
        });

    writeShapes(out_dir, prefix + "_laneedges", SHP_POLYLINEZ, kLaneEdgeFields, input.lane_edges,
        [](const LaneEdge& edge, std::size_t) {
            return std::vector<std::string>{edge.id, "-1", edge.groupId, "", ""};
        }, lineGeometry<LaneEdge>);

    writeShapes(out_dir, prefix + "_stoplines", SHP_POLYLINEZ, kStopLineFields, input.stop_lines,
        [](const StopLine& line, std::size_t) {
            return std::vector<std::string>{line.id, line.associated_group_id};
        }, lineGeometry<StopLine>);

    writeShapes(out_dir, prefix + "_roadedges", SHP_POLYLINEZ, kIdTypeFields, input.boundaries,
        [](const Boundary& boundary, std::size_t) {
            return std::vector<std::string>{boundary.id,
                std::to_string(static_cast<int>(boundary.type))};
        }, lineGeometry<Boundary>);

    writeShapes(out_dir, prefix + "_obstacles", SHP_POLYGONZ, kIdTypeFields, input.obstacles,
        [](const Obstacle& obstacle, std::size_t) {
            return std::vector<std::string>{obstacle.id, "-1"};
        }, polygonGeometry<Obstacle>);

    writeShapes(out_dir, prefix + "_crosswalks", SHP_POLYGONZ, kIdTypeFields, input.crosswalks,
        [](const Crosswalk& crosswalk, std::size_t) {
            return std::vector<std::string>{crosswalk.id, "-1"};
        }, polygonGeometry<Crosswalk>);

    writeShapes(out_dir, prefix + "_safetyislands", SHP_POLYGONZ, kIdTypeFields, input.safety_islands,
        [](const SafetyIsland& safetyisland, std::size_t) {
            return std::vector<std::string>{safetyisland.id, "-1"};
        }, polygonGeometry<SafetyIsland>);

    writeArea(out_dir, prefix + "_areas", input.area);
    return true;
}

bool save(const IntersectionOutput& output, std::string out_dir, std::string prefix) {
#ifdef PROJECT_ROOT_DIR
    std::string project_dir = PROJECT_ROOT_DIR;
    const std::string qgis_name = "intersection_gen.qgs";
    std::string qgis_template = project_dir + "/datas/" + qgis_name;
    if (!fs::exists(qgis_template))
        qgis_template = project_dir + "/" + qgis_name;
    if (fs::exists(qgis_template)) {
        const std::string destination =
            fs::path(out_dir).parent_path().parent_path().string() + "/" + qgis_name;
        fs::copy_file(qgis_template, destination, fs::copy_options::skip_existing);
    }
#endif

    writeShapes(out_dir, prefix + "_ctrlpts", SHP_POLYLINEZ, kControlPointFields,
        output.connectivity_curves,
        [](const ConnectivityCurve& curve, std::size_t) {
            const int segment_count = curve.curve ? curve.curve->numSegments() : 0;
            return std::vector<std::string>{curve.id, std::to_string(segment_count),
                std::to_string(static_cast<int>(curve.turn_type)), curve.entry_lane_id,
                curve.exit_lane_id, std::to_string(static_cast<int>(curve.motor_lane)),
                curve.fixed_shape ? "1" : "0"};
        },
        [](const ConnectivityCurve& curve, std::vector<ShapePoint>& points) {
            if (curve.curve && curve.curve->numSegments() > 0) {
                for (const auto& segment : curve.curve->segs) {
                    for (const auto& point : segment.ctrl) {
                        const ShapePoint shape_point{point[0], point[1], 0.0};
                        if (std::find(points.begin(), points.end(), shape_point) == points.end())
                            points.push_back(shape_point);
                    }
                }
            }
            if (points.empty() && !curve.geometry.points.empty())
                points = toShapePoints(curve.geometry.points);
            return true;
        });

    writeShapes(out_dir, prefix + "_lanes", SHP_POLYLINEZ, kConnectivityCurveFields,
        output.connectivity_curves,
        [](const ConnectivityCurve& curve, std::size_t) {
            return std::vector<std::string>{curve.id,
                curve.entry_lane_id, curve.exit_lane_id,
                std::to_string(static_cast<int>(curve.turn_type)),
                std::to_string(static_cast<int>(curve.motor_lane)),
                std::to_string(static_cast<int>(curve.motor_logic)),
                curve.fixed_shape ? "1" : "0", curve.update_shape ? "1" : "0"};
        },
        [](const ConnectivityCurve& curve, std::vector<ShapePoint>& points) {
            if (!curve.geometry.points.empty()) {
                points = toShapePoints(curve.geometry.points);
                return true;
            }
            if (!curve.curve || curve.curve->numSegments() == 0)
                return false;
            points = toShapePoints(curve.curve->sampleByShape());
            return true;
        });

    writeShapes(out_dir, prefix + "_laneedges", SHP_POLYLINEZ, kLaneEdgeFields,
        output.lane_edges,
        [](const ConnectivityLaneEdge& edge, std::size_t) {
            return std::vector<std::string>{edge.id, "-1", "", "", ""};
        }, lineGeometry<ConnectivityLaneEdge>);

    writeArea(out_dir, prefix + "_areas", output.area);
    return true;
}

}  // namespace isg
