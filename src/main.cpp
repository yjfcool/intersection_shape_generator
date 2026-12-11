// ============================================================
// 路口形态生成器主程序
// 用法: ./intersection_gen [输入json文件路径]
//   不带参数时按默认顺序处理 datas/ 目录下全部数据集
// ============================================================
#include "io/iodata_json.h"
#include "io/iodata_shapefile.h"
#include "utils/filesystem.hpp"
#include "intersection_shape_generator.h"
#include <chrono>
#include <iostream>
#include <unistd.h>

int main(int argc, char* argv[]) {
    std::vector<std::string> files;
    if (argc > 1) {
        files.emplace_back(argv[1]);
    } else {
        files = {
            std::string(PROJECT_ROOT_DIR) + "/datas/216863072_100002096.json",
            ///*
            // 非机动车道
            std::string(PROJECT_ROOT_DIR) + "/datas/216919972_110001175.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216998066_100000752.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216998043_100000273.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216997312_100000531.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216996998_100000314.json",
            // 有人行横道/安全岛的非机动
            std::string(PROJECT_ROOT_DIR) + "/datas/216784982_110004764.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216798546_110003449.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216798546_110003457.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216863735_100001549.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216863736_100000844.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216805874_100002465.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216870130_100000993.json",
            // 无人行横道的非机动
            std::string(PROJECT_ROOT_DIR) + "/datas/216914386_100000035.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216919975_100001191.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216919972_110001174.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/216919971_110001165.json",
            // 机动车道
            std::string(PROJECT_ROOT_DIR) + "/datas/100000915.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100002465.json",//路口面
            std::string(PROJECT_ROOT_DIR) + "/datas/100000443.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110004764.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100001036.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000536.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000547.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000610.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110003285.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/intersection_ds.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/intersection_jd.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/intersection_cross.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000385-u.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110002137.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000412.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110002479.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110003449.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110002473-u.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110000741-u.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/110000703-u.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000012-nu.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000643.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000643-0.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000598.json",
            std::string(PROJECT_ROOT_DIR) + "/datas/100000699.json", //*/
        };
    }

    for (const auto& fpth : files) {
        ghc::filesystem::path fspath(fpth);
        if (!ghc::filesystem::exists(fspath)) continue;
        std::string fname = fspath.stem().string();
        std::cout << "\n===== Loading input from: " << fname << " =====" << std::endl;
        std::vector<isg::IntersectionInput> inputs = {isg::IntersectionIO::loadFromFile(fpth)};
        for (auto& inp : inputs) {
            std::cout << "Processing input with " << inp.connectivities.size() << " connectivities and "
                      << inp.lanes.size() << " lanes" << std::endl;

            // 保存原始输入到 ./<fname>/input/
            save(inp, "./" + fname + "/input/", "");

            isg::IntersectionShapeGenerator gen;
            isg::IntersectionOutput out;

            auto start_time = std::chrono::high_resolution_clock::now();
            bool success = gen.generate(inp, out, "./" + fname + "/output/");
            auto end_time = std::chrono::high_resolution_clock::now();

            auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

            std::cout << (duration.count() > 15000 ? "\033[31m[W]" : "\033[0m") << "GenTotal: " << duration.count() << " ms" << "\033[0m" << std::endl;

            std::cout << "Performance Stats:" << std::endl;
            // std::cout << "    SDFBuild: " << out.perf.sdf_build_ms << " ms" << std::endl;
            // std::cout << "    Optimization: " << out.perf.optimize_ms << " ms" << std::endl;
            // std::cout << "    GenEdge: " << out.perf.edge_gen_ms << " ms" << std::endl;
            double motor_ms = out.perf.sdf_build_ms + out.perf.precheck_ms +
                out.perf.optimize_ms + out.perf.smooth_ms + out.perf.edge_gen_ms;
            std::cout << "  [Gen-Motor:" << out.perf.motor_count << "] => " << motor_ms << " ms" << std::endl;
            std::cout << "  [Gen-Nonmotor:" << out.perf.nonmotor_count << "] => " << out.perf.nonmotor_ms << " ms" << std::endl;
            std::cout << "  [Gen-Area]    : " << out.perf.area_gen_ms << " ms" << std::endl;

            if (!success) {
                std::cout << "Generation failed!" << std::endl;
                std::cout << "Validation errors: " << gen.lastReport().errors.size() << std::endl;
                for (const auto& err : gen.lastReport().errors) {
                    std::cout << "  " << err << std::endl;
                }
                continue;
            }
            std::cout << "Successfully generated " << out.connectivity_curves.size() << " connectivity curves" << std::endl;

            // 保存生成结果到 ./<fname>/output/
            save(out, "./" + fname + "/output/", "");
        }
    }

    return 0;
}
