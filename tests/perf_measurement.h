#pragma once

#include <algorithm>
#include <vector>

// 重复计时同时保留典型值与最坏值。产品要求限制每次生成，硬上限必须用
// maximum 判定；median 仅用于展示，不能抵消任一次超限。
struct PerfMeasurement {
    double minimum = 0.0;
    double median = 0.0;
    double maximum = 0.0;

    bool exceedsHardLimit(double limit) const { return maximum > limit; }
};

inline PerfMeasurement summarizePerformance(std::vector<double> samples) {
    if (samples.empty()) return {};
    std::sort(samples.begin(), samples.end());
    const auto count = samples.size();
    PerfMeasurement result;
    result.minimum = samples.front();
    result.median = count % 2 ? samples[count / 2]
        : 0.5 * (samples[count / 2 - 1] + samples[count / 2]);
    result.maximum = samples.back();
    return result;
}
