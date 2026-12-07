#include "generation/curve_sampling.h"
#include "curve/curve_utils.h"
#include "utils.h"

#include <algorithm>
#include <cmath>

namespace isg {

void buildSampledCurveIndex(SampledCurve& sampled) {
    sampled.bbox = BoundingBox2d();
    sampled.segment_boxes.clear();
    sampled.segment_midpoints.clear();
    sampled.block_boxes.clear();
    for (const auto& point : sampled.pts)
        sampled.bbox.expand(point);
    if (sampled.pts.size() < 2)
        return;
    const std::size_t nseg = sampled.pts.size() - 1;
    sampled.segment_boxes.resize(nseg);
    sampled.segment_midpoints.reserve(nseg);
    sampled.block_boxes.resize((nseg + kSampleBlockSize - 1) / kSampleBlockSize);
    for (std::size_t i = 0; i < nseg; ++i) {
        sampled.segment_boxes[i].expand(sampled.pts[i]);
        sampled.segment_boxes[i].expand(sampled.pts[i + 1]);
        sampled.segment_midpoints.push_back(
            0.5 * (sampled.pts[i] + sampled.pts[i + 1]));
        BoundingBox2d& block = sampled.block_boxes[i / kSampleBlockSize];
        block.expand(sampled.pts[i]);
        block.expand(sampled.pts[i + 1]);
    }
}

SampledCurve sampleCurveForIntersections(
    const BezierCurve& curve, int minimum_samples) {
    SampledCurve sampled;
    sampled.start = curve.startPt();
    sampled.end = curve.endPt();
    int count = std::max(
        minimum_samples, static_cast<int>(std::ceil(curve.arcLength() / 0.35)) + 1);
    sampled.pts = curve.sampleByArcLength(std::min(count, 160));
    buildSampledCurveIndex(sampled);
    return sampled;
}

std::vector<SampledSiblingCurve> sampleSiblingsForIntersections(
    const std::vector<SiblingCurve>& siblings, int minimum_samples,
    bool sample_exempt) {
    std::vector<SampledSiblingCurve> sampled;
    sampled.reserve(siblings.size());
    for (const auto& sibling : siblings) {
        SampledSiblingCurve item;
        item.id = sibling.id;
        item.exempt_a1 = sibling.exempt_a1;
        item.expected_side = sibling.expected_side;
        item.ref_perp = sibling.ref_perp;
        item.shared_endpoint = sibling.shared_endpoint;
        item.curve = sibling.curve;
        if (sample_exempt || !sibling.exempt_a1)
            item.sampled = sampleCurveForIntersections(sibling.curve, minimum_samples);
        sampled.push_back(std::move(item));
    }
    return sampled;
}

// 对两条采样曲线执行带业务端点豁免的线段相交检查，并可选检测近距离平行贴合。
// 返回 true 表示存在端点容差之外的交叉或重叠，并可写出冲突位置。
//
// 分块剪枝说明：内层用 b 的分块粗包围盒整段跳过与当前 a 段必然分离的区间。
// 判据与逐段的 max<min 分离判断完全一致（BoundingBox2d::intersects 用闭区间），
// 所以跳过的都是原本也会被 continue 的配对；i、j 仍按升序访问，写出的首个
// 冲突位置与逐段遍历一致。
bool sampledCurvesIntersectBusiness(
    const SampledCurve& a, const SampledCurve& b, double endpoint_tol,
    Vec2d* out, bool detect_near_overlap) {
    if (a.pts.size() < 2 || b.pts.size() < 2 || !a.bbox.intersects(b.bbox))
        return false;
    const int na = static_cast<int>(a.pts.size()) - 1;
    const int nb = static_cast<int>(b.pts.size()) - 1;
    const bool has_boxes = a.segment_boxes.size() == a.pts.size() - 1 &&
        b.segment_boxes.size() == b.pts.size() - 1;
    const bool has_blocks = has_boxes &&
        b.block_boxes.size() ==
            static_cast<std::size_t>((nb + kSampleBlockSize - 1) / kSampleBlockSize) &&
        a.block_boxes.size() ==
            static_cast<std::size_t>((na + kSampleBlockSize - 1) / kSampleBlockSize);
    const int nblock = has_blocks ? static_cast<int>(b.block_boxes.size()) : 1;
    unsigned long long block_mask = 0;
    for (int ai = 0; ai < na; ++ai) {
        if (has_blocks) {
            // 两侧先作块级配对；同一a块内16条线段复用其可能命中的b块。
            // 位图仅剔除包围盒严格分离的块，保留原ai/bi顺序及首交点口径。
            if (nblock <= 64 && (ai % kSampleBlockSize) == 0) {
                block_mask = 0;
                for (int blk = 0; blk < nblock; ++blk)
                    if (a.block_boxes[ai / kSampleBlockSize].intersects(b.block_boxes[blk]))
                        block_mask |= 1ULL << blk;
                if (!block_mask) {
                    ai += kSampleBlockSize - 1;
                    continue;
                }
            }
            // a 侧整块与 b 的总包围盒分离时，跳过该块的全部 a 段。
            if ((ai % kSampleBlockSize) == 0 &&
                !a.block_boxes[ai / kSampleBlockSize].intersects(b.bbox)) {
                ai += kSampleBlockSize - 1;
                continue;
            }
            if (!a.segment_boxes[ai].intersects(b.bbox))
                continue;
        }
        unsigned long long remaining_blocks = block_mask;
        for (int iteration = 0; iteration < nblock; ++iteration) {
            int blk = iteration;
            if (has_blocks && nblock <= 64) {
                if (!remaining_blocks) break;
                blk = __builtin_ctzll(remaining_blocks);
                remaining_blocks &= remaining_blocks - 1;
            }
            int bi_begin = 0;
            int bi_end = nb;
            if (has_blocks) {
                if (!a.segment_boxes[ai].intersects(b.block_boxes[blk]))
                    continue;
                bi_begin = blk * kSampleBlockSize;
                bi_end = std::min(nb, bi_begin + kSampleBlockSize);
            }
            for (int bi = bi_begin; bi < bi_end; ++bi) {
                if (has_boxes &&
                    !a.segment_boxes[ai].intersects(b.segment_boxes[bi]))
                    continue;
                const Vec2d& a0 = a.pts[ai];
                const Vec2d& a1 = a.pts[ai + 1];
                const Vec2d& b0 = b.pts[bi];
                const Vec2d& b1 = b.pts[bi + 1];
                if (std::max(a0.x(), a1.x()) < std::min(b0.x(), b1.x()) ||
                    std::max(b0.x(), b1.x()) < std::min(a0.x(), a1.x()) ||
                    std::max(a0.y(), a1.y()) < std::min(b0.y(), b1.y()) ||
                    std::max(b0.y(), b1.y()) < std::min(a0.y(), a1.y()))
                    continue;
                const Vec2d amid = a.segment_midpoints.size() == a.pts.size() - 1
                    ? a.segment_midpoints[ai]
                    : 0.5 * (a0 + a1);
                const Vec2d bmid = b.segment_midpoints.size() == b.pts.size() - 1
                    ? b.segment_midpoints[bi]
                    : 0.5 * (b0 + b1);
                if ((amid - bmid).squaredNorm() > 900.0)
                    continue;
                Vec2d isect;
                if (!segmentsIntersect(a0, a1, b0, b1, &isect)) {
                    if (!detect_near_overlap)
                        continue;
                    Vec2d ad = a1 - a0;
                    Vec2d bd = b1 - b0;
                    if (ad.norm() < 1e-8 || bd.norm() < 1e-8)
                        continue;
                    if (std::abs(ad.normalized().dot(bd.normalized())) < 0.96)
                        continue;
                    double near_dist = std::min({
                        pointToSegment(a0, b0, b1).first,
                        pointToSegment(a1, b0, b1).first,
                        pointToSegment(b0, a0, a1).first,
                        pointToSegment(b1, a0, a1).first
                    });
                    if (near_dist > 0.18)
                        continue;
                    isect = 0.5 * (amid + bmid);
                }
                if (std::min({(isect - a.start).norm(), (isect - a.end).norm(),
                              (isect - b.start).norm(), (isect - b.end).norm()}) <= endpoint_tol)
                    continue;
                if (out)
                    *out = isect;
                return true;
            }
        }
    }
    return false;
}

}  // 命名空间 isg
