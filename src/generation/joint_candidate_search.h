#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace isg {

/// 有限候选域的联合搜索结果。域耗尽仅说明当前候选集无解，绝不证明几何全域无解。
enum class JointSearchStatus { Solved, CandidateDomainExhausted, BudgetExhausted };

struct JointSearchResult {
    JointSearchStatus status = JointSearchStatus::CandidateDomainExhausted;
    std::vector<std::size_t> selected;
    std::size_t nodes = 0;
    std::size_t checks = 0;
    std::size_t selected_cost = 0;
    std::size_t empty_variable = static_cast<std::size_t>(-1);
    std::size_t blocking_variable = static_cast<std::size_t>(-1);
    // 域清空的传播来源，包含经多个活动成员间接施加约束的外部固定邻居。
    std::vector<std::size_t> conflict_variables;
};

/// 跨端点成员只以候选变量参与约束；固定成员使用单元素域。
/// 惰性兼容矩阵、弧一致性和动态最小域优先共同限制搜索量；截止时间覆盖矩阵求值。
/// 回调必须无副作用，且应使用最终曲线审计的同一配对口径。
/// solution_allowed可补整族三元及以上形态门禁；拒绝叶节点仍在同一成本/预算内继续。
inline JointSearchResult searchJointCandidates(
    const std::vector<std::size_t>& sizes,
    const std::vector<std::pair<std::size_t, std::size_t>>& edges,
    const std::function<bool(std::size_t, std::size_t, std::size_t, std::size_t)>& forbidden,
    std::size_t max_nodes = 10000, double max_ms = 750.0,
    const std::vector<std::vector<std::size_t>>& costs = {},
    std::size_t max_cost = std::numeric_limits<std::size_t>::max(),
    const std::function<bool(const std::vector<std::size_t>&)>& solution_allowed = {}) {
    JointSearchResult result;
    const auto start = std::chrono::steady_clock::now();
    bool limited = false;
    const auto expired = [&]() {
        if (limited) return true;
        limited = result.nodes > max_nodes ||
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - start).count() >= max_ms;
        return limited;
    };
    std::vector<std::vector<unsigned char>> memo(edges.size());
    // AC-2001残留支撑：域缩减后先验证上次支撑是否仍在域内，避免每轮
    // 都从候选0重扫兼容矩阵。分支回溯只改变域，缓存支撑须用实时成员表验证。
    const std::size_t no_support = std::numeric_limits<std::size_t>::max();
    std::vector<std::vector<std::size_t>> supports(2 * edges.size());
    std::vector<std::vector<std::size_t>> incident(sizes.size());
    for (std::size_t e = 0; e < edges.size(); ++e) {
        incident[edges[e].first].push_back(e);
        incident[edges[e].second].push_back(e);
        supports[2 * e].assign(sizes[edges[e].first], no_support);
        supports[2 * e + 1].assign(sizes[edges[e].second], no_support);
    }
    const auto conflicts = [&](std::size_t e, std::size_t a, std::size_t b) {
        const auto& edge = edges[e];
        auto& table = memo[e];
        if (table.empty()) table.resize(sizes[edge.first] * sizes[edge.second], 0);
        auto& cell = table[a * sizes[edge.second] + b];
        if (!cell) {
            if ((++result.checks & 255u) == 0 && expired()) return true;
            cell = forbidden(edge.first, a, edge.second, b) ? 2 : 1;
        }
        return cell == 2;
    };
    typedef std::vector<std::vector<std::size_t>> Domains;
    Domains domains(sizes.size());
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        if (!sizes[i]) {
            result.empty_variable = i;
            return result;
        }
        domains[i].resize(sizes[i]);
        std::iota(domains[i].begin(), domains[i].end(), 0);
    }
    // 所有搜索路径都先应用相同成本下界，禁止为本成本层不可能采用的
    // 候选求几何兼容；回溯只缩小域，不改变候选成本或最少段数语义。
    const auto prune_cost = [&](Domains& current) {
        if (costs.empty()) return true;
        std::vector<std::size_t> minima(current.size());
        std::size_t lower = 0;
        for (std::size_t i = 0; i < current.size(); ++i) {
            if (current[i].empty()) return false;
            minima[i] = std::numeric_limits<std::size_t>::max();
            for (auto c : current[i]) minima[i] = std::min(minima[i], costs[i][c]);
            lower += minima[i];
        }
        if (lower > max_cost) return false;
        for (std::size_t i = 0; i < current.size(); ++i) {
            auto& domain = current[i];
            domain.erase(std::remove_if(domain.begin(), domain.end(),
                [&](std::size_t c) {
                    return costs[i][c] > max_cost - (lower - minima[i]);
                }), domain.end());
        }
        return true;
    };
    std::function<bool(Domains&)> propagate = [&](Domains& current) {
        if (!prune_cost(current)) return false;
        // 保留删值原因的传递闭包。最后清空域的那条边可能两端都是变量，
        // 真正阻塞源却是几轮传播之前的外部单元素域，不能只返回最后两个成员。
        std::vector<std::vector<unsigned char>> causes(sizes.size(),
            std::vector<unsigned char>(sizes.size(), 0));
        std::vector<std::vector<unsigned char>> present(sizes.size());
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            present[i].assign(sizes[i], 0);
            for (auto c : current[i]) present[i][c] = 1;
        }
        // 按实际删除的域重排关联边，避免每次删值都重扫整个约束图。
        std::vector<std::size_t> queue(edges.size());
        std::iota(queue.begin(), queue.end(), 0);
        // 外部单元素域和已分支变量先传播，尽早剔除不可能候选，避免先为
        // 大域之间的候选计算随后会被固定邻居否决的支撑。
        std::stable_sort(queue.begin(), queue.end(), [&](std::size_t a, std::size_t b) {
            return current[edges[a].first].size() * current[edges[a].second].size() <
                current[edges[b].first].size() * current[edges[b].second].size();
        });
        std::vector<unsigned char> queued(edges.size(), 1);
        for (std::size_t q = 0; q < queue.size(); ++q) {
            // 即使命中兼容缓存而没有新几何检查，传播本身也必须受截止时间约束。
            if (expired()) return false;
            const auto e = queue[q];
            queued[e] = 0;
            const auto& edge = edges[e];
            for (int side = 0; side < 2; ++side) {
                const auto a = side ? edge.second : edge.first;
                const auto b = side ? edge.first : edge.second;
                auto& domain = current[a];
                const auto before = domain.size();
                domain.erase(std::remove_if(domain.begin(), domain.end(),
                    [&](std::size_t ai) {
                        auto& support = supports[2 * e + side][ai];
                        if (support != no_support && present[b][support]) return false;
                        for (auto bi : current[b])
                            if (!(side ? conflicts(e, bi, ai) : conflicts(e, ai, bi))) {
                                support = bi;
                                return false;
                            }
                        present[a][ai] = 0;
                        return true;
                    }), domain.end());
                if (domain.size() != before) {
                    causes[a][b] = 1;
                    for (std::size_t i = 0; i < sizes.size(); ++i)
                        causes[a][i] = causes[a][i] || causes[b][i];
                }
                if (domain.empty()) {
                    result.empty_variable = a;
                    result.blocking_variable = b;
                    result.conflict_variables.clear();
                    result.conflict_variables.push_back(a);
                    for (std::size_t i = 0; i < sizes.size(); ++i)
                        if (causes[a][i]) result.conflict_variables.push_back(i);
                    return false;
                }
                if (limited) return false;
                if (domain.size() != before)
                    for (auto next : incident[a])
                        if (next != e && !queued[next]) {
                            queued[next] = 1;
                            queue.push_back(next);
                        }
            }
        }
        if (!costs.empty()) {
            // 总附加段数也是联合约束。单独给每条曲线按段数排序并不能保证
            // 全簇最少段数；这里用各剩余域的最小成本作可行下界并继续传播。
            std::vector<std::size_t> minima(current.size());
            std::size_t lower = 0;
            for (std::size_t i = 0; i < current.size(); ++i) {
                minima[i] = std::numeric_limits<std::size_t>::max();
                for (auto c : current[i]) minima[i] = std::min(minima[i], costs[i][c]);
                lower += minima[i];
            }
            if (lower > max_cost) return false;
            bool changed = false;
            for (std::size_t i = 0; i < current.size(); ++i) {
                const auto before = current[i].size();
                auto& domain = current[i];
                domain.erase(std::remove_if(domain.begin(), domain.end(),
                    [&](std::size_t c) {
                        return costs[i][c] > max_cost - (lower - minima[i]);
                    }), domain.end());
                changed = changed || domain.size() != before;
            }
            if (changed) return !expired() && propagate(current);
        }
        return true;
    };
    std::function<bool(Domains&)> search = [&](Domains& current) {
        ++result.nodes;
        if (expired() || !propagate(current)) return false;
        std::size_t variable = sizes.size();
        for (std::size_t i = 0; i < current.size(); ++i)
            if (current[i].size() > 1 &&
                (variable == sizes.size() || current[i].size() < current[variable].size() ||
                 (current[i].size() == current[variable].size() &&
                  incident[i].size() > incident[variable].size())))
                variable = i;
        if (variable == sizes.size()) {
            result.selected.clear();result.selected_cost=0;
            for (std::size_t i = 0; i < current.size(); ++i) {
                result.selected.push_back(current[i].front());
                if (!costs.empty()) result.selected_cost += costs[i][current[i].front()];
            }
            // 整族间距均衡是三元及以上约束，不能由两两不交推出；叶节点
            // 拒绝后继续同一成本层回溯，不将第一次配对可行组合冒充完整解。
            if(solution_allowed && !solution_allowed(result.selected)) {
                result.selected.clear();result.selected_cost=0;return false;
            }
            return true;
        }
        for (auto candidate : current[variable]) {
            Domains next = current;
            next[variable].assign(1, candidate);
            if (search(next)) return true;
            if (limited) break;
        }
        return false;
    };
    // 大候选域先尝试有界前向检查：只为已选值过滤邻居，不预先求全域的
    // 两两支撑。常见保序问题只需少数分支即可找到完整兼容解，原先却先做
    // 数十万次AC配对。探测与AC共享兼容缓存、成本层及总预算；未命中时
    // 回到原AC搜索，不把探测失败当作域无解，也不接受任何部分组合。
    std::size_t probe_nodes = 0;
    // 探测按确定的配对工作量限幅，避免机器负载使同一候选域在100ms
    // 附近随机切换到成本更高的AC。仍受原节点及整次搜索时限约束；
    // 262144次未缓存配对或128节点后回退，绝不另开时间/节点预算。
    const std::size_t probe_check_limit = result.checks + 262144;
    const auto probe_expired = [&]() {
        return probe_nodes >= 128 || result.checks >= probe_check_limit || expired();
    };
    std::function<bool(Domains&, std::vector<unsigned char>&)> forward_probe =
        [&](Domains& current, std::vector<unsigned char>& assigned) {
            if (probe_expired() || !prune_cost(current)) return false;
            ++probe_nodes;
            ++result.nodes;
            // 单元素域无需逐层复制整个问题；迭代传播新增的固定值，仍检查
            // 它的全部约束边。一次筛选可能产生新的单元素域，继续直到稳定。
            bool fixed_changed = true;
            while (fixed_changed) {
                fixed_changed = false;
                for (std::size_t i = 0; i < sizes.size(); ++i) {
                    if (current[i].empty()) return false;
                    if (assigned[i] || current[i].size() != 1) continue;
                    if (probe_expired()) return false;
                    assigned[i] = 1;
                    fixed_changed = true;
                    for (const auto e : incident[i]) {
                        const auto& edge = edges[e];
                        const auto other = edge.first == i ? edge.second : edge.first;
                        const auto candidate = current[i].front();
                        auto& domain = current[other];
                        domain.erase(std::remove_if(domain.begin(), domain.end(),
                            [&](std::size_t value) {
                                return edge.first == i ? conflicts(e, candidate, value) :
                                    conflicts(e, value, candidate);
                            }), domain.end());
                        if (domain.empty() || limited) return false;
                    }
                }
                if (!prune_cost(current)) return false;
            }
            std::size_t variable = sizes.size();
            for (std::size_t i = 0; i < sizes.size(); ++i) {
                if (current[i].empty()) return false;
                if (!assigned[i] && (variable == sizes.size() ||
                    current[i].size() < current[variable].size() ||
                    (current[i].size() == current[variable].size() &&
                     incident[i].size() > incident[variable].size()))) variable = i;
            }
            if (variable == sizes.size()) {
                result.selected.clear();
                result.selected_cost = 0;
                for (std::size_t i = 0; i < sizes.size(); ++i) {
                    result.selected.push_back(current[i].front());
                    if (!costs.empty()) result.selected_cost += costs[i][current[i].front()];
                }
                if(result.selected_cost>max_cost || (solution_allowed && !solution_allowed(result.selected))) {
                    result.selected.clear();result.selected_cost=0;return false;
                }
                return true;
            }
            for (const auto candidate : current[variable]) {
                if (probe_expired()) return false;
                Domains next = current;
                next[variable].assign(1, candidate);
                if (!prune_cost(next)) continue;
                bool valid = true;
                for (const auto e : incident[variable]) {
                    const auto& edge = edges[e];
                    const auto other = edge.first == variable ? edge.second : edge.first;
                    auto& domain = next[other];
                    domain.erase(std::remove_if(domain.begin(), domain.end(),
                        [&](std::size_t value) {
                            return edge.first == variable ? conflicts(e, candidate, value) :
                                conflicts(e, value, candidate);
                        }), domain.end());
                    if (domain.empty() || limited) { valid = false; break; }
                }
                if (!valid) continue;
                if (!costs.empty()) {
                    std::size_t lower = 0;
                    for (std::size_t i = 0; i < sizes.size(); ++i) {
                        std::size_t minimum = std::numeric_limits<std::size_t>::max();
                        for (auto value : next[i]) minimum = std::min(minimum, costs[i][value]);
                        lower += minimum;
                    }
                    if (lower > max_cost) continue;
                }
                auto next_assigned = assigned;
                next_assigned[variable] = 1;
                if (forward_probe(next, next_assigned)) return true;
            }
            return false;
        };
    std::vector<unsigned char> assigned(sizes.size(), 0);
    Domains probe_domains = domains;
    const bool probe_solved = forward_probe(probe_domains, assigned);
    if (!probe_solved) {
        result.selected.clear();
        result.selected_cost = 0;
    }
    if (probe_solved || search(domains)) result.status = JointSearchStatus::Solved;
    else if (limited) result.status = JointSearchStatus::BudgetExhausted;
    return result;
}

/// 在有限候选域内按总成本逐级求解：先全单段，再最少必要附加段数。
/// 上一成本层完整耗尽后才升级；节点/时间耗尽立即返回，不宣称单段几何无解。
/// costs 必须与 sizes 一一对应，成本通常为普通曲线的段数减一；固定/掉头为零。
inline JointSearchResult searchJointCandidatesByCost(
    const std::vector<std::size_t>& sizes,
    const std::vector<std::pair<std::size_t, std::size_t>>& edges,
    const std::function<bool(std::size_t, std::size_t, std::size_t, std::size_t)>& forbidden,
    const std::vector<std::vector<std::size_t>>& costs,
    std::size_t max_nodes = 10000, double max_ms = 750.0,
    const std::function<bool(const std::vector<std::size_t>&)>& solution_allowed = {}) {
    JointSearchResult total;
    if (costs.size() != sizes.size()) return total;
    std::size_t lower = 0, upper = 0;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        if (costs[i].size() != sizes[i] || sizes[i] == 0) {
            total.empty_variable = i;
            return total;
        }
        lower += *std::min_element(costs[i].begin(), costs[i].end());
        upper += *std::max_element(costs[i].begin(), costs[i].end());
    }
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t limit = lower; limit <= upper; ++limit) {
        const double remaining_ms = max_ms - std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - start).count();
        if (remaining_ms <= 0.0 || total.nodes > max_nodes) {
            total.status = JointSearchStatus::BudgetExhausted;
            return total;
        }
        auto attempt = searchJointCandidates(sizes, edges, forbidden,
            max_nodes - total.nodes, remaining_ms, costs, limit,solution_allowed);
        attempt.nodes += total.nodes;
        attempt.checks += total.checks;
        total = std::move(attempt);
        if (total.status != JointSearchStatus::CandidateDomainExhausted) return total;
    }
    return total;
}

}  // namespace isg
