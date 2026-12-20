#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int untested = -1;
constexpr int tombstone = -2;

class Random {
    std::mt19937_64 state;
public:
    explicit Random(std::uint64_t seed) : state(seed) {}
    double uniform() { return static_cast<double>(state() >> 11) * 0x1.0p-53; }
};

struct Ballot {
    int bills, required;
    bool passes(double probability, Random &rng) const {
        int approvals = 0;
        for (int draw = 0; draw < bills; ++draw) approvals += rng.uniform() < probability;
        return approvals >= required;
    }
};

using Route = std::vector<int>;
using Detours = std::vector<std::vector<Route>>;

Detours make_detours(int rank) {
    Detours possible(2 * rank);
    for (int a = 0; a < 2 * rank; ++a) {
        auto &routes = possible[a];
        for (int b = 0; b < 2 * rank; ++b) {
            if (b / 2 == a / 2) continue;
            routes.push_back({b, a, b ^ 1});
            for (int c = 0; c < b; ++c) {
                if (c / 2 == b / 2 || c / 2 == a / 2) continue;
                Route steps = {a, b, b ^ 1, c, c ^ 1};
                std::sort(steps.begin(), steps.end());
                const auto bit = [a,b](int port) {
                    if (port / 2 == a / 2) return 1;
                    if (port / 2 == b / 2) return 2;
                    return 4;
                };
                do {
                    int site = 0;
                    int visited = 1;
                    bool simple = true;
                    for (int port : steps) {
                        const int tag = bit(port);
                        const bool forward = port == a || port == b || port == c;
                        if (forward == ((site & tag) != 0)) { simple = false; break; }
                        site ^= tag;
                        if (visited & (1 << site)) { simple = false; break; }
                        visited |= 1 << site;
                    }
                    if (simple && site == 1) routes.push_back(steps);
                } while (std::next_permutation(steps.begin(), steps.end()));
            }
        }
        std::stable_sort(routes.begin(), routes.end(), [](const Route &left, const Route &right) {
            return left.size() < right.size();
        });
    }
    return possible;
}

struct Node {
    int germ, parent, parent_port;
    std::vector<int> port;
};

struct Work {
    int source, port;
};

struct Counts {
    int square = 0;
    int cube = 0;
    int mirrored = 0;
    int conflicts = 0;
    int tombstones = 0;
    int charged = 0;
    int mutated = 0;
    int requests_outside_calibration = 0;
};

class PortGraph {
    std::map<int, Detours> recorded_detours;
    std::deque<Work> frontier;
    std::vector<int> ranks;
    bool allow_mutation;
    Random rng;
    Ballot ordinary;
    std::vector<double> rates;
    int record_limit;
    int detour_limit;

    int birth(int germ, int parent, int parent_port) {
        const int id = static_cast<int>(nodes.size());
        const int rank = ranks[germ];
        nodes.push_back({germ, parent, parent_port, std::vector<int>(2 * rank, untested)});
        if (parent_port >= 0) link(parent, parent_port, id);
        for (int port = 0; port < rank * 2; ++port) {
            if (nodes[id].port[port] == untested) frontier.push_back({id,port});
        }
        if (allow_mutation && (parent_port < 0 || rng.uniform() < 1. / 64.)) {
            frontier.push_back({id,-3});
            if (rank > 1) frontier.push_back({id,-4});
        }
        return id;
    }

    void link(int a, int port, int b) {
        assert(nodes[a].germ == nodes[b].germ && a != b);
        assert(nodes[a].port[port] == untested && nodes[b].port[port ^ 1] == untested);
        nodes[a].port[port] = b;
        nodes[b].port[port ^ 1] = a;
    }

    void mutate(int source, int delta) {
        const int rank = ranks[nodes[source].germ] + delta;
        if (rank >= static_cast<int>(rates.size())) {
            ++counts.requests_outside_calibration;
            return;
        }
        Ballot bootstrap{8,1};
        counts.charged += bootstrap.bills;
        if (bootstrap.passes(rates[rank], rng)) {
            const int germ = static_cast<int>(ranks.size());
            ranks.push_back(rank);
            birth(germ, source, untested);
            ++counts.mutated;
        }
    }

    void fail(int source, int port) {
        assert(nodes[source].port[port] == untested);
        nodes[source].port[port] = tombstone;
        ++counts.tombstones;
    }

public:
    std::vector<Node> nodes;
    Counts counts;
    PortGraph(int rank, int capacity, int detours, Ballot policy, std::vector<double> calibration,
              bool mutation, std::uint64_t seed)
        : ranks{rank}, allow_mutation(mutation), rng(seed), ordinary(policy), rates(calibration),
          record_limit(capacity), detour_limit(detours) {
        nodes.reserve(capacity);
        birth(0, untested, untested);
    }

    void attempt(int source, int port, double probability) {
        if (nodes[source].port[port] != untested) return;
        const int rank = ranks[nodes[source].germ];
        const auto [iter, inserted] = recorded_detours.try_emplace(rank);
        if (inserted) iter->second = make_detours(rank);
        const auto &table = iter->second[port];
        int target = untested, shortest = 0;
        for (const auto &route : table) {
            if (static_cast<int>(route.size()) > detour_limit) break;
            int arrival = source;
            for (int direction : route) {
                arrival = nodes[arrival].port[direction];
                if (arrival < 0) break;
            }
            if (arrival < 0) continue;
            if (target != untested && arrival != target) {
                ++counts.conflicts;
                fail(source, port);
                return;
            }
            if (target == untested) {
                target = arrival;
                shortest = static_cast<int>(route.size());
            }
        }

        if (target != untested) {
            const int opposite = nodes[target].port[port ^ 1];
            if (opposite == tombstone) {
                ++counts.mirrored;
                fail(source, port);
                return;
            }
            if (opposite != untested) {
                ++counts.conflicts;
                fail(source, port);
                return;
            }
        }

        counts.charged += ordinary.bills;
        if (ordinary.passes(probability, rng)) {
            if (target == untested) {
                birth(nodes[source].germ, source, port);
            } else {
                link(source, port, target);
                if (shortest == 3) ++counts.square;
                if (shortest == 5) ++counts.cube;
            }
        } else {
            fail(source, port);
            if (target != untested) fail(target, port ^ 1);
        }
    }

    void grow() {
        while (!frontier.empty() && static_cast<int>(nodes.size()) < record_limit) {
            const auto next = frontier.front();
            frontier.pop_front();
            if (next.port < 0) {
                mutate(next.source, next.port == -3 ? 1 : -1);
            } else {
                attempt(next.source, next.port, rates[ranks[nodes[next.source].germ]]);
            }
        }
    }

    std::vector<int> audit() const {
        // The growth code stores no positions. Address reconstruction happens
        // only here, separately in each connected patch.
        std::vector<std::vector<int>> positions;
        positions.reserve(nodes.size());
        std::vector<std::set<std::vector<int>>> occupied(ranks.size());
        std::vector<int> population(ranks.size());
        int alias_count = 0, interior_3 = 0;
        int total_rank_three = 0, span = 0;
        for (const auto &node : nodes) {
            ++population[node.germ];
            std::vector<int> x(ranks[node.germ]);
            if (node.parent_port >= 0) {
                x = positions[node.parent];
                x[node.parent_port / 2] += node.parent_port % 2 ? -1 : 1;
            }
            const bool unique = occupied[node.germ].insert(x).second;
            alias_count += !unique;
            if (ranks[node.germ] == 3) ++total_rank_three;
            positions.push_back(x);
        }
        for (std::size_t id = 0; id < nodes.size(); ++id) {
            const auto &node = nodes[id];
            if (node.parent >= 0 && node.parent_port < 0) {
                assert(std::abs(ranks[node.germ] - ranks[nodes[node.parent].germ]) == 1);
            }
            bool full = true;
            for (int a = 0; a < static_cast<int>(node.port.size()); ++a) {
                const int next = node.port[a];
                if (next < 0) { full = false; continue; }
                assert(nodes[next].germ == node.germ && nodes[next].port[a ^ 1] == static_cast<int>(id));
                auto expected = positions[id];
                expected[a / 2] += a % 2 ? -1 : 1;
                assert(expected == positions[next]);
            }
            if (full && ranks[node.germ] == 3) ++interior_3;
            for (int tag : positions[id]) span = std::max(span, std::abs(tag));
        }
        int largest_rank_three = 0, largest_other = 0, aliases_in_largest_three = 0;
        for (std::size_t g = 0; g < ranks.size(); ++g) {
            const int distinct = static_cast<int>(occupied[g].size());
            if (ranks[g] == 3 && distinct > largest_rank_three) {
                largest_rank_three = distinct;
                aliases_in_largest_three = population[g] - distinct;
            }
            if (ranks[g] != 3) largest_other = std::max(largest_other, distinct);
        }
        return {static_cast<int>(nodes.size()), alias_count, span,
                static_cast<int>(ranks.size()), largest_rank_three, total_rank_three,
                largest_other, aliases_in_largest_three, interior_3};
    }
};

std::array<int,3> with_addresses(int rank, int side, Ballot policy, double rate,
                                  int budget, std::uint64_t seed) {
    // Independent-bond reference with supplied vertex identity.
    int volume = 1, origin = 0;
    std::vector<int> strides(rank);
    for (int &stride : strides) {
        stride = volume;
        origin += (side / 2) * stride;
        volume *= side;
    }
    std::vector<bool> seen(volume);
    std::vector<int> queue{origin};
    queue.reserve(std::min(budget, volume));
    seen[origin] = true;
    bool boundary = false;
    Random rng(seed);
    int inspected = 0;
    for (std::size_t position = 0; position < queue.size() && !boundary
            && static_cast<int>(queue.size()) < budget; ++position) {
        const int current = queue[position];
        for (int step : strides) {
            const int coord = (current / step) % side;
            if (coord == 0 || coord == side - 1) { boundary = true; break; }
            for (int sign : {-1,1}) {
                const int next = current + sign * step;
                if (seen[next]) continue;
                ++inspected;
                if (policy.passes(rate,rng)) {
                    queue.push_back(next);
                    seen[next] = true;
                }
            }
        }
    }
    return {static_cast<int>(queue.size()), static_cast<int>(boundary), inspected * policy.bills};
}

void fixtures() {
    std::vector<double> rates(5, 1.);
    PortGraph failure(3, 64, 5, {1,1}, rates, false, 1);
    failure.attempt(0,0,0.);
    failure.attempt(0,2,1.);
    failure.attempt(1,0,1.);
    failure.attempt(2,3,1.);
    failure.attempt(3,0,1.);
    failure.attempt(3,1,1.);
    const auto failed = failure.audit();
    assert(failed[0] == 5 && failed[1] == 0 && failure.counts.mirrored == 1);

    PortGraph cube(3, 64, 5, {1,1}, rates, false, 1);
    int from = 0;
    for (int hop : {2,4,0,3,5}) {
        cube.attempt(from,hop,1.);
        from = cube.nodes[from].port[hop];
    }
    cube.attempt(0,0,1.);
    assert(cube.nodes[0].port[0] == from && cube.counts.cube == 1 && cube.audit()[1] == 0);

    PortGraph long_loop(3, 64, 5, {1,1}, rates, false, 1);
    from = 0;
    for (int hop : {2,2,2,0,3,3,3}) {
        long_loop.attempt(from,hop,1.);
        from = long_loop.nodes[from].port[hop];
    }
    long_loop.attempt(0,0,1.);
    const auto loop = long_loop.audit();
    assert(long_loop.nodes[0].port[0] != from && loop[1] == 1);
    std::cout << failed[0] << ' ' << failure.counts.mirrored << ' ' << cube.counts.cube
              << ' ' << loop[1] << '\n';
}

int main(int argc, char **args) {
    if (argc == 2 && std::string(args[1]) == "fixtures") {
        fixtures();
        return 0;
    }
    if (argc < 12) return 2;
    const std::string mode = args[1];
    int rank = std::stoi(args[2]);
    int side = std::stoi(args[3]);
    const Ballot protocol{std::stoi(args[4]),std::stoi(args[5])};
    int paths = std::stoi(args[6]), detours = std::stoi(args[7]);
    const auto seed = std::stoull(args[8]);
    std::vector<double> rates(1,0.);
    for (int i = 9; i < argc; ++i) rates.push_back(std::stod(args[i]));
    const int capacity = side * side * side;
    for (int trial = 0; trial < paths; ++trial) {
        auto ticket = seed + static_cast<std::uint64_t>(trial) * 62837;
        if (mode == "oracle") {
            for (int count : with_addresses(rank,side,protocol,rates.at(rank),capacity,ticket))
                std::cout << count << ' ';
        } else {
            PortGraph graph(rank,capacity,detours,protocol,rates,mode=="germs",ticket);
            graph.grow();
            for (int count : graph.audit()) std::cout << count << ' ';
            const auto &s = graph.counts;
            std::cout << s.square << ' ' << s.cube << ' ' << s.mirrored << ' ' << s.conflicts
                      << ' ' << s.tombstones << ' ' << s.charged << ' ' << s.mutated
                      << ' ' << s.requests_outside_calibration << ' ';
        }
        std::cout << '\n';
    }
}
