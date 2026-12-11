// Energy-conserving, intrinsically supported permutation and reservoir moves.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int types = 3;
constexpr int max_change = 8;

class Random {
    std::uint64_t state;
public:
    explicit Random(std::uint64_t seed) : state(seed) {}
    std::uint64_t next() {
        std::uint64_t value = (state += 0x9e3779b97f4a7c15ULL);
        value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
        value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
        return value ^ (value >> 31);
    }
    int integer(int limit) {
        const std::uint64_t modulus = static_cast<std::uint64_t>(limit);
        const std::uint64_t threshold = (std::uint64_t(0) - modulus) % modulus;
        std::uint64_t value;
        do { value = next(); } while (value < threshold);
        return static_cast<int>(value % modulus);
    }
};

struct Graph {
    int n;
    std::array<std::vector<int>, types> p, inverse;
    explicit Graph(int size, Random& random) : n(size) {
        for (int a = 0; a < types; ++a) {
            p[a].resize(n);
            inverse[a].resize(n);
            std::iota(p[a].begin(), p[a].end(), 0);
            for (int i = n - 1; i > 0; --i) {
                std::swap(p[a][i], p[a][random.integer(i + 1)]);
            }
            for (int i = 0; i < n; ++i) inverse[a][p[a][i]] = i;
        }
    }
    int neighbor(int a, int u, bool backwards) const {
        return backwards ? inverse[a][u] : p[a][u];
    }
    int failure(int a, int b, int u) const {
        return p[a][p[b][u]] != p[b][p[a][u]];
    }
    int defects() const {
        int answer = 0;
        for (int a = 0; a < types; ++a)
            for (int b = a + 1; b < types; ++b)
                for (int u = 0; u < n; ++u) answer += failure(a, b, u);
        return answer;
    }
    int affected_score(int a, int u, int v) const {
        int answer = 0;
        for (int b = 0; b < types; ++b) {
            if (a == b) continue;
            const std::array<int, 4> sites = {u, v, inverse[b][u], inverse[b][v]};
            for (int i = 0; i < 4; ++i) {
                bool duplicate = false;
                for (int j = 0; j < i; ++j) duplicate |= sites[i] == sites[j];
                if (!duplicate) answer += failure(a, b, sites[i]);
            }
        }
        return answer;
    }
    void swap_links(int a, int u, int v) {
        std::swap(p[a][u], p[a][v]);
        inverse[a][p[a][u]] = u;
        inverse[a][p[a][v]] = v;
    }
    std::vector<int> root_distances() const {
        std::vector<int> distance(n, -1), queue{0};
        distance[0] = 0;
        for (std::size_t k = 0; k < queue.size(); ++k) {
            int u = queue[k];
            for (int a = 0; a < types; ++a) {
                for (bool backwards : {false, true}) {
                    int v = neighbor(a, u, backwards);
                    if (distance[v] == -1) {
                        distance[v] = distance[u] + 1;
                        queue.push_back(v);
                    }
                }
            }
        }
        return distance;
    }
};

struct Instruction {
    bool graph_move;
    int a, b, u;
    bool backwards;
    std::array<int, max_change> slots{};
    int source_slot, destination_slot;
};

Instruction instruction(int n, int slots, Random& random) {
    Instruction op{};
    op.graph_move = random.integer(2) == 0;
    op.a = random.integer(types);
    op.b = (op.a + 1 + random.integer(types - 1)) % types;
    op.u = random.integer(n);
    op.backwards = random.integer(2) == 1;
    if (op.graph_move) {
        for (int i = 0; i < max_change; ++i) {
            int chosen;
            bool duplicate;
            do {
                chosen = random.integer(slots);
                duplicate = false;
                for (int j = 0; j < i; ++j) duplicate |= chosen == op.slots[j];
            } while (duplicate);
            op.slots[i] = chosen;
        }
    } else {
        op.source_slot = random.integer(slots);
        op.destination_slot = random.integer(slots);
    }
    return op;
}

class Universe {
public:
    Graph graph;
    int slots;
    std::vector<unsigned char> reservoir;
    int defects;
    long long accepted_switches = 0, rejected_heat_budget = 0, heat_transfers = 0;

    Universe(int size, int capacity, std::uint64_t graph_seed, Random& random)
        // The initial wiring draw is identical across bath sizes.
        : graph(initial_graph(size, graph_seed)), slots(capacity),
          reservoir(size * capacity, 0), defects(graph.defects()) {
        int initial_heat = types * size - defects;
        while (initial_heat > 0) {
            int i = random.integer(static_cast<int>(reservoir.size()));
            if (!reservoir[i]) {
                reservoir[i] = 1;
                --initial_heat;
            }
        }
    }
    static Graph initial_graph(int n, std::uint64_t seed) {
        Random random(seed);
        return Graph(n, random);
    }
    void apply(const Instruction& op) {
        if (op.graph_move) {
            const int v = graph.neighbor(op.b, op.u, op.backwards);
            if (v == op.u) return;
            const int before = graph.affected_score(op.a, op.u, v);
            graph.swap_links(op.a, op.u, v);
            const int delta = graph.affected_score(op.a, op.u, v) - before;
            const int count = std::abs(delta);
            if (count > max_change) throw std::runtime_error("local energy bound");
            const int needed = delta > 0 ? 1 : 0;
            for (int j = 0; j < count; ++j) {
                if (reservoir[op.u * slots + op.slots[j]] != needed) {
                    graph.swap_links(op.a, op.u, v);
                    ++rejected_heat_budget;
                    return;
                }
            }
            for (int j = 0; j < count; ++j) {
                reservoir[op.u * slots + op.slots[j]] ^= 1;
            }
            defects += delta;
            ++accepted_switches;
        } else {
            const int v = graph.neighbor(op.a, op.u, op.backwards);
            auto& left = reservoir[op.u * slots + op.source_slot];
            auto& right = reservoir[v * slots + op.destination_slot];
            if (left != right) {
                std::swap(left, right);
                ++heat_transfers;
            }
        }
    }
    void verify() const {
        int heat = std::accumulate(reservoir.begin(), reservoir.end(), 0);
        if (defects != graph.defects() || defects + heat != types * graph.n)
            throw std::runtime_error("energy or defect tally failed");
        for (int a = 0; a < types; ++a)
            for (int u = 0; u < graph.n; ++u)
                if (graph.inverse[a][graph.p[a][u]] != u)
                    throw std::runtime_error("capacity failed");
    }
};

int cubic_volume(int r) {
    return (4 * r * r * r + 6 * r * r + 8 * r + 3) / 3;
}

int component(const std::vector<int>& distances) {
    return static_cast<int>(std::count_if(distances.begin(), distances.end(), [](int d) { return d >= 0; }));
}

int cubic_radius(const std::vector<int>& distances) {
    int largest = 0;
    for (int r = 1; cubic_volume(r) <= static_cast<int>(distances.size()); ++r) {
        int volume = static_cast<int>(std::count_if(
            distances.begin(), distances.end(), [r](int d) { return d >= 0 && d <= r; }
        ));
        if (volume != cubic_volume(r)) break;
        largest = r;
    }
    return largest;
}

void self_test() {
    int checked = 0;
    for (int n : {5, 23}) {
        Random random(7182 + n);
        Universe universe(n, 8, 163 + n, random);
        const int initial_component = component(universe.graph.root_distances());
        for (int i = 0; i < 2000; ++i) {
            const auto op = instruction(n, universe.slots, random);
            Universe before = universe;
            universe.apply(op);
            universe.verify();
            if (component(universe.graph.root_distances()) != initial_component)
                throw std::runtime_error("component changed");
            Universe after = universe;
            universe.apply(op);
            if (universe.graph.p != before.graph.p || universe.graph.inverse != before.graph.inverse
                || universe.reservoir != before.reservoir || universe.defects != before.defects)
                throw std::runtime_error("micro-operation not reversible");
            universe = std::move(after);
            ++checked;
        }
    }
    std::cout << checked << " reversible operations verified\n";
}

struct LinkStep {
    int a, b;
    bool backwards;
};

int trial_switch(Graph& graph, int u, const LinkStep& step) {
    int v = graph.neighbor(step.b, u, step.backwards);
    if (u == v) return 0;
    int before = graph.affected_score(step.a, u, v);
    graph.swap_links(step.a, u, v);
    return graph.affected_score(step.a, u, v) - before;
}

void diagnose() {
    std::vector<LinkStep> steps;
    for (int a = 0; a < types; ++a)
        for (int b = 0; b < types; ++b)
            if (a != b)
                for (bool backwards : {false, true}) steps.push_back({a,b,backwards});
    std::cout << "n,trial,defects,downhill_single,downhill_pair,uphill_first_downhill_pair,best_pair_delta\n";
    for (int n : {23, 47, 97}) {
        Random random(0x91528c13ULL + 1000000ULL * n + 256000);
        Universe universe(n, 256, 20261210ULL + 1000 * n, random);
        for (long long t = 0; t < 20000LL * n; ++t)
            universe.apply(instruction(n, 256, random));
        universe.verify();
        Graph& graph = universe.graph;
        int downhill_single = 0, downhill_pair = 0, uphill_first = 0, best_pair = 0;
        for (int u = 0; u < n; ++u) {
            for (const auto& first : steps) {
                int delta1 = trial_switch(graph, u, first);
                downhill_single += delta1 < 0;
                for (const auto& second : steps) {
                    const int delta = delta1 + trial_switch(graph, u, second);
                    downhill_pair += delta < 0;
                    uphill_first += delta1 > 0 && delta < 0;
                    best_pair = std::min(best_pair, delta);
                    trial_switch(graph, u, second);
                }
                trial_switch(graph, u, first);
            }
        }
        universe.verify();
        std::cout << n << ",0," << universe.defects << ',' << downhill_single << ','
                  << downhill_pair << ',' << uphill_first << ',' << best_pair << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        self_test();
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--diagnose") {
        diagnose();
        return 0;
    }
    std::cout << "n,slots,trial,sweep,defects,heat,root_component,cubic_radius,initial_defects,"
                 "initial_component,first_zero_tick,late_zero,late_total,uninterrupted_zero,"
                 "accepted_switches,rejected_heat_budget,heat_transfers\n";
    for (int n : {5, 11, 23, 47, 97}) {
        for (int slots : {8, 256}) {
            for (int trial = 0; trial < 32; ++trial) {
                const std::uint64_t seed = 20261210ULL + 1000 * n + trial;
                Random random(0x91528c13ULL + 1000000ULL * n + 1000ULL * slots + trial);
                Universe universe(n, slots, seed, random);
                const int initial_defects = universe.defects;
                const int initial_component = component(universe.graph.root_distances());
                long long previous_tick = 0, first_zero = universe.defects == 0 ? 0 : -1;
                long long late_zero = 0, late_total = 0;
                bool uninterrupted_zero = false;
                for (int sweep : {0, 10, 100, 1000, 10000}) {
                    const long long end_tick = 2LL * n * sweep;
                    for (long long tick = previous_tick + 1; tick <= end_tick; ++tick) {
                        universe.apply(instruction(n, slots, random));
                        if (universe.defects == 0 && first_zero < 0) first_zero = tick;
                        if (tick > 2LL * n * 1000) {
                            ++late_total;
                            late_zero += universe.defects == 0;
                            uninterrupted_zero &= universe.defects == 0;
                        }
                    }
                    if (sweep == 1000) uninterrupted_zero = universe.defects == 0;
                    previous_tick = end_tick;
                    universe.verify();
                    auto distances = universe.graph.root_distances();
                    std::cout << n << ',' << slots << ',' << trial << ',' << sweep << ','
                              << universe.defects << ',' << types * n - universe.defects << ','
                              << component(distances) << ','
                              << (universe.defects == 0 ? cubic_radius(distances) : -1) << ','
                              << initial_defects << ',' << initial_component << ',' << first_zero << ','
                              << late_zero << ',' << late_total << ',' << uninterrupted_zero << ','
                              << universe.accepted_switches << ',' << universe.rejected_heat_budget << ','
                              << universe.heat_transfers << '\n';
                }
            }
            std::cout.flush();
        }
    }
}
