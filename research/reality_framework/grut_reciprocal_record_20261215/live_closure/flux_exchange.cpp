// Replica exchange for a periodic Z16 Villain gauge field.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <utility>
#include <vector>

namespace {

constexpr int order = 16;
constexpr double pi = 3.1415926535897932384626433832795;
constexpr std::array<std::array<int, 2>, 6> pairs =
    {{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};

int wrap(int value) {
    return static_cast<unsigned int>(value) & (order - 1);
}

class Random {
public:
    explicit Random(std::uint64_t seed) : state(seed) {}

    std::uint64_t next() {
        std::uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    double uniform() {
        return (next() >> 11) * 0x1.0p-53;
    }

private:
    std::uint64_t state;
};

struct Tables {
    std::array<double, order> log_weight{}, first{}, second{}, sine{}, cosine{};

    explicit Tables(double beta) {
        for (int i = 0; i < order; ++i) {
            const double theta = 2. * pi * (wrap(i + order / 2) - order / 2) / order;
            double total = 0., mean = 0., square = 0.;
            for (int m = -4; m <= 4; ++m) {
                const double angle = theta + 2. * pi * m;
                const double value = std::exp(-beta * angle * angle / 2.);
                total += value;
                mean += value * angle;
                square += value * angle * angle;
            }
            log_weight[i] = std::log(total);
            first[i] = -beta * mean / total;
            second[i] = -beta + beta * beta * (square / total - std::pow(mean / total, 2));
            sine[i] = std::sin(theta);
            cosine[i] = std::cos(theta);
        }
    }
};

struct Mesh {
    int side, time, volume, spatial;
    std::vector<std::array<int, 4>> coord, forward, backward;
    std::vector<std::array<int, 6>> incident;
    std::vector<unsigned char> seam;
    std::vector<int> softened_plaquettes;
    std::vector<std::complex<double>> phase;
    std::vector<std::array<int, 3>> distances;

    Mesh(int length, int temporal, bool open_replica)
        : side(length), time(temporal), volume(length * length * length * time),
          spatial(volume / time), coord(volume), forward(volume), backward(volume),
          incident(4 * volume), seam(6 * volume), phase(side) {
        const std::array<int, 4> stride = {1, side, side * side, spatial};
        const std::array<int, 4> extent = {side, side, side, time};
        for (int x = 0; x < volume; ++x) {
            for (int i = 0; i < 4; ++i) {
                coord[x][i] = (x / stride[i]) % extent[i];
                forward[x][i] = x + stride[i] * (coord[x][i] == extent[i] - 1 ? 1 - extent[i] : 1);
                backward[x][i] = x + stride[i] * (coord[x][i] == 0 ? extent[i] - 1 : -1);
            }
            std::array<int, 4> used{};
            for (int p = 0; p < 6; ++p) {
                const auto [a, b] = pairs[p];
                const int tile = 6 * x + p;
                seam[tile] = open_replica
                    ? (coord[x][a] == 0 || coord[x][b] == 0)
                    : (coord[x][a] == 0 && coord[x][b] == 0);
                if (seam[tile]) {
                    softened_plaquettes.push_back(tile);
                }
                // A positive encoded index has sign + and a negative one has sign -.
                incident[4 * x + a][used[a]++] = tile + 1;
                incident[4 * x + a][used[a]++] = -(6 * backward[x][b] + p + 1);
                incident[4 * x + b][used[b]++] = -(tile + 1);
                incident[4 * x + b][used[b]++] = 6 * backward[x][a] + p + 1;
            }
            assert(std::all_of(used.begin(), used.end(), [](int n) { return n == 6; }));
        }
        for (int x = 0; x < side; ++x) {
            phase[x] = std::polar(1., -2. * pi * x / side);
        }
        for (int r = 1; r <= side / 2; ++r) {
            distances.push_back({r, 0, 0});
        }
        for (auto r : {std::array<int, 3>{1, 1, 0}, {1, 1, 1}, {2, 1, 0}, {2, 2, 0}}) {
            distances.push_back(r);
        }
    }

    int curl(const std::vector<unsigned char>& links, int x, int p) const {
        const auto [a, b] = pairs[p];
        return wrap(links[4 * x + a] + links[4 * forward[x][a] + b]
                    - links[4 * forward[x][b] + a] - links[4 * x + b]);
    }

    int spatial_shift(int x, const std::array<int, 3>& separation) const {
        const int a = (coord[x][0] + separation[0]) % side;
        const int b = (coord[x][1] + separation[1]) % side;
        const int c = (coord[x][2] + separation[2]) % side;
        return a + side * (b + side * c);
    }
};

struct Field {
    std::vector<unsigned char> links, plaquettes;
    double seam_weight = 0.;
    int label;

    Field(const Mesh& mesh, const Tables& table, int id, bool hot, Random& rng)
        : links(4 * mesh.volume), plaquettes(6 * mesh.volume), label(id) {
        if (hot) {
            for (auto& value : links) {
                value = rng.next() & (order - 1);
            }
        }
        for (int x = 0; x < mesh.volume; ++x) {
            for (int p = 0; p < 6; ++p) {
                plaquettes[6 * x + p] = mesh.curl(links, x, p);
            }
        }
        check(mesh, table);
    }

    void check(const Mesh& mesh, const Tables& table) {
        for (int x = 0; x < mesh.volume; ++x) {
            for (int p = 0; p < 6; ++p) {
                assert(mesh.curl(links, x, p) == plaquettes[6 * x + p]);
            }
        }
        seam_weight = 0.;
        for (int tile : mesh.softened_plaquettes) {
            seam_weight += table.log_weight[plaquettes[tile]];
        }
    }

    void check_gauge(const Mesh& mesh, Random& rng) const {
        std::vector<int> gauge(mesh.volume);
        for (int& angle : gauge) {
            angle = rng.next() & (order - 1);
        }
        auto shifted = links;
        for (int x = 0; x < mesh.volume; ++x) {
            for (int i = 0; i < 4; ++i) {
                shifted[4 * x + i] = wrap(links[4 * x + i] + gauge[x] - gauge[mesh.forward[x][i]]);
            }
        }
        for (int x = 0; x < mesh.volume; ++x) {
            for (int p = 0; p < 6; ++p) {
                assert(mesh.curl(shifted, x, p) == plaquettes[6 * x + p]);
            }
        }
    }

    void sweep(const Mesh& mesh, const Tables& table, double softness, Random& rng,
               std::vector<int>* line_phases = nullptr, double* line_weight = nullptr,
               double line_coupling = 0.) {
        constexpr std::array<int, 8> shifts = {-3, -2, -1, 0, 0, 1, 2, 3};
        for (int link = 0; link < static_cast<int>(links.size()); ++link) {
            const int jump = shifts[rng.next() & 7];
            if (jump == 0) {
                continue;
            }
            double difference = 0., seam_difference = 0.;
            std::array<int, 6> next{};
            for (int j = 0; j < 6; ++j) {
                const int route = mesh.incident[link][j];
                const int tile = std::abs(route) - 1;
                const int prior = plaquettes[tile];
                next[j] = wrap(prior + (route > 0 ? jump : -jump));
                const double delta = table.log_weight[next[j]] - table.log_weight[prior];
                difference += delta;
                seam_difference += mesh.seam[tile] ? delta : 0.;
            }
            difference -= (1. - softness) * seam_difference;
            const bool track = line_phases != nullptr && link % 4 == 0;
            const int line = link / (4 * mesh.side);
            int changed_line = 0;
            double line_difference = 0.;
            if (track) {
                const int before = (*line_phases)[line];
                changed_line = wrap(before + jump);
                line_difference = table.cosine[changed_line] - table.cosine[before];
                difference += line_coupling * line_difference;
            }
            if (difference >= 0. || rng.uniform() < std::exp(difference)) {
                links[link] = wrap(links[link] + jump);
                for (int j = 0; j < 6; ++j) {
                    plaquettes[std::abs(mesh.incident[link][j]) - 1] = next[j];
                }
                seam_weight += seam_difference;
                if (track) {
                    (*line_phases)[line] = changed_line;
                    *line_weight += line_difference;
                }
            }
        }
    }

    void measure(const Mesh& mesh, const Tables& table, std::ostream& out) const {
        const double volume = mesh.volume;
        std::array<double, 6> forces{}, curvatures{}, windings{};
        std::array<std::vector<std::complex<double>>, 3> waves;
        for (auto& series : waves) {
            series.resize(mesh.time);
        }
        std::vector<int> holonomy(mesh.spatial);
        for (int x = 0; x < mesh.volume; ++x) {
            holonomy[x % mesh.spatial] += links[4 * x + 3];
            for (int p = 0; p < 6; ++p) {
                const int value = plaquettes[6 * x + p];
                forces[p] += table.first[value];
                curvatures[p] += table.second[value];
                windings[p] += wrap(value + order / 2) - order / 2;
                if (p == 0 || p == 1 || p == 3) {
                    const int series = p == 3 ? 2 : p;
                    waves[series][mesh.coord[x][3]] += table.sine[value] * mesh.phase[mesh.coord[x][pairs[p][0]]];
                }
            }
        }
        for (int p = 0; p < 6; ++p) {
            out << ' ' << -curvatures[p] / volume << ' ' << forces[p] << ' '
                << forces[p] * forces[p] / volume;
        }
        for (int p = 0; p < 6; ++p) {
            const auto [a, b] = pairs[p];
            const int area = mesh.side * (b == 3 ? mesh.time : mesh.side);
            assert(static_cast<int>(windings[p]) % order == 0);
            out << ' ' << windings[p] * area / (order * volume);
        }
        for (int n = 0; n <= 3; ++n) {
            double correlation = 0.;
            for (const auto& series : waves) {
                for (int t = 0; t < mesh.time; ++t) {
                    correlation += std::real(std::conj(series[t]) * series[(t + n) % mesh.time]);
                }
            }
            out << ' ' << correlation / (3. * volume);
        }
        for (std::array<int, 3> distance : mesh.distances) {
            std::sort(distance.begin(), distance.end());
            double correlation = 0.;
            int permutations = 0;
            do {
                ++permutations;
                for (int x = 0; x < mesh.spatial; ++x) {
                    const int y = mesh.spatial_shift(x, distance);
                    correlation += table.cosine[wrap(holonomy[x] - holonomy[y])];
                }
            } while (std::next_permutation(distance.begin(), distance.end()));
            out << ' ' << correlation / (permutations * mesh.spatial);
        }
    }
};

} // namespace

#ifndef GRUT_FLUX_EXCHANGE_LIBRARY
int main(int argc, char** argv) {
    if (argc != 10 && argc != 11) {
        std::cerr << "Usage: flux_exchange L time beta replicas burn samples stride hot output [open_replica]\n";
        return 2;
    }
    const int length = std::stoi(argv[1]);
    const int temporal = std::stoi(argv[2]);
    const double beta = std::stod(argv[3]);
    const int replicas = std::stoi(argv[4]);
    const int burn = std::stoi(argv[5]);
    const int samples = std::stoi(argv[6]);
    const int stride = std::stoi(argv[7]);
    const int hot = std::stoi(argv[8]);
    const bool open_replica = argc == 11 && std::stoi(argv[10]) != 0;
    Mesh mesh(length, temporal, open_replica);
    Tables table(beta);
    Random rng(75623 + 113 * length + 137 * temporal + 913 * hot + static_cast<int>(100 * beta));
    std::vector<double> softness(replicas);
    std::vector<Field> fields;
    for (int i = 0; i < replicas; ++i) {
        softness[i] = replicas == 1 ? 1. : std::pow(static_cast<double>(i) / (replicas - 1), 1.65);
        fields.emplace_back(mesh, table, i, hot != 0, rng);
        fields.back().check_gauge(mesh, rng);
    }
    std::ofstream out(argv[9]);
    if (!out) {
        return 3;
    }
    out << std::setprecision(17);
    std::vector<int> attempts(replicas - 1), accepted(replicas - 1),
        visits(replicas), roundtrips(replicas);
    for (int t = 0; t < burn + stride * samples; ++t) {
        for (int i = 0; i < replicas; ++i) {
            fields[i].sweep(mesh, table, softness[i], rng);
        }
        for (int i = t % 2; i + 1 < replicas; i += 2) {
            const double delta = (softness[i + 1] - softness[i]) *
                                 (fields[i].seam_weight - fields[i + 1].seam_weight);
            ++attempts[i];
            if (delta >= 0. || rng.uniform() < std::exp(delta)) {
                std::swap(fields[i], fields[i + 1]);
                ++accepted[i];
            }
        }
        if (replicas > 1) {
            const int low = fields.front().label;
            const int high = fields.back().label;
            if (visits[low] == 2) {
                ++roundtrips[low];
            }
            visits[low] = 1;
            if (visits[high] == 1) {
                visits[high] = 2;
            }
        }
        if ((t + 1) % 1000 == 0) {
            for (Field& field : fields) {
                field.check(mesh, table);
            }
            out.flush();
            std::cout << length << ' ' << temporal << ' ' << beta << ' ' << hot
                      << ' ' << t + 1 << '\n' << std::flush;
        }
        if (t >= burn && (t - burn) % stride == 0) {
            out << 'M';
            fields.back().measure(mesh, table, out);
            out << '\n';
        }
    }
    out << 'A';
    for (int i = 0; i + 1 < replicas; ++i) {
        out << ' ' << accepted[i] << ' ' << attempts[i];
    }
    out << "\nR";
    for (int n : roundtrips) {
        out << ' ' << n;
    }
    out << '\n';
}
#endif
