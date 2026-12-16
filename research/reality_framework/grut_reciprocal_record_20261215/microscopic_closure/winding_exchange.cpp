// Run the same periodic Villain target with a single-cut winding bridge.
#define GRUT_FLUX_EXCHANGE_LIBRARY
#include "../live_closure/flux_exchange.cpp"

namespace {

void rebuild(Field& field, const Mesh& mesh, const Tables& table) {
    for (int x = 0; x < mesh.volume; ++x) {
        for (int p = 0; p < 6; ++p) {
            field.plaquettes[6 * x + p] = mesh.curl(field.links, x, p);
        }
    }
    field.check(mesh, table);
}

void single_cut(Mesh& mesh) {
    mesh.softened_plaquettes.clear();
    std::fill(mesh.seam.begin(), mesh.seam.end(), 0);
    for (int x = 0; x < mesh.volume; ++x) {
        if (mesh.coord[x][0] != 0) {
            continue;
        }
        for (int p = 0; p < 3; ++p) {
            mesh.softened_plaquettes.push_back(6 * x + p);
            mesh.seam[6 * x + p] = 1;
        }
    }
}

void seed_winding(Field& field, const Mesh& mesh, const Tables& table, int j) {
    const int nx = mesh.side;
    const int ny = j == 3 ? mesh.time : mesh.side;
    // The 2-torus has a sum of exactly one full flux unit in the principal angles.
    std::vector<int> target(nx * ny), ax(nx * ny), ay(nx * ny);
    for (int k = 0; k < order; ++k) {
        ++target[k * nx * ny / order];
    }
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx - 1; ++x) {
            ay[y * nx + x + 1] = ay[y * nx + x] + target[y * nx + x];
        }
        if (y + 1 < ny) {
            int row_sum = 0;
            for (int x = 0; x < nx; ++x) {
                row_sum += target[y * nx + x];
            }
            ax[(y + 1) * nx + nx - 1] = ax[y * nx + nx - 1] - row_sum;
        }
    }
    for (int x = 0; x < mesh.volume; ++x) {
        const int tile = mesh.coord[x][0] + nx * mesh.coord[x][j];
        field.links[4 * x] = wrap(ax[tile]);
        field.links[4 * x + j] = wrap(ay[tile]);
    }
    rebuild(field, mesh, table);
}

std::array<double, 6> mean_windings(const Field& field, const Mesh& mesh) {
    std::array<double, 6> sum{};
    for (int x = 0; x < mesh.volume; ++x) {
        for (int p = 0; p < 6; ++p) {
            sum[p] += wrap(field.plaquettes[6 * x + p] + order / 2) - order / 2;
        }
    }
    for (int p = 0; p < 6; ++p) {
        const int area = mesh.side * (pairs[p][1] == 3 ? mesh.time : mesh.side);
        sum[p] *= static_cast<double>(area) / (order * mesh.volume);
    }
    return sum;
}

bool near_zero(const std::array<double, 6>& winding) {
    return std::all_of(winding.begin(), winding.end(), [](double w) { return std::abs(w) < .1; });
}

void lift_record(const Field& field, const Mesh& mesh, const Tables& table, double beta,
                 std::ostream& out) {
    auto lift = [&](int x, int p) {
        return wrap(field.plaquettes[6*x+p] + order/2) - order/2;
    };
    int monopoles = 0;
    double log_branch_probability = 0.;
    for (int x = 0; x < mesh.volume; ++x) {
        for (int p = 0; p < 6; ++p) {
            const double angle = 2*pi*lift(x, p)/order;
            log_branch_probability += -.5*beta*angle*angle - table.log_weight[field.plaquettes[6*x+p]];
        }
        for (const auto& face : {std::array<int, 6>{0, 1, 2, 0, 1, 3}, {0, 1, 3, 0, 2, 4},
                                 {0, 2, 3, 1, 2, 5}, {1, 2, 3, 3, 4, 5}}) {
            const auto [a, b, c, ab, ac, bc] = face;
            const int charge = (lift(mesh.forward[x][a], bc)-lift(x, bc))
                             - (lift(mesh.forward[x][b], ac)-lift(x, ac))
                             + (lift(mesh.forward[x][c], ab)-lift(x, ab));
            assert(charge % order == 0);
            monopoles += std::abs(charge / order);
        }
    }
    out << "D " << monopoles << ' ' << std::exp(std::min(0., log_branch_probability)) << '\n';
}

struct LineBias {
    std::vector<int> phase;
    double score = 0.;

    void reset(const Field& field, const Mesh& mesh, const Tables& table) {
        phase.assign(mesh.volume / mesh.side, 0);
        for (int x = 0; x < mesh.volume; ++x) {
            phase[x / mesh.side] = wrap(phase[x / mesh.side] + field.links[4*x]);
        }
        score = 0.;
        for (int p : phase) {
            score += table.cosine[p];
        }
    }

    void rotate_center(Field& field, const Mesh& mesh, const Tables& table, double source, Random& rng) {
        double sine = 0.;
        for (int p : phase) {
            sine += table.sine[p];
        }
        std::array<double, order> weights;
        for (int i = 0; i < order; ++i) {
            weights[i] = source * (score*table.cosine[i] - sine*table.sine[i]);
        }
        const double biggest = *std::max_element(weights.begin(), weights.end());
        double total = 0.;
        for (double& weight : weights) {
            weight = std::exp(weight - biggest);
            total += weight;
        }
        double sample = rng.uniform()*total;
        int j = 0;
        for (; j < order-1 && sample >= weights[j]; ++j) {
            sample -= weights[j];
        }
        for (int x = 0; x < mesh.volume; x += mesh.side) {
            field.links[4*x] = wrap(field.links[4*x] + j);
        }
        reset(field, mesh, table);
    }
};

bool helical_move(Field& field, const Mesh& mesh, const Tables& table, double lambda, Random& rng,
                  LineBias* lines = nullptr, double source = 0.) {
    const int j = 1 + rng.next() % 3;
    const int extent = j == 3 ? mesh.time : mesh.side;
    const int offset = rng.next() % extent;
    const int sign = rng.next() & 1 ? 1 : -1;
    const auto increment = [&](int x) { return sign * (order * x + offset) / extent; };
    double delta = 0., line_delta = 0.;
    for (int tile : mesh.softened_plaquettes) {
        if (tile % 6 != j-1) {
            continue;
        }
        const int x = mesh.coord[tile/6][j];
        const int jump = increment(x) - increment((x + 1) % extent);
        const int state = field.plaquettes[tile];
        delta += table.log_weight[wrap(state + jump)] - table.log_weight[state];
        if (lines != nullptr) {
            const int i = tile / (6 * mesh.side);
            const int present = lines->phase[i];
            line_delta += table.cosine[wrap(present + increment(x))] - table.cosine[present];
        }
    }
    const double change = lambda * delta + source * line_delta;
    if (change < 0. && rng.uniform() >= std::exp(change)) {
        return false;
    }
    for (int tile : mesh.softened_plaquettes) {
        if (tile % 6 != j-1) {
            continue;
        }
        const int x = mesh.coord[tile/6][j];
        const int jump = increment(x) - increment((x + 1) % extent);
        const int state = field.plaquettes[tile];
        field.links[4 * (tile/6)] = wrap(field.links[4 * (tile/6)] + increment(x));
        field.plaquettes[tile] = wrap(state + jump);
        if (lines != nullptr) {
            const int i = tile / (6 * mesh.side);
            lines->phase[i] = wrap(lines->phase[i] + increment(x));
        }
    }
    field.seam_weight += delta;
    if (lines != nullptr) {
        lines->score += line_delta;
    }
    return true;
}

void rotate_spatial(Field& field, const Mesh& mesh, const Tables& table, Random& rng) {
    // A cyclic spatial permutation is an exact target symmetry.
    const int step = 1 + (rng.next() & 1);
    auto changed = field.links;
    for (int x = 0; x < mesh.volume; ++x) {
        std::array<int, 3> shifted;
        for (int i = 0; i < 3; ++i) {
            shifted[(i + step) % 3] = mesh.coord[x][i];
        }
        const int node = shifted[0] + mesh.side * (shifted[1] + mesh.side * shifted[2])
                         + mesh.coord[x][3] * mesh.spatial;
        for (int i = 0; i < 3; ++i) {
            changed[4 * node + (i + step) % 3] = field.links[4 * x + i];
        }
        changed[4 * node + 3] = field.links[4 * x + 3];
    }
    field.links = std::move(changed);
    rebuild(field, mesh, table);
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 10 || argc > 12) {
        std::cerr << "Usage: winding_exchange L T beta replicas burn samples stride start output [line_bias [audit_lift]]\n";
        return 2;
    }
    const int length = std::stoi(argv[1]), time = std::stoi(argv[2]);
    const double beta = std::stod(argv[3]);
    const int replicas = std::stoi(argv[4]), burn = std::stoi(argv[5]), samples = std::stoi(argv[6]);
    const int stride = std::stoi(argv[7]), start = std::stoi(argv[8]);
    const bool biased = argc >= 11 && std::stoi(argv[10]) != 0;
    const bool audit_lift = argc >= 12 && std::stoi(argv[11]) != 0;
    assert(replicas >= 2 && start >= 0 && start <= 3);
    Mesh mesh(length, time, false);
    single_cut(mesh);
    Tables table(beta);
    Random rng(180619 + 617 * length + 197 * time + 421 * start);
    std::vector<Field> fields;
    std::vector<double> lambda(replicas), source(replicas);
    std::vector<LineBias> lines(replicas);
    for (int i = 0; i < replicas; ++i) {
        lambda[i] = std::pow(static_cast<double>(i) / (replicas-1), 1.55);
        if (biased && i > 0 && i < replicas - 1) {
            source[i] = 1.3 * std::sin(pi*lambda[i]) * std::exp(-std::pow((lambda[i]-.16)/.25, 2));
        }
        fields.emplace_back(mesh, table, i, start == 1, rng);
        if (start > 1) {
            seed_winding(fields.back(), mesh, table, start == 2 ? 1 : 3);
            const auto w = mean_windings(fields.back(), mesh);
            assert(std::abs(w[start == 2 ? 0 : 2] - 1.) < 1e-14);
        }
        fields.back().check_gauge(mesh, rng);
        if (biased) {
            lines[i].reset(fields.back(), mesh, table);
        }
    }
    std::ofstream out(argv[9]);
    if (!out) {
        return 3;
    }
    out << std::setprecision(17) << 'I';
    for (double w : mean_windings(fields.back(), mesh)) {
        out << ' ' << w;
    }
    out << '\n';
    std::vector<int> tries(replicas - 1), accepts(replicas - 1), helical_trials(replicas),
        helical_accepts(replicas), visits(replicas), roundtrips(replicas);
    int time_of_first_neutral = -1, neutral_entries = 0, departures = 0, nonzero_samples = 0;
    bool last_neutral = near_zero(mean_windings(fields.back(), mesh));
    for (int t = 0; t < burn + samples*stride; ++t) {
        for (int i = 0; i < replicas; ++i) {
            auto* pending = biased ? &lines[i] : nullptr;
            fields[i].sweep(mesh, table, lambda[i], rng, biased ? &pending->phase : nullptr,
                            biased ? &pending->score : nullptr, source[i]);
            if ((t & 3) == 0) {
                ++helical_trials[i];
                if (helical_move(fields[i], mesh, table, lambda[i], rng, pending, source[i])) {
                    ++helical_accepts[i];
                }
            }
            if (biased && (t & 63) == 0) {
                pending->rotate_center(fields[i], mesh, table, source[i], rng);
            }
        }
        for (int i = t % 2; i + 1 < replicas; i += 2) {
            double change = (lambda[i+1]-lambda[i]) * (fields[i].seam_weight-fields[i+1].seam_weight);
            if (biased) {
                change += (source[i+1]-source[i]) * (lines[i].score-lines[i+1].score);
            }
            ++tries[i];
            if (change >= 0. || rng.uniform() < std::exp(change)) {
                std::swap(fields[i], fields[i+1]);
                if (biased) {
                    std::swap(lines[i], lines[i+1]);
                }
                ++accepts[i];
            }
        }
        if ((t & 31) == 0) {
            rotate_spatial(fields.back(), mesh, table, rng);
            if (biased) {
                lines.back().reset(fields.back(), mesh, table);
            }
        }
        const int low = fields.front().label, high = fields.back().label;
        if (visits[low] == 2) {
            ++roundtrips[low];
        }
        visits[low] = 1;
        if (visits[high] == 1) {
            visits[high] = 2;
        }
        if ((t & 7) == 0) {
            const bool now = near_zero(mean_windings(fields.back(), mesh));
            if (now && time_of_first_neutral < 0) {
                time_of_first_neutral = t;
            }
            if (t >= burn) {
                neutral_entries += now && !last_neutral;
                departures += !now && last_neutral;
            }
            last_neutral = now;
        }
        if ((t + 1) % 2000 == 0) {
            for (Field& field : fields) {
                field.check(mesh, table);
            }
            if (biased) {
                for (int i = 0; i < replicas; ++i) {
                    LineBias direct;
                    direct.reset(fields[i], mesh, table);
                    assert(direct.phase == lines[i].phase && std::abs(direct.score-lines[i].score) < 1e-7);
                    lines[i] = std::move(direct);
                }
            }
            std::cout << length << ' ' << start << ' ' << t + 1 << '\n' << std::flush;
            out.flush();
        }
        if (t >= burn && (t - burn) % stride == 0) {
            nonzero_samples += !near_zero(mean_windings(fields.back(), mesh));
            out << 'M';
            fields.back().measure(mesh, table, out);
            out << '\n';
            if (audit_lift) {
                lift_record(fields.back(), mesh, table, beta, out);
            }
        }
    }
    out << 'A';
    for (int i = 0; i + 1 < replicas; ++i) {
        out << ' ' << accepts[i] << ' ' << tries[i];
    }
    out << "\nR";
    for (int trips : roundtrips) {
        out << ' ' << trips;
    }
    out << "\nH";
    for (int i = 0; i < replicas; ++i) {
        out << ' ' << helical_accepts[i] << ' ' << helical_trials[i];
    }
    out << "\nT " << time_of_first_neutral << ' ' << departures << ' ' << neutral_entries
        << ' ' << nonzero_samples << '\n';
}
