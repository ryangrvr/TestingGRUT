// Integer Villain lifts with an exact harmonic-sector heat bath.
#define GRUT_FLUX_EXCHANGE_LIBRARY
#include "../live_closure/flux_exchange.cpp"
#include <optional>
#include <stdexcept>

namespace {

// The default capacity is divisible by every oriented area in the registered boxes.
#ifndef GRUT_VILLAIN_CAPACITY
#define GRUT_VILLAIN_CAPACITY 1152
#endif
constexpr int capacity = GRUT_VILLAIN_CAPACITY;
constexpr double quantum = 2*pi/capacity;
constexpr std::array<std::array<int, 6>, 4> cubes =
    {{{0, 1, 2, 0, 1, 3}, {0, 1, 3, 0, 2, 4}, {0, 2, 3, 1, 2, 5}, {1, 2, 3, 3, 4, 5}}};

int canonical(long value) {
    const int remainder = static_cast<int>(value % capacity);
    return remainder < 0 ? remainder + capacity : remainder;
}

class Noise {
public:
    explicit Noise(std::uint64_t seed) : generator(seed) {}
    double uniform() { return generator.uniform(); }
    std::uint64_t integer() { return generator.next(); }
    std::uint64_t below(std::uint64_t bound) {
        const std::uint64_t threshold = (std::uint64_t(0)-bound) % bound;
        std::uint64_t value;
        do {
            value = integer();
        } while (value < threshold);
        return value % bound;
    }
    double normal() {
        if (cached) {
            cached = false;
            return previous;
        }
        const double length = std::sqrt(-2*std::log(1-uniform()));
        const double angle = 2*pi*uniform();
        previous = length * std::sin(angle);
        cached = true;
        return length * std::cos(angle);
    }
private:
    Random generator;
    bool cached = false;
    double previous = 0.;
};

int draw_discrete_normal(double mean, double sigma, Noise& generator) {
    const double scale = 1 / (std::sqrt(2.)*sigma);
    const double envelope = -.125/(sigma*sigma) - std::log(std::sqrt(2*pi)*sigma);
    for (;;) {
        const int proposal = static_cast<int>(std::llround(mean + sigma*generator.normal()));
        const double x = proposal - mean;
        const double probability = .5 * (std::erf((x+.5)*scale) - std::erf((x-.5)*scale));
        assert(probability > 0.);
        const double accept = std::exp(envelope - x*x/(2*sigma*sigma)) / probability;
        if (generator.uniform() <= accept) {
            return proposal;
        }
    }
}

struct Monopoles {
    const Mesh& mesh;
    std::vector<int> charge, slots, labels;
    std::array<std::array<std::array<int, 3>, 2>, 6> affected{};
    int total = 0;

    Monopoles(const Mesh& geometry, const std::vector<int>& f)
        : mesh(geometry), charge(4*mesh.volume), slots(4*mesh.volume, -1) {
        std::array<int, 6> used{};
        for (int q = 0; q < 4; ++q) {
            const auto [a,b,c,ab,ac,bc] = cubes[q];
            affected[ab][used[ab]++] = {q,c,1};
            affected[ac][used[ac]++] = {q,b,-1};
            affected[bc][used[bc]++] = {q,a,1};
        }
        for (int x = 0; x < mesh.volume; ++x) {
            for (int q = 0; q < 4; ++q) {
                const auto [a,b,c,ab,ac,bc] = cubes[q];
                const int value = f[6*mesh.forward[x][a]+bc] - f[6*x+bc]
                                - f[6*mesh.forward[x][b]+ac] + f[6*x+ac]
                                + f[6*mesh.forward[x][c]+ab] - f[6*x+ab];
                assert(value % capacity == 0);
                change(4*x+q, value/capacity);
            }
        }
    }

    void change(int i, int difference) {
        const int before = charge[i];
        const int after = before + difference;
        total += std::abs(after)-std::abs(before);
        charge[i] = after;
        if (before == 0 && after != 0) {
            slots[i] = static_cast<int>(labels.size());
            labels.push_back(i);
        } else if (before != 0 && after == 0) {
            const int slot = slots[i];
            labels[slot] = labels.back();
            slots[labels.back()] = slot;
            labels.pop_back();
            slots[i] = -1;
        }
    }

    std::array<std::array<int, 2>, 4> modifications(int x, int p, int sign) const {
        std::array<std::array<int, 2>, 4> result;
        int i = 0;
        for (const auto& item : affected[p]) {
            const auto [cube, axis, orientation] = item;
            result[i++] = {4*x+cube, -sign*orientation};
            result[i++] = {4*mesh.backward[x][axis]+cube, sign*orientation};
        }
        return result;
    }

    void update(int x, int p, int sign) {
        for (const auto& item : modifications(x,p,sign)) {
            change(item[0], item[1]);
        }
    }

    int pick(Noise& rng) const {
        const int volume = 6*mesh.volume;
        const int choice = rng.below(volume + 384*total);
        if (choice < volume) {
            return choice;
        }
        int charged = (choice-volume)/384;
        for (int i : labels) {
            const int amount = std::abs(charge[i]);
            if (charged < amount) {
                const auto [a,b,c,ab,ac,bc] = cubes[i%4];
                const int x = i/4;
                const std::array<int, 6> faces = {6*x+ab, 6*mesh.forward[x][c]+ab,
                                                 6*x+ac, 6*mesh.forward[x][b]+ac,
                                                 6*x+bc, 6*mesh.forward[x][a]+bc};
                return faces[rng.below(6)];
            }
            charged -= amount;
        }
        throw std::runtime_error("Monopole proposal failed");
    }

    double log_reverse_ratio(int x, int p, int sign) const {
        int local = 0, moved = 0;
        for (const auto& item : modifications(x,p,sign)) {
            local += std::abs(charge[item[0]]);
            moved += std::abs(charge[item[0]]+item[1]);
        }
        const double old_total = 6*mesh.volume + 384*total;
        const double new_total = old_total + 384*(moved-local);
        return std::log((1+64*moved)*old_total / ((1+64*local)*new_total));
    }
};

struct ProjectedSheets {
    std::vector<std::vector<std::array<int, 3>>> links, faces;

    explicit ProjectedSheets(const char* path) {
        std::ifstream file(path);
        int nl, nf;
        while (file >> nl >> nf) {
            links.emplace_back(nl);
            faces.emplace_back(nf);
            for (auto& a : links.back()) {
                file >> a[0] >> a[1] >> a[2];
            }
            for (auto& a : faces.back()) {
                file >> a[0] >> a[1] >> a[2];
            }
            assert(file);
        }
        if (links.size() < 6) {
            throw std::runtime_error("Missing compensated sheets");
        }
    }

    static int ribbon_index(int p, int d) {
        int k = 6 + 2*p;
        for (int axis = 0; axis < d; ++axis) {
            if (axis != pairs[p][0] && axis != pairs[p][1]) {
                ++k;
            }
        }
        return k;
    }
};

int translate(const Mesh& mesh, int source, int displacement) {
    const auto& a = mesh.coord[source];
    const auto& b = mesh.coord[displacement];
    const int x = a[0]+b[0], y = a[1]+b[1], z = a[2]+b[2], t = a[3]+b[3];
    return x-(x>=mesh.side?mesh.side:0) + mesh.side*(y-(y>=mesh.side?mesh.side:0)
           + mesh.side*(z-(z>=mesh.side?mesh.side:0))) + mesh.spatial*(t-(t>=mesh.time?mesh.time:0));
}

struct LiftedField {
    std::vector<int> links, lifts;
    std::array<long, 6> sum{};
    double beta, twist, sigma;
    int temporal_plane = 2;
    std::array<std::vector<std::array<int, 2>>, 6> shift_chart;
    std::array<std::vector<int>, 6> shift_faces;
    int auxiliary_plane = -1;
    std::vector<double> auxiliary_exact_form;

    LiftedField(const Mesh& mesh, double beta_value, double theta, int start, Noise& rng)
        : links(4*mesh.volume), lifts(6*mesh.volume), beta(beta_value), twist(theta),
          sigma(1/(quantum*std::sqrt(6*beta))) {
        if (start == 1) {
            for (int& a : links) {
                a = rng.integer() % capacity;
            }
        }
        for (int x = 0; x < mesh.volume; ++x) {
            for (int p = 0; p < 6; ++p) {
                int v = canonical(curl(mesh, x, p) + capacity/2) - capacity/2;
                lifts[6*x+p] = v;
                sum[p] += v;
            }
        }
        for (int p = 0; p < 6; ++p) {
            const int nx = mesh.side, ny = pairs[p][1] == 3 ? mesh.time : mesh.side;
            auto& correction = shift_chart[p];
            auto& gain = shift_faces[p];
            correction.resize(nx*ny);
            gain.resize(nx*ny);
            int rows = 0;
            for (int y = 0; y < ny; ++y) {
                int prefix = 0;
                for (int x = 0; x < nx; ++x) {
                    const int j = y*nx+x;
                    gain[j] = (j+1)*capacity/(nx*ny) - j*capacity/(nx*ny);
                    correction[j] = {(x == nx-1) ? -rows : 0, prefix};
                    prefix += gain[j];
                }
                rows += prefix;
            }
            assert(rows == capacity);
        }
        if (start == 2) {
            shift(mesh, temporal_plane, 2);
        }
        check(mesh);
    }

    int curl(const Mesh& mesh, int x, int p) const {
        const auto [a, b] = pairs[p];
        return links[4*x+a] + links[4*mesh.forward[x][a]+b]
               - links[4*mesh.forward[x][b]+a] - links[4*x+b];
    }

    int area(const Mesh& mesh, int p) const {
        return mesh.side * (pairs[p][1] == 3 ? mesh.time : mesh.side);
    }

    double offset(const Mesh& mesh, int p) const {
        return p == temporal_plane ? twist * capacity / area(mesh, p) : 0.;
    }

    double auxiliary_offset(int tile) const {
        return tile%6 == auxiliary_plane ? auxiliary_exact_form[tile/6] : 0.;
    }

    void check(const Mesh& mesh) const {
        std::array<long, 6> direct{};
        for (int x = 0; x < mesh.volume; ++x) {
            for (int p = 0; p < 6; ++p) {
                assert(canonical(lifts[6*x+p] - curl(mesh, x, p)) == 0);
                direct[p] += lifts[6*x+p];
            }
        }
        assert(direct == sum);
    }

    void sweep(const Mesh& mesh, Noise& rng, Monopoles* current = nullptr) {
        const double offset_t = offset(mesh, temporal_plane);
        for (int link = 0; link < static_cast<int>(links.size()); ++link) {
            double linear = 0.;
            for (int encoded : mesh.incident[link]) {
                const int tile = std::abs(encoded)-1;
                linear += (encoded > 0 ? 1. : -1.)
                          * (lifts[tile] + (tile%6 == temporal_plane ? offset_t : 0.)
                             + auxiliary_offset(tile));
            }
            const int move = draw_discrete_normal(-linear/6, sigma, rng);
            links[link] = canonical(links[link] + move);
            for (int encoded : mesh.incident[link]) {
                lifts[std::abs(encoded)-1] += encoded > 0 ? move : -move;
            }
            // The oriented sum of the six local changes is zero plane by plane.
        }
        for (int p = 0; p < 6; ++p) {
            const double ext = offset(mesh, p);
            for (int x = 0; x < mesh.volume; ++x) {
                const int tile = 6*x+p;
                const int change = rng.integer() & 1 ? capacity : -capacity;
                const double delta = beta*quantum*quantum * change
                                    * (lifts[tile] + ext + auxiliary_offset(tile) + .5*change);
                if (delta <= 0. || rng.uniform() < std::exp(-delta)) {
                    lifts[tile] += change;
                    sum[p] += change;
                    if (current != nullptr) {
                        current->update(x, p, change/capacity);
                    }
                }
            }
        }
    }

    bool compensated_move(const Mesh& mesh, Noise& rng, Monopoles& currents, const ProjectedSheets& sheets) {
        const int tile = currents.pick(rng), x = tile/6, p = tile%6;
        const int sign = rng.integer() & 1 ? 1 : -1;
        const double ext = offset(mesh, temporal_plane);
        double difference = 0.;
        for (const auto& item : sheets.faces[p]) {
            const auto [node, plane, value] = item;
            const int gain = sign*value;
            const int flat = 6*translate(mesh, x, node)+plane;
            difference += gain * (lifts[flat] + (plane==temporal_plane ? ext : 0.)
                                  + auxiliary_offset(flat) + .5*gain);
        }
        const double change = -beta*quantum*quantum*difference+currents.log_reverse_ratio(x,p,sign);
        if (change < 0. && rng.uniform() >= std::exp(change)) {
            return false;
        }
        for (const auto& item : sheets.faces[p]) {
            const auto [node, plane, value] = item;
            lifts[6*translate(mesh, x, node)+plane] += sign*value;
        }
        for (const auto& item : sheets.links[p]) {
            const auto [node, direction, value] = item;
            const int link = 4*translate(mesh, x, node)+direction;
            links[link] = canonical(links[link]+sign*value);
        }
        sum[p] += sign*capacity;
        currents.update(x,p,sign);
        return true;
    }

    bool compensated_ribbon(const Mesh& mesh, Noise& rng, Monopoles& currents, const ProjectedSheets& sheets) {
        // Choose an axis and two charged-line addresses. The inverse uses the
        // same addresses and opposite orientation. Correct the proposal bias.
        const int axis = rng.below(4);
        const int cube = 3-axis;
        const std::array<int, 4> stride = {1, mesh.side, mesh.side*mesh.side, mesh.spatial};
        const int wrap_length = axis == 3 ? mesh.time : mesh.side;
        std::vector<int> line(mesh.volume);
        for (int label : currents.labels) {
            if (label%4 == cube) {
                const int x = label/4;
                line[x - stride[axis]*mesh.coord[x][axis]] += currents.charge[label];
            }
        }
        auto weight = [](int j) -> std::uint64_t {
            const auto n = static_cast<std::uint64_t>(std::abs(j));
            return 1+n*n*n*n;
        };
        std::vector<int> anchors;
        std::uint64_t total = 0;
        for (int x = 0; x < mesh.volume; ++x) {
            if (mesh.coord[x][axis] == 0) {
                anchors.push_back(x);
                total += weight(line[x]);
            }
        }
        auto address = [&]() {
            auto pick = rng.below(total);
            for (int x : anchors) {
                const auto w = weight(line[x]);
                if (pick < w) {
                    return x;
                }
                pick -= w;
            }
            throw std::runtime_error("Ribbon proposal failed");
        };
        const int begin = address(), end = address();
        if (begin == end) {
            return false;
        }
        const int sign = rng.integer() & 1 ? 1 : -1;
        const double wb = weight(line[begin]), we = weight(line[end]);
        const double new_b = weight(line[begin]+sign*wrap_length), new_e = weight(line[end]-sign*wrap_length);
        const double new_total = total-wb-we+new_b+new_e;
        const double log_ratio = std::log(new_b/wb) + std::log(new_e/we) + 2*std::log(total/new_total);

        std::vector<int> delta_links(links.size()), delta_faces(lifts.size());
        int present = begin;
        for (int direction = 0; direction < 4; ++direction) {
            if (direction == axis) {
                continue;
            }
            const int length = direction == 3 ? mesh.time : mesh.side;
            int distance = (mesh.coord[end][direction] - mesh.coord[present][direction] + length) % length;
            if (distance > length/2) {
                distance -= length;
            }
            const int sign_step = distance < 0 ? -1 : 1;
            int p = 0;
            while (pairs[p][0] == axis || pairs[p][1] == axis ||
                   pairs[p][0] == direction || pairs[p][1] == direction) {
                ++p;
            }
            int orientation = 1;
            if (cubes[cube][1] == direction) {
                orientation = -1;
            }
            const int index = ProjectedSheets::ribbon_index(p, axis);
            for (int step = 0; step < std::abs(distance); ++step) {
                const int next = sign_step > 0 ? mesh.forward[present][direction] : mesh.backward[present][direction];
                const int anchor = sign_step > 0 ? next : present;
                const int factor = sign*sign_step*orientation;
                for (const auto& item : sheets.links[index]) {
                    const auto [node, link_dir, value] = item;
                    delta_links[4*translate(mesh, anchor, node)+link_dir] += factor*value;
                }
                for (const auto& item : sheets.faces[index]) {
                    const auto [node, p_dir, value] = item;
                    delta_faces[6*translate(mesh, anchor, node)+p_dir] += factor*value;
                }
                present = next;
            }
        }
        assert(present == end);

        double difference = 0.;
        const double ext = offset(mesh, temporal_plane);
        for (int tile = 0; tile < static_cast<int>(lifts.size()); ++tile) {
            const int gain = delta_faces[tile];
            difference += gain*(lifts[tile]+(tile%6 == temporal_plane ? ext : 0.)
                                + auxiliary_offset(tile)+.5*gain);
        }
        const double change = -beta*quantum*quantum*difference+log_ratio;
        if (change < 0. && rng.uniform() >= std::exp(change)) {
            return false;
        }
        for (int tile = 0; tile < static_cast<int>(lifts.size()); ++tile) {
            lifts[tile] += delta_faces[tile];
            sum[tile%6] += delta_faces[tile];
        }
        for (int tile = 0; tile < static_cast<int>(links.size()); ++tile) {
            links[tile] = canonical(links[tile]+delta_links[tile]);
        }
        for (int i = 0; i < wrap_length; ++i) {
            currents.change(4*(begin+i*stride[axis])+cube, sign);
            currents.change(4*(end+i*stride[axis])+cube, -sign);
        }
        return true;
    }

    void shift(const Mesh& mesh, int p, int m) {
        if (m == 0) {
            return;
        }
        const auto [a, b] = pairs[p];
        for (int x = 0; x < mesh.volume; ++x) {
            const int loc = mesh.coord[x][a]+mesh.side*mesh.coord[x][b];
            const auto [da, db] = shift_chart[p][loc];
            links[4*x+a] = canonical(links[4*x+a]+m*da);
            links[4*x+b] = canonical(links[4*x+b]+m*db);
            lifts[6*x+p] += m*shift_faces[p][loc];
        }
        sum[p] += static_cast<long>(capacity)*m*(mesh.volume/area(mesh, p));
    }

    double winding(const Mesh& mesh, int p) const {
        return static_cast<double>(sum[p]) * area(mesh, p) / (capacity * mesh.volume);
    }

    int harmonic_heatbath(const Mesh& mesh, int p, Noise& rng) {
        assert(capacity % area(mesh,p) == 0 && auxiliary_plane < 0);
        const double center = -winding(mesh, p) - (p == temporal_plane ? twist : 0.);
        const double area_factor = static_cast<double>(mesh.volume)/std::pow(area(mesh, p), 2);
        const double stiffness = 2*pi*pi*beta*area_factor;
        const int closest = static_cast<int>(std::llround(center));
        constexpr int radius = 8;
        std::array<double, 2*radius+1> weights;
        double total = 0.;
        for (int j = -radius; j <= radius; ++j) {
            const double n = closest + j - center;
            weights[j+radius] = std::exp(-stiffness*(n*n-std::pow(closest-center, 2)));
            total += weights[j+radius];
        }
        // The omitted weight is below 10^-480 for the registered aspect ratios.
        double pick = rng.uniform()*total;
        int i = 0;
        while (i < static_cast<int>(weights.size())-1 && pick >= weights[i]) {
            pick -= weights[i++];
        }
        const int moved = closest + i - radius;
        shift(mesh, p, moved);
        return moved;
    }

    double monopole_density(const Mesh& mesh) const {
        int count = 0;
        for (int x = 0; x < mesh.volume; ++x) {
            for (const auto& face : cubes) {
                const auto [a, b, c, ab, ac, bc] = face;
                const int charge = lifts[6*mesh.forward[x][a]+bc] - lifts[6*x+bc]
                                 - lifts[6*mesh.forward[x][b]+ac] + lifts[6*x+ac]
                                 + lifts[6*mesh.forward[x][c]+ab] - lifts[6*x+ab];
                assert(charge % capacity == 0);
                count += std::abs(charge/capacity);
            }
        }
        return static_cast<double>(count)/(4*mesh.volume);
    }

    void measure(const Mesh& mesh, std::ostream& out) const {
        const double volume = mesh.volume;
        std::array<std::vector<std::complex<double>>, 3> waves;
        for (auto& series : waves) {
            series.resize(mesh.time);
        }
        std::vector<int> holonomy(mesh.spatial);
        for (int x = 0; x < mesh.volume; ++x) {
            holonomy[x%mesh.spatial] += links[4*x+3];
            for (int p : {0, 1, 3}) {
                const int s = p == 3 ? 2 : p;
                waves[s][mesh.coord[x][3]] += std::sin(quantum*lifts[6*x+p]) * mesh.phase[mesh.coord[x][pairs[p][0]]];
            }
        }
        for (int p = 0; p < 6; ++p) {
            const double force = -beta*quantum*(sum[p] + offset(mesh, p)*volume);
            out << ' ' << beta << ' ' << force << ' ' << force*force/volume;
        }
        for (int p = 0; p < 6; ++p) {
            out << ' ' << winding(mesh, p);
        }
        for (int n = 0; n <= 3; ++n) {
            double correlation = 0.;
            for (const auto& series : waves) {
                for (int t = 0; t < mesh.time; ++t) {
                    correlation += std::real(std::conj(series[t])*series[(t+n)%mesh.time]);
                }
            }
            out << ' ' << correlation/(3*volume);
        }
        for (auto distance : mesh.distances) {
            std::sort(distance.begin(), distance.end());
            int permutations = 0;
            double sum = 0.;
            do {
                ++permutations;
                for (int x = 0; x < mesh.spatial; ++x) {
                    sum += std::cos(quantum*(holonomy[x]-holonomy[mesh.spatial_shift(x, distance)]));
                }
            } while (std::next_permutation(distance.begin(), distance.end()));
            out << ' ' << sum/(permutations*mesh.spatial);
        }
    }
};

} // namespace

#ifndef GRUT_HARMONIC_LIBRARY
int main(int argc, char** argv) {
    if (argc < 9 || argc > 12) {
        std::cerr << "Usage: harmonic_heatbath L beta burn samples stride start twist_quanta output [projected_sheets [ribbons [seed_offset]]]\n";
        return 2;
    }
    const int l = std::stoi(argv[1]), burn = std::stoi(argv[3]), samples = std::stoi(argv[4]);
    const int stride = std::stoi(argv[5]), start = std::stoi(argv[6]);
    const double beta = std::stod(argv[2]), twist = std::stod(argv[7]);
    Mesh mesh(l, 2*l, false);
    const int seed_offset = argc == 12 ? std::stoi(argv[11]) : 0;
    Noise noise(221507 + 571*l + 73*start + static_cast<int>(100*twist) + static_cast<int>(100*beta) + seed_offset);
    LiftedField field(mesh, beta, twist, start, noise);
    std::optional<ProjectedSheets> sheets;
    std::optional<Monopoles> currents;
    const bool ribbons = argc >= 11 && std::stoi(argv[10]) != 0;
    if (argc >= 10) {
        sheets.emplace(argv[9]);
        currents.emplace(mesh, field.lifts);
    }
    assert(!ribbons || sheets->links.size() == 18);
    std::ofstream out(argv[8]);
    if (!out) {
        return 3;
    }
    out << std::setprecision(17) << 'I';
    for (int i = 0; i < 6; ++i) {
        out << ' ' << field.winding(mesh, i);
    }
    out << '\n';
    std::array<int, 6> jumps{};
    int positive = 0, negative = 0, changes = 0, last = 10000;
    int compensated = 0, attempts = 0;
    int ribbon_accepted = 0, ribbon_attempts = 0;
    for (int i = 0; i < burn + samples*stride; ++i) {
        field.sweep(mesh, noise, currents ? &*currents : nullptr);
        if (currents) {
            for (int k = 0; k < 6; ++k) {
                compensated += field.compensated_move(mesh, noise, *currents, *sheets);
                ++attempts;
            }
        }
        if (ribbons && i%4 == 0) {
            ribbon_accepted += field.compensated_ribbon(mesh, noise, *currents, *sheets);
            ++ribbon_attempts;
        }
        for (int plane = 0; plane < 6; ++plane) {
            const int m = field.harmonic_heatbath(mesh, plane, noise);
            if (i >= burn) {
                jumps[plane] += m != 0;
            }
        }
        if ((i+1)%500 == 0) {
            field.check(mesh);
            if (currents) {
                Monopoles direct(mesh, field.lifts);
                assert(currents->charge == direct.charge && currents->total == direct.total);
            }
        }
        if (i >= burn && (i-burn)%stride == 0) {
            out << 'M';
            field.measure(mesh, out);
            out << '\n' << "D " << field.monopole_density(mesh) << '\n';
            const int sector = static_cast<int>(std::llround(field.winding(mesh, 2)));
            changes += last != 10000 && last != sector;
            last = sector;
            positive += sector == 0;
            negative += sector == -1;
        }
    }
    out << "A\nR\nJ";
    for (int count : jumps) {
        out << ' ' << count;
    }
    out << "\nS " << positive << ' ' << negative << ' ' << changes << '\n';
    if (currents) {
        out << "P " << compensated << ' ' << attempts << '\n';
    }
    if (ribbons) {
        out << "Q " << ribbon_accepted << ' ' << ribbon_attempts << '\n';
    }
}
#endif
