// Preserve the discrete Villain action at each recorded return.
#define GRUT_HARMONIC_LIBRARY
#include "../microscopic_closure/harmonic_heatbath.cpp"

namespace {

struct WindingCycle {
    const Mesh& mesh;
    LiftedField& field;
    std::array<std::vector<double>, 6> residual;
    std::array<double, 6> norm_squared{};
    std::array<int, 6> intervals{};
    std::array<int, 6> accepted{}, attempted{}, changed{};
    std::array<std::array<bool, 2>, 6> seam_audited{};
    double largest_energy_audit_error = 0.;

    WindingCycle(const Mesh& geometry, LiftedField& state) : mesh(geometry), field(state) {
        const double scale = quantum*std::sqrt(field.beta);
        for (int p = 0; p < 6; ++p) {
            const auto [a,b] = pairs[p];
            residual[p].resize(mesh.volume);
            const double harmonic = static_cast<double>(capacity)/field.area(mesh,p);
            for (int x = 0; x < mesh.volume; ++x) {
                const int loc = mesh.coord[x][a]+mesh.side*mesh.coord[x][b];
                const double r = field.shift_faces[p][loc]-harmonic;
                residual[p][x] = r;
                norm_squared[p] += r*r;
            }
            intervals[p] = std::max(2, static_cast<int>(std::ceil(scale*std::sqrt(norm_squared[p]))));
        }
    }

    void set_level(int p, int level) {
        field.auxiliary_plane = level ? p : -1;
        if (!level) {
            return;
        }
        const double fraction = static_cast<double>(level)/intervals[p];
        field.auxiliary_exact_form.resize(mesh.volume);
        for (int x = 0; x < mesh.volume; ++x) {
            field.auxiliary_exact_form[x] = fraction*residual[p][x];
        }
    }

    void advance(int p, int& level, int& orientation, Noise& noise) {
        int next = level+orientation;
        const double strength = field.beta*quantum*quantum;
        double action_difference = 0.;
        int flux_shift = 0;
        if (next < 0 || next > intervals[p]) {
            flux_shift = orientation;
            next = orientation > 0 ? 0 : intervals[p];
            const double area = field.area(mesh,p);
            const double coefficient = 2*pi*pi*field.beta*mesh.volume/(area*area);
            const double shifted = field.winding(mesh,p)+(p == field.temporal_plane ? field.twist : 0.);
            action_difference = coefficient*(1+2*flux_shift*shifted);
            if (!seam_audited[p][orientation > 0]) {
                const double h = capacity/area;
                const double before = static_cast<double>(level)/intervals[p];
                const double after = static_cast<double>(next)/intervals[p];
                double direct = 0.;
                for (int x = 0; x < mesh.volume; ++x) {
                    const double value = field.lifts[6*x+p]+field.offset(mesh,p)+before*residual[p][x];
                    const double delta = flux_shift*(h+residual[p][x])+(after-before)*residual[p][x];
                    direct += delta*(value+.5*delta);
                }
                const double error = std::abs(strength*direct-action_difference);
                largest_energy_audit_error = std::max(largest_energy_audit_error,error);
                assert(error < 2e-9);
                seam_audited[p][orientation > 0] = true;
            }
        } else {
            const double step = static_cast<double>(orientation)/intervals[p];
            double projection = 0.;
            for (int x = 0; x < mesh.volume; ++x) {
                projection += field.lifts[6*x+p]*residual[p][x];
            }
            action_difference = strength*step*(projection+(level+.5*orientation)/intervals[p]*norm_squared[p]);
        }
        ++attempted[p];
        if (action_difference > 0. && noise.uniform() >= std::exp(-action_difference)) {
            orientation = -orientation;
            return;
        }
        ++accepted[p];
        if (flux_shift) {
            field.shift(mesh,p,flux_shift);
        }
        level = next;
        set_level(p,next);
    }

    template<class Sweep>
    void excursion(int p, bool persistent, Noise& noise, Sweep sweep) {
        if (norm_squared[p] == 0.) {
            changed[p] += field.harmonic_heatbath(mesh,p,noise) != 0;
            ++attempted[p];
            ++accepted[p];
            return;
        }
        const double initial = field.winding(mesh,p);
        int level = 0, direction = noise.integer() & 1 ? 1 : -1;
        advance(p,level,direction,noise);
        while (level) {
            sweep();
            if (!persistent) {
                direction = noise.integer() & 1 ? 1 : -1;
            }
            advance(p,level,direction,noise);
        }
        changed[p] += std::abs(field.winding(mesh,p)-initial) > .5;
    }
};

} // namespace

int main(int argc, char** argv) {
    if (argc != 11) {
        std::cerr << "Usage: coarse_winding L burn_sweeps samples stride start twist seed use_cycle sheets output\n";
        return 2;
    }
    const int l = std::stoi(argv[1]), burn = std::stoi(argv[2]), samples = std::stoi(argv[3]);
    const int stride = std::stoi(argv[4]), start = std::stoi(argv[5]);
    const double twist = std::stod(argv[6]);
    const int cycle_mode = std::stoi(argv[8]);
    Mesh mesh(l,2*l,false);
    Noise noise(std::stoull(argv[7]));
    LiftedField field(mesh,1.6,twist,start == 1 ? 1 : 0,noise);
    if (start == 2) {
        field.shift(mesh,field.temporal_plane,twist == 0. ? 2 : -1);
    }
    if (start == 3) {
        field.shift(mesh,0,2);
    }
    field.check(mesh);
    Monopoles currents(mesh,field.lifts);
    ProjectedSheets sheets(argv[9]);
    assert(sheets.links.size() == 18);
    WindingCycle cycle(mesh,field);
    std::ofstream out(argv[10]);
    if (!out) {
        return 3;
    }
    out << std::setprecision(17) << 'I';
    for (int p = 0; p < 6; ++p) out << ' ' << field.winding(mesh,p);
    out << '\n';
    int sweeps = 0, visits = 0, scored = 0;
    int compensated = 0, ribbons = 0, last_sector = 50000;
    int upward = 0, downward = 0, zero = 0, minus_one = 0, other = 0;
    auto sweep = [&]() {
        field.sweep(mesh,noise,&currents);
        for (int i = 0; i < 6; ++i) {
            compensated += field.compensated_move(mesh,noise,currents,sheets);
        }
        if (sweeps%4 == 0) {
            ribbons += field.compensated_ribbon(mesh,noise,currents,sheets);
        }
        ++sweeps;
        if (sweeps%500 == 0) {
            field.check(mesh);
            const Monopoles direct(mesh,field.lifts);
            assert(currents.charge == direct.charge && currents.total == direct.total);
        }
    };
    while (scored < samples) {
        sweep();
        if (cycle_mode) {
            const int plane = twist == 0. ? noise.below(6) : field.temporal_plane;
            cycle.excursion(plane,cycle_mode==2,noise,sweep);
        }
        assert(field.auxiliary_plane == -1);
        if (sweeps < burn || visits++%stride != 0) {
            continue;
        }
        const int sector = static_cast<int>(std::llround(field.winding(mesh,field.temporal_plane)));
        upward += (last_sector == -1 && sector == 0);
        downward += (last_sector == 0 && sector == -1);
        zero += (sector == 0);
        minus_one += (sector == -1);
        other += (sector != 0 && sector != -1);
        last_sector = sector;
        out << 'M';
        field.measure(mesh,out);
        out << "\nD " << currents.total << ' ' << sweeps << '\n';
        ++scored;
    }
    field.check(mesh);
    out << "A\nR\nS " << zero << ' ' << minus_one << ' ' << other << ' ' << upward << ' ' << downward
        << "\nK " << cycle.largest_energy_audit_error << ' ' << sweeps << ' ' << compensated << ' ' << ribbons;
    out << "\nJ";
    for (int p = 0; p < 6; ++p) {
        out << ' ' << cycle.changed[p] << ' ' << cycle.accepted[p] << ' ' << cycle.attempted[p];
    }
    out << '\n';
}
