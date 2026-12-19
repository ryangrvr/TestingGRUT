#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

constexpr int gates[] = {1000, 2048, 4096, 8192, 16384, 32768, 65536, 100000};
constexpr double horizons[] = {1e7, 1e8, 1e9, 1e10};

struct Draws {
    std::mt19937_64 generator;
    explicit Draws(std::uint64_t seed) : generator(seed) {}
    double uniform() {
        return static_cast<double>(generator() >> 11) * 0x1.0p-53;
    }
    double coordinate(bool circle) {
        while (true) {
            const double x = 2 * uniform() - 1;
            const double y = 2 * uniform() - 1;
            const double r = x*x + y*y;
            if (r > 0 && r <= 1) return circle ? x/std::sqrt(r) : x;
        }
    }
    double axial(int dimension, double beta) {
        if (dimension == 3) return 2 * uniform() - 1;
        while (true) {
            const double u = coordinate(dimension == 2);
            const double weight = dimension == 2 ? (1+beta*u)/(1+beta) : (1-beta)/(1+beta*u);
            if (uniform() < weight) return u;
        }
    }
    double transverse(int dimension) {
        if (dimension == 2) return uniform() < .5 ? -1 : 1;
        if (dimension == 3) return coordinate(true);
        return 2 * uniform() - 1;
    }
};

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const int d = std::atoi(argv[1]);
    const int pairs = std::atoi(argv[2]);
    const int stages = std::atoi(argv[3]);
    if (d < 2 || d > 4 || pairs < 1 || stages <= 100000) return 2;
    std::vector<double> r(stages), s(stages), c(stages), price(stages);
    double tau = 1.;
    for (int n = 0; n < stages; ++n) {
        r[n] = .5 * std::log1p(2/tau);
        tau += 2 / (1 + std::sqrt(1 + 2/tau));
        s[n] = 1/tau;
        c[n] = std::hypot(1., s[n]);
        price[n] = std::log((n+2.)*(n+3.)/.01);
    }
    Draws draw(7851934 + d);
    std::cout << std::setprecision(17);
    for (int j = 0; j < pairs; ++j) {
        double gamma = 1., total = 0., accrued = 0.;
        double start[8] = {}, before[4] = {};
        int scheduled = 0, clocked = 0;
        for (int n = 0; n < stages; ++n) {
            if (scheduled < 8 && n == gates[scheduled]) start[scheduled++] = accrued;
            const double spread = std::sqrt((gamma-1)*(gamma+1));
            const double beta = std::min(spread/gamma, std::nextafter(1., 0.));
            const double lo = .5/(gamma*gamma*(1+beta));
            const double ticks = std::ceil(price[n]/(-std::log1p(-lo*lo)));
            total += ticks;
            while (clocked < 4 && total > horizons[clocked]) before[clocked++] = accrued;
            if (n >= gates[0]) accrued += r[n]*(gamma-1)/(gamma+1)/ticks;
            const double first = draw.axial(d, beta);
            const double second = draw.axial(d, beta);
            const double t = std::sqrt((1-first*first)*(1-second*second))*draw.transverse(d);
            const double next = gamma*c[n]*c[n] + c[n]*s[n]*spread*(first+second)
                + s[n]*s[n]*(gamma*first*second-t);
            gamma = std::max(1., next);
        }
        while (clocked < 4) before[clocked++] = accrued;
        std::cout << gamma;
        for (double value : start) std::cout << ' ' << value;
        for (double value : before) std::cout << ' ' << value;
        std::cout << ' ' << accrued << '\n';
    }
}
