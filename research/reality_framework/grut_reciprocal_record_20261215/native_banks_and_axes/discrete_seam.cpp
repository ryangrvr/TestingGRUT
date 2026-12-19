#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

constexpr int maturity = 8192;
constexpr double budget = 1e9;

template<int d> using Vec = std::array<double,d>;
template<int d> using Frame = std::array<std::array<double,d+1>,d+1>;

template<int d> std::vector<Vec<d>> corners() {
    std::vector<Vec<d>> directions(1);
    const double component=1./std::sqrt(d);
    for (int axis=0;axis<d;++axis) {
        const std::size_t count=directions.size();
        for (std::size_t j=0;j<count;++j) {
            auto opposite=directions[j];
            directions[j][axis]=-component;
            opposite[axis]=component;
            directions.push_back(opposite);
        }
    }
    return directions;
}

template<int d> std::vector<Vec<d>> alphabet(const std::string &name) {
    if (name=="corners") return corners<d>();
    std::vector<Vec<d>> directions;
    for (int i=0;i<d;++i) for (int sign: {-1,1}) {
        Vec<d> a={};
        a[i]=sign;
        directions.push_back(a);
    }
    if (name=="radius2") {
        for (int i=0;i<d;++i) for (int j=i+1;j<d;++j)
            for (int s: {-1,1}) for (int t: {-1,1}) {
                Vec<d> a={};
                a[i]=s/std::sqrt(2.);
                a[j]=t/std::sqrt(2.);
                directions.push_back(a);
            }
    } else if (name=="moment_mix") {
        const auto diagonal=corners<d>();
        directions.insert(directions.end(),diagonal.begin(),diagonal.end());
    }
    return directions;
}

struct Draws {
    std::mt19937_64 gen;
    explicit Draws(std::uint64_t seed) : gen(seed) {}
    double uniform() { return static_cast<double>(gen()>>11)*0x1.0p-53; }
};

template<int d> Vec<d> to_home(const Frame<d> &t, const std::vector<Vec<d>> &a,
                                const std::vector<double> &mass, std::vector<double> &cumulative,
                                bool inverse, Draws &dr,
                                double beta, double one_minus) {
    const double gamma = t[0][0];
    Vec<d> axis={};
    if (beta>0) {
        for (int i=0;i<d;++i)
            axis[i] = inverse ? t[i+1][0]/(gamma*beta) : -t[0][i+1]/(gamma*beta);
    }
    double total=0;
    for (std::size_t j=0;j<a.size();++j) {
        double gap=0;
        for (int i=0;i<d;++i) {
            const double extent = a[j][i]-axis[i];
            gap += extent*extent;
        }
        const double denominator=one_minus + .5*beta*gap;
        total += mass[j]/(denominator*denominator);
        cumulative[j]=total;
    }
    const double ticket=total*dr.uniform();
    std::size_t j=0;
    while (j+1<a.size() && ticket>=cumulative[j]) ++j;
    Vec<d> home={};
    double norm2=0;
    for (int i=0;i<d;++i) {
        double value = inverse ? -t[0][i+1] : t[i+1][0];
        for (int b=0;b<d;++b)
            value += (inverse ? t[b+1][i+1] : t[i+1][b+1])*a[j][b];
        home[i]=value;
        norm2 += value*value;
    }
    const double k = std::sqrt(norm2);
    for (double &v: home) v/=k;
    return home;
}

template<int d> void step(Frame<d> &a, const Vec<d> &i, const Vec<d> &j, double sh, double cm) {
    // Right boost into j's updated tetrad.
    for (auto &row: a) {
        double dot=0;
        for (int s=0;s<d;++s) dot += row[s+1]*j[s];
        const double scale=sh*row[0]+cm*dot;
        row[0] += cm*row[0]+sh*dot;
        for (int s=0;s<d;++s) row[s+1] += scale*j[s];
    }
    // Left inverse boost into i's updated tetrad.
    for (int column=0;column<=d;++column) {
        double dot=0;
        for (int s=0;s<d;++s) dot += a[s+1][column]*i[s];
        const double scale=-sh*a[0][column]+cm*dot;
        a[0][column] += cm*a[0][column]-sh*dot;
        for (int s=0;s<d;++s) a[s+1][column] += scale*i[s];
    }
}

template<int d> double stabilize(Frame<d> &t) {
    Vec<d> v={};
    double gamma=1;
    for (int i=0;i<d;++i) {
        v[i]=t[i+1][0];
        gamma+=v[i]*v[i];
    }
    gamma=std::sqrt(gamma);
    const double defect=std::abs(t[0][0]/gamma-1.);
    std::array<Vec<d>,d> cols={};
    for (int j=0;j<d;++j) {
        for (int i=0;i<d;++i)
            cols[j][i]=t[i+1][j+1]-v[i]*(t[0][j+1]/(gamma+1));
        for (int k=0;k<j;++k) {
            double pixel=0.;
            for (int i=0;i<d;++i) pixel+=cols[k][i]*cols[j][i];
            for (int i=0;i<d;++i) cols[j][i]-=pixel*cols[k][i];
        }
        double length=0;
        for (double x: cols[j]) length+=x*x;
        for (double &x: cols[j]) x/=std::sqrt(length);
    }
    t[0][0]=gamma;
    for (int j=0;j<d;++j) {
        double weight=0;
        for (int i=0;i<d;++i) weight+=v[i]*cols[j][i];
        t[0][j+1]=weight;
        for (int i=0;i<d;++i) t[i+1][j+1]=cols[j][i]+v[i]*(weight/(gamma+1));
    }
    return defect;
}

template<int d> int run(const std::string &type, int histories, int stages, int axis_control) {
    const auto dirs=alphabet<d>(type);
    std::vector<double> mass(dirs.size(),1.);
    if (type=="moment_mix") {
        std::fill(mass.begin(),mass.begin()+2*d,2./(d+2)/(2*d));
        std::fill(mass.begin()+2*d,mass.end(),(double)d/(d+2)/(mass.size()-2*d));
    }
    std::vector<double> cumulative(dirs.size());
    std::vector<double> hs(stages), hm(stages), pulse(stages), price(stages);
    double tau=1.;
    for (int n=0;n<stages;++n) {
        pulse[n]=.5*std::log1p(2/tau);
        tau+=2/(1+std::sqrt(1+2/tau));
        hs[n]=1/tau;
        hm[n]=hs[n]*hs[n]/(std::hypot(1.,hs[n])+1.);
        price[n]=std::log((n+2.)*(n+3.)/.01);
    }
    Draws rng(219307+d+351*axis_control);
    std::cout << std::setprecision(17);
    for (int m=0;m<histories;++m) {
        Frame<d> relative={};
        for (int i=0;i<=d;++i) relative[i][i]=1;
        double total=0, score=0, in_time=0, defect=0;
        double gate_gamma=1;
        for (int n=0;n<stages;++n) {
            const double gamma=std::max(1.,relative[0][0]);
            if (n==maturity) gate_gamma=gamma;
            const double beta=std::sqrt(std::max(0.,1.-1/(gamma*gamma)));
            const double one_minus=1/(gamma*gamma*(1+beta));
            // Original worst-direction clock. It dominates every finite alphabet's minimum hazard.
            const double q=one_minus*one_minus/4;
            const double ticks=std::ceil(price[n]/(-std::log1p(-q)));
            total+=ticks;
            if (n>=maturity) {
                const double use=pulse[n]*(gamma-1)/(gamma+1)/ticks;
                score+=use;
                if (total<=budget) in_time+=use;
            }
            const auto i=to_home<d>(relative,dirs,mass,cumulative,false,rng,beta,one_minus);
            const auto j=to_home<d>(relative,dirs,mass,cumulative,true,rng,beta,one_minus);
            step<d>(relative,i,j,hs[n],hm[n]);
            if (axis_control) {
                const double w=std::sqrt(std::max(0.,relative[0][0]*relative[0][0]-1));
                relative={};
                relative[0][0]=relative[1][1]=std::hypot(1.,w);
                relative[0][1]=relative[1][0]=w;
                for (int q=2;q<=d;++q) relative[q][q]=1.;
            } else if ((n&31)==31) defect=std::max(defect,stabilize<d>(relative));
        }
        std::cout << in_time << ' ' << score << ' ' << std::max(1.,relative[0][0]) << ' '
                  << gate_gamma << ' ' << defect << '\n';
    }
    return 0;
}

int main(int n, char **a) {
    if (n!=6) return 2;
    const int rank=std::atoi(a[1]), paths=std::atoi(a[3]), stages=std::atoi(a[4]), aligned=std::atoi(a[5]);
    const std::string name=a[2];
    if (stages<=maturity || paths<1
        || (name!="axial" && name!="corners" && name!="radius2" && name!="moment_mix")) return 2;
    if (rank==1) return run<1>(name,paths,stages,aligned);
    if (rank==2) return run<2>(name,paths,stages,aligned);
    if (rank==3) return run<3>(name,paths,stages,aligned);
    if (rank==4) return run<4>(name,paths,stages,aligned);
    if (rank==5) return run<5>(name,paths,stages,aligned);
    if (rank==6) return run<6>(name,paths,stages,aligned);
    return 2;
}
