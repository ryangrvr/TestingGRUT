#ifdef NDEBUG
#error "This replay requires assertions"
#endif
// Random and short detours are copied from the preceding tombstone_stitching.cpp.
// Keep their enumeration and draw order unchanged for the controlled comparison.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>
#include <set>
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

#include <fstream>
#include <numeric>

using Word = std::array<int,3>;
using Count = long long;
constexpr Word zero{};
Word step(Word w,int p) { w[p/2] += (p&1) ? -1:1; return w; }

struct Record {
    std::array<int,6> port;
    int up=-1, depth=0;
    Word lo{},hi{};                 // subtree extents relative to this record
    Record() { port.fill(untested); }
    bool inside(const Word &w) const {
        for(int j=0;j<3;++j) if(w[j]<lo[j] || w[j]>hi[j]) return false;
        return true;
    }
    bool extend(const Word &w) {
        if(inside(w)) return false;
        for(int j=0;j<3;++j) {
            lo[j]=std::min(lo[j],w[j]); hi[j]=std::max(hi[j],w[j]);
        }
        return true;
    }
};
struct Decision { int v, p, target, yes; };
class Network {
    const Detours routes=make_detours(3);
    Random rng;
    const double rate;
    std::vector<Record> nodes;
    std::vector<Decision> log;
    Count local=0, routed=0, updates=0, calls=0, found=0, square=0, cube=0, mirrors=0;
    int maxDepth=0, peakQuery=0, longHit=0, maxHit=0;
    int parent(int v) const {return nodes[v].port[nodes[v].up];}

    // Each descent represents a request and its reply. A zero word
    // identifies the endpoint. No external position or reverse map is read.
    int descend(int v,const Word &w,int skip,int hops,int &length) {
        if(w==zero){length=hops;return v;}
        if(!nodes[v].inside(w)) return -1;
        for(int p=0;p<6;++p) {
            int u=nodes[v].port[p];
            if(u<0 || u==skip || nodes[u].up!=(p^1)) continue;
            routed+=2;
            int target=descend(u,step(w,p^1),-1,hops+1,length);
            if(target>=0)return target;
        }
        return -1;
    }
    int locate(int v,int p) {
        for(const auto &r:routes[p]) {
            int a=v;
            for(int q:r) {
                a=nodes[a].port[q];
                if(a<0)break;
                local+=2;
            }
            if(a>=0){if(r.size()==3)++square;else ++cube;return a;}
        }
        ++calls;
        Count before=routed;
        Word w=step(zero,p);
        int skip=-1,length=0,a=-1;
        for(int hops=0;;++hops) {
            a=descend(v,w,skip,hops,length);
            if(a>=0 || nodes[v].up<0)break;
            skip=v; w=step(w,nodes[v].up^1);
            v=parent(v); routed+=2;
        }
        if(a>=0){++found;longHit+=length>5;maxHit=std::max(maxHit,length);}
        peakQuery=std::max(peakQuery,int(routed-before));
        return a;
    }
    void connect(int a,int p,int b) {
        assert(a!=b && nodes[a].port[p]==untested && nodes[b].port[p^1]==untested);
        nodes[a].port[p]=b;
        nodes[b].port[p^1]=a;
    }
    int birth(int v,int p) {
        int u=nodes.size();
        nodes.emplace_back();
        nodes[u].up=p^1; nodes[u].depth=nodes[v].depth+1;
        maxDepth=std::max(maxDepth,nodes[u].depth);
        connect(v,p,u);
        Word w=step(zero,p);
        while(nodes[v].extend(w) && nodes[v].up>=0) {
            w=step(w,nodes[v].up^1);
            v=parent(v);
            updates+=2;
        }
        return u;
    }
public:
    Network(int cap,double prob,std::uint64_t seed):rng(seed),rate(prob) {
        nodes.reserve(cap); nodes.emplace_back();
    }
    void rectangle(int height) {
        int v=0;
        for(int i=0;i<height;++i)v=birth(v,2);
        v=birth(v,0);
        for(int i=0;i<height;++i)v=birth(v,3);
        assert(locate(0,0)==v && maxHit==2*height+1);
        connect(0,0,v);
    }
    void run(int cap) {
        // Same FIFO order as the earlier port replay, skipping occupied ports.
        for(int v=0;v<int(nodes.size()) && int(nodes.size())<cap;++v)
        for(int p=0;p<6 && int(nodes.size())<cap;++p) {
            if(nodes[v].port[p]!=untested)continue;
            int u=locate(v,p);
            if(u>=0 && nodes[u].port[p^1]==tombstone) {
                ++mirrors; nodes[v].port[p]=tombstone;
                log.push_back({v,p,u,-1}); continue;
            }
            assert(u<0 || nodes[u].port[p^1]==untested);
            int yes=0;
            for(int draw=0;draw<18;++draw)yes+=rng.uniform()<rate;
            log.push_back({v,p,u,yes});
            if(yes>=5) {
                if(u<0)birth(v,p);else connect(v,p,u);
            } else {
                nodes[v].port[p]=tombstone;
                if(u>=0)nodes[u].port[p^1]=tombstone;
            }
        }
    }
    void audit(int cap,const std::string &file,std::uint64_t seed) const {
        // Only this post-run replay can use addresses. Verify every decision,
        // including failures and the single draw per unoriented attempted bond.
        std::map<Word,int> address{{zero,0}};
        Random reference(seed);
        std::set<std::pair<Word,int>> tested;
        std::vector<Word> x{zero};
        std::ofstream out;
        if(file!="-"){out.open(file);assert(out.good());}
        int links=0, stars=0, radius=0;
        std::vector<int> nball(maxDepth+1);
        for(auto e:log) {
            Word pos=step(x.at(e.v),e.p);
            auto it=address.find(pos);
            assert(e.target==(it==address.end()?-1:it->second));
            const auto key=std::make_pair(std::min(x[e.v],pos),e.p/2);
            int expected=-1;
            if(tested.insert(key).second) {
                expected=0;
                for(int j=0;j<18;++j)expected+=reference.uniform()<rate;
            }
            assert(expected==e.yes);
            if(e.yes<5){assert(nodes[e.v].port[e.p]==tombstone);continue;}
            int u=nodes[e.v].port[e.p];
            assert(u>=0 && nodes[u].port[e.p^1]==e.v);
            if(e.target<0) {
                assert(u==int(x.size()) && address.emplace(pos,u).second);
                x.push_back(pos);
            } else assert(u==e.target);
            if(out.is_open())out<<e.v<<" "<<e.p<<" "<<u<<" "<<e.yes<<"\n";
            ++links;
        }
        assert(x.size()==nodes.size() && address.size()==nodes.size());
        for(int v=0;v<int(nodes.size());++v) {
            ++nball[nodes[v].depth];
            for(int a:x[v])radius=std::max(radius,std::abs(a));
            int degree=0;
            for(int p=0;p<6;++p) {
                int u=nodes[v].port[p];
                if(u<0) continue;
                assert(step(x[v],p)==x[u] && nodes[u].port[p^1]==v);
                assert(std::abs(nodes[u].depth-nodes[v].depth)==1);
                ++degree;
            }
            stars+=degree==6;
        }
        // A root-distance ball cannot gain shorter paths later in the FIFO run.
        int a=std::max(1,maxDepth/3), b=2*a;
        double dim=-1;
        if(maxDepth>2) {
            std::partial_sum(nball.begin(),nball.end(),nball.begin());
            dim=std::log2(double(nball[b])/nball[a]);
        }
        assert(tested.size()+mirrors==log.size());
        std::cout<<cap<<" "<<nodes.size()<<" "<<address.size()<<" "<<links<<" "<<stars<<" "
                 <<radius<<" "<<maxDepth<<" "<<dim<<" "<<tested.size()<<" "<<mirrors<<" "
                 <<square<<" "<<cube<<" "<<calls<<" "<<found<<" "<<longHit<<" "<<maxHit<<" "
                 <<local<<" "<<routed<<" "<<updates<<" "<<peakQuery<<"\n";
    }
};
int main(int argc,char **argv) {
    if(argc!=6)return 2;
    int cap=std::stoi(argv[1]), repeat=std::stoi(argv[2]);
    std::uint64_t start=std::stoull(argv[3]);
    double prob=std::stod(argv[4]);
    for(int h:{3,12,63,256})Network(2*h+3,1.,0).rectangle(h);
    for(int i=0;i<repeat;++i) {
        Network g(cap,prob,start+i*62837ULL);
        g.run(cap);
        g.audit(cap,std::string(argv[5])=="-"?"-":std::string(argv[5])+std::to_string(i)+".txt",start+i*62837ULL);
    }
}
