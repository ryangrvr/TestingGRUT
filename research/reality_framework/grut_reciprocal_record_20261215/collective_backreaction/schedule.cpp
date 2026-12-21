// Recover the free-flight state on the complete plateau at 1050.
// No parent trajectory is used after this origin. The fourth column only selects a seed.
#define RETURN_WAVE
#include "../autonomous_emergence/return.cpp"
#include <cmath>
int main(int argc,char**argv){
    assert(argc==2);Sim x(argv[1],5);I t0=1050*unit;x.run(t0);
    const double c=1./sqrt(486.);
    for(int e=x.raw;e<x.m;e++){
        assert(x.f[e].s==HIGH);
        auto &d=x.edges[e];I next=x.f[e].next,exit=next;
        while(!x.aperture(e,exit))exit+=x.duration(e,HIGH);
        double v[4]={double(d.a),double(next-t0)/unit*c,
             double(d.freehand-t0)/unit*c,double(exit-t0)/unit*c};
        cout.write((char*)v,sizeof(v));
    }
}
