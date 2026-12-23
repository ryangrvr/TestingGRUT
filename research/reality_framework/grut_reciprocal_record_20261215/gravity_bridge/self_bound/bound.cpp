// Ground state of a network that can move and hold itself together, with two tensor waves on it. Extends ../flowing/liquid.cpp by
//   -(eps/2) sum_a min(z_a, Q),  z_a = sum_b c(r_ab)      every link pays eps, half at each end, for at most Q links per site
// and by open space (open=1), a given density n, a uniform gradient of the first wave (twist) and a droplet-shaped trial state.
// Ground state of a network whose sites can move, with two tensor waves on it and one uniform shear t.
//   H = -L sum grad_Y^2 - 1/(2I) sum d^2/dphi^2 + (I/2) sum_pairs w(r) |phi_a-phi_b|^2  [ - 1/(2NI) d^2/dt^2 at fixed labels ]
// Physical position Y = F(t) y, F = diag(e^s,e^-s,1), s = t/(2 sqrt 2), so r^2 = dy.q.dy with q = exp(t diag(1,-1,0)/sqrt 2).
// Links are not listed: two sites are linked when they are within reach, so moving sites re-link.
// Diffusion Monte Carlo with importance sampling. Every function has compact support and two continuous derivatives.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <map>
using namespace std;typedef vector<double> Vec;
struct Rng{uint64_t s[4];double g;bool has=false;
    static uint64_t mix(uint64_t &x){uint64_t z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
    Rng(uint64_t k){for(auto &a:s)a=mix(k);}
    static uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
    double u(){uint64_t r=rot(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return (r>>11)*0x1p-53;}
    double n(){if(has){has=false;return g;}double a,b,q;do{a=2*u()-1;b=2*u()-1;q=a*a+b*b;}while(q>=1||q==0);q=sqrt(-2*log(q)/q);g=b*q;has=true;return a*q;}};
struct Bump{double c,R;// c (1-x)^4 (1+4x)
    void at(double r,double &f,double &dr,double &d2)const{// value, f'/r, f''
        if(r>=R){f=dr=d2=0;return;}double x=r/R,y=1-x,y2=y*y;f=c*y2*y2*(1+4*x);dr=-20*c*y2*y/(R*R);d2=-20*c*y2*(1-4*x)/(R*R);}};
struct Walk{Vec y,p;double t=0;// labels y in units of the box, wave amplitudes p (2 per site)
    Vec gy,gp;double gt=0,ln=0,E=0,V=0,Kt=0;Vec tag;vector<int> nb;};
int N;double L,Lam,I,eps,Q,r0,Rl,kap,Rd,del,twist;Bump w,a,u;bool mobile,live,wave,open_;Vec zc;
// every link pays eps when it forms, and a site is paid for at most Q links. c(r)=1 inside r0 and falls smoothly to 0 at Rl
inline double link(double r){if(r>=Rl)return 0;if(r<=r0)return 1;double x=(Rl-r)/(Rl-r0);return x*x*x*(10-15*x+6*x*x);}
double bind(){double s=0;for(double z:zc)s+=min(z,Q);return -.5*eps*s;}
inline double sh(double t,double z){return t/M_SQRT2*cos(2*M_PI*z);}
void evalw(Walk &k){// the same Hamiltonian with q depending on z; kinetic energy -Lam (e^-s dx^2 + e^s dy^2 + dz^2), det q = 1
    k.gy.assign(3*N,0);k.gp.assign(2*N,0);zc.assign(N,0.);double lap=0,lapp=0,V=0,ln=0,T1=0,T2=0,reach=max({w.R,a.R,u.R,Rl}),kk=2*M_PI/L;
    Vec es(N);for(int i=0;i<N;i++)es[i]=exp(sh(k.t,k.y[3*i+2]));
    for(int i=0;i<N;i++)for(int j=0;j<i;j++){
        double e0=k.p[2*i]-k.p[2*j],e1=k.p[2*i+1]-k.p[2*j+1],D=e0*e0+e1*e1;double z[3];for(int c=0;c<3;c++){z[c]=k.y[3*i+c]-k.y[3*j+c];z[c]-=floor(z[c]+.5);}
        for(double oz:{0.,-1.,1.}){double Z=(z[2]+oz)*L;if(fabs(Z)>=reach)continue;double zm=k.y[3*i+2]-.5*Z/L,sm=sh(k.t,zm),q=exp(sm),s1=-k.t/M_SQRT2*sin(2*M_PI*zm)*kk,s2=-sm*kk*kk;
        for(double ox:{0.,-1.,1.}){double X=(z[0]+ox)*L;if(X*X*q>=reach*reach)continue;for(double oy:{0.,-1.,1.}){double Y=(z[1]+oy)*L,r=sqrt(X*X*q+Y*Y/q+Z*Z);if(r>=reach||r<1e-9)continue;
            double f,f1,f2,g,g1,g2,h,h1,h2;w.at(r,f,f1,f2);a.at(r,g,g1,g2);u.at(r,h,h1,h2);V+=.5*I*f*D;ln-=.5*g*D+h;{double cl=link(r);zc[i]+=cl;zc[j]+=cl;}double P1=-(.5*g1*D+h1),P2=-(.5*g2*D+h2),B=(P2-P1)/(r*r);
            // Q=r^2/2: gradients and second derivatives of Q for each end
            double qx=X*q,qy=Y/q,m=.25*s1*(X*X*q-Y*Y/q),mm=.125*(s2*(X*X*q-Y*Y/q)+s1*s1*(X*X*q+Y*Y/q));
            double za=Z+m,zb=-Z+m,co=cos(2*M_PI*zm)/M_SQRT2,qt=.5*co*(X*X*q-Y*Y/q);T1+=P1*qt;T2+=B*qt*qt+P1*.5*co*co*(X*X*q+Y*Y/q);
            k.gy[3*i]+=P1*qx;k.gy[3*j]-=P1*qx;k.gy[3*i+1]+=P1*qy;k.gy[3*j+1]-=P1*qy;k.gy[3*i+2]+=P1*za;k.gy[3*j+2]+=P1*zb;
            lap+=(1/es[i]+1/es[j])*(B*qx*qx+P1*q)+(es[i]+es[j])*(B*qy*qy+P1/q)+B*(za*za+zb*zb)+2*P1*(1+mm);
            k.gp[2*i]-=g*e0;k.gp[2*j]+=g*e0;k.gp[2*i+1]-=g*e1;k.gp[2*j+1]+=g*e1;lapp-=4*g;}}}}
    V+=bind();double e=V,n2=0,m2=0;for(int i=0;i<N;i++)n2+=k.gy[3*i]*k.gy[3*i]/es[i]+k.gy[3*i+1]*k.gy[3*i+1]*es[i]+k.gy[3*i+2]*k.gy[3*i+2];for(double x:k.gp)m2+=x*x;
    if(mobile)e-=Lam*(lap+n2);e-=(lapp+m2)/(2*I);k.Kt=-(T2+T1*T1)/(N*I);if(live)e+=k.Kt;k.gt=T1;k.ln=ln;k.E=e;k.V=V;
}
void eval(Walk &k){
    if(wave){evalw(k);return;}
    double s=k.t/(2*M_SQRT2),B[3]={L*exp(s),L*exp(-s),L};
    k.gy.assign(3*N,0);k.gp.assign(2*N,0);zc.assign(N,0.);double lap=0,lapp=0,V=0,ln=0,T1=0,T2=0,reach=max({w.R,a.R,u.R,Rl});
    for(int i=0;i<N;i++)for(int j=0;j<i;j++){
        double d[3][3];int m[3];
        for(int c=0;c<3;c++){double z=k.y[3*i+c]-k.y[3*j+c];m[c]=0;if(open_){d[c][m[c]++]=z*B[c];continue;}z-=floor(z+.5);for(double o:{0.,-1.,1.}){double q=(z+o)*B[c];if(fabs(q)<reach)d[c][m[c]++]=q;}}
        double e00=k.p[2*i]-k.p[2*j],e1=k.p[2*i+1]-k.p[2*j+1];
        for(int ix=0;ix<m[0];ix++)for(int iy=0;iy<m[1];iy++)for(int iz=0;iz<m[2];iz++){
            double X=d[0][ix],Y=d[1][iy],Z=d[2][iz],r=sqrt(X*X+Y*Y+Z*Z);if((r>=reach&&!open_)||r<1e-9)continue;double e0=e00+twist*X,D=e0*e0+e1*e1;// a uniform gradient of the first wave along x
            double f,f1,f2,g,g1,g2,h,h1,h2;w.at(r,f,f1,f2);a.at(r,g,g1,g2);u.at(r,h,h1,h2);
            V+=.5*I*f*D;ln-=.5*g*D+h;
            double P1=-(.5*g1*D+h1),P2=-(.5*g2*D+h2);// P'/r and P''
            double cl=link(r);zc[i]+=cl;zc[j]+=cl;
            double G[3]={P1*X,P1*Y,P1*Z};for(int c=0;c<3;c++){k.gy[3*i+c]+=G[c];k.gy[3*j+c]-=G[c];}
            lap+=2*(P2+2*P1);if(twist){double G0=-g*e0*twist;k.gy[3*i]+=G0;k.gy[3*j]-=G0;lap+=2*(-2*g1*X*e0*twist-g*twist*twist);}
            k.gp[2*i]-=g*e0;k.gp[2*j]+=g*e0;k.gp[2*i+1]-=g*e1;k.gp[2*j+1]+=g*e1;lapp-=4*g;
            double q=(X*X-Y*Y)/(2*M_SQRT2);// r r_t
            T1+=P1*q;T2+=P2*q*q/(r*r)+P1*(.25*(X*X+Y*Y)-q*q/(r*r));
        }}
    if(open_&&kap){// edge of a droplet: flat inside Rd, exp(-kap R) outside, R measured from the center of mass
        double m[3]={0,0,0},sum[3]={0,0,0};for(int i=0;i<3*N;i++)m[i%3]+=k.y[i]*L/N;static Vec f;f.assign(3*N,0);
        for(int i=0;i<N;i++){double q=0,z[3];for(int c=0;c<3;c++){z[c]=k.y[3*i+c]*L-m[c];q+=z[c]*z[c];}q=sqrt(q)+1e-12;double x=(q-Rd)/del,s=1/(1+exp(-x));
            ln-=kap*del*(x>30?x:log1p(exp(x)));lap-=(1-1./N)*kap*(s*(1-s)/del+2*s/q);for(int c=0;c<3;c++){f[3*i+c]=-kap*s*z[c]/q;sum[c]+=f[3*i+c]/N;}}
        for(int i=0;i<3*N;i++)k.gy[i]+=f[i]-sum[i%3];}
    V+=bind();double e=V,n2=0,m2=0;for(double z:k.gy)n2+=z*z;for(double z:k.gp)m2+=z*z;
    if(mobile)e-=Lam*(lap+n2);e-=(lapp+m2)/(2*I);k.Kt=-(T2+T1*T1)/(2*N*I);if(live)e+=k.Kt;
    k.gt=T1;k.ln=ln;k.E=e;k.V=V;
}
Vec waves(const Walk &k){// <|phi_k|^2>/N per polarization at the three shortest axis waves
    double m0=0,m1=0;Vec o(3,0.);for(int i=0;i<N;i++){m0+=k.p[2*i]/N;m1+=k.p[2*i+1]/N;}
    for(int h=1;h<=3;h++)for(int d=0;d<3;d++){double c0=0,s0=0,c1=0,s1=0;for(int i=0;i<N;i++){double x=2*M_PI*h*k.y[3*i+d],C=cos(x),Si=sin(x);c0+=C*(k.p[2*i]-m0);s0+=Si*(k.p[2*i]-m0);c1+=C*(k.p[2*i+1]-m1);s1+=Si*(k.p[2*i+1]-m1);}
        o[h-1]+=(c0*c0+s0*s0+c1*c1+s1*s1)/(6*N);}
    return o;}
double gap(const Walk &k,int i,int j){double s=0;for(int c=0;c<3;c++){double z=k.y[3*i+c]-k.y[3*j+c];if(!open_)z-=floor(z+.5);s+=z*z;}return sqrt(s)*L;}
double core=1.6;
Vec shape(const Walk &k){// radius of gyration, density within `core` of the center of mass, share of sites with no link, links per site
    double m[3]={0,0,0};for(int i=0;i<3*N;i++)m[i%3]+=k.y[i]/N;double R2=0,in=0,al=0,ln=0;
    for(int i=0;i<N;i++){double q=0,z=0;for(int c=0;c<3;c++)q+=pow((k.y[3*i+c]-m[c])*L,2);R2+=q/N;in+=q<core*core;for(int j=0;j<N;j++)if(j!=i)z+=link(gap(k,i,j));al+=z<.5;ln+=z;}
    return {sqrt(R2),in/(4*M_PI/3*pow(core,3)),al/N,ln/N};}
void remember(Walk &k){k.nb.clear();for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(link(gap(k,i,j))>.5)k.nb.push_back(i*N+j);}
double memory(const Walk &k){double s=0;for(int q:k.nb)s+=link(gap(k,q/N,q%N))>.5;return k.nb.empty()?0:s/k.nb.size();}
int main(int c,char**v){
    map<string,string> o;for(int i=1;i<c;i++){string s=v[i];auto e=s.find('=');o[s.substr(0,e)]=s.substr(e+1);}
    auto get=[&](string k,double d){return o.count(k)?atof(o[k].c_str()):d;};
    int side=get("side",4);N=side*side*side;N=get("N",N);L=cbrt(N/get("n",1));eps=get("eps",0);Q=get("Q",6);r0=eps?get("r0",1.2):0;Rl=eps?get("Rl",1.8):0;open_=get("open",0);kap=get("kap",0);twist=get("twist",0);Rd=get("Rd",3);del=get("del",.4);I=get("I",1.7);Lam=get("lam",.1);mobile=Lam>0;live=get("live",0);wave=get("wave",0);
    w={get("w0",6.2),get("Rw",1.8)};a={get("A",1.),get("Ra",2.)};u={get("B",.3),get("Ru",1.8)};
    double t0=get("t",0),tau=get("tau",.01),block=get("block",1.);int W=get("walkers",200),blocks=get("blocks",20),warm=get("warm",10),vmc=get("vmc",0);
    double noise=get("noise",0),wall=get("wall",1e9);Rng R(get("seed",1)*7919+13);string start=o.count("start")?o["start"]:"cubic";
    vector<Walk> P(W);
    for(auto &k:P){k.y.resize(3*N);k.p.resize(2*N);k.t=t0;for(int i=0;i<N;i++){int q[3]={i%side,i/side%side,i/side/side};for(int d=0;d<3;d++)k.y[3*i+d]=start=="random"&&mobile?R.u():(q[d]+(mobile||noise?noise*R.n():0.))/side;}
        if(start=="fcc")for(int i=0;i<N;i++){int m=lround(cbrt(N/4.)),j=i/4,b=i%4,q[3]={j%m,j/m%m,j/m/m};for(int d=0;d<3;d++)k.y[3*i+d]=(q[d]+(b&&b-1!=d?.5:0.)+noise*R.n())/m;}
        for(auto &z:k.p)z=.5*R.n();eval(k);}
    if(noise&&!mobile)for(auto &k:P){k.y=P[0].y;eval(k);}
    if(o.count("check")){Walk k=P[0];for(int st=0;st<3;st++)for(auto&z:k.y)z+=.05*R.n();eval(k);double h=1e-4,E=k.V;for(int i=0;i<2*N;i++){Walk p=k,m=k;p.p[i]+=h;m.p[i]-=h;eval(p);eval(m);double g=(p.ln-m.ln)/2/h;E-=(g*g+(p.ln+m.ln-2*k.ln)/h/h)/(2*I);}
        for(int i=0;i<3*N;i++){Walk p=k,m=k;p.y[i]+=h/L;m.y[i]-=h/L;eval(p);eval(m);double g=(p.ln-m.ln)/2/h,s=wave?sh(k.t,k.y[i/3*3+2]):k.t/M_SQRT2,q[3]={exp(-s),exp(s),1};if(mobile)E-=Lam*q[i%3]*(g*g+(p.ln+m.ln-2*k.ln)/h/h);}
        if(live){Walk p=k,m=k;double H=1e-3;p.t+=H;m.t-=H;eval(p);eval(m);double g=(p.ln-m.ln)/2/H;E-=(g*g+(p.ln+m.ln-2*k.ln)/H/H)/(2*N*I)*(wave?2:1);}
        printf("local energy %.8g by differences %.8g\n",k.E,E);return 0;}
    double ET=0;for(auto &k:P)ET+=k.E/W;int per=lround(block/tau);double acc=0,tot=0;double wsum=W;
    long target=W;
    for(int b=-warm;b<blocks;b++){
        for(auto &k:P){k.tag=waves(k);if(eps)for(double x:shape(k))k.tag.push_back(x);if(b==0)remember(k);}double Es=0,E2=0,Vs=0,ws=0,ts=0,tt=0,Kts=0;double S[3]={0,0,0},Rho[4]={0,0,0,0},ph2=0;double pops=0;
        for(int st=0;st<per;st++){
            double DW=0,DE=0;
            for(auto &k:P){
                Walk n=k;double lq=0;static Vec zm;zm.resize(N);
                if(mobile&&!wave){double s=k.t/(2*M_SQRT2),B[3]={L*exp(s),L*exp(-s),L};for(int i=0;i<3*N;i++)n.y[i]+=(2*Lam*tau*k.gy[i]+sqrt(2*Lam*tau)*R.n())/B[i%3];}
                // wave: half a step in z, a full step in x and y with the metric there, half a step in z. Its reverse uses the same metric.
                if(mobile&&wave)for(int i=0;i<N;i++){double h=Lam*tau;zm[i]=k.y[3*i+2]*L+h*k.gy[3*i+2]+sqrt(h)*R.n();double s=sh(k.t,zm[i]/L),m[2]={exp(-s),exp(s)};
                    for(int d=0;d<2;d++)n.y[3*i+d]+=(2*h*m[d]*k.gy[3*i+d]+sqrt(2*h*m[d])*R.n())/L;n.y[3*i+2]=(zm[i]+h*k.gy[3*i+2]+sqrt(h)*R.n())/L;}
                for(int i=0;i<2*N;i++)n.p[i]+=tau/I*k.gp[i]+sqrt(tau/I)*R.n();
                eval(n);
                {   // Green's function ratio
                    double s=k.t/(2*M_SQRT2),B[3]={L*exp(s),L*exp(-s),L};
                    if(mobile&&wave)for(int i=0;i<N;i++){double h=Lam*tau,s=sh(k.t,zm[i]/L),m[2]={exp(-s),exp(s)};auto sq=[](double x){return x*x;};
                        for(int d=0;d<2;d++){double e=(n.y[3*i+d]-k.y[3*i+d])*L;lq+=(sq(e-2*h*m[d]*k.gy[3*i+d])-sq(-e-2*h*m[d]*n.gy[3*i+d]))/(4*h*m[d]);}
                        double a=k.y[3*i+2]*L,b=n.y[3*i+2]*L,v=h*k.gy[3*i+2],u=h*n.gy[3*i+2];lq+=(sq(zm[i]-a-v)+sq(b-zm[i]-v)-sq(zm[i]-b-u)-sq(a-zm[i]-u))/(2*h);}
                    if(mobile&&!wave)for(int i=0;i<3*N;i++){double d=(n.y[i]-k.y[i])*B[i%3],x=d-2*Lam*tau*k.gy[i],z=-d-2*Lam*tau*n.gy[i];lq+=(x*x-z*z)/(4*Lam*tau);}
                    for(int i=0;i<2*N;i++){double d=n.p[i]-k.p[i],x=d-tau/I*k.gp[i],z=-d-tau/I*n.gp[i];lq+=(x*x-z*z)*I/(2*tau);}
                }
                double E0=k.E;tot++;if(log(R.u()+1e-300)<2*(n.ln-k.ln)+lq){swap(n.tag,k.tag);swap(n.nb,k.nb);k=move(n);acc++;}
                if(live){double Dt=(wave?2:1)/(2*N*I);Walk m=k;m.t+=2*Dt*tau*k.gt+sqrt(2*Dt*tau)*R.n();if(fabs(m.t)>wall)goto skip;eval(m);{double d=m.t-k.t,x=d-2*Dt*tau*k.gt,z=-d-2*Dt*tau*m.gt;if(log(R.u()+1e-300)<2*(m.ln-k.ln)+(x*x-z*z)/(4*Dt*tau)){swap(m.tag,k.tag);swap(m.nb,k.nb);k=move(m);}}skip:;}
                k.Kt=vmc?1:exp(-tau*(.5*(E0+k.E)-ET));// weight, in a spare slot
            }
            vector<Walk> Q;Q.reserve(P.size()*1.2);
            for(auto &k:P){double g=k.Kt;DW+=g;DE+=g*k.E;ws+=g;Es+=g*k.E;E2+=g*k.E*k.E;Vs+=g*k.V;ts+=g*k.t;tt+=g*k.t*k.t;
                if(st%max(1,per/5)==0){double m0=0,m1=0;for(int i=0;i<N;i++){m0+=k.p[2*i];m1+=k.p[2*i+1];}m0/=N;m1/=N;double q2=0;for(int i=0;i<N;i++)q2+=pow(k.p[2*i]-m0,2)+pow(k.p[2*i+1]-m1,2);ph2+=g*q2/(2*N);pops+=g;
                    for(int h=1;h<=4;h++)for(int d=0;d<3;d++){int hh=h==4?side:h;double c0=0,s0=0,c1=0,s1=0,c2=0,s2=0;for(int i=0;i<N;i++){double x=2*M_PI*hh*k.y[3*i+d],C=cos(x),Si=sin(x);c0+=C*(k.p[2*i]-m0);s0+=Si*(k.p[2*i]-m0);c1+=C*(k.p[2*i+1]-m1);s1+=Si*(k.p[2*i+1]-m1);c2+=C;s2+=Si;}
                        if(h<4)S[h-1]+=g*(c0*c0+s0*s0+c1*c1+s1*s1)/(6*N);Rho[h-1]+=g*(c2*c2+s2*s2)/(3*N);}}
                if(!vmc){int n=int(g+R.u());for(int q=1;q<n;q++)Q.push_back(k);if(n>0)Q.push_back(move(k));}}
            if(!vmc){P.swap(Q);if(P.empty()||P.size()>20*(size_t)target){fprintf(stderr,"population %zu\n",P.size());return 1;}
                ET=DE/DW-.5*log(P.size()/(double)target)/max(.2,10*tau);}
        }
        if(b>=0){printf("%d %.8g %.6g %.6g %zu %.6g %.6g %.6g",b,Es/ws/N,sqrt(max(0.,E2/ws-Es*Es/ws/ws))/N,Vs/ws/N,P.size(),ts/ws,tt/ws,ph2/pops);for(double x:S)printf(" %.6g",x/pops);for(double x:Rho)printf(" %.6g",x/pops);Vec pure(3,0.);for(auto &k:P)for(int h=0;h<3;h++)pure[h]+=k.tag[h]/P.size();for(double x:pure)printf(" %.6g",x);printf(" %.4f",acc/tot);if(eps){Vec q(4,0.);double mem=0;for(auto &k:P){for(int h=0;h<4;h++)q[h]+=k.tag[3+h]/P.size();mem+=memory(k)/P.size();}for(double x:q)printf(" %.6g",x);printf(" %.4f",mem);}printf("\n");fflush(stdout);}
    }
}
