// Every unused rotor at the same host has identical initial state and force per cell.
// Reduce only these permutation copies, keeping the full mass and canonical momentum.
#define GRUT_ROTOR
#include "collective.cpp"
#include <complex>
using C=complex<double>;
struct Rotor:World {
    int channels;
    vector<int> host;
    Vec multiplicity, stage, weight, lift, signal, launch;
    vector<C> z,g,phase;
    double potential=0,peak=0;
    mutable double charge=0;
    Rotor(string folder,int sub):World(folder,sub,"slots"){
        channels=N;int M=N-n;N=n+3*M;
        vector<int> target=readfile<int>(folder+"/host",M);
        host.resize(N);multiplicity.assign(N,1);stage.resize(N);weight.resize(N);lift.resize(N);
        Vec residual(n),unit(n);
        for(int i=0;i<n;i++){
            double cells=2*freebank[i],d=60-cells;
            unit[i]=(6./d)*(cells/54.)*(cells/54.)/cells;
            residual[i]=multiplicity[i]=cells;host[i]=i;lift[i]=1.;
        }
        for(auto line:L){
            double f=line.l/9.,b=sqrt(.5*(1/f-1));
            for(int j=line.start;j<line.start+line.l-1;j++){
                int i=target[j-n],a=n+3*(j-n);
                residual[i]-=f;multiplicity[i]-=3;
                stage[a]=1;stage[a+1]=b;stage[a+2]=-b;
                for(int h=a;h<a+3;h++){host[h]=i;lift[h]=1-f*stage[h];}
            }
        }
        P.assign(N,0);p.assign(N,0);K.assign(N,0);inv.resize(N);
        launch.resize(N);signal.resize(n);phase.resize(N);z.resize(channels);g.resize(channels);
        for(int j=0;j<N;j++){
            int i=host[j];assert(multiplicity[j]>0);
            weight[j]=multiplicity[j]*lift[j]/residual[i];
            inv[j]=1./(unit[i]*multiplicity[j]);
            launch[j]=lift[j]*bell[i];
        }
    }
    inline void spring(int a,int b,double k){
        C d=z[a]-z[b];potential+=.5*k*norm(d);C v=k*d;g[a]+=v;g[b]-=v;
    }
    void force(bool track) override {
        potential=0;
        fill(g.begin(),g.end(),C());
        for(int i=0;i<N;i++)phase[i]=C(cos(p[i]),sin(p[i]));
        for(int i=0;i<n;i++)z[i]=weight[i]*phase[i];
        for(int j=n;j<channels;j++){
            int a=n+3*(j-n);C q=0,h=0;
            for(int k=a;k<a+3;k++){q+=stage[k]*phase[k];h+=weight[k]*phase[k];}
            z[j]=q;z[host[a]]+=h;
        }
        for(int k=0;k<raw;k++)spring(edge[k][0],edge[k][1],1.);
        for(int e=0;e<m;e++){
            auto [i,j,l,start]=L[e];Pilot &q=u[e];
            double w=q.side>0?.125:1,wx=0;
            if(!q.side){
                double r=sqrt(1+8*q.x),a=.5*pi*(r-1);
                w=.5625+.4375*cos(a);wx=-.875*pi*sin(a)/r;
            }
            q.w=w;int a=i;double S=0;
            for(int k=0;k<l;k++){
                int b=k==l-1?j:start+k;
                S+=norm(z[a]-z[b]);spring(a,b,l*w);a=b;
            }
            double B=.5*max(0.,l*S-norm(z[i]-z[j]));q.F=-wx*B;
            if(track){q.peak=max(q.peak,B);q.peakE=max(q.peakE,w*B);}
            spring(i,j,1-w);
        }
        for(int i=0;i<n;i++)K[i]=weight[i]*imag(conj(phase[i])*g[i]);
        for(int j=n;j<channels;j++){
            int a=n+3*(j-n);C h=g[host[a]];
            for(int k=a;k<a+3;k++)
                K[k]=imag(conj(phase[k])*(weight[k]*h+stage[k]*g[j]));
        }
    }
    void kick(double h) override{
        World::kick(h);
        for(int j=0;j<N;j++)peak=max(peak,abs(P[j])/multiplicity[j]);
    }
    double wave()const override{
        long double k=0,q=0;
        for(int j=0;j<N;j++){k+=P[j]*P[j]*inv[j];q+=P[j];}
        charge=max(charge,abs(double(q)));
        return potential+.5*double(k);
    }
    const double *readout() override{
        copy_n(K.begin(),n,signal.begin());
        for(int j=n;j<N;j++)signal[host[j]]+=lift[j]*K[j];
        return signal.data();
    }
    void prep(double amplitude,bool patch) override{
        assert(!patch);source=amplitude;
        auto area=[](double t){t/=5;return t-sin(2*pi*t)/(2*pi);};
        for(int s=1;s<=5*sub;s++){
            double f=source*(area((s-.5)*dt)-area((s-1)*dt));
            for(int j=0;j<N;j++)p[j]+=f*launch[j];
            force(false);kick(.5*dt);
            for(int j=0;j<N;j++)p[j]+=dt*inv[j]*P[j];
            force(false);kick(.5*dt);
            f=source*(area(s*dt)-area((s-.5)*dt));
            for(int j=0;j<N;j++)p[j]+=f*launch[j];
        }
        force(false);
    }
};
#ifndef GRUT_ROTOR_CHECK
int main(int argc,char**argv){
    assert(argc==7);Rotor z(argv[1],stoi(argv[3]));
    z.run(argv[2],argv[4],stod(argv[5]),0,16*z.sub,stoi(argv[6]),"-");
    ofstream f(string(argv[2])+".stock");
    f<<setprecision(17)<<z.peak<<" "<<z.charge<<" "<<z.N<<endl;
}
#endif
