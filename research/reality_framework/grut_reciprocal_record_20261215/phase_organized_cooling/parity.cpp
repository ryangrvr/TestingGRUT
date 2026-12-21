// Common phase, relative angle and original stage triples. All interactions are periodic.
#define GRUT_ROTOR
#include "../collective_backreaction/collective.cpp"
#include <complex>
#include <random>
using C=complex<double>;
const double freq2=1+4*pow(sin(pi/8),2);
struct Even:World{
    int nch,center,relative,original;
    int law=0; // 0 paired rotations, 1 thermal spring alone, 2 feedback through split
    double transferred=0;
    vector<int> site,depth,group;
    Vec mu,r,h,coef,unit,lift,wt,stage,signal,J,drive,I;
    vector<C> z,g,rot,A,C2;
    double epsilon,peak=0,peakB=0,amp,V=0;
    Even(string f,int sub,double eps,int original,double heat):World(f,sub,"slots"),original(original),epsilon(eps){
        nch=N;center=n+3*(nch-n);relative=center+n;N=relative+n;
        ifstream(f+"/drive")>>amp;depth=readfile<int>(f+"/depth",n);
        auto sign=readfile<double>(f+"/signs",n);
        auto targets=readfile<int>(f+"/host",nch-n);
        site.resize(center);lift.resize(center);wt.resize(center);stage.resize(center);
        r.resize(n);h.resize(n);mu.resize(n);unit.resize(n);I.resize(n);
        for(int i=0;i<n;i++){
            double cells=2*freebank[i];r[i]=mu[i]=cells;site[i]=i;lift[i]=1;
            unit[i]=6*cells/((60-cells)*54*54);
        }
        for(auto line:L){
            double f=line.l/9.,t=sqrt(.5*(1/f-1));
            for(int j=line.start;j<line.start+line.l-1;j++){
                int a=n+3*(j-n),i=targets[j-n];
                stage[a]=1;stage[a+1]=t;stage[a+2]=-t;r[i]-=3;mu[i]-=f;
                for(int b=a;b<a+3;b++){site[b]=i;lift[b]=1-f*stage[b];}
            }
        }
        P.assign(N,0);p.assign(N,0);K.assign(N,0);inv.resize(N);drive.resize(N);
        for(int i=0;i<n;i++){
            h[i]=floor((r[i]-1)/2);r[i]-=2*h[i];assert(h[i]>0&&r[i]>0);
            I[i]=unit[i]*h[i]/2;
            inv[i]=1/(unit[i]*r[i]);inv[center+i]=1/(2*h[i]*unit[i]);inv[relative+i]=1/I[i];
            if(depth[i]>=21)P[relative+i]=sign[i]*sqrt(2*I[i]*heat);
            drive[i]=drive[center+i]=bell[i];
        }
        for(int a=n;a<center;a++){
            int i=site[a];wt[a]=lift[a]/mu[i];inv[a]=1/unit[i];drive[a]=lift[a]*bell[i];
        }
        J.resize(original);
        for(int k=0;k<original;k++){
            auto [i,j,d]=edge[k];J[k]=.25*sqrt(I[i]*I[j]);assert(J[k]<1);
        }
        z.resize(nch);g.resize(nch);rot.resize(center);A.resize(n);C2.resize(n);signal.resize(n);
    }
    void heat_force(){
        for(int i=0;i<n;i++){
            double y=p[relative+i];A[i]=C(cos(y),sin(y));
            K[relative+i]=I[i]*freq2*imag(A[i]);
        }
        for(int k=0;k<original;k++){
            auto [i,j,d]=edge[k];double f=J[k]*imag(conj(A[i])*A[j]);
            K[relative+i]-=f;K[relative+j]+=f;
        }
    }
    void heat_run(string base,int time){
        ofstream out(base+".txt"),state(base+".state",ios::binary);
        out<<setprecision(17);heat_force();
        Vec energy(n);
        for(int j=0;j<=time;j++){
            if(j==864){
                state.write((char*)&p[relative],n*sizeof(double));
                state.write((char*)&P[relative],n*sizeof(double));
            }
            double core=0,count=0,local=0;
            for(int i=0;i<n;i++){
                energy[i]=.5*P[relative+i]*P[relative+i]/I[i]+I[i]*freq2*(1-real(A[i]));
                if(depth[i]>=21){core+=energy[i];count++;local+=norm(A[i]-C(1));}
            }
            for(int k=0;k<original;k++){
                auto [i,j,d]=edge[k];double q=.25*J[k]*norm(A[i]-A[j]);energy[i]+=q;energy[j]+=q;
            }
            long double E=0,out21=0,out12=0;
            for(int i=0;i<n;i++){
                E+=energy[i];if(depth[i]<21)out21+=energy[i];if(depth[i]<12)out12+=energy[i];
            }
            out<<j<<" "<<E<<" "<<out21<<" "<<out12<<" "<<core<<" "<<sqrt(local/count)<<" "<<peak<<endl;
            if(j==time)break;
            for(int k=0;k<sub;k++){
                for(int i=0;i<n;i++){
                    int a=relative+i;P[a]-=.5*dt*K[a];p[a]+=dt*P[a]*inv[a];
                }
                heat_force();
                for(int i=0;i<n;i++){
                    int a=relative+i;P[a]-=.5*dt*K[a];peak=max(peak,abs(P[a])/h[i]);
                }
            }
        }
    }
    void spring(int a,int b,double k){
        C d=z[a]-z[b];V+=.5*k*norm(d);d*=k;g[a]+=d;g[b]-=d;
    }
    void force(bool track) override{
        V=0;fill(g.begin(),g.end(),C());
        for(int i=0;i<center;i++)rot[i]=C(cos(p[i]),sin(p[i]));
        for(int i=0;i<n;i++){
            double a=2*p[center+i]-p[i],b=p[relative+i];
            C2[i]=C(cos(a),sin(a));A[i]=C(cos(b),sin(b));
            z[i]=((r[i]+h[i])*rot[i]+h[i]*C2[i])/mu[i];
            V+=I[i]*freq2*(1-real(A[i]));K[relative+i]=I[i]*freq2*imag(A[i]);
        }
        for(int i=n;i<center;i++)z[site[i]]+=wt[i]*rot[i];
        for(int j=n;j<nch;j++){
            int a=n+3*(j-n);z[j]=rot[a]+stage[a+1]*(rot[a+1]-rot[a+2]);
        }
        for(int k=0;k<raw;k++)spring(edge[k][0],edge[k][1],1.);
        for(int k=0;k<original;k++){
            auto [i,j,d]=edge[k];C a=conj(A[i])*A[j],b=conj(z[i])*z[j];
            if(law){
                V+=J[k]*(1-real(a));
                double f=J[k]*imag(a);
                K[relative+i]-=f;K[relative+j]+=f;
                continue;
            }
            C term=J[k]*C(1-real(a),-epsilon*imag(a));
            V+=real(b*term);g[i]+=term*z[j];g[j]+=conj(term)*z[i];
            double f=J[k]*(real(b)*imag(a)+epsilon*imag(b)*real(a));
            K[relative+i]-=f;K[relative+j]+=f;
        }
        for(int e=0;e<m;e++){
            auto [i,j,l,start]=L[e];Pilot &q=u[e];
            double w=q.side>0?.125:1,wx=0;
            if(!q.side){
                double c=sqrt(1+8*q.x),a=.5*pi*(c-1);
                w=.5625+.4375*cos(a);wx=-.875*pi*sin(a)/c;
            }
            int route[12];double split=0,w0=w,t=law==3?(w0-.125)/.875:1.;
            if(law>=2){
                assert(l<12);route[0]=i;route[l]=j;
                for(int k=1;k<l;k++)route[k]=site[n+3*(start+k-1-n)];
                for(int k=0;k<l;k++)split+=.25*norm(A[route[k]]-A[route[k+1]])/l;
                w+=(1-w)*t*split;wx*=1+(law==3?1-2*t:-1)*split;
            }
            q.w=w;int a=i;double S=0;
            for(int k=0;k<l;k++){
                int b=k==l-1?j:start+k;S+=norm(z[a]-z[b]);spring(a,b,l*w);a=b;
            }
            double B=.5*max(0.,l*S-norm(z[i]-z[j]));q.F=-wx*B;
            if(law>=2){
                for(int k=0;k<l;k++){
                    int c=route[k],d=route[k+1];
                    double f=(1-w0)*t*B*.5/l*imag(conj(A[c])*A[d]);
                    K[relative+c]-=f;K[relative+d]+=f;
                }
                if(track)transferred=max(transferred,(w-w0)*B);
            }
            if(track)peakB=max(peakB,B);
            spring(i,j,1-w);
        }
        for(int i=0;i<n;i++){
            double a=(r[i]+h[i])*imag(conj(rot[i])*g[i])/mu[i],b=h[i]*imag(conj(C2[i])*g[i])/mu[i];
            K[i]=a-b;K[center+i]=2*b;
        }
        for(int j=n;j<nch;j++){
            int a=n+3*(j-n);
            for(int k=a;k<a+3;k++)K[k]=imag(conj(rot[k])*(wt[k]*g[site[k]]+stage[k]*g[j]));
        }
    }
    const double *readout() override{
        for(int i=0;i<n;i++)signal[i]=K[i]+K[center+i];
        for(int k=n;k<center;k++)signal[site[k]]+=lift[k]*K[k];
        return signal.data();
    }
    double wave() const override{
        long double d=0;for(int i=0;i<N;i++)d+=P[i]*P[i]*inv[i];return V+.5*double(d);
    }
    void kick(double u)override{
        World::kick(u);
        for(int i=0;i<n;i++){
            peak=max(peak,abs(P[i])/r[i]);
            peak=max(peak,(.5*abs(P[center+i])+abs(P[relative+i]))/h[i]);
        }
        for(int i=n;i<center;i++)peak=max(peak,abs(P[i]));
    }
    void probe(string dest,string saved,int begin,bool pulse){
        if(begin){
            assert(begin==864||begin==849);
            if(saved!="-"){
                ifstream f(saved,ios::binary);f.read((char*)&p[relative],n*sizeof(double));f.read((char*)&P[relative],n*sizeof(double));assert(f);
                if(begin==849){
                    int stride=saved.find("even32.state")!=string::npos?32:64;
                    double hstep=1./stride;heat_force();
                    for(int k=0;k<15*stride;k++){
                        for(int i=relative;i<N;i++){
                            P[i]+=.5*hstep*K[i];p[i]-=hstep*P[i]*inv[i];
                        }
                        heat_force();
                        for(int i=relative;i<N;i++)P[i]+=.5*hstep*K[i];
                    }
                }
            }
            for(int k=0;k<sub*begin;k++)fly(k*dt);
        }
        force(true);
        ofstream out(dest+".txt"),obs(dest+".y",ios::binary);
        out<<setprecision(17);
        auto area=[](double t){t/=5;return t-sin(2*pi*t)/(2*pi);};
        double ref=wave()+pilot();
        for(int k=0;k<sub*17;k++){
            if(pulse&&k<5*sub){
                double a=amp*(area((k+.5)*dt)-area(k*dt));
                for(int j=0;j<N;j++)p[j]+=a*drive[j];
                force(false);
            }
            step((begin*sub+k)*dt);
            if(pulse&&k<5*sub){
                double a=amp*(area((k+1)*dt)-area((k+.5)*dt));
                for(int j=0;j<N;j++)p[j]+=a*drive[j];
                force(false);
                ref=wave()+pilot();
            }
            if((k+1)%sub==0){
                if(k>=5*sub)obs.write((const char*)readout(),n*sizeof(double));
                int nq=0,miss=0;
                for(auto &q:u){nq+=q.turn>0;miss+=q.topmiss>0;}
                long double total=0;for(int j=0;j<relative;j++)total+=P[j];
                out<<(k+1)/sub<<" "<<wave()+pilot()-ref<<" "<<peak<<" "<<peakB<<" "<<nq<<" "<<miss<<" "<<total<<endl;
            }
        }
    }
};
#ifndef EVEN_CHECK
int main(int argc,char**argv){
    assert(argc==10);Even a(argv[1],stoi(argv[3]),stod(argv[4]),stoi(argv[5]),stod(argv[6]));
    if(string(argv[7])=="heat")a.heat_run(argv[2],900);
    else a.probe(argv[2],argv[7],stoi(argv[8]),stoi(argv[9]));
}
#endif
