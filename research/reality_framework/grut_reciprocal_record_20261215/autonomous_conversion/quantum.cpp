// Projected Ehrenfest service. Each line has its own evolving finite-spin vector.
#include "converter.hpp"
template<int R>struct Block{
    using State=array<C,R>;
    Vec K,B;vector<C> data;
    static constexpr int D=R*R;
    void load(string file){
        ifstream f(file,ios::binary);K.resize(D);B.resize(D);
        f.read((char*)K.data(),8*D);f.read((char*)B.data(),8*D);
        data.resize(1025*2*D);f.read((char*)data.data(),16*data.size());assert(f);
    }
    static C inner(C a,C b){return conj(a)*b;}
    double mean(const State &v,double w,bool energy)const{
        double s=0;
        for(int k=0;k<R;k++)for(int j=0;j<R;j++){
            int r=k*R+j;s+=real(inner(v[k],v[j]))*(energy?K[r]+w*B[r]:B[r]);
        }
        return s;
    }
    double hop(State& v,double t)const{
        if(t==0.){
            // State coordinates diagonalize the exact projected standby Hamiltonian.
            for(int j=0;j<R;j++)v[j]*=data[j*(R+1)];
            return 0;
        }
        double x=1024*t;int m=clamp(int(x)-1,0,1021);
        double b=x-m;
        const C* q=data.data()+2*m*D;
        const double L[4]={-(b-1)*(b-2)*(b-3)/6,b*(b-2)*(b-3)/2,-b*(b-1)*(b-3)/2,b*(b-1)*(b-2)/6};
        State next{};double res=0;
        for(int i=0;i<R;i++){
            C u=0,r=0;
            for(int j=0;j<R;j++){
                C a=0,h=0;
                for(int l=0;l<4;l++){
                    auto p=q+2*l*D+i*R+j;
                    a+=p[0]*L[l];h+=p[D]*L[l];
                }
                u+=a*v[j];r+=h*v[j];
            }
            next[i]=u;res+=real(inner(v[i],r));
        }
        v=next;return res;
    }
};
template<int R>struct Spins:Converter{
    using State=typename Block<R>::State;
    Block<R> shortLine,longLine;
    vector<State> state;vector<int> idx;
    double quanta,cost=0,maxB=0,maxNorm=0,peakActual=0;
    Spins(string dir,int sub,int n0,string file,int s):Converter(dir,sub,n0,1./65536),state(m),quanta(2*s){
        shortLine.load(file+"_3");longLine.load(file+"_5");
        for(int e=0;e<m;e++){
            assert(L[e].l==3||L[e].l==5);state[e][0]=1;
            cost+=block(e).mean(state[e],.125,true)/quanta;
            idx.push_back(L[e].i);
            for(int k=0;k<L[e].l-1;k++)idx.push_back(site[n+3*(L[e].start+k-n)]);
            idx.push_back(L[e].j);
        }
    }
    Block<R>& block(int e){return L[e].l==3?shortLine:longLine;}
    double spinEnergy(){
        double E=0;
        for(int e=0;e<m;e++){
            double a=0;for(C z:state[e])a+=norm(z);
            maxNorm=max(maxNorm,abs(a-1.));
            E+=block(e).mean(state[e],u[e].w,true)/quanta;
            double b=block(e).mean(state[e],0,false)/quanta;
            peakActual=max(peakActual,b);maxB=max(maxB,b);
        }
        return E;
    }
    // Half kick of the projected Hamiltonian at fixed geometry and phases.
    // Return exactly the average B for the unitary kick, up to grid interpolation.
    void quantum(bool visible){
        int off=0;
        for(int e=0;e<m;e++){
            auto &q=u[e];auto [i,j,l,start]=L[e];
            int *path=idx.data()+off;off+=l+1;
            if(q.side>0){q.w=.125;block(e).hop(state[e],0);continue;}
            if(q.side<0){q.w=1;maxB=max(maxB,block(e).hop(state[e],1)/quanta);continue;}
            double c=sqrt(1+8*q.x),a=.5*pi*(c-1);
            double t=.5*(1+cos(a)),w=.125+.875*t,wx=-.875*pi*sin(a)/c,d=0;
            for(int k=0;k<l;k++)d+=.25*norm(A[path[k]]-A[path[k+1]])/l;
            double W=w+(1-w)*t*d;
            double B=block(e).hop(state[e],clamp((W-.125)/.875,0.,1.))/quanta;
            maxB=max(maxB,B);
            // Do not accumulate a second kick into the cached force.
            double F=-B*wx*(1+(1-2*t)*d);
            for(int k=0;k<l;k++){
                int a=path[k],b=path[k+1];
                double f=(1-w)*t*B*.5/l*imag(conj(A[a])*A[b]);
                P[relative+a]+=.5*dt*f;P[relative+b]-=.5*dt*f;
            }
            double v=q.v;
            q.v+=.5*dt*q.inv*(F+(visible?q.F:0));
            if(v<0&&q.v>=0)q.turn++;
        }
    }
    void geometry(){
        for(int e=0;e<m;e++){
            auto &q=u[e];
            if(q.side){q.w=q.side>0?.125:1.;continue;}
            auto z=L[e];
            double t=.5*(1+cos(.5*pi*(sqrt(1+8*q.x)-1))),d=0;
            int i=z.i;
            for(int k=0;k<z.l;k++){
                int j=k==z.l-1?z.j:site[n+3*(z.start+k-n)];
                d+=.25*norm(A[i]-A[j])/z.l;i=j;
            }
            q.w=.125+.875*t*(1+(1-t)*d);
        }
    }
    void all(double t,bool signal){
        if(signal)force(true);
        else heat_force();
        wall(t);
    }
    void evolve(double t,bool signal){
        auto kickAll=[&](double time){
            quantum(signal);recoil(time,.5*dt);
            for(int j=(signal?0:relative);j<N;j++)P[j]-=.5*dt*K[j];
            for(int j=0;j<n;j++)cell=max(cell,abs(P[relative+j])/h[j]);
        };
        kickAll(t);
        for(int j=(signal?0:relative);j<N;j++)p[j]+=dt*P[j]*inv[j];
        contacts(t);
        all(t+dt,signal);kickAll(t+dt);
    }
    void runQ(string name,int stop,int T){
        ofstream out(name+".txt"),y(name+".y",ios::binary);out<<setprecision(17);
        bool signal=T>0;
        double work=0;
        auto area=[&](double t){t/=T;return t-sin(2*pi*t)/(2*pi);};
        auto push=[&](double t,double scale){
            double base=V;
            for(int i=0;i<N;i++)p[i]+=scale*amp*drive[i];
            all(t,true);work+=V-base;
        };
        auto report=[&](int j){
            geometry();double eq=spinEnergy()-cost;
            auto [heat21,x,y]=heat();double Em=pilot(),energy=eq+Em+potential+(signal?wave():heat21)-work;
            out<<j<<" "<<energy<<" "<<work<<" "<<cell<<" "<<maxB<<" "<<peakActual<<" "<<peakB<<" "<<maxNorm
               <<" "<<Em<<" "<<eq<<" "<<potential<<" "<<heat21<<" "<<x<<" "<<cost;
            for(int v:counts())out<<" "<<v;
            out<<endl;
        };
        all(0,signal);report(0);
        for(int k=0;k<stop*sub;k++){
            double t=k*dt;
            if(k<T*sub)push(t,area((k+.5)*dt)-area(t));
            evolve(t,signal);
            if(k<T*sub)push(t+dt,area(t+dt)-area((k+.5)*dt));
            if((k+1)%sub==0){
                int j=(k+1)/sub;
                if(signal&&j>T)y.write((const char*)readout(),8*n);
                report(j);
            }
        }
    }
};
template<int R>void trial(char** v){
    Spins<R> a(v[1],stoi(v[3]),stoi(v[4]),v[5],stoi(v[6]));a.runQ(v[2],stoi(v[7]),stoi(v[8]));
}
#ifndef TIMING_CHECK
int main(int argc,char**v){
    assert(argc==10);
    if(stoi(v[9])==6)trial<6>(v);
    else {assert(stoi(v[9])==12);trial<12>(v);}
}
#endif
