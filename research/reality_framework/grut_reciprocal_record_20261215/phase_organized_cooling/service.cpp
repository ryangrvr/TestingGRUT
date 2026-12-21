// Restricted service on a complete grown network. All stages and emitters live in rotor cells.
#define GRUT_ROTOR
#include "../collective_backreaction/collective.cpp"
#include <complex>
using C=complex<double>;
struct Source {int i,a,b; double I,coef;};
struct Lock {int a,b;double k;};
struct Service:World{
    int nch;
    vector<int> host,D,channel_host,site,full,lastlow,emid;
    vector<Source> sources;
    vector<Lock> locks;
    Vec mult,weight,stage,lift,launch,signal,delta,grad,spin,vel,energy,B;
    vector<C> phases,z,g,rel;
    double peak=0,peakB=0,pointB=0,amp,initial,eta;
    char arm;
    Service(string f,int sub,char mode,double heat):World(f,sub,"slots"),arm(mode){
        ifstream(f+"/drive")>>amp;
        vector<int> endpoints=readfile<int>(f+"/host",N-n);
        D=readfile<int>(f+"/depth",n);Vec signs=readfile<double>(f+"/signs",n);
        nch=N;int M=nch-n;N=n+3*M;int next=N;
        eta=(mode=='C'||mode=='S'||mode=='R'?1/sqrt(5.):1.)/8;
        if(mode=='Q')eta=0;
        Vec unit(n),remain(n);vector<int> count(n);
        for(int i:endpoints)count[i]++;
        for(int i=0;i<n;i++)if(D[i]>=21)N+=(int(2*freebank[i])-3*count[i])%2?2:1;
        host.resize(N);mult.assign(N,1);weight.resize(N);lift.resize(N);stage.resize(N);
        site.resize(n);channel_host.resize(nch);emid.assign(n,-1);
        for(int i=0;i<n;i++){
            double cells=2*freebank[i],d=60-cells;
            unit[i]=6/d*cells/(54.*54.);
            mult[i]=cells-3*count[i];remain[i]=cells;host[i]=channel_host[i]=i;lift[i]=1;
        }
        for(auto line:L){
            double f=line.l/9.,b=sqrt((1/f-1)/2);
            for(int j=line.start;j<line.start+line.l-1;j++){
                int i=endpoints[j-n],a=n+3*(j-n);channel_host[j]=i;
                remain[i]-=f;
                stage[a]=1;stage[a+1]=b;stage[a+2]=-b;
                for(int k=a;k<a+3;k++){host[k]=i;lift[k]=1-f*stage[k];}
            }
        }
        P.assign(N,0);p.assign(N,0);K.assign(N,0);inv.resize(N);launch.resize(N);
        for(int i=0;i<n;i++)if(D[i]>=21){
            int h=int(mult[i])/2;
            int a=i,b=next++;
            if(int(mult[i])%2){mult[i]=1;a=next++;}
            assert(h>=2);
            mult[a]=mult[b]=h;host[b]=host[a]=i;lift[a]=lift[b]=1;
            double I=unit[i]*h/2;
            double detuning=(mode=='C'||mode=='G'?1:mode=='R'?-1:0)*(D[i]-21)/56.;
            double w2=(1+4*pow(sin(pi/8),2))*pow(1+detuning,2);
            P[a]=(mode=='L'?1:signs[i])*sqrt(2*I*heat);
            P[b]=-P[a];
            emid[i]=sources.size();sources.push_back({i,a,b,I,I*w2});
        }
        assert(next==N);
        for(int j=0;j<N;j++){
            int i=host[j];assert(mult[j]>0);
            inv[j]=1/(unit[i]*mult[j]);weight[j]=mult[j]*lift[j]/remain[i];
            launch[j]=lift[j]*bell[i];
        }
        for(auto v:sources){weight[v.a]+=eta;weight[v.b]-=eta;}
        for(auto [i,j,k]:edge)if(D[i]>=21&&D[j]>=21){
            int a=emid[i],b=emid[j];
            double J=(mode=='A'||mode=='Q'||mode=='L')?0:.25*sqrt(sources[a].I*sources[b].I);
            locks.push_back({a,b,J});
        }
        int r=sources.size();
        rel.resize(r);grad.resize(r);delta.resize(r);vel.resize(r);spin.resize(r);
        phases.resize(N);z.resize(nch);g.resize(nch);signal.resize(n);energy.resize(n);
        B.resize(m);full.resize(m);lastlow.resize(m);initial=heat*r;
        force(true);
    }
    void force(bool record) override{
        fill(g.begin(),g.end(),C());
        for(int j=0;j<N;j++)phases[j]=C(cos(p[j]),sin(p[j]));
        for(int i=0;i<n;i++)z[i]=weight[i]*phases[i];
        for(int j=n;j<N;j++)z[host[j]]+=weight[j]*phases[j];
        for(int j=n;j<nch;j++){
            int a=n+3*(j-n);
            z[j]=phases[a]+stage[a+1]*(phases[a+1]-phases[a+2]);
        }
        for(int k=0;k<raw;k++){
            auto [a,b,d]=edge[k];C h=z[a]-z[b];g[a]+=h;g[b]-=h;
        }
        pointB=0;
        for(int e=0;e<m;e++){
            auto [i,j,l,start]=L[e];Pilot &q=u[e];
            double w=q.side>0?.125:1.,wx=0;
            if(!q.side){
                double r=sqrt(1+8*q.x),a=.5*pi*(r-1);
                w=.5625+.4375*cos(a);wx=-.875*pi*sin(a)/r;
            }
            q.w=w;int a=i;double S=0;
            for(int k=0;k<l;k++){
                int b=k==l-1?j:start+k;
                C h=z[a]-z[b];S+=norm(h);h*=l*w;g[a]+=h;g[b]-=h;a=b;
            }
            C h=z[i]-z[j];B[e]=.5*max(0.,l*S-norm(h));q.F=-wx*B[e];
            if(record){
                q.peak=max(q.peak,B[e]);q.peakE=max(q.peakE,w*B[e]);
                pointB=max(pointB,B[e]);
            }
            h*=1-w;g[i]+=h;g[j]-=h;
        }
        peakB=max(peakB,pointB);
        for(int i=0;i<N;i++)K[i]=weight[i]*imag(conj(phases[i])*g[host[i]]);
        for(int j=n;j<nch;j++){
            int a=n+3*(j-n);
            for(int k=a;k<a+3;k++)K[k]+=stage[k]*imag(conj(phases[k])*g[j]);
        }
        for(int k=0;k<int(sources.size());k++){
            auto v=sources[k];rel[k]=phases[v.a]*conj(phases[v.b]);grad[k]=v.coef*imag(rel[k]);
        }
        for(auto [a,b,k]:locks){
            double f=k*imag(rel[a]*conj(rel[b]));grad[a]+=f;grad[b]-=f;
        }
        for(int k=0;k<int(sources.size());k++){
            auto v=sources[k];K[v.a]+=grad[k];K[v.b]-=grad[k];
        }
    }
    void kick(double h) override{
        World::kick(h);
        for(int j=0;j<N;j++)peak=max(peak,abs(P[j])/mult[j]);
    }
    const double* readout() override{
        copy_n(K.begin(),n,signal.begin());
        for(int j=n;j<N;j++)signal[host[j]]+=lift[j]*K[j];
        return signal.data();
    }
    void advance(int tick){
        step(tick*dt);
        for(int j=0;j<m;j++)if(u[j].side==1 && u[j].lower>lastlow[j]){
            full[j]++;lastlow[j]=u[j].lower;
        }
    }
    void branch(int tick,ostream &zout){
        Service r=*this;
        auto area=[](double t){t/=5;return t-sin(2*pi*t)/(2*pi);};
        for(int k=0;k<17*sub;k++){
            if(k<5*sub){
                double f=amp*(area((k+.5)*dt)-area(k*dt));
                for(int i=0;i<N;i++)r.p[i]+=f*r.launch[i];
                r.force(false);
            }
            r.advance(tick+k);
            if(k<5*sub){
                double f=amp*(area((k+1)*dt)-area((k+.5)*dt));
                for(int i=0;i<N;i++)r.p[i]+=f*r.launch[i];
                r.force(false);
            }
            if(k>=5*sub&&(k+1)%sub==0)zout.write((const char*)r.readout(),n*sizeof(double));
        }
    }
    void read(int t,ostream &o,ostream &masks){
        fill(energy.begin(),energy.end(),0.);
        long double charge=0;
        for(int i=0;i<N;i++){energy[host[i]]+=.5*inv[i]*P[i]*P[i];charge+=P[i];}
        double Eem=0,Es=0,En=0;C ph=0;int nz=0;
        vector<C> spinor(sources.size());
        for(int k=0;k<int(sources.size());k++){
            auto s=sources[k];double d=inv[s.a]*P[s.a]-inv[s.b]*P[s.b];
            double V=s.coef*(1-rel[k].real());
            Eem+=V+.5*s.I*d*d;energy[s.i]+=V;
            C arg(d,sqrt(s.coef/s.I)*imag(rel[k]));
            if(abs(arg)>1.e-10){spinor[k]=arg/abs(arg);ph+=spinor[k];nz++;}
        }
        for(auto [a,b,k]:locks){
            double V=.5*k*(1-real(rel[a]*conj(rel[b])));
            energy[sources[a].i]+=V;energy[sources[b].i]+=V;
            Es+=2*V;En+=real(spinor[a]*conj(spinor[b]));
        }
        auto spring=[&](int a,int b,double k){
            double v=.25*k*norm(z[a]-z[b]);energy[channel_host[a]]+=v;energy[channel_host[b]]+=v;
        };
        for(int k=0;k<raw;k++)spring(edge[k][0],edge[k][1],1);
        int turned=0,miss=0,delay=0,away=0,below=0,done=0;
        long long trips=0;Vec pos(m);double avg=0;
        for(int e=0;e<m;e++){
            auto [i,j,l,start]=L[e];auto &q=u[e];int a=i;
            for(int k=0;k<l;k++){
                int b=k==l-1?j:start+k;spring(a,b,l*q.w);a=b;
            }
            spring(i,j,1-q.w);
            turned+=q.turn>0;miss+=q.topmiss>0;delay+=q.blocked>0;
            away+=q.side!=1;below+=q.lower>0;done+=full[e]>=5;trips+=full[e];
            pos[e]=q.x;avg+=B[e];
        }
        masks.write((char*)pos.data(),m*sizeof(double));
        long double sum=0,out=0,out12=0;double rms=0;
        for(int i=0;i<n;i++){
            sum+=energy[i];if(D[i]<21)out+=energy[i];else rms+=norm(z[i]-C(1));
            if(D[i]<12)out12+=energy[i];
        }
        double W=pilot();
        o<<t<<" "<<sum+W-initial<<" "<<charge<<" "<<out<<" "<<out12<<" "<<W<<" "<<Eem<<" "<<Es
         <<" "<<sqrt(rms/sources.size())<<" "<<peak<<" "<<peakB<<" "<<pointB<<" "<<avg/m
         <<" "<<turned<<" "<<miss<<" "<<delay<<" "<<away<<" "<<below<<" "<<done<<" "<<trips
         <<" "<<(nz?abs(ph)/nz:0)<<" "<<En/locks.size()<<" "<<*min_element(full.begin(),full.end())<<endl;
        peakB=0;
    }
    void experiment(string base,int length,bool back){
        last=length;Snap snap={p,P,u};ofstream data(base+".txt"),masks(base+".x",ios::binary),obs(base+".y",ios::binary);
        data<<setprecision(17);
        for(int j=0;j<=length;j++){
            read(j,data,masks);
            if(j+17<=length&&(j==0||j==864))branch(j*sub,obs);
            if((j>=6&&j<=17)||(j>=870&&j<=881))obs.write((const char*)readout(),n*sizeof(double));
            if(j<length)for(int k=0;k<sub;k++)advance(j*sub+k);
        }
        ofstream q(base+".events");q<<setprecision(17);
        for(int e=0;e<m;e++){
            auto &a=u[e];
            q<<e<<" "<<a.departures<<" "<<full[e]<<" "<<a.turn<<" "<<a.topmiss<<" "<<a.blocked
             <<" "<<a.peak<<" "<<a.work<<" "<<a.margin<<" "<<a.side<<'\n';
        }
        ofstream r(base+".rev");r<<setprecision(17);
        if(back)reverse_test(0,sub*length,snap,r);
    }
};
#ifndef PC_CHECK
int main(int argc,char**argv){
    assert(argc==8);Service w(argv[1],stoi(argv[3]),argv[4][0],stod(argv[5]));
    w.experiment(argv[2],stoi(argv[6]),stoi(argv[7]));
}
#endif
