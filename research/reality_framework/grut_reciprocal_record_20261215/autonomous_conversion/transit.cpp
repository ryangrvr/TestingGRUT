// Control for ordinary waiting, TRANSIT.md. A flat section of length 3 lies between the ramp and
// the upper aperture. side==2 marks the section. There q.v is the positive speed, up[e] is the
// direction and q.next is the time at which the far end is reached. The coupling acts only here.
#include "converter.hpp"
struct Transit:Converter{
    static constexpr double span=3;
    vector<int> up;
    Vec top;
    double firstWork=0,upWork=0,downWork=0,seated=1e30;
    Transit(string dir,int sub,int b,double g):Converter(dir,sub,b,g),up(m),top(m,-1){}
    void wall(double time){
        potential=0;
        for(int e=0;e<m;e++)if(u[e].side==2){
            auto &q=u[e];auto [i,j,l,start]=L[e];
            double r=(q.next-time)*q.v;
            assert(r>=-1e-7 && r<=span+1e-7);
            double a=pi*r/span,s=sin(a),c=cos(a),z=gain*s*s;
            double val=imag(A[i])-imag(A[j]);
            fi[e]=-z*real(A[i]);fj[e]=z*real(A[j]);
            potential+=z*val;
            K[relative+i]-=fi[e];K[relative+j]-=fj[e];
            wallF[e]=gain*(2*pi/span)*s*c*val;
        }
    }
    void recoil(double time,double step){
        for(int e=0;e<m;e++)if(u[e].side==2){
            auto &q=u[e];
            double before=q.v;
            q.v+=step*wallF[e]*q.inv;
            assert(q.v>0);slow=min(slow,q.v);
            if(q.v!=before)q.next=time+(q.next-time)*before/q.v;
        }
    }
    void contacts(double t){
        if(fixed)return;
        double end=t+dt;
        for(int e=0;e<m;e++){
            auto &q=u[e];
            if(q.side){if(q.next<=end)heap.push({q.next,e,q.side<0?-1:1});}
            else ramp(e,t,dt,end);
        }
        while(!heap.empty()){
            auto [s,e,side]=heap.top();heap.pop();auto &q=u[e];events++;
            auto passage=[&](int dir){
                q.side=2;up[e]=dir;q.x=1;q.v=abs(q.v);q.next=s+span/q.v;
                if(q.next<=end)heap.push({q.next,e,1});
            };
            auto descend=[&](double x,int sign){
                q.side=0;q.x=x;q.v=sign*abs(q.v);ramp(e,s,end-s,end);
            };
            auto stay=[&](){
                q.v=abs(q.v);q.next=s+flight(q);
                if(q.next<=end)heap.push({q.next,e,q.side<0?-1:1});
            };
            // The two ends of the section away from the aperture carry no test.
            if(side>0&&q.side==0){top[e]=s;passage(1);continue;}
            if(side>0&&q.side==2&&!up[e]){
                if(top[e]>=0)seated=min(seated,s-top[e]);
                descend(1,-1);continue;
            }
            double phase=(rev?2*last-s:s)-q.origin+(side<0?.5*q.T:0);
            double offset=abs(remainder(phase,q.T))/q.T;
            bool hand=offset<1./36;
            q.margin=min(q.margin,abs(offset-1./36));
            bool open=hand&&(side>0||witness(e));
            if(hand&&!open)q.blocked++;
            if(side>0){
                if(q.side==1){
                    if(open&&!closed){
                        q.departures++;if(q.first<0)q.first=s;
                        if(enter[e]>=0)dwell=min(dwell,s-enter[e]);
                        enter[e]=-1;passage(0);
                    }else stay();
                }else if(open){
                    if(q.back<0)q.back=s;
                    if(q.lower>below[e]){number[e]++;below[e]=q.lower;enter[e]=s;}
                    q.side=1;stay();
                }else{q.topmiss++;passage(0);}
            }else if(q.side?open:!open)descend(0,1);
            else{q.side=-1;q.x=0;stay();}
        }
    }
    void kickHeat(double t,double hstep){
        recoil(t,hstep);
        for(int i=0;i<n;i++){
            int k=relative+i;
            vel[i]=(P[k]-.5*hstep*K[k])*inv[k];
            P[k]-=hstep*K[k];
            cell=max(cell,abs(P[k])/h[i]);
        }
        flux+=hstep*current(cut,21);flux12+=hstep*current(cut12,12);
        for(int e=0;e<m;e++)if(u[e].side==2){
            auto &l=L[e];double d=hstep*(fi[e]*vel[l.i]+fj[e]*vel[l.j]);
            net+=d;posWork+=max(d,0.);negWork+=min(d,0.);
            if(up[e])upWork+=d;
            else if(!u[e].lower)firstWork+=d;
            else downWork+=d;
        }
    }
    void thermalstep(double t){
        kickHeat(t,.5*dt);
        for(int i=relative;i<N;i++)p[i]+=dt*P[i]*inv[i];
        contacts(t);
        heat_force();wall(t+dt);
        kickHeat(t+dt,.5*dt);
    }
    void diagnostics(ostream &out,int t){
        auto [E,r,q]=heat();double W=pilot();
        out<<t<<" "<<E<<" "<<r<<" "<<q<<" "<<flux<<" "<<flux12<<" "<<W<<" "<<potential<<" "<<E+W+potential<<" "<<net
           <<" "<<firstWork<<" "<<upWork<<" "<<downWork<<" "<<posWork<<" "<<negWork<<" "<<cell;
        for(int a:counts())out<<" "<<a;
        out<<" "<<(dwell<1.e20?dwell:-1)<<" "<<(slow<1.e20?slow:-1)<<" "<<(seated<1.e20?seated:-1)<<endl;
    }
    void turnback(){
        for(double &v:P)v=-v;
        for(int e=0;e<m;e++){
            auto &q=u[e];
            if(q.side==2){q.next=last+span/q.v-(q.next-last);up[e]=!up[e];}
            else if(q.side)q.next=last+flight(q)-(q.next-last);
            else q.v=-q.v;
        }
    }
    void runHeat(string file,int tmax,bool reverse){
        ofstream out(file+".txt");out<<setprecision(17);
        auto initial=u;
        heat_force();wall(0);
        for(int j=0;j<=tmax;j++){
            diagnostics(out,j);
            if(j<tmax)for(int k=0;k<sub;k++)thermalstep((j*sub+k)*dt);
        }
        if(!reverse)return;
        rev=true;last=tmax;turnback();
        heat_force();wall(last);
        for(int k=0;k<tmax*sub;k++)thermalstep(last+k*dt);
        double dp=0,dP=0,dx=0,dv=0,ds=0;int mismatch=0;
        for(int i=relative;i<N;i++){dp=max(dp,abs(p[i]));dP=max(dP,abs(P[i]));}
        for(int e=0;e<m;e++){
            auto &q=u[e];auto &r=initial[e];
            mismatch+=q.side!=r.side;
            dx=max(dx,abs(q.x-r.x));dv=max(dv,abs(q.v-r.v));
            if(q.side)ds=max(ds,abs(flight(q)-(q.next-2*last)-r.next));
        }
        ofstream f(file+".rev");f<<setprecision(17)<<mismatch<<" "<<dp<<" "<<dP<<" "<<dx<<" "<<dv<<" "<<ds<<endl;
    }
    void all(double t,bool sample){
        force(sample);if(gain){wall(t);V+=potential;}
    }
    void advance(double t){
        kick(.5*dt);if(gain)recoil(t,.5*dt);
        for(int i=0;i<N;i++)p[i]+=dt*P[i]*inv[i];
        contacts(t);all(t+dt,true);
        kick(.5*dt);if(gain)recoil(t+dt,.5*dt);
    }
    // Launch at time zero. Columns and readings follow pulse.cpp.
    void probe(string dest,int duration){
        auto area=[&](double t){t/=duration;return t-sin(2*pi*t)/(2*pi);};
        double work=0;
        auto push=[&](double v,double time){
            double a=V;
            for(int i=0;i<N;i++)p[i]+=v*amp*drive[i];
            all(time,false);work+=V-a;
        };
        all(0,true);double ref=wave()+pilot();
        ofstream f(dest+".txt"),y(dest+".y",ios::binary);
        f<<setprecision(17);
        vector<int> touched(m);
        for(int k=0;k<(duration+12)*sub;k++){
            double t=k*dt;
            if(k<duration*sub)push(area((k+.5)*dt)-area(k*dt),t);
            advance(t);
            if(k<duration*sub)push(area((k+1)*dt)-area((k+.5)*dt),t+dt);
            if((k+1)%sub==0){
                int j=(k+1)/sub;
                if(j>duration)y.write((char*)readout(),n*sizeof(double));
                long double total=0;for(int i=0;i<relative;i++)total+=P[i];
                f<<j<<" "<<wave()+pilot()-ref-work<<" "<<work<<" "<<peakB<<" "<<peak<<" "<<total;
                for(int q:counts())f<<" "<<q;
                f<<" "<<accumulate(touched.begin(),touched.end(),0)<<" "<<counts()[2]<<" "<<transferred<<endl;
            }
            for(int e=0;e<m;e++)if(!u[e].side)touched[e]=1;
        }
    }
    // Local spreading. Kick the deepest pair with the sign of the coupling, then no pilot acts.
    void pair(string file,int tmax){
        int best=0;
        auto low=[&](int e){return min(depth[L[e].i],depth[L[e].j]);};
        for(int e=1;e<m;e++)if(low(e)>low(best))best=e;
        int a=L[best].i,b=L[best].j;
        vector<int> dist(n,1<<20),todo{a,b};dist[a]=dist[b]=0;
        vector<vector<int>> near(n);
        for(int k=0;k<original;k++){near[edge[k][0]].push_back(edge[k][1]);near[edge[k][1]].push_back(edge[k][0]);}
        for(size_t k=0;k<todo.size();k++)for(int j:near[todo[k]])if(dist[j]>dist[todo[k]]+1){dist[j]=dist[todo[k]]+1;todo.push_back(j);}
        P[relative+a]=-1e-4*sqrt(I[a]);P[relative+b]=1e-4*sqrt(I[b]);
        heat_force();
        ofstream f(file+".txt");f<<setprecision(17);
        for(int t=0;t<=tmax;t++){
            Vec en(n);
            for(int i=0;i<n;i++){int k=relative+i;en[i]=.5*P[k]*P[k]/I[i]+I[i]*.5*freq2*norm(A[i]-C(1));}
            for(int k=0;k<original;k++){auto [i,j,d]=edge[k];double e=.25*J[k]*norm(A[i]-A[j]);en[i]+=e;en[j]+=e;}
            double E=0,on=0,near2=0,near4=0,out=0;
            for(int i=0;i<n;i++){
                E+=en[i];if(!dist[i])on+=en[i];if(dist[i]<=2)near2+=en[i];if(dist[i]<=4)near4+=en[i];if(depth[i]<21)out+=en[i];
            }
            f<<t<<" "<<E<<" "<<on/E<<" "<<near2/E<<" "<<near4/E<<" "<<out/E<<" "<<best<<" "<<low(best)<<endl;
            for(int k=0;k<sub&&t<tmax;k++){
                for(int i=relative;i<N;i++){P[i]-=.5*dt*K[i];p[i]+=dt*P[i]*inv[i];}
                heat_force();
                for(int i=relative;i<N;i++)P[i]-=.5*dt*K[i];
            }
        }
    }
};
int main(int argc,char**v){
    assert(argc==8);
    string mode=v[7];Transit a(v[1],stoi(v[3]),stoi(v[4]),stod(v[5]));
    a.closed=mode=="closed";
    int t=stoi(v[6]);
    if(mode=="pulse")a.probe(v[2],t);
    else if(mode=="pair")a.pair(v[2],t);
    else a.runHeat(v[2],t,mode=="reverse");
}
