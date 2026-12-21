#pragma once
#define EVEN_CHECK
#include "../phase_organized_cooling/parity.cpp"
#include <numeric>
#include <type_traits>
// In the high chamber, (next-time)*v is remaining unfolded length.
// The envelope is smooth at the mirror and has zero value and slope at passage.
struct Converter:Even{
    static constexpr double length=37./6;
    double gain,potential=0,flux=0,flux12=0,cell=0,initialWork=0,seatWork=0,waitWork=0;
    double dwell=1e30,slow=1e30,net=0,posWork=0,negWork=0;
    vector<int> number,below,rounds,cut,cut12;
    Vec enter,wallF,fi,fj,vel;
    bool even,closed=false;
    Converter(string dir,int sub,int b,double g,bool symmetric=false):
        Even(dir,sub,0,b,0),gain(g),number(m),below(m),rounds(m),enter(m,-1),
        wallF(m),fi(m),fj(m),vel(n),even(symmetric){
        law=3;
        for(int k=0;k<original;k++){
            auto [i,j,d]=edge[k];
            if((depth[i]<21)!=(depth[j]<21))cut.push_back(k);
            if((depth[i]<12)!=(depth[j]<12))cut12.push_back(k);
        }
    }
    void wall(double time){
        potential=0;
        for(int e=0;e<m;e++)if(u[e].side==1){
            auto &q=u[e];auto [i,j,l,start]=L[e];
            double r=(q.next-time)*q.v;
            assert(r>=-1e-7 && r<=length+1e-7);
            double a=pi*r/length,s=sin(a),c=cos(a),z=gain*s*s;
            double val=imag(A[i])-imag(A[j]);
            fi[e]=-z*real(A[i]);fj[e]=z*real(A[j]);
            if(even){
                val=2*(imag(A[i])*imag(A[i])+imag(A[j])*imag(A[j]));
                fi[e]*=4*imag(A[i]);fj[e]*=-4*imag(A[j]);
            }
            potential+=z*val;
            K[relative+i]-=fi[e];K[relative+j]-=fj[e];
            wallF[e]=gain*(2*pi/length)*s*c*val;
        }
    }
    // The recoil changes the time of impact. Preserve the position through each kick.
    void recoil(double time,double step){
        for(int e=0;e<m;e++)if(u[e].side==1){
            auto &q=u[e];
            double before=q.v;
            q.v+=step*wallF[e]*q.inv;
            assert(q.v>0);slow=min(slow,q.v);
            if(q.v!=before)q.next=time+(q.next-time)*before/q.v;
        }
    }
    void contacts(double time){
        if(fixed)return;
        for(int e=0;e<m;e++)if(u[e].side==1 && u[e].next<=time+dt){
            if(enter[e]>=0)rounds[e]++;
            if(closed){
                u[e].next+=flight(u[e]);
            }
        }
        fly(time);
        for(int e=0;e<m;e++){
            auto &q=u[e];
            if(q.side!=1 && enter[e]>=0){
                dwell=min(dwell,q.next-enter[e]);
                enter[e]=-1;
            }
            if(q.side==1&&q.lower>below[e]){
                number[e]++;below[e]=q.lower;rounds[e]=0;
                enter[e]=q.next-flight(q);
            }
        }
    }
    double current(const vector<int>& ids,int d)const{
        double sum=0;
        for(int k:ids){
            auto [i,j,a]=edge[k];
            double f=J[k]*imag(conj(A[i])*A[j]);
            sum+=(depth[i]<d?.5:-.5)*f*(vel[i]+vel[j]);
        }
        return sum;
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
        for(int e=0;e<m;e++)if(u[e].side==1){
            auto &l=L[e];double d=hstep*(fi[e]*vel[l.i]+fj[e]*vel[l.j]);
            net+=d;posWork+=max(d,0.);negWork+=min(d,0.);
            if(!number[e])initialWork+=d;
            else if(rounds[e]==0)seatWork+=d;
            else waitWork+=d;
        }
    }
    void thermalstep(double t){
        kickHeat(t,.5*dt);
        for(int i=relative;i<N;i++)p[i]+=dt*P[i]*inv[i];
        contacts(t);
        heat_force();wall(t+dt);
        kickHeat(t+dt,.5*dt);
    }
    template<class T>void save(ofstream& f,const vector<T>& v){
        f.write((const char*)v.data(),v.size()*sizeof(T));
    }
    template<class T>void restore(ifstream& f,vector<T>& v){
        f.read((char*)v.data(),v.size()*sizeof(T));assert(f);
    }
    void snapshot(string file){
        static_assert(is_trivially_copyable_v<Pilot>);
        ofstream f(file,ios::binary);save(f,p);save(f,P);save(f,u);save(f,below);save(f,number);save(f,enter);save(f,rounds);
    }
    void receive(string file){
        ifstream f(file,ios::binary);restore(f,p);restore(f,P);restore(f,u);restore(f,below);restore(f,number);restore(f,enter);restore(f,rounds);
    }
    array<int,6> counts(){
        int turns=0,miss=0,total=0,ok=0,away=0;
        for(int e=0;e<m;e++){
            turns+=u[e].turn>0;miss+=u[e].topmiss>0;total+=number[e];ok+=number[e]>=5;away+=u[e].side!=1;
        }
        return {turns,miss,total,ok,*min_element(number.begin(),number.end()),away};
    }
    array<double,3> heat(){
        Vec en(n);
        for(int i=0;i<n;i++){
            int k=relative+i;
            en[i]=.5*P[k]*P[k]/I[i]+I[i]*.5*freq2*norm(A[i]-C(1));
        }
        for(int k=0;k<original;k++){
            auto [i,j,d]=edge[k];double e=.25*J[k]*norm(A[i]-A[j]);en[i]+=e;en[j]+=e;
        }
        long double E=0,r=0,q=0;
        for(int i=0;i<n;i++){E+=en[i];if(depth[i]<21)r+=en[i];if(depth[i]<12)q+=en[i];}
        return {double(E),double(r),double(q)};
    }
    void diagnostics(ostream &out,int t){
        auto [E,r,q]=heat();double W=pilot();
        out<<t<<" "<<E<<" "<<r<<" "<<q<<" "<<flux<<" "<<flux12<<" "<<W<<" "<<potential<<" "<<E+W+potential<<" "<<net
           <<" "<<initialWork<<" "<<seatWork<<" "<<waitWork<<" "<<posWork<<" "<<negWork<<" "<<cell;
        for(int a:counts())out<<" "<<a;
        out<<" "<<(dwell<1.e20?dwell:-1)<<" "<<(slow<1.e20?slow:-1)<<endl;
    }
    void runHeat(string file,int tmax,bool reverse){
        ofstream out(file+".txt");out<<setprecision(17);
        auto initial=u;
        heat_force();wall(0);
        for(int j=0;j<=tmax;j++){
            if(j==849)snapshot(file+".state");
            diagnostics(out,j);
            if(j<tmax)for(int k=0;k<sub;k++)thermalstep((j*sub+k)*dt);
        }
        if(reverse){
            rev=true;last=tmax;
            for(double &v:P)v=-v;
            for(auto &q:u){
                if(q.side)q.next=last+flight(q)-(q.next-last);
                else q.v=-q.v;
            }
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
    }
};
