#pragma once
// A pilot, its hand and the spins on its path as one conservative system.
//   H = p^2/2m + ramp + H_spin(x) + J^2/2I + kappa w(z) cos(18 phi) + g W(y) (sin psi_i - sin psi_j)
// The hand is the parent's free rotor, now with finite inertia, so it recoils. w is a smooth bump
// just inside each aperture. A late pilot is pushed on by its hand, an early one is held back, and
// the hand pays or keeps the difference. The gates are the parent's. Nothing is measured or reset.
#define TIMING_CHECK
#include "../autonomous_conversion/quantum.cpp"
struct Parts{double length,wide;};  // lower chamber, per path length: unfolded length, added half-width
template<int R>struct Wheel:Spins<R>{
    using B=Spins<R>;
    using B::u;using B::m;using B::n;using B::raw;using B::edge;using B::dt;using B::heap;using B::P;using B::p;using B::L;
    using B::N;using B::relative;using B::inv;using B::ramp;using B::witness;using B::state;using B::cost;
    static constexpr double tooth=1./6,upper=37./6;
    double kappa;int fine;Parts three,five;bool shut=false;
    Vec angle,J,Ih,start0,firstMiss,missEnergy;vector<int> trips,missTrip,misses,seen;
    // Every unused positive port already has a pilot and a hand. The hand's rotation may also hold
    // an equal share of its site's unspent formation balance: 1/4 per raw bond end, less 5/64 per port.
    Wheel(string dir,int sub,int n0,string file,int s,double k,double share,double g,Parts a,Parts b):
        B(dir,sub,n0,file,s),kappa(k),fine(k?8:1),three(a),five(b),angle(m),J(m),Ih(m),start0(m),
        firstMiss(m,-1),missEnergy(m),trips(m),missTrip(m,-1),misses(m),seen(m){
        this->gain=g;
        vector<int> deg(n),used(n);
        for(int a=0;a<n0;a++){deg[edge[a][0]]++;deg[edge[a][1]]++;used[edge[a][0]]++;}
        for(int e=0;e<m;e++){
            int i=edge[raw+e][0];double spare=3-used[i];assert(spare>=1);
            double left=.25*deg[i]-spare*5/64;assert(left>0);
            double E=1./64+share*left/spare,w=2*pi/u[e].T;
            start0[e]=E;J[e]=2*E/w;Ih[e]=2*E/(w*w);angle[e]=remainder(-w*u[e].origin,2*pi);
        }
    }
    const Parts& parts(int e)const{return L[e].l==3?three:five;}
    double span(int e)const{return u[e].side>0?upper:parts(e).length;}
    double stay(int e)const{return span(e)/abs(u[e].v);}
    double bump(int e,double t,double &slope)const{
        const auto &q=u[e];slope=0;
        double l=q.side>0?tooth:span(e),r=(q.next-t)*q.v,y=span(e)-r;
        bool in=y<l;if(!in&&r>=l)return 0;
        double a=pi*clamp(in?y:r,0.,l)/l,s=sin(a);
        slope=(in?1:-1)*(pi/l)*2*s*cos(a);return s*s;
    }
    void teeth(int e,double t,double step){
        auto &q=u[e];if(!q.side)return;
        double s,w=bump(e,t,s),c=18*angle[e],v=q.v;
        J[e]+=step*18*kappa*w*sin(c);
        q.v-=step*q.inv*kappa*s*cos(c);assert(q.v>0);
        q.next=t+(q.next-t)*v/q.v;
    }
    void contact(int e,int side,double s,double t,double end){
        auto &q=u[e];
        double offset=abs(remainder(angle[e]+J[e]/Ih[e]*(s-t)+(side<0?pi:0),2*pi))/(2*pi);
        double half=1./36+(side<0?parts(e).wide:0);
        bool hand=offset<half,open=hand&&(side>0||witness(e))&&!(shut&&side>0&&q.side==1);
        q.margin=min(q.margin,abs(offset-half));
        if(hand&&!open)q.blocked++;
        if(!q.side&&side>0){
            if(open){
                if(q.back<0)q.back=s;
                // The parent counts arrivals at the foot of the ramp. A trip is one of those and a return.
                if(q.lower>seen[e]){trips[e]++;seen[e]=q.lower;}
            }else{
                misses[e]++;
                if(firstMiss[e]<0){firstMiss[e]=s;missTrip[e]=trips[e];missEnergy[e]=.5*q.v*q.v/q.inv-9./16;}
            }
        }
        if(q.side==1&&open&&q.first<0)q.first=s;
        q.x=side>0?1:0;
        if(q.side?open:!open){q.side=0;q.v=-side*abs(q.v);ramp(e,s,end-s,end);}
        else{q.side=side;q.v=abs(q.v);q.next=s+stay(e);if(q.next<=end)heap.push({q.next,e,side});}
    }
    void move(double t){
        const double d=dt/fine;
        vector<int> act;  // the rest wait deep inside the upper chamber, clear of teeth and gate
        for(int e=0;e<m;e++){
            auto &q=u[e];double r=(q.next-t)*q.v;
            if(q.side==1&&upper-r>=tooth&&r-dt*q.v>=tooth)angle[e]=remainder(angle[e]+dt*J[e]/Ih[e],2*pi);
            else act.push_back(e);
        }
        for(int k=0;k<fine;k++){
            double a=t+k*d,end=t+(k+1)*d;
            if(kappa)for(int e:act)teeth(e,a,.5*d);
            for(int e:act){auto &q=u[e];if(!q.side)ramp(e,a,d,end);else if(q.next<=end)heap.push({q.next,e,q.side});}
            while(!heap.empty()){auto [s,e,side]=heap.top();heap.pop();contact(e,side,s,a,end);}
            for(int e:act)angle[e]=remainder(angle[e]+d*J[e]/Ih[e],2*pi);
            if(kappa)for(int e:act)teeth(e,end,.5*d);
        }
    }
    double hand(int e)const{return .5*J[e]*J[e]/Ih[e]-start0[e];}
    double pilot(int e)const{auto &q=u[e];return .5*(q.v*q.v/q.inv-q.x)-1./16;}
    double teethEnergy(double t)const{
        double E=0,s;for(int e=0;e<m;e++)if(u[e].side)E+=kappa*bump(e,t,s)*cos(18*angle[e]);return E;
    }
    void ready(double t){if(this->gain){this->heat_force();this->wall(t);}}
    void advance(double t){
        const bool heat=this->gain;
        this->quantum(false);
        if(heat){this->kickHeat(t,.5*dt);for(int i=relative;i<N;i++)p[i]+=dt*P[i]*inv[i];}
        move(t);
        if(heat){this->heat_force();this->wall(t+dt);this->kickHeat(t+dt,.5*dt);}
        this->quantum(false);
    }
    double spins(){this->geometry();return this->spinEnergy()-cost;}
    void turnback(double last){
        for(int e=0;e<m;e++){
            auto &q=u[e];J[e]=-J[e];
            if(q.side)q.next=last+stay(e)-(q.next-last);else q.v=-q.v;
            for(C &z:state[e])z=conj(z);
        }
        for(int i=relative;i<N;i++)P[i]=-P[i];
    }
};
