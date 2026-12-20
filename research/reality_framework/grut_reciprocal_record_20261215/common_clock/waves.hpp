#pragma once
#include "support.hpp"
// All momenta follow dot A = + dH/dE. Logical edges are the fixed
// coordinate system on each prefix. Flux uses the live physical basis.
struct Vec {
    double x[3]{};
    double &operator[](int i){return x[i];}
    double operator[](int i)const{return x[i];}
    double dot(const Vec &b)const{return x[0]*b[0]+x[1]*b[1]+x[2]*b[2];}
};
inline double sq(double x){return x*x;}
constexpr double invsqrt2=.7071067811865475244, inertia=1.7, gap=1.174171;
using State=vector<double>;
struct Field {
    int N,E,mode;
    double density;
    State x,d,tmp,k1,k2,k3,k4;
    vector<Vec> D,B,G,H;
    vector<double> live,div;
    Field(const Support &g,int m,int control):
        N(g.depth.size()),E(g.edges.size()),mode(control),density(m/9.),
        x(2*E+8*N),d(x),tmp(x),k1(x),k2(x),k3(x),k4(x),
        D(N),B(N),G(N),H(N),live(E),div(N) {}
    int slot(int i)const{return 2*E+8*i;}
    void inject(const Support &g) {
        assert(g.nf>0);
        const auto &f=g.faces.front();
        x[E+f.e]=x[E+f.r]=.18;
        x[E+f.f]=x[E+f.l]=-.18;
        x[f.e]=.095;
    }
    void material(const Support &g,const State &y) {
        fill_n(D.begin(),g.n,Vec{});
        fill_n(B.begin(),g.n,Vec{});
        copy_n(y.begin()+E,g.ne,live.begin());
        for(int i=0;i<g.nt;++i)if(g.tiles[i].on) {
            auto &q=g.tiles[i];live[q.r]+=live[q.f]-live[q.e];
        }
        for(int j=0;j<g.ne;++j) {
            auto &e=g.edges[j];D[e.a][e.axis]=live[j];
        }
        for(int j=0;j<g.nf;++j) {
            auto &f=g.faces[j];
            B[f.base][f.normal]=f.sign*(y[f.e]+y[f.r]-y[f.f]-y[f.l]);
        }
    }
    // Positive inverse spatial coframe. This returns q times the input
    // and accumulates the derivative of the quadratic form.
    static Vec spatial(Vec v,double a,double c,double w,double &ds,double &dt,double &energy) {
        double X=v[0]/a,Y=c*v[0]+a*v[1],Z=v[2];
        energy+=.5*w*(X*X+Y*Y+Z*Z);
        ds+=.5*invsqrt2*w*(X*X-Y*a*v[1]);
        dt+=invsqrt2*w*Y*v[0];
        return {{w*(X/a+c*Y),w*a*Y,w*Z}};
    }
    double rhs(const Support &g,const State &y,State &out) {
        fill(out.begin(),out.end(),0.);
        material(g,y);
        double energy=0.;
        for(int i=0;i<g.n;++i) {
            int j=slot(i);
            double r=y[j],h=y[j+1],s=y[j+2],t=y[j+3];
            double pr=y[j+4],ph=y[j+5],ps=y[j+6],pt=y[j+7];
            double u=exp(r),a=exp(-invsqrt2*s/2),c=invsqrt2*t;
            double e1=0,e2=0,ds=0,dt=0;
            Vec V=D[i];
            for(int l=0;l<3;++l)V[l]-=h*B[i][l];
            G[i]=spatial(V,a,c,1/u,ds,dt,e1);
            H[i]=spatial(B[i],a,c,u,ds,dt,e2);
            for(int l=0;l<3;++l)H[i][l]-=h*G[i][l];
            energy+=e1+e2+.5*(pr*pr+sq(u*ph))/density
                    +.5*density*(sq(u-1)+h*h)/u
                    +.5*((ps*ps+pt*pt)/inertia+inertia*gap*gap*(s*s+t*t));
            out[j]=pr/density;out[j+1]=u*u*ph/density;
            out[j+2]=ps/inertia;out[j+3]=pt/inertia;
            out[j+4]=e1-e2-sq(u*ph)/density-.5*density*(u-(1+h*h)/u);
            out[j+5]=G[i].dot(B[i])-density*h/u;
            out[j+6]=-ds-inertia*gap*gap*s;
            out[j+7]=-dt-inertia*gap*gap*t;
        }
        for(int id=0;id<g.ne;++id) {
            auto &e=g.edges[id];
            int i=slot(e.a),j=slot(e.dest);
            double w=e.dest==e.b?1.:.5;
            double diff=y[i]-y[j],z=exp(diff),dh=y[i+1]-y[j+1];
            double ch=exp(-y[i]-y[j]),common=.5*density*w;
            energy+=common*(sq(z-1)/z+dh*dh*ch);
            double grad=common*(z-1/z),cross=common*dh*dh*ch;
            out[i+4]+=cross-grad;out[j+4]+=cross+grad;
            double q=2*common*ch*dh;
            out[i+5]-=q;out[j+5]+=q;
            for(int a:{2,3}) {
                double delta=y[i+a]-y[j+a];
                energy+=.5*inertia*w*sq(delta);
                out[i+a+4]-=inertia*w*delta;out[j+a+4]+=inertia*w*delta;
            }
            out[id]=G[e.a][e.axis];
        }
        for(int i=0;i<g.nt;++i)if(g.tiles[i].on) {
            auto &q=g.tiles[i];
            out[q.e]-=out[q.r];out[q.f]+=out[q.r];
        }
        for(int j=0;j<g.nf;++j) {
            auto &f=g.faces[j];
            double m=f.sign*H[f.base][f.normal];
            out[E+f.e]-=m;out[E+f.f]+=m;
            out[E+f.l]+=m;out[E+f.r]-=m;
        }
#ifdef GRUT_COMPLETION
        // Added circulation term after eliminating the phase differences
        // at fixed total holonomy. The transition c_live=U c preserves it.
        if(mode!=3) for(const auto &ring:g.rings){
            if(abs(ring[0])>g.ne)break;
            double phi=0.,compliance=0.;
            for(int code:ring){
                int j=abs(code)-1;
                phi+=(code>0?1.:-1.)*y[j];
                compliance+=exp(-y[slot(g.edges[j].a)]);
            }
            double f=phi/compliance;
            energy+=.5*phi*f;
            for(int code:ring){
                int j=abs(code)-1,v=slot(g.edges[j].a);
                out[E+j]-=(code>0?f:-f);
                out[v+4]-=.5*f*f*exp(-y[v]);
            }
        }
#endif
        if(mode==1 || mode==2)for(int i=0;i<g.n;++i) {
            int j=slot(i)+(mode==1?2:0);
            out[j]=out[j+1]=out[j+4]=out[j+5]=0;
        }
        return energy;
    }
    double energy(const Support &g){return rhs(g,x,d);}
    double gauss(const Support &g,bool wrong=false) {
        material(g,x);
        fill_n(div.begin(),g.n,0.);
        for(int i=0;i<g.ne;++i) {
            auto &e=g.edges[i];double f=wrong?x[E+i]:live[i];
            div[e.a]-=f;div[e.dest]+=f;
        }
        double r=0;for(int i=0;i<g.n;++i)r=max(r,abs(div[i]));
        return r;
    }
    double nonuniform(const Support &g) const {
        double u=0,v=0,w=0;
        for(int i=0;i<g.n;++i){
            double s=x[slot(i)+2],t=x[slot(i)+3];u+=s;v+=t;w+=s*s+t*t;
        }
        return sqrt(max(0.,(w-(u*u+v*v)/g.n)/g.n));
    }
    void advance(const Support &g,double dt) {
        rhs(g,x,k1);
        for(size_t i=0;i<x.size();++i)tmp[i]=x[i]+.5*dt*k1[i];
        rhs(g,tmp,k2);
        for(size_t i=0;i<x.size();++i)tmp[i]=x[i]+.5*dt*k2[i];
        rhs(g,tmp,k3);
        for(size_t i=0;i<x.size();++i)tmp[i]=x[i]+dt*k3[i];
        rhs(g,tmp,k4);
        for(size_t i=0;i<x.size();++i)x[i]+=(dt/6)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    }
    vector<double> sample(const Support &g) {
        material(g,x);
        vector<double> measure;
        for(int i=0;i<g.n;++i)for(int a=0;a<3;++a) {
            measure.push_back(D[i][a]);measure.push_back(B[i][a]);
        }
        return measure;
    }
};
