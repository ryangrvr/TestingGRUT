// Infinitesimal neutral wave on the moving, undriven half-filled background.
#define RETURN_WAVE
#include "return.cpp"
using V=vector<double>;
struct Wave: Sim {
 V weight,degree,pressure,q,p,y,base;
 double work=0,reference=0,drift=0,leak=0;
 Wave(const char *initial,const char *bell):Sim(initial,5){
    weight.assign(m,1);degree.resize(n);pressure.assign(n,1);
    p.resize(n);q.resize(n);y.resize(n);base.resize(n);
    for(int e=0;e<raw;++e){base[edges[e].i]++;base[edges[e].j]++;}
    ifstream in(bell);for(double &v:p)in>>v;assert(in);
 }
 void advance(I t){
    run(t);
    degree=base;
    for(int e=raw;e<m;e++){
       auto &z=f[e];auto &a=edges[e];
       double b=z.s==HIGH;
       if(z.s==UP||z.s==DOWN){
          double u=double(z.next-t)/duration(e,z.s);
          if(z.s==UP)u=1-u;
          b=(u+u*u)*.5;
       }
       if(b!=weight[e]){
          double d=p[a.i]-p[a.j];work+=(b-weight[e])*d*d;weight[e]=b;
       }
       degree[a.i]+=b;degree[a.j]+=b;
    }
    for(int i=0;i<n;++i){
        double f=54/(60-degree[i]),z=degree[i]/6*f*f;
        work+=(z-pressure[i])*q[i]*q[i];pressure[i]=z;
    }
 }
 void lap(){
   fill(y.begin(),y.end(),0);
   for(int e=0;e<m;++e){
      int i=edges[e].i,j=edges[e].j;
      double h=weight[e]*(p[i]-p[j]);y[i]+=h;y[j]-=h;
   }
 }
 double energy(){
    double a=0;
    for(int e=0;e<m;++e){
       double b=p[edges[e].i]-p[edges[e].j];a+=weight[e]*b*b;
    }
    for(int i=0;i<n;++i)a+=pressure[i]*q[i]*q[i];
    return a;
 }
 void go(int start,int sub,ofstream &out){
    double c=sqrt(1.5)/27,dt=1./sub;
    advance(start*unit);
    work=0;reference=energy();
    for(int s=1;s<=12*sub;s++){
       advance(start*unit+llround((s-.5)*dt*unit/c));
       for(int i=0;i<n;i++)p[i]-=.5*dt*pressure[i]*q[i];
       lap();
       for(int i=0;i<n;i++){
          q[i]+=dt*y[i];
          p[i]-=.5*dt*pressure[i]*q[i];
       }
       if(s%sub==0){
          advance(start*unit+llround(s*dt*unit/c));lap();
          out.write((char*)y.data(),n*sizeof(double));
          long double mass=0;for(double v:q)mass+=v;
          double E=energy();
          cout<<s/sub<<" "<<E/reference<<" "<<work/reference<<" "
              <<(E-reference-work)/reference<<" "<<double(mass)<<" "<<exits<<" "<<arrivals<<endl;
       }
    }
 }
};
int main(int argc,char**argv){
   assert(argc==6);
   Wave a(argv[1],argv[2]);cout<<setprecision(17);
   ofstream out(argv[5],ios::binary);a.go(stoi(argv[3]),stoi(argv[4]),out);
}
