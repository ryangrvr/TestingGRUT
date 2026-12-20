// Separate the mechanical radial current from transport of carrier rest energy.
#define GRUT_FLUX_DRIVER
#include "thermal.cpp"
int main(int argc,char**argv) {
 assert(argc==4);
 Graph g(argv[1]);bool hot=stoi(argv[2]);int sub=stoi(argv[3]);
 cout<<setprecision(17);
 for(int i=0;i<g.base;++i)g.add(i,true);
 g.release(hot);
 int next=g.base;double integral=0,debited=0;
 auto stock=[&](){
    long double out=0;
    for(int i=0;i<g.n;++i)out+=g.weight(i)*g.q[i];
    return double(out);
 };
 double initial=stock();
 for(int t=0;t<32;++t){
    if(t<8)for(int j=0;j<g.born[t];++j){
       auto e=g.input[next];auto n=g.count;g.add(next++,false);
       if(g.count>n)debited+=.5*(g.weight(e.i)+g.weight(e.j));
    }
    vector<Edge> cross;
    for(auto e:g.links)if(g.weight(e.i)!=g.weight(e.j))cross.push_back(e);
    auto current=[&](){
       double sum=0;
       for(auto e:cross){
          int i=e.i,j=e.j;
          double v=27*(g.p[i]/g.q[i]+g.p[j]/g.q[j]);
          sum+=.5*(g.weight(i)-g.weight(j))*(g.q[i]+g.q[j])/54*sinh(g.r[i]-g.r[j])*v;
       }
       return sum;
    };
    double accum=current();
    for(int j=1;j<=sub;++j){
       g.step(1./sub);
       accum+=(j==sub?1:(j%2?4:2))*current();
    }
    integral+=accum/(3*sub);
    cout<<t+1<<" "<<g.count<<" "<<initial-stock()-debited<<" "<<integral<<endl;
 }
}
