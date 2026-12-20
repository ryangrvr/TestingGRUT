// Compare the line with one raw hop per service time in the long-wave limit.
// A reversed event queue is generated from the endpoint, without a wave tape.
#define SPEED_TEST
#include "medium.cpp"
struct Bounded: Medium {
 using Medium::Medium;
 double charge(bool debit){
    Vec M(n);
    for(int i=0;i<n;++i)M[i]=1/k0[i];
    for(auto &r:routes){
        const double mass=r.len/486.;
        for(int j=0;j<r.len-1;++j)k[r.first+j]=1/mass;
        if(debit){
            double share=mass*(r.len-1)/2;
            M[edges[r.e].i]-=share;M[edges[r.e].j]-=share;
        }
    }
    double minimum=*min_element(M.begin(),M.end());
    assert(minimum>0);
    if(debit)for(int i=0;i<n;++i)k0[i]=1/M[i];
    return minimum;
 }
 void unwind(){
    assert(!driven);
    run(stop);
    while(!queue.empty())queue.pop();
    for(int e=raw;e<m;++e){
       auto &z=f[e];z.next=duration(e,z.s)-(z.next-stop);
       if(z.s==UP)z.s=DOWN;
       else if(z.s==DOWN)z.s=UP;
       assert(z.next>0);queue.push({z.next,e});
    }
    double dt=-1./sub,c=sqrt(1.5)/27;
    for(int s=READINGS*sub;s>0;--s){
       I key=stop-(launch*unit+llround((s-.5)*(-dt)*unit/c));
       set(key,true);
       for(size_t i=0;i<p.size();i++)p[i]-=.5*dt*k[i]*q[i];
       lap();
       for(size_t i=0;i<p.size();i++){q[i]+=dt*y[i];p[i]-=.5*dt*k[i]*q[i];}
    }
    set(stop-launch*unit,true);
    double a=0,b=0;
    for(size_t i=0;i<p.size();++i){
       a=max(a,abs(p[i]-initial[i]));b=max(b,abs(q[i]));
    }
    lap();cerr<<" "<<a<<" "<<b<<" "<<work/ref<<" "<<(energy()-ref)/ref;
    run(stop,true);
    int misses=0;
    for(int e=raw;e<m;++e)if(f[e].s!=LOW||f[e].next-stop!=duration(e,LOW)-edges[e].first)misses++;
    cerr<<" "<<misses;
 }
};
#ifndef BAND_TEST
int main(int argc,char**argv){
   assert(argc==9);cout<<setprecision(17);cerr<<setprecision(17);
   Bounded x(argv[1],argv[2],argv[3],argv[4],stoi(argv[5]),1,1,1050);
   cerr<<x.charge(stoi(argv[6]));
   ofstream out(argv[7],ios::binary);x.go(out);
   if(stoi(argv[8]))x.unwind();
   cerr<<endl;
}
#endif
