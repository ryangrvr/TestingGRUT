// Exact event times for the aligned finite tracks. No event-history stack.
// A moving gate controls transmission at its own section, never the bond energy.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <vector>
using namespace std;
using I=long long;
constexpr I unit=3000000000000LL,stop=2300*unit;
enum Segment {LOW,UP,HIGH,DOWN};
struct Edge {int i,j,d,a; I first,freehand; int narrow=0,wide=0;};
struct Flight {int s;I next;};
struct Sim {
 int n,raw,m,arm;vector<Edge> edges;
 vector<array<int,6>> ports;
 vector<Flight> f;
 using Event=pair<I,int>;
 priority_queue<Event,vector<Event>,greater<Event>> queue;
 I exits=0,arrivals=0,launch=0,denied=0,rebound=0,n_event=0,changed=0;
 I initial_exit=-1,initial_bounce=-1;
 int mismatch=0;
 int full=0;
 I opened=-1;
 vector<pair<I,I>> windows;
 Sim(const char *path,int mode):arm(mode){
    ifstream in(path);in>>n>>raw>>m;
    edges.resize(m);ports.resize(n);f.resize(m);
    for(auto &p:ports)p.fill(-1);
    for(int e=0;e<m;++e){
        auto &a=edges[e];in>>a.i>>a.j>>a.d>>a.a>>a.first>>a.freehand;
        if(arm>=5)in>>a.narrow>>a.wide;
        int d=2*a.d;
        assert(ports[a.i][d]==-1&&ports[a.j][d+1]==-1);
        ports[a.i][d]=ports[a.j][d+1]=e;
        f[e]={e>=raw?LOW:HIGH,a.first};
        if(e>=raw)queue.push({a.first,e});
    }
    assert(in);
 }
 int neighbor(int v,int h) const {
    int e=ports[v][h];if(e<0||f[e].s!=HIGH)return -1;
    return h%2?edges[e].i:edges[e].j;
 }
 bool witness(int e) const {
    auto &a=edges[e];
    for(int h=0;h<6;++h)if(h/2!=a.d){
       int l=neighbor(a.i,h);if(l<0)continue;
       int r=neighbor(a.j,h);if(r>=0&&neighbor(l,2*a.d)==r)return true;
    }
    return false;
 }
 I duration(int e,int s) const {
    I a=edges[e].a;
    if(s==LOW)return (6*a*unit)/(arm>=5?18:1);
    if(s==HIGH&&arm>=6){
       int ppm=arm==6?edges[e].narrow:edges[e].wide;
       return (unit/8000000)*99*a*(1000000+ppm);
    }
    if(s==HIGH)return (unit/300)*37*a*(arm==3?99:(arm==4?101:100));
    return 3*a*unit;
 }
 bool aperture(int e,I t) const {
    if(arm==1)return true;
    auto &a=edges[e];I period=6*a.a*unit;
    I origin=(arm==2||arm>=5)?a.freehand:(a.first+3*a.a*unit);
    I delta=(t-origin)%period;
    if(delta<0)delta+=period;
    return min(delta,period-delta)<period/36;
 }
 void run(I end,bool rev=false){
    I previous=-1;
    while(queue.top().first<end){
       auto [t,e]=queue.top();queue.pop();
       assert(previous<t&&t==f[e].next);previous=t;
       int old=f[e].s,s;
       if(old==LOW||old==DOWN){
          bool hand=arm<5||aperture(e,(rev?stop-t:t)+3*edges[e].a*unit);
          bool open=hand&&witness(e);
          s=(open==(old==LOW))?UP:LOW;
          if(!rev){launch+=(old==LOW&&open);denied+=!open;}
       }else{
          bool open=aperture(e,rev?stop-t:t);
          s=(open==(old==UP))?HIGH:DOWN;
          if(!rev){
             if(old==HIGH&&!open){rebound++;if(initial_bounce<0)initial_bounce=t;}
             if(old==HIGH&&open){exits++;if(initial_exit<0)initial_exit=t;}
             if(old==UP&&open)arrivals++;
          }
       }
       if(!rev){
          n_event++;
          if(old!=s){
             if(old==HIGH){
                if(full==m-raw){windows.push_back({opened,t});opened=-1;}
                --full;
             }
             if(s==HIGH){++full;if(full==m-raw)opened=t;}
          }
          if(t>=600*unit&&t<=865*unit&&s!=old)changed++;
       }
       f[e]={s,t+duration(e,s)};queue.push({f[e].next,e});
    }
    // No coincident samples or collisions on any tested trajectory.
    assert(queue.top().first>end);
 }
 void inspect(I t,ofstream &out){
    vector<int> live;vector<long double> degree(n);
    int ramp=0,unwitnessed=0;
    long double occ=0,K=0;
    for(int e=0;e<m;++e){
        auto &a=edges[e];auto &z=f[e];
        if(z.s==HIGH){
           live.push_back(e);
           if(e>=raw&&!witness(e))unwitnessed++;
        }
        long double x=(z.s==HIGH),k=(z.s==HIGH?9.L:1.L)/16;
        if(z.s==UP||z.s==DOWN){
           ramp++;
           long double u=(long double)(z.next-t)/duration(e,z.s);
           if(z.s==UP)u=1-u;
           // Momentum varies linearly with elapsed time on a constant-force ramp.
           x=(u+u*u)/2;k=(1+2*u)*(1+2*u)/16;
        }
        degree[a.i]+=x;degree[a.j]+=x;occ+=x;
        if(e>=raw)K+=k;
    }
    long double Q=0;
    for(auto v:degree){assert(v>=0&&v<=6);Q+=30-v/2;}
    // Leave unused pilots, hands and the unallocated raw reserve explicit in the budget.
    long double reserve=raw*.5L-(m-raw)/16.L;
    long double stock=Q+occ-30.L*n,energy=Q+occ/2+K+reserve-30.L*n;
    assert(abs(stock)<1.e-8&&abs(energy)<1.e-8);
    cout<<t/unit<<" "<<live.size()<<" "<<ramp<<" "<<unwitnessed<<" "
        <<double(stock)<<" "<<double(energy)<<" "<<n_event<<" "<<arrivals<<" "<<exits
        <<" "<<rebound<<" "<<launch<<" "<<denied<<" "<<changed<<" "
        <<double(initial_bounce<0?-1:double(initial_bounce)/unit)<<" "
        <<double(initial_exit<0?-1:double(initial_exit)/unit)<<endl;
    out.write((char*)live.data(),live.size()*sizeof(int));
 }
 void reverse(){
    while(!queue.empty())queue.pop();
    for(int e=raw;e<m;++e){
       auto &z=f[e];I d=duration(e,z.s);
       z.next=d-(z.next-stop);
       if(z.s==UP)z.s=DOWN;
       else if(z.s==DOWN)z.s=UP;
       assert(z.next>0);queue.push({z.next,e});
    }
    run(stop,true);
    for(int e=raw;e<m;++e){
       if(f[e].s!=LOW||f[e].next-stop!=duration(e,LOW)-edges[e].first)mismatch++;
    }
 }
};
#ifndef RETURN_WAVE
int main(int argc,char**argv){
    assert(argc==4);Sim s(argv[1],stoi(argv[2]));
    ofstream out(argv[3],ios::binary);cout<<setprecision(17);
    for(I t:{600,865,1200,1450,1600,1715,2300}){s.run(t*unit);s.inspect(t*unit,out);}
    if(s.opened>=0)s.windows.push_back({s.opened,stop});
    s.reverse();cout<<s.mismatch<<endl;
    for(auto [u,v]:s.windows)cout<<double(u)/unit<<" "<<double(v)/unit<<endl;
}
#endif
