#pragma once
#include "clock.hpp"
// Generated at compile time from grow.cpp up to its class Network.
// This reuses the exact port alphabet, seed generator and interval record.
#include "ports.hpp"

template<class Observer> class Search {
    const Detours routes=make_detours(3);
    Clock<Observer> &c;
    Random votes;
    double prob;
    vector<Record> a;
    vector<Word> audit;
    set<Word> seen;
    int parent(int v) const {return a[v].port[a[v].up];}
    void go(int u,int v,bool switching=false) {
        for(int p=0;p<6;++p)if(a[u].port[p]==v) {
            c.hop(u,p,v,switching);return;
        }
        throw logic_error("missing receipt");
    }
    void transfer(int x,int y) {
        vector<int> down;
        while(x!=y) {
            if(a[x].depth>=a[y].depth){
                int u=parent(x);go(x,u,true);x=u;
            } else {down.push_back(y);y=parent(y);}
        }
        for(auto it=down.rbegin();it!=down.rend();++it){go(x,*it,true);x=*it;}
    }
    int descend(int v,const Word &w,int skip) {
        c.checkword(w);
        if(w==zero)return v;
        if(!a[v].inside(w))return -1;
        for(int p=0;p<6;++p) {
            int u=a[v].port[p];
            if(u<0 || u==skip || a[u].up!=(p^1))continue;
            go(v,u); int target=descend(u,step(w,p^1),-1);go(u,v);
            if(target>=0)return target;
        }
        return -1;
    }
#ifdef GRUT_COMPLETION
#include "repair.hpp"
#endif
    int locate(int v,int p) {
#ifdef GRUT_COMPLETION
        local_length=0;
#endif
        vector<int> path;
        for(const auto &r:routes[p]) {
            int u=v;
            path.clear();
            for(int q:r){
                int j=a[u].port[q];
                if(j<0)break;
                path.push_back(u);go(u,j);u=j;
            }
            int z=u;
            for(auto it=path.rbegin();it!=path.rend();++it){go(u,*it);u=*it;}
            if(path.size()==r.size()){
#ifdef GRUT_COMPLETION
                local_length=path.size();local_path=path;
#endif
                return z;
            }
        }
        path.clear();
        int skip=-1,u=v,target;
        Word w=step(zero,p);
        while(true) {
            target=descend(u,w,skip);
            if(target>=0 || a[u].up<0)break;
            int j=parent(u);
            path.push_back(u);go(u,j);
            w=step(w,a[u].up^1);skip=u;u=j;
        }
        for(auto it=path.rbegin();it!=path.rend();++it){go(u,*it);u=*it;}
        return target;
    }
    void update(int v,int p) {
        Word w=step(zero,p);
        vector<int> path;
        while(a[v].extend(w) && a[v].up>=0) {
            int j=parent(v);
            path.push_back(v);
            go(v,j);w=step(w,a[v].up^1);c.checkword(w);v=j;
        }
        for(auto it=path.rbegin();it!=path.rend();++it){go(v,*it);v=*it;}
    }
    void process(int v,int p) {
        int u=locate(v,p);
        // Post-decision assertions only. Birth and routing use no global address lookup.
        Word x=step(audit[v],p);
        assert(u<0 ? !seen.count(x):audit[u]==x);
        if(u>=0 && a[u].port[p^1]==tombstone) {
            a[v].port[p]=tombstone;--c.queued;return;
        }
        assert(u<0 || a[u].port[p^1]==untested);
        c.elapsed(1.);++c.ballots;
        int n=0;
        for(int i=0;i<18;++i)n+=votes.uniform()<prob;
        --c.queued;
        if(u>=0)--c.queued;
        if(n<5){
            a[v].port[p]=tombstone;
            if(u>=0)a[u].port[p^1]=tombstone;
            return;
        }
        bool fresh=u<0;
        if(fresh) {
            u=a.size();a.emplace_back();
            a[u].up=p^1;a[u].depth=1+a[v].depth;
            audit.push_back(x);
            if(!seen.insert(x).second)throw logic_error("duplicate");
            c.queued+=5;
            c.max_queue=max(c.max_queue,c.queued);
        }
#ifdef GRUT_COMPLETION
        if(!fresh)repair(v,u,p);
#endif
        a[v].port[p]=u; a[u].port[p^1]=v;
        c.insert(v,p,u,n);
        if(fresh)update(v,p);
    }
public:
    Search(Clock<Observer> &process,uint64_t seed,double p):c(process),votes(seed),prob(p) {
        a.emplace_back();audit.push_back(zero);seen.insert(zero);
        c.max_queue=c.queued=6;
    }
    void run() {
        int cap=int(c.g.depth.size());
        try {
            int token=0;
            for(int v=0;v<int(a.size()) && int(a.size())<cap;++v)
                for(int p=0;p<6 && int(a.size())<cap;++p)if(a[v].port[p]==untested){
                    transfer(token,v);token=v;process(v,p);
                }
            assert(c.g.ne==int(c.g.edges.size()));
            if(c.queued==0)c.status="exhausted";
            c.complete();
        }catch(Pending &){}
        int queued=0;
        for(auto &r:a)for(int j:r.port)queued+=j==untested;
        assert(c.queued==queued && int(a.size())==c.g.n && seen.size()==a.size());
#ifdef GRUT_COMPLETION
        if(c.status=="complete")assert(ring_count==int(c.g.rings.size()));
        cout<<additional<<" "<<ring_count<<" "<<peak_queue<<"\n";
#endif
        c.dump();
    }
};
