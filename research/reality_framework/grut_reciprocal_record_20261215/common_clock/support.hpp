// The input is the reference stream for validation. Only the certified prefix
// belongs to the dynamical system. IDs are receipt indices in order of creation.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error "Audits must remain active"
#endif

struct Edge {
    int a,b,axis,votes,stamp;
    int dest=-1,tile=-1;
};
struct Tile {
    int e,f,l,r,stamp;
    bool on=false;
    vector<int> faces;
    set<int> near;
};
struct Face {
    int stamp,s,t,damage=0;
    int e,f,l,r,base,normal,sign;
};
struct Support {
    int n=1, ne=0, nt=0, nf=0, lost=0;
    vector<int> depth;
    vector<Edge> edges;
    vector<Tile> tiles;
    vector<Face> faces;
    vector<array<int,6>> ids;
#ifdef GRUT_COMPLETION
    vector<vector<int>> rings;
#endif
    Support(const char *path) {
#ifdef GRUT_COMPLETION
        ifstream list(string(path)+".rings");assert(list);
        int n_steps;
        while(list>>n_steps){
            vector<int> r(n_steps);
            for(auto &e:r)list>>e;
            assert(list);
            rings.push_back(r);
        }
#endif
        ifstream in(path);
        int N,E,T,F;
        in>>N>>E>>T>>F;
        assert(in && N>0 && T>=0);
        depth.resize(N);edges.resize(E);tiles.resize(T);faces.resize(F);
        ids.resize(N,{-1,-1,-1,-1,-1,-1});
        for(auto &v:depth)in>>v;
        for(auto &e:edges){in>>e.a>>e.b>>e.axis>>e.votes>>e.stamp;e.dest=e.b;}
        for(auto &q:tiles)in>>q.e>>q.f>>q.l>>q.r>>q.stamp;
        for(auto &z:faces) {
            in>>z.stamp>>z.s>>z.t>>z.e>>z.f>>z.l>>z.r;
            z.base=edges[z.e].a;
            int a=edges[z.e].axis,b=edges[z.l].axis;
            z.normal=3-a-b;
            z.sign=(a+1)%3==b?1:-1;
            assert(a!=b && edges[z.l].a==z.base && edges[z.e].b==edges[z.r].a
                   && edges[z.l].b==edges[z.f].a && edges[z.f].b==edges[z.r].b);
        }
        assert(in);
    }
    void expose(int z,int i,set<int> &changed) {
        auto &f=faces[z];
        int j=f.s==i?f.t:f.s;
        if(j>=0 && j<nt){
            tiles[i].near.insert(j);tiles[j].near.insert(i);
            changed.insert(i);changed.insert(j);
        }
    }
    set<int> add() {
        set<int> changed;
        auto &e=edges[ne];assert(e.stamp==ne+1);
        assert(max(e.a,e.b)<=n);
        n=max(n,1+max(e.a,e.b));
        int p=2*e.axis;
        assert(ids[e.a][p]<0 && ids[e.b][p+1]<0);
        ids[e.a][p]=ids[e.b][p+1]=ne++;
        while(nt<int(tiles.size()) && tiles[nt].stamp<=ne){
            int i=nt++;
            auto &q=tiles[i];
            assert(q.e<ne && q.f<ne && q.l<ne && q.r<ne);
            edges[q.e].tile=edges[q.f].tile=i;
            changed.insert(i);
            for(int z:q.faces)expose(z,i,changed);
        }
        while(nf<int(faces.size()) && faces[nf].stamp<=ne) {
            int z=nf++;
            auto &f=faces[z];
            assert(max({f.e,f.f,f.l,f.r})<ne);
            for(int i:{f.s,f.t})if(i>=0){
                tiles[i].faces.push_back(z);
                if(i<nt){
                    f.damage+=tiles[i].on;
                    expose(z,i,changed);
                }
            }
            lost+=f.damage>0;
        }
        return changed;
    }
    void toggle(int i) {
        assert(i<nt);
        auto &q=tiles[i];
        q.on=!q.on;
        swap(edges[q.e].dest,edges[q.f].dest);
        for(int z:q.faces){
            int &d=faces[z].damage;
            lost-=d>0;
            d+=q.on?1:-1;
            lost+=d>0;
            assert(d>=0 && d<=2);
        }
    }
    void audit() const {
        int count=0;
        for(int i=0;i<nf;++i){
            auto &z=faces[i];
            bool bad=false;
            for(int j:{z.e,z.f,z.l,z.r})bad|=edges[j].dest!=edges[j].b;
            assert(bad==(z.damage>0));
            count+=bad;
        }
        assert(count==lost);
        for(int i=0;i<nt;++i){
            auto &q=tiles[i];
            assert(edges[q.l].b==edges[q.l].dest && edges[q.r].b==edges[q.r].dest);
            assert(edges[q.e].dest==(q.on?edges[q.f].b:edges[q.e].b));
            assert(edges[q.f].dest==(q.on?edges[q.e].b:edges[q.f].b));
        }
    }
};
