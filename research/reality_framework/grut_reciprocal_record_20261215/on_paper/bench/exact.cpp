// Exact, modulo the prime 2^61 - 1. Input: rows, then "row column value" lines. Column 0 is the first cell.
// Is there a solution of (matrix) x (state) = 0 with a state that is one at the first cell? Prints: 1 or 0, the rank of the other columns, the number of rows
#include <cstdio>
#include <vector>
#include <unordered_map>
#include <map>
#include <set>
#include <algorithm>
#include <cstdint>
using namespace std;typedef unsigned long long u;typedef unsigned __int128 uu;const u P=(1ull<<61)-1;
u mul(u a,u b){uu x=(uu)a*b;u r=(u)(x&P)+(u)(x>>61);return r>=P?r-P:r;}u add(u a,u b){u r=a+b;return r>=P?r-P:r;}u neg(u a){return a?P-a:0;}u inv(u a){u r=1,e=P-2;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int main(){int n;if(scanf("%d",&n)!=1)return 1;vector<map<int,u>> R(n);int r,c;u v;int cols=0;while(scanf("%d %d %llu",&r,&c,&v)==3){R[r][c]=add(R[r][c],v%P);cols=max(cols,c+1);}
    vector<set<int>> at(cols);for(int i=0;i<n;i++)for(auto it=R[i].begin();it!=R[i].end();){if(!it->second)it=R[i].erase(it);else{if(it->first)at[it->first].insert(i);++it;}}
    // take the column with the fewest rows, and in it the shortest row, until nothing is left but column 0
    set<pair<int,int>> q;for(int j=1;j<cols;j++)if(at[j].size())q.insert({(int)at[j].size(),j});int rank=0;vector<char> used(n,0);
    while(q.size()){int j=q.begin()->second;q.erase(q.begin());int b=-1;for(int i:at[j])if(b<0||R[i].size()<R[b].size())b=i;u d=inv(R[b][j]);vector<int> rows(at[j].begin(),at[j].end());vector<pair<int,u>> piv(R[b].begin(),R[b].end());
        auto touch=[&](int k,int i,bool in){if(!k||k==j)return;q.erase({(int)at[k].size(),k});if(in)at[k].insert(i);else at[k].erase(i);if(at[k].size())q.insert({(int)at[k].size(),k});};
        for(int i:rows)if(i!=b){u f=neg(mul(R[i][j],d));for(auto&x:piv){auto it=R[i].find(x.first);u w=mul(f,x.second);if(it==R[i].end()){R[i][x.first]=w;touch(x.first,i,true);}else{it->second=add(it->second,w);if(!it->second){R[i].erase(it);touch(x.first,i,false);}}}}
        for(auto&x:piv)touch(x.first,b,false);used[b]=1;at[j].clear();rank++;}
    bool ok=true;for(int i=0;i<n;i++)if(!used[i]&&R[i].count(0))ok=false;printf("%d %d %d\n",ok,rank,n);}
