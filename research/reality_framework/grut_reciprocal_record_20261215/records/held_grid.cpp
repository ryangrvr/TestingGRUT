// What is held, on a space that does not change: a grid of L x L x L places, or n places all in contact (L = -n). Every step of the combined rule on what is held, both ways equally often, except that starting together counts q.
// Arguments: L q start(0 blank, 1 one tree) warm-up readings gap seed. Output: share of places that hold, share of the largest tree, trees per place, share of blank worlds, and the chance that two places r apart are in one tree, r = 1..L/2
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std;static uint64_t z;static uint64_t R(){z^=z<<13;z^=z>>7;z^=z<<17;return z;}static double U(){return (R()>>11)*0x1p-53;}
int main(int c,char**v){int L=atoi(v[1]);double q=atof(v[2]);int one=atoi(v[3]);long warm=atol(v[4]),K=atol(v[5]),gap=atol(v[6]);z=strtoull(v[7],0,10)*0x9E3779B97F4A7C15ull+88172645463325252ull;for(int i=0;i<50;i++)R();
    bool all=L<0;int n=all?-L:L*L*L,D=all?n-1:6;vector<int> nb(size_t(n)*D);for(int i=0;i<n;i++)if(all){int k=0;for(int j=0;j<n;j++)if(j!=i)nb[i*D+k++]=j;}else{int x=i%L,y=i/L%L,w=i/L/L;auto at=[&](int a,int b,int e){return (a+L)%L+L*((b+L)%L)+L*L*((e+L)%L);};int t[6]={at(x+1,y,w),at(x-1,y,w),at(x,y+1,w),at(x,y-1,w),at(x,y,w+1),at(x,y,w-1)};for(int k=0;k<6;k++)nb[size_t(i)*6+k]=t[k];}
    vector<int> o(n,-1),told(n,0);if(one){for(int i=1;i<n;i++){int x=i%L,y=i/L%L;o[i]=x?i-1:y?i-L:i-L*L;told[o[i]]++;}o[0]=1;told[1]++;}
    auto sweep=[&](long m){for(long e=m*n*D;e--;){size_t k=R()%(size_t(n)*D);int r=k/D,g=nb[k];if(o[r]<0){if(o[g]>=0){o[r]=g;told[g]++;}else if(q>=1||U()<q){o[r]=g;o[g]=r;told[r]=told[g]=1;}}else if(o[r]==g){if(!told[r]){o[r]=-1;told[g]--;}else if(o[g]==r&&told[r]==1&&told[g]==1){o[r]=o[g]=-1;told[r]=told[g]=0;}}}};
    sweep(warm);double hold=0,big=0,trees=0,blank=0;vector<double> C(all?1:L/2+1,0);vector<int> id(n),st;
    for(long k=0;k<K;k++){sweep(gap);fill(id.begin(),id.end(),-1);vector<int> size;int h=0;for(int i=0;i<n;i++)if(o[i]>=0){h++;int x=i;st.clear();while(id[x]<0&&o[o[x]]!=x){st.push_back(x);x=o[x];}if(id[x]<0){id[x]=id[o[x]]=size.size();size.push_back(0);}for(int y:st)id[y]=id[x];}
        for(int i=0;i<n;i++)if(id[i]>=0)size[id[i]]++;hold+=double(h)/n;blank+=!h;trees+=double(size.size())/n;if(size.size())big+=double(*max_element(size.begin(),size.end()))/n;
        if(!all)for(int r=1;r<=L/2;r++){long s=0;for(int i=0;i<n;i++)if(id[i]>=0){int x=i%L;s+=id[i-x+(x+r)%L]==id[i];}C[r]+=double(s)/n;}}
    printf("%g %g %g %g",hold/K,big/K,trees/K,blank/K);for(size_t r=1;r<C.size();r++)printf(" %g",C[r]/K);printf("\n");}
