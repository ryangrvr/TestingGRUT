// For HOW_MANY_ANSWERS.md. A sheet is drawn across a closed world, one wall at a time. At the start there is no flux, at the end there is one full unit, and in between two opposite charges stand at its edges.
// All histories count the same. The sampler walks up and down along the sheet by itself, with weights that keep it moving and are taken out again.
#include <cstdio>
#include <vector>
#include <random>
#include <cstdint>
#include <cmath>
#include <cstdlib>
using namespace std;typedef vector<int32_t> I;typedef vector<double> D;
int main(int c,char**v){FILE*f=fopen(v[1],"rb");int64_t h[8];if(fread(h,8,8,f)!=8)return 1;int64_t E=h[0],F=h[1],W=h[2],learn=h[3],blocks=h[4],per=h[5],hop=h[6];mt19937_64 g(h[7]);
 auto ri=[&](int64_t n){I a(n);if(!fread(a.data(),4,n,f))exit(1);return a;};I e=ri(3*F),s=ri(3*F),n=ri(F),o=ri(W),k=ri(W);fclose(f);
 I st(E+1,0),t(3*F),q(3*F);for(auto x:e)st[x+1]++;for(int i=0;i<E;i++)st[i+1]+=st[i];{I p=st;for(int i=0;i<3*F;i++){int x=e[i];t[p[x]]=i/3;q[p[x]++]=s[i];}}
 auto pick=[&](int64_t m){return (int64_t)(((unsigned __int128)g()*m)>>64);};uniform_real_distribution<double>U(0,1);
 auto turnat=[&](int x){int a=st[x],b=st[x+1],y=n[t[a]]*q[a],j=a+1;while(j<b&&n[t[j]]*q[j]==y)j++;if(j<b)return;for(j=a;j<b;j++)n[t[j]]=-n[t[j]];};
auto turn=[&](){turnat(pick(E));};
 vector<I> near(W+1);for(int m=0;m<=W;m++){vector<char> in(E,0);for(int w:{m-1,m})if(w>=0&&w<W)for(int i=0;i<3;i++){int x=e[3*o[w]+i];for(int j=st[x];j<st[x+1];j++)for(int l=0;l<3;l++)in[e[3*t[j]+l]]=1;}for(int x=0;x<E;x++)if(in[x])near[m].push_back(x);}// the edges close to where the sheet now ends: they are turned more often. Which ones depends on m alone, so nothing is favoured
 int m=0;D L(W+1,0),vis(W+1),up(W+1),dn(W+1);double add=.2;int64_t trips=0;int last=0;
 auto step=[&](bool learnt){if(!learnt)L[m]-=add;else{vis[m]++;if(m<W&&n[o[m]]==-k[m])up[m]++;if(m>0&&n[o[m-1]]==k[m-1])dn[m]++;}
  if(g()&1){if(m<W&&n[o[m]]==-k[m]&&U(g)<exp(L[m+1]-L[m])){n[o[m]]=k[m];m++;}}else if(m>0&&n[o[m-1]]==k[m-1]&&U(g)<exp(L[m-1]-L[m])){m--;n[o[m]]=-k[m];}
  {if(m==0&&last==W){trips++;last=0;}if(m==W&&last==0)last=W;}};
 for(int i=0;i<200*E;i++)turn();
 for(int64_t i=0;i<learn&&add>2e-4;i++){for(int r=0;r<hop;r++){for(int j=0;j<E/hop+1;j++)turn();for(int j=0;j<4;j++){for(int l=0;l<12;l++)turnat(near[m][pick(near[m].size())]);step(false);}}if(trips>=3){trips=0;add/=2;}}// each time it has gone there and back three times, it learns half as fast
 if(add>.02){fprintf(stderr,"never came across\n");return 4;}fprintf(stderr,"%g ",add);trips=0;last=0;
 for(int b=0;b<blocks;b++){vis.assign(W+1,0);up=dn=vis;for(int i=0;i<per;i++)for(int r=0;r<hop;r++){for(int j=0;j<E/hop+1;j++)turn();for(int j=0;j<4;j++){for(int l=0;l<12;l++)turnat(near[m][pick(near[m].size())]);step(true);}}for(auto*a:{&vis,&up,&dn}){for(auto x:*a)printf("%.0f ",x);printf("\n");}}
 fprintf(stderr,"%ld\n",(long)trips);}
