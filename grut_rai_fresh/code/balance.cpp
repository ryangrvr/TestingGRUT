// For HOW_MANY_ANSWERS.md. Give and receive on every wall of a net in four dimensions.
// mode 0: every piece balanced, a field h pulls on some walls. Out: the pull's answer, block by block. If the start has walls beyond one, they are first brought back
// mode 1: pieces may be out of balance by one step, matter does not branch, and each step of matter counts z. Out: how the long waves tremble, and how many pieces hold matter
#include <cstdio>
#include <vector>
#include <random>
#include <cstdint>
#include <cmath>
#include <cstdlib>
using namespace std;typedef vector<int32_t> I;typedef vector<double> D;
int main(int c,char**v){FILE*f=fopen(v[1],"rb");int64_t h[10];if(fread(h,8,10,f)!=10)return 1;int64_t E=h[0],F=h[1],T=h[2],C=h[3],K=h[4],warm=h[5],blocks=h[6],per=h[7];int mode=h[9];mt19937_64 g(h[8]);uniform_real_distribution<double>U(0,1);double z;if(!fread(&z,8,1,f))return 1;
 auto ri=[&](int64_t n){I a(n);if(n&&!fread(a.data(),4,n,f))exit(1);return a;};auto rd=[&](int64_t n){D a(n);if(n&&!fread(a.data(),8,n,f))exit(1);return a;};
 I e=ri(3*F),s=ri(3*F),n=ri(F),pf=ri(4*T),ps=ri(4*T),cp=ri(5*C);D w=rd(K*F);fclose(f);
 I st(E+1,0),t(3*F),q(3*F);for(auto x:e)st[x+1]++;for(int i=0;i<E;i++)st[i+1]+=st[i];{I p=st;for(int i=0;i<3*F;i++){int x=e[i];t[p[x]]=i/3;q[p[x]++]=s[i];}}
 D S(K,0);for(int k=0;k<K;k++)for(int j=0;j<F;j++)S[k]+=w[k*F+j]*n[j];D we(K*E,0);for(int k=0;k<K;k++)for(int i=0;i<3*F;i++)we[k*E+e[i]]+=w[k*F+i/3]*s[i];
 int64_t done=0,tried=0;auto pick=[&](int64_t m){return (int64_t)(((unsigned __int128)g()*m)>>64);};
 auto turn=[&](double hh){int x=pick(E),a=st[x],b=st[x+1],y=n[t[a]]*q[a],j=a+1;while(j<b&&n[t[j]]*q[j]==y)j++;tried++;if(j<b)return;if(hh!=0){double d=-2*y*we[x]*hh;if(d<0&&U(g)>=exp(d))return;}done++;for(j=a;j<b;j++)n[t[j]]=-n[t[j]];for(int k=0;k<K;k++)S[k]-=2*y*we[k*E+x];};
 if(mode==0){int64_t bad=0;for(auto x:n)bad+=(abs(x)-1)/2;double b=0;for(int64_t it=0;bad>0;it++){if(it%E==0)b+=.02;if(it>4000*E){fprintf(stderr,"stuck %ld\n",(long)bad);return 2;}int x=pick(E),y=(g()&1)?2:-2;int64_t d=0;for(int j=st[x];j<st[x+1];j++){int o=n[t[j]],p=o+y*q[j];d+=(abs(p)-abs(o))/2;}if(d>0&&U(g)>=exp(-b*d))continue;bad+=d;for(int j=st[x];j<st[x+1];j++)n[t[j]]+=y*q[j];for(int k=0;k<K;k++)S[k]+=y*we[k*E+x];}
  for(int i=0;i<warm*E;i++)turn(z);for(int b=0;b<blocks;b++){double m=0;for(int i=0;i<per;i++){for(int r=0;r<E;r++)turn(z);m+=S[0];}printf("%.10g\n",m/per);}
  double S0=0;for(int j=0;j<F;j++)S0+=w[j]*n[j];if(fabs(S0-S[0])>1e-6){fprintf(stderr,"sum lost\n");return 3;}}
 else{I J(T,0),oc(C,0),tc(2*T),cn(T,0),fs(F+1,0),ft(4*T),fq(4*T);for(int i=0;i<4*T;i++){J[i/4]+=ps[i]*n[pf[i]];fs[pf[i]+1]++;}for(int i=0;i<F;i++)fs[i+1]+=fs[i];{I p=fs;for(int i=0;i<4*T;i++){ft[p[pf[i]]]=i/4;fq[p[pf[i]]++]=ps[i];}}for(auto&x:J)x/=2;for(int i=0;i<5*C;i++)tc[2*cp[i]+cn[cp[i]]++]=i/5;int64_t occ=0;for(int i=0;i<T;i++)if(J[i]){occ++;oc[tc[2*i]]++;oc[tc[2*i+1]]++;}
  auto flip=[&](){int x=pick(F),y=n[x],a=fs[x],b=fs[x+1],d=0;tried++;for(int j=a;j<b;j++){int nj=J[ft[j]]-y*fq[j];if(nj>1||nj<-1)return;d+=abs(nj)-abs(J[ft[j]]);}
   if(d>0&&z<1&&U(g)>=pow(z,d))return;for(int j=a;j<b;j++){int p=ft[j],nj=J[p]-y*fq[j],dd=abs(nj)-abs(J[p]);J[p]=nj;oc[tc[2*p]]+=dd;oc[tc[2*p+1]]+=dd;}bool ok=true;for(int j=a;j<b&&ok;j++){int p=ft[j];ok=oc[tc[2*p]]<=2&&oc[tc[2*p+1]]<=2;}
   if(!ok){for(int j=a;j<b;j++){int p=ft[j],nj=J[p]+y*fq[j],dd=abs(nj)-abs(J[p]);J[p]=nj;oc[tc[2*p]]+=dd;oc[tc[2*p+1]]+=dd;}return;}done++;occ+=d;n[x]=-y;for(int k=0;k<K;k++)S[k]-=2*y*w[k*F+x];};
  auto sweep=[&](){for(int r=0;r<E;r++)turn(0);for(int r=0;r<F;r++)flip();};for(int i=0;i<warm;i++)sweep();for(int b=0;b<blocks;b++){D m(K,0);double o=0;for(int i=0;i<per;i++){sweep();for(int k=0;k<K;k++)m[k]+=S[k]*S[k];o+=occ;}for(int k=0;k<K;k++)printf("%.10g ",m[k]/per);printf("%.10g\n",o/per/T);}
  for(int i=0;i<T;i++){int r=0;for(int j=0;j<4;j++)r+=ps[4*i+j]*n[pf[4*i+j]];if(r!=2*J[i]||abs(J[i])>1){fprintf(stderr,"lost\n");return 3;}}for(int i=0;i<C;i++){int r=0;for(int j=0;j<5;j++)r+=J[cp[5*i+j]]!=0;if(r>2||r==1){fprintf(stderr,"branch\n");return 3;}}}
 fprintf(stderr,"%.6f\n",double(done)/tried);if(c>2){f=fopen(v[2],"wb");fwrite(n.data(),4,F,f);fclose(f);}}
