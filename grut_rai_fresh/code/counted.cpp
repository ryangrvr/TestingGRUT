// Give and receive on every wall of a net in four dimensions. All histories count the same. For WHAT_IS_PASSED_ON.md, section 6.
// in: edges, walls, for each wall three edges with signs, test vectors, sweeps, seed. out: for each test vector the mean square of its sum over the walls, in blocks
#include <cstdio>
#include <vector>
#include <random>
#include <cstdint>
using namespace std;
int main(int c,char**v){FILE*f=fopen(v[1],"rb");int64_t h[7];if(fread(h,8,7,f)!=7)return 1;int64_t E=h[0],F=h[1],K=h[2],warm=h[3],blocks=h[4],per=h[5];mt19937_64 g(h[6]);
 vector<int32_t>e(3*F),s(3*F),n(F);vector<double>w(K*F);if(!fread(e.data(),4,3*F,f)||!fread(s.data(),4,3*F,f)||!fread(n.data(),4,F,f)||!fread(w.data(),8,K*F,f))return 1;fclose(f);
 vector<int32_t>st(E+1,0),t(3*F),q(3*F);for(auto x:e)st[x+1]++;for(int i=0;i<E;i++)st[i+1]+=st[i];{auto p=st;for(int i=0;i<3*F;i++){int x=e[i];t[p[x]]=i/3;q[p[x]++]=s[i];}}
 vector<double>S(K,0);for(int k=0;k<K;k++)for(int j=0;j<F;j++)S[k]+=w[k*F+j]*n[j];// kept up to date
 vector<double>we(K*E,0);for(int k=0;k<K;k++)for(int i=0;i<3*F;i++)we[k*E+e[i]]+=w[k*F+i/3]*s[i];
 int64_t done=0,tried=0;auto sweep=[&](){for(int64_t i=0;i<E;i++){int x=((unsigned __int128)g()*E)>>64;int a=st[x],b=st[x+1],z=n[t[a]]*q[a],j=a+1;while(j<b&&n[t[j]]*q[j]==z)j++;tried++;if(j<b)continue;done++;for(j=a;j<b;j++)n[t[j]]=-n[t[j]];for(int k=0;k<K;k++)S[k]-=2*z*we[k*E+x];}};
 for(int i=0;i<warm;i++)sweep();
 for(int b=0;b<blocks;b++){vector<double>m(K,0);for(int i=0;i<per;i++){sweep();for(int k=0;k<K;k++)m[k]+=S[k]*S[k];}for(int k=0;k<K;k++)printf("%.10g ",m[k]/per);printf("\n");}
 fprintf(stderr,"%.6f\n",double(done)/tried);
 if(c>2){f=fopen(v[2],"wb");fwrite(n.data(),4,F,f);fclose(f);}}
