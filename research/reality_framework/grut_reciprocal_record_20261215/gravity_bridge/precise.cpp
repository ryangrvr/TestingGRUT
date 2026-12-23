// Lowest level of the two-bank lock in charge sector q, by Sturm counting in quadruple precision.
// precise k pump cut -> E0 E1 for q=0,1 (I=1.7)
#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
typedef __float128 Q;
int main(int c,char**v){
    Q k=atof(v[1]),P=strtoflt128(v[2],0),I=Q(17)/10;long N=atol(v[3]);Q K=k*k/I;double out[2];
    for(int q=0;q<2;q++){
        std::vector<Q> d(N),o(N);
        // squared raising elements; off-diagonal squared = (K r_n r_{n+q}/2k^2)^2
        auto r2=[&](Q n){return (n+1)*(n+2*k)*(1-2*n/P)*(1-(2*n+1)/P);};
        for(long i=0;i<N;i++){Q n=i;d[i]=K*(n/k+(n+q)/k+n*(n+q)/(k*k));o[i]=K*K*r2(n)*r2(n+q)/(4*k*k*k*k);}
        Q lo=-K/k,hi=5;
        for(int it=0;it<70;it++){
            Q E=(lo+hi)/2,s=d[0]-E;bool below=s<0;
            for(long i=1;i<N&&!below;i++){s=d[i]-E-o[i-1]/s;below=s<0;}
            (below?hi:lo)=E;
        }
        out[q]=(double)((lo+hi)/2+K/k-1/(8*I));
    }
    printf("%.15g %.15g\n",out[0],out[1]);
}
