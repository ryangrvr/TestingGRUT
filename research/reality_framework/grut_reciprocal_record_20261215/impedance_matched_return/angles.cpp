// Same mechanical switching schedule, interpolate the active chart smoothly.
#define RETURN_WAVE
#include "../autonomous_emergence/return.cpp"
int main(int argc,char**argv){
    assert(argc==3);Sim x(argv[1],5);ofstream out(argv[2],ios::binary);
    double c=sqrt(1.5)/27;
    for(int k=1;k<=12;k++){
        I t=1050*unit+llround(k*unit/c);x.run(t);
        for(int j=x.raw;j<x.m;j++){
            Flight f=x.f[j];double a=f.s==HIGH?1:0;
            if(f.s==UP||f.s==DOWN){
                a=double(f.next-t)/x.duration(j,f.s);
                if(f.s==UP)a=1-a;
            }
            out.write((char*)&a,sizeof(double));
        }
    }
}
