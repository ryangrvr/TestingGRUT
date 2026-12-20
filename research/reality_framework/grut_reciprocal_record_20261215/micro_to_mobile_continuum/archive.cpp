// Compare against the unmodified nonlinear equations in the previous packet.
#define GRUT_COMPLETION
#include "../common_clock/waves.hpp"
int main(int argc,char** argv){
    assert(argc==4);
    Support g(argv[1]);
    while(g.ne<int(g.edges.size()))g.add();
    Field a(g,10,1);
    ifstream in(argv[2],ios::binary);ofstream out(argv[3],ios::binary);
    for(int k=0;k<2;++k){
        in.read(reinterpret_cast<char*>(a.x.data()),sizeof(double)*a.x.size());assert(in);
        a.energy(g);
        out.write(reinterpret_cast<char*>(a.d.data()),sizeof(double)*a.d.size());
    }
    assert(out);
}
