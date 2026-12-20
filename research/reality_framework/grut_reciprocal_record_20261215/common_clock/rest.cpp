#include "route.hpp"
int main(int argc,char **argv) {
    if(argc!=9)return 2;
    Support g(argv[1]);uint64_t seed=stoull(argv[2]);
    Quiet rest;
    Clock<Quiet> clock(g,rest,stoi(argv[4]),stoi(argv[5]),stoi(argv[6]),stod(argv[7]),stod(argv[8]),seed);
    Search<Quiet> search(clock,seed,stod(argv[3]));
    search.run();
}
