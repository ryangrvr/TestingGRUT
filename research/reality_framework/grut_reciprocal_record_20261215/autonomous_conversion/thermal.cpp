#include "converter.hpp"
int main(int argc,char**v){
    assert(argc==9);
    string mode=v[7];Converter a(v[1],stoi(v[3]),stoi(v[4]),stod(v[5]),mode=="cos");
    a.closed=mode=="closed";
    a.runHeat(v[2],stoi(v[6]),stoi(v[8]));
}
