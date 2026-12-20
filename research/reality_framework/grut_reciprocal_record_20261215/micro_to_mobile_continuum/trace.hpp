// Included inside Clock in the temporary build. No decisions or PRNG calls.
vector<long long> traffic=vector<long long>(g.edges.size());
int crossed=-1;
bool recording=false;
void observe(int i) {
    cerr<<setprecision(17);
    auto &z=g.tiles[i];
    if(first<0 && 100*g.lost>g.nf){
        assert(z.on);
        int n=0,rank=0,equal=0,active=0;
        auto used=[&](const Tile &w){return traffic[w.e]+traffic[w.f];};
        for(int j=0;j<g.nt;++j) {
            auto &w=g.tiles[j];active+=w.on;
            if(max(g.edges[w.e].votes,g.edges[w.f].votes)>18-M)continue;
            ++n;rank+=(used(w)<used(z));equal+=(used(w)==used(z));
        }
        cerr<<"hit "<<t<<" "<<g.n<<" "<<g.nf<<" "<<g.lost<<" "<<i<<" "
            <<g.edges[z.e].votes<<" "<<g.edges[z.f].votes<<" "<<traffic[z.e]<<" "
            <<traffic[z.f]<<" "<<n<<" "<<rank<<" "<<equal<<" "<<active<<" "<<g.nt<<" "
            <<M<<" "<<flips+1<<"\n";
        crossed=i;recording=true;
    }
    if(recording && crossed==i && !z.on){
        cerr<<"restored "<<t<<" "<<g.nf<<" "<<g.lost<<"\n";recording=false;
    }
}
void report() {
    cerr<<"terminal";
    for(int i=0;i<g.nt;++i)if(g.tiles[i].on)cerr<<" "<<i;
    cerr<<"\n";
}
