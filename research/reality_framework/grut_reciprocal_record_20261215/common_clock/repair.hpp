// Compiled inside Search in the optional loop extension.
int local_length=0;
vector<int> local_path;
long long additional=0;
int ring_count=0,peak_queue=0;

void repair(int root,int target,int port) {
    if(local_length==3)return;
    long long start=c.hops;
    vector<int> path;
    if(local_length==5) {
        path=local_path;
        path.push_back(target);
    } else {
        // At each queued node the packet goes out from the root and comes back.
        // A repeated neighbor must be reached to read its visited mark.
        vector<vector<int>> queue={{root}};
        set<int> seen_now={root};
        for(int i=0;i<int(queue.size()) && path.empty();++i) {
            peak_queue=max(peak_queue,int(queue.size())-i);
            auto chain=queue[i];
            for(int j=1;j<int(chain.size());++j)go(chain[j-1],chain[j]);
            int x=chain.back();
            for(int p=0;p<6;++p){
                int y=a[x].port[p];if(y<0)continue;
                go(x,y);
                bool new_visit=seen_now.insert(y).second;
                go(y,x);
                if(!new_visit)continue;
                auto next=chain;next.push_back(y);
                if(y==target){path=next;break;}
                queue.push_back(next);
            }
            for(int j=int(chain.size())-1;j>0;--j)go(chain[j],chain[j-1]);
        }
    }
    assert(path.size()>=6 && path.front()==root && path.back()==target);
    // Deliver and acknowledge one route registration along the old path.
    // The closing bond's registration is bundled in its creation.
    vector<int> actual={(port%2?1:-1)*(c.g.ne+1)};
    for(int j=1;j<int(path.size());++j){
        int x=path[j-1],y=path[j];
        go(x,y);
        int p=0;while(p<6 && a[x].port[p]!=y)++p;assert(p<6);
        actual.push_back((p%2?-1:1)*(c.g.ids[x][p]+1));
    }
    for(int j=int(path.size())-1;j>0;--j)go(path[j],path[j-1]);
    additional+=c.hops-start;
    assert(actual==c.g.rings.at(ring_count));
    ++ring_count;
}
