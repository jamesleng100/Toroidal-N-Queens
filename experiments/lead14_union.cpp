// An alternative count. Close every whole odd circuit over simple
// underlying graphs, even with two-edge cuts. Combine these closures
// with the attached systems, then compute weights only after deduplication.
// This bypasses the direct/attached separation and the uncolored orbit
// multipliers, using colored orbit counts instead.
#define main lead14_command
#include "lead14.cpp"
#undef main

int main(int argc,char **argv) {
    int n=argc==1?14:atoi(argv[1]);
    if((n!=12 && n!=14) || argc>2) return 2;
    init();
    const int m=n-1;
    Stats stats;
    Wide even=0;
    {
        Graphs all(n,false,true);
        cerr<<"uncolored graphs="<<all.list.size()<<" cpu="<<cpu()<<"s\n";
        size_t k=0;
        for(const auto& h:all.list) {
            if(h.strong()) Paint(h,stats,CUBIC,-1,1,1,true);
            for(int v=0;v<n;++v) if(h.orbit[v]==v) {
                int mult=int(count(h.orbit,h.orbit+n,v));
                Paint(h,stats,TRIPLE,v,mult,1,true);
            }
            for(const auto& item:circuits[n])
                even=plus_checked(even,item.second.count);
            for(const auto& item:circuits[m])
                close_and_record(item.second.g);
            circuits[n].clear();
            circuits[m].clear();
            if(++k%50==0)
                cerr<<"uncolored processed="<<k<<" closures="<<flat[m].size()
                    <<" cpu="<<cpu()<<"s\n";
        }
    }
    cout<<"D_"<<n<<"="<<decimal(even)<<endl;
    cerr<<"before attachments="<<flat[m].size()<<" cpu="<<cpu()<<"s\n";
    build_contacts(m,0);
    graft(m);
    cerr<<"after attachments="<<flat[m].size()<<" cpu="<<cpu()<<"s\n";
    Wide by_dim[2]{};
    int counts[2]{};
    for(const auto& item:flat[m]) {
        int e=0;
        for(int c=0;c<4;++c) e+=m-int(item.second.g.reps(c).size());
        int k=(e>target(m)+1);
        Refine r(item.second,true);
        by_dim[k]=plus_checked(by_dim[k],r.total);
        ++counts[k];
    }
    if(n%4!=0) even=-even;
    cout<<"orbit counts "<<counts[0]<<" and "<<counts[1]<<'\n';
    cout<<"weights "<<decimal(by_dim[0])<<" and "<<decimal(by_dim[1])<<'\n';
    cout<<"b_"<<m<<"="<<decimal(plus_checked(by_dim[0],by_dim[1]))<<'\n';
    cout<<"b_"<<n<<"="<<decimal(even)<<endl;
    cerr<<"cpu="<<cpu()<<"s\n";
}
