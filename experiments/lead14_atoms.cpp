// Test the closed formula for the refinements of each odd atom with
// more than one stress dimension. See notes/lead14.md.
#define main lead14_command
#include "lead14.cpp"
#undef main

namespace {
struct Value {
    string shape;
    Wide weight;
};
Value formula(const Weighted &e) {
    const Diagram& g=e.g;
    const int m=g.n;
    Forms stress(m,true);
    int pairs=0,triples=0,dup=0,quartic=0;
    int degree[N]{};
    Wide weight=e.count;
    for(int c=0;c<4;++c) for(int v:g.reps(c)) {
        int mask=g.block[c][v],size=bits(mask);
        stress.impose(stress.sum(c,mask));
        if(size==1) continue;
        for(int b=mask;b;b&=b-1) ++degree[least(b)];
        pairs+=size==2;
        triples+=size==3;
        weight=times_checked(weight,(size%2?1:-1)*fact[size-1]);
    }
    if(!covers(stress)) return {"uncovered",0};
    if(m==3) {
        assert(stress.dim==4 && triples==4 && e.count==1);
        return {"collapsed",48};
    }
    for(int u=0;u<m;++u) {
        assert(degree[u]>=3);
        quartic+=degree[u]==4;
        for(int v=0;v<u;++v) {
            int k=0;
            for(int c=0;c<4;++c) k+=g.block[c][u]==g.block[c][v];
            assert(k<=1 || k==4);
            dup+=k==4;
        }
    }
    if(dup) {
        assert(dup==1 && stress.dim==3 && triples==3);
        assert(pairs==3*(m-1)/2-2);
        return {"duplicate",times_checked(-3,weight/2)};
    }
    assert(stress.dim==2 && quartic+triples==3);
    assert(pairs+2*triples==target(m)+2);
    // Projective classes of the nonzero linear forms at cubic rows.
    vector<pair<int,int>> classes;
    for(int u=0;u<m;++u) if(degree[u]==3) {
        const auto& a=stress.a[stress.a[2][u]==Form{}?3:2][u];
        bool seen=false;
        for(auto [x,y]:classes)
            seen|=!residue(int64_t(x)*a[1]-int64_t(y)*a[0]);
        if(!seen) classes.push_back({a[0],a[1]});
    }
    int groups=int(classes.size());
    assert((quartic==0 && groups==3) || (quartic==1 && groups==2) ||
           (quartic==2 && groups==3) || (quartic==3 && (groups==2 || groups==4)));
    int twice=2-quartic*(4-groups);
    assert(twice%2==0);
    return {to_string(quartic)+"_"+to_string(groups),times_checked(weight,twice/2)};
}
}

int main(int argc,char **argv) {
    if(argc!=3) return 2;
    int top=atoi(argv[1]), field=atoi(argv[2]);
    if((top!=13 && top!=11) || (field && top>11)) return 2;
    init();
    build_contacts(top,field);
    for(int m=3;m<=top;m+=2) {
        graft(m);
        map<string,pair<int,Wide>> hist;
        Wide sum=0;
        for(const auto& item:flat[m]) {
            auto val=formula(item.second);
            Refine r(item.second);
            assert(val.weight==r.total);
            auto &entry=hist[val.shape];
            ++entry.first;
            entry.second=plus_checked(entry.second,val.weight);
            sum=plus_checked(sum,val.weight);
        }
        if(m>3) {
            Wide even=0;
            for(const auto& item:flat[m-1]) even=plus_checked(even,item.second.count);
            Wide mult=(m-1)%4==0?-12:12;
            assert(hist.at("duplicate").second==mult*m*(m-1)/2*even);
        }
        for(const auto& [shape,z]:hist)
            cout<<field<<','<<m<<','<<shape<<','<<z.first<<','<<decimal(z.second)<<'\n';
        cout<<field<<','<<m<<",all,"<<flat[m].size()<<','<<decimal(sum)<<endl;
        cerr<<"p="<<field<<" m="<<m<<" cpu="<<cpu()<<"s\n";
        flat[m].clear();
    }
    return 0;
}
