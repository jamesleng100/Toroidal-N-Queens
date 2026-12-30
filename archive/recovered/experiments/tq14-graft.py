from pathlib import Path
src=Path('experiments/lead12.cpp').read_text()
def cut(start,end): return src[src.index(start):src.index(end)]
s=Path('/tmp/tq14-start.cpp').read_text()
s+=cut('// A closed system splits','int target(int n)')
s+='''int target(int n) {return (3*n-1)/2;}
void close_and_record(const Diagram& g) {
    auto a=solve(g);
    if(2*g.n-a.dim!=target(g.n)) return;
    Diagram h(g.n);
    for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) for(int u=0;u<v;++u)
        if(a.a[c][u]==a.a[c][v]) h.put(c,h.block[c][u]|(1<<v));
    if(atom(h)) record(h,flat[g.n]);
}

'''
s+=cut('Diagram combine(','int determinant(')
s+=cut('// For three distinct attachment','map<string,Wide> table;')
s=s.replace('''            if(ok) out.push_back({u,v,w});''','''            if(!x) {
                // Equal old labels would give a single join. If the
                // labels are different, their differences are dependent.
                if(u==v || u==w || v==w) continue;
                const auto& l=f.a[c[0]];
                int j=0;
                while(j<f.dim && l[u][j]==l[v][j]) ++j;
                assert(j<f.dim);
                int64_t a0=l[u][j]-l[v][j],b0=l[u][j]-l[w][j];
                for(int k=0;k<f.dim;++k)
                    if(residue(a0*(l[u][k]-l[w][k])-b0*(l[u][k]-l[v][k]))) {
                        ok=false; break;
                    }
            }
            if(ok) out.push_back({u,v,w});''')
s+='''// A lifted closure bounds the rational rank of every refinement.
// If its defect is at least two, compute the defect on each actual
// refinement separately, since only those with a double drop matter.
int lift(const Diagram& g) {
    int old=P;
    P=GENERIC;
    int d=2*g.n-solve(g).dim-target(g.n);
    P=old;
    assert(d>=0);
    return d;
}
Wide plus_checked(Wide x,Wide y) {
    Wide out;
    if(__builtin_add_overflow(x,y,&out)) abort();
    return out;
}
Wide times_checked(Wide x,Wide y) {
    Wide out;
    if(__builtin_mul_overflow(x,y,&out)) abort();
    return out;
}
struct Refine {
    vector<Item> blocks,parts;
    int n,defect;
    Wide total=0,second=0;
    void finish(Wide weight) {
        total=plus_checked(total,weight);
        if(defect>=2) {
            Diagram g(n);
            for(auto [c,mask]:parts) g.put(c,mask);
            int d=lift(g);
            assert(d<=2);
            if(d==2) second=plus_checked(second,weight);
        }
    }
    void visit(int i,int mask,Wide weight,const Forms& f) {
        if(i==int(blocks.size())) {finish(weight); return;}
        auto [c,all]=blocks[i];
        if(!mask) mask=all;
        int s=bits(mask);
        parts.emplace_back(c,mask);
        visit(i+1,0,times_checked(weight,(s&1?1:-1)*fact[s-1]),f);
        parts.pop_back();
        if(f.dim<=1 || s==1) return;
        int optional=mask&(mask-1);
        for(int rest=optional;rest;rest=(rest-1)&optional) {
            int part=mask^rest,t=bits(part);
            Forms h=f;
            if(h.impose(f.sum(c,part)) && covers(h)) {
                parts.emplace_back(c,part);
                visit(i,rest,times_checked(weight,(t&1?1:-1)*fact[t-1]),h);
                parts.pop_back();
            }
        }
    }
    explicit Refine(const Weighted& a):n(a.g.n),defect(P==GENERIC?0:lift(a.g)) {
        Forms f(n,true);
        int edges=0;
        for(int c=0;c<4;++c) for(int v:a.g.reps(c)) {
            int mask=a.g.block[c][v];
            f.impose(f.sum(c,mask));
            blocks.emplace_back(c,mask);
            edges+=bits(mask)-1;
        }
        assert(edges-f.dim==target(n));
        assert(f.dim>=2);
        if(!covers(f)) return;
        visit(0,0,a.count,f);
    }
};

void run_graft(int n,int last,int field) {
    int idx=0;
    while(idx<NF && fields[idx]!=field) ++idx;
    if(idx==NF) exit(2);
    P=field?field:GENERIC;
    Diagram g(2);
    for(int c=0;c<4;++c) g.put(c,3);
    record(g,flat[2]);
    Contact one{Diagram(1),{}};
    for(int k=0;k<3;++k) one.anchors[k]={k,0};
    contacts[1].push_back(one);
    for(int k=4;k<last;k+=2) {
        Stats s;
        enumerate(k,1u<<idx,true,s);
        for(auto& item:circuits[k]) {
            const auto& a=item.second;
            flat[k].emplace(item.first,a);
            prepare(a.g);
        }
        for(auto& item:circuits[k-1]) prepare(item.second.g);
        cerr<<"n="<<k<<" atoms="<<flat[k].size()<<" triple sources="
            <<circuits[k-1].size()<<" contacts="<<contacts[k-1].size()<<" cpu="<<cpu()<<"s\\n";
        circuits[k].clear();
        circuits[k-1].clear();
    }
    for(int m=n;m<=last;m+=2) {
        graft(m);
        Wide sum=0,second=0;
        int hist[20]{};
        for(const auto& item:flat[m]) {
            Refine v(item.second);
            sum=plus_checked(sum,v.total);
            second=plus_checked(second,v.second);
            ++hist[v.defect];
        }
        cerr<<"field="<<field<<" m="<<m<<" grafts="<<flat[m].size()<<" lift=";
        for(int j=0;j<20;++j) if(hist[j]) cerr<<j<<"->"<<hist[j]<<" ";
        cerr<<"cpu="<<cpu()<<"s\\n";
        cout<<field<<','<<m<<",graft,"<<decimal(sum)<<'\\n'
            <<field<<','<<m<<",double,"<<decimal(second)<<endl;
        flat[m].clear();
    }
}
} // namespace

int main(int argc,char** argv) {
    if(argc<3) return 2;
    init();
    string mode=argv[1];
    int n=atoi(argv[2]);
    if(mode=="direct") {
        int shard=0,shards=1;
        if(argc==5) {shard=atoi(argv[3]);shards=atoi(argv[4]);}
        if((argc!=3 && argc!=5) || n<4 || n>N || n%2 || shard<0 || shard>=shards) return 2;
        direct(n,n==14?1:(1<<NF)-1,shard,shards);
    } else if(mode=="graft") {
        if(argc!=4 || n<3 || n>=N || n%2==0) return 2;
        int field=atoi(argv[3]);
        if(field && n>11) return 2;
        run_graft(3,n,field);
    } else return 2;
}
'''
Path('experiments/lead14.cpp').write_text(s)
