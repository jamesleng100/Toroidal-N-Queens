// Generate canonical closures using sub12-atoms files for the largest sizes.
// sub12-combine rows work-directory [max-excess [--extensions]]
#include "sub12_common.hpp"

namespace {
constexpr int MAXPINS=5;
struct Contact {
    Diagram g;
    int d,k=0,rotations=255;
    struct Pin {int c,v,f;};
    Pin p[MAXPINS];
};
vector<Contact> contacts[N+1];
set<Code> known_contacts[N+1];
void prepare(const Diagram& g,Colors pins) {
    int k=0;
    for(int u:pins) k+=bits(u);
    if(k<3 || k>budget+2 || g.n+4>goal) return;
    int d=2*(g.edges()+k)-3*g.n-2;
    assert(d>=k-2);
    if(d>budget) return;
    Linear f(g,true,pins);
    if(!f.circuit(g,pins)) return;
    Canonical key(g,pins);
    if(!known_contacts[g.n].insert(key.key).second) return;
    Contact z{};
    if(key.aut>1) {
        set<Code> exact;
        for(int j=0;j<8;++j)
            if(!exact.insert(Canonical(g,pins,1<<j).key).second) z.rotations^=1<<j;
    }
    z.g=g;z.d=d;
    for(int c=0;c<4;++c) EACH(i,pins[c]) z.p[z.k++]={c,i,f.a[c][i][0]};
    contacts[g.n].push_back(z);
}
void project(const Diagram& g,int d) {
    // Turn one or two entire blocks into pins. When two are needed
    // their colors differ, and at least one has size two.
    if(g.n+4<=goal) for(int c=0;c<4;++c) EACH(i,g.reps(c)) {
        int B=g.b[c][i];
        if(bits(B)<2) continue;
        Diagram h=g;
        h.clear(c,B);
        Colors pins{};
        pins[c]=B;
        if(bits(B)>=3) prepare(h,pins);
        if(d+2>budget) continue;
        for(int b=0;b<c;++b) EACH(j,g.reps(b)) {
            int D=g.b[b][j];
            if(bits(D)<2 || bits(B)+bits(D)>budget+2) continue;
            h.clear(b,D);
            pins[b]=D;
            prepare(h,pins);
            pins[b]=0;
            h.put(b,D);
        }
    }
    // Delete one row and change every other incidence of its blocks into
    // a pin. At excess three one additional independent pair of pins
    // can occupy the deleted cubic vertex's missing color.
    if(d+1>budget) return;
    for(int v=0;v<g.n;++v) {
        Diagram h(g.n-1);
        Colors pins{};
        for(int c=0;c<4;++c) EACH(i,g.reps(c)) {
            int B=g.b[c][i];
            if(bits(B)==1) continue;
            int down=(B&((1<<v)-1))|((B>>(v+1))<<v);
            if(B>>v&1) pins[c]=down;
            else h.put(c,down);
        }
        prepare(h,pins);
        if(d+3>budget) continue;
        for(int c=0;c<4;++c) if(!pins[c]) EACH(i,h.reps(c)) {
            int D=h.b[c][i];
            if(bits(D)!=2) continue;
            h.clear(c,D);
            pins[c]=D;
            prepare(h,pins);
            pins[c]=0;
            h.put(c,D);
        }
    }
}
bool uniform(const Diagram& g) {
    for(int c=1;c<4;++c) for(int v=0;v<g.n;++v) if(g.b[c][v]!=g.b[0][v]) return false;
    return true;
}
// Choose a matrix T with L_{q[c]} T = s[c] L_c. Thus a frequency
// in the original column q[c] is multiplied by s[c] in the new column c.
Colors scales(const Colors& q) {
    constexpr int x[]={1,0,1,1}, y[]={0,1,1,-1};
    auto det=[&](int i,int j){return x[q[i]]*y[q[j]]-x[q[j]]*y[q[i]];};
    int D=det(0,1),a=det(2,1),b=det(0,2),c=det(3,1),d=det(0,3);
    assert(c*b==-a*d);
    return {b*D,a*D,a*b,c*b};
}
string dir;
bool extensions_only=false;
struct Build {
    int n,target;
    string path;
    Bank& db;
    int64_t resumed=0;
    double saved=secs();
    uint64_t tried=0,kept=0;
    Build(int size,int d):n(size),target(d),
        path(dir+"/c-"+to_string(n)+"-"+to_string(target)),db(flats[n][target]) {
        resumed=db.read(path);
    }
    void report(string phase) const {
        cerr<<"n="<<n<<" d="<<target<<' '<<phase<<" records="<<db.size()<<" tried="<<tried
            <<" kept="<<kept<<" cpu="<<secs()<<"s\n";
    }
    template<typename F> void each(int s,int d,int stage,F f) {
        int64_t key=int64_t(stage)<<32;
        if(resumed>=key+(1LL<<32)) return;
        auto keys=flats[s][d].ordered();
        for(size_t i=max(int64_t(0),resumed-key);i<keys.size();++i) {
            f(decode(s,keys[i]));
            if((i%64==0 || s<=5) && secs()-saved>=35.) {
                report("stage="+to_string(stage)+" i="+to_string(i)+"/"+to_string(keys.size()));
                db.save(path,key+i+1);
                saved=secs();
            }
        }
    }
    void join() {
        for(int s=2;s<=n-s;++s) for(int i=s%2;i<=target;i+=2) {
            int t=n-s,j=target-i;
            each(t,j,4*s+i,[&](const Diagram& b) {
                for(auto const& entry:flats[s][i].data) {
                    auto a=decode(s,entry.first);
                    bool one=uniform(a)||uniform(b);
                    for(auto q:group) {
                        Diagram g=combine(a,b,q);
                        for(int c=0;c<4;++c) EACH(u,a.reps(c)) EACH(v,b.reps(q[c])) {
                            Diagram h=g;
                            h.merge(c,u,v+s);
                            record(h,db);
                        }
                        if(one) break;
                    }
                }
            });
        }
    }
    // Glue two systems together identifying a single row. Their other
    // degrees of freedom are independent after translating that row to 0.
    void glue() {
        for(int s=2;s<=n-s+1;++s) for(int i=s%2;i<target;i+=2) {
            int t=n-s+1,j=target-i-1;
            each(t,j,40+4*s+i,[&](const Diagram& b) {
                for(auto const& entry:flats[s][i].data) {
                    auto a=decode(s,entry.first);
                    bool one=uniform(a)||uniform(b);
                    auto points=[](const Diagram& h) {
                        int p=(1<<h.n)-1;
                        for(int k=0;k<h.n;++k) {
                            int twins=h.b[0][k]&h.b[1][k]&h.b[2][k]&h.b[3][k];
                            if(k!=lo(twins)) p^=1<<k;
                        }
                        return p;
                    };
                    for(auto q:group) {
                        EACH(u,points(a)) EACH(v,points(b)) {
                            Diagram g=a;g.n=n;
                            for(int c=0;c<4;++c) EACH(w,b.reps(q[c])) {
                                int B=b.b[q[c]][w];
                                int mask=((B&((1<<v)-1))|((B>>(v+1))<<v))<<s;
                                g.put(c,mask|((B>>v&1)?a.b[c][u]:0));
                            }
                            record(g,db);
                        }
                        if(one) break;
                    }
                }
            });
        }
    }
    void close(const Diagram& g) {
        Linear h(g);
        assert(excess(g.n,2*g.n-h.dim)==target);
        record(h.closure(),db);
    }
    void graft() {
        for(int s=4;s<n;++s) for(int d=s%2;d<target;d+=2) {
            each(s,d,80+4*s+d,[&](const Diagram& a) {
                Linear old(a);
                Colors reps{};
                for(int c=0;c<4;++c) reps[c]=a.reps(c);
                for(auto const& z:contacts[n-s]) if(d+z.d<=target) EACH(j,z.rotations) {
                    auto q=group[j];
                    Colors back{};
                    for(int c=0;c<4;++c) back[q[c]]=c;
                    int pick[MAXPINS]{},coeff[MAXPINS]{},col[MAXPINS]{};
                    auto scl=scales(q);
                    for(int i=0;i<z.k;++i) {
                        col[i]=back[z.p[i].c];
                        coeff[i]=mod(z.p[i].f*scl[col[i]]);
                    }
                    auto visit=[&](auto&& self,int k,int common)->void {
                        if(k<z.k) {
                            int c=col[k];
                            EACH(u,reps[c]) {
                                pick[k]=u;
                                self(self,k+1,common&a.b[c][u]);
                            }
                            return;
                        }
                        // If all pins meet a single old row, use glue
                        // or join, followed by a rank increase if needed.
                        if(common) return;
                        ++tried;
                        int cost=d+z.d;
                        for(int l=0;l<old.dim;++l) {
                            int64_t term=0;
                            for(int i=0;i<z.k;++i)
                                term+=int64_t(coeff[i])*old.a[col[i]][pick[i]][l];
                            if(term%P) {cost+=2;break;}
                        }
                        if(cost!=target) return;
                        ++kept;
                        Diagram g=combine(a,z.g,q);
                        for(int i=0;i<z.k;++i) g.merge(col[i],pick[i],s+z.p[i].v);
                        close(g);
                    };
                    visit(visit,0,(1<<s)-1);
                }
            });
            if(n>=10) report("graft s="+to_string(s)+" d="+to_string(d));
        }
    }
    void raise_rank() {
        if(target<2) return;
        each(n,target-2,160,[&](const Diagram& a) {
            for(int c=0;c<4;++c) {
                int reps=a.reps(c);
                EACH(i,reps) EACH(j,reps&((1<<i)-1)) {
                    Diagram g=a;
                    g.merge(c,i,j);
                    close(g);
                }
            }
        });
    }
    void atoms() {
        if(n<10) {
            Catalog cat;
            cat.generate(n,target,n>=6);
        } else for(int q=0;q<=target;++q) {
            string input=dir+"/a-"+to_string(n)+"-"+to_string(target)+"-"+to_string(q);
            Bank source;
            if(source.read(input,true)!=-1) throw runtime_error("Incomplete "+input);
            for(auto const& [key,count]:source.data) {
                auto g=decode(n,key);
                assert(g.edges()-(3*n-2+target)/2==1);
                db.put(key,count);
            }
        }
    }
    void run() {
        if(resumed==-1) {report("cached");return;}
        bool stage=n==goal && n>=11 && target>=2;
        if(resumed!=-2) {
            if(!resumed && !stage && n+2>=goal) atoms();
            if(n>=9) report("begin");
            join();
            glue();
            if(n>=9) report("joined");
            graft();
            raise_rank();
            if(stage) db.save(path,-2,true);
        }
        // The deferred top-size atoms have stress dimension one. All
        // other dimensions are complete in the sorted -2 checkpoint.
        if(stage) {
            report("extensions");
            if(extensions_only) return;
            atoms();
        } else assert(resumed!=-2);
        db.save(path,-1,true);
        report("complete");
    }
};
void generate() {
    for(int n=2;n<=goal;++n) {
        for(int d=n%2;d<=budget;d+=2) {
            if(n+3<=goal) {
                Catalog cat;
                cat.generate(n,d);
                for(auto const& g:cat.list) project(g,d);
            }
            Build(n,d).run();
        }
    }
}
} // namespace
int main(int argc,char** argv) {
    if(argc<3 || argc>5) return 2;
    init();
    goal=atoi(argv[1]);budget=argc>=4?atoi(argv[3]):2+goal%2;
    if(goal<8 || goal>N || budget<0 || budget>3 || budget%2!=goal%2) return 2;
    dir=argv[2];
    if(argc==5) {
        if(string(argv[4])!="--extensions" || goal<11 || budget<2) return 2;
        extensions_only=true;
    }
    generate();
}
