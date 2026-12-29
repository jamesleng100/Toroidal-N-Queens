// Leading connected coefficients via rooted uncolored graphs.
// See notes/lead14.md. g++ -std=c++17 -O2 experiments/lead14.cpp -o /tmp/tq14
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <map>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace std;
namespace {
constexpr int N=14, GENERIC=100000007, NF=7;
constexpr int fields[NF]={0,5,7,11,13,17,19};
int P=GENERIC;
constexpr int64_t fact[]={1,1,2,6,24,120,720,5040,40320,362880,3628800,
                            39916800,479001600,6227020800LL,87178291200LL};
using Wide=__int128_t;
string decimal(Wide x) {
    if(x<0) return "-"+decimal(-x);
    return (x<10 ? string() : decimal(x/10))+char('0'+int(x%10));
}
double cpu() {return double(clock())/CLOCKS_PER_SEC;}
constexpr int directions[4][2] = {{1,0},{0,1},{1,1},{1,-1}};
using Colors = array<int,4>;
vector<Colors> group;

int bits(int b) { return __builtin_popcount(b); }
int least(int b) { assert(b); return __builtin_ctz(unsigned(b)); }
int residue(int64_t x) {
    if(P==GENERIC) {x%=GENERIC; return int(x>=0?x:x+GENERIC);}
    x%=P; return int(x>=0?x:x+P);
}

int inverse(int x) {
    static array<pair<int,int>,32768> cache{};
    assert(0<x && x<P);
    if(P<20) {
        static int inv[20][20]{};
        int& v=inv[P][x];
        if(!v) {while(x*v%P!=1) ++v;}
        return v;
    }
    auto& slot=cache[(unsigned(x)*2654435761u)>>17];
    if(slot.first==x) return slot.second;
    int64_t a=x;
    int t=1;
    for(int e=P-2;e;e>>=1) {
        if(e&1) t=residue(a*t);
        a=residue(a*a);
    }
    assert(residue(int64_t(x)*t)==1);
    slot={x,t};
    return t;
}

struct Diagram {
    int n;
    int block[4][N]{};
    explicit Diagram(int count=0) : n(count) {
        for(auto &a:block) for(int i=0;i<n;++i) a[i]=1<<i;
    }
    void put(int c,int mask) {
        for(int b=mask;b;b&=b-1) block[c][least(b)]=mask;
    }
    vector<int> reps(int c) const {
        vector<int> r;
        for(int i=0;i<n;++i) if(i==least(block[c][i])) r.push_back(i);
        return r;
    }
};

// A labelling chosen by vertex profiles. Append a vertex with minimal
// ordered block sizes and minimal references back to previous vertices.
// Continuations are searched for all ties, in every color orientation.
using Code = array<uint32_t,N>;
struct Canonical {
    Code key;
    int64_t aut=0;
    explicit Canonical(const Diagram& g) {
        key.fill(UINT32_MAX);
        for(auto q:group) {
            Code profiles{};
            for(int v=0;v<g.n;++v) for(int c:q)
                profiles[v]=16*profiles[v]+bits(g.block[c][v]);
            for(auto &x:profiles) x<<=16;
            Code history{};
            auto visit=[&](auto&& self,int available,int index)->void {
                if(!available) {
                    if(history<key) { key=history; aut=0; }
                    if(history==key) ++aut;
                    return;
                }
                uint32_t mini=UINT32_MAX;
                int tied=0;
                for(int a=available;a;a&=a-1) {
                    int v=least(a);
                    if(profiles[v]<mini) { mini=profiles[v]; tied=0; }
                    if(profiles[v]==mini) tied|=1<<v;
                }
                history[index]=mini;
                if(lexicographical_compare(key.begin(),key.begin()+index+1,
                                           history.begin(),history.begin()+index+1)) return;
                for(int a=tied;a;a&=a-1) {
                    int v=least(a);
                    auto prev=profiles;
                    for(int k=0;k<4;++k) {
                        int c=q[k], shift=4*k;
                        if(!(profiles[v]&(15u<<shift))) {
                            for(int b=g.block[c][v]&available;b;b&=b-1)
                                profiles[least(b)]|=unsigned(index+1)<<shift;
                        }
                    }
                    self(self,available^(1<<v),index+1);
                    profiles=prev;
                }
            };
            visit(visit,(1<<g.n)-1,0);
        }
        assert(aut && (8*fact[g.n]) % aut == 0);
    }
};

struct Weighted {Diagram g; int64_t count;};
map<Code,Weighted> flat[N+1], circuits[N+1];
void record(const Diagram &g,map<Code,Weighted>& bank) {
    Canonical k(g);
    bank.emplace(k.key,Weighted{g,8*fact[g.n]/k.aut});
}

// Maintain free coordinates directly by substitution. The coordinates
// being represented are linear forms, one for each vertex and color.
constexpr int M=2*N;
using Form=array<int,M>;
struct Forms {
    int n, dim;
    Form a[4][N]{};
    Forms(int count,bool dual=false) : n(count),dim(2*n) {
        for(int i=0;i<n;++i) for(int c=0;c<4;++c) {
            int t=dual?(c+2)%4:c;
            for(int j=0;j<2;++j)
                a[c][i][2*i+j]=residue((dual&&c<2?-1:1)*directions[t][j]);
        }
    }
    bool impose(Form r) {
        int p=0;
        while(p<dim && !r[p]) ++p;
        if(p==dim) return false;
        --dim;
        int t=inverse(r[p]);
        r[p]=r[dim];
        for(int j=0;j<dim;++j) r[j]=residue(int64_t(r[j])*t);
        for(auto &col:a) for(int v=0;v<n;++v) {
            auto& f=col[v];
            auto x=int64_t(f[p]);
            f[p]=f[dim]; f[dim]=0;
            if(x) for(int j=0;j<dim;++j) f[j]=residue(f[j]-x*r[j]);
        }
        return true;
    }
    Form sum(int c,int mask) const {
        Form r{};
        for(int b=mask;b;b&=b-1) {
            const auto& f=a[c][least(b)];
            for(int j=0;j<dim;++j) r[j]+=f[j];
        }
        for(int j=0;j<dim;++j) r[j]%=P;
        return r;
    }
};

// Underlying simple graphs, with a distinguished quartic vertex
// only in the quartic case. Each set of new neighbors receives consecutive
// names. Quotient by all breadth-first orders and count automorphisms.
using Adjacency=array<uint16_t,N>;
struct Hash {
    size_t operator()(const Adjacency& g) const {
        uint64_t h=0;
        for(unsigned x:g) h=h*1000003+x;
        return h;
    }
};
struct Graph {
    int n;
    Adjacency adj{};
    int64_t aut=0;
    int orbit[N]{};
    explicit Graph(int size):n(size) {for(int i=0;i<n;++i) orbit[i]=i;}
    bool connected(int excluded=0) const {
        int mask=(1<<n)-1;
        int todo=1<<least(mask&~excluded), seen=todo|excluded;
        while(todo) {
            int u=least(todo);
            todo&=todo-1;
            todo|=adj[u]&~seen;
            seen|=adj[u];
        }
        return seen==mask;
    }
    bool strong() const {
        for(int i=0;i<n;++i) for(int j=0;j<i;++j)
            if(!connected((1<<i)|(1<<j))) return false;
        return true;
    }
};
struct Graphs {
    Graph g;
    bool quartic,allow_two_cut;
    unordered_set<Adjacency,Hash> known;
    vector<Graph> list;
    int order[N]{}, name[N]{};
    void relabel(int i,int cnt,int seen) {
        if(i==g.n) {
            Adjacency h{};
            for(int u=0;u<g.n;++u) {
                int mask=0;
                for(int b=g.adj[u];b;b&=b-1) mask|=1<<name[least(b)];
                h[name[u]]=mask;
            }
            known.insert(h);
            if(h==g.adj) {
                ++g.aut;
                for(int v=0;v<g.n;++v) {
                    int a=g.orbit[v], b=g.orbit[name[v]];
                    if(a>b) swap(a,b);
                    if(a!=b) for(int j=0;j<g.n;++j) if(g.orbit[j]==b) g.orbit[j]=a;
                }
            }
            return;
        }
        assert(i<cnt);
        int mask=g.adj[order[i]]&~seen;
        int next=cnt;
        for(int b=mask;b;b&=b-1) order[next++]=least(b);
        do {
            for(int j=cnt;j<next;++j) name[order[j]]=j;
            relabel(i+1,next,seen|mask);
        } while(next_permutation(order+cnt,order+next));
    }
    void finish() {
        if(known.count(g.adj)) return;
        if(allow_two_cut) {
            for(int v=0;v<g.n;++v) if(!g.connected(1<<v)) return;
        } else if(quartic ? !g.connected(1) : !g.strong()) return;
        g.aut=0;
        for(int i=0;i<g.n;++i) g.orbit[i]=i;
        for(int v=0;v<(quartic?1:g.n);++v) {
            order[0]=v; name[v]=0; relabel(0,1,1<<v);
        }
        assert(g.aut && fact[g.n]%g.aut==0);
        list.push_back(g);
    }
    void add(int u,int v) {g.adj[u]|=1<<v; g.adj[v]|=1<<u;}
    void remove(int u,int v) {g.adj[u]^=1<<v; g.adj[v]^=1<<u;}
    void neighbors(int i,int cnt,int start,int left) {
        if(cnt+left<=g.n) {
            for(int j=cnt;j<cnt+left;++j) add(i,j);
            vertex(i+1,cnt+left);
            for(int j=cnt;j<cnt+left;++j) remove(i,j);
        }
        if(!left) return;
        for(int j=start;j<cnt;++j) if(bits(g.adj[j])<3) {
            add(i,j); neighbors(i,cnt,j+1,left-1); remove(i,j);
        }
    }
    void vertex(int i,int cnt) {
        if(i==g.n) {finish(); return;}
        if(i==cnt) return;
        int want=3+(!i && quartic);
        neighbors(i,cnt,i+1,want-bits(g.adj[i]));
    }
    explicit Graphs(int n,bool q,bool loose=false):g(n),quartic(q),allow_two_cut(loose) {vertex(0,1);}
};

int determinant(int i,int j) {
    return directions[i][0]*directions[j][1]-directions[i][1]*directions[j][0];
}

enum Kind {CUBIC, TRIPLE, QUARTIC};
struct Local {int color[3], rel[3];};
vector<Local> options[128];
unsigned supports[2][N+1];
void init() {
    for(int p:fields) if(p) {for(int j=2;j*j<=p;++j) assert(p%j);}
    for(int j=2;j*j<=GENERIC;++j) assert(GENERIC%j);
    Colors q{0,1,2,3};
    do {
        if((q[0]^q[1])==1) group.push_back(q);
        Local z{};
        for(int i=0;i<3;++i) {
            z.color[i]=q[i];
            z.rel[i]=determinant(q[(i+1)%3],q[(i+2)%3]);
        }
        int k=1;
        options[k].push_back(z);
        for(int i=0;i<3;++i) {
            k=4*k+q[i];
            options[k].push_back(z);
        }
    } while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
    for(int same=0;same<2;++same) for(int e=0;e<=N;++e) {
        int delta=(1<<e)+(same?1:-1);
        if(!delta) supports[same][e]|=1;
        for(int j=1;j<NF;++j) if(delta%fields[j]==0) supports[same][e]|=1u<<j;
    }
}

struct Stats {
    Wide value[3][NF]{};
    int64_t success[3]{}, closed[3]{};
};
Forms solve(const Diagram& g) {
    Forms f(g.n);
    for(int c=0;c<4;++c) for(int i=0;i<g.n;++i) {
        int j=least(g.block[c][i]);
        if(i==j) continue;
        Form v{};
        for(int k=0;k<f.dim;++k) v[k]=residue(f.a[c][i][k]-f.a[c][j][k]);
        f.impose(v);
    }
    return f;
}
// For a direct odd circuit, the sole refinement retaining rank and
// coverage is the circuit itself. Reject if any other comparison is
// forced, in which case its closure is counted by grafting instead.
bool closed(const Diagram& g) {
    auto f=solve(g);
    assert(2*g.n-f.dim==(3*g.n-1)/2);
    for(int c=0;c<4;++c) for(int i=0;i<g.n;++i) if(least(g.block[c][i])==i)
        for(int j=0;j<i;++j) if(f.a[c][i]==f.a[c][j]) return false;
    return true;
}

struct Slot {
    int v,pin=-1,nback=0;
    int back[3]{}, next[3]{};
};
struct Paint {
    const Graph& h;
    Stats& stats;
    Kind kind;
    bool save;
    int root, size, active;
    Wide factor;
    Slot order[N]{};
    int used[N]{}, edge[N][N]{}, current[N][N]{};
    bool needs_check=false;
    int row(int u) const {return u-(kind==TRIPLE && u>root);}
    Diagram build() const {
        Diagram g(size);
        int triple=0;
        for(int i=0;i<active;++i) {
            auto& a=order[i];
            int v=a.v;
            if(a.pin>=0) {
                if(kind==TRIPLE) triple|=1<<row(v);
                else g.put(a.pin,(1<<v)|(1<<root));
            }
            for(int j=0;j<a.nback;++j) {
                int u=a.back[j];
                g.put(edge[u][v],(1<<row(u))|(1<<row(v)));
            }
        }
        if(kind==TRIPLE) {assert(bits(triple)==3); g.put(0,triple);}
        return g;
    }
    void accept(unsigned mask) {
        ++stats.success[kind];
        if(save) {
            assert(!(mask&(mask-1)));
            Diagram g=build();
            record(g,circuits[size]);
            return;
        }
        if(needs_check) {
            Diagram g=build();
            for(int m=mask;m;m&=m-1) {
                int i=least(m);
                P=fields[i]?fields[i]:GENERIC;
                if(!closed(g)) mask^=1u<<i;
            }
        }
        if(!mask) return;
        ++stats.closed[kind];
        for(int b=mask;b;b&=b-1) stats.value[kind][least(b)]+=factor;
    }
    void step(int i,unsigned mask) {
        if(i==active) {accept(mask); return;}
        const Slot& a=order[i];
        int v=a.v;
        int code=1;
        for(int j=0;j<a.nback;++j) code=4*code+edge[a.back[j]][v];
        if(a.pin>=0) code=4*code+a.pin;
        int start=a.nback+(a.pin>=0);
        for(const Local& z:options[code]) {
            if(!i && kind==CUBIC && (!z.color[0] || !z.color[1] || !z.color[2])) continue;
            unsigned keep=mask;
            int scalar=1<<N;
            if(i) {
                int x=-current[a.back[0]][v];
                assert(x%z.rel[0]==0);
                scalar=x/z.rel[0];
                for(int j=1;j<a.nback;++j) {
                    int left=current[a.back[j]][v], right=scalar*z.rel[j];
                    if(left+right) {
                        int e=abs(least(abs(left))-least(abs(right)));
                        assert(e<=N);
                        keep&=supports[(left<0)==(right<0)][e];
                        if(!keep) break;
                    }
                }
                if(!keep) continue;
            }
            bool ok=true;
            for(int j=start;j<3;++j)
                if(used[a.next[j-start]]&(1<<z.color[j])) {ok=false;break;}
            if(!ok) continue;
            for(int j=start;j<3;++j) {
                int w=a.next[j-start];
                used[w]|=1<<z.color[j];
                edge[v][w]=z.color[j];
                current[v][w]=scalar*z.rel[j];
            }
            step(i+1,keep);
            for(int j=start;j<3;++j)
                used[a.next[j-start]]^=1<<z.color[j];
        }
    }

    // Favor vertices with many determined colors. The pair graph on
    // the cubic vertices is connected and the next vertex always has
    // at least one already processed pair neighbor.
    void layout(const int pins[N]) {
        for(int i=0;i<h.n;++i) used[i]=pins[i]<0?0:1<<pins[i];
        int selected=0, available=(1<<h.n)-1;
        if(root>=0) available^=1<<root;
        for(int k=0;k<active;++k) {
            int best=-1,v=-1;
            for(int b=available;b;b&=b-1) {
                int u=least(b);
                int prev=bits(selected&h.adj[u]);
                if(k && !prev) continue;
                int score=4*prev+3*(pins[u]>=0);
                if(score>best) {best=score; v=u;}
            }
            assert(v>=0);
            Slot s{};s.v=v;s.pin=pins[v];
            available^=1<<v;
            int out=0;
            for(int b=h.adj[v]&selected;b;b&=b-1) s.back[s.nback++]=least(b);
            for(int b=h.adj[v]&available;b;b&=b-1) s.next[out++]=least(b);
            assert(s.nback+out+(s.pin>=0)==3 && (!k || s.nback));
            order[k]=s;
            selected|=1<<v;
        }
    }
    Paint(const Graph& graph,Stats& out,Kind type,int center,int mult,
          unsigned mask,bool store):h(graph),stats(out),kind(type),save(store),root(center),
          size(h.n-(type==TRIPLE)),active(h.n-(type!=CUBIC)) {
        int pins[N];fill_n(pins,N,-1);
        assert((kind==CUBIC)==(root<0));
        assert((fact[size]*mult)%h.aut==0);
        factor=Wide(fact[size])*mult/h.aut;
        if(kind==CUBIC) {
            factor*=4;
        } else {
            factor*=kind==TRIPLE?4:8;
            if(!save && kind==TRIPLE) {
                // A pair between two members of the triple already
                // forces coincidence, so this cannot be a closed circuit.
                for(int b=h.adj[root];b;b&=b-1)
                    if(h.adj[least(b)]&h.adj[root]) return;
            }
            if(!save) {
                // An extra forced comparison needs a separator of the
                // remaining pair graph after removing its two endpoints.
                for(int i=0;i<h.n;++i) for(int j=0;j<i;++j) {
                    int excluded=(1<<root)|(1<<i)|(1<<j);
                    if(!h.connected(excluded)) needs_check=true;
                }
#ifdef LEAD_TEST_ALL
                needs_check=true;
#endif
            }
            if(kind==TRIPLE)
                for(int b=h.adj[root];b;b&=b-1) pins[least(b)]=0;
        }
        if(kind!=QUARTIC) {
            layout(pins);
            step(0,mask);
        } else {
            int v[4],k=0;
            for(int b=h.adj[root];b;b&=b-1) v[k++]=least(b);
            assert(k==4);
            for(int j=1;j<4;++j) {
                pins[v[0]]=0; pins[v[j]]=1;
                int c=2;
                for(int l=1;l<4;++l) if(l!=j) pins[v[l]]=c++;
                layout(pins);
                step(0,mask);
            }
        }
    }
};

void enumerate(int n,unsigned mask,bool save,Stats& stats,int shard=0,int shards=1) {
    {
        Graphs catalog(n,false);
        cerr<<"cubic graphs n="<<n<<" representatives="<<catalog.list.size()
            <<" traversals="<<catalog.known.size()<<" cpu="<<cpu()<<"s\n";
        int idx=0;
        for(auto& h:catalog.list) {
            if(idx++%shards!=shard) continue;
            Paint(h,stats,CUBIC,-1,1,mask,save);
            for(int v=0;v<n;++v) if(h.orbit[v]==v) {
                int multiplicity=int(count(h.orbit,h.orbit+n,v));
                Paint(h,stats,TRIPLE,v,multiplicity,mask,save);
            }
        }
    }
    if(!save && n>=6 && (mask&~1u)) {
        Graphs catalog(n-1,true);
        cerr<<"quartic graphs n="<<n-1<<" representatives="<<catalog.list.size()
            <<" traversals="<<catalog.known.size()<<" cpu="<<cpu()<<"s\n";
        int idx=0;
        for(auto& h:catalog.list) {
            if(idx++%shards==shard) Paint(h,stats,QUARTIC,0,1,mask&~1u,false);
        }
    }
    cerr<<"n="<<n<<" successful=";
    for(auto v:stats.success) cerr<<v<<' ';
    cerr<<"closed=";
    for(auto v:stats.closed) cerr<<v<<' ';
    cerr<<"cpu="<<cpu()<<"s\n";
}
void direct(int n,unsigned mask,int shard,int shards) {
    Stats s;
    enumerate(n,mask,false,s,shard,shards);
    for(int b=mask;b;b&=b-1) {
        int j=least(b);
        for(int k=0;k<3;++k) {
            int m=n-(k!=0);
            int pairs=k==CUBIC ? 3*m/2 : (k==TRIPLE ? (3*m-3)/2 : (3*m+1)/2);
            Wide w=s.value[k][j]*(pairs%2?-1:1)*(k==TRIPLE?2:1);
            cout<<fields[j]<<','<<m<<','<<(k==0?"even":k==1?"triple":"quartic")<<','<<decimal(w)<<'\n';
        }
    }
    cout.flush();
}
// A closed system splits along a block exactly when deleting its
// comparisons disconnects the underlying graph.
bool atom(const Diagram& g) {
    for(int c=0;c<4;++c) for(int i=0;i<g.n;++i) {
        int B=g.block[c][i];
        if(B==(1<<i) || least(B)!=i) continue;
        int todo=1, seen=1;
        while(todo) {
            int v=least(todo), links=0;
            todo&=todo-1;
            for(int d=0;d<4;++d)
                if(d!=c || g.block[d][v]!=B) links|=g.block[d][v];
            todo|=links&~seen;
            seen|=links;
        }
        if(seen!=(1<<g.n)-1) return false;
    }
    return true;
}
int target(int n) {return (3*n-1)/2;}
void close_and_record(const Diagram& g) {
    auto a=solve(g);
    if(2*g.n-a.dim!=target(g.n)) return;
    Diagram h(g.n);
    for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) for(int u=0;u<v;++u)
        if(a.a[c][u]==a.a[c][v]) h.put(c,h.block[c][u]|(1<<v));
    if(atom(h)) record(h,flat[g.n]);
}

Diagram combine(const Diagram& a,const Diagram& b,Colors q) {
    Diagram g=a;
    g.n+=b.n;
    for(int c=0;c<4;++c) for(int v=0;v<b.n;++v)
        g.block[c][a.n+v]=b.block[q[c]][v]<<a.n;
    return g;
}

// For three new contacts, use either the marked triple or the three
// neighbors of one removed vertex of a cubic circuit.
struct Contact {
    Diagram g;
    array<pair<int,int>,3> anchors;
};
vector<Contact> contacts[N];
void prepare(const Diagram& b) {
    if(b.n&1) {
        for(int c=0;c<4;++c) for(int v:b.reps(c)) {
            int triple=b.block[c][v];
            if(bits(triple)!=3) continue;
            Contact z{b,{}};
            int k=0;
            for(int t=triple;t;t&=t-1) {
                int w=least(t);
                z.g.block[c][w]=1<<w;
                z.anchors[k++]={c,w};
            }
            contacts[b.n].push_back(z);
        }
    } else {
        for(int v=0;v<b.n;++v) {
            Contact z{Diagram(b.n-1),{}};
            int k=0;
            auto down=[v](int i){return i-(i>v);};
            for(int c=0;c<4;++c) for(int u:b.reps(c)) {
                int pair=b.block[c][u];
                if(bits(pair)==1) continue;
                int w=least(pair^(1<<u));
                if(u==v || w==v) z.anchors[k++]={c,down(u==v?w:u)};
                else z.g.put(c,(1<<down(u))|(1<<down(w)));
            }
            assert(k==3);
            contacts[b.n-1].push_back(z);
        }
    }
}

using Triple=array<int,3>;
// For three distinct attachment colors the old labels must satisfy the
// same unique relation as the three directions. Precompute admissible
// choices per old atom. Same-color contacts use the full rank test.
struct Choices {
    const Diagram& a;
    Forms f;
    map<Triple,vector<Triple>> cache;
    explicit Choices(const Diagram& g):a(g),f(g.n) {
        for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) {
            int u=least(g.block[c][v]);
            if(v==u) continue;
            Form diff{};
            for(int j=0;j<f.dim;++j) diff[j]=residue(f.a[c][u][j]-f.a[c][v][j]);
            f.impose(diff);
        }
    }
    const vector<Triple>& operator()(Triple c) {
        auto [it,fresh]=cache.try_emplace(c);
        auto& out=it->second;
        if(!fresh) return out;
        int x=determinant(c[1],c[2]),y=determinant(c[2],c[0]),z=determinant(c[0],c[1]);
        auto A=a.reps(c[0]),B=a.reps(c[1]),C=a.reps(c[2]);
        for(int u:A) for(int v:B) for(int w:C) {
            bool ok=true;
            if(x) for(int j=0;j<f.dim;++j)
                if(residue(x*f.a[c[0]][u][j]+y*f.a[c[1]][v][j]+z*f.a[c[2]][w][j])) {
                    ok=false; break;
                }
            if(!x) {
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
            if(ok) out.push_back({u,v,w});
        }
        return out;
    }
};

void graft(int n) {
    for(int s=2;s<n;s+=2) for(auto& i:flat[s]) {
        const Diagram& a=i.second.g;
        Choices choices(a);
        for(const auto& z:contacts[n-s]) for(auto q:group) {
            Triple c;
            for(int k=0;k<3;++k)
                c[k]=int(find(q.begin(),q.end(),z.anchors[k].first)-q.begin());
            const auto& options=choices(c);
            if(options.empty()) continue;
            Diagram g=combine(a,z.g,q);
            for(auto r:options) {
                Diagram h=g;
                for(int k=0;k<3;++k)
                    h.put(c[k],h.block[c[k]][r[k]]|(1<<(s+z.anchors[k].second)));
                close_and_record(h);
            }
        }
    }
}

bool covers(const Forms& f) {
    for(int i=0;i<f.n;++i) if(f.a[2][i]==Form{} && f.a[3][i]==Form{}) return false;
    return true;
}
using Item=pair<int,int>;
// A lifted closure bounds the rational rank of every refinement.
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
    explicit Refine(const Weighted& a,bool include_circuits=false)
        :n(a.g.n),defect(P==GENERIC?0:lift(a.g)) {
        Forms f(n,true);
        int edges=0;
        for(int c=0;c<4;++c) for(int v:a.g.reps(c)) {
            int mask=a.g.block[c][v];
            f.impose(f.sum(c,mask));
            blocks.emplace_back(c,mask);
            edges+=bits(mask)-1;
        }
        assert(edges-f.dim==target(n));
        assert(f.dim>=(include_circuits?1:2));
        if(!covers(f)) return;
        visit(0,0,a.count,f);
    }
};

void build_contacts(int last,int field) {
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
            <<circuits[k-1].size()<<" contacts="<<contacts[k-1].size()<<" cpu="<<cpu()<<"s\n";
        circuits[k].clear();
        circuits[k-1].clear();
    }
}
void run_graft(int n,int last,int field) {
    build_contacts(last,field);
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
        cerr<<"cpu="<<cpu()<<"s\n";
        cout<<field<<','<<m<<",graft,"<<decimal(sum)<<'\n'
            <<field<<','<<m<<",double,"<<decimal(second)<<'\n';
        if(field) {
            int highest=0;
            for(int j=1;j<20;++j) if(hist[j]) highest=j;
            cout<<field<<','<<m<<",maximum_lift,"<<highest<<'\n'
                <<field<<','<<m<<",lift0,"<<hist[0]<<'\n'
                <<field<<','<<m<<",lift1,"<<hist[1]<<'\n';
        }
        cout.flush();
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
    return 0;
}
