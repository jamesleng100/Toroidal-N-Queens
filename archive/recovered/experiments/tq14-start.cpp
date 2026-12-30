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
    bool quartic;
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
        if(quartic ? !g.connected(1) : !g.strong()) return;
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
    explicit Graphs(int n,bool q):g(n),quartic(q) {vertex(0,1);}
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
