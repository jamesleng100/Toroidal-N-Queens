// Leading terms on up to twelve rows. See notes/lead12.md.
// g++ -std=c++17 -O2 -Wall -Wextra experiments/lead12.cpp -o /tmp/tq-lead12
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

using namespace std;
namespace {
constexpr int N=12;
#ifdef LEAD_SMALL
constexpr int PMAX=13;
int P;
#else
constexpr int PMAX=6700417, P=PMAX;
#endif
constexpr int64_t fact[] = {1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600};
using Wide=__int128_t;
string decimal(Wide x) {
    if(x<0) return "-"+decimal(-x);
    return (x<10 ? string() : decimal(x/10))+char('0'+int(x%10));
}
double cpu() {return double(clock())/CLOCKS_PER_SEC;}
constexpr int directions[4][2] = {{1,0},{0,1},{1,1},{1,-1}};
using Colors = array<int,4>;
vector<Colors> group;
int inverse[PMAX];
int bits(int b) { return __builtin_popcount(b); }
int least(int b) { assert(b); return __builtin_ctz(unsigned(b)); }
int residue(int64_t x) { x%=P; return int(x>=0?x:x+P); }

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
        int t=inverse[r[p]];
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
int target(int n) { return (3*n-1)/2; }
void close_and_record(const Diagram& g) {
    Forms a(g.n);
    for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) {
        int u=least(g.block[c][v]);
        if(v==u) continue;
        Form diff{};
        for(int j=0;j<a.dim;++j) diff[j]=residue(a.a[c][u][j]-a.a[c][v][j]);
        a.impose(diff);
        if(2*g.n-a.dim>target(g.n)) return;
    }
    if(2*g.n-a.dim!=target(g.n)) return;
    Diagram h(g.n);
    for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) for(int u=0;u<v;++u)
        if(a.a[c][u]==a.a[c][v]) h.put(c,h.block[c][u]|(1<<v));
    if(atom(h)) record(h,flat[g.n]);
}

// A simple cubic graph survives every two-edge deletion exactly when
// it survives every two-vertex deletion.
bool simple(const Diagram& g) {
    int links[N];
    for(int v=0;v<g.n;++v) {
        int u=0;
        for(int c=0;c<4;++c) u|=g.block[c][v];
        if(bits(u)!=4) return false;
        links[v]=u;
    }
    int all=(1<<g.n)-1;
    for(int v=0;v<g.n;++v) for(int w=0;w<v;++w) {
        int exclude=(1<<v)|(1<<w);
        int todo=1<<least(all^exclude), seen=todo|exclude;
        while(todo) {
            int u=least(todo);
            todo&=todo-1;
            todo|=links[u]&~seen;
            seen|=links[u];
        }
        if(seen!=all) return false;
    }
    return true;
}

enum Kind {CUBIC, QUARTIC, TRIPLE};
// Relative scales of the local cubic relations in each component of
// assigned pair edges. A scale is represented by a sign and a power of 2.
struct Scales {
    int8_t comp[N]{}, power[N]{}, neg[N]{};
    bool add(int v,int u,int ru,int rv) {
        assert(ru && rv && u<v);
        int flip=neg[u]^neg[v]^((ru<0)==(rv<0));
        int delta=power[u]-power[v]+(abs(ru)==2)-(abs(rv)==2);
        int a=comp[v], b=comp[u];
        if(a==b) {
#ifdef LEAD_SMALL
            // Signed powers of two agree exactly when their ratio is one.
            assert(abs(delta)<=N);
            return (1<<abs(delta))%P==(flip?P-1:1);
#else
            return !delta && !flip;
#endif
        }
        if(a==v) {
            comp[v]=b; power[v]+=delta; neg[v]^=flip;
        } else {
            for(int j=0;j<=v;++j) if(comp[j]==a) {
                comp[j]=b; power[j]+=delta; neg[j]^=flip;
            }
        }
        return true;
    }
};
struct Generator {
    Diagram g;
    Kind kind;
    int left_out[N]{}, rel[N][4]{};
    int64_t accepted=0, rigid=0;
    void complete_vertex(int v,int known,const Scales& st) {
        if(v==g.n) {
            int first=kind==QUARTIC;
            for(int i=first+1;i<v;++i)
                if(st.comp[i]!=st.comp[first]) return;
            ++accepted;
            if(g.n<12) record(g,circuits[g.n]);
            if(kind==CUBIC && g.n>2 && simple(g)) ++rigid;
            return;
        }
        if(v==known) return;
        if(!v && kind==QUARTIC) {
            left_out[v]=-1;
            pair_rest(v,0,known,st);
            return;
        }
        for(int x=0;x<4;++x) {
            if(!v && kind==CUBIC && x) break;
            if(g.block[x][v]!=(1<<v)) continue;
            left_out[v]=x;
            int c[3], t=0;
            for(int j=0;j<4;++j) if(j!=x) c[t++]=j;
            for(int j=0;j<3;++j) {
                auto &a=directions[c[(j+1)%3]], &b=directions[c[(j+2)%3]];
                rel[v][c[j]]=a[0]*b[1]-a[1]*b[0];
            }
            Scales next=st;
            next.comp[v]=v;
            bool ok=true;
            for(int d:c) {
                int B=g.block[d][v];
                if(bits(B)!=2) continue;
                int u=least(B);
                if(u<v && (u || kind!=QUARTIC) && !next.add(v,u,rel[u][d],rel[v][d])) {
                    ok=false; break;
                }
            }
            if(ok) pair_rest(v,0,known,next);
        }
    }
    void pair_rest(int v,int c,int known,const Scales& st) {
        while(c<4 && (c==left_out[v] || g.block[c][v]!=(1<<v))) ++c;
        if(c==4) { complete_vertex(v+1,known,st); return; }
        for(int u=v+1;u<=known && u<g.n;++u) if(g.block[c][u]==(1<<u)) {
            g.put(c,(1<<u)|(1<<v));
            pair_rest(v,c+1,known+(u==known),st);
            g.block[c][u]=1<<u; g.block[c][v]=1<<v;
        }
    }
    Generator(int n,Kind k) : g(n), kind(k) {
        if(kind==TRIPLE) g.put(0,7);
        complete_vertex(0,kind==TRIPLE?3:1,Scales{});
        cerr<<"n="<<n<<" case="<<k<<" valid="<<accepted<<" simple="<<rigid<<" cpu="<<cpu()<<"s\n";
    }
};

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
int determinant(int i,int j) {
    return directions[i][0]*directions[j][1]-directions[i][1]*directions[j][0];
}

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
map<string,Wide> table;
struct Refine {
    vector<Item> blocks,parts;
    int n;
    int64_t count;
    // Which subsets of one part have sum zero on every local stress?
    string pattern(int c,int mask,const Forms& f) const {
        int d=bits(mask);
        string out;
        for(int sub=mask;;sub=(sub-1)&mask) {
            out+=f.sum(c,sub)==Form{}?'1':'0';
            if(!sub) break;
        }
        reverse(out.begin(),out.end());
        assert(out.size()==(1u<<d) && out.front()=='1' && out.back()=='1');
        return out;
    }
    void finish(const Forms& f,Wide weight) const {
        if(n==11) {table["total"]+=weight; return;}
        vector<string> labels;
        for(auto [c,mask]:parts) labels.push_back(pattern(c,mask,f));
        sort(labels.begin(),labels.end());
        string key;
        for(const string& a:labels) {
            if(!key.empty()) key.push_back('/');
            key+=a;
        }
        table[key]+=count;
    }
    void visit(int i,int mask,Wide weight,const Forms& f) {
        if(i==int(blocks.size())) {finish(f,weight); return;}
        auto [c,all]=blocks[i];
        if(!mask) mask=all;
        int s=bits(mask);
        parts.emplace_back(c,mask);
        visit(i+1,0,weight*((s&1)?1:-1)*fact[s-1],f);
        parts.pop_back();
        if(f.dim<=1 || s==1) return;
        int optional=mask&(mask-1);
        for(int rest=optional;rest;rest=(rest-1)&optional) {
            int part=mask^rest,t=bits(part);
            Forms h=f;
            if(h.impose(f.sum(c,part)) && covers(h)) {
                parts.emplace_back(c,part);
                visit(i,rest,weight*((t&1)?1:-1)*fact[t-1],h);
                parts.pop_back();
            }
        }
    }
    explicit Refine(const Weighted& a):n(a.g.n),count(a.count) {
        Forms f(n,true);
        int edges=0;
        for(int c=0;c<4;++c) for(int v:a.g.reps(c)) {
            int mask=a.g.block[c][v];
            f.impose(f.sum(c,mask));
            blocks.emplace_back(c,mask);
            edges+=bits(mask)-1;
        }
        assert(edges-f.dim==target(n));
        if(!covers(f)) return;
        visit(0,0,count,f);
    }
};

void generate(int n) {
    Wide expected=0;
    int64_t simple_labelled=0;
    if(n%2) {
        auto quartic=Generator(n,QUARTIC);
        auto triple=Generator(n,TRIPLE);
        // A quartic root is unique. A triple is oriented in 3! ways
        // and can have any of the four colors.
        expected=Wide(fact[n])*quartic.accepted;
        expected+=Wide(fact[n])*4*triple.accepted/6;
    } else {
        auto gen=Generator(n,CUBIC);
        expected=Wide(4)*fact[n-1]*gen.accepted;
        // With a distinguished vertex and fixed missing color, a labelled
        // simple cubic diagram has exactly one traversal.
        simple_labelled=4*fact[n-1]*gen.rigid;
        if(n==2) simple_labelled=1;
        cout<<n<<",even,"<<simple_labelled<<endl;
        if(n==12) return;
    }
    Wide labelled=0;
    for(auto& item:circuits[n]) {
        labelled+=item.second.count;
        const Diagram& g=item.second.g;
        if(n%2 || n==2) close_and_record(g);
        else if(simple(g)) record(g,flat[n]);
        if(n<=10) prepare(g);
    }
    assert(labelled==expected);
    if(n%2==0) {
        Wide simple_count=0;
        for(const auto& item:flat[n]) simple_count+=item.second.count;
        assert(simple_count==simple_labelled);
    }
    cerr<<"n="<<n<<" circuits="<<circuits[n].size()<<" direct="<<flat[n].size()<<" cpu="<<cpu()<<"s\n";
    if(n%2) {
        graft(n);
        cerr<<"n="<<n<<" atoms="<<flat[n].size()<<" cpu="<<cpu()<<"s\n";
        table.clear();
        for(auto& item:flat[n]) Refine{item.second};
        for(const auto& [pattern,w]:table) if(w)
            cout<<n<<','<<pattern<<','<<decimal(w)<<'\n';
        cout.flush();
        cerr<<"n="<<n<<" classes="<<table.size()<<" cpu="<<cpu()<<"s\n";
    }
    circuits[n].clear();
}

} // namespace

int main(int argc,char** argv) {
#ifdef LEAD_SMALL
    if(argc!=2) return 2;
    P=atoi(argv[1]);
    if(P!=5 && P!=7 && P!=11 && P!=13) return 2;
    int last=10;
#else
    int last=argc>1?atoi(argv[1]):12;
    if(argc>2 || last<2 || last>12) return 2;
#endif
    for(int d=2;d*d<=P;++d) assert(P%d);
    inverse[1]=1;
    for(int j=2;j<P;++j) inverse[j]=residue(-int64_t(P/j)*inverse[P%j]);
    Colors q={0,1,2,3};
    do {
        if((q[0]^q[1])==1) group.push_back(q);
    } while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
    cout<<"m,pattern,coefficient\n";
    for(int n=2;n<=last;++n) generate(n);
}
