// Independent check of the leading C_m up to nine rows.
// g++ -std=c++17 -O2 -Wall -Wextra experiments/audit_fourth.cpp -o /tmp/tq-audit-fourth
// See notes/referee_fourth.md for the correctness argument.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

using namespace std;
namespace {
#ifndef AUDIT_FIELD
#define AUDIT_FIELD 65537
#endif
constexpr int N=9, P=AUDIT_FIELD;
static_assert(P==65537 || P==5 || P==7);
constexpr int fact[] = {1,1,2,6,24,120,720,5040,40320,362880};
constexpr int directions[4][2] = {{1,0},{0,1},{1,1},{1,-1}};
using Colors = array<int,4>;
vector<Colors> group;
int inverse[P];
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
    int aut=0;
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

struct Weighted {Diagram g; int count;};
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
    record(h,flat[g.n]);
}

enum Kind {CUBIC, QUARTIC, TRIPLE};
// Enumerate exactly the three possible shapes of the initial circuit.
// Force the exceptional vertex, or else the exceptional block, first.
// In a cubic graph we may put the first omitted color at 0.
struct Generator {
    Diagram g;
    Kind kind;
    int left_out[N]{}, rel[N][4]{};
    bool stress() const {
        // Traverse just the pair edges between cubic vertices.
        int unit[N]{}, todo[N]{}, start=kind==QUARTIC;
        int k=1; todo[0]=start; unit[start]=1<<N;
        for(int i=0;i<k;++i) {
            int v=todo[i];
            for(int c=0;c<4;++c) {
                int b=g.block[c][v];
                if(bits(b)!=2) continue;
                int u=least(b^(1<<v));
                if(u<start) continue;
                int z=-rel[v][c]*unit[v];
                assert(rel[u][c] && z%rel[u][c]==0);
                z/=rel[u][c];
                // Tree propagation is exact even in small characteristic.
                // Only an edge closing a cycle needs a modular test.
                if(unit[u] && (P==65537 ? unit[u]!=z : (unit[u]-z)%P!=0)) return false;
                if(!unit[u]) { unit[u]=z; todo[k++]=u; }
            }
        }
        return k==g.n-start;
    }
    void complete_vertex(int v,int known) {
        if(v==g.n) {
            if(stress()) record(g,circuits[g.n]);
            return;
        }
        if(v==known) return;
        if(!v && kind==QUARTIC) {
            left_out[v]=-1;
            pair_rest(v,0,known);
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
            pair_rest(v,0,known);
        }
    }
    void pair_rest(int v,int c,int known) {
        while(c<4 && (c==left_out[v] || g.block[c][v]!=(1<<v))) ++c;
        if(c==4) { complete_vertex(v+1,known); return; }
        for(int u=v+1;u<=known && u<g.n;++u) if(g.block[c][u]==(1<<u)) {
            g.put(c,(1<<u)|(1<<v));
            pair_rest(v,c+1,known+(u==known));
            g.block[c][u]=1<<u; g.block[c][v]=1<<v;
        }
    }
    Generator(int n,Kind k) : g(n), kind(k) {
        if(kind==TRIPLE) g.put(0,7);
        complete_vertex(0,kind==TRIPLE?3:1);
    }
};

Diagram combine(const Diagram& a,const Diagram& b,Colors q) {
    Diagram g=a;
    g.n+=b.n;
    for(int c=0;c<4;++c) for(int v=0;v<b.n;++v)
        g.block[c][a.n+v]=b.block[q[c]][v]<<a.n;
    return g;
}

// A single comparison between two disjoint closed systems.
void join(int n) {
    for(int s=2;s<=n-s;++s) {
        if((s&1) && ((n-s)&1)) continue;
        for(auto &i:flat[s]) for(auto &j:flat[n-s]) for(auto q:group) {
            const auto& a=i.second.g;
            const auto& b=j.second.g;
            Diagram g=combine(a,b,q);
            for(int c=0;c<4;++c) for(int u:a.reps(c)) for(int v:b.reps(q[c])) {
                Diagram h=g;
                h.put(c,g.block[c][u]|g.block[c][v+s]);
                record(h,flat[n]);
            }
        }
    }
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

void graft(int n) {
    for(int s=2;s<n;s+=2) for(auto &i:flat[s]) {
        const Diagram& a=i.second.g;
        for(const auto& z:contacts[n-s]) for(auto q:group) {
            Diagram g=combine(a,z.g,q);
            auto attach=[&](auto&& self,int k,Diagram l)->void {
                if(k==3) { close_and_record(l); return; }
                auto [color,w]=z.anchors[k];
                int c=int(find(q.begin(),q.end(),color)-q.begin());
                for(int u:a.reps(c)) {
                    Diagram h=l;
                    h.put(c,l.block[c][u]|(1<<(w+s)));
                    self(self,k+1,h);
                }
            };
            attach(attach,0,g);
        }
    }
}

void generate(int n) {
    if(n%2) {Generator(n,QUARTIC); Generator(n,TRIPLE);}
    else Generator(n,CUBIC);
    for(auto& i:circuits[n]) {
        close_and_record(i.second.g);
        if(n<=N-1) prepare(i.second.g);
    }
    join(n);
    if(n%2) graft(n);
    cerr<<"m="<<n<<" circuits="<<circuits[n].size()<<" closures="<<flat[n].size()
        <<" cpu="<<double(clock())/CLOCKS_PER_SEC<<"s\n";
}

using Wide=__int128_t;

// Restrictions on the free stresses, in reduced row-echelon form.
// A restriction remains permissible only when it removes exactly one
// degree of freedom and the rows are still covered by some stress.
struct Constraints {
    int pivots=0;
    array<Form,M> row{};
    bool operator<(const Constraints& other) const {
        if(pivots!=other.pivots) return pivots<other.pivots;
        return row<other.row;
    }
    void reduce(Form& z,int dim) const {
        for(int bits_left=pivots;bits_left;bits_left&=bits_left-1) {
            int k=least(bits_left);
            int64_t x=z[k];
            if(x) for(int j=k;j<dim;++j) z[j]=residue(z[j]-x*row[k][j]);
        }
    }
    bool append(Form z,int dim) {
        reduce(z,dim);
        int p=0;
        while(p<dim && !z[p]) ++p;
        if(p==dim) return false;
        int64_t t=inverse[z[p]];
        for(int j=p;j<dim;++j) z[j]=residue(z[j]*t);
        for(int b=pivots;b;b&=b-1) {
            Form& f=row[least(b)];
            int64_t x=f[p];
            if(x) for(int j=p;j<dim;++j) f[j]=residue(f[j]-x*z[j]);
        }
        row[p]=z;
        pivots|=1<<p;
        return true;
    }
    bool covers(const Forms& f) const {
        for(int i=0;i<f.n;++i) {
            bool live=false;
            for(int c=2;c<4 && !live;++c) {
                Form z=f.a[c][i];
                reduce(z,f.dim);
                live=z!=Form{};
            }
            if(!live) return false;
        }
        return true;
    }
};

using Options=map<Constraints,Wide>;

// For each block compute the total signed weight by the subspace of
// restrictions imposed. Enumerate parts by their least vertex.
void split(int c,int mask,Wide weight,const Forms& f,const Constraints& a,Options& out) {
    int s=bits(mask);
    out[a]+=weight*((s&1)?1:-1)*fact[s-1];
    if(bits(a.pivots)+1==f.dim) return;
    int optional=mask&(mask-1);
    for(int rest=optional;rest;rest=(rest-1)&optional) {
        int part=mask^rest, t=bits(part);
        Constraints h=a;
        if(h.append(f.sum(c,part),f.dim) && h.covers(f))
            split(c,rest,weight*((t&1)?1:-1)*fact[t-1],f,h,out);
    }
}

// Combine successive blocks by adding the corresponding independent
// constraints. The final block only requires a scalar answer.
Wide value(const Diagram& g) {
    Forms f(g.n,true);
    int edges=0;
    for(int c=0;c<4;++c) for(int i:g.reps(c)) {
        int mask=g.block[c][i];
        f.impose(f.sum(c,mask));
        edges+=bits(mask)-1;
    }
    assert(edges-f.dim==target(g.n));
    if(!Constraints{}.covers(f)) return 0;
    vector<Options> tables;
    Wide scale=1;
    for(int c=0;c<4;++c) for(int i:g.reps(c)) {
        int mask=g.block[c][i];
        if(bits(mask)<2) continue;
        Options o;
        split(c,mask,1,f,Constraints{},o);
        if(o.size()==1) scale*=o.begin()->second;
        else tables.push_back(move(o));
    }
    if(tables.empty()) return scale;
    sort(tables.begin(),tables.end(),[](const Options& x,const Options& y){
        return x.size()<y.size();
    });
    Options states;
    states[Constraints{}]=scale;
    Wide sum=0;
    for(const auto& o:tables) {
        bool last=&o==&tables.back();
        Options next;
        for(const auto& [a,x]:states) if(x)
            for(const auto& [b,y]:o) if(y && bits(a.pivots)+bits(b.pivots)<f.dim) {
                Constraints h=a;
                bool ok=true;
                for(int z=b.pivots;z;z&=z-1) {
                    if(!h.append(b.row[least(z)],f.dim)) {ok=false; break;}
                }
                if(ok && (!b.pivots || h.covers(f))) {
                    if(last) sum+=x*y;
                    else next[h]+=x*y;
                }
            }
        states=move(next);
    }
    return sum;
}

void evaluate(int n) {
    Wide sum=0;
    for(auto& item:flat[n]) {
        const auto& z=item.second;
        sum+=z.count*value(z.g);
    }
    assert(sum==int64_t(sum));
    cout<<"m="<<n<<" coefficient="<<int64_t(sum)<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<"s"<<endl;
}
} // namespace

int main() {
    for(int d=2;d*d<=P;++d) assert(P%d);
    inverse[1]=1;
    for(int j=2;j<P;++j) inverse[j]=residue(-int64_t(P/j)*inverse[P%j]);
    Colors q={0,1,2,3};
    do {
        if((q[0]^q[1])==1) group.push_back(q);
    } while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
    for(int n=2;n<=(P==65537?N:8);++n) {generate(n); evaluate(n);}
}
