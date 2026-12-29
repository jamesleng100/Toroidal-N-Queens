// Rank filtration and a subleading connected coefficient.
// g++ -O3 -std=c++17 -Wall -Wextra experiments/sub10.cpp -o /tmp/sub10
// The closure grouping follows audit_fourth.cpp. See notes/sub10.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;

namespace {
#ifndef TQ_FIELD
#define TQ_FIELD 524287
#endif
constexpr int N=10, M=2*N, P=TQ_FIELD;
constexpr int fact[]={1,1,2,6,24,120,720,5040,40320,362880,3628800};
using Wide=__int128_t;
using Mask=uint16_t;
using Colors=array<int,4>;
using Form=array<int,M>;
using Code=array<uint32_t,N>;
vector<Colors> group;
int inv[P], goal, budget;
int bits(int b) {return __builtin_popcount(b);}
int lo(int b) {assert(b);return __builtin_ctz(b);}
int mod(int64_t a) {a%=P;return a<0?int(a)+P:int(a);}
int sub(int a,int b) {return a-b+(a<b?P:0);}
int mul(int a,int b) {return int(int64_t(a)*b%P);}
int excess(int n,int rank) {return 2*rank-3*n+2;}
double secs() {return double(clock())/CLOCKS_PER_SEC;}
string decimal(Wide a) {
    if(a<0) return "-"+decimal(-a);
    if(a<10) return string(1,char('0'+int(a)));
    return decimal(a/10)+char('0'+int(a%10));
}
#define EACH(i,mask) for(int i,rem_##i=(mask);rem_##i && (i=lo(rem_##i),true);rem_##i&=rem_##i-1)
void init() {
    for(int i=2;i*i<=P;++i) assert(P%i);
    inv[1]=1;
    for(int i=2;i<P;++i) {inv[i]=P-mul(P/i,inv[P%i]);assert(mul(i,inv[i])==1);}
    Colors q{0,1,2,3};
    do if(q[0]/2==q[1]/2) group.push_back(q); while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
}
struct Diagram {
    int n;
    Mask b[4][N]{};
    Diagram(int count=0):n(count) {
        for(auto &col:b) for(int i=0;i<n;++i) col[i]=1<<i;
    }
    void put(int c,int B) {
        EACH(i,B) b[c][i]=B;
    }
    void clear(int c,int B) {
        EACH(i,B) b[c][i]=1<<i;
    }
    void merge(int c,int i,int j) {put(c,b[c][i]|b[c][j]);}
    int reps(int c) const {
        int m=0;
        for(int i=0;i<n;++i) if(lo(b[c][i])==i) m|=1<<i;
        return m;
    }
    int edges() const {
        int e=4*n;
        for(int c=0;c<4;++c) e-=bits(reps(c));
        return e;
    }
    bool simple() const {
        for(int i=0;i<n;++i) {
            int u=0;
            for(int c=0;c<4;++c) {
                int B=b[c][i]^(1<<i);
                if(u&B) return false;
                u|=B;
            }
        }
        return true;
    }
};
Diagram combine(const Diagram& a,const Diagram& b,const Colors& q) {
    Diagram g=a;
    g.n+=b.n;
    for(int c=0;c<4;++c) for(int i=0;i<b.n;++i) g.b[c][a.n+i]=b.b[q[c]][i]<<a.n;
    return g;
}

// Each vertex profile gives four first back references and four block
// sizes. Maximize greedily and branch on ties, treating coincident rows
// as interchangeable. This counts every mapping onto the winning code.
struct Canonical {
    const Diagram& g;
    Code key{},code{},profile{};
    int aut=0;
    int twin[N]{};
    void visit(int left,int pos,Colors q,int weight,int cmp) {
        if(!left) {
            if(code>key) {key=code; aut=0;}
            if(code==key) aut+=weight;
            return;
        }
        uint32_t high=0;
        int tied=0;
        EACH(i,left) {
            if(profile[i]>high) {high=profile[i];tied=0;}
            if(profile[i]==high) tied|=1<<i;
        }
        if(!cmp && high<key[pos]) return;
        code[pos]=high;
        cmp|=high>key[pos];
        while(tied) {
            int v=lo(tied), equal=tied&twin[v];
            assert(equal);
            tied^=equal;
            auto saved=profile;
            for(int j=0;j<4;++j) {
                int shift=16+4*j;
                if((profile[v]>>shift)&15) continue;
                EACH(u,g.b[q[j]][v]&left) profile[u]|=uint32_t(N-pos)<<shift;
            }
            visit(left^(1<<v),pos+1,q,weight*bits(equal),cmp);
            profile=saved;
            cmp=0;
        }
    }
    explicit Canonical(const Diagram& graph):g(graph) {
        for(int v=0;v<g.n;++v) twin[v]=g.b[0][v]&g.b[1][v]&g.b[2][v]&g.b[3][v];
        for(auto q:group) {
            for(int v=0;v<g.n;++v) {
                uint32_t z=0;
                for(int c:q) z=16*z+bits(g.b[c][v]);
                profile[v]=z;
            }
            visit((1<<g.n)-1,0,q,1,0);
        }
        assert(aut>0 && 8*fact[g.n]%aut==0);
    }
};
struct Weighted {Diagram g; int count;};
using Bank=map<Code,Weighted>;
Bank flats[N+1][6];
bool record(const Diagram& g,Bank& db) {
    Canonical k(g);
    return db.emplace(k.key,Weighted{g,8*fact[g.n]/k.aut}).second;
}

// Echelon reduction of the primal points or the dual row variables.
// In the dual calculation a pin is a singleton without its zero constraint.
struct Linear {
    int n,dim=0;
    Form a[4][N]{};
    Linear(const Diagram& g,bool dual=false,Colors pins={}):n(g.n) {
        int piv=0,nv=2*n;
        Form rows[M];
        auto impose=[&](Form& v,int first) {
            for(int j=first;j<nv;++j) if(v[j]) {
                if(!(piv>>j&1)) {
                    piv|=1<<j;
                    int m=inv[v[j]];
                    for(int k=j+1;k<nv;++k) rows[j][k]=mul(v[k],m);
                    return;
                }
                for(int k=j+1;k<nv;++k) v[k]=sub(v[k],mul(v[j],rows[j][k]));
            }
        };
        for(int c=0;c<4;++c) EACH(i,g.reps(c)) {
            int B=g.b[c][i];
            if(dual) {
                if(pins[c]>>i&1) {assert(B==(1<<i));continue;}
                Form v{};
                EACH(j,B) {
                    if(c==0 || c==1) v[2*j]=P-1;
                    if(c==0) v[2*j+1]=P-1;
                    if(c==1 || c==3) v[2*j+1]=1;
                    if(c==2) v[2*j]=1;
                }
                impose(v,2*i);
            } else EACH(j,B^(1<<i)) {
                Form v{};
                if(c!=1) v[2*i]=1,v[2*j]=P-1;
                if(c!=0) v[2*i+1]=c==3?P-1:1,v[2*j+1]=P-v[2*i+1];
                impose(v,2*i);
            }
        }
        int k=dual?2:0;
        for(int i=nv-1;i>=0;--i) {
            auto& z=a[k+i%2][i/2];
            if(piv>>i&1) {
                for(int j=i+1;j<nv;++j) if(rows[i][j])
                    for(int t=0;t<dim;++t) z[t]=sub(z[t],mul(rows[i][j],a[k+j%2][j/2][t]));
            } else z[dim++]=1;
        }
        for(int i=0;i<n;++i) for(int j=0;j<dim;++j) {
            int u=a[k][i][j],v=a[k+1][i][j];
            a[2-k][i][j]=dual?mod(-u-v):(u+v)%P;
            a[3-k][i][j]=dual?sub(v,u):sub(u,v);
        }
    }
    Form sum(int c,int mask) const {
        Form out{};
        EACH(i,mask) for(int j=0;j<dim;++j) out[j]+=a[c][i][j];
        for(int j=0;j<dim;++j) out[j]%=P;
        return out;
    }
    bool circuit(const Diagram& g,Colors pins={}) const {
        if(dim!=1) return false;
        for(int i=0;i<n;++i) for(int c=0;c<4;++c)
            if((g.b[c][i]!=(1<<i) || (pins[c]>>i&1)) && !a[c][i][0]) return false;
        return true;
    }
    Diagram closure() const {
        Diagram h(n);
        for(int c=0;c<4;++c) for(int i=0;i<n;++i) for(int j=0;j<i;++j)
            if(a[c][i]==a[c][j]) {h.merge(c,i,j);break;}
        return h;
    }
};

// At cubic vertices the currents are proportional to a fixed relation.
// Write signed powers of two as exponent plus 64 for a negative sign,
// modulo 128. Exponents along a cycle are bounded by its length <= 10.
constexpr int logs[4][4]={{0,65,0,64},{65,0,0,0},{64,0,0,0},{64,64,0,0}};
struct Propagation {
    unsigned char id[N]{},scale[N]{};
    bool join(int v,int u,int j) {
        int diff=(scale[u]+j-scale[v])&127;
        if(id[v]==id[u]) {
            if(P==524287) return !diff;
            // Fields for the sixth-order computation. The low six bits
            // contain the signed exponent modulo 64. Undo wrapping it.
            int exponent=diff&63;
            if(exponent>32) exponent-=64;
            assert(abs(exponent)<=N);
            bool neg=((diff-exponent)&64);
            return ((1<<abs(exponent))-(neg?-1:1))%P==0;
        }
        int old=id[v];
        for(int i=0;i<=v;++i) if(id[i]==old) {
            scale[i]=(scale[i]+diff)&127;
            id[i]=id[u];
        }
        return true;
    }
};

struct Seeds {
    Diagram g;
    int quartic,known;
    // Use sorted signatures of the exceptional rows to eliminate
    // duplicate choices of the exceptional blocks.
    using Signature=array<int,N>;
    set<Signature> seen;
    vector<Diagram> diagrams;
    vector<int> counts;
    bool submit(bool final=true) {
        Signature best{};
        for(auto q:group) {
            // Equal-color exceptional blocks may be interchanged.
            int swaps=0;
            array<int,4> mask[4]{};
            for(int j=0;j<4;++j) {
                int c=q[j], count=0;
                EACH(v,g.reps(c)) if(bits(g.b[c][v])>=3) mask[j][count++]=g.b[c][v];
                if(count>1) swaps|=1<<j;
            }
            for(int flip=0;flip<=swaps;++flip) if(!(flip&~swaps)) {
                Signature key{};
                for(int i=0;i<known;++i) {
                    int code=i<quartic?2:1;
                    for(int c=0;c<4;++c) {
                        int index=0;
                        for(int j=0;j<4;++j) if(mask[c][j]>>i&1) index=(j^((flip>>c)&1))+1;
                        code=code*8+index;
                    }
                    key[i]=code;
                }
                sort(key.begin(),key.end());
                best=max(best,key);
            }
        }
        if(!seen.insert(best).second) return false;
        if(final) {
            diagrams.push_back(g);
            counts.push_back(known);
        }
        return true;
    }
    void blocks(int left,int maxsize) {
        if(!left) {submit();return;}
#ifdef TQ_SIMPLE_SEEDS
        if(!submit(false)) return;
#endif
        for(int size=3;size<=min(maxsize,left+2);++size) {
            for(int c=0;c<4;++c) for(int used=0;used<(1<<known);++used) {
                int add=size-bits(used);
                if(add<0 || known+add>g.n) continue;
                bool ok=true;
                EACH(i,used) if(g.b[c][i]!=(1<<i)) ok=false;
                if(!ok) continue;
                int B=used|(((1<<add)-1)<<known);
#ifdef TQ_SIMPLE_SEEDS
                EACH(i,used) {
                    int adjacent=0;
                    for(int j=0;j<4;++j) adjacent|=g.b[j][i];
                    if(bits(adjacent&B)>1) ok=false;
                }
                if(!ok) continue;
#endif
                g.put(c,B);known+=add;
                blocks(left-size+2,size);
                known-=add;g.clear(c,B);
            }
        }
    }
    Seeds(int n,int d,int count):g(n),quartic(count),known(count) {
        blocks(d-count,d-count+2);
    }
};

struct Catalog {
    Diagram g;
    int d,quartic,initial=0,omit[N]{},valence[N]{},twins[N]{};
    int forbid[N]{};
    int64_t leaves=0,good=0;
    set<Code> circuits;
    vector<Diagram> list;
    bool top;
    void accept() {
        ++leaves;
        if(!Linear(g,true).circuit(g)) return;
        ++good;
        if(top) {
            // A proper pair circuit can start a smaller construction.
            // With excess equal to the budget, an additional forced
            // comparison would give a second independent stress.
            Linear f(g);
            assert(excess(g.n,2*g.n-f.dim)==d);
            auto h=f.closure();
            if(d==budget && g.n>=6 && g.n>d+2 && h.edges()>g.edges()) return;
            record(h,flats[g.n][d]);
        } else if(circuits.insert(Canonical(g).key).second) {
            list.push_back(g);
            Linear f(g);
            assert(excess(g.n,2*g.n-f.dim)==d);
            record(f.closure(),flats[g.n][d]);
        }
    }
    void vertex(int v,int known,Propagation p) {
        if(v==g.n) {accept();return;}
        if(v==known) return;
        if(v<quartic) {
            omit[v]=4;
            pair_rest(v,0,known,p);
            return;
        }
#ifdef TQ_SIMPLE_SEEDS
        int first=0;
#else
        int first=twins[v]?omit[v-1]:0;
#endif
        for(int o=first;o<4;++o) {
            if(!v && !d && o) break;
            if(g.b[o][v]!=(1<<v)) continue;
            omit[v]=o;
            Propagation a=p;
            a.id[v]=v;
            bool valid=true;
            for(int c=0;c<4;++c) if(bits(g.b[c][v])==2) {
                int u=lo(g.b[c][v]^(1<<v));
                assert(u<v && c!=o);
                if(u>=quartic && !a.join(v,u,64+logs[omit[u]][c]-logs[o][c])) {valid=false;break;}
            }
            if(valid) pair_rest(v,0,known,a);
        }
    }
    void pair_rest(int v,int c,int known,const Propagation& p) {
        while(c<4 && (c==omit[v] || g.b[c][v]!=(1<<v))) ++c;
        if(c==4) {vertex(v+1,known,p);return;}
        for(int u=v+1;u<=known && u<g.n;++u) {
            if(g.b[c][u]!=(1<<u) || valence[u]>=3+(u<quartic)) continue;
            if(top && (forbid[v]>>u&1)) continue;
#ifdef TQ_SIMPLE_SEEDS
            bool equivalent=false;
            for(int j=max(v+1,u<quartic?0:quartic);j<u && !equivalent;++j){
                equivalent=true;
                for(int a=0;a<4;++a)
                    if(g.b[a][j]!=g.b[a][u] && (g.b[a][j]!=(1<<j) || g.b[a][u]!=(1<<u))){
                        equivalent=false;break;
                    }
            }
            if(equivalent) continue;
#endif
            ++valence[u];
            forbid[v]|=1<<u;
            g.put(c,(1<<u)|(1<<v));
            pair_rest(v,c+1,known+(u==known),p);
            g.clear(c,(1<<u)|(1<<v));
            forbid[v]^=1<<u;
            --valence[u];
        }
    }
    void generate(int n,int delta) {
        d=delta;
#ifdef SUB10_ALL_CIRCUITS
        top=false;
#else
        top=n==goal && n>=3;
#endif
        for(quartic=0;quartic<=d;++quartic) {
            Seeds all(n,d,quartic);
            for(size_t k=0;k<all.diagrams.size();++k) {
                g=all.diagrams[k];
                if(top && !g.simple()) continue;
                initial=all.counts[k];
                for(int v=0;v<n;++v) {
                    valence[v]=forbid[v]=0;
                    twins[v]=v>quartic && v<initial;
                    for(int c=0;c<4;++c) {
                        int B=g.b[c][v];
                        if(B!=(1<<v)) {++valence[v];forbid[v]|=B;}
                        if(twins[v] && (B^(1<<v))!=(g.b[c][v-1]^(1<<(v-1))) && g.b[c][v-1]!=B)
                            twins[v]=0;
                    }
                }
                vertex(0,max(1,initial),Propagation{});
            }
            if(n>=9) cerr<<"catalog n="<<n<<" d="<<d<<" quartic="<<quartic
                <<" leaves="<<leaves<<" good="<<good<<" flat="<<flats[n][d].size()<<" cpu="<<secs()<<"\n";
        }
        cerr<<"catalog n="<<n<<" d="<<d<<" stored="<<circuits.size()<<" closures="<<flats[n][d].size()<<" cpu="<<secs()<<"\n";
    }
};
constexpr int MAXPINS=5;
struct Contact {
    Diagram g;
    int d,k=0;
    struct Pin {int c,v,f;};
    Pin p[MAXPINS];
};
vector<Contact> contacts[N+1];
void prepare(const Diagram& g,Colors pins) {
    int k=0;
    for(int u:pins) k+=bits(u);
    if(k<3 || k>budget+2 || g.n+2>goal) return;
    int d=2*(g.edges()+k)-3*g.n-2;
    assert(d>=k-2);
    if(d>budget) return;
    Linear f(g,true,pins);
    if(!f.circuit(g,pins)) return;
    Contact z{};
    z.g=g;z.d=d;
    for(int c=0;c<4;++c) EACH(i,pins[c]) z.p[z.k++]={c,i,f.a[c][i][0]};
    contacts[g.n].push_back(z);
}
void project(const Diagram& g,int d) {
    // Turn one or two entire blocks into pins. When two are needed
    // their colors differ, and at least one has size two.
    if(g.n+2<=goal) for(int c=0;c<4;++c) EACH(i,g.reps(c)) {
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
void join(int n) {
    for(int s=2;s<=n-s;++s) for(int i=s%2;i<=budget;i+=2) for(int j=(n-s)%2;i+j<=budget;j+=2) {
        for(auto const& aa:flats[s][i]) for(auto const& bb:flats[n-s][j]) {
            auto const& a=aa.second.g;
            auto const& b=bb.second.g;
            for(auto q:group) {
                Diagram g=combine(a,b,q);
                for(int c=0;c<4;++c) EACH(u,a.reps(c)) EACH(v,b.reps(q[c])) {
                    Diagram h=g;
                    h.merge(c,u,v+s);
                    record(h,flats[n][i+j]);
                }
                if(uniform(a) || uniform(b)) break;
            }
        }
    }
}
void close(const Diagram& g,int d) {
    Linear h(g);
    assert(excess(g.n,2*g.n-h.dim)==d);
    record(h.closure(),flats[g.n][d]);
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
void graft(int n) {
    uint64_t tried=0,kept=0;
    for(int s=2;s<n;++s) for(int d=s%2;d<budget;d+=2) {
        for(auto const& entry:flats[s][d]) {
            const Diagram& a=entry.second.g;
            Linear old(a);
            bool simple=uniform(a);
            for(auto const& z:contacts[n-s]) if(d+z.d<=budget) for(auto q:group) {
                Colors back{};
                for(int c=0;c<4;++c) back[q[c]]=c;
                int pick[MAXPINS]{},coeff[MAXPINS]{};
                auto scl=scales(q);
                for(int i=0;i<z.k;++i) coeff[i]=mod(z.p[i].f*scl[back[z.p[i].c]]);
                auto visit=[&](auto&& self,int k)->void {
                    if(k<z.k) {
                        EACH(u,a.reps(back[z.p[k].c])) {pick[k]=u;self(self,k+1);}
                        return;
                    }
                    ++tried;
                    // The only new old-coordinate constraint is obtained
                    // by multiplying pinned labels by the unique stress.
                    int cost=d+z.d;
                    for(int j=0;j<old.dim;++j) {
                        int64_t term=0;
                        for(int i=0;i<z.k;++i)
                            term+=int64_t(coeff[i])*old.a[back[z.p[i].c]][pick[i]][j];
                        if(term%P) {cost+=2;break;}
                    }
                    if(cost>budget) return;
                    ++kept;
                    Diagram g=combine(a,z.g,q);
                    for(int i=0;i<z.k;++i) g.merge(back[z.p[i].c],pick[i],s+z.p[i].v);
                    close(g,cost);
                };
                visit(visit,0);
                if(simple) break;
            }
        }
    }
    cerr<<"graft n="<<n<<" tried="<<tried<<" kept="<<kept<<" cpu="<<secs()<<"\n";
}
void raise_rank(int n) {
    int d=n%2;
    if(d+2>budget) return;
    for(auto const& entry:flats[n][d]) {
        auto const& a=entry.second.g;
        for(int c=0;c<4;++c) {
            int reps=a.reps(c);
            EACH(i,reps) EACH(j,reps&((1<<i)-1)) {
                Diagram g=a;
                g.merge(c,i,j);
                close(g,d+2);
            }
        }
    }
}
[[maybe_unused]] void generate() {
    for(int n=2;n<=goal;++n) {
        for(int d=n%2;d<=budget;d+=2) {
            Catalog cat;
            cat.generate(n,d);
            if(n<goal) for(auto const& g:cat.list) project(g,d);
        }
        join(n);
        graft(n);
        raise_rank(n);
        cerr<<"closures n="<<n<<" contacts="<<contacts[n].size();
        for(int d=n%2;d<=budget;d+=2) cerr<<" e"<<d<<"="<<flats[n][d].size();
        cerr<<" cpu="<<secs()<<"\n";
        if(n<goal) continue;
        map<int,int> freq;
        for(int d=n%2;d<=budget;d+=2) for(auto const& entry:flats[n][d]) {
            auto const& g=entry.second.g;
            ++freq[g.edges()-(3*n-2+d)/2];
            cout<<n<<' '<<d<<' '<<entry.second.count;
            for(int c=0;c<4;++c) for(int i=0;i<n;++i) cout<<' '<<g.b[c][i];
            cout<<'\n';
        }
        for(auto [dim,k]:freq) cerr<<"dim "<<dim<<" count="<<k<<"\n";
    }
}
}
#ifndef SUB10_LIBRARY
int main(int argc,char** argv) {
    init();
    goal=argc>1?atoi(argv[1]):10;
    budget=argc>2?atoi(argv[2]):2;
    if(goal<2 || goal>N || budget<0 || budget>3 || goal%2!=budget%2) return 2;
    generate();
}
#endif
