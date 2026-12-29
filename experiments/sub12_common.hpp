// Coordinates, symmetry reduction, and ordinary-circuit generation for sub12.
// See notes/sub12.md and the companion sub10.cpp.
#pragma once
#include <cstdio>
#include <unordered_map>
#include <stdexcept>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;

namespace {
constexpr int N=12, M=2*N, P=4194319;
constexpr int64_t fact[]={1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600};
using Wide=__int128_t;
using Mask=uint16_t;
using Colors=array<int,4>;
using Form=array<int,M>;
using Code=array<uint32_t,N>;
vector<Colors> group;
int inv[P],goal;
[[maybe_unused]] int budget;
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
[[maybe_unused]] Diagram combine(const Diagram& a,const Diagram& b,const Colors& q) {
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
    int64_t aut=0;
    int twin[N]{};
    void visit(int left,int pos,Colors q,int64_t weight,int cmp) {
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
    explicit Canonical(const Diagram& graph,Colors pins={},int orientations=255):g(graph) {
        for(int v=0;v<g.n;++v) twin[v]=g.b[0][v]&g.b[1][v]&g.b[2][v]&g.b[3][v];
        EACH(k,orientations) {
            auto q=group[k];
            for(int v=0;v<g.n;++v) {
                uint32_t z=0;
                for(int c:q) z=16*z+((pins[c]>>v&1)?N+1:bits(g.b[c][v]));
                profile[v]=z;
            }
            visit((1<<g.n)-1,0,q,1,0);
        }
        assert(aut>0 && 8*fact[g.n]%aut==0);
    }
};
// First back-reference in each color, four nibbles per row. The block
// sizes are redundant once every row is encoded.
using Packed=array<uint16_t,N>;
Packed encode(const Canonical& c) {
    Packed key{};
    for(int i=0;i<c.g.n;++i) key[i]=c.key[i]>>16;
    return key;
}
[[maybe_unused]] Diagram decode(int n,const Packed& key) {
    Diagram g(n);
    for(int i=0;i<n;++i) for(int c=0;c<4;++c) {
        int a=(key[i]>>(4*c))&15;
        if(a) {assert(a<=N && N-a<i);g.merge(c,i,N-a);}
    }
    return g;
}
struct Hash {
    size_t operator()(const Packed& key) const {
        uint64_t h=0;
        for(auto x:key) h=(h+x)*1000003;
        return h;
    }
};
struct Bank {
    unordered_map<Packed,uint32_t,Hash> data;
    size_t size() const {return data.size();}
    void put(const Packed& key,uint32_t count) {
        auto status=data.emplace(key,count);
        assert(status.second || status.first->second==count);
    }
    vector<Packed> ordered() const {
        vector<Packed> keys;
        keys.reserve(size());
        for(auto const& item:data) keys.push_back(item.first);
        sort(keys.begin(),keys.end());
        return keys;
    }
    void save(string path,int64_t position,bool sorted=false) const {
        if(path.empty()) return;
        ofstream output(path+".tmp",ios::binary);
        auto write=[&](auto const& value) {
            output.write(reinterpret_cast<const char*>(&value),sizeof(value));
        };
        write(position);
        uint64_t total=data.size();
        write(total);
        if(sorted) {
            for(auto const& key:ordered()) {write(key);write(data.at(key));}
        } else for(auto const& kv:data) {write(kv.first);write(kv.second);}
        output.close();
        if(!output || rename((path+".tmp").c_str(),path.c_str()))
            throw runtime_error("Cannot save "+path);
    }
    int64_t read(string path,bool required=false) {
        ifstream input(path,ios::binary);
        if(!input) {if(required) throw runtime_error("Missing "+path);return 0;}
        auto load=[&](auto& x) {input.read(reinterpret_cast<char*>(&x),sizeof(x));};
        int64_t pos=0;uint64_t total=0;
        load(pos);load(total);
        for(uint64_t j=0;j<total;++j) {
            Packed key;uint32_t count;
            load(key);load(count);
            if(!input) throw runtime_error("Truncated "+path);
            put(key,count);
        }
        if(!input || input.peek()!=EOF) throw runtime_error("Invalid "+path);
        return pos;
    }
};
Bank flats[N+1][4];
void record(const Diagram& g,Bank& db) {
    Canonical k(g);
    db.put(encode(k),uint32_t(8*fact[g.n]/k.aut));
}

// Echelon reduction of the primal points or the dual row variables.
// In the dual calculation a pin is a singleton without its zero constraint.
struct Linear {
    int n,dim=0;
    Form a[4][N]{};
    int free_index[M]{};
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
            } else {free_index[dim]=i;z[dim++]=1;}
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
// modulo 128. Exponents along a cycle are bounded by its length <= 12.
constexpr int logs[4][4]={{0,65,0,64},{65,0,0,0},{64,0,0,0},{64,64,0,0}};
struct Propagation {
    unsigned char id[N]{},scale[N]{};
    bool join(int v,int u,int j) {
        int diff=(scale[u]+j-scale[v])&127;
        if(id[v]==id[u]) return !diff;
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
    void submit() {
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
        if(seen.insert(best).second) {
            diagrams.push_back(g);
            counts.push_back(known);
        }
    }
    void blocks(int left,int maxsize) {
        if(!left) {submit();return;}
        for(int size=3;size<=min(maxsize,left+2);++size) {
            for(int c=0;c<4;++c) for(int used=0;used<(1<<known);++used) {
                int add=size-bits(used);
                if(add<0 || known+add>g.n) continue;
                bool ok=true;
                EACH(i,used) if(g.b[c][i]!=(1<<i)) ok=false;
                if(!ok) continue;
                int B=used|(((1<<add)-1)<<known);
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
    int forbid[N]{},open[4]{},capacity=0,earlier[N]{},untouched=0;
    int64_t leaves=0,good=0;
    set<Code> circuits;
    vector<Diagram> list;
    bool top=false;
    string checkpoint;
    int64_t prefix=0,completed=0;
    double saved=0;
    bool skip_prefix() {
        ++prefix;
        if(prefix<=completed) return true;
        if((prefix&255)==0 && secs()-saved>=35.0) {
            auto& bank=flats[g.n][d];
            cerr<<"progress n="<<g.n<<" d="<<d<<" quartic="<<quartic
                <<" prefix="<<prefix<<" leaves="<<leaves<<" good="<<good<<" flat="<<bank.size()
                <<" cpu="<<secs()<<"s\n";
            bank.save(checkpoint,prefix-1);
            saved=secs();
        }
        return false;
    }
    // If the only exceptional block is a single triple, its color
    // and its subset of quartics remain fixed here. With no exceptional
    // block all permutations of the quartics and colors are allowed.
    bool first_pattern() const {
        int special=-1,triple=0;
        if(d>quartic) {
            assert(d==quartic+1);
            for(int c=0;c<4;++c) EACH(v,g.reps(c)) if(bits(g.b[c][v])==3) {
                special=c;triple=g.b[c][v];
            }
            assert(triple);
        }
        auto shape=[&](Colors q,array<int,3> p) {
            array<int,N> key{};
            for(int v=0;v<g.n;++v) {
                int u=v<quartic?p[v]:v;
                int z=triple>>u&1;
                for(int c:q) {
                    z<<=quartic;
                    int B=g.b[c][u];
                    if(bits(B)==2) for(int i=0;i<quartic;++i)
                        if(p[i]!=u && (B>>p[i]&1)) z|=1<<i;
                }
                key[v]=z;
            }
            sort(key.begin()+quartic,key.begin()+g.n);
            return key;
        };
        array<int,3> p{0,1,2};
        auto start=shape(group.front(),p);
        do {
            bool ok=true;
            for(int i=0;i<quartic;++i) if(((triple>>p[i])^(triple>>i))&1) ok=false;
            if(ok) for(auto q:group) if(special<0 || q[special]==special)
                if(shape(q,p)<start) return false;
        } while(next_permutation(p.begin(),p.begin()+quartic));
        return true;
    }
    // One unknown scale for each cubic component, two frequencies for
    // each quartic. Cubic-cubic pairs were already tested by propagation.
    // Only the remaining block sums are still needed. A full-rank test
    // here excludes zero stress, and nullity >1 excludes a circuit.
    bool possible(const Propagation& p) const {
        int index[N],u=2*quartic;
        for(int v=quartic;v<g.n;++v) if(p.id[v]==v) index[v]=u++;
        int piv=0;
        Form rows[M];
        for(int c=0;c<4;++c) EACH(i,g.reps(c)) {
            int B=g.b[c][i];
            if(bits(B)==1 || (bits(B)==2 && i>=quartic)) continue;
            Form x{};
            EACH(j,B) {
                if(j<quartic) {
                    if(c==0 || c==1) x[2*j]=P-1;
                    if(c==0) x[2*j+1]=P-1;
                    if(c==1 || c==3) x[2*j+1]=1;
                    if(c==2) x[2*j]=1;
                } else {
                    int power=(p.scale[j]+logs[omit[j]][c])&127;
                    int e=power&63;
                    if(e>32) e-=64;
                    assert(abs(e)<=N+1);
                    int a=e<0?inv[1<<(-e)]:(1<<e);
                    if((power-e)&64) a=P-a;
                    int k=index[p.id[j]];
                    x[k]+=a;
                    if(x[k]>=P) x[k]-=P;
                }
            }
            for(int j=0;j<u;++j) if(x[j]) {
                if(!(piv>>j&1)) {
                    piv|=1<<j;
                    if(bits(piv)==u) return false;
                    for(int k=j+1;k<u;++k) rows[j][k]=mul(x[k],inv[x[j]]);
                    break;
                }
                for(int k=j+1;k<u;++k) x[k]=sub(x[k],mul(x[j],rows[j][k]));
            }
        }
        return bits(piv)==u-1;
    }
    void accept(const Propagation& p) {
        ++leaves;
        if(top && d>0 && !possible(p)) return;
        if(!Linear(g,true).circuit(g)) return;
        ++good;
        if(top) {
            // An additional forced comparison gives a second independent
            // stress. In these sizes the closure can then start from a
            // proper support, covered by the extension construction.
            Linear f(g);
            assert(excess(g.n,2*g.n-f.dim)==d);
            auto h=f.closure();
            if(g.n>=6 && g.n>d+2 && h.edges()>g.edges()) return;
            record(h,flats[g.n][d]);
        } else if(circuits.insert(Canonical(g).key).second) {
            list.push_back(g);
            Linear f(g);
            assert(excess(g.n,2*g.n-f.dim)==d);
            record(f.closure(),flats[g.n][d]);
        }
    }
    void vertex(int v,int known,Propagation p) {
        if(top && v==4 && skip_prefix()) return;
        if(v==g.n) {accept(p);return;}
        if(v==known) return;
        if(top && v==quartic && quartic>0 && d<=quartic+1 && !first_pattern()) return;
        if(v<quartic) {
            omit[v]=4;
            pair_rest(v,0,known,p);
            return;
        }
        // At excess three choose representatives when a seeded cubic
        // first becomes a pair endpoint. Sort omissions only within
        // the remaining identical untouched groups.
        bool ordered=twins[v] && (!top || d!=3 || ((untouched>>(v-1))&3)==3);
        int first=ordered?omit[v-1]:0;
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
        int candidates=((2<<known)-(2<<v))&open[c]&capacity;
        if(top) candidates&=~forbid[v];
        EACH(u,candidates) {
            int before=untouched;
            if((untouched>>u&1) && (earlier[u]&untouched&candidates)) continue;
            untouched&=~(1<<u);
            int saved=capacity;
            if(++valence[u]==3+(u<quartic)) capacity^=1<<u;
            if(top) forbid[v]|=1<<u;
            open[c]^=1<<u;
            g.put(c,(1<<u)|(1<<v));
            pair_rest(v,c+1,known+(u==known),p);
            g.clear(c,(1<<u)|(1<<v));
            open[c]^=1<<u;
            if(top) forbid[v]^=1<<u;
            capacity=saved;
            untouched=before;
            --valence[u];
        }
    }
    void generate(int n,int delta,bool atoms=false,int which=-1,string path="") {
        d=delta;
        top=atoms;
        checkpoint=path;
        if(!path.empty()) {
            completed=flats[n][d].read(path);
            if(completed<0) return;
        }
        for(quartic=0;quartic<=d;++quartic) {
            if(which>=0 && quartic!=which) continue;
            Seeds all(n,d,quartic);
            for(size_t k=0;k<all.diagrams.size();++k) {
                g=all.diagrams[k];
                if(top && !g.simple()) continue;
                // A lone quartic with four ordinary pairs cannot have
                // just one other exceptional block away from it. The
                // component sum argument is given in notes/sub12.md.
                if(top && quartic==1) {
                    int big=0;
                    bool hit=false;
                    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>=3) {
                        ++big;
                        if(i==0) hit=true;
                    }
                    if(!hit && big<=1) continue;
                }
                initial=all.counts[k];
                for(auto& row:open) row=0;
                capacity=0;
                untouched=(top && d==3)?((1<<initial)-(1<<quartic)):0;
                for(int v=0;v<n;++v) {
                    earlier[v]=0;
                    if(untouched>>v&1) for(int u=quartic;u<v;++u) {
                        bool same=true;
                        for(int c=0;c<4;++c) {
                            int x=g.b[c][u],y=g.b[c][v];
                            if(x!=y && (bits(x)!=1 || bits(y)!=1)) same=false;
                        }
                        if(same) earlier[v]|=1<<u;
                    }
                    valence[v]=forbid[v]=0;
                    twins[v]=v>quartic && v<initial;
                    for(int c=0;c<4;++c) {
                        int B=g.b[c][v];
                        if(B!=(1<<v)) {++valence[v];forbid[v]|=B;}
                        else open[c]|=1<<v;
                        if(twins[v] && (B^(1<<v))!=(g.b[c][v-1]^(1<<(v-1))) && g.b[c][v-1]!=B)
                            twins[v]=0;
                    }
                    if(valence[v]<3+(v<quartic)) capacity|=1<<v;
                }
                vertex(0,max(1,initial),Propagation{});
            }
            if(n>=9) cerr<<"catalog n="<<n<<" d="<<d<<" quartic="<<quartic
                <<" leaves="<<leaves<<" good="<<good<<" flat="<<flats[n][d].size()<<" cpu="<<secs()<<"\n";
        }
        assert(prefix>=completed);
        flats[n][d].save(checkpoint,-1,true);
        cerr<<"catalog n="<<n<<" d="<<d<<" stored="<<circuits.size()<<" closures="<<flats[n][d].size()<<" cpu="<<secs()<<"\n";
    }
};

} // namespace
