// Connected diagrams with near-minimal rank. See notes/fast.md.
// g++ -O2 -std=c++17 -Wall -Wextra experiments/fast.cpp -o /tmp/fast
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
#ifndef FAST_PRIME
#define FAST_PRIME 524287
#endif
constexpr int N=10, P=FAST_PRIME;
static_assert(P==5 || P==7 || P==11 || P==13 || P==524287);
#ifdef FAST_NINE_LEADING
// Leading degree on nine rows for the fifth-order arithmetic terms.
constexpr int LAST=N, MAX_EXCESS=1;
#else
constexpr int LAST=(P==5 || P==7 ? 8 : N), MAX_EXCESS=2;
#endif
using i128=__int128_t;
string decimal(i128 x) {
    if(x<0) return "-"+decimal(-x);
    if(x<10) return string(1,char('0'+int(x)));
    return decimal(x/10)+char('0'+int(x%10));
}
using Mask = uint16_t;
constexpr Mask PORT = 1u << N, OPEN = 2u << N;
using Quad = array<int,4>;
vector<Quad> sym;
int inv[P], fac[N+1];
int low(int b) {assert(b); return __builtin_ctz(b);}
int size_of(int b) {return __builtin_popcount(b);}
#define FORBITS(i,x) for(int rem_##i=(x),i; rem_##i && ((i=low(rem_##i)),1); rem_##i&=rem_##i-1)
int mult(int a,int b) {return (int)(int64_t(a)*b%P);}
int sub(int a,int b) {return a-b+(a<b?P:0);}
double secs() {return double(clock())/CLOCKS_PER_SEC;}
void init() {
    Quad q{0,1,2,3};
    do if(q[0]/2==q[1]/2) sym.push_back(q); while(next_permutation(q.begin(),q.end()));
    assert(sym.size()==8);
    for (int j=2;j*j<=P;++j) assert(P%j);
    inv[1]=1;
    for (int j=2;j<P;++j) {inv[j]=P-mult(P/j,inv[P%j]); assert(mult(j,inv[j])==1);}
    fac[0]=1;
    for (int j=1;j<=N;++j) fac[j]=j*fac[j-1];
}

struct Graph {
    int n;
    // 0 = omitted, PORT = pinned to the origin, else mask of whole block.
    Mask b[N][4]{};
    void set(int c,Mask B) {
        FORBITS(i,B) b[i][c]=B;
    }
    void pin(int c,Mask B) {
        FORBITS(i,B) b[i][c]=PORT;
    }
    Graph permute(Quad p) const {
        Graph h{n};
        for (int i=0;i<n;++i) for(int c=0;c<4;++c) h.b[i][c]=b[i][p[c]];
        return h;
    }
    int edges() const {
        int e=0;
        for (int i=0;i<n;++i) for(Mask B:b[i]) e+=B && low(B)!=i;
        return e;
    }
};

// Canonicalize by traversing the connected colored diagram from every
// possible root, branching only on order within a newly encountered block.
using Key = array<unsigned char,4*N>;
struct Hash {
    size_t operator()(Key const &k) const {
        uint64_t h=0;
        for(unsigned x:k) h=h*1000003u+x;
        return h;
    }
};
using Seen=unordered_set<Key,Hash>;
struct Canon {
    const Graph& g;
    int order[N]{}, number[N]{}, aut=0;
    Key key{}, best{};
    void walk(int pos,int count,Quad colors,int cmp) {
        while(pos<4*g.n) {
            assert(pos/4<count);
            int u=order[pos/4], c=colors[pos%4], B=g.b[u][c];
            int value=B?1:0, before=count;
            if(B && B!=PORT) {
                int first=N;
                FORBITS(v,B) {
                    if(number[v]<0) {
                        order[count]=v;
                        number[v]=count++;
                    }
                    first=min(first,number[v]);
                }
                value=first+2;
            }
            key[pos]=value;
            if(cmp==0) cmp=value-best[pos];
            if(count>before) {
                if(cmp<=0) {
                    // The previous branch may have changed best. Recheck the prefix.
                    int next_cmp=cmp;
                    do {
                        for(int j=before;j<count;++j) number[order[j]]=j;
                        walk(pos+1,count,colors,next_cmp);
                        next_cmp=0;
                    } while(next_permutation(order+before,order+count));
                }
                for(int j=before;j<count;++j) number[order[j]]=-1;
                return;
            }
            if(cmp>0) return;
            ++pos;
        }
        if(key<best) {best=key;aut=1;}
        else if(key==best) ++aut;
    }
    Canon(const Graph& diagram,bool all=true):g(diagram) {
        best.fill(255);
        fill_n(number,N,-1);
        // An invariant local profile reduces the number of possible roots.
        int profile[N][4];
        for(int i=0;i<g.n;++i) for(int c=0;c<4;++c)
            profile[i][c]=size_of(g.b[i][c]);
        int least=1<<17;
        for(auto q:sym) {
            for(int root=0;root<g.n;++root) {
                int code=0;
                for(int c:q) code=code*16+profile[root][c];
                least=min(least,code);
            }
            if(!all) break;
        }
        for(auto q:sym) {
            for(int root=0;root<g.n;++root) {
                int code=0;
                for(int c:q) code=code*16+profile[root][c];
                if(code!=least) continue;
                number[root]=0;
                order[0]=root;
                walk(0,1,q,0);
                number[root]=-1;
            }
            if(!all) break;
        }
        assert(aut);
    }
};

constexpr int M=2*N;
using Row = array<int,M>;
struct Flows {
    int dim,rank;
    bool active=false;
    int hyperplanes=0;
    // Values of the four frequencies at a degree-three vertex in terms
    // of its single scalar. Rows are indexed by the omitted direction.
    static constexpr int scalar[4][4]={
        {0,P-2,1,P-1},{P-2,0,1,1},{P-1,1,0,1},{P-1,P-1,1,0}
    };
    static constexpr int paircoef[4][2]={
        {P-1,P-1},{P-1,1},{1,0},{0,1}
    };
    // In rank-only mode skip testing that all incidences can be nonzero.
    Flows(const Graph& g,bool check=true,bool count=true) {
        int start[N], omit[N], nv=0;
        for(int i=0;i<g.n;++i) {
            start[i]=nv++;
            omit[i]=-1;
            for(int c=0;c<4;++c)
                if(!g.b[i][c]) {assert(omit[i]<0);omit[i]=c;}
            if(omit[i]<0) ++nv;
        }
        Row A[M];
        int piv=0;
        dim=nv;
        rank=g.edges()-nv;
        for(int i=0;i<g.n;++i) for(int c=0;c<4;++c) {
            int B=g.b[i][c];
            if(!B || B==PORT || low(B)!=i) continue;
            Row d{};
            FORBITS(j,B) {
                int k=start[j];
                if(omit[j]>=0) d[k]=scalar[omit[j]][c];
                else {d[k]=paircoef[c][0];d[k+1]=paircoef[c][1];}
            }
            for(int k=start[i];k<nv;++k) if(d[k]) {
                if(!(piv>>k&1)) {
                    piv|=1<<k;
                    --dim;
                    ++rank;
                    int scale=inv[d[k]];
                    for(int j=k+1;j<nv;++j) A[k][j]=mult(scale,d[j]);
                    break;
                }
                for(int j=k+1;j<nv;++j) d[j]=sub(d[j],mult(d[k],A[k][j]));
            }
        }
        if(!check || !dim) return;
        Row basis[M]{};
        int col=0;
        for(int i=nv-1;i>=0;--i) {
            if(piv>>i&1) {
                for(int j=i+1;j<nv;++j) if(A[i][j])
                    for(int k=0;k<col;++k)
                        basis[i][k]=sub(basis[i][k],mult(A[i][j],basis[j][k]));
            } else basis[i][col++]=1;
        }
        assert(col==dim);
        Row seen[4*N];
        for(int i=0;i<g.n;++i) {
            for(int c=0;c<(omit[i]<0?4:1);++c) {
                int p=start[i];
                Row d{};
                if(omit[i]>=0) d=basis[p];
                else for(int j=0;j<dim;++j)
                    d[j]=(mult(paircoef[c][0],basis[p][j])+mult(paircoef[c][1],basis[p+1][j]))%P;
                int k=0;
                while(k<dim && !d[k]) ++k;
                if(k==dim) return;
                if(count) {
                    int a=inv[d[k]];
                    for(int j=k;j<dim;++j) d[j]=mult(d[j],a);
                    int l=0;
                    while(l<hyperplanes && d!=seen[l]) ++l;
                    if(l==hyperplanes) seen[hyperplanes++]=d;
                }
            }
        }
        active=true;
    }
};

// Label forms on a basis of the primal solution space.
struct Closure {
    Row label[N][4]{};
    int dim=0;
    Closure(const Graph& g) {
        int nv=2*g.n, piv=0;
        Row A[M];
        for(int i=0;i<g.n;++i) for(int c=0;c<4;++c) {
            int B=g.b[i][c];
            if(!B || low(B)!=i) continue;
            FORBITS(j,B^(1<<i)) {
                Row d{};
                if(c!=1) d[2*i]=1, d[2*j]=P-1;
                if(c!=0) d[2*i+1]=c==3?P-1:1,d[2*j+1]=P-d[2*i+1];
                for(int k=2*i;k<nv;++k) if(d[k]) {
                    if(!(piv>>k&1)) {
                        piv|=1<<k;
                        int scale=inv[d[k]];
                        for(int t=k+1;t<nv;++t) A[k][t]=mult(scale,d[t]);
                        break;
                    }
                    for(int t=k+1;t<nv;++t) d[t]=sub(d[t],mult(d[k],A[k][t]));
                }
            }
        }
        for(int i=nv-1;i>=0;--i) {
            Row& z=label[i/2][i%2];
            if(piv>>i&1) {
                for(int j=i+1;j<nv;++j) if(A[i][j])
                    for(int k=0;k<dim;++k)
                        z[k]=sub(z[k],mult(A[i][j],label[j/2][j%2][k]));
            } else z[dim++]=1;
        }
        for(int i=0;i<g.n;++i) for(int k=0;k<dim;++k) {
            label[i][2][k]=(label[i][0][k]+label[i][1][k])%P;
            label[i][3][k]=sub(label[i][0][k],label[i][1][k]);
        }
    }
};

struct Catalog {
    Graph g;
    int delta;
    Seen seen;
    vector<Graph> list;
    int64_t leaves=0, nodes=0;
    void add(int i,int c,int known,int left,bool omitted,int block,int free,int old) {
        // A block always contains i. Other members can be unprocessed
        // vertices already discovered, or the next consecutive names.
        if(free<=g.n-known) {
            Mask B=block | (((1<<free)-1)<<known);
            g.set(c,B);
            visit(i,c+1,known+free,left,omitted);
            FORBITS(v,B) g.b[v][c]=OPEN;
        }
        if(free) for(int j=old;j<known;++j) if(g.b[j][c]==OPEN)
            add(i,c,known,left,omitted,block|(1<<j),free-1,j+1);
    }
    void visit(int i,int c,int known,int left,bool omitted) {
        ++nodes;
        if(c==4) {
            if(!omitted && !left) return;
            left-=!omitted;
            ++i;
            if(i==known) {
                if(i!=g.n || left) return;
                ++leaves;
                auto f=Flows(g,true,false);
                if(f.dim==1 && f.active) {
                    assert(2*g.edges()-3*i==delta);
                    auto k=Canon(g).best;
                    if(seen.insert(k).second) list.push_back(g);
                }
                return;
            }
            c=0;
            omitted=false;
        }
        if(g.b[i][c]!=OPEN) {
            visit(i,c+1,known,left,omitted);
            return;
        }
        if(!omitted) {
            g.b[i][c]=0;
            visit(i,c+1,known,left,true);
            g.b[i][c]=OPEN;
        }
        if(c==3 && !omitted && !left) return;
        for(int k=0;k<=left;++k)
            add(i,c,known,left-k,omitted,1<<i,k+1,i+1);
    }
    Catalog(int n,int d):g{n},delta(d) {
        for(int i=0;i<n;++i) fill_n(g.b[i],4,OPEN);
        // Any circuit in range has a cubic vertex, except possibly two
        // quartic vertices. Those have stress dimension two.
        g.b[0][0]=0;
        visit(0,1,1,d,true);
        cerr<<"catalog n="<<n<<" excess="<<d<<" nodes="<<nodes<<" leaves="<<leaves
            <<" orbits="<<list.size()<<" cpu="<<secs()<<"s\n";
    }
};

int max_excess=2;
int excess_limit(int n) {return min({2-n%2,LAST-n,max_excess});}
struct Entry {Graph g; int excess,aut;};
struct Bag {
    Seen seen;
    vector<Entry> list;
    bool insert(Graph g,int d,bool all=true) {
        auto code=Canon(g,all);
        if(!seen.insert(code.best).second) return false;
        list.push_back({g,d,code.aut});
        return true;
    }
};
struct Search {
    int limit;
    Bag partial[N+1],rel[N+1];
    uint64_t rel_tests=0, merges=0;
    void relative(Graph g) {
        int d=2*g.edges()-3*g.n-2;
        assert(d>=0);
        if(d>excess_limit(g.n)) return;
        auto f=Flows(g,true,false);
        if(f.dim!=1 || !f.active) return;
        for(auto q:sym) rel[g.n].insert(g.permute(q),d,false);
    }
    void base(Graph g,int delta) {
        int n=g.n;
        partial[n].insert(g,delta);
        for(int i=0;i<n;++i) for(int c=0;c<4;++c) {
            int B=g.b[i][c];
            if(!B || low(B)!=i) continue;
            Graph h=g;
            h.pin(c,B);
            if(n+2<=limit) relative(h);
            // Deleting two pair blocks is needed only for excess two.
            if(size_of(B)!=2 || delta || n+2>limit) continue;
            for(int j=i;j<n;++j) for(int a=0;a<4;++a) {
                int D=g.b[j][a];
                if(a==c || (j==i && a<c) || size_of(D)!=2 || low(D)!=j) continue;
                Graph z=h;
                z.pin(a,D);
                relative(z);
            }
        }
        // Remove one vertex and pin its former block mates. Keep each
        // unaffected block intact. Permute vertex v to the end first.
        for(int v=0;v<n;++v) {
            Graph h{n-1};
            for(int i=0;i<n-1;++i) for(int c=0;c<4;++c) {
                int B=g.b[i==v?n-1:i][c];
                if(B>>v&1) h.b[i][c]=PORT;
                else h.b[i][c]=(B&((1<<(n-1))-1))|(((B>>(n-1))&1)<<v);
            }
            int ports=0;
            for(int i=0;i<h.n;++i) for(int B:h.b[i]) ports+=B==PORT;
            if(ports<=4) relative(h);
        }
    }
    // In each recursive call, attach the next port to any one block
    // (a singleton is allowed) of the same color in the old graph.
    void anchors(Graph& g,int s,int pos) {
        while(pos<4*g.n && g.b[pos/4][pos%4]!=PORT) ++pos;
        if(pos==4*g.n) {
            ++rel_tests;
            auto f=Flows(g,false,false);
            int d=2*f.rank-3*g.n+2;
            assert(d>=0);
            if(d<=excess_limit(g.n)) partial[g.n].insert(g,d);
            return;
        }
        int i=pos/4,c=pos%4;
        for(int j=0;j<s;++j) {
            int B=g.b[j][c];
            if(B && low(B)!=j) continue;
            int merged=(B?B:(1<<j))|(1<<i);
            g.set(c,merged);
            anchors(g,s,pos+1);
            g.b[i][c]=PORT;
            if(B) g.set(c,B); else g.b[j][c]=0;
        }
    }
    void extend(int n) {
        for(int s=2;s<n;++s) {
            for(auto const& a:partial[s].list) {
                for(auto const& b:rel[n-s].list) if(a.excess+b.excess<=excess_limit(n)) {
                    Graph g=a.g;
                    g.n=n;
                    for(int i=s;i<n;++i) for(int c=0;c<4;++c) {
                        int B=b.g.b[i-s][c];
                        g.b[i][c]=(B==PORT?PORT:(B<<s));
                    }
                    anchors(g,s,4*s);
                }
            }
        }
        cerr<<"partial n="<<n<<" orbits="<<partial[n].list.size()<<" rel="<<rel[n].list.size()
            <<" tested="<<rel_tests<<" cpu="<<secs()<<"s\n";
    }
    using Label=array<int,5>; // ordinary degree, active counts
    map<Label,i128> total;
    void contribute(Entry const& z,Flows const& f) {
        auto const& g=z.g;
        i128 w=8*fac[g.n];
        assert(w%z.aut==0);
        w/=z.aut;
        Quad a{};
        for(int i=0;i<g.n;++i) for(int c=0;c<4;++c) {
            int B=g.b[i][c];
            if(!B) continue;
            ++a[c];
            if(low(B)==i) {
                int e=size_of(B)-1;
                w*=fac[e]*(e%2?-1:1);
            }
        }
        for(auto q:sym) {
            Label l{f.rank-g.n,a[q[0]],a[q[1]],a[q[2]],a[q[3]]};
            total[l]+=w;
            if(excess_limit(g.n)>=2 && !z.excess) {
                ++l[0];
                total[l]-=w*f.hyperplanes;
            }
        }
    }
    void complete(int n) {
        // Generate all coarsenings, including rank-preserving merges.
        Bag finals=partial[n];
        total.clear();
        int active=0;
        for(size_t at=0;at<finals.list.size();++at) {
            if(at && !(at%50000)) cerr<<"processed="<<at<<" total="<<finals.list.size()<<" cpu="<<secs()<<"s\n";
            Entry z=finals.list[at];
            auto const& g=z.g;
            auto f=Flows(g);
            Closure close(g);
            assert(f.rank+close.dim==2*n);
            assert(2*f.rank-3*n+2==z.excess);
            if(f.active) {
                ++active;
                contribute(z,f);
            }
            for(int c=0;c<4;++c) for(int i=0;i<n;++i) {
                int B=g.b[i][c];
                if(B && low(B)!=i) continue;
                for(int j=i+1;j<n;++j) {
                    int D=g.b[j][c];
                    if(D && low(D)!=j) continue;
                    int d=z.excess+2*(close.label[i][c]!=close.label[j][c]);
                    if(d<=excess_limit(n)) {
                        Graph h=g;
                        h.set(c,(B?B:(1<<i))|(D?D:(1<<j)));
                        ++merges;
                        finals.insert(h,d);
                    }
                }
            }
        }
        cerr<<"final n="<<n<<" orbits="<<finals.list.size()<<" active="<<active
            <<" tested="<<merges<<" cpu="<<secs()<<"s\n";
        for(auto const& [l,w]:total) if(w) {
            assert(w%8==0);
            cout<<n;
            for(int a:l) cout<<','<<a;
            cout<<','<<decimal(w/8)<<"\n";
        }
        cout.flush();
    }
    // In a run starting at row nine, one unit of excess suffices.
    // At row ten, only excess zero is possible.
    explicit Search(int m,int first):limit(m) {
        max_excess=min(MAX_EXCESS,LAST-first);
        cout<<"m,degree,a,b,c,d,coefficient\n";
        for(int n=2;n<=limit;++n)
            for(int d=n%2;d<=excess_limit(n);d+=2)
                for(auto g:Catalog(n,d).list) base(g,d);
        for(int n=2;n<=limit;++n) {
            extend(n);
            if(n>=first) complete(n);
        }
    }
};
int main(int argc,char **argv) {
    init();
    int m=argc>1?atoi(argv[1]):LAST;
    int first=argc>2?atoi(argv[2]):2;
    if(first<2 || m>LAST || m<first || argc>3) return 2;
    Search run(m,first);
}
