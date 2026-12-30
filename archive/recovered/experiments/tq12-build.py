from pathlib import Path
src=Path("experiments/audit_fourth.cpp").read_text()
def cut(start,end):
    return src[src.index(start):src.index(end)]
s='''// Leading terms on up to twelve rows. See notes/lead12.md.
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
constexpr int N=12, P=6700417;
constexpr int64_t fact[] = {1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600};
using Wide=__int128_t;
string decimal(Wide x) {
    if(x<0) return "-"+decimal(-x);
    return (x<10 ? string() : decimal(x/10))+char('0'+int(x%10));
}
double cpu() {return double(clock())/CLOCKS_PER_SEC;}
'''
s+=cut('constexpr int directions','int target(')
s=s.replace('int aut=0;', 'int64_t aut=0;').replace('Diagram g; int count;', 'Diagram g; int64_t count;')
s+='''// A closed system splits along a block exactly when deleting its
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
'''
s+=cut('int target(', 'enum Kind').replace('record(h,flat[g.n]);','if(atom(h)) record(h,flat[g.n]);')
s+='''// A simple cubic graph survives every two-edge deletion exactly when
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
        if(a==b) return !delta && !flip;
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
        cerr<<"n="<<n<<" case="<<k<<" valid="<<accepted<<" simple="<<rigid<<" cpu="<<cpu()<<"s\\n";
    }
};

'''
s+=cut('Diagram combine(', '// A single comparison')
s+=cut('// For three new contacts', 'void graft(int n)')
s+='''using Triple=array<int,3>;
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
    if(n%2) {
        Generator(n,QUARTIC);
        Generator(n,TRIPLE);
    } else {
        auto gen=Generator(n,CUBIC);
        // With a distinguished vertex and fixed missing color, a labelled
        // simple cubic diagram has exactly one traversal.
        int64_t labelled=4*fact[n-1]*gen.rigid;
        if(n==2) labelled=1;
        cout<<n<<",even,"<<labelled<<endl;
        if(n==12) return;
    }
    for(auto& item:circuits[n]) {
        const Diagram& g=item.second.g;
        if(n%2 || n==2) close_and_record(g);
        else if(simple(g)) record(g,flat[n]);
        if(n<=10) prepare(g);
    }
    cerr<<"n="<<n<<" circuits="<<circuits[n].size()<<" direct="<<flat[n].size()<<" cpu="<<cpu()<<"s\\n";
    if(n%2) {
        graft(n);
        cerr<<"n="<<n<<" atoms="<<flat[n].size()<<" cpu="<<cpu()<<"s\\n";
        table.clear();
        for(auto& item:flat[n]) Refine{item.second};
        for(const auto& [pattern,w]:table) if(w)
            cout<<n<<','<<pattern<<','<<decimal(w)<<'\\n';
        cout.flush();
        cerr<<"n="<<n<<" classes="<<table.size()<<" cpu="<<cpu()<<"s\\n";
    }
    circuits[n].clear();
}

} // namespace

int main(int argc,char** argv) {
    int last=argc>1?atoi(argv[1]):12;
    if(argc>2 || last<2 || last>12) return 2;
    for(int d=2;d*d<=P;++d) assert(P%d);
    inverse[1]=1;
    for(int j=2;j<P;++j) inverse[j]=residue(-int64_t(P/j)*inverse[P%j]);
    Colors q={0,1,2,3};
    do {
        if((q[0]^q[1])==1) group.push_back(q);
    } while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
    cout<<"m,pattern,coefficient\\n";
    for(int n=2;n<=last;++n) generate(n);
}
'''
Path('experiments/lead12.cpp').write_text(s)
