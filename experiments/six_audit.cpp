// Independent verifier for the per-closure data from six_resume.py.
// Build with assertions enabled. No enumeration headers are included.
// Usage and bounds in notes/referee_six.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <tuple>
#include <vector>
using namespace std;

namespace {
constexpr int N = 10, Q = 1000003;
using I = __int128;
int p, n;
int inv_large[Q], inv_small[20], fact[N+1];
int* inv;
int add(int x, int y) {return x+y >= p ? x+y-p : x+y;}
int sub(int x, int y) {return x < y ? x-y+p : x-y;}
int mul(int x, int y) {return static_cast<int>(int64_t(x)*y % p);}
int count(int b) {return __builtin_popcount(unsigned(b));}
int first(int b) {assert(b); return __builtin_ctz(unsigned(b));}
int signweight(int size) {return (size&1 ? 1 : -1)*fact[size-1];}
struct Board {
    int d = 0, orbit = 0, dim = 0, e = 0;
    int b[4][N]{};
    int rank() const {return (3*n-2+d)/2;}
    string collinear() const {
        string a;
        for (int c = 0; c < 4; ++c) if (count(b[c][0]) == n) {
            const auto& h = b[c^1];
            for (int i = 0; i < n; ++i)
                if (first(h[i]) == i) a += char('0'+count(h[i]));
            sort(a.rbegin(),a.rend());
        }
        return a;
    }
    I weight() const {
        I w = 1;
        for (auto& h : b) for (int i = 0; i < n; ++i)
            if (i == first(h[i])) w *= signweight(count(h[i]));
        return w;
    }
};

using Code = array<uint64_t, N>;
struct Canonical {
    // Ordered equitable refinement followed by individualisation. Only
    // the final four-bit pair colours enter the serialisation.
    const Board& a;
    int q[4]{};
    Code best{};
    int aut = 0;
    using Cells = array<int, N>;
    void visit(Cells blocks, int length, int ways) {
        while (length < n) {
            int l = 0;
            Cells next{};
            for (int j = 0; j < length; ++j) {
                int h = blocks[j];
                if (!(h & (h-1))) { next[l++] = h; continue; }
                // For each colour record the multiplicity of neighbours
                // in each cell, including the vertex itself.
                using Word = array<uint64_t,4>;
                array<pair<Word,int>,N> rows{};
                int size = 0;
                while (h) {
                    int i = first(h);
                    h ^= 1<<i;
                    Word sig{};
                    for (int c=0; c<4; ++c)
                        for (int k=0; k<length; ++k)
                            sig[c] = 16*sig[c]+count(a.b[q[c]][i]&blocks[k]);
                    rows[size++] = {sig,i};
                }
                sort(rows.begin(),rows.begin()+size);
                for (int r=0; r<size; ++r) {
                    if (!r || rows[r].first != rows[r-1].first) ++l;
                    next[l-1] |= 1<<rows[r].second;
                }
            }
            blocks = next;
            if (length == l) break;
            length = l;
        }
        if (length == n) {
            Code word{};
            for (int i=1; i<n; ++i) for (int j=0; j<i; ++j)
                for (int c=0; c<4; ++c)
                    word[i] = 2*word[i]+bool(a.b[q[c]][first(blocks[i])]&blocks[j]);
            if (!aut || word < best) {aut = 0; best = word;}
            if (word == best) aut += ways;
            return;
        }
        int j = 0;
        while (count(blocks[j]) == 1) ++j;
        int h = blocks[j];
        for (int k=length; k>j; --k) blocks[k] = blocks[k-1];
        int remain = h;
        while (remain) {
            int i = first(remain);
            int twins = remain;
            for (auto& b : a.b) twins &= b[i];
            remain ^= twins;
            blocks[j] = 1<<i;
            blocks[j+1] = h^(1<<i);
            visit(blocks,length+1,ways*count(twins));
        }
    }
    Code key() {
        for (int i=0; i<4; ++i) for (int k=0; k<2; ++k) {
            q[0] = i;
            q[1] = i^1;
            q[2] = (i&2)^2^k;
            q[3] = q[2]^1;
            visit({(1<<n)-1},1,1);
        }
        assert(int64_t(aut)*a.orbit == 8*fact[n]);
        return best;
    }
};

using Vector = array<int,2*N>;
struct Stresses {
    int h = 0;
    Vector f[4][N]{};
    bool visible(int i) const {
        for (int j=0; j<h; ++j) if (f[0][i][j] || f[1][i][j]) return true;
        return false;
    }
    bool covered() const {
        for (int i=0; i<n; ++i) if (!visible(i)) return false;
        return true;
    }
    // Restrict to the kernel of z in the current parametrisation.
    bool cut(const Vector& z) {
        int i = 0;
        while (i<h && !z[i]) ++i;
        if (i == h) return false;
        const int u = inv[z[i]];
        --h;
        for (auto& col : f) for (int r=0; r<n; ++r) {
            auto& x = col[r];
            if (x[i]) {
                int t = mul(u,x[i]);
                for (int j=i+1; j<=h; ++j) if (z[j]) x[j] = sub(x[j],mul(t,z[j]));
            }
            x[i] = x[h];
        }
        return true;
    }
    bool split(int c, int block) {
        Vector t{};
        for (int b=block; b; b &= b-1)
            for (int i=0; i<h; ++i) t[i] = add(t[i],f[c][first(b)][i]);
        return cut(t);
    }
    int zero(int i) {
        int old = h;
        for (int c=0; c<2; ++c) {
            Vector z = f[c][i];
            cut(z);
        }
        return old-h;
    }
};

int solve(const Board& a, Stresses* stress) {
    // Consecutive comparisons and row operations on [M | I] give
    // primal solutions and comparison dependencies simultaneously.
    constexpr int W = 6*N;
    array<array<int,W>,4*N> M{};
    array<array<int,3>,4*N> data{};
    int e = 0;
    for (int c=0; c<4; ++c) for (int i=0; i<n; ++i) {
        int h = a.b[c][i] & ~((2<<i)-1);
        if (!h) continue;
        int j = first(h);
        auto& row = M[e];
        data[e] = {i,j,c};
        row[2*n+e] = 1;
        if (c != 1) {row[2*i]=1; row[2*j]=p-1;}
        if (c != 0) {row[2*i+1]=(c==3 ? p-1 : 1); row[2*j+1]=p-row[2*i+1];}
        ++e;
    }
    assert(e == a.e);
    int rank = 0;
    int pc[2*N]{}, free[2*N]{}, nf = 0;
    for (int j=0; j<2*n; ++j) {
        int r = rank;
        while (r<e && !M[r][j]) ++r;
        if (r==e) {free[nf++]=j; continue;}
        swap(M[r],M[rank]);
        auto& x = M[rank];
        int scale = inv[x[j]];
        for (int k=j; k<2*n+e; ++k) x[k] = mul(scale,x[k]);
        for (int i=rank+1; i<e; ++i) if (M[i][j]) {
            auto& y = M[i];
            int c = y[j];
            for (int k=j; k<2*n+e; ++k) y[k] = sub(y[k],mul(c,x[k]));
        }
        pc[rank++] = j;
    }
    if (!stress) return rank;
    assert(rank == a.rank() && e-rank == a.dim);
    int implied[4][N]{};
    for (auto& col : implied) fill_n(col,n,(1<<n)-1);
    for (int k=0; k<nf; ++k) {
        int sol[2*N]{};
        sol[free[k]] = 1;
        for (int j=rank-1; j>=0; --j) {
            int& y = sol[pc[j]];
            for (int i=pc[j]+1; i<2*n; ++i) y = sub(y,mul(M[j][i],sol[i]));
        }
        int value[4][N]{};
        for (int i=0; i<n; ++i) {
            int x = sol[2*i], y = sol[2*i+1];
            value[0][i]=x; value[1][i]=y;
            value[2][i]=add(x,y); value[3][i]=sub(x,y);
        }
        for (int c=0; c<4; ++c) for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
            if (value[c][i] != value[c][j]) implied[c][i] &= ~(1<<j);
    }
    for (int c=0; c<4; ++c) for (int i=0; i<n; ++i) assert(implied[c][i] == a.b[c][i]);
    stress->h = e-rank;
    for (int t=0; t<e; ++t) {
        auto [i,j,c] = data[t];
        for (int k=0; k<e-rank; ++k) {
            int coeff = M[rank+k][2*n+t];
            auto& x = stress->f[c][i][k];
            auto& y = stress->f[c][j][k];
            x = add(x,coeff); y = sub(y,coeff);
        }
    }
    assert(stress->covered());
    return rank;
}

struct Part {
    int length = 1, weight = 1;
    int blocks[N]{};
    bool apply(Stresses& s, int c) const {
        // Drop the first part. The remaining part-sums are all needed.
        for (int i=1; i<length; ++i) if (!s.split(c,blocks[i])) return false;
        return length==1 || s.covered();
    }
};
struct Choices {
    int colour;
    vector<Part> choices;
    // Restricted growth strings, adding the next vertex to any part
    // or starting a new part. The weight follows by insertion into a cycle.
    void enumerate(const Stresses& s, int rows, Part& x) {
        if (!rows) {
            Stresses test = s;
            if (x.apply(test,colour)) choices.push_back(x);
            return;
        }
        int next = rows & -rows;
        for (int i=0; i<x.length; ++i) {
            int old = x.weight;
            x.weight *= -count(x.blocks[i]);
            x.blocks[i] |= next;
            enumerate(s,rows^next,x);
            x.blocks[i] ^= next;
            x.weight = old;
        }
        if (x.length < s.h) {
            x.blocks[x.length++] = next;
            enumerate(s,rows^next,x);
            x.blocks[--x.length] = 0;
        }
    }
};
using Weight = array<I,3>;
struct Budget {};
struct Check {
    vector<Choices> lists;
    int remaining, degree;
    Weight value{};
    explicit Check(int visits, int wanted): remaining(visits), degree(wanted) {}
    // Inclusion-exclusion directly on subsets of rows. If a future row is
    // already killed the two terms from including or omitting it cancel.
    void loss(const Stresses& s, int i, int used, I term) {
        if (used>degree) return;
        if (i==n) {value[used] += term; return;}
        if (!s.visible(i)) return;
        loss(s,i+1,used,term);
        if (used == degree) return;
        Stresses small = s;
        int codim = small.zero(i);
        assert(codim>0);
        loss(small,i+1,used+codim,-term);
    }
    void visit(const Stresses& s, int step, I weight) {
        if (s.h==1) {
            for (int i=step; i<int(lists.size()); ++i)
                weight *= lists[i].choices.front().weight;
            value[0]+=weight;
            if (degree) value[1]-=weight;
            return;
        }
        if (step==int(lists.size())) {
            if (degree) loss(s,0,0,weight);
            else value[0]+=weight;
            return;
        }
        auto& list = lists[step];
        for (auto& part : list.choices) if (part.length<=s.h) {
            if (part.length==1) visit(s,step+1,weight*part.weight);
            else {
                if (--remaining<0) throw Budget{};
                Stresses child = s;
                if (part.apply(child,list.colour)) visit(child,step+1,weight*part.weight);
            }
        }
    }
    Weight verify(const Board& a, const Stresses& s) {
        I w = a.orbit;
        for (int c=0; c<4; ++c) for (int i=0; i<n; ++i) {
            int h = a.b[c][i];
            if (first(h)!=i || count(h)<2) continue;
            if (s.h==1) {w*=signweight(count(h)); continue;}
            Choices options{c,{}};
            Part x;
            x.blocks[0] = 1<<i;
            options.enumerate(s,h^(1<<i),x);
            assert(!options.choices.empty() && options.choices.front().length==1);
            if (options.choices.size()==1) w*=options.choices.front().weight;
            else lists.push_back(move(options));
        }
        sort(lists.begin(),lists.end(),[](const Choices& a,const Choices& b){
            return a.choices.size()<b.choices.size();
        });
        visit(s,0,w);
        return value;
    }
};

vector<Board> read(const string& path) {
    vector<Board> list;
    ifstream in(path+".txt");
    int size;
    while (in>>size) {
        Board a;
        in>>a.d>>a.orbit;
        assert(size==n && a.d>=0 && a.d%2==n%2 && a.d<=14-n);
        a.e = 4*n;
        for (auto& col : a.b) {
            for (int i=0; i<n; ++i) {
                in>>col[i];
                assert(in && col[i]>0 && col[i]<(1<<n) && (col[i]&(1<<i)));
                a.e -= first(col[i])==i;
            }
            for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
                assert(bool(col[i]&(1<<j))==(col[i]==col[j]));
        }
        int connected = 1;
        for (int t=0; t<n; ++t) for (int i=0; i<n; ++i) if (connected&(1<<i))
            for (auto& b : a.b) connected |= b[i];
        assert(connected==(1<<n)-1);
        a.dim = a.e-a.rank();
        assert(0<a.dim && a.dim<=14);
        list.push_back(a);
    }
    assert(in.eof() && !list.empty());
    stable_sort(list.begin(),list.end(),[](auto& a,auto& b){return a.dim<b.dim;});
    return list;
}

vector<Weight> weights(const string& path, const string& folder, const vector<Board>& list) {
    vector<Weight> answer(list.size());
    set<int> seen;
    auto save = [&](int j, int d, int h, Weight v) {
        assert(j>=0 && j<int(list.size()) && list[j].d==d && list[j].dim==h);
        assert(seen.insert(j).second || answer[j]==v);
        answer[j] = v;
    };
    if (p==Q) {
        for (const string suffix : {".low",".high"}) {
            ifstream in(path+suffix);
            int j,d,h;
            long long a,b,c;
            while (in>>j>>d>>h>>a>>b>>c) save(j,d,h,{a,b,c});
            assert(in.eof());
        }
        for (int j=0; j<int(list.size()); ++j) {
            auto& a = list[j];
            string shape = a.collinear();
            if (shape.empty()) continue;
            ifstream in(folder+"/c"+shape);
            long long value;
            in>>value;
            assert(in);
            if (a.d==14-n) save(j,a.d,a.dim,{I(a.orbit)*value,0,0});
            else assert(answer[j][0]==I(a.orbit)*value);
        }
    } else {
        ifstream in(path+".eval");
        int j,d;
        long long a,b;
        while (in>>j>>d>>a>>b) save(j,d,list.at(j).dim,{a,-I(b),0});
        assert(in.eof());
    }
    assert(seen.size()==list.size());
    return answer;
}

void run(const string& folder, int field, int max_dim, int budget) {
    p = field ? field : Q;
    string name = (field ? "p"+to_string(field)+"-" : "n")+to_string(n);
    string path = folder+"/"+name;
    auto boards = read(path);
    auto expected = weights(path,folder,boards);
    inv = field ? inv_small : inv_large;
    inv[1]=1;
    for (int i=2; i<p; ++i) {
        inv[i] = p-mul(inv[p%i],p/i);
        assert(mul(inv[i],i)==1);
    }
    set<Code> distinct;
    int by_dim[15]{},checked[15]{}, lift[3]{};
    I twice = 0;
    for (int j=0; j<int(boards.size()); ++j) {
        const auto& a = boards[j];
        ++by_dim[a.dim];
        Code key = Canonical{a}.key();
        assert(distinct.insert(key).second);
        Stresses s;
        solve(a,&s);
        if (field==5) {
            p=Q; inv=inv_large;
            int gain = solve(a,nullptr)-a.rank();
            p=5; inv=inv_small;
            assert(0<=gain && gain<=2);
            if (a.d<2) assert(gain<2);
            else ++lift[gain];
            if (gain==2) {
                assert(a.e==a.rank()+2);
                twice += a.orbit*a.weight();
            }
        }
        if (a.dim>max_dim || !budget) continue;
        try {
            int degree=(field ? 1 : 2)-a.d/2;
            Check check(budget,degree);
            auto value = check.verify(a,s);
            if (value!=expected[j]) {
                cerr<<"Mismatch "<<name<<" row "<<j<<" dimension "<<a.dim<<endl;
                abort();
            }
            ++checked[a.dim];
        } catch (Budget&) {}
    }
    int total=0;
    for (int i=1; i<=14; ++i) total+=checked[i];
    cout<<name<<" closures "<<boards.size()<<" weights "<<total;
    for (int i=1; i<=max_dim; ++i) if (by_dim[i]) cout<<" "<<i<<"="<<checked[i]<<"/"<<by_dim[i];
    if (field==5) {
        cout<<" lifts "<<lift[0]<<" "<<lift[1]<<" "<<lift[2];
        assert(twice==(n==9 ? 307480320 : -958003200));
        cout<<" double "<<static_cast<long long>(twice);
    }
    cout<<endl;
}
} // namespace

int main(int argc, char** argv) {
    assert(argc>=2 && argc<=4);
    int max_dim=argc>=3 ? stoi(argv[2]) : 6;
    int budget=argc>=4 ? stoi(argv[3]) : 1000;
    assert(0<=max_dim && max_dim<=14 && budget>=0);
    fact[0]=1;
    for (int i=1; i<=N; ++i) fact[i]=i*fact[i-1];
    for (int field : {0,5,7,11,13,17,19}) {
        for (n=9; n<=10; ++n) run(argv[1],field,max_dim,budget);
    }
}
