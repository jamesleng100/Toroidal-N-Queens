// Check the one-color cuts in notes/periods_review.md.
// g++ -std=c++17 -O3 -Wall -Wextra experiments/period_cut.cpp -o /tmp/tq-period-cut
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {
using namespace std;
using I = int64_t;
constexpr int N=8;
constexpr int t[3]={0,1,-1}; // labels x, x+y, x-y
using Row = array<I,N>;
int bits(int x) { return __builtin_popcount(x); }
int first(int x) { assert(x); return __builtin_ctz(x); }

struct Type {
    int n,b,delta,x,d;
    auto key() const { return array<int,5>{n,b,delta,x,d}; }
    bool operator<(const Type& a)const {return key()<a.key();}
};
struct Matrix {
    int s,r;
    array<Row,N> row{};
    // The first b columns are the shared Y labels. Column zero is the root.
    // Keep every internal column and just those other columns marked in J.
    I minor(int b, int J) const {
        if(r==0)return 1;
        I a[N][N]{};
        for(int i=0;i<r;++i) {
            int k=0;
            for(int j=b;j<s;++j) a[i][k++]=row[i][j];
            for(int j=1;j<b;++j) if(J&(1<<(j-1))) a[i][k++]=row[i][j];
            assert(k==r);
        }
        I sign=1,den=1;
        for(int j=0;j+1<r;++j) {
            int p=j;
            while(p<r && !a[p][j]) ++p;
            if(p==r) return 0;
            if(p!=j){swap(a[p],a[j]); sign=-sign;}
            for(int h=j+1;h<r;++h) for(int k=j+1;k<r;++k) {
                I num=a[h][k]*a[j][j]-a[h][j]*a[j][k];
                assert(num%den==0);
                a[h][k]=num/den;
            }
            den=a[j][j];
        }
        return sign*a[r-1][r-1];
    }
};
struct Side {
    int n;
    int labels[4][N]{};
    string code() const {
        string out;
        for(int i=0;i<n;++i) {
            for(int c=0;c<4;++c) out+=char('0'+(c==3?labels[c][i]:first(labels[c][i])));
            out+=" ";
        }
        return out;
    }
};
struct Entry {
    int id=0;
    set<string> reps;
};
bool second_pass=false;
int next_id=1;
map<Type,map<vector<I>,Entry>> table;
struct Search {
    int n,m,k,mask,maxx,maxb;
    Side side{};
    using Edge=array<int,3>;
    vector<Edge> tree,rest;
    int e=0,x=0;
    I triple_count=0,part_count=0;
    int collisions[N]{},degree[N]{};
    int groups[N]{};
    bool allow[N+1][N+1][N+1][N+1]{},triple[N+1][N+1]{};
    explicit Search(int size,int total,int bound):n(size),m(total),k(total-2),
        mask((1<<n)-1),maxx(bound),maxb(min(n,m-n)) {
        side.n=n;
        auto enable=[&](Type a) {
            if(a.x>maxx || a.d<2 || a.d>k-2 || a.b>maxb)return;
            allow[a.b][a.delta][a.x][a.d]=true;
            triple[a.x][a.d]=true;
        };
        if(second_pass) {
            for(auto& [a,bank]:table) if(a.n==n) {
                for(auto& [v,item]:bank) if(item.id) {enable(a);break;}
            }
        } else if(n>m-n) {
            for(auto& [a,bank]:table) if(a.n==m-n && !bank.empty()) {
                for(int j=0;j+a.x<=maxx;++j)
                    enable(Type{n,a.b,a.b-1-a.delta,j,k-a.d});
            }
        } else {
            for(int b=1;b<=maxb;++b) for(int l=0;l<b;++l)
                for(int i=0;i<=maxx;++i) for(int j=2;j<=k-2;++j)
                    enable(Type{n,b,l,i,j});
        }
    }

    void profile(int b,int s) {
        int r=int(rest.size()), delta=s-r-1;
        // For each tree edge v->w of color c, x_w=x_v+t_c*(y_v-y_w).
        auto &y=side.labels[3];
        Row pos[N]{};
        for(auto [v,w,c]:tree) {
            pos[w]=pos[v];
            pos[w][y[v]]+=t[c];
            pos[w][y[w]]-=t[c];
        }
        Matrix mat{s,r};
        int j=0;
        for(auto [v,w,c]:rest) {
            auto &a=mat.row[j++];
            for(int i=0;i<s;++i) a[i]=pos[v][i]-pos[w][i];
            a[y[v]]+=t[c];
            a[y[w]]-=t[c];
        }
        vector<I> v(1<<(b-1));
        int sign=0;
        for(int J=0;J<int(v.size());++J) if(bits(J)==r-(s-b)) {
            I value=mat.minor(b,J);
            if(!sign && value) sign=(value>0?1:-1);
            v[J]=sign*value;
        }
        if(sign) {
            auto& entry=table[Type{n,b,delta,x,e-x}][v];
            if(second_pass && entry.id)entry.reps.insert(side.code());
        }
    }
    void pins(int s,int needed) {
        ++part_count;
        int delta=s-1-int(rest.size());
        if(delta<0 || delta>=maxb || bits(needed)>maxb) return;
        int optional=((1<<s)-1)^needed;
        for(int sub=optional;;sub=(sub-1)&optional) {
            int use=needed|sub, b=bits(use);
            if(b>delta && b<=maxb && allow[b][delta][x][e-x]) {
                int count=0,shared[N]{};
                for(int j=0;j<s;++j) if(use&(1<<j)) shared[count++]=j;
                do {
                    auto &y=side.labels[3];
                    for(int i=0;i<b;++i)
                        for(int z=groups[shared[i]];z;z&=z-1) y[first(z)]=i;
                    int next=b;
                    for(int j=0;j<s;++j) if(!(use&(1<<j))) {
                        for(int z=groups[j];z;z&=z-1) y[first(z)]=next;
                        ++next;
                    }
                    profile(b,s);
                } while(next_permutation(shared,shared+b));
            }
            if(!sub)break;
        }
    }
    void choose_y(int unused,int s,int needed) {
        if(!unused){pins(s,needed);return;}
        if(s+bits(unused)<=int(rest.size()))return;
        int v=first(unused), opts=unused&~collisions[v];
        for(int sub=opts;;sub=(sub-1)&opts) {
            bool ok=true;
            for(int z=sub;z;z&=z-1)
                if((z&(z-1))&collisions[first(z)]) {ok=false;break;}
            if(ok) {
                groups[s]=sub|(1<<v);
                int add=(!sub && degree[v]==2)?1<<s:0;
                choose_y(unused^groups[s],s+1,needed|add);
            }
            if(!sub)break;
        }
    }
    void complete() {
        if(e-x>k-2 || e-x<2 || x>maxx || e<n) return;
        if(!triple[x][e-x])return;
        ++triple_count;
        tree.clear(); rest.clear();
        vector<Edge> edges;
        for(int i=0;i<n;++i) {
            collisions[i]=0;
            for(int c=0;c<3;++c) {
                int B=side.labels[c][i];
                collisions[i]|=B;
                if(first(B)==i) for(int z=B&(B-1);z;z&=z-1)
                    edges.push_back({i,first(z),c});
            }
        }
        int seen=1;
        while(seen!=mask) {
            int last=seen;
            for(auto it=edges.begin();it!=edges.end();) {
                auto [u,v,c]=*it;
                if(!(seen&(1<<u)))swap(u,v);
                if((seen&(1<<u)) && !(seen&(1<<v))) {
                    tree.push_back({u,v,c}); seen|=1<<v;
                    it=edges.erase(it);
                } else ++it;
            }
            assert(seen!=last);
        }
        rest=edges;
        assert(int(tree.size()+rest.size())==e);
        choose_y(mask,0,0);
    }
    void grow(int i,int c,int known) {
        if(x>maxx || e-x>k-2 || e>n+maxx-2) return;
        if(i==n) {complete();return;}
        if(i==known)return;
        if(c==3){if(degree[i]>=2)grow(i+1,0,known);return;}
        auto& col=side.labels[c];
        if(col[i]){grow(i,c+1,known);return;}
        int available=0;
        for(int j=i+1;j<known;++j) if(!col[j]) available|=1<<j;
        for(int sub=available;;sub=(sub-1)&available) {
            int B=sub|(1<<i);
            bool ok=true;
            for(int z=B;z;z&=z-1) for(int j=0;j<3;++j)
                if(side.labels[j][first(z)]&(z&(z-1))) ok=false;
            if(ok) for(int add=0;add<=n-known;++add) {
                int group=B|(((1<<add)-1)<<known);
                int inc=bits(group)-1;
                e+=inc; x+=(c==0?inc:0);
                for(int z=group;z;z&=z-1) {
                    col[first(z)]=group;
                    degree[first(z)]+=inc>0;
                }
                grow(i,c+1,known+add);
                for(int z=group;z;z&=z-1) {
                    col[first(z)]=0;
                    degree[first(z)]-=inc>0;
                }
                e-=inc; x-=(c==0?inc:0);
            }
            if(!sub)break;
        }
    }
    void run() {
        grow(0,0,1);
        size_t count=0;
        for(auto &[key,bank]:table)if(key.n==n)count+=bank.size();
        cerr<<"size "<<n<<", triples "<<triple_count<<", partitions "<<part_count
            <<", profiles "<<count<<", CPU "<<double(clock())/CLOCKS_PER_SEC<<"\n";
    }
};
I combine(const vector<I>& a,const vector<I>& b){
    assert(a.size()==b.size());
    I total=0;
    int mask=int(a.size())-1;
    for(int i=0;i<=mask;++i)if(a[i]) {
        int inversions=0;
        for(int z=i;z;z&=z-1) inversions+=bits((mask^i)&((z&-z)-1));
        total+=(inversions%2?-1:1)*a[i]*b[mask^i];
    }
    return abs(total);
}
}
int main(int argc,char**argv){
    int k=(argc>1?atoi(argv[1]):8), m=k+2;
    int bound=(argc>2?atoi(argv[2]):5);
    assert(k>=4 && k<=N+1 && bound>=1 && bound<=k);
    for(int n=3;n<=m-3;++n)Search(n,m,bound).run();
    map<int,int64_t> counts;
    map<int,int> best;
    for(auto &[a,p]:table)for(auto &[b,q]:table)
        if(a.n+b.n==m && a.n<=b.n && a.b==b.b && a.delta+b.delta==a.b-1
             && a.x+b.x<=bound && a.d+b.d==k) {
            for(auto &[x,s]:p)for(auto &[y,t]:q) {
                int value=int(combine(x,y));
                if(!value)continue;
                best[a.n]=max(best[a.n],value);
                while(value%2==0)value/=2;
                while(value%3==0)value/=3;
                ++counts[value];
                if(value>19) {
                    if(!s.id)s.id=next_id++;
                    if(!t.id)t.id=next_id++;
                    cout<<"pair "<<value<<" "<<a.b<<" "<<s.id<<" "<<t.id<<"\n";
                }
            }
        }
    second_pass=true;
    for(int n=3;n<=m-3;++n)Search(n,m,bound).run();
    for(auto& [a,p]:table)for(auto& [x,s]:p)if(s.id){
        assert(!s.reps.empty());
        for(const auto& r:s.reps)cout<<"part "<<s.id<<" "<<r<<"\n";
    }
    for(auto [n,value]:best) cout<<"size "<<n<<" max determinant "<<value<<"\n";
    for(auto [value,num]:counts)cout<<"admissible part "<<value<<", profile pairs "<<num<<"\n";
}
