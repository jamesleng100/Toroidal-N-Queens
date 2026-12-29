// Independent collinear check. Work with the projections of the stress
// spaces before and after row deletion. See notes/referee_six.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using namespace std;
namespace {
constexpr int Q=1000003, K=7, M=10;
using I=__int128;
int inv[Q], fact[M+1];
int add(int a,int b){return a+b>=Q ? a+b-Q : a+b;}
int sub(int a,int b){return a>=b ? a-b : a-b+Q;}
int mul(int a,int b){return int(int64_t(a)*b%Q);}
int count(int a){return __builtin_popcount(unsigned(a));}
int wt(int b){return (count(b)%2 ? 1 : -1)*fact[count(b)-1];}
int low(int a){assert(a);return __builtin_ctz(unsigned(a));}
using Perm=array<int,K>;
struct Partition {
    int len=0;
    int blocks[K]{};
    int single=0, weight=1;
    int key(const Perm& p)const{
        int num[K]{};
        for(int j=0;j<len;++j)
            for(int a=blocks[j];a;a&=a-1) num[p[low(a)]]=blocks[j];
        int out=0;
        for(int i=0;i<K;++i){
            int j=0;
            while(num[j]!=num[i]) ++j;
            out=8*out+j;
        }
        return out;
    }
};
void partitions(vector<Partition>& all,int b,Partition p){
    if(!b){all.push_back(p);return;}
    int v=b&-b;
    int rest=b^v;
    for(int h=rest;;h=(h-1)&rest){
        auto z=p;
        z.blocks[z.len++]=h|v;
        if(!h) z.single|=v;
        z.weight*=wt(h|v);
        partitions(all,b^h^v,z);
        if(!h) break;
    }
}

// Independent coordinates l and r on the two diagonal colours. The
// private axis is l+r, and the axis common to all clusters is l-r.
using Form=array<int,2*K>;
struct Private {
    int n=0, dim=0;
    array<Form,K> l{},r{};
    Private(int size,const Partition& a,const Partition& b):n(size){
        auto assign=[&](auto& rows,const Partition& p){
            for(int i=0;i<p.len;++i){
                int h=p.blocks[i],root=low(h);
                for(h&=h-1;h;h&=h-1){
                    rows[root][dim]=Q-1;
                    rows[low(h)][dim++]=1;
                }
            }
        };
        assign(l,a);
        assign(r,b);
    }
    bool impose(Form z){
        int d=0;
        while(d<dim && !z[d]) ++d;
        if(d==dim) return false;
        --dim;
        for(int i=0;i<n;++i) for(auto row : {&l[i],&r[i]}){
            auto& y=*row;
            if(y[d]) {
                int c=mul(y[d],inv[z[d]]);
                for(int j=d+1;j<=dim;++j) y[j]=sub(y[j],mul(c,z[j]));
            }
            y[d]=y[dim];
        }
        return true;
    }
    bool join(const Partition& a){
        for(int t=1;t<a.len;++t){
            Form z{};
            for(int h=a.blocks[t];h;h&=h-1){
                int i=low(h);
                for(int j=0;j<dim;++j) z[j]=add(z[j],add(l[i][j],r[i][j]));
            }
            if(!impose(z)) return false;
        }
        return true;
    }
    bool live(int k) const {
        for(int i=k;i<n;++i){
            int j=0;
            while(j<dim && !l[i][j] && !r[i][j]) ++j;
            if(j==dim) return false;
        }
        return true;
    }
};

using Row=array<int,K>;
using Mat=array<Row,K>;
struct Projection {
    int size=0, rank=0;
    // A basis of the image in the common coordinates with pivots at
    // a subset of the row indices.
    Mat rows{};
    bool operator<(const Projection& b)const{return rows<b.rows;}
    explicit Projection(const Private& s): size(s.n) {
        for(int j=0;j<s.dim;++j){
            Row y{};
            for(int i=0;i<size;++i) y[i]=sub(s.l[i][j],s.r[i][j]);
            for(int i=0;i<size;++i) if(rows[i][i] && y[i]){
                int t=y[i];
                for(int k=i;k<size;++k) y[k]=sub(y[k],mul(t,rows[i][k]));
            }
            int r=0;
            while(r<size && !y[r]) ++r;
            if(r==size) continue;
            int t=inv[y[r]];
            for(int k=r;k<size;++k) y[k]=mul(t,y[k]);
            for(int i=0;i<r;++i) if(rows[i][r]){
                t=rows[i][r];
                for(int k=r;k<size;++k) rows[i][k]=sub(rows[i][k],mul(t,y[k]));
            }
            rows[r]=y;
            ++rank;
        }
    }
    Mat projector() const {
        // Exact orthogonal projector A^T (A A^T)^{-1} A, used only for
        // isomorphism. Invertibility over the field is explicitly tested.
        Mat x{},orig{},m{};
        int t=0;
        for(int i=0;i<size;++i) if(rows[i][i]) x[t++]=rows[i];
        assert(t==rank);
        orig=x;
        for(int i=0;i<rank;++i) for(int j=0;j<rank;++j)
            for(int k=0;k<size;++k) m[i][j]=add(m[i][j],mul(x[i][k],x[j][k]));
        for(int r=0;r<rank;++r) {
            int i=r;
            while(i<rank && !m[i][r]) ++i;
            assert(i<rank);
            swap(m[i],m[r]);swap(x[i],x[r]);
            int t=inv[m[r][r]];
            for(int k=0;k<rank;++k) m[r][k]=mul(t,m[r][k]);
            for(int k=0;k<size;++k) x[r][k]=mul(t,x[r][k]);
            for(int j=0;j<rank;++j) if(j!=r && m[j][r]){
                int z=m[j][r];
                for(int k=0;k<rank;++k) m[j][k]=sub(m[j][k],mul(z,m[r][k]));
                for(int k=0;k<size;++k) x[j][k]=sub(x[j][k],mul(z,x[r][k]));
            }
        }
        Mat a{};
        for(int i=0;i<size;++i) for(int j=0;j<size;++j)
            for(int k=0;k<rank;++k) a[i][j]=add(a[i][j],mul(orig[k][i],x[k][j]));
        return a;
    }
};
using Pair=pair<Projection,Projection>;
using States=map<Pair,I>;

void remove_rows(const Private& s,const Projection& full,int dim,int start,I w,States& out){
    if(!s.live(start)) return;
    Projection part(s);
    if(full.rank-part.rank!=dim-s.dim) return;
    out[{full,part}]+=w;
    for(int j=start;j<s.n;++j){
        Private child=s;
        child.impose(child.l[j]); child.impose(child.r[j]);
        remove_rows(child,full,dim,j+1,-w,out);
    }
}

// The projectors determine both subspaces. Permuting rows and columns
// simultaneously gives exactly the orbit under coordinate permutations.
using Label=array<uint64_t,K*(K+1)/2>;
Label canonical(const Pair& z){
    int n=z.first.size;
    Mat a=z.first.projector(), b=z.second.projector();
    uint64_t x[K][K]{};
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        x[i][j]=uint64_t(a[i][j])*Q+b[i][j];
    Label best{},key{};
    best.fill(~uint64_t(0));
    Perm q{};
    auto visit=[&](auto&& self,int h,int used)->void{
        if(h==n){best=min(best,key);return;}
        const int pos=h*(h+1)/2;
        for(int i=0;i<n;++i) if(!(used&(1<<i))){
            q[h]=i;
            for(int j=0;j<=h;++j) key[pos+j]=x[i][q[j]];
            if(!lexicographical_compare(best.begin(),best.begin()+pos+h+1,key.begin(),key.begin()+pos+h+1))
                self(self,h+1,used|(1<<i));
        }
    };
    visit(visit,0,0);
    return best;
}

template<class Visitor> void pairs(int n,const vector<Partition>& all,Visitor visit) {
    Perm id{};
    iota(id.begin(),id.end(),0);
    set<int> rep;
    int orbit_sum=0;
    for(auto& a:all){
        int code=a.key(id);
        if(rep.count(code)) continue;
        vector<Perm> aut;
        Perm p=id;
        do{
            int image=a.key(p);
            rep.insert(image);
            if(image==code) aut.push_back(p);
        }while(next_permutation(p.begin(),p.begin()+n));
        set<int> seen;
        for(auto& b:all){
            int tag=b.key(id);
            if(seen.count(tag)) continue;
            int stabilizer=0;
            for(auto& q:aut) {
                int image=b.key(q);
                seen.insert(image);
                stabilizer+=tag==image;
            }
            assert(stabilizer>0 && fact[n]%stabilizer==0);
            int orbit=fact[n]/stabilizer;
            orbit_sum+=orbit;
            if(a.single&b.single) continue;
            visit(a,b,orbit);
        }
    }
    assert(orbit_sum==int(all.size()*all.size()));
}
States compress(int n,const States& raw) {
    map<Label,Pair> reps;
    States compressed;
    for(auto& [z,w]:raw) if(w){
        auto it=reps.emplace(canonical(z),z).first;
        compressed[it->second]+=w;
    }
    cerr<<"size="<<n<<" raw="<<raw.size()<<" states="<<compressed.size()
        <<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    return compressed;
}

States transfer(int n) {
    vector<Partition> all;
    partitions(all,(1<<n)-1,Partition{});
    States raw;
    pairs(n,all,[&](const Partition& a,const Partition& b,int orbit){
        Private base(n,a,b);
        for(auto& c:all){
            if(c.single&(a.single|b.single)) continue;
            Private h=base;
            if(!h.join(c) || !h.live(0)) continue;
            Projection full(h);
            remove_rows(h,full,h.dim,0,I(orbit)*a.weight*b.weight*c.weight,raw);
        }
    });
    return compress(n,raw);
}

using X=array<int,M>;
struct Span {
    X a[M]{};
    int r=0;
    bool append(X y,int dim){
        for(int j=0;j<dim;++j) if(y[j]){
            if(a[j][j]){
                int t=y[j];
                for(int k=j+1;k<dim;++k) if(a[j][k]) y[k]=sub(y[k],mul(t,a[j][k]));
            }else{
                int t=inv[y[j]];
                for(int k=j;k<dim;++k) a[j][k]=mul(t,y[k]);
                ++r;
                return true;
            }
        }
        return false;
    }
};

struct Common {
    X f[1<<M]{},g[1<<M]{};
    int full=0,part=0,n=0;
    void put(const Projection& h,X* sums,int& dim){
        for(int i=0;i<h.size;++i) if(h.rows[i][i]){
            for(int j=0;j<h.size;++j) sums[1<<(n+j)][dim]=h.rows[i][j];
            ++dim;
        }
    }
    I visit(int mask,const Span& A,const Span& B,int delta) const {
        if(count(mask)<=delta) return 0;
        I ans=delta ? 0 : wt(mask);
        if(A.r==full) return ans;
        // Split out the part containing the least remaining vertex.
        int h=mask&(mask-1);
        for(int rest=h;rest;rest=(rest-1)&h){
            int block=mask^rest;
            Span a=A;
            if(!a.append(f[block],full)) continue;
            Span b=B;
            bool independent=b.append(g[block],part);
            assert(independent || delta>0);
            ans+=wt(block)*visit(rest,a,b,delta-!independent);
        }
        return ans;
    }
    I value(const vector<const Pair*>& components){
        for(auto z:components){
            put(z->first,f,full);put(z->second,g,part);
            n+=z->first.size;
        }
        assert(n<=M && part<=full);
        for(int b=1;b<(1<<n);++b) if(b&(b-1)){
            int h=b&(b-1);
            for(int j=0;j<full;++j) f[b][j]=add(f[h][j],f[b^h][j]);
            for(int j=0;j<part;++j) g[b][j]=add(g[h][j],g[b^h][j]);
        }
        return visit((1<<n)-1,Span{},Span{},full-part);
    }
};

I combine(const States* states,const string& shape,vector<const Pair*>& groups){
    if(groups.size()==shape.size()) return Common{}.value(groups);
    int b=shape[groups.size()]-'0';
    I total=0;
    for(const auto& [z,w]:states[b]) if(w){
        groups.push_back(&z);
        total+=w*combine(states,shape,groups);
        groups.pop_back();
    }
    return total;
}
}

#ifndef SIX_AUDIT_CLUSTER_LIBRARY
int main(int argc,char** argv) {
    assert(argc==2 || argc==3);
    int only=argc==3 ? stoi(argv[2]) : 0;
    assert(!only || (only>=2 && only<=7));
    inv[1]=1;
    for(int i=2;i<Q;++i) inv[i]=Q-mul(Q/i,inv[Q%i]);
    fact[0]=1;
    for(int i=1;i<=M;++i) fact[i]=i*fact[i-1];
    States states[K+1];
    for(string shape:{"22222","3222","3322","333","4222","432","433","442",
                      "522","532","54","622","63","72"}) {
        if(only && shape[0]-'0'!=only) continue;
        for(char ch:shape) if(states[ch-'0'].empty())
            states[ch-'0']=transfer(ch-'0');
        vector<const Pair*> groups;
        I z=combine(states,shape,groups);
        ifstream in(string(argv[1])+"/c"+shape);
        long long expected;
        in>>expected;
        assert(in && z==expected);
        cout<<shape<<" "<<expected<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
}
#endif
