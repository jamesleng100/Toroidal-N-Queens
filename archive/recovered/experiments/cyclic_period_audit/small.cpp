// All balanced nine-row bases for the first occurrences with k=8.
// See notes/periods_review.md for the reduction to this search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <limits>
#include <numeric>
#include <vector>
using namespace std;
namespace {
int n=9; int cutoff;
using I=int64_t;
using Row=array<int,9>;
int bits(int b){return __builtin_popcount(b);}
constexpr I fac[] = {1,1,2,6,24,120,720,5040,40320,362880};
struct Graph {
    int a,b;
    Row x{},y{},near{},single{};
    I multiplicity,weight=1,aut;
    Graph(int A,const vector<int>& sets,I group):a(A),b(int(sets.size())),aut(group){
        int k=0;
        Row dx{},dy{};
        for(int j=0;j<b;++j)for(int i=0;i<a;++i)if(sets[j]&(1<<i)){
            x[k]=i;y[k++]=j;
            ++dx[i];++dy[j];
        }
        assert(k==n);
        for(int i=0;i<a;++i)weight*=fac[dx[i]-1];
        for(int j=0;j<b;++j)weight*=fac[dy[j]-1];
        assert(fac[n]%aut==0);
        multiplicity=fac[n]/aut*(a==b?1:2);
        for(int i=0;i<n;++i){
            single[i]=(dx[x[i]]==1||dy[y[i]]==1);
            for(int j=0;j<n;++j)
                if(x[i]==x[j]||y[i]==y[j])near[i]|=1<<j;
            assert(near[i]!=(1<<i));
        }
    }
};
vector<Graph> graphs;
void generate(int a,int b,int left,vector<int>& sets){
    if(b){
        for(int mask=sets.empty()?1:sets.back();mask<1<<a;++mask){
            int remaining=left-bits(mask);
            if(remaining<b-1 || remaining>(b-1)*a)continue;
            sets.push_back(mask);generate(a,b-1,remaining,sets);sets.pop_back();
        }
        return;
    }
    vector<int> freq(1<<a);
    int covered=0,twice=0;
    I perms=1;
    for(int m:sets){twice|=covered&m;covered|=m;perms*=++freq[m];}
    if(covered!=(1<<a)-1)return;
    for(int m:sets)if(bits(m)==1 && !(twice&m))return;
    vector<int> p(a),v(sets.size());
    iota(p.begin(),p.end(),0);
    I stab=0;
    do {
        for(size_t j=0;j<sets.size();++j){
            int t=0;for(int i=0;i<a;++i)if(sets[j]&(1<<i))t|=1<<p[i];
            v[j]=t;
        }
        sort(v.begin(),v.end());
        if(v<sets)return;
        if(v==sets)++stab;
    } while(next_permutation(p.begin(),p.end()));
    graphs.emplace_back(a,sets,perms*stab);
}

I leaves=0;
map<int,__int128_t> totals;
struct Join {
    const Graph &A,&B;
    Row order{},allowed{},perm{};
    int S[9]{},D[9]{};
    I increment;
    int determinant(int prime=0) const {
        // X,Y classes with class zero in each coordinate fixed at zero.
        int M[8][8]{};
        int r=0;
        for(int v=0;v<n;++v)for(int j=0;j<2;++j){
            int w=(j?D:S)[v];if(v==w)continue;
            int a=perm[v],b=perm[w];
            if(A.x[a])M[r][A.x[a]-1]++;
            if(A.x[b])M[r][A.x[b]-1]--;
            int sign=j?-1:1;
            if(A.y[a])M[r][A.a-2+A.y[a]]+=sign;
            if(A.y[b])M[r][A.a-2+A.y[b]]-=sign;
            ++r;
        }
        assert(r==n-1);
        if(prime){
            int rank=0;
            for(int i=0;i<n-1;++i) {
                int k=rank;
                while(k<n-1 && M[k][i]%prime==0)++k;
                if(k==n-1) continue;
                swap(M[k],M[rank]);
                for(int t=rank+1;t<n-1;++t)
                    for(int j=i+1;j<n-1;++j)
                        M[t][j]=(M[t][j]*M[rank][i]-M[t][i]*M[rank][j])%prime;
                ++rank;
            }
            return rank;
        }
        int den=1;
        for(int i=0;i<n-2;++i){
            int k=i;while(k<n-1&&!M[k][i])++k;
            if(k==n-1)return 0;
            if(k!=i) swap(M[k],M[i]);
            int p=M[i][i];
            for(int h=i+1;h<n-1;++h)for(int j=i+1;j<n-1;++j)
                M[h][j]=(M[h][j]*p-M[h][i]*M[i][j])/den;
            den=p;
        }
        return abs(M[n-2][n-2]);
    }
    void recurse(int i,int free){
        if(i==n){
            ++leaves;
            int d=determinant();
            if(d<cutoff)return;
            assert(d<=51);
            while(d%2==0)d/=2;
            while(d%3==0)d/=3;
            if((d==25 && determinant(5)!=7) || (d==49 && determinant(7)!=7))
                d=-d; // elementary abelian, retained as a separate count
            
            if(abs(d)>=cutoff){
             if(!totals[d]) {
              cout << "Example modulo " << d << " ";
              for(int v=0;v<n;++v) cout<<A.x[perm[v]]<<A.y[perm[v]]<<B.x[v]<<B.y[v]<<" ";
              cout<<"\n";
             }
             totals[d]+=increment;if(n==9 && d==25) exit(0);
            }
            return;
        }
        int v=order[i],opts=allowed[v]&free;
        for(int k=0;k<i&&opts;++k)if(B.near[v]&(1<<order[k]))opts&=~A.near[perm[order[k]]];
        while(opts){
            int w=__builtin_ctz(opts);opts&=opts-1;
            perm[v]=w;
            recurse(i+1,free^(1<<w));
        }
    }
    Join(const Graph& a,const Graph& b,I factor):A(a),B(b){
        for(int i=0;i<n;++i){
            S[i]=int(find(B.x.begin(),B.x.end(),B.x[i])-B.x.begin());
            D[i]=int(find(B.y.begin(),B.y.end(),B.y[i])-B.y.begin());
            for(int j=0;j<n;++j)
                if(!B.single[i]||!A.single[j])allowed[i]|=1<<j;
            order[i]=i;
        }
        sort(order.begin(),order.begin()+n,[&](int i,int j){
            return 10*B.single[i]+bits(B.near[i])>10*B.single[j]+bits(B.near[j]);
        });
        increment=A.multiplicity*B.multiplicity*factor*A.weight*B.weight;
        recurse(0,(1<<n)-1);
    }
};
}
int main(){
    vector<int> sets;
    for(n=5;n<=9;n++){cutoff=vector<int>{0,0,0,0,0,5,7,11,17,23}[n];graphs.clear();totals.clear();leaves=0;for(int a=2;2*a<=n+1;a++)generate(a,n+1-a,n,sets);
    cout<<"Axis types "<<graphs.size()<<endl;
    for(int i=0;i<int(graphs.size());++i)for(int j=0;j<=i;++j)
        Join(graphs[i],graphs[j],i==j?1:2);
    cout<<"Compatible labelled bijections "<<leaves<<endl;
    for(auto [d,x]:totals){
        assert(x%fac[n]==0 && x/fac[n]<=numeric_limits<I>::max());
        I labelled=I(x/fac[n]);
        int phi=d==25?20:d==49?42:d-1;
        cout<<"order "<<d<<" labelled "<<labelled;
        if(d>0){
            assert(labelled<=numeric_limits<I>::max()/phi);
            I a=labelled*phi,b=fac[n],g=gcd(a,b);
            cout<<" indicator "<<a/g<<"/"<<b/g;
        }
        cout<<endl;
    }
    cerr<<"CPU seconds "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
}
