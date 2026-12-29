// Independent integer-rank, closure and orbit checks of a sorted bank.
// sub12-audit rows excess file
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
using namespace std;

namespace {
constexpr int N=12;
using Mask=uint16_t;
using Pattern=array<Mask,N>;
using Color=array<int,4>;
using Row=array<int64_t,2*N>;
int n,d;
int first(int s) {assert(s);return __builtin_ctz(s);}
int size_of(int s) {return __builtin_popcount(s);}

struct Graph {
    int block[4][N]{};
    int twins[N]{};
    int e=0;
    Graph(const Pattern& key) {
        for(int c=0;c<4;++c) {
            int roots[N]{};
            for(int i=0;i<n;++i) {
                int prev=key[i]>>(4*c)&15;
                int root=prev?N-prev:i;
                assert(root>=0 && root<=i && (!prev || (root<i && roots[root]==root)));
                roots[i]=root;
                block[c][root]|=1<<i;
                e+=bool(prev);
            }
            for(int i=0;i<n;++i) block[c][i]=block[c][roots[i]];
        }
        for(int i=n;i<N;++i) assert(!key[i]);
        for(int i=0;i<n;++i)
            twins[i]=block[0][i]&block[1][i]&block[2][i]&block[3][i];
    }
    // Count color-preserving isomorphisms to the q-recolored graph
    // directly, without finding a canonical representative.
    int64_t extensions(int left,const Pattern& choices,const Color& q) const {
        if(!left) return 1;
        int i=first(left),fewest=size_of(choices[i]);
        for(int j=left;j;j&=j-1) {
            int v=first(j),k=size_of(choices[v]);
            if(k<fewest) {i=v;fewest=k;}
        }
        int remain=left^(1<<i);
        int64_t count=0;
        for(int t=choices[i];t;) {
            int u=first(t),equivalent=twins[u]&t;
            t^=equivalent;
            auto next=choices;
            bool ok=true;
            for(int z=remain;z;z&=z-1) {
                int v=first(z),m=next[v]&~(1<<u);
                for(int c=0;c<4;++c) {
                    int B=block[q[c]][u];
                    m&=(block[c][i]>>v&1)?B:~B;
                }
                if(!m) {ok=false;break;}
                next[v]=m;
            }
            if(ok) count+=size_of(equivalent)*extensions(remain,next,q);
        }
        return count;
    }
    int64_t automorphisms() const {
        Color q{0,1,2,3};
        int64_t total=0;
        do {
            if(q[0]/2!=q[1]/2) continue;
            Pattern init{};
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
                bool ok=true;
                for(int c=0;c<4;++c)
                    if(size_of(block[c][i])!=size_of(block[q[c]][j])) ok=false;
                if(ok) init[i]|=1<<j;
            }
            total+=extensions((1<<n)-1,init,q);
        } while(next_permutation(q.begin(),q.end()));
        return total;
    }
    // Bareiss elimination of a different forest basis in each block.
    // The rank determines the excess. Scale a null basis by the final
    // pivot determinant to compare all labels over the integers.
    int check_space() const {
        Row a[4*N]{};
        int h=0;
        const int x[4]={1,0,1,1},y[4]={0,1,1,-1};
        for(int c=3;c>=0;--c) for(int i=0;i<n;++i) {
            int earlier=block[c][i]&((1<<i)-1);
            if(!earlier) continue;
            int j=31-__builtin_clz(earlier);
            a[h][2*i]=x[c];a[h][2*j]=-x[c];
            a[h][2*i+1]=y[c];a[h][2*j+1]=-y[c];
            ++h;
        }
        assert(e==h);
        int piv[2*N]{},free[2*N]{},rank=0,dim=0;
        int64_t det=1;
        for(int c=0;c<2*n;++c) {
            int p=rank;
            while(p<h && !a[p][c]) ++p;
            if(p==h) {free[dim++]=c;continue;}
            swap(a[rank],a[p]);
            int64_t current=a[rank][c];
            for(int j=rank+1;j<h;++j) {
                int64_t t=a[j][c];
                if(!t && current==det) continue;
                for(int k=c+1;k<2*n;++k) {
                    int64_t z=current*a[j][k]-t*a[rank][k];
                    assert(z%det==0);
                    a[j][k]=z/det;
                    assert(abs(a[j][k])<=(1LL<<(rank+1)));
                }
            }
            piv[rank++]=c;
            det=current;
        }
        assert(2*rank-3*n+2==d && dim==2*n-rank);
        Row coord[2*N]{};
        for(int j=0;j<dim;++j) coord[free[j]][j]=det;
        for(int i=rank-1;i>=0;--i) for(int j=0;j<dim;++j) {
            int c=piv[i];
            int64_t z=0;
            for(int k=c+1;k<2*n;++k) z-=a[i][k]*coord[k][j];
            assert(z%a[i][c]==0);
            coord[c][j]=z/a[i][c];
            assert(abs(coord[c][j])<=(1LL<<rank));
        }
        for(int c=0;c<4;++c) for(int i=0;i<n;++i) for(int j=0;j<i;++j) {
            bool equal=true;
            for(int k=0;k<dim;++k) {
                int64_t dx=coord[2*i][k]-coord[2*j][k];
                int64_t dy=coord[2*i+1][k]-coord[2*j+1][k];
                if(x[c]*dx+y[c]*dy) {equal=false;break;}
            }
            assert(equal==bool(block[c][i]>>j&1));
        }
        return e-rank;
    }
};
} // namespace

int main(int argc,char** argv) {
    if(argc!=4) return 2;
    n=atoi(argv[1]);d=atoi(argv[2]);
    if(n<2 || n>N || d<0 || d>3 || d%2!=n%2) return 2;
    ifstream src(argv[3],ios::binary);
    auto read=[&](auto& x){src.read(reinterpret_cast<char*>(&x),sizeof(x));};
    int64_t status=0,order=8;
    for(int i=2;i<=n;++i) order*=i;
    uint64_t records=0,labels=0;
    read(status);read(records);
    assert(src && (status==-1 || status==-2));
    Pattern prev{};
    for(uint64_t k=0;k<records;++k) {
        Pattern key;
        uint32_t count;
        read(key);read(count);
        assert(src && key>prev);
        prev=key;
        Graph graph(key);
        assert(graph.check_space()>=1);
        assert(graph.automorphisms()*count==order);
        labels+=count;
    }
    assert(src.peek()==EOF);
    cout<<"n="<<n<<" d="<<d<<" records="<<records<<" labels="<<labels
        <<" cpu="<<double(clock())/CLOCKS_PER_SEC<<"s\n";
}
