// Independent enumeration for notes/referee_index.md.
// Rooted color-ordered discovery of simple cubic stress pieces.
// Output columns are m, exceptional prime (0 for Q), labelled total.
// An exceptional row includes the generic count. Missing primes are generic.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>

namespace {
constexpr int maxn = 12;
// Rows indexed by missing color X,Y,S,D. Columns give equilibrium currents.
constexpr int relation[4][4] = {
    {0,-2,1,-1}, {-2,0,1,1}, {-1,1,0,1}, {-1,-1,1,0}
};
using integer = std::int64_t;

struct Search {
    int m;
    int nbr[maxn][4], degree[maxn]{}, parent_color[maxn]{}, missing[maxn]{};
    integer scale[maxn]{};
    std::map<integer,integer> totals;
    explicit Search(int size) : m(size) {
        for (auto &row : nbr) std::fill(row,row+4,-1);
    }

    // Edge columns in a basis of the binary cycle space. A cut of one or
    // two edges is equivalent to a zero column or two equal columns.
    bool strong() const {
        unsigned mask[maxn]{}, assigned[3*maxn/2]{};
        int count=0;
        for (int v=1;v<m;++v)
            for (int c=0;c<4;++c) {
                int u=nbr[v][c];
                if (u<0 || u>v || c==parent_color[v]) continue;
                unsigned bit=1u<<count;
                assigned[count++]=bit;
                mask[u]^=bit;
                mask[v]^=bit;
            }
        assert(count==m/2+1);
        for (int v=m-1;v>=1;--v) {
            if (!mask[v]) return false;
            for (int i=0;i<count;++i) if (mask[v]==assigned[i]) return false;
            assigned[count++]=mask[v];
            mask[nbr[v][parent_color[v]]]^=mask[v];
        }
        assert(mask[0]==0);
        return true;
    }

    void process(int v, int known, integer discrepancy) {
        if (v==m) {
            if (strong()) {
                auto &count=totals[discrepancy];
                assert(count<std::numeric_limits<integer>::max());
                ++count;
            }
            return;
        }
        if (v==known) return;
        for (int omit=0;omit<(v ? 4 : 1);++omit) {
            if (nbr[v][omit]!=-1) continue;
            missing[v]=omit;
            integer disc=discrepancy;
            if (!v) scale[v]=integer{1}<<m;
            else {
                int c=parent_color[v], u=nbr[v][c];
                assert(u>=0 && u<v);
                integer a=-scale[u]*relation[missing[u]][c];
                assert(a%relation[omit][c]==0);
                scale[v]=a/relation[omit][c];
                for (int j=0;j<4;++j) {
                    int w=nbr[v][j];
                    if (w<0 || j==c) continue;
                    assert(w<v);
                    integer difference=scale[v]*relation[omit][j]+
                                       scale[w]*relation[missing[w]][j];
                    if (difference) {
                        while (difference%2==0) difference/=2;
                        while (difference%3==0) difference/=3;
                        disc=std::gcd(disc,difference);
                    }
                }
            }
            if (disc!=1) fill(v,known,0,disc);
        }
    }

    void fill(int v, int known, int color, integer disc) {
        while (color<4 && (color==missing[v] || nbr[v][color]>=0)) ++color;
        if (color==4) {
            assert(degree[v]==3);
            process(v+1,known,disc);
            return;
        }
        for (int w=v+1;w<=known && w<m;++w) {
            if (degree[w]>=3 || nbr[w][color]>=0) continue;
            if (std::find(nbr[v],nbr[v]+4,w)!=nbr[v]+4) continue;
            if (w==known) parent_color[w]=color;
            nbr[v][color]=w;
            nbr[w][color]=v;
            ++degree[v];
            ++degree[w];
            fill(v,known+(w==known),color+1,disc);
            --degree[v];
            --degree[w];
            nbr[v][color]=nbr[w][color]=-1;
        }
    }

    void report() {
        process(0,1,0);
        integer multiplier=4; // restore all possible omitted root colors
        for (int v=2;v<m;++v) multiplier*=v;
        std::map<integer,integer> excess;
        integer budget=std::numeric_limits<integer>::max()/multiplier;
        for (auto [d,count]:totals) {
            assert(count<=budget);
            budget-=count;
            integer r=d;
            if (!r) continue;
            for (integer p=5;p*p<=r;++p) if (r%p==0) {
                excess[p]+=count;
                while (r%p==0) r/=p;
            }
            if (r>1) excess[r]+=count;
        }
        std::cout<<m<<",0,"<<multiplier*totals[0]<<'\n';
        for (auto [p,extra]:excess)
            std::cout<<m<<','<<p<<','<<multiplier*(totals[0]+extra)<<'\n';
        std::cout.flush();
    }
};
}

int main(int argc, char** argv) {
    for (int i=0;i<4;++i) {
        const auto &a=relation[i];
        assert(a[0]+a[2]+a[3]==0 && a[1]+a[2]-a[3]==0);
        for (int j=0;j<4;++j) assert((a[j]==0)==(j==i) && std::abs(a[j])<=2);
    }
    int limit=argc==2 ? std::atoi(argv[1]) : 10;
    if (limit<4 || limit>maxn || limit%2) return 2;
    for (int n=4;n<=limit;n+=2) Search(n).report();
}
