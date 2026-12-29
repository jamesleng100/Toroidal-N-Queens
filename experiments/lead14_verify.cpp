// Recheck the exceptional eleven-row cases with the older full search.
// g++ -std=c++17 -O2 -Wall -Wextra experiments/lead14_verify.cpp -o /tmp/tq14-verify
// The included program's original entry point is unused.
#define LEAD_SMALL
#define main unused_lead12_entry
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#include "lead12.cpp"
#pragma GCC diagnostic pop
#undef main

namespace {
constexpr int LIFT_PRIME=6700417;
// Ordinary Gaussian elimination on primal comparison rows, independent
// of the parametric substitution used for closure in either search.
int rational_rank(const Diagram& g) {
    using Vector=array<int,2*N>;
    Vector rows[2*N]{};
    int rank=0;
    for(int c=0;c<4;++c) for(int v=0;v<g.n;++v) {
        int u=least(g.block[c][v]);
        if(u==v) continue;
        Vector r{};
        for(int k=0;k<2;++k) {
            r[2*u+k]=directions[c][k];
            r[2*v+k]=-directions[c][k];
        }
        for(int i=0;i<2*g.n;++i) if(r[i]) {
            if(!rows[i][i]) {
                rows[i]=r;
                ++rank;
                break;
            }
            int64_t a=r[i], b=rows[i][i];
            for(int j=i;j<2*g.n;++j)
                r[j]=int((r[j]*b-rows[i][j]*a)%LIFT_PRIME);
        }
    }
    return rank;
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    P=atoi(argv[1]);
    if(P!=5 && P!=7) return 2;
    for(int j=2;j*j<=LIFT_PRIME;++j) assert(LIFT_PRIME%j);
    inverse[1]=1;
    for(int j=2;j<P;++j) inverse[j]=residue(-int64_t(P/j)*inverse[P%j]);
    Colors q={0,1,2,3};
    do {
        if((q[0]^q[1])==1) group.push_back(q);
    } while(next_permutation(q.begin(),q.end()));
    assert(group.size()==8);
    cout<<"m,pattern,coefficient\n";
    for(int n=2;n<=11;++n) {
        generate(n);
        int up=0;
        for(const auto& entry:flat[n]) {
            int difference=rational_rank(entry.second.g)-target(n);
            assert(difference==0 || difference==1);
            up+=difference;
        }
        cerr<<"checked n="<<n<<" all="<<flat[n].size()<<" up-by-one="<<up<<endl;
    }
}
