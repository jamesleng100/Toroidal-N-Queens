// Input: complete list of covered closures from six_gen.cpp in characteristic 5.
// Output: the degree-seven connected terms with two invariant factors of order 5.
// This program itself works in characteristic 524287 to compute rational ranks.
#define TQ_EVAL_LIBRARY
#include "sub10_eval.cpp"

namespace {
struct Sum {
    Linear f;
    vector<pair<int,int>> blocks;
    Wide count=0;
    void visit(size_t pos, int mask, const Space& chosen, Wide w) {
        if(pos==blocks.size()){count+=w;return;}
        auto [c,B]=blocks[pos];
        if(!mask) mask=B;
        visit(pos+1,0,chosen,w*sign_weight(bits(mask)));
        if(bits(chosen.piv)==f.dim) return;
        int free=mask&(mask-1);
        for(int rest=free;rest;rest=(rest-1)&free){
            int part=mask^rest;
            Space h=chosen;
            if(h.add(f.sum(c,part),f.dim))
                visit(pos,rest,h,w*sign_weight(bits(part)));
        }
    }
    explicit Sum(const Diagram& g):f(g,true) {
        assert(g.edges()-f.dim==g.n+7);
        for(int c=0;c<4;++c) EACH(i,g.reps(c))
            if(bits(g.b[c][i])>=2) blocks.push_back({c,g.b[c][i]});
        visit(0,0,Space{},1);
        assert((g.n==9?count:-count)>0);
    }
};
}
int main(){
    static_assert(P==524287);
    init();
    int n,d,weight,rows=0;
    int counts[3]={0,0,0};
    Wide sum=0;
    while(cin>>n>>d>>weight){
        assert(n==9 || n==10);
        assert(!rows || n==rows);
        rows=n;
        Diagram g(n);
        for(auto& a:g.b) for(int i=0;i<n;++i) cin>>a[i];
        assert(cin && weight*Canonical(g).aut==8*fact[n]);
        if(d!=12-n) continue;
        int r=2*n-Linear(g).dim;
        assert(r>=n+5 && r<=n+7);
        ++counts[r-n-5];
        if(r==n+7) {
            assert(g.simple());
            sum+=weight*Sum(g).count;
        }
    }
    assert(rows && counts[0]);
    cout<<rows<<','<<counts[0]<<','<<counts[1]<<','<<counts[2]<<','<<decimal(sum)<<'\n';
}
