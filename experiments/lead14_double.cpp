// Check the two-rank increases in the characteristic-five subleading
// searches of six_gen.cpp. See notes/lead14.md for the filtration.
#define main lead14_command
#include "lead14.cpp"
#undef main

int main() {
    init();
    int n,excess;
    int64_t count;
    int hist[2][2][3]{};
    Wide sums[2]{};
    while(cin>>n>>excess>>count) {
        assert((n==9 || n==10) && excess%2==n%2 && excess>=0 && excess<=3);
        int r=(3*n+excess-2)/2;
        Diagram g(n);
        for(auto& b:g.block) for(int i=0;i<n;++i) {
            if(!(cin>>b[i])) return 2;
            assert(b[i]>0 && b[i]<(1<<n) && (b[i]>>i&1));
        }
        P=5;
        assert(2*n-solve(g).dim==r);
        int delta=lift(g)+target(n)-r;
        assert(delta>=0 && delta<=2);
        ++hist[n-9][excess/2][delta];
        if(delta<2) continue;
        // These closures have exactly r+2 comparisons. No strict
        // refinement can still attain rational rank r+2.
        assert(excess/2==1);
        Canonical key(g);
        assert(8*fact[n]==count*key.aut);
        auto f=solve(g);
        Forms stress(n,true);
        int e=0;
        Wide weight=count;
        for(int c=0;c<4;++c) {
            for(int i=0;i<n;++i) for(int j=0;j<i;++j)
                assert((f.a[c][i]==f.a[c][j])==(g.block[c][i]==g.block[c][j]));
            for(int i:g.reps(c)) {
                int mask=g.block[c][i];
                int k=bits(mask)-1;
                weight=times_checked(weight,(k%2?-1:1)*fact[k]);
                e+=k;
                stress.impose(stress.sum(c,mask));
            }
        }
        assert(e==r+2 && stress.dim==2 && covers(stress));
        sums[n-9]=plus_checked(sums[n-9],weight);
    }
    if(!cin.eof()) return 2;
    for(int i=0;i<2;++i) {
        for(int j=0;j<2;++j)
            cout<<"m="<<i+9<<" r="<<i+13+j<<" counts "
                <<hist[i][j][0]<<" "<<hist[i][j][1]<<" "<<hist[i][j][2]<<'\n';
        cout<<"m="<<i+9<<" [u^7 g5^2] "<<decimal(sums[i])<<'\n';
    }
    return 0;
}
