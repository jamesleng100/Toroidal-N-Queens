#define main lead14_unused
#include "lead14.cpp"
#undef main
int main(int argc,char**argv) {
    init();
    int n,d;
    long long mult;
    int p=argc>1?atoi(argv[1]):5;
    int hist[8][8]{};
    while(cin>>n>>d>>mult) {
        Diagram g(n);
        for(auto& row:g.block) for(int j=0;j<n;++j) cin>>row[j];
        int target=(3*n+d-2)/2;
        P=p;
        assert(target==2*n-solve(g).dim);
        P=GENERIC;
        int gap=2*n-solve(g).dim-target;
        ++hist[d][gap];
        if(gap>=2){
            cout<<n<<" "<<d<<" "<<mult;
            for(const auto& row:g.block) for(int j=0;j<n;++j) cout<<" "<<row[j];
            cout<<endl;
        }
    }
    for(int i=0;i<8;++i) for(int j=0;j<8;++j) if(hist[i][j])
        cerr<<"d="<<i<<" gap="<<j<<" count="<<hist[i][j]<<endl;
}
