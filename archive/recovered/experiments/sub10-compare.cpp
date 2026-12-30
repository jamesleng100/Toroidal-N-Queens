#define SUB10_LIBRARY
#include "sub10.cpp"
int main(int argc,char**argv) {
    assert(argc==3);
    init();
    ifstream a(argv[1]),b(argv[2]);
    auto read=[&](ifstream& f) {
        int n,d,k;
        if(!(f>>n>>d>>k)) return make_tuple(0,0,0,Code{});
        Diagram g(n);
        for(int c=0;c<4;++c) for(int i=0;i<n;++i) f>>g.b[c][i];
        assert(f && d==excess(n,2*n-Linear(g).dim));
        Canonical w(g);
        assert(8*fact[n]==k*w.aut);
        return make_tuple(n,d,k,w.key);
    };
    int count=0;
    for(;;) {
        auto t=read(a);
        auto u=read(b);
        assert(t==u);
        if(!get<0>(t)) break;
        ++count;
    }
    cerr<<count<<" closure orbits matched.\n";
}
