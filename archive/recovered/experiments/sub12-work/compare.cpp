#include "sub12_common.hpp"
int main() {
    init();
    for(int n=8;n<=10;++n) {
        Bank db[4];
        for(int d=n%2;d<4;d+=2) assert(db[d].read("c-"+to_string(n)+"-"+to_string(d),true)==-1);
        int u=0,d=0,k=0,t=0;
        ifstream input("/tmp/sub10-"+to_string(n)+".txt");
        while(input>>u>>d>>k) {
            assert(n==u);++t;
            Diagram g(n);
            for(int c=0;c<4;++c) for(int v=0;v<n;++v) input>>g.b[c][v];
            Canonical c(g);
            assert(input && db[d].data.at(encode(c))==unsigned(k) && c.aut*k==8*fact[n]);
            db[d].data.erase(encode(c));
        }
        cerr<<n<<" "<<t<<" exact matches.\n";
        for(auto& b:db) assert(!b.size());
    }
}
