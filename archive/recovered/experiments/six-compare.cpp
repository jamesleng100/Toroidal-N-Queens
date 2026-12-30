#define SUB10_LIBRARY
#include "sub10.cpp"
int main(int argc, char**argv) {
 init();
 for(int i=1;i<argc;++i) {
  set<Code> all;int n,d,c,hit[6]{};ifstream in(argv[i]);
  while(in>>n>>d>>c) {
    Diagram g(n);
    for(auto& col:g.b)for(int j=0;j<n;++j)in>>col[j];
    Linear f(g,true);
    bool live=true;
    for(int j=0;j<n;++j) if(f.a[2][j]==Form{} && f.a[3][j]==Form{})live=false;
    if(!live)continue;
    Canonical k(g); assert(c*k.aut==8*fact[n]);
    ++hit[d]; all.insert(k.key);
  }
  for(int j:hit) cerr<<" "<<j;cerr<<"\n";
  if(i==1)for(auto const& k:all){ for(auto z:k)cout<<z<<' ';cout<<'\n'; }
 }
}
