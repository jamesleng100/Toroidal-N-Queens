// Generate one quartic-count class of ordinary closed circuits.
// sub12-atoms n excess quartics output
#include "sub12_common.hpp"
int main(int argc,char** argv) {
    if(argc!=5) return 2;
    init();
    int n=atoi(argv[1]),d=atoi(argv[2]),q=atoi(argv[3]);
    if(n<6 || n>N || d<0 || d>3 || d%2!=n%2 || q<0 || q>d) return 2;
    goal=n;budget=d;
    Catalog cat;
    cat.generate(n,d,true,q,argv[4]);
}
