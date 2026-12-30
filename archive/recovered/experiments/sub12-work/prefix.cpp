#include "prefix.hpp"
int main(){
    init();
    for(int n=11;n<=12;++n) {
        int d=2+n%2;
        for(int q=0;q<=d;++q) Catalog{}.generate(n,d,true,q);
    }
}
