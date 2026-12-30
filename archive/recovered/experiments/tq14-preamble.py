from pathlib import Path
src=Path('experiments/lead12.cpp').read_text()
def cut(start,end):
 return src[src.index(start):src.index(end)]
s='''// Leading connected coefficients via rooted uncolored graphs.
// See notes/lead14.md. g++ -std=c++17 -O2 experiments/lead14.cpp -o /tmp/tq14
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <map>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace std;
namespace {
constexpr int N=14, GENERIC=100000007, NF=7;
constexpr int fields[NF]={0,5,7,11,13,17,19};
int P=GENERIC;
constexpr int64_t fact[]={1,1,2,6,24,120,720,5040,40320,362880,3628800,
                            39916800,479001600,6227020800LL,87178291200LL};
'''
s+=cut('using Wide=','// A closed system splits')
s=s.replace('int inverse[PMAX];','').replace('int t=inverse[r[p]];', 'int t=inverse(r[p]);')
s=s.replace('struct Diagram {','''int inverse(int x) {
    static array<pair<int,int>,32768> cache{};
    static int old=0;
    if(old!=P) {cache.fill({0,0}); old=P;}
    assert(0<x && x<P);
    auto& slot=cache[(unsigned(x)*2654435761u)>>17];
    if(slot.first==x) return slot.second;
    int64_t a=x;
    int t=1;
    for(int e=P-2;e;e>>=1) {
        if(e&1) t=residue(a*t);
        a=residue(a*a);
    }
    assert(residue(int64_t(x)*t)==1);
    slot={x,t};
    return t;
}

struct Diagram {''')
s=s.replace('int residue(int64_t x) { x%=P; return int(x>=0?x:x+P); }', '''int residue(int64_t x) {
    if(P==GENERIC) {x%=GENERIC; return int(x>=0?x:x+GENERIC);}
    x%=P; return int(x>=0?x:x+P);
}''')
Path('experiments/lead14.cpp').write_text(s)
