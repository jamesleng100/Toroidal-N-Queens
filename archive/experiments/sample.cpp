// Sequential importance sampling with an exhaustive suffix, for toroidal
// queens only.  Read the notes in sample.py before interpreting estimates.
// Compile: g++ -O3 -march=native -std=c++17 sample.cpp -o /tmp/tqsample
// Execute through sample.py to aggregate integer moments and check seeds.
// No asymptotic formula is used in choosing branches or in returning weights.
#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <stdexcept>

using Bits = std::uint64_t;
using Wide = __uint128_t;
using Count = std::uint64_t;

inline unsigned low_index(Bits x) { return __builtin_ctzll(x); }
inline unsigned size(Bits x) { return __builtin_popcountll(x); }
inline Bits bit(unsigned x) { return Bits(1)<<x; }
inline bool multiple(Bits x) { return x&(x-1); }

struct State { Bits R,C,S,D; };   // unused rows, columns, sums and y-x

struct Search {
    unsigned n;
    Bits all;
    Count visited = 0;
    std::mt19937_64 engine;
    explicit Search(unsigned order, Count seed):
        n(order), all(bit(n)-1), engine(seed) {}

    inline Bits rotate(Bits x,unsigned i) const {
        return ((x<<i)&all)|(x>>(n-i));
    }

    inline State place(State p,unsigned x,Bits y) const {
        return {p.R^bit(x),p.C^y,p.S^rotate(y,x),p.D^rotate(y,n-x)};
    }

    // Multiple singleton deductions can be performed together.  Return
    // -1 on contradiction, 0 when no more choices are needed, and 1 to
    // branch on a minimum-degree row.
    int reduce(State& p,unsigned& row,Bits& best) {
        Bits legal[64];
        while (p.R) {
            ++visited;
            unsigned m = 64;
            Bits C=0,S=0,D=0,C2=0,S2=0,D2=0;
            for (Bits rows=p.R;rows;rows&=rows-1) {
                unsigned x=low_index(rows);
                Bits E=p.C & rotate(p.S,n-x) & rotate(p.D,x);
                if (!E) return -1;
                legal[x]=E;
                Bits s=rotate(E,x), d=rotate(E,n-x);
                C2|=C&E; C|=E;
                S2|=S&s; S|=s;
                D2|=D&d; D|=d;
                unsigned a=size(E);
                if (a<m) { m=a; row=x; best=E; }
            }
            if (C!=p.C || S!=p.S || D!=p.D) return -1;
            if (m>1 && C2==C && S2==S && D2==D) return 1;
            Bits c1=C^C2, s1=S^S2, d1=D^D2;
            for (Bits rows=p.R;rows;rows&=rows-1) {
                unsigned x=low_index(rows);
                Bits E=legal[x];
                Bits y = !multiple(E) ? E :
                    E & (c1 | rotate(s1,n-x) | rotate(d1,x));
                if (!y) continue;
                if (multiple(y) || !(y&p.C) || !(rotate(y,x)&p.S)
                    || !(rotate(y,n-x)&p.D)) return -1;
                p=place(p,x,y);
            }
        }
        return 0;
    }

    Count exact(State p) {
        unsigned x=0;
        Bits best=0;
        int status=reduce(p,x,best);
        if (status<1) return status==0;
        Count total=0;
        for (;best;best&=best-1) {
            Count value=exact(place(p,x,best&-best));
            if (UINT64_MAX-total<value) throw std::overflow_error("suffix");
            total+=value;
        }
        return total;
    }

    unsigned uniform(unsigned modulus) {
        // Reject a prefix of length 2^64 mod modulus. The retained
        // interval contains exactly equally many values of each residue.
        Bits threshold=(Bits(0)-modulus)%modulus, v;
        do { v=engine(); } while(v<threshold);
        return v%modulus;
    }

    void trial(unsigned cut) {
        // Vertical translation fixes the queen on row zero for a factor n.
        State p{all^1,all^1,all^1,all^1};
        Wide weight=n;
        Count value=0;
        for (;;) {
            if (size(p.R)<=cut) {
                value=exact(p);
                break;
            }
            unsigned row=0;
            Bits best=0;
            int status=reduce(p,row,best);
            if (status<1) {
                value=status==0;
                break;
            }
            if (size(p.R)<=cut) {
                value=exact(p);
                break;
            }
            Bits m=size(best);
            if (weight>~Wide(0)/m) throw std::overflow_error("prefix");
            weight*=m;
            unsigned r=uniform(m);
            for (;r>0;--r) best&=best-1;
            p=place(p,row,best&-best);
        }
        // Print only nonzero outcomes. sample.py includes all zero trials.
        if (value) std::printf("%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",
            Count(weight>>64),Count(weight),value);
    }
};

int main(int argc,char** argv) {
    if (argc!=5) return 2;
    int n=std::atoi(argv[1]),cut=std::atoi(argv[2]);
    if (n<1 || n>=64 || std::gcd(n,6)!=1 || cut<0 || cut>=n) return 2;
    Count trials=std::strtoull(argv[3],nullptr,10);
    Count seed=std::strtoull(argv[4],nullptr,10);
    Search solver(n,seed);
    for (Count i=0;i<trials;++i) solver.trial(cut);
    std::printf("END,%" PRIu64 ",%" PRIu64 "\n",trials,solver.visited);
}
