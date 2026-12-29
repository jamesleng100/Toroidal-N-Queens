// Exact labelled toroidal N-queens count, for orders up to 31.
// Usage: g++ -O3 -march=native -std=c++17 queens.cpp -o /tmp/queens
//        /tmp/queens 5 7 11 13 17 19 23 25
// Output: n, T(n), search nodes. No precomputed counts.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
using Mask = std::uint32_t;
using Count = std::uint64_t;

struct Board {
    unsigned n;
    Mask all;
    Count nodes = 0;

    explicit Board(unsigned order) : n(order), all((1u << order) - 1) {}
    static unsigned first(Mask x) { return __builtin_ctz(x); }
    static Mask bit(unsigned i) { return 1u << i; }
    Mask rot(Mask x, unsigned k) const {
        return ((x << k) & all) | (x >> (n-k));
    }

    // R,C,S,D are unused rows, columns, y+x and y-x labels.
    Count search(Mask R, Mask C, Mask S, Mask D) {
        ++nodes;
        if (!R) return 1;
        unsigned min_count = n+1, row = 0;
        Mask best = 0;
        Mask missingC = C, missingS = S, missingD = D;
        for (Mask rows = R; rows; rows &= rows-1) {
            unsigned i = first(rows);
            Mask eligible = C & rot(S,n-i) & rot(D,i);
            if (!eligible) return 0;
            missingC &= ~eligible;
            missingS &= ~rot(eligible,i);
            missingD &= ~rot(eligible,n-i);
            unsigned k = __builtin_popcount(eligible);
            if (k < min_count) {
                min_count = k;
                row = i;
                best = eligible;
            }
        }
        if (missingC | missingS | missingD) return 0;
        if (!(R & (R-1))) return 1;
        Count total = 0;
        R ^= bit(row);
        for (; best; best &= best-1) {
            Mask y = best & -best;
            total += search(R, C^y, S^rot(y,row), D^rot(y,n-row));
        }
        return total;
    }

    Count run() {
        if (n==1) return 1;
        if (std::gcd(n,6u)!=1) return 0;
        // Translate y(0) to zero. The free reflection y -> -y then
        // pairs choices for y(1), which cannot be 0 or +/-1.
        Count total = 0;
        for (unsigned j = 2; j <= n/2; ++j) {
            total += search(all^3, all^1^bit(j), all^1^bit(j+1), all^1^bit(j-1));
        }
        return 2*n*total;
    }
};

#ifndef QUEENS_BOARD_ONLY
int main(int argc, char **argv) {
    std::puts("n,T,nodes");
    for (int i = 1; i < argc; ++i) {
        int n = std::atoi(argv[i]);
        if (n < 1 || n > 31) return 2;
        Board board(n);
        auto count = board.run();
        std::printf("%d,%llu,%llu\n", n, (unsigned long long)count,
                    (unsigned long long)board.nodes);
        std::fflush(stdout);
    }
}
#endif

