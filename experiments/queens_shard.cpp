// Search a disjoint branch with f(0)=0, f(1)=first, f(2)=second.
#define QUEENS_BOARD_ONLY
#include "queens.cpp"

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const unsigned n = std::atoi(argv[1]), a = std::atoi(argv[2]), b = std::atoi(argv[3]);
    if (n < 5 || n > 31 || std::gcd(n, 6u) != 1 || a >= n || b >= n) return 2;
    Board board(n);
    Mask R = board.all, C = board.all, S = board.all, D = board.all;
    unsigned row = 0;
    for (unsigned y: {0u,a,b}) {
        R &= ~Board::bit(row);
        C &= ~Board::bit(y);
        S &= ~Board::bit((y+row)%n);
        D &= ~Board::bit((y+n-row)%n);
        ++row;
    }
    if (__builtin_popcount(C) != int(n-3) || __builtin_popcount(S) != int(n-3)
         || __builtin_popcount(D) != int(n-3)) return 2;
    auto count = board.search(R,C,S,D);
    std::printf("%llu,%llu\n", (unsigned long long)count,(unsigned long long)board.nodes);
}
