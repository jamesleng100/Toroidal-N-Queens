// Quasipolynomial coefficients of the probability H_k that k labelled
// independent uniform toroidal cells are pairwise nonattacking.
// Use for (n,6)=1. See notes/arithmetic.md for justification.
// Compile with g++ -O3 -std=c++17 -Wall -Wextra -ftrapv.
// The program uses signed 128 bit integers for the weighted sum.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using i64 = std::int64_t;
using i128 = __int128_t;
using Mask = std::uint32_t;
constexpr int MAX = 8;
using Labels = std::array<int, MAX>;

std::string decimal(i128 value) {
    if (value < 0) return "-" + decimal(-value);
    if (value < 10) return std::string(1, char('0'+int(value)));
    return decimal(value/10) + char('0'+int(value%10));
}
struct Partition {
    Labels p; // p[i] = least index in i's part
    Mask pairs = 0;
    int weight = 1;
    int rank = 0;
    static Mask encode(const Labels &a, int k) {
        Mask m = 0;
        for (int i = 1; i < k; ++i)
            for (int j = 0; j < i; ++j)
                if (a[i] == a[j]) m |= 1U << (i*(i-1)/2+j);
        return m;
    }
    Partition(Labels labels, int k) : p(labels), pairs(encode(p,k)) {
        Labels size{};
        for (int i = 0; i < k; ++i) {
            if (p[i] != i) {
                weight *= -size[p[i]];
                ++rank;
            }
            ++size[p[i]];
        }
    }
};

struct PartitionList {
    int k;
    std::vector<Partition> all;
    std::vector<Labels> moves;
    void generate(Labels a, int i) {
        if (i == k) {all.emplace_back(a,k); return;}
        for (int j = 0; j < i; ++j) if (a[j] == j) {
            a[i] = j;
            generate(a,i+1);
        }
        a[i] = i;
        generate(a,i+1);
    }
    explicit PartitionList(int order) : k(order) {
        generate(Labels{},0);
        int b = int(all.size());
        std::unordered_map<Mask, int> index;
        for (int i = 0; i < b; ++i) index[all[i].pairs] = i;
        assert(int(index.size()) == b);
        moves.resize(b);
        for (int i = 0; i < b; ++i)
            for (int l = 0; l+1 < k; ++l) {
                auto a = all[i].p;
                std::swap(a[l],a[l+1]);
                moves[i][l] = index.at(Partition::encode(a,k));
            }
    }

