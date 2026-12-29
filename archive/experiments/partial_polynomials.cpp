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

    // Adjacent transpositions of the labels and exchange of x and y
    // act on ordered pairs of partitions. The latter preserves
    // the equality relations of both x+y and x-y.
    template<class F> void orbits(F callback) const {
        int b = int(all.size());
        std::vector<bool> seen(b*b,false);
        std::vector<int> queue;
        for (int i = 0; i < b; ++i) for (int j = i; j < b; ++j) {
            if (seen[i*b+j] || (all[i].pairs & all[j].pairs)) continue;
            queue.clear();
            auto visit = [&](int v) {
                if (!seen[v]) {queue.push_back(v); seen[v] = true;}
            };
            visit(i*b+j);
            for (std::size_t step = 0; step < queue.size(); ++step) {
                int u = queue[step]/b, v = queue[step]%b;
                visit(v*b+u);
                for (int l = 0; l+1 < k; ++l)
                    visit(moves[u][l]*b + moves[v][l]);
            }
            callback(all[i], all[j], i64(queue.size()));
        }
    }
};

#ifdef PROFILE_PARTITIONS
int main() {
    for (int k = 1; k <= MAX; ++k) {
        PartitionList pl(k);
        i64 pairs = 0, triples = 0;
        pl.orbits([&](const Partition& x,const Partition& y,i64){
            ++pairs;
            for (const auto& s:pl.all)
                if (!(s.pairs & (x.pairs|y.pairs))) ++triples;
        });
        std::cout << k << " " << pairs << " " << triples << " "
                  << triples*pl.all.size() << "\n";
    }
}
#else


// We count only admissible n. Diagonal coefficients coprime to all
// such n carry no torsion and can be removed by exact substitution.
i64 prime_to_six_part(i64 a) {
    assert(a);
    if (a < 0) a = -a;
    while (a%2 == 0) a /= 2;
    while (a%3 == 0) a /= 3;
    return a;
}
constexpr int M = MAX*2;
using Row = std::array<i64,M>;
struct State {
    // First k rows are projected labels x_i-y_i. Additional rows
    // are pending constraints which we have chosen not to pivot on.
    // At initialization k more rows encode x_i+y_i.
    int width = 0, rows = 0;
    i64 previous = 1;
    Row a[MAX*3]{};

    // Constrain two linear forms to be equal. If a unit pivot exists,
    // update all forms by substitution, multiplying them by the same
    // pivot so that coordinates stay integral. Otherwise defer this
    // constraint for diagonalization. Return the eliminated rank.
    int impose(int u, int v) {
        Row d{};
        int col = -1;
        for (int j = 0; j < width; ++j) {
            d[j] = a[u][j] - a[v][j];
            if (d[j] != 0 && (col < 0 || std::abs(d[j]) < std::abs(d[col]))
                          && prime_to_six_part(d[j]) == 1) col = j;
        }
        if (col < 0) {
            if (d != Row{}) {
                assert(rows < MAX*3);
                a[rows++] = d;
            }
            return 0;
        }
        // Replace column col by the final column after eliminating col.
        // A row with zero entry in col need not be scaled if it is a
        // constraint, but all label forms must use the same scaling.
        i64 pivot = d[col];
        d[col] = d[width-1];
        --width;
        for (int i = 0; i < rows; ++i) {
            i64 scale = a[i][col];
            a[i][col] = a[i][width];
            a[i][width] = 0;
            if (scale == 0 && pivot == previous) continue;
            for (int j = 0; j < width; ++j) {
                // Fraction-free elimination. Exact division by an
                // earlier unit pivot prevents coefficient growth.
                i64 b = pivot*a[i][j] - scale*d[j];
                if (previous != 1) {
                    assert(b % previous == 0);
                    b /= previous;
                }
                a[i][j] = b;
            }
        }
        previous = pivot;
        return 1;
    }
    void remove_row(int i) {
        --rows;
        if (i != rows) a[i] = a[rows];
    }
};


// Diagonalize pending constraints by unimodular integer operations.
// We only require a diagonal, not a divisibility chain on its entries.
// A nonzero diagonal a contributes gcd(a,n)/n to the probability.
using Torsion = std::vector<i64>;
int diagonal(State &s, Torsion &extra) {
    int r = 0;
    auto &a = s.a;
    while (r < s.rows && r < s.width) {
        int p = -1, q = -1;
        for (int i = r; i < s.rows; ++i)
            for (int j = r; j < s.width; ++j)
                if (a[i][j] && (p < 0 || std::abs(a[i][j]) < std::abs(a[p][q])))
                    p = i, q = j;
        if (p < 0) break;
        std::swap(a[r],a[p]);
        for (int i = r; i < s.rows; ++i)
            std::swap(a[i][r],a[i][q]);
        bool again = false;
        for (int i = r+1; i < s.rows; ++i) if (a[i][r]) {
            auto t = a[i][r]/a[r][r];
            for (int j = r; j < s.width; ++j) a[i][j] -= t*a[r][j];
            if (a[i][r]) again = true;
        }
        if (again) continue;
        // Column r has only one nonzero entry in the current submatrix.
        // Reducing the other columns by it changes only row r.
        for (int j = r+1; j < s.width; ++j) {
            a[r][j] %= a[r][r];
            if (a[r][j]) again = true;
        }
        if (again) continue;
        i64 v = prime_to_six_part(a[r][r]);
        if (v != 1) extra.push_back(v);
        ++r;
    }
    std::sort(extra.begin(),extra.end());
    return r;
}
struct Accumulator {
    int limit;
    i128 rational[M+1]{};
    std::map<std::pair<int,Torsion>,i128> exceptional;
    explicit Accumulator(int l) : limit(l) {}
    void finish(State &s, int rank, i64 weight) {
        if (!s.rows) {
            rational[rank] += weight;
        } else {
            Torsion torsion;
            rank += diagonal(s,torsion);
            if (rank > limit) return;
            if (torsion.empty()) rational[rank] += weight;
            else exceptional[{rank,torsion}] += weight;
        }
    }
    void visit(State &s, int k, int rank, i64 weight) {
        if (rank > limit) return;
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < i; ++j)
                if (s.a[i] == s.a[j]) return;  // duplicate label forced
        if (rank == limit) {
            // Every nonzero difference or pending constraint
            // already costs an additional power of 1/n.
            for (int i = k; i < s.rows; ++i) if (s.a[i] != Row{}) return;
            rational[rank] += weight;
            return;
        }
        if (k == 0) {
            finish(s,rank,weight);
            return;
        }
        // On the event the first k-1 labels are distinct, the last
        // one can equal at most one of them. Subtract those cases.
        for (int i = 0; i < k-1; ++i) {
            State child = s;
            int dr = child.impose(i,k-1);
            child.remove_row(k-1);
            visit(child,k-1,rank+dr,-weight);
        }
        s.remove_row(k-1);
        visit(s,k-1,rank,weight);
    }

    void process(int k, int part = 0, int num_parts = 1) {
        PartitionList list(k);
        int triple = 0;
        list.orbits([&](const Partition& x,const Partition& y,i64 mul) {
            if (x.rank+y.rank > limit) return;
            State initial;
            Labels ix{},iy{};
            for (int i = 0; i < k; ++i) {
                ix[i] = x.p[i]==i ? initial.width++ : ix[x.p[i]];
                iy[i] = y.p[i]==i ? initial.width++ : iy[y.p[i]];
                initial.a[i][ix[i]] = 1;
                initial.a[i][iy[i]] = -1;
                initial.a[k+i][ix[i]] = initial.a[k+i][iy[i]] = 1;
            }
            initial.rows = 2*k;
            for (const auto &sum : list.all) {
                // Two equalities of different types on the same pair
                // force equality of both points, forbidden by x-y.
                if (sum.pairs & (x.pairs|y.pairs)) continue;
                if (triple++ % num_parts != part) continue;
                State s = initial;
                int rank = x.rank + y.rank;
                for (int i = k-1; i >= 0; --i) {
                    if (sum.p[i]!=i) rank += s.impose(k+i,k+sum.p[i]);
                    s.remove_row(k+i);
                }
                visit(s,k,rank,mul*x.weight*y.weight*sum.weight);
            }
        });
        for (int j = 0; j <= limit; ++j)
            std::cout << k << "," << j << "," << decimal(rational[j]) << ",1\n";
        for (auto &e : exceptional) if (e.second) {
            std::cout << k << "," << e.first.first << "," << decimal(e.second) << ",";
            bool first = true;
            for (auto g : e.first.second) {
                if (!first) std::cout << "*";
                std::cout << g;
                first = false;
            }
            std::cout << "\n";
        }
        std::cout << std::flush;
    }
};

int main(int argc,char **argv) {
    int hi = argc > 1 ? std::atoi(argv[1]) : MAX;
    int degree = argc > 2 ? std::atoi(argv[2]) : 10;
    if (hi > MAX || hi < 0 || degree < 0 || degree > M) return 2;
    if (argc == 4 || argc > 5) return 2;
    // With two extra arguments compute just the indicated shard for k=hi.
    int part = argc == 5 ? std::atoi(argv[3]) : 0;
    int num_parts = argc == 5 ? std::atoi(argv[4]) : 1;
    if (part<0 || part>=num_parts) return 2;
    std::cout << "k,rank,coefficient,gcd_factors\n";
    for (int k = (argc == 5 ? hi : 0); k <= hi; ++k) {
        Accumulator acc(std::min(degree, std::max(0,2*k-2)));
        acc.process(k,part,num_parts);
    }
}
#endif
