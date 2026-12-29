// Independent computation of the ordinary part of H_m for m <= 10.
// The ordinary part here means setting all gcd entries to 1.
// No set partitions, symmetry reduction or Smith factors are used.
// See notes/arithmetic.md for the line recurrence and the rank argument.
//
// g++ -O3 -std=c++17 -Wall -Wextra -ftrapv generic.cpp -o /tmp/tq-generic
// /tmp/tq-generic 8 11
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using i128 = __int128_t;
constexpr int P = 524287; // prime > 2^18, hence larger than every relevant minor
constexpr int MAX = 10;
constexpr int WIDTH = 2*MAX - 5;
using Form = std::array<int, WIDTH>;
using List = std::vector<Form>;
using Polynomial = std::array<i128, 2*MAX-1>;

static std::array<int,P> inverse;
static std::uint64_t calls;
static std::uint64_t hits;

std::string decimal(i128 a) {
    if (a < 0) return "-" + decimal(-a);
    if (a < 10) return std::string(1, char('0' + a));
    return decimal(a/10) + char('0'+a%10);
}

int product(int a,int b) {
    return int((std::int64_t(a)*b)%P);
}

Form subtract(const Form &v, const Form &w) {
    Form out;
    for (int i = 0; i < WIDTH; ++i) out[i] = v[i]-w[i]+(v[i]<w[i]?P:0);
    return out;
}

Form normalize(Form v, int pos = -1) {
    if (pos == -1) {
        pos = 0;
        while (pos < WIDTH && !v[pos]) ++pos;
        assert(pos != WIDTH);
    }
    int m = inverse[v[pos]];
    assert(m);
    if (m != 1) for (auto &a:v) a = product(a,m);
    return v;
}

void sort_unique(List &list) {
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(),list.end()),list.end());
}

struct Hash {
    std::size_t operator()(const List &list) const {
        // Only a hash table index. Keys are always compared in full.
        std::size_t h=0;
        for (const auto &v:list)
            for (int a:v)
                h=(h+unsigned(a))*1000003u;
        return h;
    }
};
using Cache = std::unordered_map<List,Polynomial,Hash>;
Cache cache[2*MAX];
std::size_t memory_cost;
constexpr std::size_t CACHE_LIMIT = 256u*1024*1024;

Polynomial avoid(const List &list, int degree) {
    // Truncated characteristic polynomial in u, with the dimension factor removed.
    ++calls;
    Polynomial out{};
    out[0]=1;
    int rows=int(list.size());
    if (!rows || !degree) return out;
    out[1]=-rows;
    if (degree == 1 || rows == 1) return out;
    if (rows == 2) {out[2]=1; return out;}

    std::array<int,WIDTH> count{};
    for (const auto &v:list)
        for (int j=0;j<WIDTH;++j) count[j] += v[j]!=0;
    int pivot=-1, width=0;
    for (int j=0;j<WIDTH;++j) if (count[j]) {
        ++width;
        if (pivot==-1 || count[j]<count[pivot]) pivot=j;
    }
    assert(width>=2);
    if (width == 2) {out[2]=rows-1; return out;}
    degree=std::min(degree,width);
    auto &db = cache[degree];
    auto found=db.find(list);
    if (found != db.end()) {++hits;return found->second;}

    List old, involving;
    old.reserve(rows);
    involving.reserve(count[pivot]);
    for (auto &v:list) {
        if (v[pivot]) involving.push_back(normalize(v,pivot));
        else old.push_back(v);
    }

    // Given the other variables avoiding 'old', each new form forbids
    // one pivot value. Count the value only at its first occurrence.
    out=avoid(old,degree);
    for (std::size_t i=0;i<involving.size();++i) {
        List child;
        child.reserve(old.size()+i);
        child.insert(child.end(),old.begin(),old.end());
        for (std::size_t j=0;j<i;++j)
            child.push_back(normalize(subtract(involving[i],involving[j])));
        if (i) sort_unique(child);
        Polynomial sub=avoid(child,degree-1);
        for (int r=0;r<degree;++r) out[r+1]-=sub[r];
    }
    assert(out[1]==-rows);
    if (memory_cost<CACHE_LIMIT) {
        db.emplace(list,out);
        memory_cost += list.size()*sizeof(Form)+sizeof(Polynomial)+128;
    }
    return out;
}

List pinned(int r,int ell) {
    // Points 0,1,2,(3) are pinned respectively to x=0,y=0,x+y=0,(x-y=0).
    Form zero{};
    std::array<Form,WIDTH> e{};
    for (int i=0;i<WIDTH;++i) e[i][i]=1;
    std::vector<std::pair<Form,Form>> pts{
        {zero,e[0]},{e[1],zero},{e[2],subtract(zero,e[2])}
    };
    if (ell==4) pts.emplace_back(e[3],e[3]);
    for (int j=ell;j<2*r-ell;j+=2) pts.emplace_back(e[j], e[j+1]);
    assert(int(pts.size())==r);
    List forms;
    for (int i=0;i<r;++i) for (int j=0;j<i;++j) {
        auto x=subtract(pts[i].first,pts[j].first);
        auto y=subtract(pts[i].second,pts[j].second);
        for (auto const &f:{x,y,subtract(x,y),subtract(x,subtract(zero,y))})
            forms.push_back(normalize(f));
    }
    sort_unique(forms);
    return forms;
}

int main(int argc,char **argv) {
    int m=argc>1?std::atoi(argv[1]):8;
    int degree=argc>2?std::atoi(argv[2]):11;
    if (m>MAX || m<1 || degree<0 || degree>2*MAX-2) return 2;
    for (int i=2;i*i<=P;++i) assert(P%i);
    inverse[1]=1;
    for (int i=2;i<P;++i) {
        inverse[i]=P-product(P/i,inverse[P%i]);
        assert(product(i,inverse[i])==1);
    }
    std::cout<<"k,rank,generic\n";
    Polynomial h{};
    h[0]=1;
    for (int r=0;r<=m;++r) {
        for (int d=0;d<=std::min(degree,std::max(0,2*r-2));++d)
            std::cout<<r<<','<<d<<','<<decimal(h[d])<<'\n';
        std::cout<<std::flush;
        if (r==m) break;
        // Line-intersection recurrence for H_(r+1).
        for (int d=degree;d>=1;--d) {
            h[d]-=4*r*h[d-1];
            if (d>=2) h[d]+=(6*r*r-3*r)*h[d-2];
        }
        for (int ell : {3,4}) if (ell<=r && ell<=degree) {
            int w=(ell==3)?-4:1;
            for(int i=0;i<ell;++i) w*=r-i;
            auto f=avoid(pinned(r,ell),degree-ell);
            for (int d=ell;d<=degree;++d) h[d]+=w*f[d-ell];
            std::cerr<<"F("<<r<<","<<ell<<")  calls="<<calls<<" hits="<<hits
                     <<" estimated cache="<<memory_cost/1024<<"KiB  cpu="
                     <<double(std::clock())/CLOCKS_PER_SEC<<"s\n";
        }
    }
}
