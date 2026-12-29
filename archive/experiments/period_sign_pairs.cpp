// Upper bounds for the two incidence determinants in notes/period_sign.md.
// Enumerate near-maximal pairs of graphs with 8 and 9 edges.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Edge = pair<int,int>;
using Graph = vector<Edge>;
using Perm = vector<int>;

static long long det(vector<vector<long long>> a) {
    int n = int(a.size());
    long long sign = 1, prev = 1;
    for(int i = 0; i + 1 < n; ++i) {
        int j = i;
        while(j < n && !a[j][i]) ++j;
        if(j == n) return 0;
        if(i != j) {
            swap(a[i],a[j]);
            sign *= -1;
        }
        for(j=i+1;j<n;j++) for(int k=i+1;k<n;k++){
            long long t=a[i][i]*a[j][k]-a[i][k]*a[j][i];
            assert(t%prev==0);
            a[j][k]=t/prev;
        }
        prev = a[i][i];
    }
    return sign*a.back()[n-1];
}

static int trees(const Graph &E, int s) {
    vector<vector<long long>> a(s,vector<long long>(s));
    for(auto e:E) {
        auto [u,v]=e;
        ++a[u][u];
        ++a[v][v];
        --a[u][v];
        --a[v][u];
    }
    a.pop_back();
    return int(det(a));
}

static vector<Graph> candidates(int s, int d, int lower) {
    // Give vertices labels in increasing order of degree. A two-cycle
    // or parallel edges are allowed. Loops cannot achieve the cutoff.
    vector<Graph> ret;
    Graph E, pairs;
    int deg[10]={};
    for(int i=0;i<s;i++) for(int j=i+1;j<s;j++) pairs.emplace_back(i,j);

    auto canonical=[&]() -> bool {
        Perm p(s);
        iota(p.begin(),p.end(),0);
        do {
            bool ok=true;
            for(int i=0;i<s;i++) if(deg[p[i]]!=deg[i]) {ok=false;break;}
            if(!ok) continue;
            Graph g;
            for(auto [u,v]:E) g.push_back(minmax(p[u],p[v]));
            sort(g.begin(),g.end());
            if(g<E) return false;
        } while(next_permutation(p.begin(),p.end()));
        return true;
    };
#ifdef PERIOD_SIGN_ELEVEN
    // For the larger cutoff it suffices to consider minimum degree two.
    // Generate each sorted degree sequence and fill its upper triangle.
    int left[10]={};
    auto fill_row=[&](auto &self,int i,int j)->void {
        while(i<s && !left[i]) i++,j=i+1;
        if(i==s) {
            if(trees(E,s)>=lower && canonical())ret.push_back(E);
            return;
        }
        int choices=0;
        for(int t=j;t<s;t++)choices+=left[t];
        if(choices<left[i])return;
        for(;j<s;j++) if(left[j]) {
            --left[i];--left[j];E.emplace_back(i,j);
            self(self,i,j);
            ++left[i];++left[j];E.pop_back();
        }
    };
    auto seq=[&](auto &self,int i,int value,int sum)->void {
        if(i==s) {
            if(!sum)fill_row(fill_row,0,1);
            return;
        }
        for(int t=value;t*(s-i)<=sum;t++)
            if(i<s-1 || t==sum) {
                deg[i]=left[i]=t;
                self(self,i+1,t,sum-t);
            }
    };
    seq(seq,0,2,2*d);
#else
    auto rec=[&](auto &self,int j,int left) -> void {
        if(left==0) {
            for(int i=0;i<s;i++) if(deg[i] < (i?deg[i-1]:1)) return;
            if(trees(E,s)>=lower && canonical()) ret.push_back(E);
            return;
        }
        for(;j<int(pairs.size());j++) {
            auto [u,v]=pairs[j];
            if(u && deg[u-1]< (u>=2?deg[u-2]:1)) break;
            ++deg[u]; ++deg[v]; E.emplace_back(u,v);
            self(self,j,left-1);
            --deg[u]; --deg[v]; E.pop_back();
        }
    };
    rec(rec,0,d);
#endif
    cout << d<<" edges, "<<s<<" vertices, trees >= "<<lower
         <<": "<<ret.size()<<" classes";
    map<int,int> counts;
    for(const auto &g:ret) counts[trees(g,s)]++;
    for(auto [x,y]:counts) cout<<" "<<x<<"("<<y<<")";
    cout<<endl;
    return ret;
}


static bool emit=false;
static int corner_min[80]={};
[[maybe_unused]] static void witness(const Graph &g, const Graph &h, const Perm &p, int z, int target) {
    // A label ij encodes a point with axis classes i and j as 6*i+j.
    // Choose one of the two bijections of endpoints on each matched edge.
    // The sign in a row can always be corrected by its diagonal color.
    int &best=corner_min[target];
    int d=int(g.size());
    if(!best) best=2*d+1;
    if(best<=d+1)return;
    int mg[10][2];
    for(int i=0;i<d;i++) {
        auto [u,v]=g[i];
        auto [x,y]=h[p[i]];
        mg[i][0]=(1<<(6*u+x))|(1<<(6*v+y));
        mg[i][1]=(1<<(6*u+y))|(1<<(6*v+x));
    }
    for(int t=0; t<(1<<d); t++) {
        int sup=0;
        for(int j=0;j<d;j++) sup|=mg[j][(t>>j)&1];
        int q=__builtin_popcount(unsigned(sup));
        assert(q>=11);
        if(emit && q==11) {
            cout<<"u "<<target;
            for(int j=0;j<d;j++) {
                auto [u,v]=g[j];
                auto [x,y]=h[p[j]];
                if(t>>j&1)swap(x,y);
                cout<<" "<<(6*u+x)<<" "<<(6*v+y)<<" "<<((z^t)>>j&1);
            }
            cout<<'\n';
        }
        if(q>=best)continue;
        best=q;
        cout<<"target "<<target<<", "<<q<<" points, comparisons";
        for(int j=0;j<d;j++) {
            auto [u,v]=g[j];
            auto [x,y]=h[p[j]];
            if(t>>j&1)swap(x,y);
            cout<<" "<<(6*u+x)<<"-"<<(6*v+y)<<( ((z^t)>>j&1)?"D":"S");
        }
        cout<<endl;
    }
}
static vector<int> minors(const Graph &g,int r) {
    int d=int(g.size());
    vector<int> out(1<<d);
    for(int m=0;m<(1<<d);m++) if(__builtin_popcount(unsigned(m))==r) {
        vector<vector<long long>> a;
        for(int i=0;i<d;i++) if(m>>i & 1) {
            auto [u,v]=g[i];
            vector<long long> row(r+1); row[u]=1; row[v]=-1;
            a.push_back(row);
        }
        out[m]=int(det(a));
        assert(abs(out[m])<=1);
    }
    assert(accumulate(out.begin(),out.end(),0,[](int t,int x){return t+abs(x);}) == trees(g,r+1));
    return out;
}


#ifndef PERIOD_SIGN_LIBRARY
static void collect(const Graph &g, const Graph &h, int lower, set<int> &result) {
    int d=int(g.size()),full=(1<<d)-1;
    auto a=minors(g,4), b=minors(h,d-4);
    vector<int> I,J;
    for(int i=0;i<=full;i++) {
        if(a[i]) I.push_back(i);
        if(b[full^i]) J.push_back(i);
    }
    // Precompute the first t coordinates' profile for sets indexing G minors.
    int profile[10][512]={};
    for(int u:I) for(int t=0;t<=d;t++) profile[t][u&((1<<t)-1)]++;
    Perm p(d,-1);
    // The map image[mask] is current relabelling of the G subset mask.
    int image[512]={};
    auto rec=[&](auto &self,int t,int used) -> void {
        // Bound the overlap by summing min(count in G,count in H)
        // over all possible values of the t paired membership bits.
        if(t>=2 && t<d-1) {
            int count[512];
            fill(count,count+(1<<t),0);
            int matches=0;
            for(int j:J) {
                int key=0;
                for(int i=0;i<t;i++) key|=((j>>p[i])&1)<<i;
                matches+= ++count[key]<=profile[t][key];
            }
            if(matches<lower) return;
        }
        if(t<d) {
            for(int j=0;j<d;j++) if(!(used>>j&1)) {
                p[t]=j;
                int bit=1<<t;
                for(int i=0;i<bit;i++) image[i+bit]=image[i]|(1<<j);
                self(self,t+1,used|(1<<j));
            }
            return;
        }
        int overlap=0;
        for(int i:I) overlap+=b[full^image[i]]!=0;
        if(overlap<lower) return;

        // Laplace expansion on G columns, then all orientations of G rows.
        int spectrum[512]={};
        for(int i:I) if(b[full^image[i]]) {
            // The sign is the parity of the row permutation taking G rows
            // in their original order, then H rows sorted by their H index.
            int flips=0;
            for(int u=0;u<d;u++) if(!(i>>u&1)) {
                for(int v=u+1;v<d;v++) {
                    if((i>>v&1) || p[u]>p[v]) flips++;
                }
            }
            spectrum[i]=(flips%2?-1:1)*a[i]*b[full^image[i]];
        }
        for(int bit=1;bit<=full;bit*=2) for(int i=0;i<=full;i++) if(!(i&bit)) {
            int x=spectrum[i],y=spectrum[i+bit];
            spectrum[i]=x+y;
            spectrum[i+bit]=x-y;
        }
        for(int i=0;i<=full;i++) if(abs(spectrum[i])>=lower)
            {
                int y=abs(spectrum[i]);
                result.insert(y);
                if(y==59 || y==61) witness(g,h,p,i,y);
            }
    };
    rec(rec,0,0);
}

int main(int argc,char **argv) {
    emit=argc==2 && string(argv[1])=="--emit";
    for(int d:{8,9}) {
        int lower=d==8?41:59;
        auto a=candidates(5,d,lower);
        auto b=candidates(d-3,d,lower);
        set<int> result;
        for(const auto &g:a) for(const auto &h:b) collect(g,h,lower,result);
        cout<<"Absolute determinants >= "<<lower<<":";
        for(int y:result) cout<<" "<<y;
        cout<<endl;
        if(d==8) assert(result==set<int>{45});
        else if(lower==59) {
            assert(result==set<int>({59,60,61,63,64,65,66,69,75}));
            assert(corner_min[59]==11 && corner_min[61]==11);
        }
    }
}
#endif

