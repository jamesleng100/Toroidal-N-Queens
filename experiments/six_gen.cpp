// Generate the closed systems for the degree-six calculation on 9 and 10 rows.
// g++ -O3 -Wall -Wextra -std=c++17 [-DTQ_FIELD=5] six_gen.cpp -o /tmp/gen
// /tmp/gen 9 5 > systems9.txt
// See notes/six.md for the duplication and projection rules.
#define SUB10_LIBRARY
#define TQ_SIMPLE_SEEDS
#include "sub10.cpp"

namespace {
constexpr int MAX_CONTACTS=7;
struct Pins {
    Diagram g;
    int d=0, k=0;
    struct Anchor {int c,v,f;};
    Anchor a[MAX_CONTACTS];
};
vector<Pins> extensions[7];

struct Projected {
    Diagram g;
    Colors pins{};
    int cap;
    set<Code> found;
    int64_t leaves=0;
    void accept(int k,int d) {
        ++leaves;
        assert(k>=3 && k<=MAX_CONTACTS && d>=k-2 && d<=cap);
        assert(2*(g.edges()+k)-3*g.n-2==d);
        Linear f(g,true,pins);
        if(!f.circuit(g,pins)) return;
        // Three identical extra vertices distinguish the set of pins.
        // Any other identical class has size at most two by simplicity
        // and the bound of seven on the number of pins.
        auto mark=g;
        mark.n+=3;
        for(int c=0;c<4;++c) mark.put(c,pins[c]|(7<<g.n));
        if(!found.insert(Canonical(mark).key).second) return;
        Pins z{g,d,0,{}};
        for(int c=0;c<4;++c) EACH(v,pins[c])
            {assert(z.k<MAX_CONTACTS); z.a[z.k++]={c,v,f.a[c][v][0]};}
        extensions[g.n].push_back(z);
    }
    int neighbors(int i) const {
        return g.b[0][i]|g.b[1][i]|g.b[2][i]|g.b[3][i];
    }
    void block(int i,int c,int seen,int left,int omit,int k,
               int size,int mask,int pos,int forbid) {
        // Complete the chosen block with known or new rows. Every pair
        // occurs together in at most one internal block.
        if(size<=g.n-seen){
            int B=mask | (((1<<size)-1)<<seen);
            g.put(c,B);
            visit(i,c+1,seen+size,left,omit,k);
            g.clear(c,B);
        }
        if(size) for(int j=pos;j<seen;++j)
            if(!(forbid>>j&1) && g.b[c][j]==(1<<j))
                block(i,c,seen,left,omit,k,size-1,mask|(1<<j),j+1,forbid|neighbors(j));
    }
    void visit(int i,int c,int seen,int left,int omit,int k) {
        if(left<0 || k+left<3) return;
        while(c<4 && g.b[c][i]!=(1<<i)) ++c;
        if(c==4){
            left-=!omit;
            if(left<0) return;
            ++i;
            if(i==seen){
                if(i==g.n && k>=3) accept(k,cap-left);
                return;
            }
            visit(i,0,seen,left,0,k);
            return;
        }
        if(!omit) visit(i,c+1,seen,left,1,k);
        if(left){
            pins[c]|=1<<i;
            visit(i,c+1,seen,left-1,omit,k+1);
            pins[c]^=1<<i;
        }
        for(int j=0;j<=left && j+2<=g.n-i;++j)
            block(i,c,seen,left-j,omit,k,j+1,1<<i,i+1,neighbors(i));
    }
    void make(int n,int b) {
        g=Diagram(n); cap=min(b,n);
        pins[0]=1;
        visit(0,1,1,cap+1,0,1);
        cerr<<"outside="<<n<<" candidates="<<leaves<<" entries="<<found.size()
            <<" cpu="<<secs()<<"\n";
    }
};

void duplicate(int n){
    // Repeat a row, costing two dimensions of rank and one unit of excess.
    int s=n-1;
    for(int d=s%2;d<budget;d+=2) for(auto const& item:flats[s][d]){
        const auto& a=item.second.g;
        for(int i=0;i<s;++i){
            if(lo(a.b[0][i]&a.b[1][i]&a.b[2][i]&a.b[3][i])!=i) continue;
            Diagram h=a;
            h.n=n;
            for(int c=0;c<4;++c) h.put(c,a.b[c][i]|(1<<s));
            record(h,flats[n][d+1]);
        }
    }
}

void higher(int n) {
    for(int d=n%2;d+2<=budget;d+=2)
        for(auto const& item:flats[n][d]){
            const auto& a=item.second.g;
            for(int c=0;c<4;++c){
                int reps=a.reps(c);
                EACH(i,reps) EACH(j,reps&((1<<i)-1)){
                    Diagram g=a;
                    g.merge(c,i,j);
                    close(g,d+2);
                }
            }
        }
}

// Attach only to distinct-point systems. Coincident points are handled
// by duplicate or by a join and additional comparisons.
void extend_simple(int n){
    uint64_t tried=0, kept=0;
    const int maxd=min(n-4,budget);
    for(int s=4;s<n;++s) for(int d=s%2;d<maxd;d+=2){
        for(auto const& item:flats[s][d]){
            auto const& a=item.second.g;
            if(!a.simple()) continue;
            Linear old(a);
            for(auto const& z:extensions[n-s]) if(z.d+d<=maxd) for(auto q:group){
                int pick[MAX_CONTACTS]{}, coeff[MAX_CONTACTS]{}, color[MAX_CONTACTS]{};
                auto scl=scales(q);
                Colors back{};
                for(int c=0;c<4;++c) back[q[c]]=c;
                for(int i=0;i<z.k;++i){
                    color[i]=back[z.a[i].c];
                    coeff[i]=mod(z.a[i].f*scl[color[i]]);
                }
                auto options=[&](auto&& self,int j)->void{
                    if(j<z.k){
                        assert(j>=0 && j<MAX_CONTACTS);
                        int c=color[j];
                        EACH(u,a.reps(c)){
                            int i=0;
                            for(;i<j;++i) if(z.a[i].v==z.a[j].v &&
                                (a.b[c][u]&a.b[color[i]][pick[i]])) break;
                            if(i!=j) continue;
                            pick[j]=u;
                            self(self,j+1);
                        }
                        return;
                    }
                    ++tried;
                    int cost=d+z.d;
                    for(int r=0;r<old.dim;++r){
                        int64_t sum=0;
                        for(int i=0;i<z.k;++i)
                            sum+=int64_t(coeff[i])*old.a[color[i]][pick[i]][r];
                        if(sum%P){cost+=2;break;}
                    }
                    if(cost>maxd) return;
                    Diagram b=combine(a,z.g,q);
                    for(int i=0;i<z.k;++i) b.merge(color[i],pick[i],s+z.a[i].v);
                    if(!b.simple()) return;
                    ++kept;
                    close(b,cost);
                };
                options(options,0);
            }
        }
    }
    cerr<<"extend n="<<n<<" tried="<<tried<<" kept="<<kept<<" cpu="<<secs()<<"\n";
}

bool covered(const Diagram& g, int d) {
    Linear f(g,true);
    assert(excess(g.n,g.edges()-f.dim)==d);
    for(int i=0;i<g.n;++i)
        if(f.a[2][i]==Form{} && f.a[3][i]==Form{}) return false;
    return true;
}

void run(int rows, int b) {
    for(int s=1;s<=rows-4;++s) Projected{}.make(s,b);
    for(int n=2;n<=rows;++n){
        goal=n;
        budget=n==rows?b:min(b,n-2);
        if(n==2){
            Diagram pair(2);
            for(int c=0;c<4;++c) pair.put(c,3);
            record(pair,flats[2][0]);
        } else {
            for(int d=n%2;d<=min(budget,n-4);d+=2){
                Catalog{}.generate(n,d);
            }
            join(n);
            duplicate(n);
            extend_simple(n);
            higher(n);
        }
        for(int d=n%2;d<=budget;d+=2) {
            auto const& a=flats[n][d];
            int live=0, simple=0;
            map<int,int> hist;
            for(auto const& item:a){
                auto const& g=item.second.g;
                simple+=g.simple();
                if(!covered(g,d)) continue;
                ++live;
                if(n<rows) continue;
                ++hist[g.edges()-(3*n+d-2)/2];
                cout<<n<<' '<<d<<' '<<item.second.count;
                for(int c=0;c<4;++c) for(int i=0;i<n;++i) cout<<' '<<g.b[c][i];
                cout<<'\n';
            }
            cerr<<"n="<<n<<" d="<<d<<" total="<<a.size()<<" live="<<live
                <<" simple="<<simple<<" cpu="<<secs()<<"\n";
            if(n==rows){
                for(auto [dim,count]:hist) cerr<<dim<<"="<<count<<" ";
                cerr<<"\n";
                cout.flush();
            }
        }
    }
}
}

int main(int argc,char** argv) {
    init();
    int n=argc>1?atoi(argv[1]):9, b=argc>2?atoi(argv[2]):5;
    if(n<2 || n>N || b<0 || b>5 || (n-b)%2 || argc>3) return 2;
    run(n,b);
}

