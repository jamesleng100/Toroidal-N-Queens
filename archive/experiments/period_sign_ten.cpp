// Signed incidence determinant and endpoint test at ten or eleven minority edges.
#define PERIOD_SIGN_LIBRARY
#include "period_sign_pairs.cpp"
#include <cmath>
#include <ctime>

#ifdef PERIOD_SIGN_ELEVEN
constexpr int d=11,cutoff=157;
#else
constexpr int d=10,cutoff=89;
#endif
constexpr int N=1<<d,full_mask=N-1;
using Bits=array<int,d>;
using Profile=array<unsigned char,N>;

struct Item {
    Graph g;
    int s;
    vector<int> minor;
    int automorphisms=0;
    array<int,N> choices;
    int tree_count;
    Item(const Graph &graph,int n):g(graph),s(n),minor(minors(graph,n-1)),
                                     tree_count(trees(graph,n)) {
        // Use the pointwise stabilizer of the chosen edges to discard
        // equivalent choices for the next endpoint.
        for(int a=0;a<N;a++) choices[a]=full_mask^a;
        Perm p(s);
        iota(p.begin(),p.end(),0);
        do {
            auto permute=[&](auto &self,int t,int used,int fixed,int excluded)->void {
                if(t<d) {
                    auto [u,v]=g[t];
                    Edge image=minmax(p[u],p[v]);
                    for(int j=0;j<d;j++) if(!(used>>j&1) && image==g[j])
                        self(self,t+1,used|(1<<j), fixed|((j==t)<<t),
                             excluded|((j<t)<<t));
                    return;
                }
                automorphisms++;
                for(int a=fixed;;a=(a-1)&fixed){
                    choices[a]&=~excluded;
                    if(!a)break;
                }
            };
            permute(permute,0,0,0,0);
        }while(next_permutation(p.begin(),p.end()));
        assert(automorphisms>0);
    }
};

vector<Item> items;
int min_points[256];
bool output_all=false;
long long pair_count,overlap_tests,overlap_success,sign_tests;
bool target(int x) {
    if(d==11) switch(x) {
        case 157:case 163:case 167:case 169:case 173:case 179:case 181:
        case 191:case 193:case 197:case 199:case 211:case 223:return true;
        default:return false;
    }
    switch(x){
        case 89:case 97:case 101:case 103:case 107:case 109:
        case 113:case 121:case 125:case 127:case 131:return true;
        default:return false;
    }
}

void endpoints(const Graph &g,const Graph &h,const Bits &p,int z,int y) {
    // Use 8*u+v as point number, accommodating up to eight vertices per graph.
    if(min_points[y]<=d+1)return;
    unsigned long long options[d][2];
    for(int j=0;j<d;j++){
        auto [u,v]=g[j];
        auto [x,w]=h[p[j]];
        options[j][0]=(1ULL<<(8*u+x)) | (1ULL<<(8*v+w));
        options[j][1]=(1ULL<<(8*u+w)) | (1ULL<<(8*v+x));
    }
    auto rec=[&](auto &self,int i,unsigned long long mask,int t)->void {
        int q=__builtin_popcountll(mask);
        bool report=output_all && (d==11 || y==97||y==101||y==103);
        if(q>=min_points[y] && (!report||q>d+2))return;
        if(i<d) {
            self(self,i+1,mask|options[i][0],t);
            self(self,i+1,mask|options[i][1],t|(1<<i));
            return;
        }
        if(report && q==d+2) {
            cout<<(d==10?"v ":"w ")<<y;
            for(int j=0;j<d;j++){
                auto [u,v]=g[j];
                auto [x,w]=h[p[j]];
                if(t>>j&1)swap(x,w);
                cout<<" "<<(8*u+x)<<" "<<(8*v+w)<<" "<<((z^t)>>j&1);
            }
            cout<<'\n';
        }
        if(q>=min_points[y])return;
        min_points[y]=q;
        assert(q>=d+1);
        cout<<"target "<<y<<" at "<<q<<" points";
        for(int j=0;j<d;j++){
            auto [u,v]=g[j];
            auto [x,w]=h[p[j]];
            if(t>>j&1)swap(x,w);
            cout<<" "<<(8*u+x)<<"-"<<(8*v+w)<<(((z^t)>>j&1)?"D":"S");
        }
        cout<<endl;
    };
    rec(rec,0,0,0);
}

void match(const Item &A,const Item &B,const Profile *profile) {
    // Order the G edges greedily by concentration of restricted tree counts.
    vector<int> original;
    for(int i=0;i<N;i++)if(A.minor[i])original.push_back(i);
    int used=0;
    Bits order{};
    for(int t=0;t<d;t++){
        int best=-1;
        for(int j=0;j<d;j++) if(!(used>>j&1)){
            int hist[N]={},mask=used|(1<<j),score=0;
            for(int u:original) score+=++hist[u&mask];
            if(score>best)best=score,order[t]=j;
        }
        used|=1<<order[t];
    }
    // The sign of a determinant summand here uses the reordered G positions
    // only as a lookup index. Preserve the original G order for row signs.
    Profile gp[d+1]={};
    vector<int> active[d+1];
    int G[N]={},sign[N]={};
    for(int u:original) {
        int mask=0,flips=0;
        for(int j=0;j<d;j++) if(u>>order[j]&1)
            mask|=1<<j, flips+=order[j];
        G[mask]=u;
        sign[mask]=A.minor[u]*((flips-(A.s-2)*(A.s-1)/2)%2?-1:1);
        for(int j=1;j<=d;j++){
            int x=mask&((1<<j)-1);
            if(!gp[j][x]++)active[j].push_back(x);
        }
    }
    for(int j=1;j<d;j++) sort(active[j].begin(),active[j].end(),[&](int x,int y){
        return gp[j][x]>gp[j][y];
    });
    pair_count++;
    Bits p{};
    int image[N]={};
    auto rec=[&](auto &self,int t,int mask)->void {
        if(t<d) {
            int bit=1<<t;
            for(int pool=B.choices[mask];pool;pool&=pool-1) {
                int j=__builtin_ctz(unsigned(pool)),flag=1<<j,v=mask|flag;
                int missed=0;
                if(t+1<d) {
                    // Images of the low t bits have been prepared. Splitting
                    // the frequencies by this bit bounds the overlap.
                    const auto &bp=profile[v];
                    for(int i:active[t+1]) {
                        int key=image[i&(bit-1)]|((i>>t)*flag);
                        missed+=max(0,int(gp[t+1][i])-int(bp[key]));
                        if(missed>A.tree_count-cutoff)break;
                    }
                    if(missed>A.tree_count-cutoff)continue;
                }
                for(int i=0;i<bit;i++)image[i+bit]=image[i]|flag;
                p[order[t]]=j;
                self(self,t+1,v);
            }
            return;
        }
        overlap_tests++;
        int common=0;
        for(int i:active[d])common+=B.minor[full_mask^image[i]]!=0;
        if(common<cutoff||common%2==0)return;
        overlap_success++;
        int vals[N]={};
        for(int i:active[d]) if(int x=B.minor[full_mask^image[i]]) {
            int u=G[i],flips=0;
            for(int j=0;j<d;j++) if(!(u>>j&1))
                for(int h=j+1;h<d;h++)
                    flips+=!(u>>h&1)&&p[j]>p[h];
            vals[u]=sign[i]*x*(flips%2?-1:1);
        }
        for(int bit=1;bit<N;bit*=2) for(int j=0;j<N;j++) if(!(j&bit)){
            int x=vals[j],y=vals[j+bit];
            vals[j]=x+y;vals[j+bit]=x-y;
        }
        for(int j=0;j<N;j++) {
            int y=abs(vals[j]);
            if(target(y))sign_tests++,endpoints(A.g,B.g,p,j,y);
        }
    };
    rec(rec,0,0);
}

int main(int argc,char **argv) {
    output_all=argc>1 && string(argv[1])=="--emit";
    fill(min_points,min_points+256,99);
    static Profile profiles[N];
    for(int n=5;n<=d-3;n++)for(auto &g:candidates(n,d,cutoff))items.emplace_back(g,n);
    sort(items.begin(),items.end(),[](const Item &a,const Item &b){
        if(a.automorphisms!=b.automorphisms)return a.automorphisms<b.automorphisms;
        if(a.tree_count!=b.tree_count)return a.tree_count<b.tree_count;
        if(a.s!=b.s)return a.s<b.s;
        return a.g<b.g;
    });
    for(int j=0;j<int(items.size());j++) {
        const auto &B=items[j];
        fill(profiles,profiles+N,Profile{});
        for(int u=0;u<N;u++)if(B.minor[full_mask^u])
            for(int t=1;t<N;t++)profiles[t][u&t]++;
        for(int i=0;i<=j;i++)if(items[i].s+B.s==d+2) match(items[i],B,profiles);
        if(j%10==0)cout<<"checkpoint "<<j<<" "<<pair_count<<" "<<overlap_tests<<" "
            <<overlap_success<<" "<<sign_tests<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    for(int i=0;i<256;i++)if(target(i))
        {
            int expected=(i==89||i==109)?11:(i==97||i==101||i==103)?12:(i==107||i==121)?13:99;
            if(d==11)expected=(i==193||i==197||i==211||i==223)?99:13;
            assert(min_points[i]==expected);
            cout<<i<<" "<<min_points[i]<<endl;
        }
    assert(pair_count==(d==10?3215:12552));
}

