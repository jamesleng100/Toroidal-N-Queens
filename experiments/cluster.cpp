// Refinements of a collinear collection of coincident clusters.
// Input: the sizes of the clusters, e.g. /tmp/cluster 7 2.
// Gives the leading signed weight for a fixed labelling.
// See notes/six.md.
#define TQ_EVAL_LIBRARY
#include "sub10_eval.cpp"


namespace {
struct Part {
    array<int,7> label{};
    int count=0, weight=1;
    int block[7]{};
};
struct Parts {
    vector<Part> parts;
    vector<array<int,6>> adj;
    int n;
    void make(Part p,int i) {
        if(i==n) {parts.push_back(p);return;}
        for(int j=0;j<=p.count;++j) {
            auto r=p;
            if(j==p.count) ++r.count;
            else r.weight*=-bits(p.block[j]);
            r.label[i]=j;
            r.block[j]|=1<<i;
            make(r,i+1);
        }
    }
    int id(const Part& p,int j) const {
        int value=0,num[7]{},top=0;
        for(int i=0;i<n;++i){
            int b=p.label[i==j?i+1:i==j+1?i-1:i];
            if(!num[b]) num[b]=++top;
            value=8*value+num[b];
        }
        return value;
    }
    explicit Parts(int k): n(k){
        assert(n>=2 && n<=7);
        make(Part{},0);
        int b=int(parts.size());
        map<int,int> db;
        for(int i=0;i<b;++i) db.emplace(id(parts[i],n),i);
        assert(int(db.size())==b);
        adj.resize(b);
        for(int i=0;i<b;++i) for(int j=0;j<n-1;++j) adj[i][j]=db.at(id(parts[i],j));
    }
    template<class Visitor> void representatives(Visitor visit){
        int m=int(parts.size());
        vector<int> q;
        vector<bool> seen(m*m,false);
        for(int i=0;i<m;++i) for(int j=0;j<m;++j) if(!seen[m*i+j]){
            auto add=[&](int a,int b){
                if(!seen[m*a+b]){q.push_back(m*a+b);seen[m*a+b]=true;}
            };
            q.clear();add(i,j);
            for(size_t h=0;h<q.size();++h) {
                int a=q[h]/m,b=q[h]%m;
                add(b,a);
                for(int k=0;k<n-1;++k) add(adj[a][k],adj[b][k]);
            }
            visit(parts[i],parts[j],int(q.size()));
        }
    }
};

struct Profile {
    Space sel;
    Live live;
    Wide weight{};
};
using Groups=vector<Profile>;
uint64_t polys=0,cases=0,leaves=0;

struct Cluster {
    int n,h,dim;
    Form u[7]{},t[7]{},values[3][128]{};
    map<Key,Wide> table;
    bool impose(const Part& p,int c,Space& a){
        for(int i=1;i<p.count;++i) if(!a.add(values[c][p.block[i]],dim)) return false;
        return true;
    }
    bool encode(const Space& sel,Key& key){
        Live l;
        for(int i=0;i<n;++i){
            auto z=u[i];sel.reduce(z);
            if(last(z,dim)>=h) continue;
            Law p{z,t[i]};
            sel.reduce(p[1]);
            if(!canonical(p,h)) return false;
            l.a[l.n++]=p;
        }
        key.clear();sel.write(key,h);l.write(key,h);
        return true;
    }
    Cluster(int count):n(count),h(n-1),dim(2*h) {
        assert(2<=n && n<=7);
        for(int j=0;j<h;++j){
            t[j][j]=1;
            t[h][j]=P-1;
            u[j][h+j]=1;
            u[h][h+j]=P-1;
        }
        for(int c=0;c<3;++c) for(int B=1;B<(1<<n);++B){
            Form& v=values[c][B];
            EACH(i,B) for(int j=0;j<dim;++j)
                v[j]=mod(v[j]+u[i][j]+(1-c)*t[i][j]);
        }
        Parts parts(n);
        int pairs=0;
        Key key;
        parts.representatives([&](const Part& a,const Part& b,int orbit){
            ++pairs;
            Space first;
            if(!impose(a,0,first) || !impose(b,2,first)) return;
            for(const auto& c:parts.parts){
                if(a.count+b.count+c.count>dim+3) continue;
                Space all=first;
                if(!impose(c,1,all)) continue;
                if(!encode(all,key)) continue;
                ++polys;
                table[key]+=Wide(orbit)*a.weight*b.weight*c.weight;
            }
        });
        cerr<<"cluster="<<n<<" pair classes="<<pairs<<" triples="<<polys
            <<" raw states="<<table.size()<<" cpu="<<secs()<<"\n";
    }
    // We can permute the t-coordinates in each cluster before
    // assembling the last block. Greedy descent need not identify
    // every orbit. Every identification made is by an actual relabelling.
    Profile swap_rows(Profile v,int x,int y) {
        auto permute=[&](Form f){
            if(y<h) swap(f[x],f[y]);
            else {
                int c=f[x]; f[x]=0;
                for(int i=0;i<h;++i) f[i]=sub(f[i],c);
            }
            return f;
        };
        Space a;
        EACH(j,v.sel.piv) {
            bool ok=a.add(permute(v.sel.row[j]),h);
            assert(ok);
        }
        v.sel=a;
        for(int j=0;j<v.live.n;++j){
            auto& z=v.live.a[j];
            for(auto& f:z){ f=permute(f); a.reduce(f); }
            bool ok=canonical(z,h);assert(ok);
        }
        return v;
    }
    void compress() {
        map<Key,Wide> cmp;
        Key key,best;
        for(auto const& [s,w]:table) if(w){
            const int* k=s.data();
            Profile a;
            a.sel.read(k);a.live.read(k,h);
            best=s;
            for(bool progress=true;progress;){
                progress=false;
                for(int j=h;j>=1;--j) for(int i=j-1;i>=0;--i){
                    Profile b=swap_rows(a,i,j);
                    key.clear();b.sel.write(key,h);b.live.write(key,h);
                    if(key<best){best=key;a=b;progress=true;}
                }
            }
            cmp[best]+=w;
        }
        table=move(cmp);
    }
    Groups profiles() {
#ifndef TQ_RAW_CLUSTERS
        compress();
#endif
        Groups a;
        for(auto const& [key,w]:table) if(w){
            const int* k=key.data();
            Profile v;
            v.sel.read(k);
            v.live.read(k,h);
            assert(k==key.data()+key.size());
            v.weight=w;
            a.push_back(v);
        }
        cerr<<"weighted profiles="<<a.size()<<"\n";
        return a;
    }
};

struct Combined{
    int n=0,dim=0;
    Form t[N]{},values[1<<N]{};
    vector<Groups> blocks;
    static Form lift(const Form& z,int h,int off){
        Form r{};
        for(int j=0;j<h;++j) r[off+j]=z[j];
        return r;
    }
    void add(int k){
        Cluster c(k);
        auto v=c.profiles();
        for(auto& r:v){
            Space s;
            EACH(j,r.sel.piv){
                bool ok=s.add(lift(r.sel.row[j],c.h,dim),c.h+dim);
                assert(ok);
            }
            r.sel=s;
            for(int i=0;i<r.live.n;++i) for(auto& f:r.live.a[i]) f=lift(f,c.h,dim);
        }
        blocks.push_back(move(v));
        for(int i=0;i<k;++i) t[n+i]=lift(c.t[i],c.h,dim);
        n+=k;
        dim+=c.h;
        assert(n<=N);
    }
    static bool valid(const Live& live,const Space& s) {
        for(int i=0;i<live.n;++i) {
            auto a=live.a[i][0];
            s.reduce(a);
            if(a!=Form{}) continue;
            a=live.a[i][1];
            s.reduce(a);
            if(a==Form{}) return false;
        }
        return true;
    }
    Wide visit(int remaining,const Space& h,const Live& live){
        ++leaves;
        Wide w=sign_weight(bits(remaining));
        if(bits(h.piv)==dim) return w;
        int avail=remaining&(remaining-1);
        for(int r=avail;r;r=(r-1)&avail) {
            Space child=h;
            int b=remaining^r;
            if(!child.add(values[b],dim) || !valid(live,child)) continue;
            w+=sign_weight(bits(b))*visit(r,child,live);
        }
        return w;
    }
    Wide run(size_t a=0,const Space& sel=Space{},Live live=Live{}) {
        if(a==blocks.size()){
            ++cases;
            return visit((1<<n)-1,sel,live);
        }
        Wide result=0;
        for(const auto& r:blocks[a]){
            Space s=sel;
            EACH(j,r.sel.piv) {
                assert(!(s.piv&(1<<j)));
                s.row[j]=r.sel.row[j];
            }
            s.piv|=r.sel.piv;
            for(int i=0;i<r.live.n;++i) live.a[live.n+i]=r.live.a[i];
            live.n+=r.live.n;
            result+=r.weight*run(a+1,s,live);
            live.n-=r.live.n;
        }
        return result;
    }
    Wide compute(){
        for(int b=1;b<(1<<n);++b){
            int i=lo(b);
            for(int j=0;j<dim;++j) values[b][j]=mod(values[b^(1<<i)][j]+t[i][j]);
        }
        return run();
    }
};
}
int main(int argc,char**argv){
    init();
    Combined obj;
    int n=0;
    for(int i=1;i<argc;++i){
        int k=atoi(argv[i]);
        assert(2<=k && k<=7 && n+k<=N);
        n+=k;
        obj.add(k);
    }
    assert(argc>=2);
    Wide w=obj.compute();
    cerr<<"cases="<<cases<<" leaves="<<leaves<<" cpu="<<secs()<<"\n";
    cout<<decimal(w)<<endl;
}
