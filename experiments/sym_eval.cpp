// Leading contribution of large closed systems on at most ten rows.
// Fold states by swaps of coincident points. See notes/six.md.
#define TQ_EVAL_LIBRARY
#include "sub10_eval.cpp"
#include <unordered_map>

namespace {
struct VecHash {
    size_t operator()(const Key& k) const {
        uint64_t z=1079;
        for(auto i:k) z=z*1000003+unsigned(i);
        return z;
    }
};
using Layer=unordered_map<Key,Wide,VecHash>;
uint64_t changes=0,max_layer=0,moves=0;
bool debug=false;

struct Exchange {
    Form dual[2]{},dir[2]{};
    void apply(Form& x,int dim) const{
        int coeff[2]{};
        for(int k=0;k<2;++k){
            int64_t s=0;
            for(int j=0;j<dim;++j) s+=int64_t(x[j])*dual[k][j];
            coeff[k]=int(s%P);
        }
        for(int k=0;k<2;++k) if(coeff[k]) minus_multiple(x,coeff[k],dir[k],dim);
    }
    Exchange(int dim,const Live& orig,int u,int v) {
        // Solve the two evaluation equations on the stress basis.
        Form row[M]{},rhs[2]{};
        int piv=0;
        for(int i=0;i<orig.n;++i) for(int k=0;k<2;++k){
            auto x=orig.a[i][k];
            int val[2]{};
            val[k]=(i==u?1:i==v?P-1:0);
            for(int j=dim-1;j>=0;--j) if(x[j]){
                if(!(piv&(1<<j))){
                    piv|=1<<j;
                    for(int a=0;a<2;++a) rhs[a][j]=mul(val[a],inv[x[j]]);
                    normalize(x,j);
                    row[j]=x;
                    break;
                }
                for(int a=0;a<2;++a) val[a]=sub(val[a],mul(rhs[a][j],x[j]));
                minus_multiple(x,x[j],row[j],j);
            }
        }
        assert(bits(piv)==dim);
        for(int k=0;k<2;++k) for(int j=0;j<dim;++j) {
            dir[k][j]=sub(orig.a[u][k][j],orig.a[v][k][j]);
            dual[k][j]=rhs[k][j];
            for(int l=0;l<j;++l) dual[k][j]=sub(dual[k][j],mul(row[j][l],dual[k][l]));
        }
        for(int i=0;i<orig.n;++i) for(int k=0;k<2;++k) {
            Form x=orig.a[i][k];apply(x,dim);
            assert(x==orig.a[i==u?v:i==v?u:i][k]);
        }
    }
};
struct Summary {
    Space sel;
    Live live;
    void read(const Key& key,int dim){
        const int* k=key.data();
        sel.read(k);live.read(k,dim);
        assert(k==key.data()+key.size());
    }
    void write(Key& key,int dim){
        key.clear();sel.write(key,dim);live.write(key,dim);
    }
    Summary rename(const Exchange& g,int dim) const {
        ++moves;
        Summary v;
        EACH(j,sel.piv){
            Form x=sel.row[j];g.apply(x,dim);
            bool ok=v.sel.add(x,dim);assert(ok);
        }
        for(int i=0;i<live.n;++i){
            auto& a=v.live.a[v.live.n++];
            a=live.a[i];
            for(auto& x:a) {
                g.apply(x,dim); v.sel.reduce(x);
            }
            bool ok=canonical(a,dim);assert(ok);
        }
        return v;
    }
    void compress(Key& key,const vector<Exchange>& gens,int dim) {
        // Any strictly decreasing sequence ends. We do not require a
        // unique representative for every orbit.
        Key alt;
        for(bool found=true;found;){
            found=false;
            for(auto& op:gens) {
                Summary b=rename(op,dim);b.write(alt,dim);
                if(alt<key) {key.swap(alt);*this=b;found=true;}
            }
        }
    }
    bool viable(const Space& s) const {
        for(int j=0;j<live.n;++j){
            auto f=live.a[j][0];
            s.reduce(f);
            if(f!=Form{}) continue;
            f=live.a[j][1];
            s.reduce(f);
            if(f==Form{}) return false;
        }
        return true;
    }
    bool move(const Option& o,int dim,int next,Key& dest) const {
        ++changes;
        Space s=sel;
        if(!s.add(o.rows,dim)) return false;
        if(!next) {dest.clear();return viable(s);}
        Live inner;
        for(int j=0;j<live.n;++j){
            auto a=live.a[j];
            for(auto& f:a) s.reduce(f);
            if(last(a[0],dim)>=next || last(a[1],dim)>=next) continue;
            if(!canonical(a,next)) return false;
            inner.a[inner.n++]=a;
        }
        dest.clear();s.write(dest,next);inner.write(dest,next);return true;
    }
};

Wide symmetric(const Diagram& g,int d,int threshold) {
    Linear f(g,true);
    assert(excess(g.n,g.edges()-f.dim)==d);
    if(!Space{}.covers(f)) return 0;
    vector<Table> tables;
    Wide scale=1;
    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>=2) {
        Table t(c,g.b[c][i],f);
        if(t.opts.empty()) return 0;
        if(t.opts.size()==1 && t.opts[0].rows.empty()) scale*=t.opts[0].weight;
        else tables.push_back(move(t));
    }
    if(tables.empty()) return scale;
    Coordinates basis=order_tables(tables,f.dim);
    Summary start;
    start.live.n=g.n;
    for(int i=0;i<g.n;++i) for(int k=0;k<2;++k)
        start.live.a[i][k]=basis.transform(f.a[2+k][i]);
    vector<Exchange> ops;
    for(int v=0;v<g.n;++v){
        int same=g.b[0][v]&g.b[1][v]&g.b[2][v]&g.b[3][v];
        if(bits(same)<threshold) continue;
        EACH(u,same&((1<<v)-1)) ops.emplace_back(f.dim,start.live,u,v);
    }
    int width=0;
    for(auto const& t:tables) for(auto const& o:t.opts) for(auto& x:o.rows)
        width=max(width,last(x,f.dim)+1);
    Key key;
    bool ok=start.move(Option{{},1},f.dim,width,key);assert(ok && width>0);
    Layer states;
    states[key]=scale;
    int dim=width;
    for(size_t k=0;k<tables.size();++k){
        auto& t=tables[k];
        int next=t.suffix;
        if(debug) cerr<<" "<<dim<<" -> "<<next<<" "<<states.size()<<"x"<<t.opts.size()
                     <<" cpu="<<secs()<<" ";
        Layer temp;
        Wide result=0;
        for(const auto& [s,w]:states) if(w) {
            Summary z;
            z.read(s,dim);
            for(auto const& o:t.opts) if(z.move(o,dim,next,key)) {
                if(!next) result+=o.weight*w;
                else temp[key]+=w*o.weight;
            }
        }
        if(!next) {
            if(debug) cerr<<"done cpu="<<secs()<<"\n";
            assert(k+1==tables.size());
            return result;
        }
        if(debug) cerr<<"raw="<<temp.size()<<" cpu="<<secs()<<"\n";
        max_layer=max(max_layer,uint64_t(temp.size()));
        states.clear();
        // Right-pivot coordinates make the remaining spans initial
        // segments. Check that each row swap preserves this segment.
        for(auto& op:ops) for(int j=0;j<next;++j){
            Form y{};y[j]=1;
            op.apply(y,f.dim);
            assert(last(y,f.dim)<next);
            op.apply(y,next);
            assert(y[j]==1 && last(y,next)==j);
        }
        if(ops.empty() || temp.size()<6 ||
            (k+2==tables.size() && tables.back().opts.size()<40)) states=move(temp);
        else {
            for(auto const& [s,w]:temp) if(w){
                Summary z;
                z.read(s,next);
                key=s;z.compress(key,ops,next);states[key]+=w;
            }
        }
        dim=next;
    }
    abort();
}
struct Row {Diagram g;int d,mult,dim;};
}
int main(int argc,char**argv) {
    init();
    int from=argc>1?atoi(argv[1]):0,until=argc>2?atoi(argv[2]):1000000000;
    int threshold=argc>3?atoi(argv[3]):3;
    int min_dim=argc>4?atoi(argv[4]):0;
    debug=argc>5 && atoi(argv[5])!=0;
    int n,d,count,top=0;
    vector<Row> a;
    while(cin>>n>>d>>count){
        assert(n>=2 && n<=N && d>=0 && d<=5 && d%2==n%2);
        Diagram g(n);
        for(auto& col:g.b) for(int i=0;i<n;++i) cin>>col[i];
        assert(cin);
        a.push_back({g,d,count,g.edges()-(3*n-2+d)/2});
        top=max(top,d);
    }
    stable_sort(a.begin(),a.end(),[](const Row& x,const Row& y){return x.dim<y.dim;});
    for(int i=from;i<until && i<int(a.size());++i){
        auto& z=a[i];
        if(z.d!=top || z.dim<min_dim) continue;
        if(argc>6 && z.dim==14 && atoi(argv[6])) {
            bool collinear=false;
            for(int c=0;c<4;++c) collinear|=(z.g.b[c][0]==(1<<n)-1);
            if(collinear) continue;
        }
        if(debug) cerr<<"start="<<i<<"\n";
        double start=secs();
        Wide total=symmetric(z.g,z.d,threshold)*z.mult;
        cout<<i<<' '<<z.d<<' '<<z.dim<<' '<<decimal(total)<<" 0 0\n";
        if((i+1)%500==0 || secs()-start>0.1 || z.dim>=10){
            cout.flush();
            cerr<<"end="<<i+1<<" calls="<<changes<<" actions="<<moves<<" peak="<<max_layer
                <<" cpu="<<secs()<<"\n";
        }
    }
}
