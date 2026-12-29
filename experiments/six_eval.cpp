// Evaluate the leading degrees of the connected contribution of each closure.
// A pair of subspaces keeps track of the rank of a refinement and the
// rank of its extra row-zero conditions. See notes/six.md.
#define TQ_EVAL_LIBRARY
#include "sub10_eval.cpp"
#include <unordered_map>

namespace {
using Series=array<Wide,3>;
struct Stats {
    uint64_t changes=0, peak=0, transitions=0;
    int width=0;
};
Stats stats;

struct Hash {
    size_t operator()(Key const& k) const {
        uint64_t h=1234567;
        for(int i:k) h=h*1000003u+unsigned(i);
        return h;
    }
};
using PairStates=unordered_map<Key,Series,Hash>;

struct Step {
    vector<Option> opts;
    vector<Form> basis;
    bool zero;
    int suffix=0;
    explicit Step(Table&& t):opts(move(t.opts)),basis(move(t.basis)),zero(false){}
    explicit Step(const Space& s):basis(s.rows()),zero(true) {
        opts.push_back({{},1});
        opts.push_back({basis,-1});
    }
};

int rank(const Space& a){return bits(a.piv);}
bool contains(const Space& h,const Space& k) {
    EACH(i,k.piv) {
        Form v=k.row[i];
        h.reduce(v);
        if(v!=Form{}) return false;
    }
    return true;
}

// Order commands to limit the dimension of the intersection of the
// constrained spans on either side of each cut in the calculation.
int plan(vector<Step>& t,int dim) {
    Space past;
    int n=int(t.size());
    for(int j=0;j<n;++j) {
        int pick=-1;
        array<int,4> best{1000,0,0,0};
        for(int i=j;i<n;++i) {
            Space future,done=past;
            for(int z=j;z<n;++z) {
                auto& h=z==i?done:future;
                for(auto& v:t[z].basis) h.add(v,dim);
            }
            array<int,4> score{
                rank(future)+rank(done), rank(future), -int(t[i].zero), int(t[i].opts.size())
            };
            if(score<best){best=score;pick=i;}
        }
        assert(pick>=0);
        swap(t[j],t[pick]);
        for(auto& v:t[j].basis) past.add(v,dim);
    }
    Coordinates change(dim);
    for(int i=n-1;i>=0;--i){
        t[i].suffix=change.used;
        for(auto& v:t[i].basis) change.add(v);
    }
    int used=change.used;
    for(auto& step:t) for(auto& opt:step.opts) for(auto& v:opt.rows)
        v=change.transform(v);
    return used;
}

Series run_pair(const Diagram& g,int d,int order) {
    assert(0<=order && order<=2);
    Linear f(g,true);
    assert(excess(g.n,g.edges()-f.dim)==d);
    if(!Space{}.covers(f)) return {};
    vector<Step> steps;
    Wide scale=1;
    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>=2){
        Table t(c,g.b[c][i],f);
        if(t.opts.empty()) return {};
        if(t.opts.size()==1 && t.opts[0].rows.empty()) scale*=t.opts[0].weight;
        else steps.emplace_back(move(t));
    }
    vector<Space> rows;
    for(int i=0;i<g.n;++i) {
        Space a;
        a.add(f.a[2][i],f.dim);
        a.add(f.a[3][i],f.dim);
        assert(a.piv);
        bool seen=false;
        for(auto& v:rows) if(contains(a,v)){seen=true;break;}
        if(seen) continue;
        rows.erase(remove_if(rows.begin(),rows.end(),[&](const Space& v){return contains(v,a);}),rows.end());
        rows.push_back(a);
    }
    for(auto const& v:rows) steps.emplace_back(v);
    int dim=plan(steps,f.dim);
    PairStates states;
    states[Key{0,0}]={scale,0,0};
    Key key;
    for(auto const& t:steps){
        PairStates next;
        int outside=((1<<dim)-1)^((1<<t.suffix)-1);
        for(auto const& [pair,w]:states){
            int start=0;
            while(start<=order && w[start]==0) ++start;
            if(start>order) continue;
            const int* k=pair.data();
            Space a,b;
            a.read(k); b.read(k);
            assert(k==pair.data()+pair.size());
            for(auto const& o:t.opts){
                ++stats.transitions;
                Space h=a,j=b;
                if(!t.zero && !h.add(o.rows,dim)) continue;
                for(auto& v:o.rows) j.add(v,dim);
                int delta=bits(j.piv&outside)-bits(h.piv&outside);
                assert(delta>=0);
                if(start+delta>order) continue;
                key.clear();
                h.write(key,t.suffix); j.write(key,t.suffix);
                auto& value=next[key];
                for(int l=start;l+delta<=order;++l) value[l+delta]+=o.weight*w[l];
                ++stats.changes;
            }
        }
        states=move(next); dim=t.suffix;
        stats.peak=max(stats.peak,uint64_t(states.size()));
    }
    assert(dim==0 && states.size()<=1);
    return states.empty()?Series{}:states.begin()->second;
}


// Small dimensions are convenient for direct evaluation. The coefficient
// of the codimension-two condition is the number of different forbidden
// hyperplanes through that plane minus one, over each codimension-two flat.
Series direct(const Diagram& g,int d,int order) {
    Linear f(g,true);
    assert(excess(g.n,g.edges()-f.dim)==d);
    if(!Space{}.covers(f)) return {};
    vector<Table> tables;
    Wide scale=1;
    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>1){
        Table t(c,g.b[c][i],f);
        if(t.opts.empty()) return {};
        if(t.opts.size()==1 && t.opts[0].rows.empty()) scale*=t.opts[0].weight;
        else tables.push_back(move(t));
    }
    sort(tables.begin(),tables.end(),[](auto const& x,auto const& y){return x.opts.size()<y.opts.size();});
    Series ans{};
    auto visit=[&](auto&& self,int pos,const Space& a,Wide w)->void{
        if(pos<int(tables.size())){
            for(auto const& o:tables[pos].opts){
                ++stats.transitions;
                if(o.rows.empty()) self(self,pos+1,a,o.weight*w);
                else if(rank(a)+int(o.rows.size())<f.dim){
                    Space h=a;
                    if(h.add(o.rows,f.dim) && h.covers(f)) self(self,pos+1,h,o.weight*w);
                }
            }
            return;
        }
        ++stats.changes;
        ans[0]+=w;
        if(!order) return;
        array<Form,N> lines;
        int k=0;
        array<Law,N*(N+1)/2> planes;
        int m=0;
        auto record_plane=[&](Law r) {
            if(find(planes.begin(),planes.begin()+m,r)==planes.begin()+m){
                assert(m<int(planes.size()));
                planes[m++]=r;
            }
        };
        for(int i=0;i<g.n;++i){
            Law v{f.a[2][i],f.a[3][i]};
            a.reduce(v[0]); a.reduce(v[1]);
            bool ok=canonical(v,f.dim);
            assert(ok);
            if(v[1]==Form{}){
                if(find(lines.begin(),lines.begin()+k,v[0])==lines.begin()+k) lines[k++]=v[0];
            } else if(order>=2) record_plane(v);
        }
        ans[1]-=w*k;
        if(order<2) return;
        for(int i=0;i<k;++i) for(int j=0;j<i;++j){
            Law r{lines[i],lines[j]};
            bool ok=canonical(r,f.dim);
            assert(ok && r[1]!=Form{});
            record_plane(r);
        }
        for(int i=0;i<m;++i){
            int val=-1;
            auto& r=planes[i];
            int x=last(r[0],f.dim), y=last(r[1],f.dim);
            for(int j=0;j<k;++j){
                auto v=lines[j];
                if(v[x]){minus_multiple(v,v[x],r[0],x);v[x]=0;}
                if(v[y]){minus_multiple(v,v[y],r[1],y);v[y]=0;}
                val+=(v==Form{});
            }
            ans[2]+=w*val;
        }
    };
    visit(visit,0,Space{},scale);
    return ans;
}
struct Input {Diagram g;int d, count, dim;};
}
int main(int argc,char** argv){
    init();
    int first=argc>1?atoi(argv[1]):0;
    int last=argc>2?atoi(argv[2]):100000000;
    int cutoff=argc>3?atoi(argv[3]):6;
    int cross=argc>4?atoi(argv[4]):0;
    int n,d,c,maxd=0;
    vector<Input> data;
    while(cin>>n>>d>>c){
        assert(n>=2 && n<=N && d>=0 && d<=5 && d%2==n%2 && c>0);
        Diagram g(n);
        for(auto& color:g.b) for(int v=0;v<n;++v) cin>>color[v];
        assert(cin && (data.empty()||n==data[0].g.n));
        int dim=g.edges()-(3*n+d-2)/2;
        assert(dim>=1);
        maxd=max(d,maxd);
        data.push_back({g,d,c,dim});
    }
    assert(!data.empty());
    if(argc>5) maxd=atoi(argv[5]);
    stable_sort(data.begin(),data.end(),[](auto& a,auto& b){return a.dim<b.dim;});
    last=min(last,int(data.size()));
    Series total[6]{};
    for(int i=first;i<last;++i){
        auto& z=data[i];
        if(argc>6 && z.d==maxd && z.dim>=atoi(argv[6])) continue;
        int order=(maxd-z.d)/2;
        assert(0<=order && order<=2);
        auto start=secs();
        Series ans{};
        if(z.dim<=cutoff) ans=direct(z.g,z.d,order);
        else if(order==2 || cutoff<0) ans=run_pair(z.g,z.d,order);
        else {
            // The first-order solver in sub10_eval.cpp avoids carrying
            // a second subspace when a full quadratic term isn't needed.
            Moment a=evaluate(z.g,z.d,order==1);
            ans={a.sum,-a.loss,0};
        }
        if(cross && z.dim<=cross){
            Series alt=z.dim>cutoff?direct(z.g,z.d,order):run_pair(z.g,z.d,order);
            assert(ans==alt);
        }
        cout<<i<<' '<<z.d<<' '<<z.dim;
        for(int j=0;j<3;++j){
            auto value=z.count*ans[j];
            total[z.d][j]+=value;
            cout<<' '<<decimal(value);
        }
        cout<<'\n';
        if((i+1)%500==0 || i+1==last || secs()-start>0.25 || z.dim>=11){
            cout.flush();
            cerr<<i+1<<"/"<<last<<" dim="<<z.dim<<" transitions="<<stats.transitions
                <<" peak="<<max(stats.peak,peak)<<" substeps="<<attempts<<" cpu="<<secs()<<"\n";
        }
    }
    for(int j=n%2;j<=maxd;j+=2) {
        Wide sum=0;
        cerr<<"d="<<j<<" parts";
        for(int i=0;2*i<=j;++i) {
            sum+=total[j-2*i][i];
            cerr<<" "<<decimal(total[j-2*i][i]);
        }
        cerr<<" coefficient="<<decimal(sum)<<"\n";
    }
}

