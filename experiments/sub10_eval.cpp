// Evaluate closed systems from sub10.cpp. See notes/sub10.md.
// g++ -O2 -std=c++17 -Wall -Wextra experiments/sub10_eval.cpp -o /tmp/sub10-eval
#define SUB10_LIBRARY
#include "sub10.cpp"


namespace {
using Key=vector<int>;
struct Moment {
    Wide sum=0,loss=0;
    void add(Moment z) {sum+=z.sum;loss+=z.loss;}
};
using States=map<Key,Moment>;
int last(const Form& f,int n) {
    for(int j=n-1;j>=0;--j) if(f[j]) return j;
    return -1;
}
void minus_multiple(Form& x,int t,const Form& y,int p) {
    if(t==1) {
        for(int j=0;j<p;++j) x[j]=sub(x[j],y[j]);
    } else if(t) {
        for(int j=0;j<p;++j) x[j]=sub(x[j],mul(t,y[j]));
    }
}
void normalize(Form& x,int j) {
    int scale=inv[x[j]];
    if(scale!=1) for(int i=0;i<=j;++i) x[i]=mul(scale,x[i]);
}
struct Space {
    // Rightmost pivot convention, so intersection with the first
    // k coordinates is obtained just by dropping later pivot rows.
    int piv=0;
    Form row[M]{};
    void reduce(Form& x) const {
        EACH(j,piv) if(x[j]) {
            minus_multiple(x,x[j],row[j],j);
            x[j]=0;
        }
    }
    bool add(Form x,int dim) {
        reduce(x);
        int j=last(x,dim);
        if(j<0) return false;
        normalize(x,j);
        EACH(i,piv) if(row[i][j]) {
            minus_multiple(row[i],row[i][j],x,j);
            row[i][j]=0;
        }
        piv|=1<<j;
        row[j]=x;
        return true;
    }
    bool add(const vector<Form>& rows,int dim) {
        for(auto& r:rows) if(!add(r,dim)) return false;
        return true;
    }
    bool covers(const Linear& f) const {
        for(int i=0;i<f.n;++i) {
            auto x=f.a[2][i];
            reduce(x);
            if(x!=Form{}) continue;
            x=f.a[3][i];
            reduce(x);
            if(x==Form{}) return false;
        }
        return true;
    }
    vector<Form> rows() const {
        vector<Form> v;
        EACH(j,piv) v.push_back(row[j]);
        return v;
    }
    void write(Key& k,int dim) const {
        int stay=piv&((1<<dim)-1);
        k.push_back(stay);
        EACH(j,stay) k.insert(k.end(),row[j].begin(),row[j].begin()+j);
    }
    void read(const int*& k) {
        piv=*k++;
        EACH(j,piv) {
            copy_n(k,j,row[j].begin());
            row[j][j]=1;
            k+=j;
        }
    }
};

// A block of b incidences contributes (-1)^(b-1)(b-1)! if unsplit.
// For a split, choose the part containing the least unprocessed row.
// Each nonfinal part imposes exactly one new restriction.
Wide sign_weight(int b) {return (b%2?1:-1)*fact[b-1];}
void split(int c,int mask,const Linear& f,const Space& h,Wide w,map<Key,Wide>& table) {
    Key key;
    h.write(key,f.dim);
    table[key]+=w*sign_weight(bits(mask));
    if(bits(h.piv)+1>=f.dim) return;
    int avail=mask&(mask-1);
    for(int rest=avail;rest;rest=(rest-1)&avail) {
        Space child=h;
        int part=mask^rest;
        if(child.add(f.sum(c,part),f.dim) && child.covers(f))
            split(c,rest,f,child,w*sign_weight(bits(part)),table);
    }
}
struct Option {vector<Form> rows; Wide weight;};
struct Table {
    vector<Option> opts;
    vector<Form> basis;
    int suffix=0;
    Table(int c,int mask,const Linear& f) {
        map<Key,Wide> by;
        split(c,mask,f,Space{},1,by);
        Space span;
        for(auto const& [key,w]:by) if(w) {
            const int* k=key.data();
            Space h;
            h.read(k);
            opts.push_back({h.rows(),w});
            for(auto& row:opts.back().rows) span.add(row,f.dim);
        }
        basis=span.rows();
    }
};

// Coordinate order chosen so the restrictions still available at each
// stage span an initial segment. Within each segment use echelon form.
struct Coordinates {
    Form rows[M]{};
    int column[M]{},dim=0,used=0;
    explicit Coordinates(int d):dim(d) {}
    void add(Form x) {
        for(int p=dim-1;p>=0;--p) if(x[p]) {
            if(!rows[p][p]) {
                normalize(x,p);
                rows[p]=x;
                column[p]=used++;
                return;
            }
            minus_multiple(x,x[p],rows[p],p);
            x[p]=0;
        }
    }
    Form transform(Form x) const {
        Form y{};
        for(int p=dim-1;p>=0;--p) if(x[p]) {
            assert(rows[p][p]);
            y[column[p]]=x[p];
            minus_multiple(x,x[p],rows[p],p);
        }
        return y;
    }
};
Coordinates order_tables(vector<Table>& t,int dim) {
    // Choose a short interface between the spans of processed and
    // unprocessed tables, using the number of options to break ties.
    Space past;
    int n=int(t.size());
    for(int j=0;j<n;++j) {
        array<int,3> best{1000,0,0};
        int pos=-1;
        for(int i=j;i<n;++i) {
            Space future,done=past;
            for(int z=j;z<n;++z) {
                auto& h=z==i?done:future;
                for(auto& v:t[z].basis) h.add(v,dim);
            }
            array<int,3> score{bits(future.piv)+bits(done.piv),bits(future.piv),int(t[i].opts.size())};
            if(score<best) {best=score;pos=i;}
        }
        assert(pos>=0);
        swap(t[j],t[pos]);
        for(auto& v:t[j].basis) past.add(v,dim);
    }
    Coordinates basis(dim);
    for(int i=n-1;i>=0;--i) {
        t[i].suffix=basis.used;
        for(auto& v:t[i].basis) basis.add(v);
    }
    for(int j=0;j<dim;++j) {
        Form x{};x[j]=1;
        basis.add(x);
    }
    assert(dim==basis.used);
    for(auto& table:t) for(auto& opt:table.opts) for(auto& row:opt.rows) row=basis.transform(row);
    return basis;
}

// A row becomes zero iff both coordinate forms vanish. The pair below
// represents their span in reduced right-pivot form.
using Law=array<Form,2>;
bool canonical(Law& a,int dim) {
    int x=last(a[0],dim), y=last(a[1],dim);
    if(x<y) {swap(x,y);swap(a[0],a[1]);}
    if(x<0) return false;
    normalize(a[0],x);
    if(y==x) {
        minus_multiple(a[1],a[1][x],a[0],x);
        a[1][x]=0;
        y=last(a[1],x);
    }
    if(y>=0) {
        normalize(a[1],y);
        minus_multiple(a[0],a[0][y],a[1],y);
        a[0][y]=0;
    }
    return true;
}
struct Live {
    Law a[N]{};
    int n=0;
    void write(Key& k,int dim) {
        sort(a,a+n);
        n=int(unique(a,a+n)-a);
        k.push_back(n);
        for(int i=0;i<n;++i) for(auto& f:a[i])
            k.insert(k.end(),f.begin(),f.begin()+dim);
    }
    void read(const int*& k,int dim) {
        n=*k++;
        for(int i=0;i<n;++i) for(auto& f:a[i]) {copy_n(k,dim,f.begin());k+=dim;}
    }
};
struct State {
    Space selected,need;
    Live live;
    State()=default;
    State(const Key& key,int dim) {
        const int* k=key.data();
        selected.read(k);
        live.read(k,dim);
        need.read(k);
        assert(k==key.data()+key.size());
    }
};
struct Leaving {
    Form line;    // Outside projection of the first form, normalized.
    Form offset;  // The part of the first form still inside.
    Form second;  // The second form, already inside.
};

uint64_t attempts=0, peak=0;
void transition(const State& z,const Option& opt,int dim,int next,Moment w,bool correction,States& out) {
    ++attempts;
    Space h=z.selected;
    if(!h.add(opt.rows,dim)) return;
    Space need;
    EACH(j,z.need.piv) {
        auto x=z.need.row[j];
        h.reduce(x);
        if(last(x,dim)>=next) return;
        need.add(x,next);
    }
    Live live;
    Leaving outside[N];
    int count=0;
    for(int i=0;i<z.live.n;++i) {
        auto a=z.live.a[i];
        h.reduce(a[0]); h.reduce(a[1]);
        if(!canonical(a,dim)) return;
        if(last(a[0],dim)<next) live.a[live.n++]=a;
        else if(correction && w.sum && last(a[1],dim)<next) {
            auto& y=outside[count++];
            y.line=y.offset=a[0];
            fill_n(y.line.begin(),next,0);
            fill(y.offset.begin()+next,y.offset.end(),0);
            y.second=a[1];
        }
    }
    Key prefix;
    h.write(prefix,next);
    live.write(prefix,next);
    auto add=[&](const Space& require,Moment value) {
        size_t base=prefix.size();
        require.write(prefix,next);
        out[prefix].add(value);
        prefix.resize(base);
    };
    w.sum*=opt.weight;
    w.loss*=opt.weight;
    add(need,w);
    // Row-zero sets of codimension one contribute to the first loss.
    // Rows leaving with two independent outside forms can never count.
    // When the outside span is a line, combine only rows with identical
    // such lines, using inclusion-exclusion for coincident hyperplanes.
    if(count) {
        assert(!need.piv && w.sum);
        int left=(1<<count)-1;
        while(left) {
            int first=lo(left),part=0;
            EACH(j,left) if(outside[j].line==outside[first].line) part|=1<<j;
            left^=part;
            for(int t=part;t;t=(t-1)&part) {
                Space req;
                int f=lo(t);
                EACH(i,t) {
                    req.add(outside[i].second,next);
                    if(i!=f) {
                        Form x{};
                        for(int k=0;k<next;++k) x[k]=sub(outside[i].offset[k],outside[f].offset[k]);
                        req.add(x,next);
                    }
                }
                add(req,{0,bits(t)%2?w.sum:-w.sum});
            }
        }
    }
}

[[maybe_unused]] Moment evaluate(const Diagram& g,int d,bool correction) {
    Linear f(g,true);
    assert(excess(g.n,g.edges()-f.dim)==d);
    if(!Space{}.covers(f)) return {};
    vector<Table> tables;
    Wide scale=1;
    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>=2) {
        Table t(c,g.b[c][i],f);
        if(t.opts.empty()) return {};
        if(t.opts.size()==1 && t.opts[0].rows.empty()) scale*=t.opts[0].weight;
        else tables.push_back(move(t));
    }
    auto basis=order_tables(tables,f.dim);
    State initial;
    initial.live.n=g.n;
    for(int i=0;i<g.n;++i)
        for(int k=0;k<2;++k) initial.live.a[i][k]=basis.transform(f.a[2+k][i]);
    int dim=f.dim;
    States states;
    int width=0;
    if(!tables.empty()) {
        // The first table's suffix may overlap its own basis.
        for(auto const& t:tables) for(auto const& o:t.opts) for(auto& r:o.rows)
            width=max(width,last(r,dim)+1);
    }
    transition(initial,Option{{},scale},dim,width,{1,0},correction,states);
    dim=width;
    for(auto const& table:tables) {
        States next;
        for(auto const& [key,w]:states) if(w.sum || w.loss) {
            State z(key,dim);
            for(auto const& o:table.opts) transition(z,o,dim,table.suffix,w,correction,next);
        }
        states=move(next);
        peak=max(peak,uint64_t(states.size()));
        dim=table.suffix;
    }
    assert(!dim && states.size()<=1);
    return states.empty()?Moment{}:states.begin()->second;
}
#ifdef SUB10_REFERENCE
// Slower independent accumulation over block choices. This keeps every
// coordinate to the end and counts projective row directions directly.
Moment reference(const Diagram& g,bool correction) {
    Linear f(g,true);
    if(!Space{}.covers(f)) return {};
    vector<Table> tables;
    for(int c=0;c<4;++c) EACH(i,g.reps(c)) if(bits(g.b[c][i])>1)
        tables.emplace_back(c,g.b[c][i],f);
    sort(tables.begin(),tables.end(),[](const Table& a,const Table& b) {
        return a.opts.size()<b.opts.size();
    });
    Moment result;
    auto visit=[&](auto&& self,int pos,const Space& selected,Wide w)->void {
        if(pos<int(tables.size())) {
            for(auto const& z:tables[pos].opts) {
                if(z.rows.empty()) self(self,pos+1,selected,w*z.weight);
                else if(bits(selected.piv)+int(z.rows.size())<f.dim) {
                    Space h=selected;
                    if(h.add(z.rows,f.dim) && h.covers(f)) self(self,pos+1,h,w*z.weight);
                }
            }
            return;
        }
        result.sum+=w;
        if(!correction) return;
        Form planes[N];
        int count=0;
        for(int v=0;v<g.n;++v) {
            auto s=f.a[2][v],d=f.a[3][v];
            selected.reduce(s);selected.reduce(d);
            if(s==Form{}) swap(s,d);
            assert(s!=Form{});
            normalize(s,last(s,f.dim));
            if(d!=Form{}) {
                normalize(d,last(d,f.dim));
                if(d!=s) continue;
            }
            if(find(planes,planes+count,s)==planes+count) planes[count++]=s;
        }
        result.loss+=count*w;
    };
    visit(visit,0,Space{},1);
    return result;
}
#endif
} // namespace

// Input is the complete closure list. The optional argument skips an
// initial segment of the sorted records for exact chunked evaluation.
#ifndef TQ_EVAL_LIBRARY
int main(int argc,char** argv) {
    init();
    int first=argc>1?atoi(argv[1]):0;
    int end=argc>2?atoi(argv[2]):100000000;
    vector<Weighted> list;
    vector<int> delta;
    int n,d,count;
    while(cin>>n>>d>>count) {
        Diagram g(n);
        for(int c=0;c<4;++c) for(int i=0;i<n;++i) cin>>g.b[c][i];
        assert(cin && 2<=n && n<=N && 0<=d && d<=3);
        list.push_back({g,count});delta.push_back(d);
    }
    assert(!list.empty());
    vector<int> order(list.size());
    iota(order.begin(),order.end(),0);
    auto dim=[&](int i){return list[i].g.edges()-(3*list[i].g.n-2+delta[i])/2;};
    stable_sort(order.begin(),order.end(),[&](int i,int j){return dim(i)<dim(j);});
    int high=min(end,int(list.size()));
    Wide sum[4]{},loss[4]{};
    for(int k=first;k<high;++k) {
        int i=order[k];
        auto const& w=list[i];
        auto start=secs();
        auto result=evaluate(w.g,delta[i],delta[i]<2);
#ifdef SUB10_REFERENCE
        if(delta[i]<2 || dim(i)<=7) {
            auto slow=reference(w.g,delta[i]<2);
            assert(result.sum==slow.sum && result.loss==slow.loss);
        }
#endif
        Wide a=result.sum*w.count,b=result.loss*w.count;
        sum[delta[i]]+=a;loss[delta[i]]+=b;
        cout<<k<<' '<<delta[i]<<' '<<decimal(a)<<' '<<decimal(b)<<'\n';
        if((k+1)%200==0 || k+1==high || secs()-start>0.2 || dim(i)>=10) {
            cout.flush();
            cerr<<"processed="<<k+1<<" of "<<high<<" dim="<<dim(i)<<" tested="<<attempts
                <<" peak="<<peak<<" cpu="<<secs()<<"s\n";
        }
    }
    n=list[0].g.n;
    for(int j=n%2;j<=3;j+=2) cerr<<"d="<<j<<" sum="<<decimal(sum[j])<<" loss="<<decimal(loss[j])<<"\n";
    cerr<<"m="<<n<<" subleading="<<decimal(sum[n%2+2]-loss[n%2])<<"\n";
}
#endif
