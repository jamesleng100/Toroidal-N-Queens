// Sum rank-preserving refinements of closed systems for one rank.
// sub12-eval rows excess work-directory [min-dim max-dim [start end]]
#include "sub12_common.hpp"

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
    Table()=default;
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
// If two rows are coincident, swapping them preserves every whole
// block. Its action on the dual is a rank-two perturbation. Compute
// the coefficients using a stress supported on the two rows, with
// opposite S or D entries. This symmetry can merge selected states
// even after some earlier orbits have already been combined.
struct Swap {
    Law test{},delta{};
    Swap(const Linear& f,const Coordinates& basis,int u,int v) {
        for(int c=0;c<2;++c) {
            Form x{};
            for(int k=0;k<f.dim;++k) x[k]=sub(f.a[c+2][v][k],f.a[c+2][u][k]);
            delta[c]=basis.transform(x);
        }
        for(int p=0;p<f.dim;++p) {
            int j=basis.column[p];
            for(int k=0;k<f.dim;++k) {
                int w=f.free_index[k],a=basis.rows[p][k],c=w%2;
                if(w/2==u) test[c][j]=(test[c][j]+a)%P;
                if(w/2==v) test[c][j]=sub(test[c][j],a);
            }
        }
        for(int i=0;i<f.n;++i) for(int c=2;c<4;++c) {
            int j=i==u?v:i==v?u:i;
            assert(apply(basis.transform(f.a[c][i]),f.dim)==basis.transform(f.a[c][j]));
        }
    }
    Form apply(Form x,int dim) const {
        int64_t a=0,b=0;
        for(int k=0;k<dim;++k) {
            a+=int64_t(test[0][k])*x[k];
            b+=int64_t(test[1][k])*x[k];
        }
        a%=P;b%=P;
        if(a||b) for(int k=0;k<dim;++k) x[k]=(x[k]+a*delta[0][k]+b*delta[1][k])%P;
        return x;
    }
    void image(Key& key,const State& z,int dim) const {
        Space h;
        EACH(j,z.selected.piv) {
            bool ok=h.add(apply(z.selected.row[j],dim),dim);
            assert(ok);
        }
        h.write(key,dim);
        Live l;
        for(int j=0;j<z.live.n;++j) {
            auto& a=l.a[l.n++];
            for(int c=0;c<2;++c) {
                a[c]=apply(z.live.a[j][c],dim);
                h.reduce(a[c]);
            }
            bool ok=canonical(a,dim);
            assert(ok);
        }
        l.write(key,dim);
        assert(!z.need.piv);
        key.push_back(0);
    }
};
vector<Swap> symmetries(const Diagram& g,const Linear& f,const Coordinates& basis) {
    vector<Swap> group;
    for(int u=0;u<g.n;++u) {
        int others=g.b[0][u]&g.b[1][u]&g.b[2][u]&g.b[3][u]&((1<<u)-1);
        EACH(v,others) group.emplace_back(f,basis,u,v);
    }
    return group;
}
void compress(States& states,const vector<Swap>& swaps,int dim) {
    if(swaps.empty()) return;
    Key image;
    for(auto it=states.rbegin();it!=states.rend();++it) {
        auto& w=it->second;
        if(!w.sum) continue;
        State z(it->first,dim);
        for(auto& s:swaps) {
            image.clear();
            s.image(image,z,dim);
            if(image>=it->first) continue;
            auto pos=states.find(image);
            if(pos==states.end()) continue;
            pos->second.add(w);
            w={};
            break;
        }
    }
    for(auto it=states.begin();it!=states.end();) {
        if(it->second.sum) ++it;
        else it=states.erase(it);
    }
}

struct Leaving {
    Form line;    // Outside projection of the first form, normalized.
    Form offset;  // The part of the first form still inside.
    Form second;  // The second form, already inside.
};

uint64_t attempts=0, peak=0;
// Last table, weight only. There is one possible output state.
bool final_choice(const State& z,const Option& opt,int dim) {
    ++attempts;
    if(opt.rows.empty()) return true;
    if(z.live.n && bits(z.selected.piv)+int(opt.rows.size())>=dim) return false;
    Space h=z.selected;
    if(!h.add(opt.rows,dim)) return false;
    for(int i=0;i<z.live.n;++i) {
        auto a=z.live.a[i];
        h.reduce(a[0]);
        if(a[0]!=Form{}) continue;
        h.reduce(a[1]);
        if(a[1]==Form{}) return false;
    }
    return true;
}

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
    vector<Swap> swaps;
    if(!correction && dim>=7) swaps=symmetries(g,f,basis);
    for(auto const& table:tables) {
        if(!correction && states.size()>=24 && table.opts.size()>4) compress(states,swaps,dim);
#ifdef SUB12_TRACE
        cerr<<"table dim="<<dim<<" suffix="<<table.suffix<<" states="<<states.size()
            <<" opts="<<table.opts.size()<<" cpu="<<secs()<<"s\n";
#endif
        if(!correction && !table.suffix) {
            Moment sum;
            for(auto const& [key,w]:states) if(w.sum) {
                State z(key,dim);
                assert(!z.need.piv && !w.loss);
                for(auto const& o:table.opts) if(final_choice(z,o,dim))
                    sum.sum+=w.sum*o.weight;
            }
            return sum;
        }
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
#ifdef SUB12_REFERENCE
// In a tree of coincident row groups, the factors of the stress are
// independent. Local sign changes in a block can be chosen separately
// across blocks. The incidence tree supplies consistent global signs.
struct PairTree {
    bool active=false;
    int owner[M]{};
    PairTree(const Diagram& g,const Linear& f) {
        if(f.dim<8) return;
        int parts=0,large=0,root[N]{};
        for(int i=0;i<g.n;++i) {
            int B=g.b[0][i]&g.b[1][i]&g.b[2][i]&g.b[3][i];
            if(bits(B)<2) return;
            root[i]=lo(B);
            if(i==root[i]) {++parts;large+=bits(B)>2;}
        }
        if(large>1 || g.edges()-4*(g.n-parts)!=parts-1) return;
        active=true;
        for(int k=0;k<f.dim;++k) {
            owner[k]=root[f.free_index[k]/2];
            for(int c=0;c<4;++c) for(int i=0;i<g.n;++i)
                if(f.a[c][i][k]) assert(owner[k]==root[i]);
        }
    }
    void reduce(Table& t,int dim) const {
        if(!active || t.opts.size()<=2) return;
        map<Key,size_t> seen;
        vector<Option> smaller;
        for(auto& option:t.opts) {
            int id[N],flip[N]{};
            for(int i=0;i<N;++i) id[i]=i;
            // Echelon rows keep their pivots after changing signs of
            // columns and restoring the pivot to one. Fix relative
            // signs greedily on a forest of nonzero coefficients.
            Key key;
            for(auto& x:option.rows) {
                int p=last(x,dim),a=owner[p];
                for(int j=0;j<p;++j) if(x[j]) {
                    int b=owner[j];
                    if(id[a]!=id[b]) {
                        int change=flip[a]^flip[b]^(x[j]>P/2),old=id[b];
                        for(int v=0;v<N;++v) if(id[v]==old) {
                            flip[v]^=change;id[v]=id[a];
                        }
                    }
                    if(flip[a]^flip[b]) x[j]=P-x[j];
                }
                key.insert(key.end(),x.begin(),x.begin()+dim);
            }
            auto [it,fresh]=seen.emplace(move(key),smaller.size());
            if(fresh) smaller.push_back(move(option));
            else smaller[it->second].weight+=option.weight;
        }
        t.opts=move(smaller);
    }
};
#endif

// Slower independent accumulation over block choices. This keeps every
// coordinate to the end and counts projective row directions directly.
Moment reference(const Diagram& g,bool correction) {
    Linear f(g,true);
    if(!Space{}.covers(f)) return {};
    if(f.dim==1) {
        Wide weight=1;
        for(int c=0;c<4;++c) EACH(i,g.reps(c)) weight*=sign_weight(bits(g.b[c][i]));
        return {weight,correction?weight:0};
    }
    vector<Table> tables;
    Colors private_blocks{};
#ifdef SUB12_REFERENCE
    PairTree tree(g,f);
    // For the direct check, a twin pair with three private color blocks
    // has no split (weight -1) or one private split (three equivalent
    // choices of weight +1). Pairs at the same remaining block permute.
    if(f.dim>7) {
        map<pair<int,int>,vector<Form>> leaves;
        for(int i=0;i<g.n;++i) {
            int pair=g.b[0][i]&g.b[1][i]&g.b[2][i]&g.b[3][i];
            if(bits(pair)!=2 || i!=lo(pair)) continue;
            int c=-1,count=0;
            for(int j=0;j<4;++j) if(g.b[j][i]!=pair) {c=j;++count;}
            if(tree.active && count==2) {
                // Two private colors. The two single splits differ by
                // nonzero rescalings on disjoint branches of the tree.
                Table t;
                t.opts.push_back({{},1});
                int first=0;
                for(int j=0;j<4;++j) if(g.b[j][i]==pair) {
                    private_blocks[j]|=1<<i;
                    first=j;
                }
                t.opts.push_back({{f.a[first][i]},-2});
                tables.push_back(move(t));
                continue;
            }
            if(count!=1) continue;
            for(int j=0;j<4;++j) if(j!=c) private_blocks[j]|=1<<i;
            leaves[{c,g.b[c][i]}].push_back(f.a[(c+1)%4][i]);
        }
        for(auto const& entry:leaves) {
            Table t;
            auto const& v=entry.second;
            int m=int(v.size());
            Wide power=1;
            for(int k=0;k<=m;++k) {
                Wide w=power*fact[m]/fact[k]/fact[m-k];
                t.opts.push_back({vector<Form>(v.begin(),v.begin()+k),((m-k)%2)?-w:w});
                power*=3;
            }
            tables.push_back(move(t));
        }
    }
#endif
    for(int c=0;c<4;++c) EACH(i,g.reps(c)&~private_blocks[c]) if(bits(g.b[c][i])>1) {
        tables.emplace_back(c,g.b[c][i],f);
#ifdef SUB12_REFERENCE
        tree.reduce(tables.back(),f.dim);
#endif
    }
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
} // namespace


namespace {
struct Item {Packed key;uint32_t count;};
using Work=vector<Item>;
struct Totals {
    uint64_t orbits=0,nonzero=0,labels=0;
    Wide sum=0,loss=0;
    void add(Moment w,uint32_t count) {
        ++orbits;
        if(w.sum || w.loss) ++nonzero;
        labels+=count;
        sum+=w.sum*count;loss+=w.loss*count;
    }
};
Wide parse(string s) {
    if(s.empty()) throw runtime_error("Missing decimal");
    if(s.front()=='-') return -parse(s.substr(1));
    Wide x=0;
    for(char c:s) {
        if(c<'0' || c>'9') throw runtime_error("Invalid decimal");
        x=x*10+(c-'0');
    }
    return x;
}
string directory;
int target=0,low=1,high=M;
struct Run {
    string suffix="-"+to_string(goal)+"-"+to_string(target);
    string outname=directory+"/e"+suffix+"-"+to_string(low)+"-"+to_string(high);
    Work tasks[M+1];
    Totals tally[M+1];
    int index=0,total=0,first=0,end=0;
    bool partial=false;
    double saved=secs();
    void load() {
        ifstream src(directory+"/c"+suffix,ios::binary);
        auto read=[&](auto& x){src.read(reinterpret_cast<char*>(&x),sizeof(x));};
        int64_t status=0;
        uint64_t entries=0;
        read(status);read(entries);
        if(!src || (status!=-1 && !(status==-2 && low>=2 && target>=2 && goal>=11)))
            throw runtime_error("Missing or incomplete closure file");
        Packed prev{};
        for(uint64_t k=0;k<entries;++k) {
            Item x;
            read(x.key);read(x.count);
            if(!src || x.key<=prev || !x.count) throw runtime_error("Invalid closure order or count");
            prev=x.key;
            auto g=decode(goal,x.key);
            int dim=g.edges()-(3*goal-2+target)/2;
            assert(1<=dim && dim<=M);
            if(low<=dim && dim<=high) {
                tasks[dim].push_back(x);
                ++total;
            }
        }
        if(src.peek()!=EOF) throw runtime_error("Trailing data");
        if(partial) {end=min(total,end);return;}
        end=total;
        ifstream prior(outname);
        if(!prior) return;
        int check=0;
        prior>>first>>check;
        if(check!=total || first>total || first<0) throw runtime_error("Checkpoint mismatch");
        int counted=0;
        for(int i=low;i<=high;++i) {
            int j=0;
            auto& a=tally[i];string sum,loss;
            prior>>j>>a.orbits>>a.nonzero>>a.labels>>sum>>loss;
            if(!prior || j!=i) throw runtime_error("Invalid checkpoint");
            a.sum=parse(sum);a.loss=parse(loss);
            counted+=a.orbits;
        }
        if(counted!=first) throw runtime_error("Checkpoint count");
    }
    void save() {
        if(partial) return;
        ofstream f(outname+".tmp");
        f<<index<<' '<<total<<'\n';
        for(int i=low;i<=high;++i) {
            auto& a=tally[i];
            f<<i<<' '<<a.orbits<<' '<<a.nonzero<<' '<<a.labels<<' '<<decimal(a.sum)<<' '<<decimal(a.loss)<<'\n';
        }
        f.close();
        if(!f || rename((outname+".tmp").c_str(),outname.c_str())) throw runtime_error("Cannot save "+outname);
        saved=secs();
    }
    void run() {
        load();
        for(int dim=low;dim<=high;++dim) {
            for(auto const& x:tasks[dim]) {
                if(index<first) {++index;continue;}
                if(index>=end) break;
                auto g=decode(goal,x.key);
                Canonical c(g);
                assert(c.aut*x.count==8*fact[goal] && encode(c)==x.key);
                auto t=secs();
                Moment w;
                try {
                    w=dim<=5?reference(g,target<2):evaluate(g,target,target<2);
#ifdef SUB12_REFERENCE
                    if(dim<=7 || target<2) {
                        auto ref=dim<=5?evaluate(g,target,target<2):reference(g,target<2);
                        assert(w.sum==ref.sum && w.loss==ref.loss);
                    }
#endif
                } catch(...) {
                    save();
                    cerr<<"failure n="<<goal<<" d="<<target<<" dim="<<dim<<" index="<<index<<"\n";
                    throw;
                }
                tally[dim].add(w,x.count);
                ++index;
                auto elapsed=secs()-t;
                if(partial || elapsed>.5 || secs()-saved>25. || index==end) {
                    save();
                    cerr<<"n="<<goal<<" d="<<target<<" i="<<index<<"/"<<total<<" dim="<<dim
                        <<" tested="<<attempts<<" peak="<<peak<<" cpu="<<secs()<<"s single="<<elapsed<<"s\n";
                }
            }
        }
        save();
        Wide a=0,b=0;
        for(auto const& row:tally) {a+=row.sum;b+=row.loss;}
        cerr<<"n="<<goal<<" d="<<target<<" sum="<<decimal(a)<<" loss="<<decimal(b)<<" cpu="<<secs()<<"s\n";
    }
};
} // namespace
int main(int argc,char** argv) {
    if(argc!=4 && argc!=6 && argc!=8) return 2;
    init();
    goal=atoi(argv[1]);target=atoi(argv[2]);directory=argv[3];
    if(argc>=6) {low=atoi(argv[4]);high=atoi(argv[5]);}
    if(goal<2 || goal>N || target<0 || target>3 || goal%2!=target%2 || low<1 || high<low || high>M) return 2;
    Run run;
    if(argc==8) {run.partial=true;run.first=atoi(argv[6]);run.end=atoi(argv[7]);}
    run.run();
}
