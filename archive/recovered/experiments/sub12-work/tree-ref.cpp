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
