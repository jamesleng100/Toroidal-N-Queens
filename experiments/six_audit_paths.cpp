// Extend the projection audit to the noncollinear closures of dimension
// fourteen. A common block at one end is eliminated first.
// See notes/referee_six.md.
#define SIX_AUDIT_CLUSTER_LIBRARY
#include "six_audit_clusters.cpp"

namespace {

// t is the first shared frequency on the centre. The second is l-r.
// For the two different colour types t is l+r or 2l-r, up to scalars.
struct Attached : Private {
    int size;
    array<Form,K> t{};
    Attached(const Private& base,const Projection& arm):Private(base),size(arm.size) {
        for(int j=0;j<size;++j) if(arm.rows[j][j]){
            assert(dim<2*K);
            for(int i=0;i<size;++i) t[i][dim]=arm.rows[j][i];
            ++dim;
        }
    }
    bool block(int b,bool mixed){
        Form z{};
        for(int mask=b;mask;mask&=mask-1){
            int i=low(mask);
            for(int j=0;j<dim;++j){
                int y;
                if(i>=n) y=t[i-n][j];
                else if(mixed) y=sub(add(l[i][j],l[i][j]),r[i][j]);
                else y=add(l[i][j],r[i][j]);
                z[j]=add(z[j],y);
            }
        }
        int d=0;
        while(d<dim && !z[d]) ++d;
        if(d==dim) return false;
        for(int i=0;i<size;++i){
            int u=mul(t[i][d],inv[z[d]]);
            for(int j=d+1;j<dim;++j) t[i][j]=sub(t[i][j],mul(u,z[j]));
            t[i][d]=t[i][dim-1];
        }
        bool ok=impose(z);
        assert(ok);
        return live(0);
    }
    // Require the leaf currents to lie in the row-deleted image J.
    void finish(const Projection& part,I weight,States& raw) const {
        Projection full(*this);
        Private constrained=*this;
        // Impose the equations simultaneously by updating the remaining
        // forms after each pivot.
        array<Form,K> eq{};
        int len=0;
        for(int i=0;i<size;++i) if(!part.rows[i][i]){
            auto& z=eq[len++];
            z=t[i];
            for(int k=0;k<size;++k) if(part.rows[k][k])
                for(int j=0;j<dim;++j) z[j]=sub(z[j],mul(part.rows[k][i],t[k][j]));
        }
        for(int i=0;i<len;++i){
            int a=constrained.dim,d=0;
            while(d<a && !eq[i][d]) ++d;
            if(d==a) continue;
            for(int k=i+1;k<len;++k){
                int u=mul(eq[k][d],inv[eq[i][d]]);
                for(int j=d+1;j<a;++j) eq[k][j]=sub(eq[k][j],mul(u,eq[i][j]));
                eq[k][d]=eq[k][a-1];
            }
            bool ok=constrained.impose(eq[i]);
            assert(ok);
        }
        remove_rows(constrained,full,dim,0,weight,raw);
    }
    void visit(int rest,bool mixed,const Projection& part,I weight,States& raw) const {
        finish(part,weight*wt(rest),raw);
        if(dim<=1) return;
        int eligible=rest&(rest-1);
        for(int r=eligible;r;r=(r-1)&eligible){
            Attached next=*this;
            if(next.block(rest^r,mixed))
                next.visit(r,mixed,part,weight*wt(rest^r),raw);
        }
    }
};

States path(int centre,int arm,bool mixed,const States& left) {
    vector<Partition> all;
    partitions(all,(1<<centre)-1,Partition{});
    States raw;
    pairs(centre,all,[&](const Partition& a,const Partition& b,int orbit){
        Private base(centre,a,b);
        if(!base.live(0)) return;
        for(auto& [z,w]:left) if(w){
            Attached h(base,z.first);
            h.visit((1<<(centre+arm))-1,mixed,z.second,w*orbit*a.weight*b.weight,raw);
        }
    });
    return compress(centre,raw);
}

using Key=array<int,4>; // centre size, first arm, second arm, mixed
map<Key,long long> targets(const string& dir){
    ifstream in(dir+"/n10.txt");
    int n,d,num,index=0;
    vector<pair<Key,int>> top;
    while(in>>n>>d>>num){
        assert(n==M);
        ++index;
        int b[4][M]{},e=0;
        for(auto& col:b) for(int i=0;i<M;++i){
            in>>col[i];
            assert(in);
            e+=low(col[i])!=i;
        }
        int h=e-(3*n+d-2)/2;
        assert(h<=14);
        if(h<14) continue;
        assert(d==4);
        Key key{};
        int classes=0;
        for(int i=0;i<n;++i){
            int same=(1<<n)-1;
            for(auto& col:b) same&=col[i];
            if(low(same)!=i) continue;
            ++classes;
            vector<int> labels;
            for(int j=0;j<4;++j) if(b[j][i]!=same) labels.push_back(j);
            if(labels.size()==2){
                int c=labels[0],k=labels[1];
                int a=count(b[c][i]^same),u=count(b[k][i]^same);
                assert(key[0]==0 && a+u+count(same)==n && (b[c][i]&b[k][i])==same);
                key={count(same),min(a,u),max(a,u),int(c/2!=k/2)};
            } else assert(labels.size()==1);
        }
        assert(classes==3);
        top.emplace_back(key,num);
    }
    assert(in.eof() && top.size()==22);
    int start=index-int(top.size());
    ifstream sums(dir+"/n10.high");
    int j,h;
    long long a,b,c;
    map<Key,long long> data;
    while(sums>>j>>d>>h>>a>>b>>c) if(h==14){
        auto [key,orbit]=top.at(j-start);
        assert(key[0] && !b && !c && a%orbit==0);
        assert(data.emplace(key,a/orbit).second);
    }
    assert(sums.eof() && data.size()==18);
    return data;
}
}

int main(int argc,char** argv){
    assert(argc==2 || argc==3);
    int stop=argc==3 ? stoi(argv[2]) : 6;
    inv[1]=1;
    for(int i=2;i<Q;++i) inv[i]=Q-mul(Q/i,inv[Q%i]);
    fact[0]=1;
    for(int i=1;i<=M;++i) fact[i]=i*fact[i-1];
    States table[K+1];
    for(auto [shape,expected]:targets(argv[1])){
        auto [c,a,b,mixed]=shape;
        assert(c>=2 && c<=6 && a>=2 && b>=a && a+b+c==10);
        if(c>stop) continue;
        for(int s:{a,b}) if(table[s].empty()) table[s]=transfer(s);
        auto centre=path(c,a,mixed,table[a]);
        I total=0;
        for(auto& [x,v]:centre) if(v) for(auto& [y,w]:table[b]) if(w)
            total+=v*w*Common{}.value({&x,&y});
        assert(total==expected);
        cout<<a<<"-"<<c<<"-"<<b<<" mixed="<<mixed<<" weight="<<expected
            <<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
}
