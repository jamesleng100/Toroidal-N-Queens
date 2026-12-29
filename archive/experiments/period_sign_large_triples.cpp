// Check the only 2+2+8 case in the k=12 three-component test.
#define PERIOD_SIGN_LIBRARY
#include "period_sign_pairs.cpp"
using Family=vector<int>;
int lifts=0,tests=0,success=0;
map<int,int> freq;


set<Family> signs;
set<int> targets;
int signed_checks=0;
int extra_minor(const Graph &R,int mask,Edge e,Edge f,int n) {
    int a[6][6]={},r=0;
    auto add=[&](Edge g){
        auto [u,v]=g;
        if(u<n-1)a[r][u]=1;
        if(v<n-1)a[r][v]=-1;
        r++;
    };
    for(int i=0;i<8;i++)if(mask>>i&1)add(R[i]);
    add(e);add(f);
    assert(r==n-1&&r==6);
    int val=1;
    for(int i=0;i<r;i++) {
        int j=i;
        while(j<r&&!a[j][i])j++;
        if(j==r)return 0;
        if(i!=j)swap(a[i],a[j]),val*=-1;
        assert(abs(a[i][i])==1);
        val*=a[i][i];
        for(j=i+1;j<r;j++)if(a[j][i]){
            int m=a[j][i]*a[i][i];
            for(int k=i;k<r;k++)a[j][k]-=m*a[i][k];
        }
    }
    return val;
}

void check_signs(const Graph &R,const Family &F,Edge e0,Edge e1,Edge f0,Edge f1,int n,int common) {
    Edge e[2]={e0,e1},f[2]={f0,f1};
    for(auto &sign:signs) {
        int vals[4096]={},count=0;
        for(int t:F)for(int i=0;i<2;i++)for(int j=0;j<2;j++) {
            int h=extra_minor(R,t,e[i],f[j],n);
            count+=h!=0;
            vals[t|(1<<(8+i))|(1<<(10+j))]=sign[t]*h*((i+j)%2?-1:1);
        }
        assert(count==common);
        for(int bit=1;bit<4096;bit*=2)for(int t=0;t<4096;t+=2*bit)for(int j=t;j<t+bit;j++){
            int x=vals[j],y=vals[j+bit]; vals[j]=x+y;vals[j+bit]=x-y;
        }
        signed_checks++;
        for(int y:vals)if(abs(y)>=157)targets.insert(abs(y));
    }
}

int find_root(int *component,int x) {
    while(component[x]!=x)x=component[x];
    return x;
}

void test(const Graph &R,const Family &F,Edge e0,Edge f0,int n) {
    lifts++;
    Graph all;
    int e=-1,f=-1;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        if(Edge{i,j}==e0)e=int(all.size());
        if(Edge{i,j}==f0)f=int(all.size());
        all.emplace_back(i,j);
    }
    assert(e!=-1&&f!=-1&&e!=f);
    int b=int(all.size());
    int Q[32][32]={};
    for(int t:F) {
        int cm[8],rank=0;
        iota(cm,cm+n,0);
        for(int i=0;i<8;i++)if(t>>i&1) {
            auto [x,y]=R[i];
            int u=find_root(cm,x),v=find_root(cm,y);
            if(u!=v)cm[u]=v,rank++;
        }
        if(rank!=n-3)continue;
        // A forest on three components needs two distinct component pairs.
        int color[32];
        for(int i=0;i<b;i++) {
            auto [u,v]=all[i];
            u=find_root(cm,u);v=find_root(cm,v);
            color[i]=u==v?-1:u+v; // sums distinguish the three unordered pairs
            if(color[i]<0)continue;
            for(int j=0;j<i;j++)if(color[j]>=0&&color[j]!=color[i]){
                Q[i][j]++;Q[j][i]++;
            }
        }
    }
    assert(Q[e][f]>=40);
    for(int i=0;i<b;i++)for(int j=0;j<b;j++){
        tests++;
        int sum=Q[e][f]+Q[e][j]+Q[i][f]+Q[i][j];
        if(sum>=157 && sum%2==1){
            success++;
            freq[sum]++;
            check_signs(R,F,e0,all[i],f0,all[j],n,sum);
        }
    }
}

void expand(const Graph &H,const Family &F,int s) {
    for(int x=0;x<s;x++)for(int y=x;y<s;y++) {
        vector<vector<int>> names(s);
        for(int i=0;i<s;i++)names[i].push_back(i);
        names[x].push_back(s);
        names[y].push_back(s+1);
        Graph R;
        auto rec=[&](auto &self,int i)->void {
            if(i==8) {
                test(R,F,{x,s},{y,s+1},s+2);
                return;
            }
            auto [u,v]=H[i];
            for(int a:names[u])for(int b:names[v]){
                R.emplace_back(a,b);
                self(self,i+1); R.pop_back();
            }
        };
        rec(rec,0);
    }
}

int main() {
    auto C=candidates(5,8,40);
    assert(candidates(6,8,40).empty());
    for(auto &H:C) {
        auto h=minors(H,4);
        map<Family,set<Family>> families;
        for(auto &G:C) {
            auto g=minors(G,4);
            Family comp;
            for(int i=0;i<256;i++)if(g[i])comp.push_back(255^i);
            array<int,8> p;
            iota(p.begin(),p.end(),0);
            do {
                int mapping[256]={};
                for(int i=0;i<8;i++)for(int j=0;j<(1<<i);j++)
                    mapping[j+(1<<i)]=mapping[j]|(1<<p[i]);
                int count=0;
                for(int i:comp)count+=h[mapping[i]]!=0;
                if(count>=40) {
                    Family F;
                    for(int i:comp)F.push_back(mapping[i]);
                    sort(F.begin(),F.end());
                    Family sign(256);
                    for(int t:comp) {
                        int flip=0;
                        for(int i=0;i<8;i++) if(!(t>>i&1)) {
                            flip+=p[i];
                            for(int j=i+1;j<8;j++) if(!(t>>j&1)&&p[i]>p[j])flip++;
                        }
                        sign[mapping[t]]=g[255^t]*((flip%2)?-1:1);
                    }
                    families[F].insert(sign);
                }
            }while(next_permutation(p.begin(),p.end()));
        }
        cout<<trees(H,5)<<" trees "<<families.size()<<" families"<<endl;
        for(auto &[F,patterns]:families){signs=patterns;expand(H,F,5);}
    }
    cout<<lifts<<" lifts "<<tests<<" tests "<<success<<" successful"<<endl;
    for(auto [a,b]:freq)cout<<a<<" "<<b<<endl;
    cout<<signed_checks<<" sign checks, odd determinants >=157:";
    for(int u:targets)cout<<" "<<u;
    cout<<endl;
    assert(lifts==12099 && tests==5335659 && success==592);
    assert(signed_checks==4736 && targets==set<int>({159,165,171}));
}

