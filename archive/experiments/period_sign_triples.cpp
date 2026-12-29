// Independent finite check of the parity lemma in notes/period_sign.md.
// Test G with graphic matroid K4 + two parallel pairs, against all H
// with a near-complete overlap of complementary spanning trees.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Edge=pair<int,int>;
using Graph=array<Edge,10>;

int minor5(const Graph &E,int mask) {
    int a[5][5]={}, n=0;
    for(int j=0;j<10;j++) if(mask>>j&1) {
        auto [u,v]=E[j];
        if(u!=5) a[n][u]=1;
        if(v!=5) a[n][v]=-1;
        n++;
    }
    assert(n==5);
    int sign=1;
    for(int j=0;j<5;j++) {
        int k=j;
        while(k<5&&!a[k][j]) k++;
        if(k==5) return 0;
        if(k!=j) {swap(a[k],a[j]);sign*=-1;}
        assert(abs(a[j][j])==1);
        sign*=a[j][j];
        for(int i=j+1;i<5;i++) if(a[i][j]) {
            int f=a[i][j]*a[j][j];
            for(int z=j;z<5;z++)a[i][z]-=f*a[j][z];
        }
    }
    return sign;
}

int main() {
    Graph G={Edge{0,4},{0,4},{0,5},{0,5},{2,3},{1,3},{1,2},{0,3},{0,2},{0,1}};
    vector<pair<int,int>> blocks[4];
    for(int i=0;i<1024;i++) if(__builtin_popcount(unsigned(i))==5) {
        int a=minor5(G,i);
        if(!a) continue;
        int flip=0;
        for(int j=0;j<10;j++) if(i>>j&1) flip+=j;
        int t=(i>>0&1)+2*(i>>2&1);
        blocks[t].emplace_back(i,flip%2?-a:a);
    }
    for(auto &B:blocks) assert(B.size()==16);
    set<int> observed;
    int count=0,nodd=0;
    for(int overlap:{0,1}) {
        Graph H;
        H[0]={0,1};
        H[2]=overlap?Edge{0,2}:Edge{2,3};
        vector<vector<int>> U= overlap? vector<vector<int>>{{0,1,2},{3},{4},{5}}:
                            vector<vector<int>>{{0,1},{2,3},{4},{5}};
        vector<Edge> K,all;
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
            if(j<4)K.emplace_back(i,j);
            all.emplace_back(i,j);
        }
        auto rec=[&](auto &self,int edge)->void {
            if(edge<6) {
                auto [x,y]=K[edge];
                for(int u:U[x])for(int v:U[y]){
                    H[4+edge]={u,v};
                    self(self,edge+1);
                }
                return;
            }
            for(auto a:all) for(auto b:all) {
                H[1]=a;H[3]=b; count++;
                int n=64;
                int spectrum[1024]={};
                for(auto &B:blocks) {
                    for(auto [i,t]:B) {
                        int x=minor5(H,1023^i);
                        spectrum[i]=t*x;
                        n-=x==0;
                        if(n<59)break;
                    }
                    if(n<59)break;
                }
                if(n<59||n%2==0)continue;
                nodd++;
                for(int bit=1;bit<1024;bit*=2) for(int j=0;j<1024;j++) if(!(j&bit)){
                    int x=spectrum[j],y=spectrum[j+bit];
                    spectrum[j]=x+y;
                    spectrum[j+bit]=x-y;
                }
                for(int j=0;j<1024;j++) if(abs(spectrum[j])>=59) {
                    if(observed.insert(abs(spectrum[j])).second){
                        cout<<"value "<<abs(spectrum[j])<<", common trees "<<n<<", signs "<<j<<", H";
                        for(auto [u,v]:H)cout<<" "<<u<<v;
                        cout<<endl;
                    }
                }
            }
        };
        rec(rec,0);
    }
    assert(count==20475 && !nodd);
    cout<<count<<" candidates, "<<nodd<<" with odd overlap >=59\n";
}

