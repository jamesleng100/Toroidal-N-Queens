#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cassert>
using namespace std;
struct Part{int k=0; int singles=0; int wt=1; int b[5]={};};
int m;
vector<Part> parts;
void generate(int i,Part cur){
    if(i==m){
        for(int j=0;j<cur.k;j++){
            int n=__builtin_popcount(cur.b[j]);
            if(n==1)cur.singles|=cur.b[j];
            for(int a=1;a<n;a++)cur.wt*=-a;
        }
        parts.push_back(cur);
        return;
    }
    for(int j=0;j<=cur.k;j++){
        Part u=cur;
        if(j==cur.k)u.k++;
        u.b[j]|=1<<i;
        generate(i+1,u);
    }
}
long long power(int p,int k){long long t=1;while(k-->0)t*=p;return t;}
struct Result{long long check=0,low=0,viable=0,tight=0; int minrank=999;};
int inv[20][20];
template<int p>
void check(Part const* pp[4],Result& out){
    int T[20][10]={};
    int h=0;
    for(int j=0;j<4;j++){
        const Part& part=*pp[j];
        for(int i=0;i<part.k;i++,h++){
            for(int v=0;v<m;v++)if(part.b[i]>>v&1){
                if(j==0){T[h][2*v]=1;T[h][2*v+1]=1;}
                else if(j==1){T[h][2*v]=1;T[h][2*v+1]=p-1;}
                else if(j==2)T[h][2*v]=1;
                else T[h][2*v+1]=1;
            }
        }
    }
    int rank=0;
    for(int i=0;i<2*m;i++){
        int j=rank;while(j<h&&!T[j][i])j++;
        if(j==h)continue;
        for(int k=i;k<2*m;k++)swap(T[j][k],T[rank][k]);
        int iv=inv[p][T[rank][i]];
        for(int k=i;k<2*m;k++)T[rank][k]=(iv*T[rank][k])%p;
        for(int a=0;a<h;a++)if(a!=rank&&T[a][i]){
            int val=p-T[a][i];
            for(int k=i;k<2*m;k++)T[a][k]=(T[a][k]+val*T[rank][k])%p;
        }
        rank++;
    }
    int target=(3*m-1)/2;
    int rnu=2*m-h+rank;
    out.check++;
    if(rnu<target)out.low++;
    int forced=0;
    for(int j=0;j<rank;j++){
        int mask=0;
        for(int k=0;k<2*m;k++)if(T[j][k])mask|=1<<k;
        if(__builtin_popcount(mask)==1)forced|=mask;
    }
    for(int v=0;v<m;v++)if((forced>>(2*v)&3)==3)return;
    out.viable++;
    if(rnu==target)out.tight++;
    out.minrank=min(out.minrank,rnu);
    assert(rnu>=target);
}
int main(){
    for(int p:{5,7,11})for(int i=1;i<p;i++)for(int j=1;j<p;j++)if((i*j)%p==1)inv[p][i]=j;
    for(m=2;m<=5;m++){
        parts.clear();generate(0,Part());
        Result outs[3];
        long long count=0;
        for(auto &p0:parts)for(auto &p1:parts){
            if(p0.singles&p1.singles)continue;
            for(auto &p2:parts){
                if((p0.singles|p1.singles)&p2.singles) continue;
                for(auto &p3:parts){
                    if((p0.singles|p1.singles|p2.singles)&p3.singles) continue;
                    Part const* pp[4]={&p0,&p1,&p2,&p3};
                    ++count;
                    int mask=1,prev;
                    do {
                        prev=mask;
                        for(auto p:pp) for(int j=0;j<p->k;j++) if(p->b[j]&mask) mask|=p->b[j];
                    }while(prev!=mask);
                    if(mask!=(1<<m)-1)continue;
                    check<5>(pp,outs[0]);
                    check<7>(pp,outs[1]);
                    check<11>(pp,outs[2]);
                }
            }
        }
        cout<<"m "<<m<<" total "<<power(parts.size(),4)<<" candidate "<<count;
        cout<<" connected "<<outs[0].check<<endl;
        for(auto &res:outs)cout<<"lower "<<res.low<<" viable "<<res.viable<<" tight "<<res.tight<<" min "<<res.minrank<<endl;
    }
}
