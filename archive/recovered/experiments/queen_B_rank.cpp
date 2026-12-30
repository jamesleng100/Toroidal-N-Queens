#include <array>
#include <vector>
#include <algorithm>
#include <cassert>
#include <iostream>
using namespace std;
constexpr int P=257;
int m,inv[P];
using Part=array<int,5>;
vector<Part> parts;
void gen(Part a,int k,int val){
 if(k==m){
   Part out{};
   for(int i=0;i<m;i++) for(int j=0;j<m;j++) if(i!=j&&a[i]==a[j])out[i]|=1<<j;
   parts.push_back(out);return;
 }
 for(int v=0;v<=val;v++){a[k]=v;gen(a,k+1,max(v+1,val));}
}
bool conn(Part g,int include){
 if(!include)return false;
 int prev=0,seen=include&-include;
 while(prev!=seen){
    prev=seen;
    for(int k=0;k<m;k++) if(seen&(1<<k))seen|=g[k]&include;
 }
 return seen==include;
}
int rank_of(array<Part,4> cols){
 int r=0;
 int piv[10][10]={};
 const int dx[4]={1,0,1,1},dy[4]={0,1,1,-1};
 for(int c=0;c<4;c++)for(int i=1;i<m;i++) {
    int earlier=cols[c][i]&((1<<i)-1);
    if(!earlier)continue;
    int j=__builtin_ctz(earlier);
    int w[10]={};
    w[i*2]=dx[c];w[i*2+1]=dy[c];
    w[j*2]=-dx[c];w[j*2+1]=-dy[c];
    for(int k=2*m-1;k>=0;k--){
       int v=(w[k]+P)%P;
       if(!v)continue;
       if(piv[k][k]==0){
          for(int h=0;h<=k;h++)piv[k][h]=((w[h]+P)*inv[v])%P;
          r++;break;
       }
       for(int h=0;h<k;h++)w[h]=(w[h]-v*piv[k][h])%P;
    }
 }
 return r;
}
int main(){
 for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
 for(m=2;m<=5;m++){
  parts.clear();gen({},0,0);
  int cnt=0,lit=0,cut=0,low=0;
  for(auto &a:parts)for(auto &b:parts)for(auto &c:parts)for(auto &d:parts){
    Part g{};
    bool valid=true;
    for(int i=0;i<m;i++){
      if((a[i]!=0)+(b[i]!=0)+(c[i]!=0)+(d[i]!=0)<3){valid=false;break;}
      g[i]=a[i]|b[i]|c[i]|d[i];
    }
    if(!valid||!conn(g,(1<<m)-1))continue;
    cnt++;
    bool iscut=false;
    for(int i=0;i<m;i++)if(!conn(g,((1<<m)-1)^(1<<i)))iscut=true;
    int r=rank_of({a,b,c,d});
    cut+=iscut;
    lit+=r==(3*m-1)/2;
    if(r<(3*m-1)/2){low++;assert(iscut);}
  }
  cout<<m<<" partitions "<<parts.size()<<" connected min3 "<<cnt<<" cut "<<cut<<" rank=q "<<lit<<" rank<q "<<low<<endl;
 }
}
