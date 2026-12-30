#include <array>
#include <map>
#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <cassert>
using namespace std;
using P=array<int,4>; using B=vector<P>;
int mx=0;
struct Check {
 int d, p, n, r, a[34][34]={}, col[34]={};
 int dx[4]={1,0,1,1},dy[4]={0,1,1,-1};
 bool okay=false;
 void add(int i,int j,int c) {
  int cols[4]={i*2,i*2+1,j*2,j*2+1};
  int vals[4]={dx[c],dy[c],-dx[c],-dy[c]};
  for(int k=0;k<4;k++)a[r][cols[k]]=vals[k];
  r++;
 }
 explicit Check(B const&rows,int m):d(m),p(d==169?13:d),n(rows.size()),r(0){
  for(int i=n-1;i>=0;i--)for(int c=0;c<4;c++)for(int j=i-1;j>=0;j--)
    if(rows[i][c]==rows[j][c]){add(i,j,c);break;}
  assert(r==n+(d<90?9:d<150?10:11));
  for(int j=0;j<2*n;j++) col[j]=j;
  for(int k=0;k<r;k++){
   int i=k,j=k;
   for(;j<2*n;j++){
    for(i=k;i<r;i++)if(a[i][j]%p!=0)break;
    if(i!=r)break;
   }
   if(j==2*n){
    assert(k==r-1);
    for(j=k;j<2*n;j++)if(a[k][j]%d!=0)return;
    okay=true; return;
   }
   swap(a[i],a[k]);
   if(j!=k){for(int b=0;b<r;b++)swap(a[b][k],a[b][j]);swap(col[k],col[j]);}
   for(i=k+1;i<r;i++)if(a[i][k])for(int z=k+1;z<2*n;z++)
    a[i][z]=(a[i][z]*a[k][k]-a[i][k]*a[k][z])%d;
  }
 }
 int extras(B const&rows){
  int w=0;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int c=0;c<4;c++)if(rows[i][c]!=rows[j][c]){
   int b[34]={},v[34]={};
   b[2*i]=dx[c];b[2*i+1]=dy[c];b[2*j]=-dx[c];b[2*j+1]=-dy[c];
   for(int z=0;z<2*n;z++)v[z]=b[col[z]];
   for(int k=0;k<r-1;k++)if(v[k])for(int z=k+1;z<2*n;z++)
     v[z]=(v[z]*a[k][k]-v[k]*a[k][z])%d;
   bool zero=true;
   for(int k=r-1;k<2*n;k++)zero&=v[k]%d==0;
   w+=zero;
  }
  return w;
 }
};
struct Stats{int base=0, extra=0, tried[2]={},good[2]={};};
map<int,Stats> st;
void visit(B const&rows,int d,int depth){
 int n=rows.size();
 Stats& stats=st[d];
 for(int i=0;i<n;i++)for(int c=0;c<4;c++){
  vector<pair<int,int>> tail;
  for(int j=0;j<n;j++) if(i!=j)for(int b=0;b<4;b++)if(b!=c&&rows[j][b]==rows[i][b])tail.push_back({j,b});
  int t=tail.size(); if(t<4)continue;
  for(int mask=2;mask<(1<<t);mask+=2){
   int S[2]={};
   for(int h=0;h<t;h++)S[mask>>h&1]|=1<<tail[h].second;
   if(__builtin_popcount(S[0])<2 || __builtin_popcount(S[1])<2) continue;
   B copy=rows; P v={n+64,n+64,n+64,n+64};v[c]=rows[i][c]; copy.push_back(v);
   for(int h=0;h<t;h++)if(mask>>h&1)copy[tail[h].first][tail[h].second]=n+64;
   stats.tried[depth]++;
   Check sys(copy,d);
   if(!sys.okay)continue;
   ++stats.good[depth];
   assert(depth==0 && sys.extras(copy)==0);
   cout<<"lift "<<d;for(auto x:copy)for(int a:x)cout<<' '<<a;cout<<'\n';
   visit(copy,d,1);
  }
 }
}
int main(){
 string row;
 while(getline(cin,row)){
  istringstream in(row);
  string mode;in>>mode;
  if(mode!="u"&&mode!="v"&&mode!="w")continue;
  int d;in>>d;
  int base=mode=="u"?6:8;
  B rows;
  auto idx=[&](int x)->int{
   for(int i=0;i<int(rows.size());i++) if(base*rows[i][0]+rows[i][1]==x)return i;
   rows.push_back({x/base,x%base,x,x});return int(rows.size())-1;
  };
  int a,b,c;
  while(in>>a>>b>>c){
   int i=idx(a),j=idx(b);
   int x=rows[i][2+c],y=rows[j][2+c];
   assert(x!=y);
   for(P&r:rows)if(r[2+c]==x)r[2+c]=y;
  }
  Stats& stats=st[d];
  ++stats.base;
  Check sys(rows,d);assert(sys.okay);
  int e=sys.extras(rows);assert(e<=1);stats.extra+=e;
  visit(rows,d,0);
 }
 for(auto const&[d,s]:st) cerr<<d<<" raw "<<s.base<<" extra "<<s.extra<<" split "<<s.tried[0]<<" -> "<<s.good[0]<<" split again "<<s.tried[1]<<" -> "<<s.good[1]<<'\n';
}
