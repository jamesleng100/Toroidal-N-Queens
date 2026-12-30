#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <map>
#include <vector>
#include <cstring>
using namespace std;
int m,r,q,best=0; // m vertices X,r rank X,q vertices Y
int G[6][2],H[6][2];
int det(int del) {
 int a[6][6]{};
 for(int i=0;i<6;i++)for(int j=0;j<2;j++) {
  if(int x=G[i][j]) a[i][x-1]+=1-2*j;
  if(int y=H[i][j]) if (y!=del) a[i][r+y-1-(y>del)]+=1-2*j;
 }
 int sg=1,d=1;
 for(int c=0;c<5;c++) {
  int p=c;while(p<6&&!a[p][c])p++;
  if(p==6)return 0;
  if(p!=c) swap(a[p],a[c]),sg*=-1;
  for(int i=c+1;i<6;i++)for(int j=c+1;j<6;j++)
   a[i][j]=(a[i][j]*a[c][c]-a[i][c]*a[c][j])/d;
  d=a[c][c];
 }
 return a[5][5]*sg;
}
set<vector<int>> vals;
void test(){
 int a[8]={};
 for(int i=1;i<q;i++) a[i]=det(i)*(i%2?1:-1);
 sort(a,a+q);
 if(2*a[q-1]-a[0]-a[1]<23 && a[q-1]+a[q-2]-2*a[0]<23)return;
 vector<int> v(a,a+q); for(auto &x:v)x-=a[0];
 vector<int>w(v.rbegin(),v.rend());for(auto &x:w)x=v.back()-x;
 vals.insert(min(v,w));
}
void grow(int i,int known){
 if(i==6) {if(known==q)test(); return;}
 if(known+2*(6-i)<q)return;
 for(int x=0;x<=known&&x<q;x++)for(int y=0;y<=known+(x==known)&&y<q;y++) if(y!=x) {
  H[i][0]=x;H[i][1]=y;
  grow(i+1,max({known,x+1,y+1}));
 }
}
int main(){
 string s;
 while(cin>>m>>s){
  r=m-1;q=8-r;
  for(int i=0;i<6;i++)for(int j=0;j<2;j++)G[i][j]=s[2*i+j]-'0';
  vals.clear();grow(0,0);
  cout<<s<<" has "<<vals.size()<<" shapes\n";
  for(auto &v:vals) {for(auto x:v)cout<<x<<",";cout<<"\n";}
 }
}
