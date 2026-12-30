#include <algorithm>
#include <numeric>
#include <vector>
#include <array>
#include <iostream>
#include <map>
#include <cassert>
using namespace std;
struct Part {
 int x[5]={},rep[5]={},b=0,w=1;
 Part(){}
 void print(int n)const{for(int i=0;i<n;++i) cout<<x[i];}
};
void partitions(vector<Part>& ps,int m,Part p=Part(),int i=0){
 if(i==m){ps.push_back(p);return;}
 assert(i>=0 && i<5);
 for(int a=0;a<=p.b;++a) {
  Part q=p; q.x[i]=a;
  if(a==p.b){++q.b;q.rep[i]=i;}
  else{int k=0; for(int j=0;j<i;++j) if(q.x[j]==a) {++k;q.rep[i]=j;}
   q.w*=(-k);}
  partitions(ps,m,q,i+1);
 }
}
int main(){
 for(int m=1;m<=5;++m) {
 vector<Part> ps;
 partitions(ps,m); map<pair<int,int>,long long> by;
 map<pair<int,int>,long long> unweighted;
 map<int,int> example;
 for(const Part& X:ps) for(const Part& Y:ps) for(const Part& P:ps) for(const Part& Q:ps){
  int n=X.b+Y.b-2, rank=2*m-X.b-Y.b;
  long long D[8][8]={}; int h=0;
  auto insert=[&](const Part& p,int s) {
   for(int i=1;i<m;++i){int j=p.rep[i];if(j==i)continue;
    if(X.x[i]) ++D[h][X.x[i]-1];
    if(X.x[j]) --D[h][X.x[j]-1];
    if(Y.x[i]) D[h][X.b+Y.x[i]-2]+=s;
    if(Y.x[j]) D[h][X.b+Y.x[j]-2]-=s;
    ++h;
   }
  };
  insert(P,1);insert(Q,-1);
  int tors=1,det=1,tors_count=0;
  for(int i=0;i<h&&i<n;++i){
   int a=-1,b=-1;
   for(int r=i;r<h;++r)for(int c=i;c<n;++c) if(D[r][c]&&(a<0||abs(D[r][c])<abs(D[a][b]))){a=r;b=c; if(abs(D[a][b])==1)goto found;}
   found:if(a<0)break;
   if(i!=a) swap(D[a],D[i]); if(i!=b)for(int r=i;r<h;++r) swap(D[r][i],D[r][b]);
   while(true){
    bool done=true;
    for(int r=i+1;r<h;++r) if(D[r][i]){
     long long q=D[r][i]/D[i][i];
     for(int c=i;c<n;++c) D[r][c]-=q*D[i][c];
     if(D[r][i]){swap(D[r],D[i]);done=false;break;}
    }
    if(!done)continue;
    for(int c=i+1;c<n;++c) if(D[i][c]){
     long long q=D[i][c]/D[i][i];
     D[i][c]-=q*D[i][i];
     if(D[i][c]){for(int r=i;r<h;++r) swap(D[r][i],D[r][c]); done=false;break;}
    }
    if(done)break;
   }
   int d=abs(D[i][i]);det*=d;
   while(d%2==0)d/=2;
   while(d%3==0)d/=3;
   tors*=d; if(d!=1) ++tors_count;
   ++rank;
  }
  assert(det<=(1<<rank)); assert(tors_count<=1);
  if(!example[tors]&&tors>1){
   cout<<"m="<<m<<" rank="<<rank<<" t="<<tors<<" example: ";
   X.print(m);cout<<" ";Y.print(m);cout<<" ";P.print(m);cout<<" ";Q.print(m);cout<<"\n";
   ++example[tors];
  }
  by[{rank,tors}]+=X.w*Y.w*P.w*Q.w;
  unweighted[{rank,tors}]++;
 }
 cout<<"m="<<m<<", number of partitions = "<<ps.size()<<"\n";
 for(auto a:by) cout<<"rank="<<a.first.first<<" t="<<a.first.second<<" coeff="<<a.second<<" #patterns="<<unweighted[a.first]<<"\n";
 }
}
