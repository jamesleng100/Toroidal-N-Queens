#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
typedef long long ll;
static const int MAX=30;
using T=array<ll,2>;
using Mat=array<T,2>;
mt19937 rng(21878);
int r,n,N;
int pick(int n){return rng()%n;}
double ur(){return (rng()+.5)/4294967296.;}
struct E{
 int a,b,c;
 int coeff()const{return c==0?0:c==3?-1:1;}
 template<class U> ll dot(const U& X,int j)const{
     return (c==1?0:X[2*a][j]-X[2*b][j])+coeff()*(X[2*a+1][j]-X[2*b+1][j]);
 }
};
bool okg[200000];
bool ish(ll g){g=abs(g);return g<200000 && okg[g];}
struct Score {
 double s=0;int a=0,b=0,h=0,parity=0;ll tr=0,det=0,g=0;Mat K{};
};
struct Data {
  array<E,MAX> rows;
  T X[MAX];array<ll,MAX> P[MAX];ll g;
  void init(){
    g=1;
    fill(X,X+2*n,T{});X[2][0]=X[3][1]=1;
    for(int i=0;i<2*n;i++)P[i].fill(0);
    for(int i=0;i<N;++i){
       rows[i]={i/2+2,pick(i/2+2),i%2};
       auto e=rows[i];
       X[4+i]=X[2*e.b+e.c];
       P[4+i]=P[2*e.b+e.c];
       P[4+i][i]=1;
    }
  }
  bool alter(const Data& d,int i,E e){
    g=e.dot(d.P,i);
    if(!g||abs(g)>=50000)return false;
    rows=d.rows;
    rows[i]=e;
    ll V[2]={e.dot(d.X,0),e.dot(d.X,1)};
    for(int k=0;k<2*n;++k) for(int j=0;j<2;++j)
       X[k][j]=(g*d.X[k][j]-d.P[k][i]*V[j])/d.g;
    return true;
  }
  void finish(const Data& d,int i,E e){
    ll w[MAX];for(int j=0;j<N;++j)w[j]=e.dot(d.P,j);w[i]-=d.g;
    for(int k=0;k<2*n;++k)for(int j=0;j<N;++j)
       P[k][j]=(g*d.P[k][j]-d.P[k][i]*w[j])/d.g;
  }
  Score eval(bool unit){
     Score best;
     ll a=0,b=0,c=0,d=0;
     for(int i=0;i<n;++i) for(int j=0;j<i;++j){
        a=X[2*i][0]-X[2*j][0];
        b=X[2*i][1]-X[2*j][1];
        c=X[2*i+1][0]-X[2*j+1][0];
        d=X[2*i+1][1]-X[2*j+1][1];
        for(int h=0;h<2;++h){
        for(int p:{1,-1}){
          ll tr=abs(a+p*d),de=p*(a*d-b*c),disc=tr*tr-4*de;
          if(disc<1)continue;
          double x=(tr+sqrt(disc))*.5;
          if(gcd(tr,g)!=1)x*=.53;
          if((unit && abs(g)!=1)||!ish(g))x*=.66;
          if(x>best.s)best={x,i,j,h,p,tr,de,g,{T{a,b},T{c*p,d*p}}};
        }
        swap(a,c);swap(b,d);
        }
     }
     return best;
  }
  void print(const Score &z){
     cerr<<r<<" "<<pow(z.s,1./r)<<" score="<<z.s<<" output="<<z.a<<","<<z.b<<" swap="<<z.h<<" flip="<<z.parity<<" g="<<z.g
        <<" tr="<<z.tr<<" det="<<z.det<<" K="<<z.K[0][0]<<","<<z.K[0][1]<<","<<z.K[1][0]<<","<<z.K[1][1]<<"\n";
      for(int k=0;k<N;++k)cerr<<rows[k].a<<","<<rows[k].b<<","<<rows[k].c<<" ";
      cerr<<"\n";
  }
};
int main(int argc,char**argv){
 for(int i=1;i<200000;i*=2)for(int j=i;j<200000;j*=3)okg[j]=true;
 int iters=argc>1?atoi(argv[1]):20;
 for(r=2;r<=10;++r){
   n=r+2;N=2*r;
   bool unit=argc>2?atoi(argv[2]):false;
   Data best{};Score score;
   for(int iter=0;iter<iters;++iter){
      Data now{};
      now.init();if(iter%3==2)now=best;
      auto w=now.eval(unit);
      int steps=1750;
      for(int a=0;a<steps;a++){
         Data next;
         int i=pick(N);
         E e{pick(n),pick(n),pick(4)};
         if(e.a==e.b||!next.alter(now,i,e))continue;
         auto z=next.eval(unit);
         if(!z.s)continue;
         if(z.s<w.s*pow(ur(),.18*(1.-double(a)/steps)+.01))continue;
         next.finish(now,i,e);
         now=next;w=z;
         if(w.s>score.s&&gcd(w.tr,w.g)==1&&ish(w.g)&&(!unit||abs(w.g)==1)){
           score=w;best=now;
         }
      }
   }
   best.print(score);
 }
}

