#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <algorithm>
#include <numeric>
#include <array>
#include <vector>
#include <map>
using namespace std;
using Perm=array<int,6>;
// Build partitions by summing signs of permutations having given cycle supports.
int m, cols, npar, nper, all[203], weights[203], image[720][203], p[4];
vector<Perm> perms;
int encode(int i,int j) {if(i>j)swap(i,j); return 1 << (j*(j-1)/2+i);}
bool same(int part, int i,int j) {return (all[part] & encode(i,j))!=0;}
void init(){
  perms.clear();
  map<int,int> signs, id;
  Perm a={0,1,2,3,4,5};
  do {
    int mask=0, sgn=1;
    for(int i=0;i<m;++i){
      for(int j=a[i];j!=i;j=a[j]) mask|=encode(i,j);
      for(int j=0;j<i;++j) if (a[j]>a[i]) sgn=-sgn;
    }
    signs[mask]+=sgn;
    perms.push_back(a);
  } while(next_permutation(a.begin(),a.begin()+m));
  nper=perms.size(); npar=0;
  for(auto item:signs){
    id[item.first]=npar;
    all[npar]=item.first;
    weights[npar++]=item.second;
  }
  for(int s=0;s<nper;s++)for(int x=0;x<npar;x++){
    int mask=0;
    for(int i=0;i<m;i++)for(int j=0;j<i;j++)if(same(x,i,j))
        mask|=encode(perms[s][i],perms[s][j]);
    image[s][x]=id.at(mask);
  }
  cols=2*m-2;
}
struct Row{int val[12];int& operator[](int j){return val[j];}};
struct Matrix{Row rows[20]; int n;
  Row& operator[](int i){return rows[i];}
  pair<int,int> bareiss(){
    int r=0,prev=1;
    for(int c=0;c<cols && r<n;++c){
      int i=r;
      while(i<n&&!rows[i][c])++i;
      if(i==n)continue;
      if(i!=r) swap(rows[r],rows[i]);
      int a=rows[r][c];
      for(int j=r+1;j<n;j++)for(int k=c+1;k<cols;k++){
        int b=a*rows[j][k]-rows[j][c]*rows[r][k];
        assert(b%prev==0);
        rows[j][k]=b/prev;
      }
      prev=a;
      ++r;
    }
    return {r,abs(prev)};
  }
  // Determine rational rank deficiency mod ell. At the last step, test
  // whether any residual entry has valuation 1 at ell.
  pair<int,bool> residue(int ell){
    const int mod=ell*ell;
    int r=0;
    while(r<n && r<cols){
      int i=r,j=r;
      for(;i<n;i++){
        j=r;
        while(j<cols&&(rows[i][j]%ell)==0)j++;
        if(j<cols)break;
      }
      if(i==n)break;
      if(i!=r)swap(rows[i],rows[r]);
      if(j!=r)for(int t=r;t<n;t++)swap(rows[t][j],rows[t][r]);
      int a=rows[r][r];
      for(int u=r+1;u<n;u++)for(int v=r+1;v<cols;v++)
        rows[u][v]=(int)(((long long)a*rows[u][v]-(long long)rows[u][r]*rows[r][v])%mod);
      r++;
    }
    bool val1=false;
    for(int u=r;u<n;u++)for(int v=r;v<cols;v++){
        assert(rows[u][v]%ell==0);
        if(rows[u][v]%mod!=0)val1=true;
    }
    return {r,val1};
  }
};
long long totals[12][2],norb,cover,odd,exc;
void evaluate(int mult){
  ++norb; cover+=mult;
  Matrix M{};
  int weight=mult;
  const int directions[4][2]={{1,0},{0,1},{1,1},{1,-1}};
  for(int col=0;col<4;++col){
    weight*=weights[p[col]];
    for(int i=1;i<m;i++)for(int j=i-1;j>=0;--j)if(same(p[col],i,j)){
      Row &row=M[M.n++];
      for(int k=0;k<2;k++) {
        row[2*i+k]=directions[col][k];
        row[2*j+k]=-directions[col][k];
      }
      break;
    }
  }
  Matrix A=M;
  auto [rank,pivot]=A.bareiss();
  assert(pivot>0 && pivot<=1<<rank);
  if(m==6 && rank!=8)return;
  bool five=false;
  for(int prime=2;prime<=pivot;++prime)if(pivot%prime==0){
    do{pivot/=prime;}while(pivot%prime==0);
    if(prime<=3)continue;
    odd++;
    A=M;
    auto [modrank,valuation_one]=A.residue(prime);
    assert(modrank<=rank);
    if(modrank<rank){
      assert(prime==5 && modrank==rank-1 && valuation_one);
      five=true;exc++;
    }
  }
  totals[rank][five]+=weight;
}
void orbit(int col,const vector<int>&stab){
  if(col==4){ evaluate(nper/stab.size()); return; }
  bool used[203]={};
  vector<int> next;
  for(int i=0;i<npar;i++)if(!used[i]){
    next.clear();
    for(int s:stab){int j=image[s][i]; used[j]=true; if(i==j)next.push_back(s);}
    p[col]=i; orbit(col+1,next);
  }
}
int main(){
  for(m=2;m<=6;m++){
    init();
    vector<int> stab(nper); iota(stab.begin(),stab.end(),0);
    norb=cover=odd=exc=0;
    for(auto &row:totals)row[0]=row[1]=0;
    orbit(0,stab);
    assert(cover==1LL*npar*npar*npar*npar);
    long long burnside=0;
    for(int s:stab){int f=0;for(int i=0;i<npar;i++)f+=(i==image[s][i]);burnside+=1LL*f*f*f*f;}
    assert(burnside==norb*nper);
    printf("m=%d, partitions=%d, orbits=%lld, total=%lld, residue_tests=%lld, factor_5=%lld\n",m,npar,norb,cover,odd,exc);
    for(int i=0;i<=cols;i++)if(m!=6||i==8)printf("  rank %d: %lld + %lld gcd(n,5)\n",i,totals[i][0],totals[i][1]);
    fflush(stdout);
  }
}
