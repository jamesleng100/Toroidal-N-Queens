#include <array>
#include <cstdint>
#include <cstdio>
using mask = unsigned __int128;
mask L[250]; int t[250], choices[100][10], d[100];
long long N[26], nodes;
void visit(mask used, int u, int depth) {
 ++nodes;
 if (depth==25) { ++N[u]; return; }
 int r[11], k=11;
 for (int j=0;j<100;j++) if (!(used>>j&1)) {
    int p[10], q=0;
    for (int a:choices[j]) if (!(L[a]&used)) {
       p[q++]=a;
       if (q==k) break;
    }
    if (!q) return;
    if (q<k) {
       k=q; for(int i=0;i<q;i++) r[i]=p[i];
       if (k==1) break;
    }
 }
 for(int i=0;i<k;i++) {int a=r[i]; visit(used|L[a],u+int(t[a]%5==0),depth+1);}
}
int main() {
 int a=0, R[4]={0,3,2,6};
 for(int x=0;x<25;x++) for(int c=0;c<25;c++) if(c%5<2) {
    t[a]=c;
    for(int j=0;j<4;j++) {
       int h=25*j+(x+R[j]*c)%25;
       L[a]|=mask(1)<<h;
       choices[h][d[h]++]=a;
    }
    ++a;
 }
 visit(0,0,0);
 for (int j=0;j<=25;j++) printf("%d %lld\n", j,N[j]);
 printf("%lld nodes\n",nodes);
}
