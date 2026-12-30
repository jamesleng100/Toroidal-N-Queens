#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <cmath>
#include <ctime>
using Mask=std::uint64_t;
using std::uint64_t;
std::mt19937_64 rng(1234);
inline unsigned first(Mask v) { return __builtin_ctzll(v); }
inline unsigned degree(Mask v) { return __builtin_popcountll(v); }
inline Mask bit(unsigned v) { return Mask(1)<<v; }
struct State{ Mask R,C,S,D; };
struct Test {
    unsigned n;
    Mask all;
    uint64_t nodes=0;
    Test(unsigned n):n(n),all(bit(n)-1){}
    inline Mask rot(Mask v, unsigned i) const {return ((v<<i)&all)|(v>>(n-i));}
    inline State add(State P,unsigned x,Mask y) const {
        return {P.R^bit(x),P.C^y,P.S^rot(y,x),P.D^rot(y,n-x)};
    }
    bool step(State P,unsigned &row,Mask &best){
        ++nodes;
        unsigned m=100;
        Mask C=0,S=0,D=0,C2=0,S2=0,D2=0,El[64];
        for(Mask rows=P.R;rows;rows&=rows-1){
            unsigned i=first(rows);
            Mask E=P.C&rot(P.S,n-i)&rot(P.D,i);
            if(!E) return false;
            El[i]=E;
            Mask s=rot(E,i), d=rot(E,n-i);
            C2|=C&E; C|=E; S2|=S&s; S|=s; D2|=D&d; D|=d;
            auto k=degree(E); if(k<m){m=k;row=i;best=E;}
        }
        if(C!=P.C||S!=P.S||D!=P.D) return false;
        if(m>1&&(C2!=C||S2!=S||D2!=D)){
            for(Mask rows=P.R;rows;rows&=rows-1){
                unsigned i=first(rows);
                auto h = El[i]&(~C2 | rot(S^S2,n-i) |rot(D^D2,i));
                if(h){row=i;best=h&-h;return true;}
            }
        }
        return true;
    }
    
    unsigned solve(State P){
        Mask best=0; unsigned i=0;
        if(!step(P,i,best))return 0;
        if((P.R&(P.R-1))==0)return 1;
        unsigned ct=0;
        for(;best;best&=best-1)ct+=solve(add(P,i,best&-best));
        return ct;
    }
    double sample(unsigned cut){

        State P{all^1,all^1,all^1,all^1};
        double w=n;
        for(;;){ if(degree(P.R)<=cut)return w*solve(P);
            Mask best=0; unsigned i=0;
            if(!step(P,i,best))return 0;
            if((P.R&(P.R-1))==0)return w;
            unsigned m=degree(best);
            if(m>1){
                unsigned r=std::uniform_int_distribution<unsigned>(0,m-1)(rng);
                while(r-->0)best&=best-1;
                w*=m;
            }
            P=add(P,i,best&-best);
        }
    }
};
int main(int argc,char**argv){
    int M=std::atoi(argv[1]);
    int n=atoi(argv[2]); for(int j=3;j<argc;j++){
        int cut=atoi(argv[j]);
        Test t(n);
        int ok=0;
        double tick=clock();
        long double target=std::exp(-1.5L+3*logl(n)+3*lgammal(n+1)-2*n*logl(n));
        long double sum=0,sum2=0,hi=0;
        for(int i=0;i<M;i++){
            long double w=t.sample(cut)/target;
            sum+=w; sum2+=w*w; hi=std::max(hi,w); ok+=(w!=0);
        }
        tick=(clock()-tick)/CLOCKS_PER_SEC;
        printf("n=%d cut=%d M=%d hit=%d ratio=%Lf se=%Lf max=%Lg cpu=%.3fs Ns=%.1f nodes/s=%.1f se^2_t=%.3f\n",n,cut,M,ok,sum/M,sqrtl((sum2-sum*sum/M)/(M-1)/M),hi,tick,1e9*tick/t.nodes,t.nodes/double(M),double((sum2-sum*sum/M)/(M-1)/M*tick));
        fflush(stdout);
    }
}
