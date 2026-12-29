// Enumerate closed cubic circuits of excess zero or two by their
// multiset of signed dyadic row frequencies, then match equal magnitudes.
// sub12-balance rows excess output. See notes/sub12.md.
#include "sub12_common.hpp"

namespace {
struct Block {
    int c=0,k=0,value[4]{};
    static Block triple(int color,int height,int sign) {
        int x=2*height+sign;
        return {color,3,{x,x,(x+2)^1}};
    }
};
struct Search {
    Block block[2]{};
    int count=0,maxh=0;
    int target[N+2][4]{};
    int signed_count[N+2][4]{},extra[N+2][4]{};
    int active[N+2][2]{};
    int incidence[4][2*N+4]{};
    int val[4][N]{},equivalent[N]{};
    int used[N]{},unmatched[4]{};
    int touches[4][N]{};
    Diagram g;
    uint64_t samples=0, arrangements=0, leaves=0, good=0;
    // Choose the incidence with the fewest possible partners among
    // vertices reached so far. Identical unused row types are symmetric.
    void match(int remaining,int touched) {
        if(!remaining) {
            ++leaves;
            if(!Linear(g,true).circuit(g)) return;
            ++good;
            Linear f(g);
            assert(excess(goal,2*goal-f.dim)==budget);
            if(f.closure().edges()==g.edges()) record(g,flats[goal][budget]);
            return;
        }
        int best=N+1,c=-1,u=-1,choices=0;
        for(int j=0;j<4;++j) EACH(i,unmatched[j]&touched) {
            int candidates=touches[j][i]&unmatched[j]&~used[i];
            int k=bits(candidates);
            if(!k) return;
            if(k<best) {best=k;c=j;u=i;choices=candidates;}
        }
        if(c<0) return;
        EACH(v,choices) {
            if(!(touched>>v&1) && (equivalent[v]&~touched&choices)) continue;
            int B=(1<<u)|(1<<v);
            g.put(c,B);
            used[u]|=1<<v;used[v]|=1<<u;
            unmatched[c]^=B;
            match(remaining-1,touched|B);
            unmatched[c]^=B;
            used[u]^=1<<v;used[v]^=1<<u;
            g.clear(c,B);
        }
    }
    // Non-pair blocks have prescribed signed exponents. A frequency
    // (-1)^s 2^h is encoded here as 2h+s, so xor 1 reverses the sign.
    void choose_block(int j,int pos,int B,int touched,int first=0) {
        if(j==count) {
            ++arrangements;
            int remaining=0;
            for(int c=0;c<4;++c) remaining+=bits(unmatched[c]);
            assert(!(remaining&1));
            match(remaining/2,touched?touched:1);
            return;
        }
        int c=block[j].c;
        if(pos==block[j].k) {
            g.put(c,B);
            EACH(i,B) used[i]|=B^(1<<i);
            unmatched[c]^=B;
            choose_block(j+1,0,0,touched|B);
            unmatched[c]^=B;
            EACH(i,B) used[i]^=B^(1<<i);
            g.clear(c,B);
            return;
        }
        int x=block[j].value[pos];
        int candidates=incidence[c][x]&unmatched[c]&~B&~((1<<first)-1);
        EACH(i,candidates) {
            if(used[i]&B) continue;
            if(!(touched>>i&1) && (equivalent[i]&~touched&candidates)) continue;
            choose_block(j,pos+1,B|(1<<i),touched,pos+1<block[j].k && x==block[j].value[pos+1]?i+1:0);
        }
    }
    void assign(bool balanced) {
        ++samples;
        for(auto& r:incidence) fill(begin(r),end(r),0);
        fill(begin(unmatched),end(unmatched),0);
        int i=0;
        for(int h=0;h<=maxh;++h) for(int o=0;o<4;++o) for(int sign=0;sign<2;++sign) {
            int m=extra[h][o]+max(0,(1-2*sign)*signed_count[h][o]);
            for(int t=0;t<m;++t,++i) {
                equivalent[i]=((1<<t)-1)<<(i-t);
                for(int c=0;c<4;++c) if(o!=c) {
                    int a=logs[o][c];
                    int x=2*(h+(a&63))+((a>>6)^sign);
                    val[c][i]=x;
                    incidence[c][x]|=1<<i;
                    unmatched[c]|=1<<i;
                }
            }
        }
        assert(i==goal);
        for(int c=0;c<4;++c) EACH(v,unmatched[c]) {
            int possible=incidence[c][val[c][v]^1];
            touches[c][v]=possible;
        }
        if(!balanced) choose_block(0,0,0,0);
        else for(int h=0;h<=maxh+1;++h) if(incidence[0][2*h])
            for(int k=h;k<=maxh+1;++k) if(incidence[0][2*k]) {
                block[0]={0,4,{2*h,2*k,2*h+1,2*k+1}};
                choose_block(0,0,0,0);
            }
    }
    // A transition from level h to h+1 in the connected pair graph
    // requires an axis omission below and a diagonal omission above.
    void add_pairs(int first,int left,bool balanced) {
        int need=0;
        for(int h=0;h<maxh;++h) {
            if(!active[h][0]) {if(4*h+1<first) return;++need;}
            if(!active[h+1][1]) {if(4*(h+1)+3<first) return;++need;}
        }
        if(need>left) return;
        if(!left) {assign(balanced);return;}
        for(int j=first;j<4*(maxh+1);++j) {
            int h=j/4,c=j%4;
            ++extra[h][c];++active[h][c/2];
            add_pairs(j,left-1,balanced);
            --extra[h][c];--active[h][c/2];
        }
    }
    // At each level the four signed differences of type counts are
    // fixed by the block imbalances and the preceding level. Opposite
    // pairs of the same type fill any remaining positions.
    void start(bool balanced=false) {
        for(auto& r:target) fill(begin(r),end(r),0);
        if(!balanced) for(int j=0;j<count;++j) for(int i=0;i<block[j].k;++i) {
            int x=block[j].value[i];
            target[x/2][block[j].c]+=1-2*(x%2);
        }
        int prev_a=0,prev_b=0,required=0,highest=0;
        for(int h=0;h<=goal/2+1;++h) {
            auto [x,y,s,t]=target[h];
            int c=y-x+prev_a-prev_b,d=-x-y-prev_a-prev_b;
            if((c&1) || (d&1)) return;
            c/=2;d/=2;
            int a=s-t-d+c,b=s+t-d-c;
            if((a&1) || (b&1)) return;
            a/=2;b/=2;
            prev_a=a;prev_b=b;
            auto& r=signed_count[h];
            r[0]=a;r[1]=b;r[2]=c;r[3]=d;
            active[h][0]=abs(a)+abs(b);
            active[h][1]=abs(c)+abs(d);
            if(active[h][0]+active[h][1]) highest=h;
            required+=active[h][0]+active[h][1];
        }
        if(required>goal || (goal-required)%2 || highest>goal/2) return;
        for(maxh=highest;maxh<=goal/2;++maxh)
            add_pairs(0,(goal-required)/2,balanced);
    }
    void run() {
        g=Diagram(goal);
        if(!budget) {count=0;start();return;}
        count=1;
        start(true); // Four incidences consisting of two opposite pairs.
        for(int h=0;h<goal/2;++h) {
            int a=2*h;
            block[0]={0,4,{a,a,a+2,a+5}};
            start();
        }
        count=2;
        for(int h=0;h<=goal/2;++h) for(int b=0;b<3;++b)
            for(int k=0;k<=goal/2;++k) for(int s=0;s<2;++s) {
                block[0]=Block::triple(0,h,0);
                block[1]=Block::triple(b,k,s);
                start();
            }
    }
};
}
int main(int argc,char**argv) {
    if(argc!=4) return 2;
    init();goal=atoi(argv[1]);budget=atoi(argv[2]);
    if(goal<6 || goal>N || goal%2 || (budget!=0 && budget!=2)) return 2;
    auto& db=flats[goal][budget];
    if(db.read(argv[3])==-1) return 0;
    Search s;
    s.run();
    db.save(argv[3],-1,true);
    cerr<<"n="<<goal<<" d="<<budget<<" samples="<<s.samples<<" placements="<<s.arrangements
        <<" leaves="<<s.leaves<<" good="<<s.good<<" closed="<<db.size()<<" cpu="<<secs()<<"s\n";
}
