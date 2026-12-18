#pragma once
#include "common.hpp"
#include <memory>
#if defined(__AVX2__)
#include <immintrin.h>
#define RIM_VECTOR16 1
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define RIM_VECTOR16 1
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cstring>
#include <stdexcept>
namespace rim {
using namespace std;
constexpr int INF=900000000, K=13;
struct Stats { int peak_radius=0,k=0,tile=0,pilot=0,mass=0,mean_cells=0; long long hits=0; bool pass=false; };
// 2-bit hash is intentionally allowed to collide. Never discard a true match.
inline unsigned code(char c){return (unsigned(c)>>1)&3;}
inline unsigned word(const string& a,int i,int k){
    unsigned h=0;
    while(k--) h=(h<<2)+code(a[i++]);
    return h;
}
// Guide used ONLY for placement. Interpolate a monotone chain of sampled anchors.
inline vector<int> guide(const string& a,const string& b) {
    int n=a.size(), m=b.size(),T=n+m;
    vector<int> center(T+1);
    if(n<=3000 && m<=3000){
        // Stack-resident repeat-aware K=11 chaining for short/medium pairs (zero scratch heap allocs).
        constexpr int GK=11, stride=19, SSIZE=256, MAXS=164;
        constexpr unsigned bmask=SSIZE-1, kmask=(1u<<(2*GK))-1;
        auto bin=[&](unsigned v){return ((v*2654435761u)>>7)&bmask;};
        int16_t head[SSIZE],nxt[MAXS];
        uint8_t cnt[SSIZE]{};
        uint16_t spos[MAXS];
        unsigned skey[MAXS];
        memset(head,-1,sizeof head);
        int nseeds=0;
        for(int i=0;i+GK<=n && nseeds<MAXS;i+=stride,++nseeds){
            unsigned key=word(a,i,GK), bkt=bin(key);
            spos[nseeds]=uint16_t(i);skey[nseeds]=key;
            if(cnt[bkt]<4){nxt[nseeds]=head[bkt];head[bkt]=int16_t(nseeds);}
            if(cnt[bkt]<5)++cnt[bkt];
        }
        struct Hit{uint16_t i,j;};
        Hit hits[256]; int nh=0;
        unsigned h=0;
        for(int j=0;j<m;++j){
            h=((h<<2)+code(b[j]))&kmask;
            if(j<GK-1)continue;
            unsigned bkt=bin(h);
            if(cnt[bkt]==0||cnt[bkt]>4)continue;
            for(int e=head[bkt];e>=0;e=nxt[e])
                if(skey[e]==h && nh<256)hits[nh++]={uint16_t(spos[e]+GK/2),uint16_t(j-GK/2)};
        }
        int dp[256],par[256];
        int best_idx=-1,best_sc=-100000000;
        for(int u=0;u<nh;++u){
            int ui=hits[u].i, uj=hits[u].j;
            int best=60-min(80,abs(ui-uj)), bp=-1;
            int lo=max(0,u-24), col_hits=0;
            for(int v=u-1;v>=lo;--v){
                int vi=hits[v].i, vj=hits[v].j;
                if(uj-vj>1200)break;
                if(vi>=ui || vj>=uj)continue;
                int dd=abs((ui-vi)-(uj-vj));
                int gap_pen=(dd==0)?0:min(6+2*dd,24+dd);
                int sc=dp[v]+60-min(220,gap_pen);
                if(sc>best){best=sc;bp=v;}
                if(dd==0 && ui-vi<=60 && ++col_hits>=2)break;
            }
            dp[u]=best;par[u]=bp;
            int end_sc=best-min(80,abs((n-ui)-(m-uj)));
            if(end_sc>best_sc){best_sc=end_sc;best_idx=u;}
        }
        pair<int,int> anchors[258]; int na=0;
        anchors[na++]={n,m};
        for(int v=best_idx;v!=-1;v=par[v])anchors[na++]={hits[v].i,hits[v].j};
        anchors[na++]={0,0};
        int x=0,y=0;
        for(int l=na-2;l>=0;l--){
            auto [i,j]=anchors[l];
            int dt=i+j-x-y;
            if(dt){
                int cur=x,err=dt/2;
                for(int step=1;step<=dt;++step){
                    err+=i-x;int move=err>=dt;err-=move*dt;cur+=move;center[x+y+step]=cur;
                }
            }
            x=i;y=j;
        }
        return center;
    }
    if(n<=65000 && m<=65000){
        // Repeat-aware K=12 chaining (up to 4 occurrences per bucket) with concave gap penalty.
        constexpr int GK=12, stride=7;
        int size=1024;
        while(size<n/2)size*=2;
        const unsigned bmask=unsigned(size-1), kmask=(1u<<(2*GK))-1;
        auto bin=[&](unsigned v){return ((v*2654435761u)>>7)&bmask;};
        int nseeds=(n>=GK)?(n-GK)/stride+1:0;
        vector<int16_t> head(size,-1),nxt(nseeds,-1);
        vector<uint8_t> cnt(size,0);
        vector<uint16_t> spos(nseeds);
        vector<unsigned> skey(nseeds);
        for(int idx=0,i=0;i+GK<=n;i+=stride,++idx){
            unsigned key=word(a,i,GK), bkt=bin(key);
            spos[idx]=uint16_t(i);skey[idx]=key;
            if(cnt[bkt]<4){nxt[idx]=head[bkt];head[bkt]=int16_t(idx);}
            if(cnt[bkt]<5)++cnt[bkt];
        }
        struct Hit{uint16_t i,j;};
        vector<Hit> hits;hits.reserve(nseeds+4);
        unsigned h=0;
        for(int j=0;j<m;++j){
            h=((h<<2)+code(b[j]))&kmask;
            if(j<GK-1)continue;
            unsigned bkt=bin(h);
            if(cnt[bkt]==0||cnt[bkt]>4)continue;
            if(hits.size()>=2*size_t(nseeds))break;
            for(int e=head[bkt];e>=0;e=nxt[e])
                if(skey[e]==h)hits.push_back({uint16_t(spos[e]+GK/2),uint16_t(j-GK/2)});
        }
        int nh=int(hits.size());
        vector<int> dp(nh,60),par(nh,-1);
        vector<int> bit_sc(nseeds+2,-100000000), bit_idx(nseeds+2,-1);
        auto bit_upd=[&](int p,int sc,int id){
            for(;p<=nseeds+1;p+=p&-p) if(sc>bit_sc[p]){bit_sc[p]=sc;bit_idx[p]=id;}
        };
        auto bit_qry=[&](int p){
            int bs=-100000000, bi=-1;
            for(;p>0;p-=p&-p) if(bit_sc[p]>bs){bs=bit_sc[p];bi=bit_idx[p];}
            return std::pair<int,int>{bs,bi};
        };
        int best_idx=-1,best_sc=-100000000,flush_u=0;
        for(int u=0;u<nh;++u){
            int ui=hits[u].i, uj=hits[u].j;
            while(flush_u<u && hits[flush_u].j<uj){
                int fb=(int(hits[flush_u].i)-GK/2)/stride+1;
                if(fb>=1 && fb<=nseeds+1) bit_upd(fb,dp[flush_u],flush_u);
                ++flush_u;
            }
            int best=60-min(80,abs(ui-uj)), bp=-1;
            int ub=(ui-GK/2)/stride;
            if(ub>0){
                auto [gs,gi]=bit_qry(min(ub,nseeds+1));
                if(gi>=0 && gs+60-220>best){best=gs+60-220;bp=gi;}
            }
            int lo=max(0,u-160);
            int col_hits=0;
            for(int v=u-1;v>=lo;--v){
                int vi=hits[v].i, vj=hits[v].j;
                if(uj-vj>2400)break;
                if(vi>=ui || vj>=uj)continue;
                int dd=abs((ui-vi)-(uj-vj));
                int gap_pen=(dd==0)?0:min(6+2*dd,24+dd);
                int sc=dp[v]+60-min(220,gap_pen);
                if(sc>best){best=sc;bp=v;}
                if(dd==0 && ui-vi<=42 && ++col_hits>=2)break;
            }
            dp[u]=best;par[u]=bp;
            int end_sc=best-min(80,abs((n-ui)-(m-uj)));
            if(end_sc>best_sc){best_sc=end_sc;best_idx=u;}
        }
        vector<pair<int,int>> anchors{{n,m}};
        for(int v=best_idx;v!=-1;v=par[v])anchors.emplace_back(hits[v].i,hits[v].j);
        anchors.emplace_back(0,0);
        int x=0,y=0;
        for(int l=int(anchors.size())-2;l>=0;l--){
            auto [i,j]=anchors[l];
            int dt=i+j-x-y;
            if(dt){
                int cur=x,err=dt/2;
                for(int step=1;step<=dt;++step){
                    err+=i-x;int move=err>=dt;err-=move*dt;cur+=move;center[x+y+step]=cur;
                }
            }
            x=i;y=j;
        }
        return center;
    }
    vector<int> last,idx;
    struct Hit{int i,j,par;};
    vector<Hit> hits;
    int size=1024;
    while(size<n/3)size*=2;
    vector<int> table(size,-1);
    auto bin=[&](unsigned v){return ((v*2654435761u)>>7)&(size-1);};
    for (int i=0;i+K<=n;i+=17) table[bin(word(a,i,K))]=i;
    unsigned h=0;
    for(int j=0;j<m;j++){
        h=((h<<2)+code(b[j]))&((1u<<(2*K))-1);
        if(j<K-1)continue;
        int i=table[bin(h)];
        if(i<0||word(a,i,K)!=h)continue;
        table[bin(h)]=-1;
        int l=lower_bound(last.begin(),last.end(),i)-last.begin();
        hits.push_back({i+K/2,j-K/2,l?idx[l-1]:-1});
        if(l==(int)last.size())last.push_back(i),idx.push_back(hits.size()-1);
        else last[l]=i,idx[l]=hits.size()-1;
    }
    vector<pair<int,int>> anchors{{n,m}};
    for (int v=idx.empty()?-1:idx.back();v!=-1;v=hits[v].par) anchors.emplace_back(hits[v].i,hits[v].j);
    anchors.emplace_back(0,0);
    int x=0,y=0;
    // Reject sharp changes of diagonal unless several later anchors
    // support the new diagonal. Only proposal quality depends on this test.
    for(int l=(int)anchors.size()-2;l>=0;l--){
        auto [i,j]=anchors[l];
        if(l&&abs((i-x)-(j-y))>12+(i-x+j-y)/9){
            int support=0;
            for(int a=l-1;a>0&&a>=l-9;a--){
                auto [u,v]=anchors[a];
                if(abs((u-i)-(v-j))<=16+(u-i+v-j)/24)support++;
            }
            if(support<5)continue;
        }
        int dt=i+j-x-y;
        if(dt){
            // Incremental form of x+floor((s*(i-x)+dt/2)/dt).
            int a=x,err=dt/2;
            for(int step=1;step<=dt;++step){
                err+=i-x;int move=err>=dt;err-=move*dt;a+=move;center[x+y+step]=a;
            }
        }
        x=i;y=j;
    }
    return center;
}
struct Gates{
    // Bucket the two inner rims by tile. The maximum intercept is shared
    // across all valid re-entry vertices in a tile.
    struct Sink {int i,j; long long val;};
    vector<Sink> sinks[2];
    int r,k,L,n,m,x,O,mass,alpha=0;
    int sh;
    static constexpr int BAND2D=64;
    vector<int> raw;
    int* raw_p=nullptr;
    int* raw_buf(){return raw_p?raw_p:(raw.empty()?nullptr:raw.data());}
    vector<int> need,needL,needR,cut,rebate;
    vector<int32_t> VL,VR;
    vector<int> baseL,baseR;
    int32_t VL_s[1024],VR_s[1024];
    int baseL_s[64],baseR_s[64];
    int32_t *VLp=nullptr,*VRp=nullptr;
    int *baseLp=nullptr,*baseRp=nullptr;
    int M_tiles=0,stride2d=0;
    bool has_2d=false;
    long long visits=0;
    Gates(int r,int k,int L,int n,int m,Costs c,int mass):r(r),k(k),L(L),n(n),m(m),x(c.x),O(max(c.o,c.o2)),mass(mass),sh((L&(L-1))?-1:__builtin_ctz(unsigned(L))){}
    void enable_directional(Costs c){
        if(sh<0 || (n/L+1)>1024){alpha=0;return;}
        long long g_int=1LL*mass*x;
        int emin=c.dual()?min(c.e,c.e2):c.e;
        long long a1=2LL*k*emin-g_int;
        long long a2=2LL*k*(c.o+c.e)-g_int-2LL*g_int*(k-1);
        if(c.dual())a2=min(a2,2LL*k*(c.o2+c.e2)-g_int-2LL*g_int*(k-1));
        alpha=int(max(0LL,min(a1,a2)));
    }
    void add(int i,int j,int price,int side){
        // Case A (starts diagonal): S<=G+1, all G gap runs open after p -> 0 p-side O.
        // Case B (starts gap, possibly inherited at p): S<=G, runs 2..G open after p, run 1 pays >=g*l1 -> 0 p-side O.
        // Only one +O is needed at q for resuming the optimal suffix after splicing the pilot prefix.
        // Directional potential (Theorem 1B): -alpha*(i-j) on left exterior (side=0), -alpha*(j-i) on right exterior (side=1).
        long long dir=side?1LL*alpha*(j-i):1LL*alpha*(i-j);
        long long u=2LL*k*(price+O)-1LL*mass*x*(i+j)-dir+2*mass*x*(k-1);
        auto& v=sinks[side];
        if(sh>=0)i>>=sh,j>>=sh;else i/=L,j/=L;
        if(v.empty()||v.back().i!=i||v.back().j!=j)v.push_back({i,j,u});
        else v.back().val=max(v.back().val,u);
    }
    bool build(const string& a,const string& b,const vector<int>& center,long long limit){
        int N=n/L+1,M=m/L+1;
        M_tiles=M;
        has_2d=false;
        auto run_dp=[&]<class I,class Idx,bool Single15>()->bool{
            constexpr I neg = []() constexpr -> I {
                if constexpr(sizeof(I)==4) return I(-1000000000);
                else return I(-(1LL<<60));
            }();
            constexpr Idx EMPTY=sizeof(Idx)==2?Idx(0xFFFFu):Idx(-1);
            vector<I> dpL_v,dpR_v,bothL_v,bothR_v;
            I dpL_s[128],dpR_s[128],bothL_s[256],bothR_s[256];
            I *dpL_p,*dpR_p,*bothL_p,*bothR_p;
            if(N<=128 && M<=128){
                for(int j=0;j<M;++j){dpL_s[j]=neg;dpR_s[j]=neg;}
                for(int j=0;j<N+M;++j){bothL_s[j]=neg;bothR_s[j]=neg;}
                dpL_p=dpL_s;dpR_p=dpR_s;bothL_p=bothL_s;bothR_p=bothR_s;
            }else{
                dpL_v.assign(M,neg);dpR_v.assign(M,neg);bothL_v.assign(N+M,neg);bothR_v.assign(N+M,neg);
                dpL_p=dpL_v.data();dpR_p=dpR_v.data();bothL_p=bothL_v.data();bothR_p=bothR_v.data();
            }
            // Compact banded 2D storage: stride2d = min(M, BAND2D) tiles outward from colL / colR per row.
            const bool store2d=(sizeof(I)==4 && sh>=0 && N<=1024);
            const int s2d=min(M,N>512?128:BAND2D);
            if(store2d){
                stride2d=s2d;
                if(N<=64 && N*s2d<=1024){
                    VLp=VL_s;VRp=VR_s;baseLp=baseL_s;baseRp=baseR_s;
                }else{
                    VL.resize(size_t(N)*s2d);VR.resize(size_t(N)*s2d);
                    baseL.resize(N);baseR.resize(N);
                    VLp=VL.data();VRp=VR.data();baseLp=baseL.data();baseRp=baseR.data();
                }
                has_2d=true;
            }
            int bits=min(2*k,18);
            const bool grouped8=(mass==2 && k==8 && sh>=0);
            const bool grouped9=(mass==2 && k==9 && sh>=0);
            const bool compact8=(grouped8 && Single15 && m<=3500);
            const unsigned c8_mask=(m<=1800)?2047u:8191u;
            vector<Idx> head_v,nxt_v;
            Idx head_s[8192],nxt_s[3504];
            uint16_t bkey_s[3504];
            uint64_t b8_0_s[1024],b8_1_s[1024];
            uint16_t b8_2_s[4096];
            vector<uint16_t> bkey;
            vector<uint64_t> b8_0_v,b8_1_v;
            vector<uint16_t> b8_2_v;
            vector<uint64_t> blocks;
            Idx *head_p,*nxt_p;
            uint16_t *bkey_p=nullptr;
            uint64_t *b8_0=nullptr,*b8_1=nullptr;
            uint16_t *b8_2=nullptr;
            if(compact8){
                memset(head_s,0xFF,size_t(c8_mask+1)*sizeof(Idx));
                memset(nxt_s,0xFF,size_t(m)*sizeof(Idx));
                memset(b8_0_s,0,sizeof b8_0_s);
                memset(b8_1_s,0,sizeof b8_1_s);
                memset(b8_2_s,0,sizeof b8_2_s);
                head_p=head_s; nxt_p=nxt_s; bkey_p=bkey_s;
                b8_0=b8_0_s; b8_1=b8_1_s; b8_2=b8_2_s;
            }else{
                head_v.assign(1<<bits,EMPTY); nxt_v.assign(m,EMPTY);
                head_p=head_v.data(); nxt_p=nxt_v.data();
                if(grouped8){
                    b8_0_v.assign(1024,0);b8_1_v.assign(1024,0);b8_2_v.assign(4096,0);
                    b8_0=b8_0_v.data();b8_1=b8_1_v.data();b8_2=b8_2_v.data();
                }else if(grouped9)blocks.resize(3*4096);
            }
            unsigned mask=(1u<<bits)-1;
            unsigned h=0;
            for(int j=0;j<m;j++){
                h=((h<<2)|code(b[j]))&mask;
                if(j+1<k)continue;
                int p=j-k+1;
                if(grouped8){
                    b8_0[h>>6]|=1ULL<<(h&63);
                    b8_1[(h&63)|((h>>6)&960)]|=1ULL<<((h>>6)&63);
                    b8_2[h&4095]|=uint16_t(1u<<(h>>12));
                }else if(grouped9){
                    blocks[h>>6]|=1ULL<<(h&63);
                    blocks[4096+(h&63)+((h>>6)&4032)]|=1ULL<<((h>>6)&63);
                    blocks[8192+(h&4095)]|=1ULL<<(h>>12);
                }
                if(compact8){
                    bkey_p[p]=uint16_t(h);
                    unsigned bkt=h&c8_mask;
                    nxt_p[p]=head_p[bkt];head_p[bkt]=Idx(p);
                }else if constexpr(Single15){
                    uint16_t cur=head_p[h];
                    if(cur==0xFFFFu)head_p[h]=uint16_t(p);
                    else{nxt_p[p]=cur&0x7FFFu;head_p[h]=uint16_t(p|0x8000u);}
                }else{
                    nxt_p[p]=head_p[h];head_p[h]=Idx(p);
                }
            }
            vector<int> count_v;
            int count_s[128];
            int* __restrict__ cnt;
            if(M<=128){memset(count_s,0,size_t(M)*sizeof(int));cnt=count_s;}
            else{count_v.assign(M,0);cnt=count_v.data();}
            int below=n+m,above=n+m;
            int colL=M,colR=M-1;
            unsigned hv=0;
            for(int i=n-1;i>=max(0,n-k+1);i--)hv=(hv>>2)|(code(a[i])<<(2*k-2));
            int tile_shift=max(0,sh);
            static const auto around6=[](){
                std::array<uint64_t,64> masks{};
                for(int l=0;l<64;l++)for(int bit=0;bit<6;bit+=2)for(int d=1;d<=3;d++)
                    masks[l]|=1ULL<<(l^(d<<bit));
                return masks;
            }();
            static const auto around4=[](){
                std::array<uint16_t,16> masks{};
                for(int l=0;l<16;l++)for(int bit=0;bit<4;bit+=2)for(int d=1;d<=3;d++)
                    masks[l]|=uint16_t(1u<<(l^(d<<bit)));
                return masks;
            }();
            const Idx* __restrict__ hp=head_p;
            const Idx* __restrict__ np=nxt_p;
            const uint16_t* __restrict__ bkp=bkey_p;
            long long vis=visits;
            int prev_colR=M-1;
            for(int row=N-1;row>=0;row--){
                int i_min=row*L, i_max=min(n,(row+1)*L-1);
                while(colL>0 && i_min-center[i_min+min(m,colL*L-1)]<=-r)colL--;
                while(colR>=0 && i_max-center[i_max+colR*L]<r)colR--;
                for(int j=colR+1;j<=prev_colR;j++)dpR_p[j]=neg;
                prev_colR=colR;
                while(!sinks[0].empty()&&sinks[0].back().i==row){
                    auto z=sinks[0].back();sinks[0].pop_back();
                    if(z.j>=colL)dpL_p[z.j]=max(dpL_p[z.j],I(z.val));
                }
                while(!sinks[1].empty()&&sinks[1].back().i==row){
                    auto z=sinks[1].back();sinks[1].pop_back();
                    if(z.j<=colR)dpR_p[z.j]=max(dpR_p[z.j],I(z.val));
                }
                for(int i=min(n-k,(row+1)*L-1);i>=row*L;i--){
                    hv=(hv>>2)|(code(a[i])<<(2*k-2));
                    while(below>=0&&center[below]>=i-r)--below;
                    while(above>=0&&center[above]>i+r)--above;
                    int left=below+1-i;
                    unsigned span=above-below-1;
                    auto visit_key=[&]<int Gain>(unsigned key){
                        if(compact8){
                            for(uint16_t jj=hp[key&c8_mask];jj!=0xFFFFu;jj=np[jj]){
                                if(bkp[jj]!=uint16_t(key))continue;
                                ++vis;
                                int j=int(jj);
                                if constexpr(Gain==1) cnt[j>>tile_shift]+=(unsigned(j-left)>span);
                                else cnt[j>>tile_shift]+=Gain*(unsigned(j-left)>span);
                            }
                            return true;
                        }
                        if constexpr(Single15){
                            uint16_t v=hp[key];
                            if(!(v&0x8000u)){
                                ++vis;
                                int j=int(v);
                                if constexpr(Gain==1) cnt[j>>tile_shift]+=(unsigned(j-left)>span);
                                else cnt[j>>tile_shift]+=Gain*(unsigned(j-left)>span);
                                return true;
                            }
                            for(uint16_t jj=v&0x7FFFu;jj!=0xFFFFu;jj=np[jj]){
                                ++vis;
                                int j=int(jj);
                                if constexpr(Gain==1) cnt[j>>tile_shift]+=(unsigned(j-left)>span);
                                else cnt[j>>tile_shift]+=Gain*(unsigned(j-left)>span);
                            }
                            return true;
                        }else{
                            for(Idx jj=hp[key];jj!=EMPTY;jj=np[jj]){
                                ++vis;
                                int j=int(jj);
                                if constexpr(Gain==1) cnt[j>>tile_shift]+=(unsigned(j-left)>span);
                                else cnt[j>>tile_shift]+=Gain*(unsigned(j-left)>span);
                            }
                            return true;
                        }
                    };
                    if(grouped8){
                        unsigned lo=hv&63,mid=(hv>>6)&63,hi=hv>>12;
                        uint64_t w0=b8_0[hv>>6];
                        if(w0&(1ULL<<lo))visit_key.template operator()<2>(hv);
                        for(uint64_t p=w0&around6[lo];p;p&=p-1)
                            visit_key.template operator()<1>((hv&~63u)|__builtin_ctzll(p));
                        for(uint64_t q=b8_1[lo|(hi<<6)]&around6[mid];q;q&=q-1)
                            visit_key.template operator()<1>((hv&~4032u)|(__builtin_ctzll(q)<<6));
                        for(unsigned rm=b8_2[hv&4095]&around4[hi];rm;rm&=rm-1)
                            visit_key.template operator()<1>((hv&4095u)|(__builtin_ctz(rm)<<12));
                        if(__builtin_expect(vis>limit,0)){visits=vis;return false;}
                        continue;
                    }
                    if(grouped9){
                        unsigned lo=hv&63,mid=(hv>>6)&63,hi=hv>>12;
                        uint64_t w0=blocks[hv>>6];
                        if(w0&(1ULL<<lo))visit_key.template operator()<2>(hv);
                        for(uint64_t p=w0&around6[lo];p;p&=p-1)
                            visit_key.template operator()<1>((hv&~63u)|__builtin_ctzll(p));
                        for(uint64_t q=blocks[4096+lo+(hi<<6)]&around6[mid];q;q&=q-1)
                            visit_key.template operator()<1>((hv&~4032u)|(__builtin_ctzll(q)<<6));
                        for(uint64_t rm=blocks[8192+(hv&4095)]&around6[hi];rm;rm&=rm-1)
                            visit_key.template operator()<1>((hv&4095u)|(__builtin_ctzll(rm)<<12));
                        if(__builtin_expect(vis>limit,0)){visits=vis;return false;}
                        continue;
                    }
                    auto emit=[&](unsigned key,int gain){
                        if constexpr(Single15){
                            uint16_t v=hp[key&mask];
                            if(v==0xFFFFu)return true;
                            if(!(v&0x8000u)){
                                if(++vis>limit){visits=vis;return false;}
                                int j=int(v);
                                if(2*k>bits && word(b,j,k)!=key)return true;
                                int c=sh<0?j/L:j>>tile_shift;
                                cnt[c]+=gain*(unsigned(j-left)>span);
                                return true;
                            }
                            for(uint16_t jj=v&0x7FFFu;jj!=0xFFFFu;jj=np[jj]){
                                if(++vis>limit){visits=vis;return false;}
                                int j=int(jj);
                                if(2*k>bits && word(b,j,k)!=key)continue;
                                int c=sh<0?j/L:j>>tile_shift;
                                cnt[c]+=gain*(unsigned(j-left)>span);
                            }
                            return true;
                        }else{
                            for(Idx jj=hp[key&mask];jj!=EMPTY;jj=np[jj]){
                                if(++vis>limit){visits=vis;return false;}
                                int j=int(jj);
                                if(2*k>bits && word(b,j,k)!=key)continue;
                                int c=sh<0?j/L:j>>tile_shift;
                                cnt[c]+=gain*(unsigned(j-left)>span);
                            }
                            return true;
                        }
                    };
                    if(!emit(hv,mass))return false;
                    if(mass==2)for(int bit=0;bit<2*k;bit+=2)
                        for(unsigned d=1;d<=3;d++)if(!emit(hv^(d<<bit),1))return false;
                }
                // Core-separated backward tile DP: left exterior (u <= -r) uses only sinks[0] and col >= colL;
                // right exterior (u >= +r) uses only sinks[1] and col <= colR.
                const int cap_c=mass*L;
                const I mul=I(2*x);
                for(int j=0;j<M;j++){
                    int c=cnt[j];
                    cnt[j]=int(mul)*(c<cap_c?c:cap_c);
                }
                I rightL=neg;
                I* __restrict__ dL=dpL_p;
                I* __restrict__ bL=bothL_p+row;
                for(int j=M-1;j>=colL;j--){
                    I cur=dL[j];
                    if(cur>rightL)rightL=cur;
                    rightL+=I(cnt[j]);
                    dL[j]=rightL;
                }
                for(int j=colL;j<M;j++){
                    I v=dL[j];
                    if(alpha && v>neg/2)v+=I(1LL*alpha*(min(n,(row+1)*L-1)-j*L));
                    if(v>bL[j])bL[j]=v;
                }
                if(store2d){
                    baseLp[row]=colL;
                    int32_t* vL=VLp+size_t(row)*s2d;
                    int limL=min(s2d,M-colL);
                    for(int d=0;d<limL;++d)vL[d]=int32_t(dL[colL+d]);
                    for(int d=limL;d<s2d;++d)vL[d]=int32_t(neg);
                }
                I rightR=neg;
                I* __restrict__ dR=dpR_p;
                I* __restrict__ bR=bothR_p+row;
                for(int j=colR;j>=0;j--){
                    I cur=dR[j];
                    if(cur>rightR)rightR=cur;
                    rightR+=I(cnt[j]);
                    dR[j]=rightR;
                }
                for(int j=0;j<=colR;j++){
                    I v=dR[j];
                    if(alpha && v>neg/2)v+=I(1LL*alpha*(min(m,(j+1)*L-1)-row*L));
                    if(v>bR[j])bR[j]=v;
                }
                if(store2d){
                    baseRp[row]=colR;
                    int32_t* vR=VRp+size_t(row)*s2d;
                    int limR=min(s2d,colR+1);
                    for(int d=0;d<limR;++d)vR[d]=int32_t(dR[colR-d]);
                    for(int d=limR;d<s2d;++d)vR[d]=int32_t(neg);
                }
                memset(cnt,0,size_t(M)*sizeof(int));
            }
            visits=vis;
            rebate.resize(L);
            for(int u=0;u<L;u++)rebate[u]=(L-1-u)*mass*x/(2*k);
            need.resize(N+M);needL.resize(N+M);needR.resize(N+M);
            for(int i=0;i<N+M;i++){
                long long vL=max(bothL_p[i],i?bothL_p[i-1]:neg);
                long long vR=max(bothR_p[i],i?bothR_p[i-1]:neg);
                needL[i]=int(max<long long>(0,(vL+1LL*mass*x*((i+1)*L-1)+2*k-1)/(2*k)));
                needR[i]=int(max<long long>(0,(vR+1LL*mass*x*((i+1)*L-1)+2*k-1)/(2*k)));
                need[i]=max(needL[i],needR[i]);
            }
            return true;
        };
        if(n+m<4000000){
            if(m<32767)return run_dp.template operator()<int32_t,uint16_t,true>();
            if(m<65535)return run_dp.template operator()<int32_t,uint16_t,false>();
            return run_dp.template operator()<int32_t,int,false>();
        }
        return run_dp.template operator()<long long,int,false>();
    }
};
constexpr int CS=512;
template<class Cell=int> struct Sweep{
    static constexpr bool small=sizeof(Cell)==2;
    static constexpr int inf=small?32767:INF;
    int basecost=0;
    const string &a,&b; Costs c;
    const vector<int>& center;
    int n,m,T,W,s,h,r,cs_snap;
    vector<char> ap,bp;
    vector<Cell> buf,check; vector<int> idx,snap_base;
    vector<int16_t> lo_w,hi_w;
    vector<uint16_t> widths;
    vector<uint16_t> direct_slab;
    vector<int> direct_off;
    bool direct_ok=false;
    long long work=0;
    int dirty=0;
    Sweep(const string& a,const string& b,Costs c,const vector<int>& center,int W,int r):
        a(a),b(b),c(c),center(center),n(a.size()),m(b.size()),T(n+m),W(W),s(2*W+96),h(c.dual()?5:3),r(r),
        cs_snap(W>=2048?4096:CS),
        ap(n+2*W+8),bp(m+2*W+8),buf(3*s*h,inf),idx(T/cs_snap+1),snap_base(T/cs_snap+1,0),lo_w(T+1,0),hi_w(T+1,0),widths(T+1,0){
        copy(a.begin(),a.end(),ap.begin()+W+2);
        reverse_copy(b.begin(),b.end(),bp.begin()+W+2);
    }
    Cell* row(int t){return buf.data()+((t+3)%3)*h*s+16+W;}
    void snapshot(int t,bool write){
        int L=t?min(int(lo_w[t]),int(lo_w[t-1])):int(lo_w[t]);
        int H=t?max(int(hi_w[t]),int(hi_w[t-1])):int(hi_w[t]);
        int span=H-L;
        int size=span*(h+1);
        if(write){idx[t/cs_snap]=check.size();snap_base[t/cs_snap]=basecost;check.resize(check.size()+size);}
        else {
            // All other entries are already infinity: only the final three
            // live ranges of the previous replay can have been written.
            for(int v=max(0,dirty-2);v<=dirty;v++)
                for(int j=0;j<h;j++)fill(row(v)+j*s+lo_w[v],row(v)+j*s+hi_w[v],inf);
        }
        Cell* out=check.data()+idx[t/cs_snap];
        for(int j=0;j<=h;j++){
            Cell* p=(j<h?row(t)+j*s:row(t-1))+L;
            memcpy(write?out:p,write?p:out,span*sizeof(Cell));out+=span;
        }
    }
    // Each row is addressed by signed displacement i-center[t]. All values
    // outside the most recent computed range must be infinity, including when
    // a rotating buffer slot is reused for a narrower row.
    template<bool D,bool Trace=false,bool Pilot=false> [[gnu::always_inline]] inline void advance(int t,int lo_r,int hi_r,uint16_t* dest=nullptr){
        const int s=Pilot?128:this->s, W=Pilot?16:this->W;
        int ci=center[t],cj=t-ci;
        int step=ci-center[t-1],da=t>1?ci-center[t-2]-1:0;
        Cell * __restrict__ H=row(t);
        Cell * __restrict__ prev=row(t-1)+step;
        Cell * __restrict__ diag=row(t-2)+da;
        const char *aa=ap.data()+ci+1+W, *bb=bp.data()+m-cj+2+W;
        int x=c.x,e=c.e,o=c.o,e2=c.e2,o2=c.o2;
        int stride=s;
        #ifdef RIM_VECTOR16
        if constexpr(small){
            // Trace words encode 16 cells per plane, identically on both ISAs.
            #if defined(__AVX2__)
            using V=__m256i;
            constexpr int lanes=16;
            auto load=[](const int16_t* p){return _mm256_loadu_si256((const V*)p);};
            auto store=[](int16_t* p,V v){_mm256_storeu_si256((V*)p,v);};
            auto plus=[](V v,int x){return _mm256_adds_epi16(v,_mm256_set1_epi16(x));};
            auto mn=[](V a,V b){return _mm256_min_epi16(a,b);};
            auto delta=[&](int u){
                auto eq=_mm_cmpeq_epi8(_mm_loadu_si128((const __m128i*)(aa+u)),_mm_loadu_si128((const __m128i*)(bb+u)));
                return _mm256_andnot_si256(_mm256_cvtepi8_epi16(eq),_mm256_set1_epi16(x));
            };
            auto score=[](V v,V cost){return _mm256_adds_epi16(v,cost);};
            auto flags=[](uint16_t* p,V a,V b,V c,V d,int){
                auto joined=_mm256_packs_epi16(_mm256_cmpeq_epi16(a,b),_mm256_cmpeq_epi16(c,d));
                unsigned z=_mm256_movemask_epi8(_mm256_permute4x64_epi64(joined,0xd8));
                memcpy(p,&z,4);
            };
            #else
            using V=int16x8_t;
            const V vx=vdupq_n_s16(x),ve=vdupq_n_s16(e),voe=vdupq_n_s16(o+e);
            const V ve2=vdupq_n_s16(e2),voe2=vdupq_n_s16(o2+e2);
            V prev_q=vdupq_n_s16(prev[lo_r-1]);
            V prev_d=vdupq_n_s16(prev[lo_r-1+s]);
            V prev_f=D?vdupq_n_s16(prev[lo_r-1+3*s]):vx;
            auto do_half=[&](int u,V mm){
                V best=vqaddq_s16(vld1q_s16(diag+u),mm);
                V q=vld1q_s16(prev+u);
                V p=vextq_s16(prev_q,q,7);prev_q=q;
                V cd=vld1q_s16(prev+u+s);
                V vd=vqaddq_s16(vextq_s16(prev_d,cd,7),ve);prev_d=cd;
                V vi=vqaddq_s16(vld1q_s16(prev+u+2*s),ve);
                V d=vminq_s16(vqaddq_s16(p,voe),vd);
                V z=vminq_s16(vqaddq_s16(q,voe),vi);
                best=vminq_s16(best,vminq_s16(d,z));
                vst1q_s16(H+u+s,d);vst1q_s16(H+u+2*s,z);
                V vf{},vg{},f{},g{};
                if constexpr(D){
                    V cf=vld1q_s16(prev+u+3*s);
                    vf=vqaddq_s16(vextq_s16(prev_f,cf,7),ve2);prev_f=cf;
                    vg=vqaddq_s16(vld1q_s16(prev+u+4*s),ve2);
                    f=vminq_s16(vqaddq_s16(p,voe2),vf);
                    g=vminq_s16(vqaddq_s16(q,voe2),vg);
                    best=vminq_s16(best,vminq_s16(f,g));
                    vst1q_s16(H+u+3*s,f);vst1q_s16(H+u+4*s,g);
                }
                vst1q_s16(H+u,best);
                if constexpr(Trace){
                    uint8x8_t acc=vand_u8(vmovn_u16(vceqq_s16(best,d)),vdup_n_u8(1));
                    acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(best,z)),vdup_n_u8(2)));
                    acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(d,vd)),vdup_n_u8(4)));
                    acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(z,vi)),vdup_n_u8(8)));
                    if constexpr(D){
                        acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(best,f)),vdup_n_u8(16)));
                        acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(best,g)),vdup_n_u8(32)));
                        acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(f,vf)),vdup_n_u8(64)));
                        acc=vorr_u8(acc,vand_u8(vmovn_u16(vceqq_s16(g,vg)),vdup_n_u8(128)));
                    }
                    vst1_u8((uint8_t*)dest,acc);
                    dest+=4;
                }
            };
            int u=lo_r;
            for(;u+16<=hi_r;u+=16){
                uint8x16_t eq16=vceqq_u8(vld1q_u8((const uint8_t*)(aa+u)),vld1q_u8((const uint8_t*)(bb+u)));
                do_half(u,vbicq_s16(vx,vmovl_s8(vreinterpret_s8_u8(vget_low_u8(eq16)))));
                do_half(u+8,vbicq_s16(vx,vmovl_s8(vreinterpret_s8_u8(vget_high_u8(eq16)))));
            }
            for(;u<hi_r;u+=8){
                uint8x8_t eq8=vceq_u8(vld1_u8((const uint8_t*)(aa+u)),vld1_u8((const uint8_t*)(bb+u)));
                do_half(u,vbicq_s16(vx,vmovl_s8(vreinterpret_s8_u8(eq8))));
            }
            #endif
            #if defined(__AVX2__)
            for(int u=lo_r;u<hi_r;u+=lanes){
                V best=score(load(diag+u),delta(u));
                V p=load(prev+u-1),q=load(prev+u);
                V vd=plus(load(prev+u-1+s),e),vi=plus(load(prev+u+2*s),e);
                V d=mn(plus(p,o+e),vd),z=mn(plus(q,o+e),vi);
                best=mn(best,mn(d,z));
                store(H+u+s,d);store(H+u+2*s,z);
                V vf{},vg{},f{},g{};
                if constexpr(D){
                    vf=plus(load(prev+u-1+3*s),e2);vg=plus(load(prev+u+4*s),e2);
                    f=mn(plus(p,o2+e2),vf);g=mn(plus(q,o2+e2),vg);
                    best=mn(best,mn(f,g));
                    store(H+u+3*s,f);store(H+u+4*s,g);
                }
                store(H+u,best);
                if constexpr(Trace){
                    flags(dest,best,d,best,z,0);
                    flags(dest+2,d,vd,z,vi,0);
                    if constexpr(D){
                        flags(dest+4,best,f,best,g,0);
                        flags(dest+6,f,vf,g,vg,0);
                    }
                    dest+=D?8:4;
                }
            }
            #endif
        }else
        #endif
        {
        #if defined(__GNUC__) && !defined(__clang__)
        #pragma GCC ivdep
        #endif
        for(int u=lo_r;u<hi_r;u++){
            int cost=diag[u]+(aa[u]==bb[u]?0:x);
            int d=min(prev[u-1]+o,prev[u-1+stride])+e;
            int z=min(prev[u]+o,prev[u+2*stride])+e;
            int best=min(cost,min(d,z));
            H[u+stride]=d;H[u+2*stride]=z;
            if constexpr(D){
                int f=min(prev[u-1]+o2,prev[u-1+3*stride])+e2;
                int g=min(prev[u]+o2,prev[u+4*stride])+e2;
                H[u+3*stride]=f;H[u+4*stride]=g;
                best=min(best,min(f,g));
            }
            H[u]=best;
            if constexpr(Trace){
                int v=(u-lo_r)%16;
                if(!v)fill(dest,dest+(D?8:4),0);
                for(int z=1;z<=(D?4:2);z++){
                    int y=z>2?z+1:z-1;
                    dest[y]|=(H[u+z*s]==best)<<v;
                    dest[y+2]|=(H[u+z*s]==prev[u+z*s-(z&1)]+(z>2?e2:e))<<v;
                }
                if(v==15)dest+=D?8:4;
            }
        }
        }
        int lo=max(lo_r,max(-ci,cj-m)),hi=min(hi_r,min(n-ci,cj)+1);
        int old_lo=!Pilot && t>=3?min(lo_r,int(lo_w[t-3])):lo_r;
        int old_hi=!Pilot && t>=3?max(hi_r,int(hi_w[t-3])):hi_r;
        if(__builtin_expect(lo!=old_lo||hi!=old_hi,0)){
            int cl_lo=min(lo,old_hi), cl_hi=max(hi,old_lo);
            for(int j=0;j<(D?5:3);j++){
                if(cl_lo>old_lo)fill(H+j*s+old_lo,H+j*s+cl_lo,inf);
                if(cl_hi<old_hi)fill(H+j*s+cl_hi,H+j*s+old_hi,inf);
            }
        }
    }
    // At a replay cut, all outgoing predecessors are in this row or H on
    // the preceding row. Shift their finite scores by a common minimum.
    // A transition costs at most M, so any finite value in the next block
    // is <= (hi-lo)+CS*M. A failed bound requests an exact 32-bit restart.
    int max_cost()const{
        return max({c.x,c.o+c.e,c.o2+c.e2});
    }
    bool rebase(int t){
        int lo=inf,hi=0;
        int L=min(int(lo_w[t]),int(lo_w[t-1]));
        int H=max(int(hi_w[t]),int(hi_w[t-1]));
        for(int j=0;j<=h;j++){
            Cell* p=(j<h?row(t)+j*s:row(t-1));
            for(int u=L;u<H;u++){
                int v=p[u];
                lo=min(lo,v);hi=max(hi,v==inf?0:v);
            }
        }
        if(lo==inf||hi-lo+CS*max_cost()>=inf)return false;
        for(int j=0;j<=h;j++){
            Cell* p=(j<h?row(t)+j*s:row(t-1));
            for(int u=L;u<H;u++)if(p[u]!=inf)p[u]-=lo;
        }
        basecost+=lo;
        return true;
    }
    template<bool D,bool pilot> [[gnu::noinline,gnu::cold]] int run(Gates& g,long long budget,int max_direct_words=0,bool save_tr=true){
        row(0)[0]=0;lo_w[0]=-(r+1);hi_w[0]=r+1;widths[0]=r+1;
        if constexpr(small)if(CS*max_cost()>=inf)return -2;
        bool use_direct=(!pilot && save_tr && small && max_direct_words>0);
        if(use_direct){
            direct_off.resize(T+1);
            direct_slab.reserve(min(max_direct_words,max(65536,T*16)));
            direct_ok=true;
        }
        if constexpr(!pilot){
            if(save_tr){
                check.reserve(min<size_t>(size_t(T/cs_snap+1)*128*(h+1), 262144u));
                snapshot(0,true);
            }
        }
        int last_lo=-(g.r+1),prior_lo=-(g.r+1),last_hi=g.r+1,prior_hi=g.r+1,discount=0;
#ifdef __AVX2__
        constexpr int step=16;
#else
        constexpr int step=small?8:16;
#endif
#if defined(__aarch64__) && defined(__ARM_NEON)
        constexpr int w_per_16=small?8:(D?8:4);
#else
        constexpr int w_per_16=D?8:4;
#endif
        int* __restrict__ raw_out=g.raw_buf();
    for(int t=1;t<=T;t++){
            int lo_r,hi_r;
            if constexpr(pilot){
                lo_r=-(r+1);hi_r=r+1;
            }else{
                int rl=min(min(last_lo,prior_lo)-1,-(r+1));
                int rh=max(max(last_hi,prior_hi)+1,r+1);
                lo_r=-(((-rl+step-1)/step)*step);
                hi_r=((rh+step-1)/step)*step;
            }
            int span=hi_r-lo_r;
            work+=span;
            if(-lo_r>W || hi_r>W)return -3;
            if(work>budget)return -1;
            lo_w[t]=int16_t(lo_r);hi_w[t]=int16_t(hi_r);
            widths[t]=uint16_t(max(-lo_r,hi_r));
            if(use_direct){
                int row_words=(span/16)*w_per_16 + ((span&15)?w_per_16/2:0);
                if(int(direct_slab.size())+row_words>max_direct_words){
                    use_direct=false;direct_ok=false;
                    vector<uint16_t>().swap(direct_slab);
                    vector<int>().swap(direct_off);
                    advance<D,false>(t,lo_r,hi_r);
                }else{
                    int off=int(direct_slab.size());
                    direct_off[t]=off;
                    direct_slab.resize(off+row_words);
                    advance<D,true>(t,lo_r,hi_r,direct_slab.data()+off);
                }
            }else{
                advance<D,false>(t,lo_r,hi_r);
            }
            auto H=row(t);
            if constexpr(pilot){
                if(t%CS==0)for(int v=t-1;v<=t;v++)
                    g.cut.insert(g.cut.end(),row(v)-r-1,row(v)+r+1);
                if(int* rp=g.raw_buf()){
                    rp[2*t]=H[-g.r];rp[2*t+1]=H[g.r];
                }else for(int side=0;side<2;side++){
                    int u=side?g.r:-g.r;
                    if(H[u]<INF)g.add(center[t]+u,t-center[t]-u,H[u],side);
                }
            }else{
                // Bring all outgoing neighbors of any cell with H below need
                // into each of the next two rows. Outward jump is at most one.
                if(t%CS==0){
                    // A pilot path to any later re-entry crosses one of these
                    // two rows. Every crossing can inherit the same saving.
                    int pos=(t/CS-1)*4*(r+1),saving=INF;
                    for(int v=t-1;v<=t;v++)for(int u=-r-1;u<=r;u++){
                        int old=g.cut[pos++];
                        if(old<INF)saving=min(saving,old-(row(v)[u]+basecost));
                    }
                    discount=max(discount,saving-g.O);
                }
                int lim=g.need[g.sh<0?t/g.L:t>>g.sh]-discount-basecost;
                if(g.sh>=0)lim-=g.rebate[t&(g.L-1)];
                int next_lo=lo_r, next_hi=hi_r;
                #ifdef RIM_VECTOR16
                if constexpr(small){
                    if(lim<=0){next_lo=-(g.r+1);next_hi=g.r+1;}
                    else if(lim<=inf){
                        #ifdef __AVX2__
                        constexpr int lanes=16;
                        auto eligible=[&](int i){
                            auto v=_mm256_loadu_si256((const __m256i*)(H+i));
                            return unsigned(_mm256_movemask_epi8(_mm256_cmpgt_epi16(_mm256_set1_epi16(lim),v)));
                        };
                        while(next_lo<-(g.r+1)){
                            unsigned l=eligible(next_lo);
                            int z=(l?__builtin_ctz(l):32)/2;
                            next_lo=min(-(g.r+1),next_lo+z);
                            if(z<lanes)break;
                        }
                        while(next_hi>g.r+1){
                            unsigned rm=eligible(next_hi-lanes);
                            int z=(rm?__builtin_clz(rm):32)/2;
                            next_hi=max(g.r+1,next_hi-z);
                            if(z<lanes)break;
                        }
                        #else
                        const int16x8_t vlim=vdupq_n_s16(lim);
                        const uint8x8_t weights={1,2,4,8,16,32,64,128};
                        while(next_lo<-(g.r+1)){
                            uint8x8_t m=vmovn_u16(vcltq_s16(vld1q_s16(H+next_lo),vlim));
                            if(!vget_lane_u64(vreinterpret_u64_u8(m),0)){
                                next_lo=min(-(g.r+1),next_lo+8);
                                continue;
                            }
                            unsigned l=unsigned(vaddv_u8(vand_u8(m,weights)));
                            next_lo=min(-(g.r+1),next_lo+__builtin_ctz(l));
                            break;
                        }
                        while(next_hi>g.r+1){
                            uint8x8_t m=vmovn_u16(vcltq_s16(vld1q_s16(H+next_hi-8),vlim));
                            if(!vget_lane_u64(vreinterpret_u64_u8(m),0)){
                                next_hi=max(g.r+1,next_hi-8);
                                continue;
                            }
                            unsigned rm=unsigned(vaddv_u8(vand_u8(m,weights)));
                            next_hi=max(g.r+1,next_hi-(__builtin_clz(rm)-24));
                            break;
                        }
                        #endif
                    }
                }else
                #endif
                {
                    while(next_lo<-(g.r+1) && H[next_lo]>=lim)next_lo++;
                    while(next_hi>g.r+1 && H[next_hi-1]>=lim)next_hi--;
                }
                prior_lo=last_lo;last_lo=next_lo;
                prior_hi=last_hi;last_hi=next_hi;
                if(t%CS==0){
                    if constexpr(small)if(!rebase(t))return -2;
                    if(save_tr && t%cs_snap==0)snapshot(t,true);
                }
            }
        }
        return basecost+row(T)[0];
    }
    // Keep the 32-cell pilot witness on sparse-marker inputs. If the
    // independently certified optimum ties it, no wider replay is needed.
    template<bool D,bool Trace=true> [[gnu::noinline,gnu::cold]] Result recorded(Gates& g){
        static_assert(small);
        if(CS*max_cost()>=inf||r!=15||W!=16)return {-1,{}};
#if defined(__aarch64__) && defined(__ARM_NEON)
        constexpr int stride=16;
#else
        constexpr int stride=D?16:8;
#endif
        std::unique_ptr<uint16_t[]> bits;
        if constexpr(Trace)bits.reset(new uint16_t[size_t(T+1)*stride]);
        row(0)[0]=0;
        std::fill(lo_w.begin(),lo_w.end(),-16);
        std::fill(hi_w.begin(),hi_w.end(),16);
        std::fill(widths.begin(),widths.end(),16);
        int* __restrict__ raw_out=g.raw_buf();
    for(int t=1;t<=T;t++){
            if constexpr(Trace)advance<D,true,true>(t,-16,16,bits.get()+size_t(t)*stride);
            else advance<D,false,true>(t,-16,16);
            const int lo=row(t)[-g.r],hi=row(t)[g.r];
            int* rp=g.raw_buf();
            rp[2*t]=lo==inf?INF:lo+basecost;
            rp[2*t+1]=hi==inf?INF:hi+basecost;
            if(t%CS==0){
                for(int v=t-1;v<=t;v++)for(int u=-16;u<16;u++){
                    int price=row(v)[u];
                    g.cut.push_back(price==inf?INF:price+basecost);
                }
                if(!rebase(t))return {-1,{}};
            }
        }
        if(row(T)[0]>=inf)return {-1,{}};
        const int price=basecost+row(T)[0];
        if constexpr(!Trace)return {price,{}};
        string ops;ops.reserve(T);
        int i=n,t=T,state=0;
        while(t>0){
            int u=i-center[t]+16;
            if(u<0||u>=32)return {-1,{}};
#if defined(__aarch64__) && defined(__ARM_NEON)
            uint8_t fb=((const uint8_t*)(bits.get()+size_t(t)*stride))[u];
            if(!state){
                if(fb&1)state=1;
                else if(fb&2)state=2;
                else if(D&&(fb&16))state=3;
                else if(D&&(fb&32))state=4;
            }
            if(!state){
                ops+=a[i-1]==b[t-i-1]?'=':'X';i--;t-=2;
            }else{
                if(state&1)ops+='D',i--;else ops+='I';
                t--;
                static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
                if(!(fb&ext_mask[state]))state=0;
            }
#else
            const uint16_t* f=bits.get()+size_t(t)*stride+(u/16)*(stride/2);
            unsigned bit=1u<<(u%16);
            if(!state){
                if(f[0]&bit)state=1;
                else if(f[1]&bit)state=2;
                else if(D&&(f[4]&bit))state=3;
                else if(D&&(f[5]&bit))state=4;
            }
            if(!state){
                ops+=a[i-1]==b[t-i-1]?'=':'X';i--;t-=2;
            }else{
                if(state&1)ops+='D',i--;else ops+='I';
                t--;
                if(!(f[state>2?state+3:state+1]&bit))state=0;
            }
#endif
        }
        reverse(ops.begin(),ops.end());
        return {price,std::move(ops)};
    }
#ifdef __AVX2__
    using PilotTraceWord = uint32_t;
#else
    using PilotTraceWord = uint8_t;
#endif
    int snap_cost(int base,int t_cur,int u,int st)const{
        if(t_cur==0)return (u==0 && st==0)?0:-1;
        if(t_cur!=base && t_cur!=base-1)return -1;
        int L=min(int(lo_w[base]),int(lo_w[base-1]));
        int H=max(int(hi_w[base]),int(hi_w[base-1]));
        int span=H-L;
        if(t_cur==base){
            if(u<lo_w[base]||u>=hi_w[base])return -1;
            Cell v=check[idx[base/cs_snap]+st*span+(u-L)];
            return v>=inf?-1:int(v)+snap_base[base/cs_snap];
        }
        if(st!=0 || u<lo_w[base-1] || u>=hi_w[base-1])return -1;
        Cell v=check[idx[base/cs_snap]+h*span+(u-L)];
        return v>=inf?-1:int(v)+snap_base[base/cs_snap];
    }
    template<bool D> [[gnu::noinline,gnu::cold]] string path(int final_score=-1,const PilotTraceWord* pbits=nullptr){
        // Checkpoint replay emits bitmasks per gap regime (AVX2/scalar) or byte-per-cell (NEON int16).
        int t=T,i=n,state=0,cur_cost=final_score;dirty=T;
        string ops;ops.reserve(T);
#if defined(__aarch64__) && defined(__ARM_NEON)
        constexpr bool byte_trace=small;
#else
        constexpr bool byte_trace=false;
#endif
        auto step_row=[&](const uint16_t* row_ptr){
            int u=i-center[t]-lo_w[t];
            int span=hi_w[t]-lo_w[t];
            if(u<0||u>=span)throw logic_error("bad trace");
            if constexpr(byte_trace){
                uint8_t fb=((const uint8_t*)row_ptr)[u];
                if(!state){
                    if(fb&1)state=1;
                    else if(fb&2)state=2;
                    else if(D&&(fb&16))state=3;
                    else if(D&&(fb&32))state=4;
                }
                if(!state){
                    ops+=a[i-1]==b[t-i-1]?'=':'X';i--;t-=2;
                }else{
                    if(state&1)ops+='D',i--;else ops+='I';
                    t--;
                    static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
                    if(!(fb&ext_mask[state]))state=0;
                }
            }else{
                auto flags=row_ptr+(u/16)*(D?8:4);
                unsigned bit=1u<<(u%16);
                if(!state){
                    if(flags[0]&bit)state=1;
                    else if(flags[1]&bit)state=2;
                    else if(D&&(flags[4]&bit))state=3;
                    else if(D&&(flags[5]&bit))state=4;
                }
                if(!state){
                    ops+=a[i-1]==b[t-i-1]?'=':'X';i--;t-=2;
                }else{
                    if(state&1)ops+='D',i--;else ops+='I';
                    t--;
                    if(!(flags[state>2?state+3:state+1]&bit))state=0;
                }
            }
        };
        if(direct_ok){
            while(t>0) step_row(direct_slab.data()+direct_off[t]);
            reverse(ops.begin(),ops.end());return ops;
        }
        vector<uint16_t> slab;
        vector<int> start(cs_snap+2);
        constexpr int w_per_16=byte_trace?8:(D?8:4);
        string tmp_ops;
        if(pbits)tmp_ops.reserve(cs_snap+4);
        while(t>0){
            int base=((t-1)/cs_snap)*cs_snap;
            // Exact per-chunk pilot trace verification: if byte_pilot's path from (t,i,state)
            // down to base satisfies snap_cost(base, tc, u, st) + walk_cost == cur_cost,
            // it is mathematically proved optimal and skips chunk replay completely.
            if(pbits && cur_cost>=0){
                int tc=t,ic=i,stc=state,wcost=0;
                bool ok=true;
                tmp_ops.clear();
                while(tc>base){
                    int j=ic-center[tc]+16;
                    if(unsigned(j)>=32){ok=false;break;}
#ifdef __AVX2__
                    constexpr int pstride=D?8:4;
                    auto dst=pbits+size_t(tc)*pstride;
                    unsigned bit=1u<<j;
                    if(!stc){
                        if(dst[0]&bit)stc=1;
                        else if(dst[1]&bit)stc=2;
                        else if(D&&(dst[4]&bit))stc=3;
                        else if(D&&(dst[5]&bit))stc=4;
                    }
                    if(!stc){
                        if(ic<=0 || tc-ic<=0){ok=false;break;}
                        bool mm=(a[ic-1]!=b[tc-ic-1]);
                        tmp_ops+=mm?'X':'=';wcost+=mm?c.x:0;--ic;tc-=2;
                    }else{
                        if(stc&1)tmp_ops+='D',--ic;else tmp_ops+='I';
                        bool ext=(dst[stc>2?stc+3:stc+1]&bit)!=0;
                        wcost+=(stc>2?c.e2:c.e)+(ext?0:(stc>2?c.o2:c.o));
                        --tc;
                        if(!ext)stc=0;
                    }
#else
                    uint8_t fb=pbits[size_t(tc)*32+j];
                    if(!stc){
                        if(fb&1)stc=1;
                        else if(fb&2)stc=2;
                        else if(D&&(fb&16))stc=3;
                        else if(D&&(fb&32))stc=4;
                    }
                    if(!stc){
                        if(ic<=0 || tc-ic<=0){ok=false;break;}
                        bool mm=(a[ic-1]!=b[tc-ic-1]);
                        tmp_ops+=mm?'X':'=';wcost+=mm?c.x:0;--ic;tc-=2;
                    }else{
                        if(stc&1)tmp_ops+='D',--ic;else tmp_ops+='I';
                        static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
                        bool ext=(fb&ext_mask[stc])!=0;
                        wcost+=(stc>2?c.e2:c.e)+(ext?0:(stc>2?c.o2:c.o));
                        --tc;
                        if(!ext)stc=0;
                    }
#endif
                }
                if(ok){
                    int sc_base=snap_cost(base,tc,ic-center[tc],stc);
                    if(sc_base>=0 && sc_base+wcost==cur_cost){
                        ops.append(tmp_ops);
                        t=tc;i=ic;state=stc;cur_cost=sc_base;
                        continue;
                    }
                }
            }
            int size=0;
            for(int u=base+1;u<=t;u++){
                int span=hi_w[u]-lo_w[u];
                start[u-base]=size;
                size+=(span/16)*w_per_16+((span&15)?w_per_16/2:0);
            }
            constexpr int CAP_WORDS=65536;
            if(size<=CAP_WORDS){
                snapshot(base,false);dirty=t;
                if(slab.size()<size_t(size))slab.resize(size);
                for(int v=base+1;v<=t;v++){
                    advance<D,true>(v,lo_w[v],hi_w[v],slab.data()+start[v-base]);
                    if constexpr(small)if(v%CS==0 && v<t)rebase(v);
                }
                while(t>base) step_row(slab.data()+start[t-base]);
            }else{
                // 3-level checkpointed replay (cs_snap=4096 -> SUB1=512 -> SUB2=64) keeps
                // peak memory <= ~1.8 MiB even when band width reaches 10k+ on huge SVs.
                auto save_to=[&](vector<Cell>& buf_out,vector<int>& off_out,int sid,int vt){
                    int L=vt?min(int(lo_w[vt]),int(lo_w[vt-1])):int(lo_w[vt]);
                    int H=vt?max(int(hi_w[vt]),int(hi_w[vt-1])):int(hi_w[vt]);
                    int span=H-L;
                    off_out[sid]=int(buf_out.size());
                    buf_out.resize(buf_out.size()+size_t(span)*(h+1));
                    Cell* out=buf_out.data()+off_out[sid];
                    for(int j=0;j<=h;j++){
                        Cell* p=(j<h?row(vt)+j*s:row(vt-1))+L;
                        memcpy(out,p,span*sizeof(Cell));out+=span;
                    }
                };
                auto load_from=[&](const vector<Cell>& buf_in,const vector<int>& off_in,int sid,int vt){
                    for(int v=max(0,dirty-2);v<=dirty;v++)
                        for(int j=0;j<h;j++)fill(row(v)+j*s+lo_w[v],row(v)+j*s+hi_w[v],inf);
                    int L=vt?min(int(lo_w[vt]),int(lo_w[vt-1])):int(lo_w[vt]);
                    int H=vt?max(int(hi_w[vt]),int(hi_w[vt-1])):int(hi_w[vt]);
                    int span=H-L;
                    const Cell* in=buf_in.data()+off_in[sid];
                    for(int j=0;j<=h;j++){
                        Cell* p=(j<h?row(vt)+j*s:row(vt-1))+L;
                        memcpy(p,in,span*sizeof(Cell));in+=span;
                    }
                };
                constexpr int SUB1=512, SUB2=64;
                int n1=(t-base+SUB1-1)/SUB1;
                vector<Cell> s1_buf;
                vector<int> s1_off(n1,0);
                snapshot(base,false);dirty=t;
                save_to(s1_buf,s1_off,0,base);
                for(int v=base+1;v<=t;v++){
                    advance<D,false>(v,lo_w[v],hi_w[v]);
                    if constexpr(small)if(v%CS==0 && v<t)rebase(v);
                    int dv=v-base;
                    if((dv&(SUB1-1))==0 && dv/SUB1<n1) save_to(s1_buf,s1_off,dv/SUB1,v);
                }
                vector<Cell> s2_buf;
                while(t>base){
                    int id1=(t-1-base)/SUB1;
                    int b1=base+id1*SUB1;
                    int n2=(t-b1+SUB2-1)/SUB2;
                    s2_buf.clear();
                    vector<int> s2_off(n2,0);
                    load_from(s1_buf,s1_off,id1,b1);dirty=t;
                    save_to(s2_buf,s2_off,0,b1);
                    for(int v=b1+1;v<=t;v++){
                        advance<D,false>(v,lo_w[v],hi_w[v]);
                        if constexpr(small)if(v%CS==0 && v<t)rebase(v);
                        int dv=v-b1;
                        if((dv&(SUB2-1))==0 && dv/SUB2<n2) save_to(s2_buf,s2_off,dv/SUB2,v);
                    }
                    while(t>b1){
                        int id2=(t-1-b1)/SUB2;
                        int b2=b1+id2*SUB2;
                        load_from(s2_buf,s2_off,id2,b2);dirty=t;
                        int ssize=0;
                        for(int u=b2+1;u<=t;u++){
                            int span=hi_w[u]-lo_w[u];
                            start[u-b2]=ssize;
                            ssize+=(span/16)*w_per_16+((span&15)?w_per_16/2:0);
                        }
                        if(slab.size()<size_t(ssize))slab.resize(ssize);
                        for(int v=b2+1;v<=t;v++){
                            advance<D,true>(v,lo_w[v],hi_w[v],slab.data()+start[v-b2]);
                            if constexpr(small)if(v%CS==0 && v<t)rebase(v);
                        }
                        while(t>b2) step_row(slab.data()+start[t-b2]);
                    }
                }
            }
            cur_cost=snap_cost(base,t,i-center[t],state);
        }
        reverse(ops.begin(),ops.end());return ops;
    }
};
#ifdef RIM_VECTOR16
// A complete guide strip in 32 byte lanes. An H bound also bounds a new
// gap state by reopening from H. Test all valid H values before accepting.
// Any saturation or unsafe range reruns the 16-bit pilot.
#ifdef __AVX2__
using BytePilotBits = std::unique_ptr<uint32_t[]>;
#else
using BytePilotBits = std::unique_ptr<uint8_t[]>;
#endif
template<bool D,bool Trace> Result byte_pilot(const string& a,const string& b,Costs c,
        const vector<int>& center,Gates& g,BytePilotBits* keep_bits=nullptr) {
    const int n=a.size(),m=b.size(),T=n+m;
    constexpr int stride=D?8:4;
    const int maxstep=max(c.x,max(c.o+c.e,c.o2+c.e2));
    if(g.r!=7||maxstep>50)return {-1,{}};
    const bool ckpt_mode=(Trace && keep_bits==nullptr && T>2048);
#ifdef __AVX2__
    std::unique_ptr<uint32_t[]> bits;
    if constexpr(Trace)if(!ckpt_mode)bits.reset(new uint32_t[size_t(T+1)*stride]);
#else
    std::unique_ptr<uint8_t[]> bits;
    if constexpr(Trace)if(!ckpt_mode)bits.reset(new uint8_t[size_t(T+1)*32]);
#endif
    struct PilotSnap{uint8_t s[D?6:4][32];};
    vector<PilotSnap> psnaps;
    if constexpr(Trace)if(ckpt_mode)psnaps.resize(T/CS+1);
    vector<uint8_t> ap_v,bp_v;
    uint8_t ap_s[6080],bp_s[6080];
    uint8_t *ap_d,*bp_d;
    if(n<=6000 && m<=6000){
        memset(ap_s,0,18); memset(ap_s+18+n,0,22);
        memset(bp_s,0,18); memset(bp_s+18+m,0,22);
        ap_d=ap_s; bp_d=bp_s;
    }else{
        ap_v.assign(n+40,0); bp_v.assign(m+40,0);
        ap_d=ap_v.data(); bp_d=bp_v.data();
    }
    copy(a.begin(),a.end(),ap_d+18);
    reverse_copy(b.begin(),b.end(),bp_d+18);
    alignas(32) uint8_t work[32];
    for(int k=0;k<32;k++)work[k]=k;
#ifdef __AVX2__
    using V=__m256i;
    auto set=[](int k){return _mm256_set1_epi8(char(k));};
    auto get=[](const uint8_t* p){return _mm256_loadu_si256((const V*)p);};
    auto put=[](uint8_t* p,V x){_mm256_storeu_si256((V*)p,x);};
    auto mn=[](V x,V y){return _mm256_min_epu8(x,y);};
    auto mx=[](V x,V y){return _mm256_max_epu8(x,y);};
    auto eq=[](V x,V y){return _mm256_cmpeq_epi8(x,y);};
    auto gt=[](V x,V y){return _mm256_cmpgt_epi8(x,y);};
    auto add=[](V x,V y){return _mm256_adds_epu8(x,y);};
    auto sub=[](V x,V y){return _mm256_sub_epi8(x,y);};
    auto keep=[](V x,V y){return _mm256_and_si256(x,y);};
    auto without=[](V x,V y){return _mm256_andnot_si256(y,x);};
    auto outside=[](V x,V valid){return _mm256_or_si256(x,_mm256_xor_si256(valid,_mm256_set1_epi8(-1)));};
    auto mask=[](V x){return unsigned(_mm256_movemask_epi8(x));};
    const auto inf=set(255);
    auto right=[&](V x){return _mm256_alignr_epi8(_mm256_permute2x128_si256(x,inf,0x21),x,1);};
    auto left=[&](V x){return _mm256_alignr_epi8(x,_mm256_permute2x128_si256(inf,x,0x21),15);};
    auto minimum=[](V v){
        auto w=_mm_min_epu8(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
        w=_mm_min_epu8(w,_mm_srli_si128(w,8));w=_mm_min_epu8(w,_mm_srli_si128(w,4));
        w=_mm_min_epu8(w,_mm_srli_si128(w,2));w=_mm_min_epu8(w,_mm_srli_si128(w,1));
        return _mm_extract_epi8(w,0);
    };
#else
    struct V{uint8x16_t l,h;};
    auto set=[](int k){return V{vdupq_n_u8(k),vdupq_n_u8(k)};};
    auto get=[](const uint8_t* p){return V{vld1q_u8(p),vld1q_u8(p+16)};};
    auto put=[](uint8_t* p,V x){vst1q_u8(p,x.l);vst1q_u8(p+16,x.h);};
    auto mn=[](V x,V y){return V{vminq_u8(x.l,y.l),vminq_u8(x.h,y.h)};};
    auto mx=[](V x,V y){return V{vmaxq_u8(x.l,y.l),vmaxq_u8(x.h,y.h)};};
    auto eq=[](V x,V y){return V{vceqq_u8(x.l,y.l),vceqq_u8(x.h,y.h)};};
    auto gt=[](V x,V y){return V{vcgtq_s8(vreinterpretq_s8_u8(x.l),vreinterpretq_s8_u8(y.l)),
                                  vcgtq_s8(vreinterpretq_s8_u8(x.h),vreinterpretq_s8_u8(y.h))};};
    auto add=[](V x,V y){return V{vqaddq_u8(x.l,y.l),vqaddq_u8(x.h,y.h)};};
    auto sub=[](V x,V y){return V{vsubq_u8(x.l,y.l),vsubq_u8(x.h,y.h)};};
    auto keep=[](V x,V y){return V{vandq_u8(x.l,y.l),vandq_u8(x.h,y.h)};};
    auto without=[](V x,V y){return V{vbicq_u8(x.l,y.l),vbicq_u8(x.h,y.h)};};
    auto outside=[](V x,V y){return V{vornq_u8(x.l,y.l),vornq_u8(x.h,y.h)};};
    auto mask=[](V x){
        const uint8x16_t w={1,2,4,8,16,32,64,128,1,2,4,8,16,32,64,128};
        uint8x16_t v=vpaddq_u8(vandq_u8(x.l,w),vandq_u8(x.h,w));
        v=vpaddq_u8(v,v);v=vpaddq_u8(v,v);
        return vgetq_lane_u32(vreinterpretq_u32_u8(v),0);
    };
    const auto inf=set(255);
    auto right=[&](V x){return V{vextq_u8(x.l,x.h,1),vextq_u8(x.h,inf.l,1)};};
    auto left=[&](V x){return V{vextq_u8(inf.l,x.l,15),vextq_u8(x.l,x.h,15)};};
    auto minimum=[](V x){return int(vminvq_u8(vminq_u8(x.l,x.h)));};
#endif
    const V indices=get(work);
    const V v_e=set(c.e),v_oe=set(c.o+c.e),v_x=set(c.x);
    const V v_e2=set(c.e2),v_oe2=set(c.o2+c.e2);
    V old=inf,prev=without(inf,eq(indices,set(16))),del=inf,ins=inf,f=inf,hg=inf;
    V high=set(0);
    int base=0;
    const int* __restrict__ cenp=center.data();
    int* __restrict__ raw_out=g.raw_buf();
    auto save_psnap=[&](int id){
        put(psnaps[id].s[0],old); put(psnaps[id].s[1],prev);
        put(psnaps[id].s[2],del); put(psnaps[id].s[3],ins);
        if constexpr(D){put(psnaps[id].s[4],f); put(psnaps[id].s[5],hg);}
    };
    if constexpr(Trace)if(ckpt_mode)save_psnap(0);
    for(int t=1;t<=T;t++){
        const int ci=cenp[t],cj=t-ci;
        const int step=ci-cenp[t-1],da=t>1?ci-cenp[t-2]-1:0;
        V p,q,d0,i0,f0=inf,g0=inf,diag;
        if(step){
            p=prev; q=right(prev);
            d0=add(del,v_e); i0=add(right(ins),v_e);
            if constexpr(D){f0=add(f,v_e2); g0=add(right(hg),v_e2);}
            diag=(da==1)?right(old):old;
        }else{
            p=left(prev); q=prev;
            d0=add(left(del),v_e); i0=add(ins,v_e);
            if constexpr(D){f0=add(left(f),v_e2); g0=add(hg,v_e2);}
            diag=(da==-1)?left(old):old;
        }
        del=mn(d0,add(p,v_oe));ins=mn(i0,add(q,v_oe));
        V match=eq(get(ap_d+ci+1),get(bp_d+m-cj+2));
        V best=mn(mn(del,ins),add(diag,without(v_x,match)));
        if constexpr(D){
            f=mn(f0,add(p,v_oe2));hg=mn(g0,add(q,v_oe2));
            best=mn(best,mn(f,hg));
        }
        if constexpr(Trace){
            if(!ckpt_mode){
#ifdef __AVX2__
                auto dst=bits.get()+size_t(t)*stride;
                dst[0]=mask(eq(best,del));dst[1]=mask(eq(best,ins));
                dst[2]=mask(eq(del,d0));dst[3]=mask(eq(ins,i0));
                if constexpr(D){
                    dst[4]=mask(eq(best,f));dst[5]=mask(eq(best,hg));
                    dst[6]=mask(eq(f,f0));dst[7]=mask(eq(hg,g0));
                }
#else
                auto sri1=[](V a,V b){return V{vsriq_n_u8(a.l,b.l,1),vsriq_n_u8(a.h,b.h,1)};};
                V acc=eq(best,del);
                acc=sri1(eq(best,ins),acc);
                acc=sri1(eq(del,d0),acc);
                acc=sri1(eq(ins,i0),acc);
                if constexpr(D){
                    acc=sri1(eq(best,f),acc);
                    acc=sri1(eq(best,hg),acc);
                    acc=sri1(eq(f,f0),acc);
                    acc=sri1(eq(hg,g0),acc);
                }else{
                    acc=V{vshrq_n_u8(acc.l,4),vshrq_n_u8(acc.h,4)};
                }
                put(bits.get()+size_t(t)*32,acc);
#endif
            }
        }
        if(__builtin_expect(min(min(ci,cj),min(n-ci,m-cj))<16,0)){
            int lo=max(0,16+max(-ci,cj-m)),hi=min(32,17+min(n-ci,cj));
            V valid=keep(gt(indices,set(lo-1)),gt(set(hi),indices));
            high=mx(high,keep(best,valid));
            best=outside(best,valid);del=outside(del,valid);ins=outside(ins,valid);
            if constexpr(D){f=outside(f,valid);hg=outside(hg,valid);}
        }else high=mx(high,best);
        old=prev;prev=best;
        if(raw_out){
#ifdef __AVX2__
            put(work,best);
            raw_out[2*t]=work[9]==255?INF:base+work[9];
            raw_out[2*t+1]=work[23]==255?INF:base+work[23];
#else
            int w9=vgetq_lane_u8(best.l,9), w23=vgetq_lane_u8(best.h,7);
            raw_out[2*t]=w9==255?INF:base+w9;
            raw_out[2*t+1]=w23==255?INF:base+w23;
#endif
        }
        if(t%CS==0){
            auto remember=[&](V v){
                put(work,v);
                for(auto x:work)g.cut.push_back(x==255?INF:base+x);
            };
            remember(old);remember(prev);
        }
        if(t%64==0){
            int l=minimum(mn(old,prev));base+=l;
            auto adjust=[&](V x){return sub(x,without(set(l),eq(x,inf)));};
            old=adjust(old);prev=adjust(prev);del=adjust(del);ins=adjust(ins);
            if constexpr(D){f=adjust(f);hg=adjust(hg);}
            if constexpr(Trace)if(ckpt_mode && t%CS==0)save_psnap(t/CS);
        }
    }
    put(work,high);
    if(*max_element(work,work+32)+maxstep>=255)return {-1,{}};
    put(work,prev);
    int price=base+work[16];
    if constexpr(!Trace)return {price,{}};
    int i=n,t=T,state=0;
    string ops_buf(T,'=');
    char* out_end=ops_buf.data()+T;
    char* out=out_end;
    const char* __restrict__ ad=a.data();
    const char* __restrict__ bd=b.data();
    if(ckpt_mode){
#ifdef __AVX2__
        vector<uint32_t> cbits(size_t(CS+1)*stride);
#else
        vector<uint8_t> cbits(size_t(CS+1)*32);
#endif
        while(t>0){
            int base_t=((t-1)/CS)*CS;
            int id=base_t/CS;
            V ro=get(psnaps[id].s[0]), rp=get(psnaps[id].s[1]);
            V rd=get(psnaps[id].s[2]), ri=get(psnaps[id].s[3]);
            V rf=inf, rhg=inf;
            if constexpr(D){rf=get(psnaps[id].s[4]); rhg=get(psnaps[id].s[5]);}
            for(int v=base_t+1;v<=t;++v){
                const int ci=cenp[v],cj=v-ci;
                const int step=ci-cenp[v-1],da=v>1?ci-cenp[v-2]-1:0;
                V p,q,d0,i0,f0=inf,g0=inf,diag;
                if(step){
                    p=rp; q=right(rp);
                    d0=add(rd,v_e); i0=add(right(ri),v_e);
                    if constexpr(D){f0=add(rf,v_e2); g0=add(right(rhg),v_e2);}
                    diag=(da==1)?right(ro):ro;
                }else{
                    p=left(rp); q=rp;
                    d0=add(left(rd),v_e); i0=add(ri,v_e);
                    if constexpr(D){f0=add(left(rf),v_e2); g0=add(rhg,v_e2);}
                    diag=(da==-1)?left(ro):ro;
                }
                rd=mn(d0,add(p,v_oe));ri=mn(i0,add(q,v_oe));
                V match=eq(get(ap_d+ci+1),get(bp_d+m-cj+2));
                V best=mn(mn(rd,ri),add(diag,without(v_x,match)));
                if constexpr(D){
                    rf=mn(f0,add(p,v_oe2));rhg=mn(g0,add(q,v_oe2));
                    best=mn(best,mn(rf,rhg));
                }
                int dv=v-base_t;
#ifdef __AVX2__
                auto dst=cbits.data()+size_t(dv)*stride;
                dst[0]=mask(eq(best,rd));dst[1]=mask(eq(best,ri));
                dst[2]=mask(eq(rd,d0));dst[3]=mask(eq(ri,i0));
                if constexpr(D){
                    dst[4]=mask(eq(best,rf));dst[5]=mask(eq(best,rhg));
                    dst[6]=mask(eq(rf,f0));dst[7]=mask(eq(rhg,g0));
                }
#else
                auto sri1=[](V a,V b){return V{vsriq_n_u8(a.l,b.l,1),vsriq_n_u8(a.h,b.h,1)};};
                V acc=eq(best,rd);
                acc=sri1(eq(best,ri),acc);
                acc=sri1(eq(rd,d0),acc);
                acc=sri1(eq(ri,i0),acc);
                if constexpr(D){
                    acc=sri1(eq(best,rf),acc);
                    acc=sri1(eq(best,rhg),acc);
                    acc=sri1(eq(rf,f0),acc);
                    acc=sri1(eq(rhg,g0),acc);
                }else{
                    acc=V{vshrq_n_u8(acc.l,4),vshrq_n_u8(acc.h,4)};
                }
                put(cbits.data()+size_t(dv)*32,acc);
#endif
                if(__builtin_expect(min(min(ci,cj),min(n-ci,m-cj))<16,0)){
                    int lo=max(0,16+max(-ci,cj-m)),hi=min(32,17+min(n-ci,cj));
                    V valid=keep(gt(indices,set(lo-1)),gt(set(hi),indices));
                    best=outside(best,valid);rd=outside(rd,valid);ri=outside(ri,valid);
                    if constexpr(D){rf=outside(rf,valid);rhg=outside(rhg,valid);}
                }
                ro=rp;rp=best;
                if(v%64==0){
                    int l=minimum(mn(ro,rp));
                    auto adjust=[&](V x){return sub(x,without(set(l),eq(x,inf)));};
                    ro=adjust(ro);rp=adjust(rp);rd=adjust(rd);ri=adjust(ri);
                    if constexpr(D){rf=adjust(rf);rhg=adjust(rhg);}
                }
            }
            while(t>base_t){
                int j=i-cenp[t]+16;
                if(unsigned(j)>=32)return {-1,{}};
                int dv=t-base_t;
#ifdef __AVX2__
                auto dst=cbits.data()+size_t(dv)*stride;
                unsigned bit=1u<<j;
                if(!state){
                    if(dst[0]&bit)state=1;
                    else if(dst[1]&bit)state=2;
                    else if(D&&(dst[4]&bit))state=3;
                    else if(D&&(dst[5]&bit))state=4;
                }
                if(!state){
                    *--out=(ad[i-1]==bd[t-i-1])?'=':'X';--i;t-=2;
                }else{
                    if(state&1)*--out='D',--i;else *--out='I';
                    --t;
                    if(!(dst[state>2?state+3:state+1]&bit))state=0;
                }
#else
                uint8_t fb=cbits.data()[size_t(dv)*32+j];
                if(!state){
                    if(fb&1)state=1;
                    else if(fb&2)state=2;
                    else if(D&&(fb&16))state=3;
                    else if(D&&(fb&32))state=4;
                }
                if(!state){
                    *--out=(ad[i-1]==bd[t-i-1])?'=':'X';--i;t-=2;
                }else{
                    if(state&1)*--out='D',--i;else *--out='I';
                    --t;
                    static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
                    if(!(fb&ext_mask[state]))state=0;
                }
#endif
            }
        }
        ops_buf.erase(0,size_t(out-ops_buf.data()));
        return {price,std::move(ops_buf)};
    }
    while(t){
        int j=i-cenp[t]+16;
        if(unsigned(j)>=32)return {-1,{}};
#ifdef __AVX2__
        auto dst=bits.get()+size_t(t)*stride;
        unsigned bit=1u<<j;
        if(!state){
            if(dst[0]&bit)state=1;
            else if(dst[1]&bit)state=2;
            else if(D&&(dst[4]&bit))state=3;
            else if(D&&(dst[5]&bit))state=4;
        }
        if(!state){
            *--out=(ad[i-1]==bd[t-i-1])?'=':'X';--i;t-=2;
        }else{
            if(state&1)*--out='D',--i;else *--out='I';
            --t;
            if(!(dst[state>2?state+3:state+1]&bit))state=0;
        }
#else
        uint8_t fb=bits.get()[size_t(t)*32+j];
        if(!state){
            if(fb&1)state=1;
            else if(fb&2)state=2;
            else if(D&&(fb&16))state=3;
            else if(D&&(fb&32))state=4;
        }
        if(!state){
            *--out=(ad[i-1]==bd[t-i-1])?'=':'X';--i;t-=2;
        }else{
            if(state&1)*--out='D',--i;else *--out='I';
            --t;
            static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
            if(!(fb&ext_mask[state]))state=0;
        }
#endif
    }
    ops_buf.erase(0,size_t(out-ops_buf.data()));
    if(keep_bits)*keep_bits=std::move(bits);
    return {price,std::move(ops_buf)};
}
// Self-certifying dynamic-band moving-center uint8_t mod-256 residue Sweep (16-lane NEON / 32-lane AVX2).
// Any wrap-guard trigger (min_z < -95 or adjacent contraction diff >= 95) or traceback mismatch
// returns -2 / empty ops and falls back cleanly to exact Sweep<int16_t>.
template<bool D>
struct ResidueSweep{
    static constexpr int H_ROWS=D?5:3;
#if defined(__AVX2__)
    static constexpr int LANES=32;
    using V=__m256i;
    static inline V loadu(const uint8_t* p){return _mm256_loadu_si256((const V*)p);}
    static inline void storeu(uint8_t* p,V v){_mm256_storeu_si256((V*)p,v);}
    static inline V add8(V a,V b){return _mm256_add_epi8(a,b);}
    static inline V sub8(V a,V b){return _mm256_sub_epi8(a,b);}
    static inline V splat8(uint8_t x){return _mm256_set1_epi8(char(x));}
    static inline V min_s8(V a,V b){return _mm256_min_epi8(a,b);}
    static inline V eq8(V a,V b){return _mm256_cmpeq_epi8(a,b);}
    static inline V mm8(V a,V b,V vx){return _mm256_andnot_si256(eq8(a,b),vx);}
    static inline V and8(V a,V b){return _mm256_and_si256(a,b);}
    static inline bool any_lt_m95(V mn){
        return _mm256_movemask_epi8(_mm256_cmpgt_epi8(_mm256_set1_epi8(-95),mn))!=0;
    }
    struct TraceBlk{
        uint32_t flag[D?8:4];
        inline bool get(int idx,int lane)const{return (flag[idx]>>lane)&1;}
    };
#else
    static constexpr int LANES=16;
    using V=uint8x16_t;
    static inline V loadu(const uint8_t* p){return vld1q_u8(p);}
    static inline void storeu(uint8_t* p,V v){vst1q_u8(p,v);}
    static inline V add8(V a,V b){return vaddq_u8(a,b);}
    static inline V sub8(V a,V b){return vsubq_u8(a,b);}
    static inline V splat8(uint8_t x){return vdupq_n_u8(x);}
    static inline V min_s8(V a,V b){
        return vreinterpretq_u8_s8(vminq_s8(vreinterpretq_s8_u8(a),vreinterpretq_s8_u8(b)));
    }
    static inline V eq8(V a,V b){return vceqq_u8(a,b);}
    static inline V mm8(V a,V b,V vx){return vbicq_u8(vx,eq8(a,b));}
    static inline V and8(V a,V b){return vandq_u8(a,b);}
    static inline bool any_lt_m95(V mn){return vminvq_s8(vreinterpretq_s8_u8(mn))<-95;}
    struct TraceBlk{
        uint8_t flag[16];
        inline bool get(int idx,int lane)const{return (flag[lane]>>idx)&1;}
    };
#endif
    static constexpr int LMASK=LANES-1;
    const string &a,&b;
    Costs c;
    const vector<int>& center;
    int n,m,T,W,s,r,cs_eff;
    vector<uint8_t> ap,bp,buf,check;
    uint8_t *ap_p,*bp_p,*buf_p;
    alignas(32) uint8_t ap_s[4096],bp_s[4096],buf_s[3*H_ROWS*704+64];
    vector<int> idx,snap_hcen,snap_prev_hcen;
    vector<int16_t> pre_lo_w,pre_hi_w,post_lo_w,post_hi_w;
    long long work=0;
    int peak_rad=0;

    static constexpr int S_MICRO=448;
    static constexpr int S_TINY=704;
    static constexpr int S_FAST=2240;
    bool save_tr;
    ResidueSweep(const string& a,const string& b,Costs c,const vector<int>& center,int W,int r,bool save_tr=true)
        :a(a),b(b),c(c),center(center),n(a.size()),m(b.size()),T(n+m),W(W),
         s(W<=128?S_MICRO:(W<=256?S_TINY:(W<=1024?S_FAST:(((2*W+160)+31)&~31)))),r(r),
         cs_eff(W>=2048?2048:(T>=40000&&W>=1024?1024:CS)),
         idx(save_tr?(T/cs_eff+1):0,0),snap_hcen(save_tr?(T/cs_eff+1):0,0),snap_prev_hcen(save_tr?(T/cs_eff+1):0,0),
         pre_lo_w(save_tr?(T+1):0,0),pre_hi_w(save_tr?(T+1):0,0),post_lo_w(save_tr?(T+1):0,0),post_hi_w(save_tr?(T+1):0,0),
         save_tr(save_tr){
        if(s<=S_TINY && n+2*W+64<=4096 && m+2*W+64<=4096){
            ap_p=ap_s; bp_p=bp_s; buf_p=buf_s;
            memset(ap_p,0,W+32); memset(ap_p+W+32+n,0,W+32);
            memset(bp_p,1,W+32); memset(bp_p+W+32+m,1,W+32);
        }else{
            ap.assign(n+2*W+64,0); bp.assign(m+2*W+64,1); buf.assign(3*H_ROWS*s+64,0);
            ap_p=ap.data(); bp_p=bp.data(); buf_p=buf.data();
        }
        memcpy(ap_p+W+32,a.data(),n);
        reverse_copy(b.begin(),b.end(),bp_p+W+32);
    }
    inline uint8_t* slot_ptr(int sl){
        uintptr_t p=uintptr_t(buf_p);
        uint8_t* base=buf_p+((32-(p&31))&31);
        return base+sl*H_ROWS*s+((80+W+31)&~31);
    }

    void save_snap(int t,const uint8_t* H,const uint8_t* prev,int lo_t,int hi_t,int lo_p,int hi_p,int hc,int phc){
        int id=t/cs_eff;
        idx[id]=int(check.size());
        snap_hcen[id]=hc;
        snap_prev_hcen[id]=phc;
        int span_t=hi_t-lo_t, span_p=hi_p-lo_p;
        check.resize(check.size()+size_t(H_ROWS)*span_t+size_t(span_p));
        uint8_t* out=check.data()+idx[id];
        for(int k=0;k<H_ROWS;++k){memcpy(out,H+k*s+lo_t,span_t);out+=span_t;}
        if(span_p>0)memcpy(out,prev+lo_p,span_p);
    }
    void load_snap(int base,uint8_t* prev,uint8_t* diag){
        int id=base/cs_eff;
        int lo_t=post_lo_w[base],hi_t=post_hi_w[base];
        int lo_p=base?post_lo_w[base-1]:0, hi_p=base?post_hi_w[base-1]:0;
        int span_t=hi_t-lo_t, span_p=hi_p-lo_p;
        const uint8_t* in=check.data()+idx[id];
        for(int k=0;k<H_ROWS;++k){memcpy(prev+k*s+lo_t,in,span_t);in+=span_t;}
        if(span_p>0)memcpy(diag+lo_p,in,span_p);
        uint8_t vl=uint8_t(prev[lo_t]+64), vr=uint8_t(prev[hi_t-1]+64);
        int pl=base?min(int(pre_lo_w[base]),lo_p)-2:lo_t-2;
        int pr=base?max(int(pre_hi_w[base]),hi_p)+2:hi_t+2;
        for(int k=1;k<H_ROWS;++k){
            uint8_t* pk=prev+k*s;
            if(lo_t>pl)memset(pk+pl,vl,lo_t-pl);
            if(pr>hi_t)memset(pk+hi_t,vr,pr-hi_t);
        }
    }
    int snap_cost_h0(int base,int t_cur,int u)const{
        if(t_cur==0)return u==0?0:-1;
        if(t_cur!=base && t_cur!=base-1)return -1;
        int id=base/cs_eff;
        int lo_t=post_lo_w[base],hi_t=post_hi_w[base];
        int lo_p=post_lo_w[base-1],hi_p=post_hi_w[base-1];
        int span_t=hi_t-lo_t;
        const uint8_t* row_ptr=(t_cur==base)?(check.data()+idx[id]-lo_t):(check.data()+idx[id]+size_t(H_ROWS)*span_t-lo_p);
        int lo=(t_cur==base)?lo_t:lo_p, hi=(t_cur==base)?hi_t:hi_p;
        if(u<lo || u>=hi || 0<lo || 0>=hi)return -1;
        int hc=(t_cur==base)?snap_hcen[id]:snap_prev_hcen[id];
        int cur=hc;
        if(u>0){
            for(int k=1;k<=u;++k){
                int d=int(int8_t(row_ptr[k]-row_ptr[k-1]));
                if(abs(d)>=95)return -1;
                cur+=d;
            }
        }else if(u<0){
            for(int k=-1;k>=u;--k){
                int d=int(int8_t(row_ptr[k]-row_ptr[k+1]));
                if(abs(d)>=95)return -1;
                cur+=d;
            }
        }
        return cur;
    }

    static inline V blend8(V mask,V a,V b){
#if defined(__AVX2__)
        return _mm256_blendv_epi8(b,a,mask);
#else
        return vbslq_u8(mask,a,b);
#endif
    }
    static inline const std::array<std::array<uint8_t,LANES>,LANES+1>& mask_lt_tbl(){
        alignas(32) static const auto a=[](){
            std::array<std::array<uint8_t,LANES>,LANES+1> t{};
            for(int k=0;k<=LANES;++k)for(int i=0;i<LANES;++i)t[k][i]=(i<k)?255:0;
            return t;
        }();
        return a;
    }
    static inline const std::array<std::array<uint8_t,LANES>,LANES+1>& mask_ge_tbl(){
        alignas(32) static const auto a=[](){
            std::array<std::array<uint8_t,LANES>,LANES+1> t{};
            for(int k=0;k<=LANES;++k)for(int i=0;i<LANES;++i)t[k][i]=(i>=k)?255:0;
            return t;
        }();
        return a;
    }

    template<bool Trace,int SFix>
    [[gnu::always_inline]] static inline V step_simd_s(uint8_t* __restrict__ H,const uint8_t* __restrict__ prev,
                          const uint8_t* __restrict__ pd,const uint8_t* __restrict__ aa,
                          const uint8_t* __restrict__ bb,int s_rt,int step,int cur_lo,int cur_hi,
                          V min_z,V vx,V ve,V voe,V ve2,V voe2,TraceBlk* tr_out=nullptr){
        const int s_loc=SFix?SFix:s_rt;
        const int lo_simd=cur_lo&~LMASK;
        const int hi_simd=(cur_hi+LMASK)&~LMASK;
        const V v0=splat8(0);
        const uint8_t* __restrict__ p13=prev+step-1;
        const uint8_t* __restrict__ p24=prev+step;
        const int lo_in=(cur_lo+LMASK)&~LMASK;
        const int hi_in=cur_hi&~LMASK;
        auto do_vec=[&]<int ZMode>(int u,V& mz,V z_mask){
            V mm=mm8(loadu(aa+u),loadu(bb+u),vx);
            V dv=add8(loadu(pd+u),mm);
            const uint8_t* p13u=p13+u;
            const uint8_t* p24u=p24+u;
            uint8_t* hu=H+u;
            V d=sub8(loadu(p13u+s_loc),dv);
            V i=sub8(loadu(p24u+2*s_loc),dv);
            V z=min_s8(v0,min_s8(d,i));
            V f{},gv{};
            if constexpr(D){
                f=sub8(loadu(p13u+3*s_loc),dv);
                gv=sub8(loadu(p24u+4*s_loc),dv);
                z=min_s8(z,min_s8(f,gv));
            }
            if constexpr(!Trace && ZMode==1) mz=min_s8(mz,z);
            else if constexpr(!Trace && ZMode==2) mz=min_s8(mz,and8(z,z_mask));
            storeu(hu,add8(dv,z));
            V zoe=add8(z,voe);
            V de=add8(d,ve),ie=add8(i,ve);
            V dn=min_s8(de,zoe),in_=min_s8(ie,zoe);
            storeu(hu+s_loc,add8(dv,dn));
            storeu(hu+2*s_loc,add8(dv,in_));
            V fe{},ge{},fn{},gn{};
            if constexpr(D){
                V zoe2=add8(z,voe2);
                fe=add8(f,ve2);ge=add8(gv,ve2);
                fn=min_s8(fe,zoe2);gn=min_s8(ge,zoe2);
                storeu(hu+3*s_loc,add8(dv,fn));
                storeu(hu+4*s_loc,add8(dv,gn));
            }
            if constexpr(Trace){
#if defined(__AVX2__)
                tr_out->flag[0]=uint32_t(_mm256_movemask_epi8(eq8(z,d)));
                tr_out->flag[1]=uint32_t(_mm256_movemask_epi8(eq8(z,i)));
                if constexpr(D){
                    tr_out->flag[2]=uint32_t(_mm256_movemask_epi8(eq8(z,f)));
                    tr_out->flag[3]=uint32_t(_mm256_movemask_epi8(eq8(z,gv)));
                    tr_out->flag[4]=uint32_t(_mm256_movemask_epi8(eq8(de,dn)));
                    tr_out->flag[5]=uint32_t(_mm256_movemask_epi8(eq8(ie,in_)));
                    tr_out->flag[6]=uint32_t(_mm256_movemask_epi8(eq8(fe,fn)));
                    tr_out->flag[7]=uint32_t(_mm256_movemask_epi8(eq8(ge,gn)));
                }else{
                    tr_out->flag[2]=uint32_t(_mm256_movemask_epi8(eq8(de,dn)));
                    tr_out->flag[3]=uint32_t(_mm256_movemask_epi8(eq8(ie,in_)));
                }
                ++tr_out;
#else
                V bits=vandq_u8(eq8(z,d),splat8(1));
                bits=vorrq_u8(bits,vandq_u8(eq8(z,i),splat8(2)));
                if constexpr(D){
                    bits=vorrq_u8(bits,vandq_u8(eq8(z,f),splat8(4)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(z,gv),splat8(8)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(de,dn),splat8(16)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(ie,in_),splat8(32)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(fe,fn),splat8(64)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(ge,gn),splat8(128)));
                }else{
                    bits=vorrq_u8(bits,vandq_u8(eq8(de,dn),splat8(4)));
                    bits=vorrq_u8(bits,vandq_u8(eq8(ie,in_),splat8(8)));
                }
                storeu(tr_out->flag,bits);
                ++tr_out;
#endif
            }
        };
        if constexpr(Trace){
            for(int u=lo_simd;u<hi_simd;u+=LANES)do_vec.template operator()<0>(u,min_z,v0);
        }else if(cur_lo<cur_hi){
            V mz=min_z;
            int u=lo_simd;
            if(u<lo_in && u<hi_simd){
                V m=loadu(mask_ge_tbl()[cur_lo-u].data());
                if(u+LANES>cur_hi)m=and8(m,loadu(mask_lt_tbl()[cur_hi-u].data()));
                do_vec.template operator()<2>(u,mz,m);
                u+=LANES;
            }
            for(;u<hi_in;u+=LANES)do_vec.template operator()<1>(u,mz,v0);
            if(u<hi_simd){
                V m=loadu(mask_lt_tbl()[cur_hi-u].data());
                do_vec.template operator()<2>(u,mz,m);
            }
            min_z=mz;
        }
        return min_z;
    }
    template<bool Trace>
    [[gnu::always_inline]] static inline V step_simd(uint8_t* __restrict__ H,const uint8_t* __restrict__ prev,
                          const uint8_t* __restrict__ pd,const uint8_t* __restrict__ aa,
                          const uint8_t* __restrict__ bb,int s_loc,int step,uint64_t lo_hi,
                          V min_z,V vx,V ve,V voe,V ve2,V voe2,TraceBlk* tr_out=nullptr){
        const int cur_lo=int(int32_t(lo_hi));
        const int cur_hi=int(int32_t(lo_hi>>32));
        if(__builtin_expect(s_loc==S_FAST,1))
            return step_simd_s<Trace,S_FAST>(H,prev,pd,aa,bb,S_FAST,step,cur_lo,cur_hi,min_z,vx,ve,voe,ve2,voe2,tr_out);
        return step_simd_s<Trace,0>(H,prev,pd,aa,bb,s_loc,step,cur_lo,cur_hi,min_z,vx,ve,voe,ve2,voe2,tr_out);
    }
    static inline void pad_diag(uint8_t* __restrict__ pd,const uint8_t* __restrict__ prev,
                                int lo_simd,int hi_simd,int da,int lo_t,int hi_t,int lo_p,int hi_p){
        if(__builtin_expect(lo_p<hi_p,1)){
            int dl_off=lo_p-(lo_simd+da);
            if(dl_off>0){
                V vvl=splat8(uint8_t(prev[lo_t]+64));
                int u=lo_simd;
                while(dl_off>=LANES && u<hi_simd){storeu(pd+u,vvl);u+=LANES;dl_off-=LANES;}
                if(dl_off>0 && u<hi_simd)storeu(pd+u,blend8(loadu(mask_lt_tbl()[dl_off].data()),vvl,loadu(pd+u)));
            }
            int dr_off=(hi_simd+da)-hi_p;
            if(dr_off>0){
                V vvr=splat8(uint8_t(prev[hi_t-1]+64));
                int u=hi_simd-LANES;
                while(dr_off>=LANES && u>=lo_simd){storeu(pd+u,vvr);u-=LANES;dr_off-=LANES;}
                if(dr_off>0 && u>=lo_simd)storeu(pd+u,blend8(loadu(mask_ge_tbl()[LANES-dr_off].data()),vvr,loadu(pd+u)));
            }
        }else{
            V vgv=splat8(uint8_t(prev[lo_t]+64));
            for(int u=lo_simd;u<hi_simd;u+=LANES)storeu(pd+u,vgv);
        }
    }

    int run(const Gates& g,long long budget){
        auto dispatch_2d=[&]<int SFix,bool SaveTr>(){
            if(g.has_2d)return run_impl<SFix,SaveTr,true>(g,budget);
            return run_impl<SFix,SaveTr,false>(g,budget);
        };
        if(save_tr){
            if(__builtin_expect(s==S_FAST,1))return dispatch_2d.template operator()<S_FAST,true>();
            if(s==S_MICRO)return dispatch_2d.template operator()<S_MICRO,true>();
            if(s==S_TINY)return dispatch_2d.template operator()<S_TINY,true>();
            return dispatch_2d.template operator()<0,true>();
        }else{
            if(s==S_MICRO)return dispatch_2d.template operator()<S_MICRO,false>();
            if(s==S_TINY)return dispatch_2d.template operator()<S_TINY,false>();
            if(__builtin_expect(s==S_FAST,1))return dispatch_2d.template operator()<S_FAST,false>();
            return dispatch_2d.template operator()<0,false>();
        }
    }
    template<int SFix,bool SaveTr,bool Use2D>
    int run_impl(const Gates& g,long long budget){
        const int s_loc=SFix?SFix:s;
        uint8_t* prev=slot_ptr(0);
        uint8_t* H=slot_ptr(1);
        uint8_t* diag=slot_ptr(2);
        prev[0]=0;
        prev[s_loc]=uint8_t(c.o+c.e);
        prev[2*s_loc]=uint8_t(c.o+c.e);
        if constexpr(D){prev[3*s_loc]=uint8_t(c.o2+c.e2);prev[4*s_loc]=uint8_t(c.o2+c.e2);}
        for(int k=1;k<H_ROWS;++k)prev[k*s_loc-2]=prev[k*s_loc-1]=prev[k*s_loc+1]=prev[k*s_loc+2]=64;
        if constexpr(SaveTr){
            pre_lo_w[0]=post_lo_w[0]=0;pre_hi_w[0]=post_hi_w[0]=1;
            check.reserve(min<size_t>(size_t(T/cs_eff+1)*128*(H_ROWS+1), 524288u));
            save_snap(0,prev,diag,0,1,0,0,0,0);
        }

        int lo_t=0,hi_t=1,lo_p=0,hi_p=0;
        int h_lo=0,h_hi=0,h_cen=0,discount=0;
        const int* cenp=center.data();
        const int n_loc=n, m_loc=m, W_loc=W, T_loc=T, gr=g.r;
        const uint8_t* ap0=ap_p+31+W_loc;
        const uint8_t* bp0=bp_p+m_loc+32+W_loc;
        const V v0=splat8(0),vx=splat8(uint8_t(c.x));
        const V ve=splat8(uint8_t(c.e)),voe=splat8(uint8_t(c.o+c.e));
        const V ve2=splat8(uint8_t(c.e2)),voe2=splat8(uint8_t(c.o2+c.e2));
        V min_z=v0;
        const int32_t *VLp=Use2D?g.VLp:nullptr, *VRp=Use2D?g.VRp:nullptr;
        const int *bLp=Use2D?g.baseLp:nullptr, *bRp=Use2D?g.baseRp:nullptr;
        const int s2d=Use2D?g.stride2d:0;
        const int sh=g.sh, k2=2*g.k, gx=g.mass*c.x, galpha=g.alpha;
        const int *nLp=g.needL.data(), *nRp=g.needR.data(), *rebp=g.rebate.data();
        const int lmask=g.L-1;
        const int pmask=(T_loc<16000)?15:7;
        int16_t *preL=SaveTr?pre_lo_w.data():nullptr, *preH=SaveTr?pre_hi_w.data():nullptr;
        int16_t *postL=SaveTr?post_lo_w.data():nullptr, *postH=SaveTr?post_hi_w.data():nullptr;
        long long work_loc=0;
        int peak_loc=0;
        unsigned bad_d=0;

        for(int t=1;t<=T_loc;++t){
            int ci=cenp[t],cj=t-ci;
            int step=ci-cenp[t-1];
            int da=(t>1)?(ci-cenp[t-2]-1):0;
            int reach_lo=lo_t-step, reach_hi=hi_t+1-step;
            if(__builtin_expect(lo_p<hi_p,1)){
                int dl=lo_p-da,dh=hi_p-da;
                if(dl<reach_lo)reach_lo=dl;
                if(dh>reach_hi)reach_hi=dh;
            }
            int grid_lo=-ci>cj-m_loc?-ci:cj-m_loc;
            int grid_hi=(n_loc-ci<cj?n_loc-ci:cj)+1;
            int cur_lo=reach_lo>grid_lo?reach_lo:grid_lo;
            int cur_hi=reach_hi<grid_hi?reach_hi:grid_hi;
            if(__builtin_expect(cur_lo>=cur_hi,0))return -1;
            if(__builtin_expect(-cur_lo>W_loc||cur_hi>W_loc,0))return -3;
            int lo_simd=cur_lo&~LMASK, hi_simd=(cur_hi+LMASK)&~LMASK;
            work_loc+=(hi_simd-lo_simd);
            if(__builtin_expect(work_loc>budget,0)){work=work_loc;return -1;}
            int rad=-cur_lo>cur_hi?-cur_lo:cur_hi;
            if(rad>peak_loc)peak_loc=rad;
            if constexpr(SaveTr){preL[t]=int16_t(cur_lo);preH[t]=int16_t(cur_hi);}

            pad_diag(diag+da,prev,lo_simd,hi_simd,da,lo_t,hi_t,lo_p,hi_p);
            min_z=step_simd_s<false,SFix>(H,prev,diag+da,ap0+ci,bp0-cj,s_loc,step,cur_lo,cur_hi,min_z,vx,ve,voe,ve2,voe2);

            if(__builtin_expect(cur_lo+step==lo_t,1)){
                int d=int(int8_t(H[cur_lo]-prev[lo_t]));
                bad_d|=(unsigned(d+94)>188u);
                h_lo+=d;
            }else{
                int target=max(lo_t,min(hi_t-1,cur_lo+step)), up=lo_t;
                while(up<target){int d=int(int8_t(prev[up+1]-prev[up]));bad_d|=(unsigned(d+94)>188u);h_lo+=d;up++;}
                while(up>target){int d=int(int8_t(prev[up-1]-prev[up]));bad_d|=(unsigned(d+94)>188u);h_lo+=d;up--;}
                int d=int(int8_t(H[cur_lo]-prev[up]));bad_d|=(unsigned(d+94)>188u);
                h_lo+=d;
            }
            if(__builtin_expect(cur_hi-1+step-1==hi_t-1||cur_hi-1+step==hi_t-1,1)){
                int d=int(int8_t(H[cur_hi-1]-prev[hi_t-1]));
                bad_d|=(unsigned(d+94)>188u);
                h_hi+=d;
            }else{
                int target=max(lo_t,min(hi_t-1,cur_hi-1+step)), up=hi_t-1;
                while(up<target){int d=int(int8_t(prev[up+1]-prev[up]));bad_d|=(unsigned(d+94)>188u);h_hi+=d;up++;}
                while(up>target){int d=int(int8_t(prev[up-1]-prev[up]));bad_d|=(unsigned(d+94)>188u);h_hi+=d;up--;}
                int d=int(int8_t(H[cur_hi-1]-prev[up]));bad_d|=(unsigned(d+94)>188u);
                h_hi+=d;
            }
            int prev_h_cen=h_cen;
            {
                int d=int(int8_t(H[0]-prev[0]));
                bad_d|=(unsigned(d+94)>188u);
                h_cen+=d;
            }

            if(__builtin_expect((t&(CS-1))==0,0)){
                int pos=(t/CS-1)*4*(r+1), saving=INF;
                for(int v=0;v<2;++v){
                    const uint8_t* rv=v?H:prev;
                    int hc=v?h_cen:prev_h_cen;
                    int v_lo=v?cur_lo:lo_t, v_hi=v?cur_hi:hi_t;
                    int vals[32];
                    int half=r+1;
                    vals[half]=hc;
                    for(int uu=1;uu<half;++uu){
                        if(uu<v_hi){int d=int(int8_t(rv[uu]-rv[uu-1]));if(abs(d)>=95)return -2;vals[half+uu]=vals[half+uu-1]+d;}
                        else vals[half+uu]=INF;
                    }
                    for(int uu=-1;uu>=-half;--uu){
                        if(uu>=v_lo){int d=int(int8_t(rv[uu]-rv[uu+1]));if(abs(d)>=95)return -2;vals[half+uu]=vals[half+uu+1]+d;}
                        else vals[half+uu]=INF;
                    }
                    for(int uu=-half;uu<half;++uu){
                        int old=g.cut[pos++];
                        if(old<INF){
                            if(vals[half+uu]>=INF){saving=0;break;}
                            saving=min(saving,old-vals[half+uu]);
                        }
                    }
                    if(saving==0)break;
                }
                discount=max(discount,saving-g.O);
            }

            int pre_lo=cur_lo,pre_hi=cur_hi;
            if((t&pmask)<=1){
                if(__builtin_expect(bad_d!=0,0))return -2;
                if constexpr(Use2D){
                    int64_t gxt=int64_t(gx)*t;
                    int reb=rebp[t&lmask], idx_t=t>>sh;
                    int limL_fb=nLp[idx_t]-reb-discount;
                    int limR_fb=nRp[idx_t]-reb-discount;
                    int prev_rL=-1,prev_cL=-1;
                    bool in2dL=false; int32_t vL_tile=0;
                    while(cur_lo<-(gr+1)){
                        int ii=ci+cur_lo,jj=t-ii;
                        int r_t=ii>>sh, c_t=jj>>sh;
                        if(r_t!=prev_rL || c_t!=prev_cL){
                            prev_rL=r_t; prev_cL=c_t;
                            unsigned off=unsigned(c_t-bLp[r_t]);
                            in2dL=(off<unsigned(s2d));
                            if(in2dL)vL_tile=VLp[size_t(r_t)*s2d+off];
                        }
                        bool prune=in2dL
                            ?(int64_t(h_lo+discount)*k2>=int64_t(vL_tile)+gxt+int64_t(galpha)*(ii-jj))
                            :(h_lo>=limL_fb);
                        if(!prune)break;
                        int d=int(int8_t(H[cur_lo+1]-H[cur_lo]));
                        bad_d|=(unsigned(d+94)>188u);
                        h_lo+=d;cur_lo++;
                    }
                    int prev_rR=-1,prev_cR=-1;
                    bool in2dR=false; int32_t vR_tile=0;
                    while(cur_hi>gr+1){
                        int uu=cur_hi-1,ii=ci+uu,jj=t-ii;
                        int r_t=ii>>sh, c_t=jj>>sh;
                        if(r_t!=prev_rR || c_t!=prev_cR){
                            prev_rR=r_t; prev_cR=c_t;
                            unsigned off=unsigned(bRp[r_t]-c_t);
                            in2dR=(off<unsigned(s2d));
                            if(in2dR)vR_tile=VRp[size_t(r_t)*s2d+off];
                        }
                        bool prune=in2dR
                            ?(int64_t(h_hi+discount)*k2>=int64_t(vR_tile)+gxt+int64_t(galpha)*(jj-ii))
                            :(h_hi>=limR_fb);
                        if(!prune)break;
                        int d=int(int8_t(H[uu-1]-H[uu]));
                        bad_d|=(unsigned(d+94)>188u);
                        h_hi+=d;cur_hi--;
                    }
                    if(__builtin_expect(bad_d!=0,0))return -2;
                }else{
                    int idx_t=sh<0?t/g.L:t>>sh;
                    int reb=sh>=0?rebp[t&lmask]:0;
                    int limL=nLp[idx_t]-reb-discount;
                    int limR=nRp[idx_t]-reb-discount;
                    while(cur_lo<-(gr+1)&&h_lo>=limL){
                        int d=int(int8_t(H[cur_lo+1]-H[cur_lo]));
                        bad_d|=(unsigned(d+94)>188u);
                        h_lo+=d;cur_lo++;
                    }
                    while(cur_hi>gr+1&&h_hi>=limR){
                        int uu=cur_hi-1;
                        int d=int(int8_t(H[uu-1]-H[uu]));
                        bad_d|=(unsigned(d+94)>188u);
                        h_hi+=d;cur_hi--;
                    }
                    if(__builtin_expect(bad_d!=0,0))return -2;
                }
            }
            if constexpr(SaveTr){postL[t]=int16_t(cur_lo);postH[t]=int16_t(cur_hi);}

            // Edge padding: fast 4-byte scalar stores on unpruned rows, full vector pad when band shrinks
            {
                int pl_raw=min(pre_lo,lo_t)-2;
                int pr_raw=max(pre_hi,hi_t)+2;
                uint8_t vl_b=uint8_t(H[cur_lo]+64), vr_b=uint8_t(H[cur_hi-1]+64);
                if(__builtin_expect(cur_lo==pre_lo && cur_hi==pre_hi && pl_raw>=cur_lo-4 && pr_raw<=cur_hi+4,1)){
                    uint32_t vl4=uint32_t(vl_b)*0x01010101u;
                    uint32_t vr4=uint32_t(vr_b)*0x01010101u;
                    for(int k=1;k<H_ROWS;++k){
                        uint8_t* pk=H+k*s_loc;
                        memcpy(pk+cur_lo-4,&vl4,4);
                        memcpy(pk+cur_hi,&vr4,4);
                    }
                }else{
                    V vvl=splat8(vl_b);
                    V vvr=splat8(vr_b);
                    int l_vec=cur_lo&~LMASK, r_vec=(cur_hi-1)&~LMASK;
                    int lo_rem=cur_lo-l_vec, hi_rem=cur_hi-r_vec;
                    int pl=pl_raw&~LMASK;
                    int pr=(pr_raw+LMASK)&~LMASK;
                    if(lo_rem>0){
                        V ml=loadu(mask_lt_tbl()[lo_rem].data());
                        for(int k=1;k<H_ROWS;++k){uint8_t* pk=H+k*s_loc;storeu(pk+l_vec,blend8(ml,vvl,loadu(pk+l_vec)));}
                    }
                    if(l_vec-LANES>=pl){
                        for(int k=1;k<H_ROWS;++k){uint8_t* pk=H+k*s_loc;for(int u=l_vec-LANES;u>=pl;u-=LANES)storeu(pk+u,vvl);}
                    }
                    if(hi_rem<LANES){
                        V mr=loadu(mask_ge_tbl()[hi_rem].data());
                        for(int k=1;k<H_ROWS;++k){uint8_t* pk=H+k*s_loc;storeu(pk+r_vec,blend8(mr,vvr,loadu(pk+r_vec)));}
                    }
                    if(r_vec+LANES<pr){
                        for(int k=1;k<H_ROWS;++k){uint8_t* pk=H+k*s_loc;for(int u=r_vec+LANES;u<pr;u+=LANES)storeu(pk+u,vvr);}
                    }
                }
            }
            if constexpr(SaveTr){
                if(__builtin_expect((t&(cs_eff-1))==0,0))
                    save_snap(t,H,prev,cur_lo,cur_hi,lo_t,hi_t,h_cen,prev_h_cen);
            }

            lo_p=lo_t;hi_p=hi_t;
            lo_t=cur_lo;hi_t=cur_hi;
            uint8_t* tmp=diag;diag=prev;prev=H;H=tmp;
        }
        work=work_loc;peak_rad=peak_loc;
        if(bad_d || any_lt_m95(min_z))return -2;
        return h_cen;
    }

    string path(int final_score,const typename Sweep<int16_t>::PilotTraceWord* pbits=nullptr){
        int t=T,i=n,state=0,cur_cost=final_score,rec_cost=0;
        bool pending_ext=false;
        string ops;ops.reserve(T);
        vector<TraceBlk> slab;
        vector<int> start(cs_eff+2);
        string tmp_ops;
        if(pbits)tmp_ops.reserve(cs_eff+4);
        V dummy_z=splat8(0);
        while(t>0){
            int base=((t-1)/cs_eff)*cs_eff;
            // Exact per-chunk pilot trace verification (when state==0 and !pending_ext at chunk boundaries)
            if(pbits && state==0 && !pending_ext && cur_cost>=0){
                int tc=t,ic=i,stc=0,wcost=0;
                bool ok=true;
                tmp_ops.clear();
                while(tc>base){
                    int j=ic-center[tc]+16;
                    if(unsigned(j)>=32){ok=false;break;}
#ifdef __AVX2__
                    constexpr int pstride=D?8:4;
                    auto dst=pbits+size_t(tc)*pstride;
                    unsigned bit=1u<<j;
                    if(!stc){
                        if(dst[0]&bit)stc=1;
                        else if(dst[1]&bit)stc=2;
                        else if(D&&(dst[4]&bit))stc=3;
                        else if(D&&(dst[5]&bit))stc=4;
                    }
                    if(!stc){
                        if(ic<=0||tc-ic<=0){ok=false;break;}
                        bool mm=(a[ic-1]!=b[tc-ic-1]);
                        tmp_ops+=mm?'X':'=';wcost+=mm?c.x:0;--ic;tc-=2;
                    }else{
                        if(stc&1)tmp_ops+='D',--ic;else tmp_ops+='I';
                        bool ext=(dst[stc>2?stc+3:stc+1]&bit)!=0;
                        wcost+=(stc>2?c.e2:c.e)+(ext?0:(stc>2?c.o2:c.o));
                        --tc;
                        if(!ext)stc=0;
                    }
#else
                    uint8_t fb=pbits[size_t(tc)*32+j];
                    if(!stc){
                        if(fb&1)stc=1;
                        else if(fb&2)stc=2;
                        else if(D&&(fb&16))stc=3;
                        else if(D&&(fb&32))stc=4;
                    }
                    if(!stc){
                        if(ic<=0||tc-ic<=0){ok=false;break;}
                        bool mm=(a[ic-1]!=b[tc-ic-1]);
                        tmp_ops+=mm?'X':'=';wcost+=mm?c.x:0;--ic;tc-=2;
                    }else{
                        if(stc&1)tmp_ops+='D',--ic;else tmp_ops+='I';
                        static constexpr uint8_t ext_mask[5]={0,4,8,64,128};
                        bool ext=(fb&ext_mask[stc])!=0;
                        wcost+=(stc>2?c.e2:c.e)+(ext?0:(stc>2?c.o2:c.o));
                        --tc;
                        if(!ext)stc=0;
                    }
#endif
                }
                if(ok && stc==0){
                    int sc_base=snap_cost_h0(base,tc,ic-center[tc]);
                    if(sc_base>=0 && sc_base+wcost==cur_cost){
                        ops.append(tmp_ops);
                        rec_cost+=wcost;
                        t=tc;i=ic;state=0;cur_cost=sc_base;
                        continue;
                    }
                }
            }
            // Replay chunk [base+1 .. t] with Trace=true; if slab would exceed ~512 KiB,
            // use a 2-level sub-chunk (64 rows) replay to cap peak memory on wide SVs.
            const uint8_t* ap0=ap_p+31+W;
            const uint8_t* bp0=bp_p+m+32+W;
            const V v0=splat8(0),vx=splat8(uint8_t(c.x));
            const V ve=splat8(uint8_t(c.e)),voe=splat8(uint8_t(c.o+c.e));
            const V ve2=splat8(uint8_t(c.e2)),voe2=splat8(uint8_t(c.o2+c.e2));
            int total_blks=0;
            for(int v=base+1;v<=t;++v){
                start[v-base]=total_blks;
                int ls=pre_lo_w[v]&~LMASK, hs=(pre_hi_w[v]+LMASK)&~LMASK;
                total_blks+=(hs-ls)/LANES;
            }
            auto trace_from_slab=[&](int sb,int se)->bool{
                while(t>sb){
                    int ls=pre_lo_w[t]&~LMASK, hs=(pre_hi_w[t]+LMASK)&~LMASK;
                    int u=i-center[t]-ls;
                    if(u<0||u>=hs-ls)return false;
                    const TraceBlk& blk=slab[start[t-sb]+u/LANES];
                    int lane=u&LMASK;
                    if(pending_ext){
                        int ext_idx=(state-1)+(D?4:2);
                        if(!blk.get(ext_idx,lane)){rec_cost+=(state>2?c.o2:c.o);state=0;}
                        pending_ext=false;
                    }
                    if(!state){
                        if(blk.get(0,lane))state=1;
                        else if(blk.get(1,lane))state=2;
                        else if constexpr(D){
                            if(blk.get(2,lane))state=3;
                            else if(blk.get(3,lane))state=4;
                        }
                    }
                    if(!state){
                        if(i<=0||t-i<=0)return false;
                        bool mm=(a[i-1]!=b[t-i-1]);
                        ops+=mm?'X':'=';rec_cost+=mm?c.x:0;--i;t-=2;
                    }else{
                        bool del=(state&1)!=0;
                        ops+=del?'D':'I';i-=del;--t;
                        rec_cost+=(state>2?c.e2:c.e);
                        if(t==0){
                            rec_cost+=(state>2?c.o2:c.o);state=0;
                        }else if(t==sb){
                            pending_ext=true;
                            break;
                        }else{
                            int lsp=pre_lo_w[t]&~LMASK, hsp=(pre_hi_w[t]+LMASK)&~LMASK;
                            int up=i-center[t]-lsp;
                            if(up<0||up>=hsp-lsp)return false;
                            const TraceBlk& blkp=slab[start[t-sb]+up/LANES];
                            int ext_idx=(state-1)+(D?4:2);
                            if(!blkp.get(ext_idx,up&LMASK)){rec_cost+=(state>2?c.o2:c.o);state=0;}
                        }
                    }
                }
                (void)se;
                return true;
            };
            auto step_one_row=[&](int v,uint8_t*& prev,uint8_t*& H,uint8_t*& diag,int& lo_t,int& hi_t,int& lo_p,int& hi_p,TraceBlk* tr_out){
                int ci=center[v],cj=v-ci;
                int step=ci-center[v-1], da=(v>1)?(ci-center[v-2]-1):0;
                int cl=pre_lo_w[v], ch=pre_hi_w[v];
                int ls=cl&~LMASK, hs=(ch+LMASK)&~LMASK;
                pad_diag(diag+da,prev,ls,hs,da,lo_t,hi_t,lo_p,hi_p);
                uint64_t lh=uint64_t(uint32_t(cl))|(uint64_t(uint32_t(ch))<<32);
                if(tr_out) step_simd<true>(H,prev,diag+da,ap0+ci,bp0-cj,s,step,lh,dummy_z,vx,ve,voe,ve2,voe2,tr_out);
                else step_simd<false>(H,prev,diag+da,ap0+ci,bp0-cj,s,step,lh,dummy_z,vx,ve,voe,ve2,voe2,nullptr);
                int pl_new=post_lo_w[v], ph_new=post_hi_w[v];
                uint8_t vl=uint8_t(H[pl_new]+64), vr=uint8_t(H[ph_new-1]+64);
                int pl=min(cl,lo_t)-2, pr=max(ch,hi_t)+2;
                for(int k=1;k<H_ROWS;++k){
                    uint8_t* pk=H+k*s;
                    if(pl_new>pl)memset(pk+pl,vl,pl_new-pl);
                    if(pr>ph_new)memset(pk+ph_new,vr,pr-ph_new);
                }
                lo_p=lo_t;hi_p=hi_t;
                lo_t=pl_new;hi_t=ph_new;
                uint8_t* tmp=diag;diag=prev;prev=H;H=tmp;
            };
            constexpr int CAP_BLKS=32768;
            if(total_blks<=CAP_BLKS){
                uint8_t* prev=slot_ptr(0);
                uint8_t* H=slot_ptr(1);
                uint8_t* diag=slot_ptr(2);
                load_snap(base,prev,diag);
                int lo_t=post_lo_w[base],hi_t=post_hi_w[base];
                int lo_p=base?post_lo_w[base-1]:0,hi_p=base?post_hi_w[base-1]:0;
                if(int(slab.size())<total_blks)slab.resize(total_blks);
                for(int v=base+1;v<=t;++v)
                    step_one_row(v,prev,H,diag,lo_t,hi_t,lo_p,hi_p,slab.data()+start[v-base]);
                if(!trace_from_slab(base,t))return {};
            }else{
                constexpr int SUB_CS=64;
                int nsub=(t-base+SUB_CS-1)/SUB_CS;
                vector<uint8_t> sub_buf;
                vector<int> sub_off(nsub,0);
                {
                    uint8_t* prev=slot_ptr(0);
                    uint8_t* H=slot_ptr(1);
                    uint8_t* diag=slot_ptr(2);
                    load_snap(base,prev,diag);
                    int lo_t=post_lo_w[base],hi_t=post_hi_w[base];
                    int lo_p=base?post_lo_w[base-1]:0,hi_p=base?post_hi_w[base-1]:0;
                    auto save_sub=[&](int sid,int vt){
                        sub_off[sid]=int(sub_buf.size());
                        int lt=post_lo_w[vt],ht=post_hi_w[vt];
                        int lp=vt?post_lo_w[vt-1]:0,hp=vt?post_hi_w[vt-1]:0;
                        int st_=ht-lt,sp_=hp-lp;
                        sub_buf.resize(sub_buf.size()+size_t(H_ROWS)*st_+size_t(sp_));
                        uint8_t* out=sub_buf.data()+sub_off[sid];
                        for(int k=0;k<H_ROWS;++k){memcpy(out,prev+k*s+lt,st_);out+=st_;}
                        if(sp_>0)memcpy(out,diag+lp,sp_);
                    };
                    save_sub(0,base);
                    for(int v=base+1;v<=t;++v){
                        step_one_row(v,prev,H,diag,lo_t,hi_t,lo_p,hi_p,nullptr);
                        int dv=v-base;
                        if((dv&(SUB_CS-1))==0 && dv/SUB_CS<nsub) save_sub(dv/SUB_CS,v);
                    }
                }
                while(t>base){
                    int sid=(t-1-base)/SUB_CS;
                    int sb=base+sid*SUB_CS;
                    uint8_t* prev=slot_ptr(0);
                    uint8_t* H=slot_ptr(1);
                    uint8_t* diag=slot_ptr(2);
                    {
                        int lt=post_lo_w[sb],ht=post_hi_w[sb];
                        int lp=sb?post_lo_w[sb-1]:0,hp=sb?post_hi_w[sb-1]:0;
                        int st_=ht-lt,sp_=hp-lp;
                        const uint8_t* in=sub_buf.data()+sub_off[sid];
                        for(int k=0;k<H_ROWS;++k){memcpy(prev+k*s+lt,in,st_);in+=st_;}
                        if(sp_>0)memcpy(diag+lp,in,sp_);
                        uint8_t vl=uint8_t(prev[lt]+64), vr=uint8_t(prev[ht-1]+64);
                        int pl=sb?min(int(pre_lo_w[sb]),lp)-2:lt-2;
                        int pr=sb?max(int(pre_hi_w[sb]),hp)+2:ht+2;
                        for(int k=1;k<H_ROWS;++k){
                            uint8_t* pk=prev+k*s;
                            if(lt>pl)memset(pk+pl,vl,lt-pl);
                            if(pr>ht)memset(pk+ht,vr,pr-ht);
                        }
                    }
                    int lo_t=post_lo_w[sb],hi_t=post_hi_w[sb];
                    int lo_p=sb?post_lo_w[sb-1]:0,hi_p=sb?post_hi_w[sb-1]:0;
                    int sblks=0;
                    for(int v=sb+1;v<=t;++v){
                        start[v-sb]=sblks;
                        int ls=pre_lo_w[v]&~LMASK, hs=(pre_hi_w[v]+LMASK)&~LMASK;
                        sblks+=(hs-ls)/LANES;
                    }
                    if(int(slab.size())<sblks)slab.resize(sblks);
                    for(int v=sb+1;v<=t;++v)
                        step_one_row(v,prev,H,diag,lo_t,hi_t,lo_p,hi_p,slab.data()+start[v-sb]);
                    if(!trace_from_slab(sb,t))return {};
                }
            }
            cur_cost=(state==0 && !pending_ext)?snap_cost_h0(base,t,i-center[t]):-1;
        }
        if(pending_ext){rec_cost+=(state>2?c.o2:c.o);state=0;}
        if(i!=0||t!=0||state!=0||rec_cost!=final_score)return {};
        reverse(ops.begin(),ops.end());
        return ops;
    }
};
// Fixed-width moving-center Gates-certified residue strip (score-only, zero dynamic edge/pad overhead).
// Exactness: every in-grid boundary cell at u=-WH and u=+WH-1 is verified against Theorem 1B 2D/1D gates.
// Returns score on full certification, -3 if band too narrow, -2 on wrap guard -> clean fallback to ResidueSweep.
template<bool D,int WH>
inline int fixed_strip_cert(const string& a,const string& b,Costs c,const vector<int>& center,const Gates& g){
    using RS=ResidueSweep<D>;
    using V=typename RS::V;
    constexpr int LANES=RS::LANES;
    constexpr int W=2*WH;
    static_assert(W%LANES==0);
    constexpr int NV=W/LANES;
    const int n=int(a.size()),m=int(b.size()),T=n+m;
    if(max({c.x,c.o+c.e,D?c.o2+c.e2:0})>30)return -2;
    if(!g.has_2d || n>3500 || m>3500 || WH<=g.r+2)return -3;
    constexpr int PAD=WH+32;
    uint8_t ap[4096],bp[4096];
    memset(ap,0,PAD); memset(ap+PAD+n,0,PAD);
    memset(bp,1,PAD); memset(bp+PAD+m,1,PAD);
    memcpy(ap+PAD,a.data(),n);
    reverse_copy(b.begin(),b.end(),bp+PAD);
    constexpr int ST=W+2*LANES;
    alignas(32) uint8_t hbuf[3][ST]{},d1[ST]{},i1[ST]{},d2[ST]{},i2[ST]{};
    auto gap_fn=[&](int d)->int{return !d?0:(D?min(c.o+c.e*d,c.o2+c.e2*d):c.o+c.e*d);};
    uint8_t *diag=hbuf[0]+LANES,*prev=hbuf[1]+LANES,*H=hbuf[2]+LANES;
    uint8_t *D1=d1+LANES,*I1=i1+LANES,*D2=d2+LANES,*I2=i2+LANES;
    for(int x=0;x<W;++x){
        int u=x-WH, gg=gap_fn(abs(u));
        prev[x]=uint8_t(gg);
        diag[x]=uint8_t(gg+64);
        D1[x]=uint8_t(u>0?min(gg+c.o+c.e,c.o+c.e*(u+1)):gg+c.o+c.e);
        I1[x]=uint8_t(u<0?min(gg+c.o+c.e,c.o+c.e*(-u+1)):gg+c.o+c.e);
        if constexpr(D){
            D2[x]=uint8_t(u>0?min(gg+c.o2+c.e2,c.o2+c.e2*(u+1)):gg+c.o2+c.e2);
            I2[x]=uint8_t(u<0?min(gg+c.o2+c.e2,c.o2+c.e2*(-u+1)):gg+c.o2+c.e2);
        }
    }
    const V v0=RS::splat8(0),vx=RS::splat8(uint8_t(c.x));
    const V ve=RS::splat8(uint8_t(c.e)),voe=RS::splat8(uint8_t(c.o+c.e));
    const V ve2=RS::splat8(uint8_t(c.e2)),voe2=RS::splat8(uint8_t(c.o2+c.e2)),v80=RS::splat8(80);
    alignas(32) static constexpr auto el_a=[](){std::array<uint8_t,LANES> s{};s[0]=255;return s;}();
    alignas(32) static constexpr auto er_a=[](){std::array<uint8_t,LANES> s{};s[LANES-1]=255;return s;}();
    const V el=RS::loadu(el_a.data()),er=RS::loadu(er_a.data());
    V min_z=v0;
    int h_lo=gap_fn(WH),h_hi=gap_fn(WH-1),h_cen=0;
    unsigned bad_d=0;
    const int* __restrict__ cenp=center.data();
    const uint8_t* ap0=ap+PAD-WH-1;
    const uint8_t* bp0=bp+PAD+m-WH;
    const int32_t *VLp=g.VLp,*VRp=g.VRp;
    const int *bLp=g.baseLp,*bRp=g.baseRp;
    const int s2d=g.stride2d;
    const int sh=g.sh,k2=2*g.k,gx=g.mass*c.x,galpha=g.alpha;
    const int64_t gp=int64_t(gx)+galpha, gm=int64_t(gx)-galpha;
    const int *nLp=g.needL.data(),*nRp=g.needR.data(),*rebp=g.rebate.data(),lmask=g.L-1;
    int prev_rtL=-1,prev_ctL=-1,prev_rtR=-1,prev_ctR=-1;
    bool in2dL=false,in2dR=false;
    int64_t vL_tile=0,vR_tile=0;
    for(int t=1;t<=T;++t){
        const int ci=cenp[t],cj=t-ci;
        const int step=ci-cenp[t-1],da=t>1?ci-cenp[t-2]-1:0;
        if(da<0)diag[-1]=uint8_t(prev[0]+64);
        else if(da>0)diag[W]=uint8_t(prev[W-1]+64);
#if defined(__AVX2__)
        D1[-1]=uint8_t(prev[0]+64); I1[W]=uint8_t(prev[W-1]+64);
        if constexpr(D){D2[-1]=uint8_t(prev[0]+64); I2[W]=uint8_t(prev[W-1]+64);}
#endif
        const uint8_t *aa=ap0+ci,*bb=bp0-cj,*pd=diag+da;
        if(step){
#if !defined(__AVX2__)
            V i1_c=RS::loadu(I1),i2_c=D?RS::loadu(I2):v0;
#endif
            #pragma clang loop unroll(full)
            for(int v=0;v<NV;++v){
                int x=v*LANES;
                V mm=RS::mm8(RS::loadu(aa+x),RS::loadu(bb+x),vx);
                V dv=RS::add8(RS::loadu(pd+x),mm);
                V d=RS::sub8(RS::loadu(D1+x),dv);
#if !defined(__AVX2__)
                V i1_n=(v+1<NV)?RS::loadu(I1+x+LANES):v0;
                V i=RS::sub8(vextq_u8(i1_c,i1_n,1),dv);
                i1_c=i1_n;
#else
                V i=RS::sub8(RS::loadu(I1+x+1),dv);
#endif
                if(v==NV-1)i=RS::blend8(er,v80,i);
                V z=RS::min_s8(v0,RS::min_s8(d,i));
                V f{},gv{};
                if constexpr(D){
                    f=RS::sub8(RS::loadu(D2+x),dv);
#if !defined(__AVX2__)
                    V i2_n=(v+1<NV)?RS::loadu(I2+x+LANES):v0;
                    gv=RS::sub8(vextq_u8(i2_c,i2_n,1),dv);
                    i2_c=i2_n;
#else
                    gv=RS::sub8(RS::loadu(I2+x+1),dv);
#endif
                    if(v==NV-1)gv=RS::blend8(er,v80,gv);
                    z=RS::min_s8(z,RS::min_s8(f,gv));
                }
                min_z=RS::min_s8(min_z,z);
                RS::storeu(H+x,RS::add8(dv,z));
                V zoe=RS::add8(z,voe);
                RS::storeu(D1+x,RS::add8(dv,RS::min_s8(RS::add8(d,ve),zoe)));
                RS::storeu(I1+x,RS::add8(dv,RS::min_s8(RS::add8(i,ve),zoe)));
                if constexpr(D){
                    V zoe2=RS::add8(z,voe2);
                    RS::storeu(D2+x,RS::add8(dv,RS::min_s8(RS::add8(f,ve2),zoe2)));
                    RS::storeu(I2+x,RS::add8(dv,RS::min_s8(RS::add8(gv,ve2),zoe2)));
                }
            }
        }else{
#if !defined(__AVX2__)
            V d1_c=RS::loadu(D1+(NV-1)*LANES),d2_c=D?RS::loadu(D2+(NV-1)*LANES):v0;
#endif
            #pragma clang loop unroll(full)
            for(int v=NV-1;v>=0;--v){
                int x=v*LANES;
                V mm=RS::mm8(RS::loadu(aa+x),RS::loadu(bb+x),vx);
                V dv=RS::add8(RS::loadu(pd+x),mm);
#if !defined(__AVX2__)
                V d1_p=(v>0)?RS::loadu(D1+x-LANES):v0;
                V d=RS::sub8(vextq_u8(d1_p,d1_c,15),dv);
                d1_c=d1_p;
#else
                V d=RS::sub8(RS::loadu(D1+x-1),dv);
#endif
                V i=RS::sub8(RS::loadu(I1+x),dv);
                if(v==0)d=RS::blend8(el,v80,d);
                V z=RS::min_s8(v0,RS::min_s8(d,i));
                V f{},gv{};
                if constexpr(D){
#if !defined(__AVX2__)
                    V d2_p=(v>0)?RS::loadu(D2+x-LANES):v0;
                    f=RS::sub8(vextq_u8(d2_p,d2_c,15),dv);
                    d2_c=d2_p;
#else
                    f=RS::sub8(RS::loadu(D2+x-1),dv);
#endif
                    gv=RS::sub8(RS::loadu(I2+x),dv);
                    if(v==0)f=RS::blend8(el,v80,f);
                    z=RS::min_s8(z,RS::min_s8(f,gv));
                }
                min_z=RS::min_s8(min_z,z);
                RS::storeu(H+x,RS::add8(dv,z));
                V zoe=RS::add8(z,voe);
                RS::storeu(D1+x,RS::add8(dv,RS::min_s8(RS::add8(d,ve),zoe)));
                RS::storeu(I1+x,RS::add8(dv,RS::min_s8(RS::add8(i,ve),zoe)));
                if constexpr(D){
                    V zoe2=RS::add8(z,voe2);
                    RS::storeu(D2+x,RS::add8(dv,RS::min_s8(RS::add8(f,ve2),zoe2)));
                    RS::storeu(I2+x,RS::add8(dv,RS::min_s8(RS::add8(gv,ve2),zoe2)));
                }
            }
        }
        int dc=int(int8_t(H[WH]-prev[WH]));
        int dl=int(int8_t(H[0]-prev[0]));
        int dr=int(int8_t(H[W-1]-prev[W-1]));
        bad_d|=(unsigned(dc+94)>188u)|(unsigned(dl+94)>188u)|(unsigned(dr+94)>188u);
        h_cen+=dc; h_lo+=dl; h_hi+=dr;
        int iiL=ci-WH,jjL=t-iiL;
        if(unsigned(iiL)<=unsigned(n) && unsigned(jjL)<=unsigned(m)){
            int rt=iiL>>sh,ct=jjL>>sh;
            if(__builtin_expect(rt!=prev_rtL || ct!=prev_ctL,0)){
                prev_rtL=rt; prev_ctL=ct;
                unsigned off=unsigned(ct-bLp[rt]);
                in2dL=(off<unsigned(s2d));
                if(in2dL)vL_tile=int64_t(VLp[size_t(rt)*s2d+off]);
            }
            bool ok=in2dL?(int64_t(h_lo)*k2>=vL_tile+gp*iiL+gm*jjL):(h_lo>=nLp[t>>sh]-rebp[t&lmask]);
            if(__builtin_expect(!ok,0))return -3;
        }
        int iiR=ci+WH-1,jjR=t-iiR;
        if(unsigned(iiR)<=unsigned(n) && unsigned(jjR)<=unsigned(m)){
            int rt=iiR>>sh,ct=jjR>>sh;
            if(__builtin_expect(rt!=prev_rtR || ct!=prev_ctR,0)){
                prev_rtR=rt; prev_ctR=ct;
                unsigned off=unsigned(bRp[rt]-ct);
                in2dR=(off<unsigned(s2d));
                if(in2dR)vR_tile=int64_t(VRp[size_t(rt)*s2d+off]);
            }
            bool ok=in2dR?(int64_t(h_hi)*k2>=vR_tile+gp*jjR+gm*iiR):(h_hi>=nRp[t>>sh]-rebp[t&lmask]);
            if(__builtin_expect(!ok,0))return -3;
        }
        uint8_t* tmp=diag;diag=prev;prev=H;H=tmp;
    }
    if(bad_d || RS::any_lt_m95(min_z))return -2;
    return h_cen;
}
#endif
template<bool D> [[gnu::noinline]] Result attempt(const string& a,const string& b,Costs c,int r,int k,int L,Stats& st,long long budget=2000000000,bool cache=false){
    st={};
    if(k < -16 || k > 16 || (k && (L<=0 || L>65536)) || r<1 || r>15)return {-1,{}};
    auto center=guide(a,b);
    int T=a.size()+b.size();
    int core=k?r:7;
    if(!k)r=15; // exactly 32 pilot cells, without scalar tails
    int mass=k<0?2:1;
    k=abs(k);
    Result held{-1,{}};
#ifdef RIM_VECTOR16
    BytePilotBits pilot_bits;
#endif
    Gates g(core,k?k:9,L?L:128,a.size(),b.size(),c,mass);
    {
        int raw_s[12004];
        if(!k&&T<6000){g.raw_p=raw_s;}
        else if(!k&&T<300000){g.raw.resize(2*(T+1));g.raw_p=g.raw.data();}
        #ifdef RIM_VECTOR16
        if(!k&&g.raw_p&&32LL*T<=budget){
            g.cut.reserve(64*(T/CS));
            const bool keep_pb=cache && (D || T<24000);
            held=cache?byte_pilot<D,true>(a,b,c,center,g,keep_pb?&pilot_bits:nullptr):byte_pilot<D,false>(a,b,c,center,g);
            if(held.score<0){
                g.cut.clear();
                Sweep<int16_t> t(a,b,c,center,16,15);
                held=cache?t.template recorded<D>(g):t.template recorded<D,false>(g);
                if(held.score<0)g.cut.clear();
            }
        }
        #endif
        if(held.score>=0)st.pilot=held.score;
        else{
            Sweep<int> s(a,b,c,center,r+1,r);
            st.pilot=s.run<D,true>(g,budget);
        }
        if(st.pilot<0)return {-1,{}};
        int max_cen_dev=0;
        if(!k){
            double rate=2.*st.pilot/max(1,T);
            if constexpr(!D){
                if(rate>=0.30){
                    const int64_t diff_nm=int64_t(a.size())-int64_t(b.size());
                    const int T_div=max(1,T);
                    for(int t=0;t<=T;t+=16){
                        int lin=int((diff_nm*t)/T_div);
                        max_cen_dev=max(max_cen_dev,abs(2*center[t]-t-lin));
                    }
                }
            }
            if(!D && max_cen_dev>=2000 && rate>=0.30 && rate<0.76 && T>=45000)k=9,L=64,mass=2;
            else if(!D && T<6000 && max_cen_dev>=180 && rate>=0.55)k=7,L=32,mass=1;
            else if(rate<.28)k=9,L=128;
            else if(rate<.39 && T<35000)k=7,L=32;
            else if(rate<.39)k=7,L=64;
            else if(rate<.81 && rate>=.53 && T>=140000)k=9,L=64,mass=2;
            else if(rate<.53 && T>=50000)k=7,L=64;
            else if(rate<.45 && T<35000)k=6,L=32;
            else if(rate<(D?.74:.76) && T>=10000)k=9,L=32,mass=2;
            else if(T<6000)k=8,L=64,mass=2;
            else if(T<35000)k=8,L=32,mass=2;
            else k=8,L=16,mass=2;
            if(g.raw_p){
                // Aggregate the two pilot rims after choosing k and tile
                // width. Limit this extra temporary storage on very long pairs.
                g.k=k;g.L=L;g.mass=mass;g.sh=__builtin_ctz(unsigned(L));
                g.enable_directional(c);
                g.sinks[0].reserve(2*(T/L)+8);g.sinks[1].reserve(2*(T/L)+8);
                auto& s0=g.sinks[0]; auto& s1=g.sinks[1];
                const int gr=g.r, gsh=g.sh, gO=g.O;
                const long long k2=2LL*k, gx=1LL*mass*c.x, ga=g.alpha, base_c=2LL*mass*c.x*(k-1);
                const long long gp=gx+ga, gm=gx-ga;
                const int* __restrict__ rp=g.raw_p;
                const int* __restrict__ cp=center.data();
                int bi0=-1,bj0=-1,bi1=-1,bj1=-1;
                for(int t=1;t<=T;++t){
                    int v0=rp[2*t];
                    if(v0<INF){
                        int i=cp[t]-gr, j=t-i;
                        long long u=k2*(v0+gO)-gp*i-gm*j+base_c;
                        int ti=i>>gsh, tj=j>>gsh;
                        if(ti!=bi0 || tj!=bj0){s0.push_back({ti,tj,u});bi0=ti;bj0=tj;}
                        else if(u>s0.back().val)s0.back().val=u;
                    }
                    int v1=rp[2*t+1];
                    if(v1<INF){
                        int i=cp[t]+gr, j=t-i;
                        long long u=k2*(v1+gO)-gm*i-gp*j+base_c;
                        int ti=i>>gsh, tj=j>>gsh;
                        if(ti!=bi1 || tj!=bj1){s1.push_back({ti,tj,u});bi1=ti;bj1=tj;}
                        else if(u>s1.back().val)s1.back().val=u;
                    }
                }
                g.raw_p=nullptr;
                vector<int>().swap(g.raw);
            }else if(g.k!=k || g.L!=L || g.mass!=mass){
                g=Gates(core,k,L,a.size(),b.size(),c,mass);
                Sweep<int> s(a,b,c,center,r+1,r);
                if(s.run<D,true>(g,budget)<0)return {-1,{}};
            }
        }
    }
    st.k=k;st.tile=L;st.mass=mass;
    if(c.x*mass>2*k*c.e || 2*k*(c.o+c.e)<mass*c.x*(2*k-1) ||
        (D&&(c.x*mass>2*k*c.e2||2*k*(c.o2+c.e2)<mass*c.x*(2*k-1))))return {-1,{}};
    if(!g.build(a,b,center,100000000))return {-1,{}};
    st.hits=g.visits;
    auto finish=[&]<class Cell>(int cap,bool try_notr)->Result{
        if(try_notr){
            Sweep<Cell> s(a,b,c,center,min(cap,T+32),r);
            int score=s.template run<D,false>(g,budget,0,false);
            st.mean_cells=int(s.work/max(1,T));st.peak_radius=*max_element(s.widths.begin(),s.widths.end());
            if(score<0)return {score,{}};
            if(held.score==score){st.pass=true;return std::move(held);}
        }
        Sweep<Cell> s(a,b,c,center,min(cap,T+32),r);
        int score=s.template run<D,false>(g,budget,0,true);
        st.mean_cells=int(s.work/max(1,T));st.peak_radius=*max_element(s.widths.begin(),s.widths.end());
        if(score<0)return {score,{}};
        st.pass=true;
        if(cache&&held.score==score)return std::move(held);
#ifdef RIM_VECTOR16
        return {score,s.template path<D>(score,pilot_bits.get())};
#else
        return {score,s.template path<D>()};
#endif
    };
    #ifdef RIM_VECTOR16
    bool rs_hit_2048=false;
    if(max({c.x,c.o+c.e,D?c.o2+c.e2:0})<=30 && T>0){
        auto try_rs=[&](auto&& self,int cap,bool save_tr)->Result{
            ResidueSweep<D> rs(a,b,c,center,min(cap,T+32),r,save_tr);
            int score=rs.run(g,budget);
            st.mean_cells=int(rs.work/max(1,T));st.peak_radius=rs.peak_rad;
            if(score<0)return {score,{}};
            if(cache&&held.score==score){st.pass=true;return std::move(held);}
            if(!save_tr)return self(self,cap,true);
            string ops=rs.path(score,pilot_bits.get());
            if(ops.empty())return {-2,{}};
            st.pass=true;
            return {score,std::move(ops)};
        };
        const bool high_sv=(!D && T<6000 && 2*st.pilot>=T*55/100);
        const bool very_high=(T<8000 && 2*st.pilot>=T*72/100);
        const bool skip_tr=(T<8000 && cache && held.score>=0 && !high_sv && !very_high);
        if(skip_tr && !high_sv && g.has_2d && a.size()<=3500 && b.size()<=3500){
            int fsc=(T<=3600)?fixed_strip_cert<D,48>(a,b,c,center,g):fixed_strip_cert<D,64>(a,b,c,center,g);
            if(fsc==-3 && T<=3600)fsc=fixed_strip_cert<D,64>(a,b,c,center,g);
            if(fsc>=0 && fsc==held.score){st.pass=true;return std::move(held);}
        }
        int init_cap=(high_sv||very_high)?1024:((T<6000)?128:((T<8000)?256:(T<35000?1024:2048)));
        auto r8=try_rs(try_rs,init_cap,!skip_tr);
        if(r8.score>=-1)return r8;
        if(r8.score==-3 && init_cap<256){
            r8=try_rs(try_rs,256,!skip_tr);
            if(r8.score>=-1)return r8;
        }
        if(r8.score==-3 && init_cap<1024){
            r8=try_rs(try_rs,1024,!skip_tr);
            if(r8.score>=-1)return r8;
        }
        if(r8.score==-3){
            if(init_cap>=2048)rs_hit_2048=true;
            r8=try_rs(try_rs,8192,T<100000 || !(cache && held.score>=0));
            if(r8.score>=-1)return r8;
        }
    }
    if(!rs_hit_2048){
        auto narrow=finish.template operator()<int16_t>(2048, T>=20000 && cache && held.score>=0);
        if(narrow.score>=-1)return narrow;
        if(narrow.score==-3)rs_hit_2048=true;
    }
    if(rs_hit_2048){
        auto narrow=finish.template operator()<int16_t>(8192, false);
        if(narrow.score>=-1)return narrow;
    }
    #endif
    auto full=finish.template operator()<int>(8192, false);
    if(full.score<0)return {-1,{}};
    return full;
}
}
