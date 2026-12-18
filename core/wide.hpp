#pragma once
#include "tiny.hpp"
#include <array>
namespace wide {
#if defined(__AVX2__) || defined(__aarch64__) || defined(_M_ARM64)
using std::string;
// Each selected word of 7 characters is disjoint and absent from the other
// entire string. Hash collisions can remove credit but never create it.
static constexpr int MAX_N=3200;
inline const std::array<uint64_t,64>& around6_tbl(){
    static const std::array<uint64_t,64> a=[](){
        std::array<uint64_t,64> t{};
        for(int l=0;l<64;++l)
            for(int bit=0;bit<6;bit+=2)
                for(int d=1;d<=3;++d)
                    t[l]|=1ULL<<(l^(d<<bit));
        return t;
    }();
    return a;
}
template<int Max=MAX_N>
struct MarkersT{
    uint16_t prefix[Max+1],suffix[Max+1];
    void build(const string& a,const string& b){
        uint64_t seen[256]{};
        uint8_t miss[Max+1]{};
        unsigned h=0;
        for(int j=0;j<int(b.size());++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&16383u;
            if(j>=6)seen[h>>6]|=1ULL<<(h&63);
        }
        int n=a.size();
        prefix[0]=0;int end=0;
        for(int i=1;i<=n;++i){
            h=((h<<2)|((unsigned(a[i-1])>>1)&3))&16383u;
            bool ok=(i>=7)&&!((seen[h>>6]>>(h&63))&1ULL);
            miss[i]=ok;
            bool take=ok&&i-end>=7;
            prefix[i]=prefix[i-1]+take;
            if(take)end=i;
        }
        end=n;suffix[n]=0;
        for(int i=n-1;i>=0;--i){
            bool take=end-i>=7&&miss[i+7];
            suffix[i]=suffix[i+1]+take;
            if(take)end=i;
        }
    }
    static void build_pair(const string& a,const string& b,MarkersT& A,MarkersT& B){
        const int n=int(a.size()),m=int(b.size());
        uint64_t seenA[256]{},seenB[256]{};
        uint16_t ha[Max+1],hb[Max+1];
        unsigned h=0;
        for(int i=0;i<n;++i){
            h=((h<<2)|((unsigned(a[i])>>1)&3))&16383u;
            ha[i]=uint16_t(h);
            if(i>=6)seenA[h>>6]|=1ULL<<(h&63);
        }
        h=0;
        for(int j=0;j<m;++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&16383u;
            hb[j]=uint16_t(h);
            if(j>=6)seenB[h>>6]|=1ULL<<(h&63);
        }
        auto fill=[](MarkersT& M,const uint16_t* hs,const uint64_t* seenOther,int len){
            uint8_t miss[Max+1]{};
            M.prefix[0]=0;int end=0;
            for(int i=1;i<=len;++i){
                unsigned x=hs[i-1];
                bool ok=(i>=7)&&!((seenOther[x>>6]>>(x&63))&1ULL);
                miss[i]=ok;
                bool take=ok&&i-end>=7;
                M.prefix[i]=M.prefix[i-1]+take;
                if(take)end=i;
            }
            end=len;M.suffix[len]=0;
            for(int i=len-1;i>=0;--i){
                bool take=end-i>=7&&miss[i+7];
                M.suffix[i]=M.suffix[i+1]+take;
                if(take)end=i;
            }
        };
        fill(A,ha,seenB,n);
        fill(B,hb,seenA,m);
    }
};
using Markers=MarkersT<MAX_N>;
struct MarkersPtr{const uint16_t* suffix;};
// Overlapping k=8, mass=2 markers for dual-affine (x=4, o1=6, e1=2, o2=24, e2=1).
// Exact weight per 8-mer: 0 if exact match in b, 4 if Hamming-1 in b, 8 otherwise.
// Every mismatch (4), I1 (6+2l >= l+7), I2 (24+l >= l+7), D1 (6+2l >= 7),
// D2 (24+l >= 7), and split-boundary open gap satisfies:
//   cost(leg) >= 1 * (net_opposite_gaps) + (sum c[p]) / 8   with ZERO slack!
template<int Max=MAX_N>
struct Markers8M2T{
    int prefix[Max+1],suffix[Max+1];
    void build(const string& a,const string& b){
        uint64_t seen0[1024]{},seen1[1024]{};
        const auto& ar6=around6_tbl();
        unsigned h=0;
        for(int j=0;j<int(b.size());++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&65535u;
            if(j>=7){
                uint64_t bit=1ULL<<(h&63);
                if(!(seen0[h>>6]&bit)){
                    seen0[h>>6]|=bit;
                    seen1[h>>6]|=ar6[h&63];
                    for(int sh=6;sh<16;sh+=2){
                        seen1[(h^(1u<<sh))>>6]|=bit;
                        seen1[(h^(2u<<sh))>>6]|=bit;
                        seen1[(h^(3u<<sh))>>6]|=bit;
                    }
                }
            }
        }
        int n=int(a.size());
        uint8_t c[Max+1]{};
        h=0;
        for(int i=0;i<n;++i){
            h=((h<<2)|((unsigned(a[i])>>1)&3))&65535u;
            if(i>=7){
                uint64_t bit=1ULL<<(h&63);
                if(seen0[h>>6]&bit)c[i-7]=0;
                else if(seen1[h>>6]&bit)c[i-7]=4;
                else c[i-7]=8;
            }
        }
        prefix[0]=0;
        for(int i=1;i<=n;++i)prefix[i]=prefix[i-1]+(i>=8?c[i-8]:0);
        suffix[n]=0;
        for(int i=n-1;i>=0;--i)suffix[i]=suffix[i+1]+(i+8<=n?c[i]:0);
    }
    static void build_pair(const string& a,const string& b,Markers8M2T& A,Markers8M2T& B){
        const int n=int(a.size()),m=int(b.size());
        uint16_t ha[Max+1],hb[Max+1];
        unsigned h=0;
        for(int i=0;i<n;++i){
            h=((h<<2)|((unsigned(a[i])>>1)&3))&65535u;
            ha[i]=uint16_t(h);
        }
        h=0;
        for(int j=0;j<m;++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&65535u;
            hb[j]=uint16_t(h);
        }
        const auto& ar6=around6_tbl();
        uint64_t b0[1024],b1[1024];
        auto fill=[&](Markers8M2T& M,const uint16_t* hs,int len,const uint16_t* ref,int rlen){
            memset(b0,0,sizeof b0);memset(b1,0,sizeof b1);
            for(int j=7;j<rlen;++j){
                unsigned x=ref[j];
                b0[x>>6]|=1ULL<<(x&63);
                b1[(x&63)|((x>>6)&960)]|=1ULL<<((x>>6)&63);
            }
            uint8_t c[Max+1]{};
            for(int i=7;i<len;++i){
                unsigned x=hs[i];
                unsigned lo=x&63,mid=(x>>6)&63,hi=x>>12;
                uint64_t w0=b0[x>>6];
                uint64_t bit=1ULL<<lo;
                if(w0&bit)c[i-7]=0;
                else if((w0&ar6[lo])||(b1[lo|(hi<<6)]&ar6[mid])||
                        ((b0[(x^(1u<<12))>>6]|b0[(x^(2u<<12))>>6]|b0[(x^(3u<<12))>>6]|
                          b0[(x^(1u<<14))>>6]|b0[(x^(2u<<14))>>6]|b0[(x^(3u<<14))>>6])&bit))c[i-7]=4;
                else c[i-7]=8;
            }
            M.prefix[0]=0;
            for(int i=1;i<=len;++i)M.prefix[i]=M.prefix[i-1]+(i>=8?c[i-8]:0);
            M.suffix[len]=0;
            for(int i=len-1;i>=0;--i)M.suffix[i]=M.suffix[i+1]+(i+8<=len?c[i]:0);
        };
        fill(A,ha,n,hb,m);
        fill(B,hb,m,ha,n);
    }
};
using Markers8M2=Markers8M2T<MAX_N>;
// Overlapping k=9, mass=2 markers for dual-affine (x=4, o1=6, e1=2, o2=24, e2=1) on >1.15k strings.
// Exact zero-slack weights per 9-mer: 0 if exact in b, 32 if Hamming-1 in b, 63 otherwise (div 72).
// Substitution (9*32/72 = 4 <= 4), new insertion (8*63/72 = 7 <= 7), new deletion
// (63*(l+8)/72 = (7/8)l+7 <= l+7), and inherited deletion at first exit (63*l/72 <= 2*l) satisfy:
//   cost(leg) >= 1 * (net_opposite_gaps) + (sum c[p]) / 72   with ZERO slack!
template<int Max=MAX_N>
struct Markers9M2T{
    int prefix[Max+1],suffix[Max+1];
    void build(const string& a,const string& b){
        uint64_t seen0[4096]{},seen1[4096]{};
        const auto& ar6=around6_tbl();
        unsigned h=0;
        for(int j=0;j<int(b.size());++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&262143u;
            if(j>=8){
                uint64_t bit=1ULL<<(h&63);
                if(!(seen0[h>>6]&bit)){
                    seen0[h>>6]|=bit;
                    seen1[h>>6]|=ar6[h&63];
                    for(int sh=6;sh<18;sh+=2){
                        seen1[(h^(1u<<sh))>>6]|=bit;
                        seen1[(h^(2u<<sh))>>6]|=bit;
                        seen1[(h^(3u<<sh))>>6]|=bit;
                    }
                }
            }
        }
        int n=int(a.size());
        uint8_t c[Max+1]{};
        h=0;
        for(int i=0;i<n;++i){
            h=((h<<2)|((unsigned(a[i])>>1)&3))&262143u;
            if(i>=8){
                uint64_t bit=1ULL<<(h&63);
                if(seen0[h>>6]&bit)c[i-8]=0;
                else if(seen1[h>>6]&bit)c[i-8]=32;
                else c[i-8]=63;
            }
        }
        prefix[0]=0;
        for(int i=1;i<=n;++i)prefix[i]=prefix[i-1]+(i>=9?c[i-9]:0);
        suffix[n]=0;
        for(int i=n-1;i>=0;--i)suffix[i]=suffix[i+1]+(i+9<=n?c[i]:0);
    }
    static void build_pair(const string& a,const string& b,Markers9M2T& A,Markers9M2T& B){
        const int n=int(a.size()),m=int(b.size());
        uint64_t seenA[4096]{},seenB[4096]{};
        uint32_t ha[Max+1],hb[Max+1];
        unsigned h=0;
        for(int i=0;i<n;++i){
            h=((h<<2)|((unsigned(a[i])>>1)&3))&262143u;
            ha[i]=h;
            if(i>=8)seenA[h>>6]|=1ULL<<(h&63);
        }
        h=0;
        for(int j=0;j<m;++j){
            h=((h<<2)|((unsigned(b[j])>>1)&3))&262143u;
            hb[j]=h;
            if(j>=8)seenB[h>>6]|=1ULL<<(h&63);
        }
        const auto& ar6=around6_tbl();
        auto fill=[&](Markers9M2T& M,const uint32_t* hs,const uint64_t* so,int len){
            uint8_t c[Max+1]{};
            for(int i=8;i<len;++i){
                unsigned x=hs[i];
                uint64_t w0=so[x>>6];
                uint64_t bit=1ULL<<(x&63);
                if(w0&bit){c[i-8]=0;continue;}
                if(w0&ar6[x&63]){c[i-8]=32;continue;}
                bool h1=false;
                for(int sh=6;sh<18;sh+=2){
                    if((so[(x^(1u<<sh))>>6]|so[(x^(2u<<sh))>>6]|so[(x^(3u<<sh))>>6])&bit){h1=true;break;}
                }
                c[i-8]=h1?32:63;
            }
            M.prefix[0]=0;
            for(int i=1;i<=len;++i)M.prefix[i]=M.prefix[i-1]+(i>=9?c[i-9]:0);
            M.suffix[len]=0;
            for(int i=len-1;i>=0;--i)M.suffix[i]=M.suffix[i+1]+(i+9<=len?c[i]:0);
        };
        fill(A,ha,seenB,n);
        fill(B,hb,seenA,m);
    }
};
using Markers9M2=Markers9M2T<MAX_N>;
inline int dual_bonus(bool dual,int L){
    return (dual && L>0)?std::min(2+L,20):0;
}
template<int MMax>
inline bool admitted_with(const string& a,const string& b,bool dual,int W,int score,
                          MarkersT<MMax>& A,MarkersT<MMax>& B,bool& built){
    int n=a.size(),m=b.size(),k=n-m,e=dual?1:2;
    if(score<=short_strip::gap(W,dual)+short_strip::gap(W-std::abs(k),dual))return true;
    if(!built){A.build(a,b);B.build(b,a);built=true;}
    auto counts=[](const uint16_t *x,const uint16_t *y,int last){
        int c=100000;
        for(int i=0;i<=last;i++)c=std::min(c,x[i]+y[i]);
        return c;
    };
    int x=counts(B.prefix,A.suffix+W,std::min(m,n-W));
    int y=counts(A.prefix,B.suffix+W,std::min(n,m-W));
    int pos_lb=e*(2*W-k)+4*x+dual_bonus(dual,W)+dual_bonus(dual,W-k)-4;
    int neg_lb=e*(2*W+k)+4*y+dual_bonus(dual,W)+dual_bonus(dual,W+k)-4;
    return score<=std::min(pos_lb,neg_lb);
}
// Compact 6-mer exact exit certificate for short strings (<=260 bp):
// 1 KiB seen bitsets + 1 KiB uint8 prefix/suffix arrays (4x smaller stack than 7-mers).
inline bool admitted_short260(const string& a,const string& b,bool dual,int W,int score){
    const int n=int(a.size()),m=int(b.size()),k=n-m,e=dual?1:2;
    if(n>260||m>260)return false;
    if(score<=short_strip::gap(W,dual)+short_strip::gap(W-std::abs(k),dual))return true;
    uint64_t seenA[64]{},seenB[64]{};
    uint16_t ha[261],hb[261];
    unsigned h=0;
    for(int i=0;i<n;++i){
        h=((h<<2)|((unsigned(a[i])>>1)&3))&4095u;
        ha[i]=uint16_t(h);
        if(i>=5)seenA[h>>6]|=1ULL<<(h&63);
    }
    h=0;
    for(int j=0;j<m;++j){
        h=((h<<2)|((unsigned(b[j])>>1)&3))&4095u;
        hb[j]=uint16_t(h);
        if(j>=5)seenB[h>>6]|=1ULL<<(h&63);
    }
    auto build6=[](const uint16_t* hs,const uint64_t* so,int len,uint8_t* pre,uint8_t* suf){
        uint8_t miss[261]{};
        pre[0]=0;int end=0;
        for(int i=1;i<=len;++i){
            unsigned x=hs[i-1];
            bool ok=(i>=6)&&!((so[x>>6]>>(x&63))&1ULL);
            miss[i]=ok;
            bool take=ok&&i-end>=6;
            pre[i]=uint8_t(pre[i-1]+take);
            if(take)end=i;
        }
        end=len;suf[len]=0;
        for(int i=len-1;i>=0;--i){
            bool take=end-i>=6&&miss[i+6];
            suf[i]=uint8_t(suf[i+1]+take);
            if(take)end=i;
        }
    };
    uint8_t Ap[261],As[261],Bp[261],Bs[261];
    build6(ha,seenB,n,Ap,As);
    build6(hb,seenA,m,Bp,Bs);
    int x=100000,y=100000;
    for(int i=0;i<=std::min(m,n-W);++i)x=std::min(x,int(Bp[i])+int(As[i+W]));
    for(int i=0;i<=std::min(n,m-W);++i)y=std::min(y,int(Ap[i])+int(Bs[i+W]));
    int pos_lb=e*(2*W-k)+4*x+dual_bonus(dual,W)+dual_bonus(dual,W-k)-4;
    int neg_lb=e*(2*W+k)+4*y+dual_bonus(dual,W)+dual_bonus(dual,W+k)-4;
    return score<=std::min(pos_lb,neg_lb);
}
inline bool admitted(const string& a,const string& b,bool dual,int W,int score){
    Markers A,B;bool built=false;
    return admitted_with(a,b,dual,W,score,A,B,built);
}

template<bool D,int W,int Max=1152,int MMax=Max>
inline Result solve_certified(const string& a,const string& b,MarkersT<MMax>& A,MarkersT<MMax>& B,bool& built,int& ub_out){
    int n=int(a.size()),m=int(b.size()),k=n-m;
    if(std::abs(k)>=W-1)return {-1,{}};
    if(!built){A.build(a,b);B.build(b,a);built=true;}
    constexpr int e=D?1:2;
    const int L_pos=(W-1)-k, L_neg=W+k;
    const int pos_base=e*L_pos+dual_bonus(D,L_pos)-4;
    const int neg_base=e*L_neg+dual_bonus(D,L_neg)-4;
    const int pos_gap=short_strip::gap(L_pos,D);
    const int neg_gap=short_strip::gap(L_neg,D);
    int exit_lb=100000000;
    auto on_pos=[&](int i,int,int h_val){
        int suf=std::max(pos_gap,pos_base+4*int(A.suffix[i]));
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    auto on_neg=[&](int,int j,int h_val){
        int suf=std::max(neg_gap,neg_base+4*int(B.suffix[j]));
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    return short_strip::solve_edges<D,W,Max>(a,b,on_pos,on_neg,[&](int p){
        ub_out=p;
        if(p<=exit_lb)return true;
        return admitted_with(a,b,D,W,p,A,B,built);
    });
}

template<int W,int Max=1152,int MMax=MAX_N>
[[gnu::noinline]] inline std::pair<int,int> verify_single_score(const string& a,const string& b,
                                              const MarkersT<MMax>& A1,const MarkersT<MMax>& B1,int shift=0){
    const int n=int(a.size()),m=int(b.size()),k=n-m;
    const int d_pos=W-1+2*shift, d_neg=-W+2*shift;
    if(d_pos<=std::max(0,k) || d_neg>=std::min(0,k))return {-1,-1};
    const int L_pos=d_pos-k, L_neg=k-d_neg;
    const int pos_gap=short_strip::gap(L_pos,false), neg_gap=short_strip::gap(L_neg,false);
    const int pos_base=2*L_pos, neg_base=2*L_neg;
    int exit_lb=100000000;
    auto on_pos=[&](int i,int,int h_val){
        int m1=i<n?std::max(4*int(A1.suffix[i])-4,4*int(A1.suffix[i+1])):0;
        int suf=std::max(pos_gap,pos_base+m1);
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    auto on_neg=[&](int,int j,int h_val){
        int m1=j<m?std::max(4*int(B1.suffix[j])-4,4*int(B1.suffix[j+1])):0;
        int suf=std::max(neg_gap,neg_base+m1);
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    int sc=short_strip::score_edges<false,W,Max>(a,b,on_pos,on_neg,shift);
    return {sc,exit_lb};
}

template<int W,int MMode,int Max=1152,class P1=const MarkersPtr*,class P2=const Markers8M2*,class P9=std::nullptr_t>
[[gnu::noinline]] inline std::pair<int,int> verify_dual_score(const string& a,const string& b,
                                            P1 A1,P1 B1,P2 A2,P2 B2,int shift=0,
                                            P9 A9=nullptr,P9 B9=nullptr){
    const int n=int(a.size()),m=int(b.size()),k=n-m;
    const int d_pos=W-1+2*shift, d_neg=-W+2*shift;
    if(d_pos<=std::max(0,k) || d_neg>=std::min(0,k))return {-1,-1};
    const int L_pos=d_pos-k, L_neg=k-d_neg;
    const int pos_gap=short_strip::gap(L_pos,true), neg_gap=short_strip::gap(L_neg,true);
    const int pos_base1=L_pos+dual_bonus(true,L_pos);
    const int neg_base1=L_neg+dual_bonus(true,L_neg);
    int exit_lb=100000000;
    auto on_pos=[&](int i,int,int h_val){
        int suf;
        if constexpr(MMode==2) suf=std::max(pos_gap,L_pos+(A9->suffix[i]/72));
        else if constexpr(MMode==1) suf=std::max(pos_gap,L_pos+(A2->suffix[i]>>3));
        else{
            int m1=i<n?std::max(4*int(A1->suffix[i])-2,4*int(A1->suffix[i+1])):0;
            suf=std::max(pos_gap,pos_base1+m1);
        }
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    auto on_neg=[&](int,int j,int h_val){
        int suf;
        if constexpr(MMode==2) suf=std::max(neg_gap,L_neg+(B9->suffix[j]/72));
        else if constexpr(MMode==1) suf=std::max(neg_gap,L_neg+(B2->suffix[j]>>3));
        else{
            int m1=j<m?std::max(4*int(B1->suffix[j])-2,4*int(B1->suffix[j+1])):0;
            suf=std::max(neg_gap,neg_base1+m1);
        }
        exit_lb=std::min(exit_lb,h_val+suf);
    };
    int sc=short_strip::score_edges<true,W,Max>(a,b,on_pos,on_neg,shift);
    return {sc,exit_lb};
}

template<bool D>
inline Result try_pure_gap_cert(const string& a,const string& b,int k,const Result& r1,bool allow_wide){
    auto shift_p=[&](int w){
        int lim=std::max(0,w/2-2);
        return std::max(-lim,std::min(lim,k/4));
    };
    auto pure_lb=[&](int w,int sh){
        int dp=w-1+2*sh, dn=-w+2*sh;
        if(dp<=std::max(0,k)||dn>=std::min(0,k))return -1;
        int pos=short_strip::gap(dp,D)+short_strip::gap(dp-k,D);
        int neg=short_strip::gap(-dn,D)+short_strip::gap(k-dn,D);
        return std::min(pos,neg);
    };
    short_strip::NoopEdge noop;
    auto run_w=[&]<int W>()->Result{
        int sh=shift_p(W);
        int plb=pure_lb(W,sh);
        if(plb<0 || r1.score>plb)return {-1,{}};
        int sc=short_strip::score_edges<D,W,MAX_N>(a,b,noop,noop,sh);
        if(sc>=0 && sc==r1.score)return r1;
        if(sc>=0 && sc<r1.score){
            auto r=short_strip::solve<D,W,MAX_N>(a,b,short_strip::AlwaysTrue{},sh);
            if(r.score==sc)return r;
        }
        return {-1,{}};
    };
#if !defined(__AVX2__)
    {auto r=run_w.template operator()<48>(); if(r.score>=0)return r;}
#endif
    {auto r=run_w.template operator()<64>(); if(r.score>=0)return r;}
    if(allow_wide){
#if !defined(__AVX2__)
        {auto r=run_w.template operator()<80>(); if(r.score>=0)return r;}
        {auto r=run_w.template operator()<112>(); if(r.score>=0)return r;}
#endif
        {auto r=run_w.template operator()<96>(); if(r.score>=0)return r;}
        {auto r=run_w.template operator()<128>(); if(r.score>=0)return r;}
    }
    return {-1,{}};
}

// Fast (~1 us) 16-probe 9-mer scan to measure balanced-SV diagonal excursion when r1 (W<=64) is derailed.
// Purely selects band width; every returned alignment is still independently certified.
inline int sv_probe_dev(const std::string& a,const std::string& b){
    const int n=int(a.size()), m=int(b.size());
    if(n<40||m<40)return 0;
    const char *ad=a.data(), *bd=b.data();
    uint32_t keys[16];
    int pos_a[16];
    uint64_t bloom[4]{};
    for(int p=0;p<16;++p){
        int ia=((p+1)*(n-9))/17;
        pos_a[p]=ia;
        uint32_t h=0;
        for(int u=0;u<9;++u)h=(h<<2)|((unsigned(ad[ia+u])>>1)&3);
        keys[p]=h;
        unsigned bh=(h^(h>>9))&255u;
        bloom[bh>>6]|=1ULL<<(bh&63);
    }
    int best_j[16], cnt[16]{};
    for(int p=0;p<16;++p)best_j[p]=-1;
    uint32_t h=0;
    for(int j=0;j<m;++j){
        h=((h<<2)|((unsigned(bd[j])>>1)&3))&262143u;
        if(j<8)continue;
        unsigned bh=(h^(h>>9))&255u;
        if(__builtin_expect((bloom[bh>>6]>>(bh&63))&1ULL,0)){
            int jb=j-8;
            for(int p=0;p<16;++p){
                if(keys[p]==h){
                    if(cnt[p]==0)best_j[p]=jb;
                    else if(std::abs(jb-pos_a[p])<std::abs(best_j[p]-pos_a[p]))best_j[p]=jb;
                    ++cnt[p];
                }
            }
        }
    }
    int max_dev=0, shifted=0;
    for(int p=0;p<16;++p){
        if(cnt[p]>=1 && cnt[p]<=2){
            int j_exp=int((int64_t(pos_a[p])*m)/std::max(1,n));
            int d=std::abs(best_j[p]-j_exp);
            if(d>=40 && d<=400){++shifted; if(d>max_dev)max_dev=d;}
        }
    }
    return shifted>=2?max_dev:0;
}

[[gnu::noinline]] inline Result stage2_single(const std::string& a,const std::string& b,const Result& r1_in,int r1_w=0,int r1_sh=0){
    const int n=int(a.size()),m=int(b.size()),k=n-m,size=std::max(n,m);
    const bool is_long=(size>1152);
    Markers A1,B1;bool built1=false;int ub=-1;
    if(r1_in.score<0){
        auto r64=solve_certified<false,64,MAX_N,MAX_N>(a,b,A1,B1,built1,ub);
        if(r64.score>=0)return r64;
        return solve_certified<false,128,MAX_N,MAX_N>(a,b,A1,B1,built1,ub);
    }
    Markers::build_pair(a,b,A1,B1);built1=true;
    auto counts_s=[](const uint16_t *x,const uint16_t *y,int last){
        int c=100000, i=0;
#if defined(__aarch64__) || defined(_M_ARM64)
        uint16x8_t vmin=vdupq_n_u16(65535);
        for(;i+8<=last+1;i+=8)vmin=vminq_u16(vmin,vaddq_u16(vld1q_u16(x+i),vld1q_u16(y+i)));
        c=int(vminvq_u16(vmin));
#endif
        for(;i<=last;i++)c=std::min(c,int(x[i])+int(y[i]));
        return c;
    };
    if(r1_w>0){
        int dp=r1_w-1+2*r1_sh, dn=-r1_w+2*r1_sh;
        if(dp>std::max(0,k) && dn<std::min(0,k)){
            int lp=dp-k, ln=k-dn, dn_abs=-dn;
            int x=counts_s(B1.prefix,A1.suffix+dp,std::min(m,n-dp));
            int y=counts_s(A1.prefix,B1.suffix+dn_abs,std::min(n,m-dn_abs));
            int plb=2*(dp+lp)+4*x-4, nlb=2*(dn_abs+ln)+4*y-4;
            if(r1_in.score<=std::min(plb,nlb))return r1_in;
        }
    }
    auto shift_s=[&](int w){
        int lim=std::max(0,w/2-2);
        return std::max(-lim,std::min(lim,k/4));
    };
    int W=256;
#if defined(__AVX2__)
    constexpr int sws_l[]={64,96,128,160,192,224,256};
#else
    constexpr int sws_l[]={64,80,96,112,128,144,160,176,192,208,224,240,256};
#endif
    auto lb_at_s=[&](int w)->int{
        int sh=shift_s(w);
        int dp=w-1+2*sh, dn=-w+2*sh;
        if(dp<=std::max(0,k)||dn>=std::min(0,k))return -100000000;
        int lp=dp-k, ln=k-dn, dn_abs=-dn;
        int x=counts_s(B1.prefix,A1.suffix+dp,std::min(m,n-dp));
        int y=counts_s(A1.prefix,B1.suffix+dn_abs,std::min(n,m-dn_abs));
        int plb=2*(dp+lp)+4*x-4, nlb=2*(dn_abs+ln)+4*y-4;
        return std::min(plb,nlb);
    };
    auto solve_sw=[&](int w)->Result{
        int sh=shift_s(w);
        short_strip::AlwaysTrue ok;
        switch(w){
            case 64: return short_strip::solve<false,64,MAX_N>(a,b,ok,sh);
#if !defined(__AVX2__)
            case 80: return short_strip::solve<false,80,MAX_N>(a,b,ok,sh);
            case 112:return short_strip::solve<false,112,MAX_N>(a,b,ok,sh);
            case 144:return short_strip::solve<false,144,MAX_N>(a,b,ok,sh);
            case 176:return short_strip::solve<false,176,MAX_N>(a,b,ok,sh);
            case 208:return short_strip::solve<false,208,MAX_N>(a,b,ok,sh);
            case 240:return short_strip::solve<false,240,MAX_N>(a,b,ok,sh);
#endif
            case 96: return short_strip::solve<false,96,MAX_N>(a,b,ok,sh);
            case 128:return short_strip::solve<false,128,MAX_N>(a,b,ok,sh);
            case 160:return short_strip::solve<false,160,MAX_N>(a,b,ok,sh);
            case 192:return short_strip::solve<false,192,MAX_N>(a,b,ok,sh);
            case 224:return short_strip::solve<false,224,MAX_N>(a,b,ok,sh);
            default: return short_strip::solve<false,256,MAX_N>(a,b,ok,sh);
        }
    };
    Result r1_cur=r1_in;
    // Balanced-SV rescue: when narrow r1 (W<=64) is derailed by an internal indel
    // (low 7-mer mismatch count A1.suffix[0] vs huge r1 score), measure exact excursion
    // and solve once at the tightest matching width instead of verifying+re-solving at W=256.
    if(r1_w>0 && r1_w<=64 && r1_cur.score>12*int(A1.suffix[0])+120){
        int dev=sv_probe_dev(a,b);
        if(dev>230)return {-1,{}};
        if(dev>=40){
            int w_sv=256;
            for(int w:sws_l){if(w>=dev+24 && w>std::abs(k)+16){w_sv=w;break;}}
            auto rsv=solve_sw(w_sv);
            if(rsv.score>=0 && rsv.score<r1_cur.score){
                if(rsv.score<=lb_at_s(w_sv))return rsv;
                r1_cur=std::move(rsv);
            }
        }
    }
    if(is_long && size>=2000 && r1_cur.score*100>=40*(n+m))return {-1,{}};
    int best_s_lb=-100000000;
    auto pick_w=[&](const auto& ws,int sc_ref){
        best_s_lb=-100000000;
        for(int w:ws){
            int lb_est=lb_at_s(w);
            if(lb_est<=-100000000)continue;
            if(lb_est>best_s_lb)best_s_lb=lb_est;
            if(sc_ref-20<=lb_est){W=w;break;}
        }
    };
    pick_w(sws_l,r1_cur.score);
    if(W==256 && r1_cur.score-best_s_lb>60){
        return {-1,{}};
    }
    auto run_vs=[&](int w)->std::pair<int,int>{
        int sh=shift_s(w);
        switch(w){
            case 64: return verify_single_score<64,MAX_N,MAX_N>(a,b,A1,B1,sh);
#if !defined(__AVX2__)
            case 80: return verify_single_score<80,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 112:return verify_single_score<112,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 144:return verify_single_score<144,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 176:return verify_single_score<176,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 208:return verify_single_score<208,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 240:return verify_single_score<240,MAX_N,MAX_N>(a,b,A1,B1,sh);
#endif
            case 96: return verify_single_score<96,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 128:return verify_single_score<128,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 160:return verify_single_score<160,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 192:return verify_single_score<192,MAX_N,MAX_N>(a,b,A1,B1,sh);
            case 224:return verify_single_score<224,MAX_N,MAX_N>(a,b,A1,B1,sh);
            default: return verify_single_score<256,MAX_N,MAX_N>(a,b,A1,B1,sh);
        }
    };
    auto [sc,lb]=run_vs(W);
    if(sc>=0 && sc==r1_cur.score && sc<=lb)return r1_cur;
    if(sc>=0 && sc<r1_cur.score && sc<=lb){
        auto r=solve_sw(W);
        if(r.score==sc)return r;
    }
    const int W_CAP=256;
    if(W<W_CAP){
        auto [sc2,lb2]=run_vs(W_CAP);
        if(sc2>=0 && sc2==r1_cur.score && sc2<=lb2)return r1_cur;
        if(sc2>=0 && sc2<=lb2){
            auto r=solve_sw(W_CAP);
            if(r.score==sc2)return r;
        }
    }
    return solve_certified<false,256,MAX_N,MAX_N>(a,b,A1,B1,built1,ub);
}

[[gnu::noinline, gnu::cold]] inline Result finish_dual_solve(const std::string& a,const std::string& b,int k,const Result& r1,int sc,int lb,int w){
    if(sc>=0 && sc==r1.score && sc<=lb)return r1;
    if(sc>=0 && sc<r1.score && sc<=lb){
        int lim=std::max(0,w/2-2);
        int sh=std::max(-lim,std::min(lim,k/4));
        short_strip::AlwaysTrue ok;
        Result r{-1,{}};
        switch(w){
            case 64: r=short_strip::solve<true,64,MAX_N>(a,b,ok,sh);break;
#if !defined(__AVX2__)
            case 80: r=short_strip::solve<true,80,MAX_N>(a,b,ok,sh);break;
            case 112:r=short_strip::solve<true,112,MAX_N>(a,b,ok,sh);break;
            case 144:r=short_strip::solve<true,144,MAX_N>(a,b,ok,sh);break;
            case 176:r=short_strip::solve<true,176,MAX_N>(a,b,ok,sh);break;
            case 208:r=short_strip::solve<true,208,MAX_N>(a,b,ok,sh);break;
            case 240:r=short_strip::solve<true,240,MAX_N>(a,b,ok,sh);break;
#endif
            case 96: r=short_strip::solve<true,96,MAX_N>(a,b,ok,sh);break;
            case 128:r=short_strip::solve<true,128,MAX_N>(a,b,ok,sh);break;
            case 160:r=short_strip::solve<true,160,MAX_N>(a,b,ok,sh);break;
            case 192:r=short_strip::solve<true,192,MAX_N>(a,b,ok,sh);break;
            case 224:r=short_strip::solve<true,224,MAX_N>(a,b,ok,sh);break;
            default: r=short_strip::solve<true,256,MAX_N>(a,b,ok,sh);break;
        }
        if(r.score==sc)return r;
    }
    return {-1,{}};
}

[[gnu::noinline]] inline Result stage2_dual_m9(const std::string& a,const std::string& b,const Result& r1){
    const int n=int(a.size()),m=int(b.size()),k=n-m;
    auto shift_for=[&](int w){int lim=std::max(0,w/2-2);return std::max(-lim,std::min(lim,k/4));};
    Markers9M2 A9,B9;
    Markers9M2::build_pair(a,b,A9,B9);
    int W=256,best_m_lb=-100000000;
#if defined(__AVX2__)
    constexpr int m2_ws[]={128,160,192,224,256};
#else
    constexpr int m2_ws[]={128,144,160,176,192,208,224,240,256};
#endif
    for(int w:m2_ws){
        int sh=shift_for(w);
        int dp=w-1+2*sh, dn=-w+2*sh;
        if(dp<=std::max(0,k) || dn>=std::min(0,k))continue;
        int lp=dp-k, ln=k-dn, dn_abs=-dn;
        int plb=100000000,nlb=100000000;
        for(int j=0;j<=std::min(m,n-dp);++j)plb=std::min(plb,(dp+lp)+(B9.prefix[j]/72)+(A9.suffix[j+dp]/72));
        for(int i=0;i<=std::min(n,m-dn_abs);++i)nlb=std::min(nlb,(dn_abs+ln)+(A9.prefix[i]/72)+(B9.suffix[i+dn_abs]/72));
        int est=std::min(plb,nlb);
        if(est>best_m_lb)best_m_lb=est;
        if(r1.score-30<=est){W=w;break;}
    }
    if(W==256 && r1.score-best_m_lb>40)return {-1,{}};
    auto run_v9=[&](int w)->std::pair<int,int>{
        int sh=shift_for(w);
        switch(w){
            case 128:return verify_dual_score<128,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
#if !defined(__AVX2__)
            case 144:return verify_dual_score<144,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            case 176:return verify_dual_score<176,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            case 208:return verify_dual_score<208,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            case 240:return verify_dual_score<240,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
#endif
            case 160:return verify_dual_score<160,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            case 192:return verify_dual_score<192,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            case 224:return verify_dual_score<224,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
            default: return verify_dual_score<256,2,MAX_N>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh,&A9,&B9);
        }
    };
    auto [sc,lb]=run_v9(W);
    auto res=finish_dual_solve(a,b,k,r1,sc,lb,W); if(res.score>=0)return res;
    if(W<256){auto [sc2,lb2]=run_v9(256); auto res2=finish_dual_solve(a,b,k,r1,sc2,lb2,256); if(res2.score>=0)return res2;}
    return {-1,{}};
}

[[gnu::noinline]] inline Result stage2_dual_m8(const std::string& a,const std::string& b,const Result& r1){
    const int n=int(a.size()),m=int(b.size()),k=n-m;
    auto shift_for=[&](int w){int lim=std::max(0,w/2-2);return std::max(-lim,std::min(lim,k/4));};
    Markers8M2T<1152> A2,B2;
    Markers8M2T<1152>::build_pair(a,b,A2,B2);
    int W=256;
#if defined(__AVX2__)
    constexpr int m2_ws[]={128,160,192,224,256};
    constexpr int m2_n=5;
#else
    constexpr int m2_ws[]={128,144,160,176,192,208,224,240,256};
    constexpr int m2_n=9;
#endif
    auto min_s3=[](const int* x,const int* y,int last){
        int r=100000000,i=0;
#if defined(__aarch64__) || defined(_M_ARM64)
        int32x4_t vm=vdupq_n_s32(100000000);
        for(;i+4<=last+1;i+=4)vm=vminq_s32(vm,vaddq_s32(vshrq_n_s32(vld1q_s32(x+i),3),vshrq_n_s32(vld1q_s32(y+i),3)));
        r=int(vminvq_s32(vm));
#endif
        for(;i<=last;++i)r=std::min(r,(x[i]>>3)+(y[i]>>3));
        return r;
    };
    auto m2_lb=[&](int w)->int{
        int sh=shift_for(w);
        int dp=w-1+2*sh, dn=-w+2*sh;
        if(dp<=std::max(0,k) || dn>=std::min(0,k))return -100000000;
        int lp=dp-k, ln=k-dn, dn_abs=-dn;
        int plb=(dp+lp)+min_s3(B2.prefix,A2.suffix+dp,std::min(m,n-dp));
        int nlb=(dn_abs+ln)+min_s3(A2.prefix,B2.suffix+dn_abs,std::min(n,m-dn_abs));
        return std::min(plb,nlb);
    };
    int lo2=0,hi2=m2_n;
    while(lo2<hi2){
        int mid=(lo2+hi2)/2;
        int lb=m2_lb(m2_ws[mid]);
        if(lb>-100000000 && r1.score-45<=lb)hi2=mid;else lo2=mid+1;
    }
    if(lo2<m2_n)W=m2_ws[lo2];
    else if(r1.score-m2_lb(256)>45)return {-1,{}};
    auto run_v8=[&](int w)->std::pair<int,int>{
        int sh=shift_for(w);
        switch(w){
            case 128:return verify_dual_score<128,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
#if !defined(__AVX2__)
            case 144:return verify_dual_score<144,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            case 176:return verify_dual_score<176,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            case 208:return verify_dual_score<208,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            case 240:return verify_dual_score<240,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
#endif
            case 160:return verify_dual_score<160,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            case 192:return verify_dual_score<192,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            case 224:return verify_dual_score<224,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
            default: return verify_dual_score<256,1,1152>(a,b,(const MarkersPtr*)nullptr,(const MarkersPtr*)nullptr,&A2,&B2,sh);
        }
    };
    auto [sc,lb]=run_v8(W);
    auto res=finish_dual_solve(a,b,k,r1,sc,lb,W); if(res.score>=0)return res;
    if(W<256){auto [sc2,lb2]=run_v8(256); auto res2=finish_dual_solve(a,b,k,r1,sc2,lb2,256); if(res2.score>=0)return res2;}
    return {-1,{}};
}

[[gnu::noinline]] inline Result stage2_dual_run(const std::string& a,const std::string& b,const Result& r1_in,
    const uint16_t* A1_pre,const uint16_t* A1_suf,const uint16_t* B1_pre,const uint16_t* B1_suf,int r1_w,int r1_sh){
    const int n=int(a.size()),m=int(b.size()),k=n-m,size=std::max(n,m);
    const bool is_long=(size>1152);
    auto shift_for=[&](int w){int lim=std::max(0,w/2-2);return std::max(-lim,std::min(lim,k/4));};
    auto counts=[](const uint16_t *x,const uint16_t *y,int last){
        int c=100000, i=0;
#if defined(__aarch64__) || defined(_M_ARM64)
        uint16x8_t vmin=vdupq_n_u16(65535);
        for(;i+8<=last+1;i+=8)vmin=vminq_u16(vmin,vaddq_u16(vld1q_u16(x+i),vld1q_u16(y+i)));
        c=int(vminvq_u16(vmin));
#endif
        for(;i<=last;i++)c=std::min(c,int(x[i])+int(y[i]));
        return c;
    };
    auto m1_lb=[&](int w)->int{
        int sh=shift_for(w);
        int dp=w-1+2*sh, dn=-w+2*sh;
        if(dp<=std::max(0,k) || dn>=std::min(0,k))return -100000000;
        int lp=dp-k, ln=k-dn, dn_abs=-dn;
        int x=counts(B1_pre,A1_suf+dp,std::min(m,n-dp));
        int y=counts(A1_pre,B1_suf+dn_abs,std::min(n,m-dn_abs));
        int plb=(dp+lp)+4*x+dual_bonus(true,dp)+dual_bonus(true,lp)-4;
        int nlb=(dn_abs+ln)+4*y+dual_bonus(true,dn_abs)+dual_bonus(true,ln)-4;
        return std::min(plb,nlb);
    };
    if(r1_w>0){
        int dp=r1_w-1+2*r1_sh, dn=-r1_w+2*r1_sh;
        if(dp>std::max(0,k) && dn<std::min(0,k)){
            int lp=dp-k, ln=k-dn, dn_abs=-dn;
            int x=counts(B1_pre,A1_suf+dp,std::min(m,n-dp));
            int y=counts(A1_pre,B1_suf+dn_abs,std::min(n,m-dn_abs));
            int plb=(dp+lp)+4*x+dual_bonus(true,dp)+dual_bonus(true,lp)-4;
            int nlb=(dn_abs+ln)+4*y+dual_bonus(true,dn_abs)+dual_bonus(true,ln)-4;
            if(r1_in.score<=std::min(plb,nlb))return r1_in;
        }
    }
#if defined(__AVX2__)
    constexpr int m1_ws[]={64,96,128,160,192,224,256};
    constexpr int m1_n=7;
#else
    constexpr int m1_ws[]={64,80,96,112,128,144,160,176,192,208,224,240,256};
    constexpr int m1_n=13;
#endif
    Result r1=r1_in;
    // Balanced-SV rescue for dual-affine when narrow r1 (W<=64) is derailed.
    if(r1_w>0 && r1_w<=64 && r1.score>12*int(A1_suf[0])+120){
        int dev=sv_probe_dev(a,b);
        if(dev>230)return {-1,{}};
        if(dev>=40){
            int w_sv=256;
            for(int w:m1_ws){if(w>=dev+24 && w>std::abs(k)+16){w_sv=w;break;}}
            int sh=shift_for(w_sv);
            short_strip::AlwaysTrue ok_sv;
            Result rsv{-1,{}};
            switch(w_sv){
                case 64: rsv=short_strip::solve<true,64,MAX_N>(a,b,ok_sv,sh);break;
#if !defined(__AVX2__)
                case 80: rsv=short_strip::solve<true,80,MAX_N>(a,b,ok_sv,sh);break;
                case 112:rsv=short_strip::solve<true,112,MAX_N>(a,b,ok_sv,sh);break;
                case 144:rsv=short_strip::solve<true,144,MAX_N>(a,b,ok_sv,sh);break;
                case 176:rsv=short_strip::solve<true,176,MAX_N>(a,b,ok_sv,sh);break;
                case 208:rsv=short_strip::solve<true,208,MAX_N>(a,b,ok_sv,sh);break;
                case 240:rsv=short_strip::solve<true,240,MAX_N>(a,b,ok_sv,sh);break;
#endif
                case 96: rsv=short_strip::solve<true,96,MAX_N>(a,b,ok_sv,sh);break;
                case 128:rsv=short_strip::solve<true,128,MAX_N>(a,b,ok_sv,sh);break;
                case 160:rsv=short_strip::solve<true,160,MAX_N>(a,b,ok_sv,sh);break;
                case 192:rsv=short_strip::solve<true,192,MAX_N>(a,b,ok_sv,sh);break;
                case 224:rsv=short_strip::solve<true,224,MAX_N>(a,b,ok_sv,sh);break;
                default: rsv=short_strip::solve<true,256,MAX_N>(a,b,ok_sv,sh);break;
            }
            if(rsv.score>=0 && rsv.score<r1.score){
                if(rsv.score<=m1_lb(w_sv))return rsv;
                r1=std::move(rsv);
            }
        }
    }
    if(is_long && r1.score*100>=35*(n+m))return {-1,{}};
    if(!is_long && size>=400 && r1.score*100>=44*(n+m))return {-1,{}};
    if(size>=551 && r1.score*100>=38*(n+m))return is_long?stage2_dual_m9(a,b,r1):stage2_dual_m8(a,b,r1);
#if defined(__AVX2__)
    const int m1_margin=std::max(5,(r1.score-500)/8);
#else
    const int m1_margin=(r1.score<=500)?14:std::max(5,(r1.score-500)/8);
#endif
    auto m1_ok=[&](int w)->bool{
        int lb=m1_lb(w);
        return lb>-100000000 && r1.score-m1_margin<=lb;
    };
    int lo_i=0,hi_i=m1_n,W=256;
    while(lo_i<hi_i){
        int mid=(lo_i+hi_i)/2;
        if(m1_ok(m1_ws[mid]))hi_i=mid;else lo_i=mid+1;
    }
    if(lo_i<m1_n)W=m1_ws[lo_i];
    if(W>=240)return is_long?stage2_dual_m9(a,b,r1):stage2_dual_m8(a,b,r1);
    int w_static_lb=m1_lb(W);
    MarkersPtr Ap{A1_suf}, Bp{B1_suf};
    auto run_v1=[&](int w,bool static_ok=false)->std::pair<int,int>{
        int sh=shift_for(w);
        if(static_ok){
            short_strip::NoopEdge noop;
            int sc=-1;
            switch(w){
                case 64: sc=short_strip::score_edges<true,64,MAX_N>(a,b,noop,noop,sh); break;
#if !defined(__AVX2__)
                case 80: sc=short_strip::score_edges<true,80,MAX_N>(a,b,noop,noop,sh); break;
                case 112:sc=short_strip::score_edges<true,112,MAX_N>(a,b,noop,noop,sh); break;
                case 144:sc=short_strip::score_edges<true,144,MAX_N>(a,b,noop,noop,sh); break;
                case 176:sc=short_strip::score_edges<true,176,MAX_N>(a,b,noop,noop,sh); break;
                case 208:sc=short_strip::score_edges<true,208,MAX_N>(a,b,noop,noop,sh); break;
                case 240:sc=short_strip::score_edges<true,240,MAX_N>(a,b,noop,noop,sh); break;
#endif
                case 96: sc=short_strip::score_edges<true,96,MAX_N>(a,b,noop,noop,sh); break;
                case 128:sc=short_strip::score_edges<true,128,MAX_N>(a,b,noop,noop,sh); break;
                case 160:sc=short_strip::score_edges<true,160,MAX_N>(a,b,noop,noop,sh); break;
                case 192:sc=short_strip::score_edges<true,192,MAX_N>(a,b,noop,noop,sh); break;
                case 224:sc=short_strip::score_edges<true,224,MAX_N>(a,b,noop,noop,sh); break;
                default: sc=short_strip::score_edges<true,256,MAX_N>(a,b,noop,noop,sh); break;
            }
            return {sc,w_static_lb};
        }
        switch(w){
            case 64: return verify_dual_score<64,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
#if !defined(__AVX2__)
            case 80: return verify_dual_score<80,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 112:return verify_dual_score<112,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 144:return verify_dual_score<144,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 176:return verify_dual_score<176,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 208:return verify_dual_score<208,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 240:return verify_dual_score<240,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
#endif
            case 96: return verify_dual_score<96,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 128:return verify_dual_score<128,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 160:return verify_dual_score<160,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 192:return verify_dual_score<192,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            case 224:return verify_dual_score<224,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
            default: return verify_dual_score<256,0,MAX_N>(a,b,&Ap,&Bp,(const Markers8M2*)nullptr,(const Markers8M2*)nullptr,sh);
        }
    };
    auto [sc,lb]=run_v1(W,r1.score<=w_static_lb);
    auto res=finish_dual_solve(a,b,k,r1,sc,lb,W); if(res.score>=0)return res;
    if(W<256){auto [sc2,lb2]=run_v1(256); auto res2=finish_dual_solve(a,b,k,r1,sc2,lb2,256); if(res2.score>=0)return res2;}
    return {-1,{}};
}
[[gnu::noinline]] inline Result stage2_dual(const std::string& a,const std::string& b,const Result& r1,int r1_w=0,int r1_sh=0){
    const int n=int(a.size()),m=int(b.size()),size=std::max(n,m);
    const bool is_long=(size>1152);
    if(r1.score<0){
        Markers A1,B1;bool built1=false;int ub=-1;
        return solve_certified<true,256,MAX_N,MAX_N>(a,b,A1,B1,built1,ub);
    }
    if(!is_long){
        MarkersT<1152> A1,B1;
        MarkersT<1152>::build_pair(a,b,A1,B1);
        return stage2_dual_run(a,b,r1,A1.prefix,A1.suffix,B1.prefix,B1.suffix,r1_w,r1_sh);
    }
    Markers A1,B1;
    Markers::build_pair(a,b,A1,B1);
    return stage2_dual_run(a,b,r1,A1.prefix,A1.suffix,B1.prefix,B1.suffix,r1_w,r1_sh);
}
#endif

[[gnu::noinline, gnu::hot]] inline Result align(const std::string& a,const std::string& b,Costs c){
#if defined(__AVX2__) || defined(__aarch64__) || defined(_M_ARM64)
    if(c.x!=4||c.o!=6||c.e!=2||(c.dual()&&(c.o2!=24||c.e2!=1)))return {-1,{}};
    const int n=int(a.size()),m=int(b.size()),k=n-m,size=std::max(n,m);
    if(size>MAX_N)return {-1,{}};
    short_strip::AlwaysTrue ok;
    if(!c.dual()){
        Result r1{-1,{}};
        int r1_w=0,r1_sh=0;
        if(size<=160){
#if !defined(__AVX2__)
            if(std::abs(k)<=20){
                r1=short_strip::solve<false,48,MAX_N>(a,b,ok,0); r1_w=48;
                if(r1.score>=0 && r1.score<=short_strip::gap(47,false)+short_strip::gap(47-std::abs(k),false))return r1;
            }else if(std::abs(k)<=36){
                int sh=std::max(-16,std::min(16,k/4));
                r1=short_strip::solve<false,48,MAX_N>(a,b,ok,sh); r1_w=48; r1_sh=sh;
                int dp=47+2*sh,dn=-48+2*sh;
                if(r1.score>=0 && dp>std::max(0,k) && dn<std::min(0,k) &&
                   r1.score<=std::min(short_strip::gap(dp,false)+short_strip::gap(dp-k,false),
                                      short_strip::gap(-dn,false)+short_strip::gap(k-dn,false)))return r1;
            }
#else
            if(std::abs(k)<=20){
                r1=short_strip::solve<false,32,MAX_N>(a,b,ok,0); r1_w=32;
                if(r1.score>=0 && r1.score<=short_strip::gap(31,false)+short_strip::gap(31-std::abs(k),false))return r1;
            }
            if(r1.score<0 && std::abs(k)<=32){
                r1=short_strip::solve<false,64,MAX_N>(a,b,ok,0); r1_w=64;
                if(r1.score>=0 && r1.score<=short_strip::gap(63,false)+short_strip::gap(63-std::abs(k),false))return r1;
            }
#endif
        }else if(std::abs(k)<=20){
            r1=short_strip::solve<false,32,MAX_N>(a,b,ok,0); r1_w=32;
            if(r1.score>=0 && r1.score<=short_strip::gap(32,false)+short_strip::gap(32-std::abs(k),false))return r1;
        }else if(std::abs(k)<=32){
            int sh=std::max(-14,std::min(14,(k+(k>0?1:-1))/2));
            r1=short_strip::solve<false,32,MAX_N>(a,b,ok,sh); r1_w=32; r1_sh=sh;
        }else if(std::abs(k)<=60){
            int sh=std::max(-20,std::min(20,k/4));
#if !defined(__AVX2__)
            r1=short_strip::solve<false,48,MAX_N>(a,b,ok,sh); r1_w=48; r1_sh=sh;
#else
            r1=short_strip::solve<false,64,MAX_N>(a,b,ok,sh); r1_w=64; r1_sh=sh;
#endif
        }else if(std::abs(k)<=160){
            int sh=std::max(-62,std::min(62,k/4));
            r1=short_strip::solve<false,128,MAX_N>(a,b,ok,sh); r1_w=128; r1_sh=sh;
        }else if(std::abs(k)<=248){
            int sh=std::max(-110,std::min(110,k/4));
            r1=short_strip::solve<false,224,MAX_N>(a,b,ok,sh); r1_w=224; r1_sh=sh;
        }
        if(r1.score>=0){
            auto rp=try_pure_gap_cert<false>(a,b,k,r1,size<=260);
            if(rp.score>=0)return rp;
        }
        return stage2_single(a,b,r1,r1_w,r1_sh);
    }
    Result r1{-1,{}};
    int r1_w=0,r1_sh=0;
    if(size<=160){
#if !defined(__AVX2__)
        if(std::abs(k)<=20){
            r1=short_strip::solve<true,48,MAX_N>(a,b,ok,0); r1_w=48;
            if(r1.score>=0 && r1.score<=short_strip::gap(47,true)+short_strip::gap(47-std::abs(k),true))return r1;
        }else if(std::abs(k)<=36){
            int sh=std::max(-16,std::min(16,k/4));
            r1=short_strip::solve<true,48,MAX_N>(a,b,ok,sh); r1_w=48; r1_sh=sh;
            int dp=47+2*sh,dn=-48+2*sh;
            if(r1.score>=0 && dp>std::max(0,k) && dn<std::min(0,k) &&
               r1.score<=std::min(short_strip::gap(dp,true)+short_strip::gap(dp-k,true),
                                  short_strip::gap(-dn,true)+short_strip::gap(k-dn,true)))return r1;
        }
#else
        if(std::abs(k)<=20){
            r1=short_strip::solve<true,32,MAX_N>(a,b,ok,0); r1_w=32;
            if(r1.score>=0){
                if(r1.score<=short_strip::gap(31,true)+short_strip::gap(31-std::abs(k),true))return r1;
                if(admitted_short260(a,b,true,32,r1.score))return r1;
                MarkersT<260> A0,B0; bool b0=false;
                if(admitted_with(a,b,true,32,r1.score,A0,B0,b0))return r1;
            }
        }
        if(r1.score<0 && std::abs(k)<=32){
            r1=short_strip::solve<true,64,MAX_N>(a,b,ok,0); r1_w=64;
            if(r1.score>=0 && r1.score<=short_strip::gap(63,true)+short_strip::gap(63-std::abs(k),true))return r1;
        }
#endif
    }else if(std::abs(k)<=20){
        r1=short_strip::solve<true,32,MAX_N>(a,b,ok,0); r1_w=32;
        if(r1.score>=0){
            if(r1.score<=short_strip::gap(32,true)+short_strip::gap(32-std::abs(k),true))return r1;
            if(size<=260){
                if(admitted_short260(a,b,true,32,r1.score))return r1;
                MarkersT<260> A0,B0; bool b0=false;
                if(admitted_with(a,b,true,32,r1.score,A0,B0,b0))return r1;
            }
        }
    }else if(std::abs(k)<=32){
        int sh=std::max(-14,std::min(14,(k+(k>0?1:-1))/2));
        r1=short_strip::solve<true,32,MAX_N>(a,b,ok,sh); r1_w=32; r1_sh=sh;
    }else if(std::abs(k)<=96){
#if !defined(__AVX2__)
        if(std::abs(k)<=60){
            int sh=std::max(-20,std::min(20,k/4));
            r1=short_strip::solve<true,48,MAX_N>(a,b,ok,sh); r1_w=48; r1_sh=sh;
        }
#endif
        if(r1.score<0){
            int sh=std::max(-24,std::min(24,k/4));
            r1=short_strip::solve<true,64,MAX_N>(a,b,ok,sh); r1_w=64; r1_sh=sh;
            if(r1.score>=0 && sh==0 && r1.score<=short_strip::gap(64,true)+short_strip::gap(64-std::abs(k),true))return r1;
        }
    }
    if(r1.score>=0){
        auto rp=try_pure_gap_cert<true>(a,b,k,r1,size<=260);
        if(rp.score>=0)return rp;
    }
    return stage2_dual(a,b,r1,r1_w,r1_sh);
#else
    return {-1,{}};
#endif
}
}
