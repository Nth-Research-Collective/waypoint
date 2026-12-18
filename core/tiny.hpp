#pragma once
#include "common.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <type_traits>
#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#endif

// A fixed strip indexed by (t=i+j, u=floor((i-j)/2)+W/2).
// Scores are *residues*, never clipped. Compare only differences to the
// diagonal candidate. The returned price comes from the recovered path.
namespace short_strip {
using std::string;
using B=uint8_t;
#if defined(__AVX2__) || defined(__aarch64__) || defined(_M_ARM64)
#if defined(__AVX2__)
using V=__m256i;
constexpr int L=32;
inline V load(const B* x){return _mm256_loadu_si256((const V*)x);}
inline void store(B* x,V v){_mm256_storeu_si256((V*)x,v);}
inline V add(V x,V y){return _mm256_add_epi8(x,y);}
inline V sub(V x,V y){return _mm256_sub_epi8(x,y);}
inline V splat(int x){return _mm256_set1_epi8(x);}
inline V less(V x,V y){return _mm256_min_epi8(x,y);}
inline V eq(V x,V y){return _mm256_cmpeq_epi8(x,y);}
inline V mismatch(V a,V b){return _mm256_andnot_si256(eq(a,b),splat(4));}
inline V boundary(V x,V mask){return _mm256_blendv_epi8(x,splat(80),mask);}
inline V shift_right1(V cur,V nxt){
    return _mm256_alignr_epi8(_mm256_permute2x128_si256(cur,nxt,0x21),cur,1);
}
inline V shift_left1(V prv,V cur){
    return _mm256_alignr_epi8(cur,_mm256_permute2x128_si256(prv,cur,0x21),15);
}
inline int lane0(V x){return int(int8_t(_mm256_extract_epi8(x,0)));}
inline int lane_last(V x){return int(int8_t(_mm256_extract_epi8(x,31)));}
template<bool D> struct Trace {
    uint32_t flag[D?8:4];
    inline bool get(int i,int lane)const{return (flag[i]>>lane)&1;}
};
template<bool D> struct TraceAcc {
    Trace<D>* dst;
    inline void put(int i,V x){dst->flag[i]=_mm256_movemask_epi8(x);}
    inline void flush()const{}
};
#else
using V=uint8x16_t;
constexpr int L=16;
inline V load(const B* x){return vld1q_u8(x);}
inline void store(B* x,V v){vst1q_u8(x,v);}
inline V add(V x,V y){return vaddq_u8(x,y);}
inline V sub(V x,V y){return vsubq_u8(x,y);}
inline V splat(int x){return vdupq_n_u8(B(x));}
inline V less(V x,V y){
    return vreinterpretq_u8_s8(vminq_s8(vreinterpretq_s8_u8(x),vreinterpretq_s8_u8(y)));
}
inline V eq(V x,V y){return vceqq_u8(x,y);}
inline V mismatch(V a,V b){return vbicq_u8(splat(4),eq(a,b));}
inline V boundary(V x,V mask){return vbslq_u8(mask,splat(80),x);}
inline V shift_right1(V cur,V nxt){return vextq_u8(cur,nxt,1);}
inline V shift_left1(V prv,V cur){return vextq_u8(prv,cur,15);}
inline int lane0(V x){return int(int8_t(vgetq_lane_u8(x,0)));}
inline int lane_last(V x){return int(int8_t(vgetq_lane_u8(x,15)));}
template<bool D> struct Trace {
    B flag[L];
    inline bool get(int i,int lane)const{return (flag[lane]>>i)&1;}
};
template<bool D> struct TraceAcc {
    Trace<D>* dst;
    V bits;
    inline TraceAcc(Trace<D>* d):dst(d),bits(splat(0)){}
    inline void put(int i,V x){
        V bit=vandq_u8(x,splat(1<<i));
        bits=i?vorrq_u8(bits,bit):bit;
    }
    inline void flush()const{store(dst->flag,bits);}
};
#endif

inline int gap(int d,bool dual){return !d?0:dual?std::min(6+2*d,24+d):6+2*d;}
struct AlwaysTrue { inline bool operator()(int) const { return true; } };
struct NoopEdge { inline void operator()(int,int,int) const {} };
struct RawBytes {
    void* ptr=nullptr; size_t cap=0;
    ~RawBytes(){std::free(ptr);}
    void* ensure(size_t need){
        if(cap<need){std::free(ptr);ptr=std::malloc(need);cap=ptr?need:0;}
        return ptr;
    }
};
inline RawBytes& tls_body_buf(){static thread_local RawBytes b; return b;}
inline RawBytes& tls_trace_buf(){static thread_local RawBytes b; return b;}

template<bool D,int W> struct Body {
    static_assert(W%L==0);
    static constexpr int MAX_LEN=3200,SMALL_LEN=(W<=64)?260:0,vectors=W/L,pad=W+32,stride=W+2*L;
    alignas(32) B small_buf[SMALL_LEN?2*(SMALL_LEN+2*pad):1];
    alignas(32) B state[D?6:4][stride];
    B *A=nullptr,*Brev=nullptr;
    int m=0,h_hi_odd=0,h_lo_even=0,shift=0;
    B prev_hi_odd=0,prev_lo_even=0;
    B* row(int k){return state[k]+L;}
    void init_ptr(const char* a,int na,const char* b,int nb,int sh=0){
        m=nb;
        shift=sh;
        h_hi_odd=gap(std::abs(W-1+2*shift),D);
        h_lo_even=gap(std::abs(-W+2*shift),D);
        const int stride_a=na+2*pad, stride_b=nb+2*pad;
        if constexpr(SMALL_LEN>0){
            if(na<=SMALL_LEN && nb<=SMALL_LEN){
                A=small_buf;
                Brev=small_buf+stride_a;
            }else{
                B* p=(B*)tls_body_buf().ensure(size_t(stride_a+stride_b+64));
                A=p; Brev=p+stride_a;
            }
        }else{
            B* p=(B*)tls_body_buf().ensure(size_t(stride_a+stride_b+64));
            A=p; Brev=p+stride_a;
        }
        std::memset(A,0,pad);
        std::memset(A+pad+na,0,pad);
        std::memset(Brev,0,pad);
        std::memset(Brev+pad+nb,0,pad);
        std::memcpy(A+pad,a,na);
        std::reverse_copy(b,b+nb,Brev+pad);
        for(auto& s:state)s[L-1]=s[L+W]=0;
        // Ghost points at t=0,-1 have H=G(|d|). Axis gaps on the
        // outward side may continue the corresponding pure run.
        for(int x=0;x<W;x++){
            int d=2*x-W+2*shift, g=gap(std::abs(d),D);
            row(0)[x]=B(g);
            row(1)[x]=B(gap(std::abs(d+1),D));
            row(2)[x]=B(d>0?std::min(g+8,8+2*d):g+8);
            row(3)[x]=B(d<0?std::min(g+8,8-2*d):g+8);
            if constexpr(D){
                row(4)[x]=B(d>0?std::min(g+25,25+d):g+25);
                row(5)[x]=B(d<0?std::min(g+25,25-d):g+25);
            }
        }
        prev_hi_odd=row(1)[W-1];
        prev_lo_even=row(0)[0];
    }
    void init(const string& a,const string& b,int sh=0){
        init_ptr(a.data(),int(a.size()),b.data(),int(b.size()),sh);
    }
    template<bool Odd,bool TrackEdges=false> [[gnu::always_inline]] inline void step(int h,Trace<D>* tr){
        auto pa=A+pad-W/2+shift+h,pb=Brev+pad-W/2+shift+m-h-int(!Odd);
        // At odd t the insertion parent is shifted by +1, at even
        // t the deletion parent is shifted by -1. Process the intact
        // neighboring vector before overwriting it.
        alignas(32) static constexpr auto edge=[](){
            struct Mask {B x[L];}; Mask s{};
            s.x[Odd?L-1:0]=255; return s;
        }();
        B old_edge=0;
        if constexpr(TrackEdges) old_edge=Odd?row(1)[W-1]:row(0)[0];
        const V v0=splat(0),v8=splat(8),v2=splat(2),v25=splat(25),v1=splat(1);
        V shift1_cur=Odd?load(row(3)):load(row(2)+(vectors-1)*L);
        V shift2_cur{};
        if constexpr(D) shift2_cur=Odd?load(row(5)):load(row(4)+(vectors-1)*L);
        auto do_vec=[&]<bool IsEdge>(int v){
            const int x=v*L;
            V diag=add(load(row(int(Odd))+x),mismatch(load(pa+x),load(pb+x)));
            V d,i,f{},g{};
            if constexpr(Odd){
                V i_nxt=IsEdge?v0:load(row(3)+x+L);
                d=sub(load(row(2)+x),diag);
                i=sub(shift_right1(shift1_cur,i_nxt),diag);
                shift1_cur=i_nxt;
                if constexpr(IsEdge)i=boundary(i,load(edge.x));
                if constexpr(D){
                    V g_nxt=IsEdge?v0:load(row(5)+x+L);
                    f=sub(load(row(4)+x),diag);
                    g=sub(shift_right1(shift2_cur,g_nxt),diag);
                    shift2_cur=g_nxt;
                    if constexpr(IsEdge)g=boundary(g,load(edge.x));
                }
            }else{
                V d_prv=IsEdge?v0:load(row(2)+x-L);
                d=sub(shift_left1(d_prv,shift1_cur),diag);
                i=sub(load(row(3)+x),diag);
                shift1_cur=d_prv;
                if constexpr(IsEdge)d=boundary(d,load(edge.x));
                if constexpr(D){
                    V f_prv=IsEdge?v0:load(row(4)+x-L);
                    f=sub(shift_left1(f_prv,shift2_cur),diag);
                    g=sub(load(row(5)+x),diag);
                    shift2_cur=f_prv;
                    if constexpr(IsEdge)f=boundary(f,load(edge.x));
                }
            }
            V z=less(v0,less(d,i));
            if constexpr(D) z=less(z,less(f,g));
            store(row(int(Odd))+x,add(diag,z));
#if !defined(__AVX2__)
            V z8=add(z,v8);
            V e0=add(d,v2), n0=less(e0,z8); store(row(2)+x,add(diag,n0));
            V e1=add(i,v2), n1=less(e1,z8); store(row(3)+x,add(diag,n1));
            if constexpr(D){
                V z25=add(z,v25);
                V e2=add(f,v1), n2=less(e2,z25); store(row(4)+x,add(diag,n2));
                V e3=add(g,v1), n3=less(e3,z25); store(row(5)+x,add(diag,n3));
                V acc=eq(z,d);
                acc=vsriq_n_u8(eq(z,i),acc,1);
                acc=vsriq_n_u8(eq(z,f),acc,1);
                acc=vsriq_n_u8(eq(z,g),acc,1);
                acc=vsriq_n_u8(eq(e0,n0),acc,1);
                acc=vsriq_n_u8(eq(e1,n1),acc,1);
                acc=vsriq_n_u8(eq(e2,n2),acc,1);
                acc=vsriq_n_u8(eq(e3,n3),acc,1);
                store((tr+v)->flag,acc);
            }else{
                V acc=eq(z,d);
                acc=vsriq_n_u8(eq(z,i),acc,1);
                acc=vsriq_n_u8(eq(e0,n0),acc,1);
                acc=vsriq_n_u8(eq(e1,n1),acc,1);
                store((tr+v)->flag,vshrq_n_u8(acc,4));
            }
#else
            TraceAcc<D> acc{tr+v};
            auto update=[&](int k,V u,V open,V ext){
                V extend=add(u,ext);
                V next=less(extend,add(z,open));
                store(row(k+2)+x,add(diag,next));
                acc.put(k,eq(z,u));
                acc.put(k+(D?4:2),eq(extend,next));
            };
            update(0,d,v8,v2);update(1,i,v8,v2);
            if constexpr(D){update(2,f,v25,v1);update(3,g,v25,v1);}
            acc.flush();
#endif
        };
        for(int j=0;j<vectors-1;++j) do_vec.template operator()<false>(Odd?j:vectors-1-j);
        do_vec.template operator()<true>(Odd?vectors-1:0);
        if constexpr(TrackEdges){
            if constexpr(Odd) h_hi_odd+=int(int8_t(row(1)[W-1]-old_edge));
            else h_lo_even+=int(int8_t(row(0)[0]-old_edge));
        }
    }
    // Score-only step with branchless boundary peeling and register-extracted edge tracking.
    template<bool Odd,bool TrackEdges=true> [[gnu::always_inline]] inline void step_score(int h){
        auto pa=A+pad-W/2+shift+h,pb=Brev+pad-W/2+shift+m-h-int(!Odd);
        alignas(32) static constexpr auto edge=[](){
            struct Mask {B x[L];}; Mask s{};
            s.x[Odd?L-1:0]=255; return s;
        }();
        const V v0=splat(0),v8=splat(8),v2=splat(2),v25=splat(25),v1=splat(1);
        V shift1_cur=Odd?load(row(3)):load(row(2)+(vectors-1)*L);
        V shift2_cur{};
        if constexpr(D) shift2_cur=Odd?load(row(5)):load(row(4)+(vectors-1)*L);
        auto do_vec=[&]<bool IsEdge>(int v){
            const int x=v*L;
            V diag=add(load(row(int(Odd))+x),mismatch(load(pa+x),load(pb+x)));
            V d,i,f{},g{};
            if constexpr(Odd){
                V i_nxt=IsEdge?v0:load(row(3)+x+L);
                d=sub(load(row(2)+x),diag);
                i=sub(shift_right1(shift1_cur,i_nxt),diag);
                shift1_cur=i_nxt;
                if constexpr(IsEdge)i=boundary(i,load(edge.x));
                if constexpr(D){
                    V g_nxt=IsEdge?v0:load(row(5)+x+L);
                    f=sub(load(row(4)+x),diag);
                    g=sub(shift_right1(shift2_cur,g_nxt),diag);
                    shift2_cur=g_nxt;
                    if constexpr(IsEdge)g=boundary(g,load(edge.x));
                }
            }else{
                V d_prv=IsEdge?v0:load(row(2)+x-L);
                d=sub(shift_left1(d_prv,shift1_cur),diag);
                i=sub(load(row(3)+x),diag);
                shift1_cur=d_prv;
                if constexpr(IsEdge)d=boundary(d,load(edge.x));
                if constexpr(D){
                    V f_prv=IsEdge?v0:load(row(4)+x-L);
                    f=sub(shift_left1(f_prv,shift2_cur),diag);
                    g=sub(load(row(5)+x),diag);
                    shift2_cur=f_prv;
                    if constexpr(IsEdge)f=boundary(f,load(edge.x));
                }
            }
            V z=less(v0,less(d,i));
            if constexpr(D) z=less(z,less(f,g));
            V nh=add(diag,z);
            store(row(int(Odd))+x,nh);
            if constexpr(TrackEdges && IsEdge){
#if defined(__AVX2__)
                B new_edge=B(_mm256_extract_epi8(nh,Odd?(L-1):0));
#else
                B new_edge=vgetq_lane_u8(nh,Odd?(L-1):0);
#endif
                if constexpr(Odd){h_hi_odd+=int(int8_t(new_edge-prev_hi_odd));prev_hi_odd=new_edge;}
                else{h_lo_even+=int(int8_t(new_edge-prev_lo_even));prev_lo_even=new_edge;}
            }
            V z8=add(z,v8);
            store(row(2)+x,add(diag,less(add(d,v2),z8)));
            store(row(3)+x,add(diag,less(add(i,v2),z8)));
            if constexpr(D){
                V z25=add(z,v25);
                store(row(4)+x,add(diag,less(add(f,v1),z25)));
                store(row(5)+x,add(diag,less(add(g,v1),z25)));
            }
        };
        for(int j=0;j<vectors-1;++j) do_vec.template operator()<false>(Odd?j:vectors-1-j);
        do_vec.template operator()<true>(Odd?vectors-1:0);
    }
    // Partial-range score step for the post-edge tail cone [v_lo, v_hi] (exact: no cell outside can reach (n,m)).
    template<bool Odd> [[gnu::always_inline]] inline void step_score_range(int h,int v_lo,int v_hi){
        auto pa=A+pad-W/2+shift+h,pb=Brev+pad-W/2+shift+m-h-int(!Odd);
        alignas(32) static constexpr auto edge=[](){
            struct Mask {B x[L];}; Mask s{};
            s.x[Odd?L-1:0]=255; return s;
        }();
        const V v0=splat(0),v8=splat(8),v2=splat(2),v25=splat(25),v1=splat(1);
        V shift1_cur=Odd?load(row(3)+v_lo*L):load(row(2)+v_hi*L);
        V shift2_cur{};
        if constexpr(D) shift2_cur=Odd?load(row(5)+v_lo*L):load(row(4)+v_hi*L);
        auto do_vec=[&](int v){
            const int x=v*L;
            const bool is_edge=Odd?(v==vectors-1):(v==0);
            V diag=add(load(row(int(Odd))+x),mismatch(load(pa+x),load(pb+x)));
            V d,i,f{},g{};
            if constexpr(Odd){
                V i_nxt=is_edge?v0:load(row(3)+x+L);
                d=sub(load(row(2)+x),diag);
                i=sub(shift_right1(shift1_cur,i_nxt),diag);
                shift1_cur=i_nxt;
                if(is_edge)i=boundary(i,load(edge.x));
                if constexpr(D){
                    V g_nxt=is_edge?v0:load(row(5)+x+L);
                    f=sub(load(row(4)+x),diag);
                    g=sub(shift_right1(shift2_cur,g_nxt),diag);
                    shift2_cur=g_nxt;
                    if(is_edge)g=boundary(g,load(edge.x));
                }
            }else{
                V d_prv=is_edge?v0:load(row(2)+x-L);
                d=sub(shift_left1(d_prv,shift1_cur),diag);
                i=sub(load(row(3)+x),diag);
                shift1_cur=d_prv;
                if(is_edge)d=boundary(d,load(edge.x));
                if constexpr(D){
                    V f_prv=is_edge?v0:load(row(4)+x-L);
                    f=sub(shift_left1(f_prv,shift2_cur),diag);
                    g=sub(load(row(5)+x),diag);
                    shift2_cur=f_prv;
                    if(is_edge)f=boundary(f,load(edge.x));
                }
            }
            V z=less(v0,less(d,i));
            if constexpr(D) z=less(z,less(f,g));
            store(row(int(Odd))+x,add(diag,z));
            V z8=add(z,v8);
            store(row(2)+x,add(diag,less(add(d,v2),z8)));
            store(row(3)+x,add(diag,less(add(i,v2),z8)));
            if constexpr(D){
                V z25=add(z,v25);
                store(row(4)+x,add(diag,less(add(f,v1),z25)));
                store(row(5)+x,add(diag,less(add(g,v1),z25)));
            }
        };
        if constexpr(Odd){for(int v=v_lo;v<=v_hi;++v)do_vec(v);}
        else{for(int v=v_hi;v>=v_lo;--v)do_vec(v);}
    }
};
template<bool D,int W,bool TrackEdges,typename OnPos,typename OnNeg,typename Cert>
[[gnu::always_inline]] inline Result solve_impl(const string& a,const string& b,OnPos&& on_pos,OnNeg&& on_neg,Cert cert,int shift=0){
    const int n0=int(a.size()),m0=int(b.size()),k=n0-m0;
    if(std::max(n0,m0)>Body<D,W>::MAX_LEN)return {-1,{}};
    const char *ap=a.data(), *bp=b.data();
    int n=n0,m=m0,trim_l=0,trim_r=0;
    if constexpr(!TrackEdges){
        if(shift==0){
            int lim=std::min(n0,m0);
            while(trim_l<lim && ap[trim_l]==bp[trim_l])++trim_l;
            while(trim_r<lim-trim_l && ap[n0-1-trim_r]==bp[m0-1-trim_r])++trim_r;
            if(trim_l+trim_r==lim){
                int d=std::abs(k), p=gap(d,D);
                if(!cert(p))return {-1,{}};
                string ops;ops.reserve(std::max(n0,m0));
                if(trim_l)ops.append(trim_l,'=');
                if(d)ops.append(d,n0>m0?'D':'I');
                if(trim_r)ops.append(trim_r,'=');
                return {p,std::move(ops)};
            }
            ap+=trim_l; bp+=trim_l; n-=trim_l+trim_r; m-=trim_l+trim_r;
        }
    }
    const int T=n+m;
    const int u0=W/2-shift, uT=W/2-shift+(k-(T&1))/2;
    if(u0<0 || u0>=W || uT<0 || uT>=W || std::abs(2*shift)>=W-2 || std::abs(k-2*shift)>=W)return {-1,{}};
    constexpr int N=W/L; Body<D,W> M;
    M.init_ptr(ap,n,bp,m,shift);
    using R=Trace<D>;
    R *tr=(R*)tls_trace_buf().ensure(size_t(T+2)*N*sizeof(R));
    if(!tr)return {-1,{}};
    constexpr int REG_MAX_N=
#if defined(__AVX2__)
        (D?1:2);
#else
        (D?2:3);
#endif
    if constexpr(!TrackEdges && N<=REG_MAX_N){
        alignas(32) static constexpr auto edge_odd=[](){struct M{B x[L];};M s{};s.x[L-1]=255;return s;}();
        alignas(32) static constexpr auto edge_even=[](){struct M{B x[L];};M s{};s.x[0]=255;return s;}();
        const V v0=splat(0),v8=splat(8),v2=splat(2),v25=splat(25),v1=splat(1);
        const V ve_odd=load(edge_odd.x),ve_even=load(edge_even.x);
        V h0[N],h1[N],d1[N],i1[N],d2[N],i2[N];
        for(int v=0;v<N;++v){
            h0[v]=load(M.row(0)+v*L);
            h1[v]=load(M.row(1)+v*L);
            d1[v]=load(M.row(2)+v*L);
            i1[v]=load(M.row(3)+v*L);
            if constexpr(D){
                d2[v]=load(M.row(4)+v*L);
                i2[v]=load(M.row(5)+v*L);
            }
        }
        const B* const pa0=M.A+Body<D,W>::pad-W/2+shift;
        const B* const pb0=M.Brev+Body<D,W>::pad-W/2+shift+m;
        for(int t=1;t<=T;t+=2){
            int h=t/2;
            const B* pa=pa0+h;
            const B* pb_odd=pb0-h;
            const B* pb_even=pb0-h-1;
            R* tro=tr+t*N;
            R* tre=tr+(t+1)*N;
            // Odd step: v = 0 .. N-1
            for(int v=0;v<N;++v){
                const int x=v*L;
                V diag=add(h1[v],mismatch(load(pa+x),load(pb_odd+x)));
                V d=sub(d1[v],diag);
                V i_src=(v+1<N)?shift_right1(i1[v],i1[v+1]):shift_right1(i1[v],v0);
                V i=sub(i_src,diag);
                if(v==N-1)i=boundary(i,ve_odd);
                V z=less(v0,less(d,i));
                V f{},g{};
                if constexpr(D){
                    f=sub(d2[v],diag);
                    V g_src=(v+1<N)?shift_right1(i2[v],i2[v+1]):shift_right1(i2[v],v0);
                    g=sub(g_src,diag);
                    if(v==N-1)g=boundary(g,ve_odd);
                    z=less(z,less(f,g));
                }
                h1[v]=add(diag,z);
                V z8=add(z,v8);
                V de=add(d,v2),ie=add(i,v2);
                V dn=less(de,z8),in_=less(ie,z8);
                d1[v]=add(diag,dn); i1[v]=add(diag,in_);
                TraceAcc<D> acc{tro+v};
                acc.put(0,eq(z,d)); acc.put(1,eq(z,i));
                acc.put(D?4:2,eq(de,dn)); acc.put(D?5:3,eq(ie,in_));
                if constexpr(D){
                    V z25=add(z,v25);
                    V fe=add(f,v1),ge=add(g,v1);
                    V fn=less(fe,z25),gn=less(ge,z25);
                    d2[v]=add(diag,fn); i2[v]=add(diag,gn);
                    acc.put(2,eq(z,f)); acc.put(3,eq(z,g));
                    acc.put(6,eq(fe,fn)); acc.put(7,eq(ge,gn));
                }
                acc.flush();
            }
            // Even step: v = N-1 .. 0
            for(int v=N-1;v>=0;--v){
                const int x=v*L;
                V diag=add(h0[v],mismatch(load(pa+x),load(pb_even+x)));
                V d_src=(v>0)?shift_left1(d1[v-1],d1[v]):shift_left1(v0,d1[v]);
                V d=sub(d_src,diag);
                if(v==0)d=boundary(d,ve_even);
                V i=sub(i1[v],diag);
                V z=less(v0,less(d,i));
                V f{},g{};
                if constexpr(D){
                    V f_src=(v>0)?shift_left1(d2[v-1],d2[v]):shift_left1(v0,d2[v]);
                    f=sub(f_src,diag);
                    if(v==0)f=boundary(f,ve_even);
                    g=sub(i2[v],diag);
                    z=less(z,less(f,g));
                }
                h0[v]=add(diag,z);
                V z8=add(z,v8);
                V de=add(d,v2),ie=add(i,v2);
                V dn=less(de,z8),in_=less(ie,z8);
                d1[v]=add(diag,dn); i1[v]=add(diag,in_);
                TraceAcc<D> acc{tre+v};
                acc.put(0,eq(z,d)); acc.put(1,eq(z,i));
                acc.put(D?4:2,eq(de,dn)); acc.put(D?5:3,eq(ie,in_));
                if constexpr(D){
                    V z25=add(z,v25);
                    V fe=add(f,v1),ge=add(g,v1);
                    V fn=less(fe,z25),gn=less(ge,z25);
                    d2[v]=add(diag,fn); i2[v]=add(diag,gn);
                    acc.put(2,eq(z,f)); acc.put(3,eq(z,g));
                    acc.put(6,eq(fe,fn)); acc.put(7,eq(ge,gn));
                }
                acc.flush();
            }
        }
    }else
    for(int t=1;t<=T;t+=2){
        int h=t/2;
        M.template step<true,TrackEdges>(h,tr+t*N);
        if constexpr(TrackEdges){
            int pi=h+W/2+shift, pj=h+1-W/2-shift;
            if(pi>=0 && pi<=n && pj>=0 && pj<=m) on_pos(pi,pj,M.h_hi_odd);
        }
        M.template step<false,TrackEdges>(h,tr+(t+1)*N);
        if constexpr(TrackEdges){
            int ni=h+1-W/2+shift, nj=h+1+W/2-shift;
            if(ni>=0 && ni<=n && nj>=0 && nj<=m) on_neg(ni,nj,M.h_lo_even);
        }
    }
    int t=T,u=uT,i=n,kind=0,price=0;
    string ops;ops.reserve(T+trim_l+trim_r);
    if(trim_r)ops.append(trim_r,'=');
    while(t>0){
        if(!kind){
            const auto& w=tr[t*N+u/L];
            if(w.get(0,u%L))kind=1;
            else if(w.get(1,u%L))kind=2;
            else if constexpr(D){
                if(w.get(2,u%L))kind=3;
                else if(w.get(3,u%L))kind=4;
            }
        }
        if(!kind){
            if(i<=0 || t<=i)return {-1,{}};
            bool mismatch=ap[i-1]!=bp[t-i-1];
            ops+=mismatch?'X':'=';price+=mismatch*4;--i;t-=2;
        }else{
            bool del=kind&1;
            u+=(t&1)-del;i-=del;--t;ops+=del?'D':'I';
            if(unsigned(u)>=W||i<0||i>t)return {-1,{}};
            price+=kind>2?1:2;
            if(!t||!tr[t*N+u/L].get(kind-1+(D?4:2),u%L)){
                price+=kind>2?24:6;kind=0;
            }
        }
    }
    if(i||u!=u0||kind||!cert(price))return {-1,{}};
    if(trim_l)ops.append(trim_l,'=');
    std::reverse(ops.begin(),ops.end());
    return {price,std::move(ops)};
}
template<bool D,int W>
[[gnu::noinline, gnu::hot]] inline Result solve_hot(const string& a,const string& b,int shift=0){
    NoopEdge ne; AlwaysTrue ok;
    return solve_impl<D,W,false>(a,b,ne,ne,ok,shift);
}
template<bool D,int W>
[[gnu::noinline]] inline Result solve_unbounded(const string& a,const string& b,int shift=0){
    NoopEdge ne; AlwaysTrue ok;
    return solve_impl<D,W,false>(a,b,ne,ne,ok,shift);
}
template<bool D,int W,int Max=3200,typename OnPos,typename OnNeg>
inline int score_edges(const string& a,const string& b,OnPos&& on_pos,OnNeg&& on_neg,int shift=0){
    const int n=int(a.size()),m=int(b.size()),T=n+m,k=n-m;
    const int d_pos=W-1+2*shift, d_neg=-W+2*shift;
    if(std::max(n,m)>std::min(Max,Body<D,W>::MAX_LEN) || d_pos<=std::max(0,k) || d_neg>=std::min(0,k))return -1;
    Body<D,W> M;
    M.init(a,b,shift);
    const int p=k&1, u0=W/2-shift, uk=u0+(k-p)/2;
    const int edge_start=std::min(u0,W-1-u0)-2;
    const int edge_end=std::max(n-W/2-shift, m-1-W/2+shift);
    constexpr int NV=W/L;
    constexpr bool track_edges=!std::is_same_v<std::decay_t<OnPos>,NoopEdge> || !std::is_same_v<std::decay_t<OnNeg>,NoopEdge>;
    int hk=gap(std::abs(k),D);
    auto run_loop=[&]<bool KOdd>(){
        for(int t=1;t<=T;t+=2){
            int h=t/2;
            if(__builtin_expect(h<edge_start && h<=edge_end,0)){
                int v_lo=std::max(0,(u0-h-2)/L);
                int v_hi=std::min(NV-1,(u0+h+2)/L);
                B old_k=0;
                if constexpr(KOdd) old_k=M.row(1)[uk];
                M.template step_score_range<true>(h,v_lo,v_hi);
                if constexpr(KOdd) hk+=int(int8_t(M.row(1)[uk]-old_k));
                if constexpr(!KOdd) old_k=M.row(0)[uk];
                M.template step_score_range<false>(h,v_lo,v_hi);
                if constexpr(!KOdd) hk+=int(int8_t(M.row(0)[uk]-old_k));
                continue;
            }
            if(__builtin_expect(h>edge_end,0)){
                int rem=(T-t)/2+2;
                int v_lo=std::max(0,(uk-rem)/L);
                int v_hi=std::min(NV-1,(uk+rem)/L);
                B old_k=0;
                if constexpr(KOdd) old_k=M.row(1)[uk];
                M.template step_score_range<true>(h,v_lo,v_hi);
                if constexpr(KOdd) hk+=int(int8_t(M.row(1)[uk]-old_k));
                if constexpr(!KOdd) old_k=M.row(0)[uk];
                M.template step_score_range<false>(h,v_lo,v_hi);
                if constexpr(!KOdd) hk+=int(int8_t(M.row(0)[uk]-old_k));
                continue;
            }
            B old_k=0;
            if constexpr(KOdd) old_k=M.row(1)[uk];
            M.template step_score<true,track_edges>(h);
            if constexpr(KOdd) hk+=int(int8_t(M.row(1)[uk]-old_k));
            if constexpr(track_edges){
                int pi=h+W/2+shift, pj=h+1-W/2-shift;
                if(pi>=0 && pi<=n && pj>=0 && pj<=m) on_pos(pi,pj,M.h_hi_odd);
            }
            if constexpr(!KOdd) old_k=M.row(0)[uk];
            M.template step_score<false,track_edges>(h);
            if constexpr(!KOdd) hk+=int(int8_t(M.row(0)[uk]-old_k));
            if constexpr(track_edges){
                int ni=h+1-W/2+shift, nj=h+1+W/2-shift;
                if(ni>=0 && ni<=n && nj>=0 && nj<=m) on_neg(ni,nj,M.h_lo_even);
            }
        }
    };
    if(p) run_loop.template operator()<true>();
    else  run_loop.template operator()<false>();
    return hk;
}
template<bool D,int W,int Max=3200,typename Cert>
inline Result solve(const string& a,const string& b,Cert cert,int shift=0){
    if(std::max(int(a.size()),int(b.size()))>Max)return {-1,{}};
    if constexpr(std::is_same_v<std::decay_t<Cert>,AlwaysTrue>){
        if constexpr(W<=64) return solve_hot<D,W>(a,b,shift);
        else return solve_unbounded<D,W>(a,b,shift);
    }else{
        NoopEdge ne;
        return solve_impl<D,W,false>(a,b,ne,ne,cert,shift);
    }
}
template<bool D,int W,int Max=3200,typename OnPos,typename OnNeg,typename Cert>
inline Result solve_edges(const string& a,const string& b,OnPos&& on_pos,OnNeg&& on_neg,Cert cert){
    if(std::max(int(a.size()),int(b.size()))>Max)return {-1,{}};
    return solve_impl<D,W,true>(a,b,on_pos,on_neg,cert,0);
}
#endif
}
namespace tiny {
inline Result align(const std::string& a,const std::string& b,Costs c){
#if defined(__AVX2__) || defined(__aarch64__) || defined(_M_ARM64)
    using namespace short_strip;
    if(a.size()>1100||b.size()>1100||c.x!=4||c.o!=6||c.e!=2||
       (c.dual()&&(c.o2!=24||c.e2!=1)))return {-1,{}};
    int k=std::abs(int(a.size())-int(b.size()));
    int lim64=gap(64,c.dual())+gap(64-k,c.dual());
    if(std::max(a.size(),b.size())<=260){
        if(c.dual()){auto r=solve<true,64,260>(a,b,AlwaysTrue{});return (r.score>=0&&r.score<=lim64)?r:Result{-1,{}};}
        if(k<32){auto r=solve<false,32,260>(a,b,AlwaysTrue{});return (r.score>=0&&r.score<=gap(32,false)+gap(32-k,false))?r:Result{-1,{}};}
        auto r=solve<false,64,260>(a,b,AlwaysTrue{});return (r.score>=0&&r.score<=lim64)?r:Result{-1,{}};
    }
    auto r=c.dual()?solve<true,64,1100>(a,b,AlwaysTrue{}):solve<false,64,1100>(a,b,AlwaysTrue{});
    return (r.score>=0&&r.score<=lim64)?r:Result{-1,{}};
#else
    return {-1,{}};
#endif
}
}
