#pragma once
#include "common.hpp"
#include "tiny.hpp"
#include "plateau.hpp"
#include <memory>
#include <stdexcept>
#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#endif
#include <vector>
#include <cstdint>
#include <algorithm>
#include <cstring>
#include <string_view>
#if defined(__AVX2__) && defined(__BMI2__)
#include "sieve.hpp"
#endif
// Any monotone subsequence of unique target occurrences is sound. Poor
// anchors reduce the number of certified cuts. No anchor is forced on faith.
namespace cuts {
using std::string;using std::min;using std::max;
struct Node{int i,j,p,prior,price;};
struct Stat{int anchors=0,blocks=0,simple=0,maxcost=0,pilot=0;
    bool allow_split=false;int split_a=0,split_b=0,split_score=0;};
inline int gap(int l,bool dual){return l<=0?0:dual?min(6+2*l,24+l):6+2*l;}
inline int left(const char* a,const char* b,int n){
    int i=0;
#if defined(__AVX2__)
    while(i+32<=n){
        unsigned m=~unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(
            _mm256_loadu_si256((const __m256i*)(a+i)),
            _mm256_loadu_si256((const __m256i*)(b+i)))));
        if(m)return i+__builtin_ctz(m);
        i+=32;
    }
#endif
    while(i+8<=n){
        uint64_t x,y;std::memcpy(&x,a+i,8);std::memcpy(&y,b+i,8);
        if(x!=y){
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
            return i+__builtin_ctzll(x^y)/8;
#else
            break;
#endif
        }
        i+=8;
    }
    while(i<n&&a[i]==b[i])i++;
    return i;
}
inline int upper(const char* a,int n,const char* b,int m,bool dual){
    int len=min(n,m),x=left(a,b,len);
    int cost=gap(abs(n-m),dual);
    if(x==len)return cost;
    int y=0;while(y<len-x && a[n-1-y]==b[m-1-y])y++;
    int z=0;
    for(int k=x;k<len-y;k++)z+=(a[k]!=b[k]);
    int base=cost+4*z;
    if(base<=12||z==0)return base;
    int d=abs(n-m);
    if(d){
        auto u=(n<m?a:b)+x,v=(n<m?b:a)+x;
        int len0=len-y-x,diff=0;
        for(int j=0;j<len0;j++)diff+=u[j]!=v[j+d];
        int best=diff;
        for(int j=0;j<len0&&best;j++){
            diff+=(u[j]!=v[j])-(u[j]!=v[j+d]);
            best=min(best,diff);
        }
        base=min(base,cost+4*best);
    }
    // Greedy witness on the trimmed middle. A jump is charged a fresh
    // opening even if an adjacent operation could have continued a gap.
    int i=x,j=x,fee=0;
    n-=y;m-=y;
    while(i<n && j<m && fee<base){
        int t=left(a+i,b+j,min(n-i,m-j));
        i+=t;j+=t;
        if(i==n||j==m)break;
        if(i+1<n && j+1<m && a[i+1]==b[j+1] && (i+2>=n||j+2>=m||a[i+2]==b[j+2])){
            i++;j++;fee+=4;continue;
        }
        int l=1;
        for(;l<=6;l++){
            if(i+l+3<=n&&j+3<=m&&!std::memcmp(a+i+l,b+j,3)){i+=l;break;}
            if(j+l+3<=m&&i+3<=n&&!std::memcmp(a+i,b+j+l,3)){j+=l;break;}
        }
        if(l<=6)fee+=gap(l,dual);
        else i++,j++,fee+=4;
    }
    return min(base,fee+gap(n-i,dual)+gap(m-j,dual));
}
// Return true only for a witnessed lower bound attained by this path.
inline int simple(const char* a,int n,const char* b,int m,bool dual,string& out){
    int len=min(n,m),x=left(a,b,len);
    if(n==m){
        if(x==len){out.append(n,'=');return 0;}
        int diff[4],h=0;
        for(int j=x;j<n;j++)if(a[j]!=b[j]){if(h==4)return -1;diff[h++]=j;}
        int prev=0;
        for(int j=0;j<h;j++){out.append(diff[j]-prev,'=');out+='X';prev=diff[j]+1;}
        out.append(n-prev,'=');return 4*h;
    }
    int d=abs(n-m);
    const char *as=a+(n>m?d:0), *bs=b+(m>n?d:0);
    int y=0;
    while(y<len-x && a[n-1-y]==b[m-1-y])++y;
    if(x+y==len){
        out.append(x,'=');out.append(d,n>m?'D':'I');out.append(y,'=');
        return gap(d,dual);
    }
    // Since x+y < len, no 0-mismatch 1-gap path exists. Every >=2-gap path has
    // gap cost >= gap(d) + 6 > gap(d) + 4 for both (4,6,2) and (4,6,2,24,1).
    int rem=len-x-y-1;
    if(rem>=0){
        if(rem==0 || std::memcmp(a+x+1,b+x+1,rem)==0){
            out.append(x,'=');out+='X';out.append(rem,'=');
            out.append(d,n>m?'D':'I');out.append(y,'=');
            return gap(d,dual)+4;
        }
        if(std::memcmp(as+x,bs+x,rem)==0){
            out.append(x,'=');out.append(d,n>m?'D':'I');
            out.append(rem,'=');out+='X';out.append(y,'=');
            return gap(d,dual)+4;
        }
    }
    return -1;
}
// Small exact unidirectional wavefront, keeping only reached intervals.
// For total price <=42, the second regime cannot improve a gap.
template<int SMax=64>
struct MicroT{
    // Row s is the intersection of the reachable diagonal cone and
    // |k-u|<=limit-s. Each edge of the interval moves at most 1 per layer.
    // Five sentinel entries suffice for any reference to s-4 at u+/-1.
    static constexpr int S=SMax,W=S+12;
    static constexpr int16_t N=-10000;
    struct Entry {int16_t h,d,z;};
    Entry h[S+5][W];
    int16_t low[S+5];
    inline Entry get(int s,int u)const{
        return h[s+4][5+u-low[s+4]];
    }
    int run(const char* a,int n,const char* b,int m,bool dual,string& out,int bound,bool fast_bail=false){
        if(n>30000||m>30000)return -1;
        int k=n-m;
        int limit=min(dual?(42+gap(19-abs(k),true))/2:S,bound/2);
        if(abs(k)+(k?3:0)>limit)return -1;
        const Entry bad={N,N,N};
        for(int r=0;r<=4;r++){
            low[r]=0;
            std::fill_n(h[r],11,bad);
        }
        h[4][5]={int16_t(left(a,b,min(n,m))),N,N};
        if(!k && h[4][5].h==n){out.append(n,'=');return 0;}
        for(int s=1;s<=limit;++s){
            int radius=max(0,s-3),l=max(-radius,k-limit+s),r=min(radius,k+limit-s);
            int w=r-l+1;
            low[s+4]=int16_t(l);
            auto dest=h[s+4]+5;
            std::fill_n(dest-5,5,bad);
            std::fill_n(dest+w,5,bad);
            const auto open=h[s]+(5+l-low[s]);
            const auto extend=h[s+3]+(5+l-low[s+3]);
            const auto mism=h[s+2]+(5+l-low[s+2]);
            for(int idx=0;idx<w;idx++){
                int u=l+idx;
                int d=max(int(open[idx-1].h),int(extend[idx-1].d))+1;
                int z=max(int(open[idx+1].h),int(extend[idx+1].z));
                int i=max(max(d,z),int(mism[idx].h)+1);
                if(i>=0 && i>=u && i<n && i-u<m)i+=left(a+i,b+(i-u),min(n-i,m-(i-u)));
                dest[idx]={int16_t(i),int16_t(d),int16_t(z)};
            }
            if(fast_bail && s==8 && bound<=48 && min(n,m)>=80){
                int mx=0; for(int idx=0;idx<w;idx++)mx=max(mx,int(dest[idx].h));
                if(mx<min(n,m)/2)return -1;
            }
            if(s==20 && bound==84 && min(n,m)>400 && min(n,m)<=2500){
                int mx=0; for(int idx=0;idx<w;idx++)mx=max(mx,int(dest[idx].h));
                if(mx<min(n,m)/6)return -1;
            }
            if(s==16 && bound==84 && min(n,m)>2500){
                int mx=0; for(int idx=0;idx<w;idx++)mx=max(mx,int(dest[idx].h));
                if(mx<min(n,m)/10)return -1;
            }
            if(k<l||k>r||dest[k-l].h!=n)continue;
            int i=n,t=s,u=k,state=0;
            size_t start=out.size();
            while(t){
                if(t<0||abs(u)>t){out.resize(start);return -1;}
                auto v=get(t,u);
                if(!state){
                    int x=get(t-2,u).h+1;
                    int at=max(int(max(v.d,v.z)),x);
                    if(at<0||at>i){out.resize(start);return -1;}
                    out.append(i-at,'=');i=at;
                    if(x==at){out+='X';--i;t-=2;continue;}
                    state=v.d==at?1:2;
                }
                int w=u+(state==1?-1:1);
                out+=state==1?'D':'I';
                i-=state==1;
                if(get(t-4,w).h==i)t-=4,state=0;
                else t--;
                u=w;
            }
            if(u||i<0||state||i!=get(0,0).h){out.resize(start);return -1;}
            out.append(i,'=');std::reverse(out.begin()+start,out.end());
            return s*2;
        }
        return -1;
    }
};
using Micro=MicroT<64>;
[[gnu::noinline, gnu::cold]] inline int run_micro64(const char* a,int n,const char* b,int m,bool dual,string& out,int bound){
    Micro micro;
    return micro.run(a,n,b,m,dual,out,bound);
}
// Score layers after subtracting the compulsory extension price of net
// insertions. This is effective on an otherwise accurate local alignment
// containing a large insertion. Restrict the rectangle to feasible offsets.
template<bool D>
inline int directed_impl(const char *a,int n,const char *b,int m,int cap,string& out,int max_lim,long long max_cells){
    constexpr int e=D?1:2, depth=D?27:6, unit=e, bad=-10000000;
    int diff=m-n;
    if(diff<0||cap<e*diff)return -1;
    int limit=min((cap-e*diff)/unit,max_lim);
    if(diff>5000 || limit<0 || m>65534)return -1;
    // In cost units, one deletion costs >=2. Thus a diagonal
    // k must satisfy k<=t/2 and k>=-diff-(limit-t)/2. Row width
    // is at most diff+1+limit/2. Current-layer insertions read
    // k+1, so traverse each row in decreasing k.
    int w=diff+limit+3, slack=limit/2;
    int tw=diff+slack+1;
    if((limit+1LL)*tw>max_cells)return -1;
    struct Cell {int h,d,i,ld,li;};
    std::unique_ptr<Cell[]> ring(new Cell[depth*w]);
    std::fill_n(ring.get(),depth*w,Cell{bad,bad,bad,bad,bad});
    std::unique_ptr<uint16_t[]> trace(new uint16_t[(limit+1)*tw]);
    std::vector<std::pair<int,int>> over;
    auto row=[&](int r){return ring.get()+((r+depth)%depth)*w+diff+slack+1;};
    for(int t=0;t<=limit;t++){
        int lo=-diff-(limit-t)/2,hi=t/2;
        Cell *p=row(t),*mis=row(t-4/unit);
        Cell *dop=row(t-(8+e)/unit),*iop=row(t-(8-e)/unit);
        Cell *dx=row(t-(2+e)/unit),*ix=row(t-(2-e)/unit);
        Cell *ldop=D?row(t-26):nullptr,*liop=D?row(t-24):nullptr,*ldx=D?row(t-2):nullptr;
        auto z=trace.get()+t*tw;
        for(int k=hi;k>=lo;--k){
            auto &dest=p[k];
            int best=mis[k].h+1,from=0;
            if(!t&&!k)best=0;
            int x=dop[k-1].h,y=iop[k+1].h;
            int d=dx[k-1].d,i=ix[k+1].i;
            int flags=((d>x)<<3)|((i>y)<<4);
            dest.d=max(x,d)+1;
            dest.i=max(y,i);
            if(dest.d>best)best=dest.d,from=1;
            if(dest.i>best)best=dest.i,from=2;
            if constexpr(D){
                int x=ldop[k-1].h,y=liop[k+1].h;
                int d=ldx[k-1].ld,i=p[k+1].li;
                flags|=((d>x)<<5)|((i>y)<<6);
                dest.ld=max(x,d)+1;
                dest.li=max(y,i);
                if(dest.ld>best)best=dest.ld,from=3;
                if(dest.li>best)best=dest.li,from=4;
            }
            int run=0;
            if(unsigned(best)<unsigned(n)&&unsigned(best-k)<unsigned(m))
                run=left(a+best,b+(best-k),min(n-best,m-best+k));
            dest.h=best+run;
            if(run>=511)over.emplace_back(t*tw+hi-k,run);
            z[k-lo]=(min(511,run)<<7)|flags|from;
        }
        if(p[-diff].h<n)continue;
        if(p[-diff].h!=n)return -1;
        int k=-diff,r=t,state=0;
        size_t mark=out.size();
        for(;;){
            int l=-diff-(limit-r)/2;
            int bits=trace[r*tw+k-l];
            if(!state){
                int run=bits>>7;
                if(run==511){
                    int idx=r*tw+r/2-k;
                    while(!over.empty()&&over.back().first>idx)over.pop_back();
                    if(over.empty()||over.back().first!=idx)throw std::logic_error("missing run");
                    run=over.back().second;
                }
                out.append(run,'=');
                if(!r&&!k)break;
                state=bits&7;
                if(!state){out+='X';r-=4/unit;continue;}
            }
            bool del=state&1,more=bits&(4<<state);
            out+=del?'D':'I';k+=del?-1:1;
            r-=((state>2?1:2)+(del?e:-e)+(more?0:state>2?24:6))/unit;
            if(!more)state=0;
        }
        std::reverse(out.begin()+mark,out.end());
        return t*unit+diff*e;
    }
    return -1;
}
template<bool D>
inline int directed(const char *a,int n,const char *b,int m,int cap,string& out){
    return directed_impl<D>(a,n,b,m,cap,out,D?940:465,D?760000:340000);
}
// Single-affine directional wavefront. Retain three 16-bit offsets per
// cell instead of storing each chosen operation. Distinct guard bytes
// outside the strings let padded offsets extend without range branches.
inline bool pure_acgt(const char* s,int n){
    int i=0;
#if defined(__AVX2__)
    const __m256i vA=_mm256_set1_epi8('A'),vC=_mm256_set1_epi8('C'),vG=_mm256_set1_epi8('G'),vT=_mm256_set1_epi8('T');
    for(;i+32<=n;i+=32){
        __m256i v=_mm256_loadu_si256((const __m256i*)(s+i));
        __m256i ok=_mm256_or_si256(_mm256_or_si256(_mm256_cmpeq_epi8(v,vA),_mm256_cmpeq_epi8(v,vC)),
                                   _mm256_or_si256(_mm256_cmpeq_epi8(v,vG),_mm256_cmpeq_epi8(v,vT)));
        if(_mm256_movemask_epi8(ok)!=-1)return false;
    }
#elif defined(__aarch64__) || defined(_M_ARM64)
    const uint8x16_t vA=vdupq_n_u8('A'),vC=vdupq_n_u8('C'),vG=vdupq_n_u8('G'),vT=vdupq_n_u8('T');
    for(;i+16<=n;i+=16){
        uint8x16_t v=vld1q_u8((const uint8_t*)(s+i));
        uint8x16_t ok=vorrq_u8(vorrq_u8(vceqq_u8(v,vA),vceqq_u8(v,vC)),
                               vorrq_u8(vceqq_u8(v,vG),vceqq_u8(v,vT)));
        if(vminvq_u8(ok)==0)return false;
    }
#endif
    for(;i<n;i++){char c=s[i];if(c!='A'&&c!='C'&&c!='G'&&c!='T')return false;}
    return true;
}
[[gnu::hot]] inline int short_offsets(const char *a,int n,const char *b,int m,int cap,string& out,bool safe_guards=false){
    (void)safe_guards;
    int diff=m-n;
    if(diff<0||cap<2*diff||m>20000||diff>2600)return -1;
    int limit=min((cap-2*diff)/2,422),w=diff+limit/2+8;
    if((limit+6LL)*w>215000)return -1;
    // L1-resident ring buffers for H (6 rows) and D (3 rows) + single row-contiguous
    // uint16_t trace plane (2 B/cell vs 6 B/cell). Untouched rows past t_final incur
    // zero page faults, and LCP reads a/b directly with zero memcpy.
    constexpr int16_t bad=-1200;
    const int rs=(w+15)&~7;
    const size_t ring_bytes=9u*size_t(rs)*sizeof(int16_t)+64u;
    const size_t trace_elems=size_t(limit+1)*size_t(w);
    static thread_local short_strip::RawBytes tls_ring,tls_tr;
    int16_t* ring=(int16_t*)tls_ring.ensure(ring_bytes);
    uint16_t* trace=(uint16_t*)tls_tr.ensure(trace_elems*sizeof(uint16_t)+64u);
    if(!ring||!trace)return -1;
    int16_t *Hring=ring,*Dring=ring+6*rs;
    std::fill_n(ring,9*rs,bad);
    int lo[428],alo[428],ahi[428];
    for(int t=-5;t<=limit;t++){lo[t+5]=-diff-(limit-t)/2;alo[t+5]=1;ahi[t+5]=0;}
    auto rowH=[&](int t){return Hring+((t+5)%6)*rs+4;};
    auto rowD=[&](int t){return Dring+((t+5)%3)*rs+4;};
    std::vector<std::pair<int,int>> over;
    for(int t=0;t<=limit;t++){
        int16_t *zh=rowH(t),*zd=rowD(t);
        uint16_t *zt=trace+size_t(t)*size_t(w);
        const int16_t *hm2=rowH(t-2),*dm2=rowD(t-2),*hm5=rowH(t-5),*hm3=rowH(t-3);
        int l=lo[t+5],hi=t/2-l;
        int k_lo=1,k_hi=0;
        if(!t){k_lo=0;k_hi=0;}
        else{
            if(alo[t+3]<=ahi[t+3]){k_lo=min(k_lo,alo[t+3]);k_hi=max(k_hi,ahi[t+3]+1);}
            if(alo[t]<=ahi[t]){k_lo=min(k_lo,alo[t]+1);k_hi=max(k_hi,ahi[t]+1);}
            if(alo[t+2]<=ahi[t+2]){k_lo=l;k_hi=max(k_hi,ahi[t+2]-1);}
        }
        k_lo=max(k_lo,l);k_hi=min(k_hi,t/2);
        alo[t+5]=k_lo;ahi[t+5]=k_hi;
        if(k_lo>k_hi){
            std::fill_n(zh,hi+4,bad);std::fill_n(zd,hi+4,bad);
            continue;
        }
        int j_lo=k_lo-l,j_hi=k_hi-l;
        if(j_lo>0){std::fill_n(zh,j_lo,bad);std::fill_n(zd,j_lo,bad);}
        int tail=(hi+3)-j_hi;
        std::fill_n(zh+j_hi+1,tail,bad);std::fill_n(zd+j_hi+1,tail,bad);
        int dj=l-lo[t+3],oj=l-lo[t],ij=l-lo[t+2];
        const int16_t *dm_s=dm2+dj-1,*op_s=hm5+oj-1,*sub_s=hm2+dj,*ip_s=hm3+ij+1;
        int j=j_lo;
#if defined(__AVX2__)
        const __m256i v1=_mm256_set1_epi16(1),v4=_mm256_set1_epi16(4);
        for(;j+16<=j_hi+1;j+=16){
            __m256i dm=_mm256_loadu_si256((const __m256i*)(dm_s+j));
            __m256i op=_mm256_loadu_si256((const __m256i*)(op_s+j));
            __m256i dv=_mm256_add_epi16(_mm256_max_epi16(dm,op),v1);
            __m256i sv=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(sub_s+j)),v1);
            __m256i dext=_mm256_and_si256(_mm256_cmpgt_epi16(dm,op),v4);
            __m256i fromd=_mm256_and_si256(_mm256_cmpgt_epi16(dv,sv),v1);
            _mm256_storeu_si256((__m256i*)(zd+j),dv);
            _mm256_storeu_si256((__m256i*)(zh+j),_mm256_max_epi16(dv,sv));
            _mm256_storeu_si256((__m256i*)(zt+j),_mm256_or_si256(dext,fromd));
        }
#elif defined(__aarch64__) || defined(_M_ARM64)
        const int16x8_t v1=vdupq_n_s16(1);
        const uint16x8_t u1=vdupq_n_u16(1),u4=vdupq_n_u16(4);
        for(;j+8<=j_hi+1;j+=8){
            int16x8_t dm=vld1q_s16(dm_s+j),op=vld1q_s16(op_s+j);
            int16x8_t dv=vaddq_s16(vmaxq_s16(dm,op),v1);
            int16x8_t sv=vaddq_s16(vld1q_s16(sub_s+j),v1);
            uint16x8_t dext=vandq_u16(vcgtq_s16(dm,op),u4);
            uint16x8_t fromd=vandq_u16(vcgtq_s16(dv,sv),u1);
            vst1q_s16(zd+j,dv);
            vst1q_s16(zh+j,vmaxq_s16(dv,sv));
            vst1q_u16(zt+j,vorrq_u16(dext,fromd));
        }
#endif
        for(;j<=j_hi;++j){
            int16_t dm=dm_s[j],op=op_s[j];
            int16_t dv=int16_t(max(dm,op)+1);
            int16_t sv=int16_t(sub_s[j]+1);
            zd[j]=dv;
            zh[j]=max(dv,sv);
            zt[j]=uint16_t((dm>op?4:0)|(dv>sv?1:0));
        }
        int16_t ins=bad;
        for(int jj=j_hi;jj>=j_lo;--jj){
            int16_t ip=ip_s[jj];
            bool iext=(ins>ip);
            if(!iext)ins=ip;
            if(iext)zt[jj]|=8u;
            if(ins>zh[jj]){zh[jj]=ins;zt[jj]=uint16_t((zt[jj]&~3u)|2u);}
        }
        if(!t){zh[j_hi]=0;zt[j_hi]=0;}
        for(int jj=j_lo;jj<=j_hi;++jj){
            int f=zh[jj],k=jj+l;
            if(__builtin_expect(unsigned(f)<unsigned(n)&&unsigned(f-k)<unsigned(m),1)){
                int bp=f-k,rem=min(n-f,m-bp),run=0;
                if(__builtin_expect(rem>=8,1)){
                    uint64_t u,v;
                    std::memcpy(&u,a+f,8);
                    std::memcpy(&v,b+bp,8);
                    if(__builtin_expect(u!=v,1)){
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
                        run=__builtin_ctzll(u^v)>>3;
#else
                        run=__builtin_clzll(u^v)>>3;
#endif
                    }else{
                        run=8+left(a+f+8,b+bp+8,rem-8);
                    }
                }else{
                    run=left(a+f,b+bp,rem);
                }
                zh[jj]=int16_t(f+run);
                if(__builtin_expect(run>=4095,0))over.emplace_back(t*w+jj,run);
                zt[jj]|=uint16_t(min(4095,run)<<4);
            }
        }
        if(-diff<k_lo||-diff>k_hi||zh[-diff-l]<n)continue;
        if(zh[-diff-l]!=n)return -1;
        int k=-diff,s=t,state=0;
        size_t mark=out.size();
        for(;;){
            int jj=k-lo[s+5];
            uint16_t bits=trace[size_t(s)*size_t(w)+size_t(jj)];
            if(!state){
                int run=bits>>4;
                if(__builtin_expect(run==4095,0)){
                    int idx=s*w+jj;
                    while(!over.empty()&&over.back().first>idx)over.pop_back();
                    if(over.empty()||over.back().first!=idx)return -1;
                    run=over.back().second;
                }
                out.append(run,'=');
                if(!s&&!k)break;
                int from=bits&3;
                if(!from){out+='X';s-=2;continue;}
                state=from;
            }
            bool del=(state==1);
            out+=del?'D':'I';
            bool ext=(bits&(del?4u:8u))!=0;
            k+=del?-1:1;
            if(ext)s-=del?2:0;
            else{s-=del?5:3;state=0;}
        }
        std::reverse(out.begin()+mark,out.end());
        return 2*(t+diff);
    }
    return -1;
}
#include "prefix_bridge.hpp"

inline int directed_exact_cap(const char *a,int n,const char *b,int m,bool dual,int cap,string& out){
    if(max(n,m)>65534||cap<0)return -1;
    bool sw=n>m;
    if(sw)std::swap(a,b),std::swap(n,m);
    size_t pos=out.size();
    int sc=dual
        ?directed_impl<true>(a,n,b,m,cap,out,1500,2600000LL)
        :directed_impl<false>(a,n,b,m,cap,out,800,2600000LL);
    if(sc>=0){
        if(sw)for(size_t i=pos;i<out.size();++i)if(out[i]=='D'||out[i]=='I')out[i]^='D'^'I';
        return sc;
    }
    out.resize(pos);
    return -1;
}
inline int directed_repeat(const char *a,int n,const char *b,int m,bool dual,int max_res,string& out){
    if(max(n,m)>65534)return -1;
    bool sw=n>m;
    if(sw)std::swap(a,b),std::swap(n,m);
    int diff=m-n, e=dual?1:2;
    const int tiers[3]={160,520,1360};
    for(int r_cap:tiers){
        int r=min(r_cap,max_res);
        size_t pos=out.size();
        int cap=diff*e+r;
        int sc=dual
            ?directed_impl<true>(a,n,b,m,cap,out,1400,2500000LL)
            :directed_impl<false>(a,n,b,m,cap,out,700,2500000LL);
        if(sc>=0){
            if(sw)for(size_t i=pos;i<out.size();++i)if(out[i]=='D'||out[i]=='I')out[i]^='D'^'I';
            return sc;
        }
        out.resize(pos);
        if(r>=max_res)break;
    }
    return -1;
}
inline int bridge(const char *a,int n,const char *b,int m,bool dual,int cap,string& out,bool safe_guards=false){
    if(max(n,m)>65534)return -1;
    int l=left(a,b,min(n,m));
    a+=l;b+=l;n-=l;m-=l;
    int r=0;
    while(n&&m&&a[n-1]==b[m-1])--n,--m,++r;
    if(!n||!m){
        out.append(l,'=');out.append(n+m,n?'D':'I');out.append(r,'=');
        return gap(n+m,dual);
    }
    int d=abs(n-m);
    if((dual&&cap-gap(d,true)>360)||(!dual&&cap-gap(d,false)>760&&max(n,m)>8000))return -1;
    int best=gap(d,dual)+4*min(n,m);
    cap=min(cap,best);
    size_t pos=out.size();
    out.append(l,'=');
    bool swap=n>m;
    if(swap)std::swap(a,b),std::swap(n,m);
#if defined(__AVX2__)
    int z=(!dual&&cap>=118)?vector_offset(a,n,b,m,cap,out,safe_guards):
         (dual?directed<true>:directed<false>)(a,n,b,m,cap,out);
#else
    int z=(!dual&&cap>=170)?short_offsets(a,n,b,m,cap,out,safe_guards):
         (dual?directed<true>:directed<false>)(a,n,b,m,cap,out);
#endif
    if(z<0){out.resize(pos);return -1;}
    if(swap)for(size_t i=pos+l;i<out.size();i++)if(out[i]=='D'||out[i]=='I')out[i]^='D'^'I';
    out.append(r,'=');
    return z;
}

[[gnu::noinline]] inline int strip_upper(const char* a,int n,const char* b,int m,bool dual){
#if defined(__AVX2__) || defined(__aarch64__) || defined(_M_ARM64)
    int l=left(a,b,min(n,m));
    a+=l;b+=l;n-=l;m-=l;
    int r=0;while(n&&m&&a[n-1]==b[m-1])--n,--m,++r;
    if(!n||!m)return gap(n+m,dual);
    if(max(n,m)>2500)return -1;
    int k=n-m; short_strip::NoopEdge ne;
    for(int w:{64,128,192,256}){
        int lim=max(0,w/2-2),sh=max(-lim,min(lim,k/4));
        int dp=w-1+2*sh,dn=-w+2*sh;
        if(dp<=max(0,k)+8||dn>=min(0,k)-8)continue;
        string sa(a,n),sb(b,m);
        if(!dual){
            if(w==64)return short_strip::score_edges<false,64,3200>(sa,sb,ne,ne,sh);
            if(w==128)return short_strip::score_edges<false,128,3200>(sa,sb,ne,ne,sh);
            if(w==192)return short_strip::score_edges<false,192,3200>(sa,sb,ne,ne,sh);
            return short_strip::score_edges<false,256,3200>(sa,sb,ne,ne,sh);
        }else{
            if(w==64)return short_strip::score_edges<true,64,3200>(sa,sb,ne,ne,sh);
            if(w==128)return short_strip::score_edges<true,128,3200>(sa,sb,ne,ne,sh);
            if(w==192)return short_strip::score_edges<true,192,3200>(sa,sb,ne,ne,sh);
            return short_strip::score_edges<true,256,3200>(sa,sb,ne,ne,sh);
        }
    }
#endif
    return -1;
}

inline unsigned code(char c){return (unsigned(c)>>1)&3;}
#ifndef CUT_K
#define CUT_K 11
#endif
template<class Exact,int K=CUT_K,bool AllowRecurse=true>
[[gnu::hot]] Result solve(const string& aa,const string& bb,Costs c,Stat& st,Exact solveBlock){
    // Weight compulsory net insertions only on appreciably imbalanced
    // blocks. On these inputs scanning the shorter side anchors first
    // reduces the penalty of a single large run in the other string.
    const bool priced=abs(int(aa.size())-int(bb.size()))>=100;
    bool swapped=priced && aa.size()>bb.size();
    const string& a=swapped?bb:aa;
    const string& b=swapped?aa:bb;
    static_assert(4<=K && K<=15);
    const int n=a.size(),m=b.size();
    if(c.x!=4||c.o!=6||c.e!=2||(c.dual()&&(c.o2!=24||c.e2!=1)))return {-1,{}};
    if(n<K||m<K)return {-1,{}};
    // Direct address table with one key per bucket. Hash conflicts remove
    // potential cuts only. Count *all* target occurrences of stored keys.
    const bool is_acgt=pure_acgt(a.data(),n)&&pure_acgt(b.data(),m);
    const int nseeds=n/K;
    int nb=AllowRecurse?1024:4096;
    const int lim_nb=priced?(n/2):(AllowRecurse?(n/4):max(4096,nseeds*8));
    while(nb<lim_nb && nb<65536)nb*=2;
    const unsigned mask=(1u<<(2*K))-1;
    const unsigned nbmask=unsigned(nb-1);
    auto hash=[&](unsigned h){return (h^(h>>10))&nbmask;};
    std::vector<Node> chain_vec;
    std::unique_ptr<uint8_t[]> l_buf;
    static thread_local short_strip::RawBytes t_buf;
    Node* ch=nullptr;
    int csz=0;
    int credit=0;
    auto push_anchor=[&](int ref,int pos){
        int i=ref+K/2,j=pos-1+K/2;
        if(pos==0){credit+=4;return;}
        if(pos<0||j<=ch[csz-1].j)return;
        if(priced){
            int padding=120;
            if(j-i<-padding||j-i>m-n+padding)return;
            if(abs((i-ch[csz-1].i)-(j-ch[csz-1].j))>24){
                if(i+17>n||j+17>m||std::memcmp(a.data()+i,b.data()+j,17)!=0)return;
            }
        }else{
            if(abs((i-ch[csz-1].i)-(j-ch[csz-1].j))>64+(i-ch[csz-1].i)/3 || abs(j-i)>max(64,n/15)){
                if(i+17>n||j+17>m||std::memcmp(a.data()+i,b.data()+j,17)!=0)return;
            }
        }
        if(!is_acgt && std::memcmp(a.data()+i-K/2,b.data()+j-K/2,K)!=0){credit+=4;return;}
        credit+=4;ch[csz++]={i,j,credit,0,0};
    };
#if defined(__AVX2__) && defined(__BMI2__)
    if(AllowRecurse && !c.dual() && n>=6500 && n<=60000 && m<=60000){
        const size_t chain_bytes=size_t(nseeds+2)*sizeof(Node);
        const size_t off_marks=(max(size_t(nb)*4u,chain_bytes)+7u)&~7u;
        const size_t total_bytes=off_marks+size_t(nseeds+2)*4u+16u;
        uint8_t* base_p=(uint8_t*)t_buf.ensure(total_bytes);
        if(!base_p)return {-1,{}};
        auto init_ch=[&](){ch=(Node*)base_p;ch[0]={0,0,0,0,0};csz=1;};
        sieve::discover<K>(a,b,nb,base_p,off_marks,init_ch,push_anchor);
    }else
#endif
    if(m<=65533 && nseeds<=65534){
        // 1-byte L1 tag filter + uninitialized 2-byte seed-index table +
        // sequential seed_pos[] scan, packed in ONE contiguous allocation.
        // After scanB, tg/sl/sd are dead, so ch[] overwrites base_p in place
        // (avoiding a separate 40 KB allocation and ~9 cold page faults).
        constexpr int tsh=2*K-7;
        const size_t off_sl=(size_t(nb)+15u)&~7u;
        const size_t off_sd=(off_sl+size_t(nb)*2u+7u)&~7u;
        const size_t chain_bytes=size_t(nseeds+2)*sizeof(Node);
        const size_t off_sp=(max(off_sd+size_t(nseeds)*4u,chain_bytes)+7u)&~7u;
        const size_t total_bytes=off_sp+size_t(nseeds)*2u+16u;
        uint8_t* base_p;
        if constexpr(AllowRecurse){
            base_p=(uint8_t*)t_buf.ensure(total_bytes);
        }else{
            l_buf.reset(new uint8_t[total_bytes]);
            base_p=l_buf.get();
        }
        uint8_t* tg=base_p;
        uint16_t* sl=(uint16_t*)(base_p+off_sl);
        uint32_t* sd=(uint32_t*)(base_p+off_sd);
        uint16_t* sp=(uint16_t*)(base_p+off_sp);
        std::memset(tg,0x80,size_t(nb)+8u);
        std::memset(sp,0,size_t(nseeds)*2u);
        const char* ap=a.data();
        auto put_seed=[&](int idx,unsigned x){
            unsigned h=hash(x);
            if(tg[h]!=0x80u)sp[sl[h]]=65535u;
            tg[h]=uint8_t(x>>tsh);
            sl[h]=uint16_t(idx);
            sd[idx]=x;
        };
        int i=0,idx=0;
        for(;i+4*K<=n;i+=4*K,idx+=4){
            unsigned x0=0,x1=0,x2=0,x3=0;
            for(int u=0;u<K;u++){
                x0=(x0<<2)+code(ap[i+u]);
                x1=(x1<<2)+code(ap[i+K+u]);
                x2=(x2<<2)+code(ap[i+2*K+u]);
                x3=(x3<<2)+code(ap[i+3*K+u]);
            }
            put_seed(idx,x0);put_seed(idx+1,x1);put_seed(idx+2,x2);put_seed(idx+3,x3);
        }
        for(;i+K<=n;i+=K,++idx){
            unsigned x=0;
            for(int u=0;u<K;u++)x=(x<<2)+code(ap[i+u]);
            put_seed(idx,x);
        }
        const char* bp=b.data();
        auto probe=[&](unsigned k,int j){
            unsigned h=hash(k);
            if(__builtin_expect(tg[h]==uint8_t(k>>tsh),0)){
                uint16_t s=sl[h];
                if(sd[s]==k){
                    uint16_t p=sp[s];
                    if(p){sp[s]=65535u;tg[h]=0x80u;}
                    else sp[s]=uint16_t(j-K+2);
                }
            }
        };
        int total_j=m-(K-1);
        if(total_j>=256){
            int len=total_j/4;
            int s0=K-1, s1=s0+len, s2=s1+len, s3=s2+len;
            unsigned k0=0,k1=0,k2=0,k3=0;
            for(int u=0;u<K-1;u++){
                k0=(k0<<2)+code(bp[s0-(K-1)+u]);
                k1=(k1<<2)+code(bp[s1-(K-1)+u]);
                k2=(k2<<2)+code(bp[s2-(K-1)+u]);
                k3=(k3<<2)+code(bp[s3-(K-1)+u]);
            }
            for(int t=0;t<len;t++){
                k0=((k0<<2)+code(bp[s0+t]))&mask;
                k1=((k1<<2)+code(bp[s1+t]))&mask;
                k2=((k2<<2)+code(bp[s2+t]))&mask;
                k3=((k3<<2)+code(bp[s3+t]))&mask;
                probe(k0,s0+t); probe(k1,s1+t); probe(k2,s2+t); probe(k3,s3+t);
            }
            for(int j=s3+len;j<m;j++){
                k3=((k3<<2)+code(bp[j]))&mask;
                probe(k3,j);
            }
        }else{
            unsigned key=0;
            for(int j=0;j<K-1;j++)key=(key<<2)+code(bp[j]);
            for(int j=K-1;j<m;j++){
                key=((key<<2)+code(bp[j]))&mask;
                probe(key,j);
            }
        }
        ch=(Node*)base_p;
        ch[0]={0,0,0,0,0};
        csz=1;
        for(int s=0,ref=0;s<nseeds;++s,ref+=K){
            uint16_t p=sp[s];
            if(p!=65535u)push_anchor(ref,int(p));
        }
    }else{
        chain_vec.resize(size_t(nseeds)+2u);
        ch=chain_vec.data();
        ch[0]={0,0,0,0,0};
        csz=1;
        std::vector<unsigned> seeds;seeds.reserve(nseeds);
        struct Slot{unsigned key;int pos;};
        std::vector<Slot> tab(nb,Slot{~0u,0});
        for(int i=0;i+K<=n;i+=K){
            unsigned x=0;
            for(int u=0;u<K;u++)x=(x<<2)+code(a[i+u]);
            tab[hash(x)].key=x;seeds.push_back(x);
        }
        unsigned key=0;
        for(int j=0;j<K-1;j++)key=(key<<2)+code(b[j]);
        for(int j=K-1;j<m;j++){
            key=((key<<2)+code(b[j]))&mask;
            Slot& z=tab[hash(key)];
            if(z.key==key)z.pos=z.pos?-1:j-K+2;
        }
        int ref=0;
        for(unsigned x:seeds){
            auto v=tab[hash(x)];
            int cur_ref=ref;ref+=K;
            if(v.key!=x)continue;
            push_anchor(cur_ref,v.pos);
        }
    }
    st.anchors=csz-1;
    if(st.anchors<n/(K*6))return {-1,{}};
    ch[csz++]={n,m,credit+4,0,0};
    int lo=0;
    for(int z=1;z<csz;z++){
        Node& t=ch[z];Node& s=ch[z-1];
        int dn=t.i-s.i,dm=t.j-s.j,fee;
        if(z>1 && z<csz-1 && dn==K && dm==K)fee=0;
        else if(dn==dm && !std::memcmp(a.data()+s.i,b.data()+s.j,dn))fee=0;
        else{
            fee=upper(a.data()+s.i,dn,b.data()+s.j,dm,c.dual());
            if(fee>gap(abs(dn-dm),c.dual())+60 && max(dn,dm)<=1000 && abs(dn-dm)<=220){
                int su=strip_upper(a.data()+s.i,dn,b.data()+s.j,dm,c.dual());
                if(su>=0 && su<fee)fee=su;
            }
        }

        t.prior=lo;t.price=st.pilot+fee;t.p=t.price-t.p-(priced?(c.dual()?1:2):0)*(t.j-t.i);lo=min(lo,t.p);st.pilot+=fee;
    }
    // P_i = pilot price less all credits and e*(j-i). The directional
    // residual is additive and each damaged marker still costs >=4.
    // Insertions retain their opening; deletions only get more expensive.
    // A cut h is legal if P_i >= P_j+4 for ALL i<h<j.
    int end=csz-1,hi=ch[csz-1].p;
    int total=0,pending=0;
    string out;out.reserve(max(n,m)+st.pilot/2+1);
    MicroT<24> micro24;
    for(int h=end-1;h>=0;--h){
        const auto& t=ch[h];
        bool take=!h||t.prior>=hi+4;
        hi=max(hi,t.p);
        if(take){ch[h].prior=end;end=h;}
    }
    if(ch[0].prior==csz-1){
        // Only invoke displaced-run split certificate when disjoint-word cuts found no cut.
        if constexpr(AllowRecurse){
            if(st.allow_split && st.pilot>=gap(abs(n-m),c.dual())+2*gap(32,c.dual())){
                int best=0,bi=0,bj=0,bs=0,be=0,bprice=0,covered=-1,ck=0;
                for(int z=1;z<csz-1;z++){
                    const auto &t=ch[z];int d=t.i-t.j;
                    int extra=max(d-max(0,n-m),min(0,n-m)-d);
                    if(extra<32||(ck==d&&t.i<covered))continue;
                    int l=t.i,r=t.i;
                    while(l>0&&l>d&&a[l-1]==b[l-d-1])--l;
                    r+=left(a.data()+r,b.data()+r-d,min(n-r,m-r+d));
                    ck=d;covered=r;
                    if(r-l>best){best=r-l;bi=t.i;bj=t.j;bs=l;be=r;bprice=t.price;}
                }
                if(best>=K){
                    int d=bi-bj;
                    bool ok=d>0?plateau::certify(a.data(),n,b.data(),m,c.dual(),bs,be,d,st.pilot):
                        plateau::certify(b.data(),m,a.data(),n,c.dual(),bs-d,be-d,-d,st.pilot);
                    if(ok){
                        st.split_a=swapped?bj:bi;st.split_b=swapped?bi:bj;st.split_score=bprice;
                        return {-1,{}};
                    }
                }
            }
        }
        if(AllowRecurse && priced && st.pilot-gap(abs(n-m),c.dual())<=256){
            int val=bridge(aa.data(),aa.size(),bb.data(),bb.size(),c.dual(),st.pilot,out,is_acgt);
            if(val>=0)return {val,std::move(out)};
        }
        return {-1,{}};
    }
    for(int h=0;h<csz-1;h=ch[h].prior){
        const auto& t=ch[h];
        auto v=ch[t.prior];
        int dn=v.i-t.i,dm=v.j-t.j,cap=v.price-t.price;
        if(!cap){pending+=dn;st.blocks++;st.simple++;continue;}
        if(pending){out.append(pending,'=');pending=0;}
        st.blocks++;
        size_t mark=out.size();
        int sc=simple(a.data()+t.i,dn,b.data()+t.j,dm,c.dual(),out);
        if(sc>=0)st.simple++;
        else{
            if(c.dual() && cap>60 && max(dn,dm)<=1100)sc=-1;
            else if(cap<=48 && abs(dn-dm)<=21)sc=micro24.run(a.data()+t.i,dn,b.data()+t.j,dm,c.dual(),out,cap);
            else if(cap<=140 && abs(dn-dm)<=61)sc=run_micro64(a.data()+t.i,dn,b.data()+t.j,dm,c.dual(),out,cap);
            if constexpr(AllowRecurse){
                if(sc<0 && ((c.dual() && max(dn,dm)>=1200 && cap>=260) || (!c.dual() && max(dn,dm)>=2800 && cap>=600))){
                    Stat sub_st;
                    string sa(a.data()+t.i,dn), sb(b.data()+t.j,dm);
                    auto sub_rec=[&](int si,int sn,int sj,int sm)->Result{
                        if(!swapped)return solveBlock(t.i+si,sn,t.j+sj,sm);
                        auto r=solveBlock(t.j+sj,sm,t.i+si,sn);
                        if(r.score>=0)for(char& ch:r.ops)if(ch=='D'||ch=='I')ch^=('D'^'I');
                        return r;
                    };
                    auto rec=c.dual()
                        ?solve<decltype(sub_rec),8,false>(sa,sb,c,sub_st,sub_rec)
                        :solve<decltype(sub_rec),9,false>(sa,sb,c,sub_st,sub_rec);
                    if(rec.score>=0){sc=rec.score;out+=rec.ops;}
                }
            }
            int res_b=max(0,cap-gap(abs(dn-dm),c.dual()));
            bool prefer_dp=(max(dn,dm)<=3150 && abs(dn-dm)<=(c.dual()?96:248)
                && 1LL*res_b*(abs(dn-dm)+res_b)>6LL*max(1,dn)*max(1,dm));
            if(sc<0 && !prefer_dp)sc=bridge(a.data()+t.i,dn,b.data()+t.j,dm,c.dual(),cap,out,is_acgt);
        }
        if(sc>=0){
            if(swapped)for(size_t p=mark;p<out.size();++p)if(out[p]=='D'||out[p]=='I')out[p]^=('D'^'I');
        }else{
            Result sub=swapped?solveBlock(t.j,dm,t.i,dn):solveBlock(t.i,dn,t.j,dm);
            if(sub.score<0)return {-1,{}};
            sc=sub.score;out+=sub.ops;
        }
        st.maxcost=max(st.maxcost,sc);
        total+=sc;
    }

    if(pending)out.append(pending,'=');
    return {total,std::move(out)};
}
}
