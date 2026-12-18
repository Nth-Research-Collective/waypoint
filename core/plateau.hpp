#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#endif

// Certificate for splitting within a displaced exact run. See PLATEAU.md.
namespace plateau {
namespace detail {
#if defined(__AVX2__)
using Word = __m256i;
inline bool zero(Word x){return _mm256_testz_si256(x,x)!=0;}
#elif defined(__aarch64__) || defined(_M_ARM64)
using Word = uint8x16_t;
inline bool zero(Word x){return vmaxvq_u8(x)==0;}
#else
using Word = std::uint64_t;
inline bool zero(Word x){return x==0;}
#endif
constexpr int bits=8*sizeof(Word);
inline Word load(const void* p){Word w;std::memcpy(&w,p,sizeof w);return w;}
inline int code(unsigned char c){return (c>>1)&3;} // collisions only allow extra free diagonals
struct Planes{Word one,two,three;};
struct Input {
    const char* a;
    int n, stride;
    const unsigned char* map;
    int start,end,off,threshold,deny;
    bool dual;
};
// F-P is in {0,2,4,6}. The planes encode F-P >= 2, >= 4 and >= 6.
// A diagonal at slack 6 matching a free letter prohibits increasing F.
// Extra lanes beyond the feasible interval just weaken the certificate.
template<int U> inline bool bound(const Input& s,int lanes,Planes *scratch,Word* tmp) {
    constexpr int fixed=U?U:1;
    Planes local[fixed]{};
    Word words[fixed];
    auto p=U?local:scratch;
    auto ms=U?words:tmp;
    const int w=U?U:lanes;
    if(!U)for(int j=0;j<w;++j)p[j]=Planes{};
    int f=0;
    for(int i=0;i<s.n;++i) {
        int pos=i+s.off;
        const unsigned char* row=s.map+(8*code(s.a[i])+(pos&7))*s.stride+(pos>>3);
        for(int j=0;j<w;++j)ms[j]=load(row+j*sizeof(Word));
        // No free diagonal along this portion of k=d.
        if(s.deny>=0 && i>=s.start && i<s.end)
            reinterpret_cast<unsigned char*>(ms)[s.deny>>3]&=static_cast<unsigned char>(~(1u<<(s.deny&7)));
        Word blocked{};
        for(int j=0;j<w;++j)blocked=blocked|(p[j].three&ms[j]);
        if((!s.dual||!(i&1)) && zero(blocked)) {
            f+=2;
            if(f>=s.threshold+6)return true;
            for(int j=0;j<w;++j) {
                auto u=p[j];auto b=ms[j];
                p[j]={b|u.two,(b&u.one)|u.three,b&u.two};
            }
        }else {
            for(int j=0;j<w;++j) {
                auto u=p[j];auto b=ms[j];
                p[j]={(b&u.one)|u.three,b&u.two,b&u.three};
            }
        }
    }
    return false;
}
} // detail

[[gnu::noinline]] inline bool certify(const char* a,int n,const char* b,int m,bool dual,int start,int end,int d,int cap){
    if(n<=0||m<=0||n>1000000||m>1000000||start<0||end<=start||end>n||
       d<=std::max(0,n-m)||d>start||end-d>m||cap<=0||cap>8*(n+m)+48)return false;
    if(std::memcmp(a+start,b+start-d,end-start))return false;
    int delta=n-m;
    auto gap=[&](int l){return l<=0?0:dual?std::min(2*l+6,l+24):2*l+6;};
    if(gap(d)+gap(d-delta)>cap)return false;
    // A path strictly cheaper than cap must stay in lo..hi.
    int span=(cap-1)/(dual?1:2);
    int lo=std::max(-m,(delta-span)/2),hi=std::min(n,(delta+span)/2);
    while(lo<std::min(0,delta)&&gap(-lo)+gap(delta-lo)>=cap)++lo;
    while(hi>std::max(0,delta)&&gap(hi)+gap(hi-delta)>=cap)--hi;
    using namespace detail;
    const int width=hi-lo+1;
    const int words=(width+bits-1)/bits;
    // Decline a certificate that would spool much more than a frontier
    // or perform a quadratic-size test. These guards only limit effort.
    if(n+m>256LL*cap||static_cast<long long>(words)*n>5000000)return false;
    int stride=((std::max(m+hi,n+width+bits)+7)>>3)+2;
    std::unique_ptr<unsigned char[]> buf(new(std::nothrow) unsigned char[32*stride]);
    if(!buf)return false;
    for(int j=0;j<4;++j)std::memset(buf.get()+8*j*stride,0,stride);
    for(int j=0;j<m;++j){
        int p=j+hi;
        buf[(8*code(b[j]))*stride+(p>>3)]|=1u<<(p&7);
    }
    for(int j=0;j<4;++j){
        unsigned char* base=buf.get()+8*j*stride;
        for(int r=1;r<=7;++r){
            auto dst=base+r*stride;
            for(int x=0;x+1<stride;++x)
                dst[x]=static_cast<unsigned char>((base[x]>>r)|(base[x+1]<<(8-r)));
        }
    }
    std::unique_ptr<Planes[]> p;
    // Store scratch for wide certificates outside the stack.
    struct Scratch { Word* data=nullptr; ~Scratch(){delete[] data;} };
    Scratch t;
    if(words>2){
        p.reset(new(std::nothrow) Planes[words]);
        t.data=new(std::nothrow) Word[words];
        if(!p||!t.data)return false;
    }
    auto test=[&](int off,int deny,int threshold) {
        if(threshold<=0)return true;
        Input s{a,n,stride,buf.get(),start,end,off,threshold,deny,dual};
        int w=(width-off+bits-1)/bits;
        if(w==1)return bound<1>(s,w,nullptr,nullptr);
        if(w==2)return bound<2>(s,w,nullptr,nullptr);
        return bound<0>(s,w,p.get(),t.data);
    };
    // Either the path never reaches displacement d, or it has to
    // pay for at least d-delta inserted letters above opening charges.
    if(!test(std::max(0,hi-d+1),-1,cap))return false;
    return hi<d||test(0,hi-d,cap-(gap(d-delta)-6));
}
} // plateau
