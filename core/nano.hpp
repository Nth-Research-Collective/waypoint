#pragma once
#include "wide.hpp"
#if defined(__AVX2__)
namespace nano {
using V=__m256i;
using std::string;
using B=unsigned char;
inline V splat(int k){return _mm256_set1_epi8(k);}
inline V load(const B* p){return _mm256_loadu_si256((const V*)p);}
inline V add(V x,V y){return _mm256_adds_epu8(x,y);}
inline V lo(V x,V y){return _mm256_min_epu8(x,y);}
inline V right(V v){
    return _mm256_alignr_epi8(_mm256_permute2x128_si256(v,splat(-1),0x21),v,1);
}
inline V left(V v){
    return _mm256_alignr_epi8(v,_mm256_permute2x128_si256(splat(-1),v,0x21),15);
}
// If p is below the first possible extra mismatch price, any cheaper
// excursion consists of exactly one deletion and one insertion, without
// a substitution. After trimming, these gaps must be the first and last
// operations. Check their possible lengths directly.
[[gnu::always_inline]] inline bool excluded(const char* a, int n, const char* b, int m, int w, int p){
    const int k=n-m;
    if(w-k<19)return false;
    const int slack=p-(2*w-k+48);
    if(slack<=0)return true;
    if(slack>4)return false;
    for(int d=w;d<=n&&2*(d-w)<slack;d++)
        if(!std::memcmp(a+d,b,n-d))return false;
    return true;
}
[[gnu::noinline]] inline bool marker_test(const string& a,const string& b,int price){
    if(wide::admitted_short260(a,b,true,32,price))return true;
    wide::MarkersT<260> A,B;bool built=false;
    return wide::admitted_with(a,b,true,32,price,A,B,built);
}
template<bool D> [[gnu::noinline,gnu::hot]] inline Result solve(const string& a,const string& b){
    const int n0=int(a.size()),m0=int(b.size()),k=n0-m0;
    int n=n0,m=m0;
    const char* ap=a.data(); const char* bp=b.data();
    while(n&&m&&*ap==*bp){++ap;++bp;--m;--n;}
    const int pl=n0-n;
    while(n&&m&&ap[n-1]==bp[m-1]){--m;--n;}
    const int pr=n0-n-pl,T=n+m;
    B aa[260+64],bb[260+64];
    std::memset(aa,0,32);
    std::memset(bb,0,32);
    std::memcpy(aa+32,ap,n);
    std::reverse_copy(bp,bp+m,bb+32);
    std::memset(aa+32+n,0,32);
    std::memset(bb+32+m,0,32);
    alignas(32) B h[522][32];
    V h0=_mm256_insert_epi8(splat(-1),0,16),h1=splat(-1);
    V d1=add(h0,splat(8)),i1=d1,d2=add(h0,splat(25)),i2=d2;
    _mm256_store_si256((V*)h[0],h0);
    auto step=[&]<bool odd>(V &H,const V fa,const V fb,int t){
        V diff=_mm256_andnot_si256(_mm256_cmpeq_epi8(fa,fb),splat(4));
        V d=odd?d1:left(d1),i=odd?right(i1):i1;
        V f=odd?d2:left(d2),g=odd?right(i2):i2;
        V v=lo(add(H,diff),lo(d,i));
        if constexpr(D)v=lo(v,lo(f,g));
        H=v;
        V open=add(v,splat(8));
        d1=lo(open,add(d,splat(2)));
        i1=lo(open,add(i,splat(2)));
        if constexpr(D){
            V extra=add(v,splat(25));
            d2=lo(extra,add(f,splat(1)));
            i2=lo(extra,add(g,splat(1)));
        }
        _mm256_store_si256((V*)h[t],v);
    };
    for(int s=0;2*s<T;++s){
        auto x=load(aa+16+s);
        step.template operator()<true>(h1,x,load(bb+16+m-s),2*s+1);
        step.template operator()<false>(h0,x,load(bb+15+m-s),2*s+2);
    }
    int price=h[T][16+(k-(T&1))/2];
    if(price==255)return {-1,{}};
    if(price>short_strip::gap(32,D)+short_strip::gap(32-std::abs(k),D)){
        if(!D)return {-1,{}};
        if(!(excluded(ap,n,bp,m,32,price)&&excluded(bp,m,ap,n,33,price))
            &&!marker_test(a,b,price))return {-1,{}};
    }
    string path(T+pl+pr,'=');
    int w=path.size()-pr, i=n, j=m;
    while(i+j>0){
        int u=16+i-((i+j+1)>>1),t=i+j,c=h[t][u];
        if(i&&j){
            int diff=(ap[i-1]!=bp[j-1]);
            if(c==int(h[t-2][u])+4*diff){
                path[--w]=diff?'X':'=';
                --i;--j;continue;
            }
        }
        int l=1;
        for(;;l++){
            int fee=short_strip::gap(l,D);
            if(fee>c||l>std::max(i,j))return {-1,{}};
            int uy=16+i-((t-l+1)>>1);
            if(l<=i&&uy>=l&&int(h[t-l][uy-l])+fee==c){i-=l;w-=l;std::memset(path.data()+w,'D',l);break;}
            if(l<=j&&uy<32&&int(h[t-l][uy])+fee==c){j-=l;w-=l;std::memset(path.data()+w,'I',l);break;}
        }
    }
    path.erase(0,w-pl);
    return {price,std::move(path)};
}
inline Result align(const string& a,const string& b,Costs c){
    if(a.size()>260||b.size()>260||std::abs(int(a.size())-int(b.size()))>=32||c.x!=4||c.o!=6||c.e!=2||(c.dual()&&(c.o2!=24||c.e2!=1)))return {-1,{}};
    return c.dual()?solve<true>(a,b):solve<false>(a,b);
}
}
#endif
