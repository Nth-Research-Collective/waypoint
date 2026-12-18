#pragma once
// Content-sampled disjoint witnesses. Gate both strings with an identical
// predicate on the first two bytes. A literal occurrence necessarily passes.
namespace sieve {
template<int K,class InitCh,class Push>
[[gnu::noinline]] int discover(const std::string& a,const std::string& b,int nb,uint8_t* base_p,size_t off_marks,InitCh init_ch,Push push){
    const int n=a.size(),m=b.size();
    static_assert(K>=8&&K<=16);
    struct Mark {uint16_t ref,pos;};
    auto raw=(unsigned*)base_p;
    if(!raw)return 0;
    auto marks=(Mark*)(base_p+off_marks);
    std::memset(raw,0,size_t(nb)*4u);
    auto key=[](const char* s){
        uint64_t a,b;
        std::memcpy(&a,s,8);std::memcpy(&b,s+K-8,8);
        return unsigned((((a*0x9e3779b185ebca87ull)^b)*0xc2b2ae3d27d4eb4full)>>32);
    };
    auto mask=[](const char* s,int rem){
        unsigned x;
        if(rem>=32){
            auto p=_mm256_loadu_si256((const __m256i*)s);
            auto q=_mm256_loadu_si256((const __m256i*)(s+1));
            
            auto u=_mm256_xor_si256(p,q);
            u=_mm256_and_si256(u,_mm256_set1_epi8(6));
            x=(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(u,_mm256_set1_epi8(2)));
        }else{
            x=0;
            for(int j=0;j<rem;j++)if(((s[j]^s[j+1])&6)==2)x|=1u<<j;
        }
        return x;
    };
    int after=0,cnt=0;
    marks[0]={0,0}; // dummy bucket for empty slots
    for(int i=0;i<=n-K;i+=32){
        unsigned v=mask(a.data()+i,n-K-i+1);
        if(after>i)v&=~0u<<(after-i);
        while(v){
            int t=__builtin_ctz(v),s=i+t;
            unsigned k=key(a.data()+s);
            auto& slot=raw[k&(nb-1)];
            marks[uint16_t(slot)].pos=65535;
            marks[++cnt]={uint16_t(s),0};
            slot=(k&0xffff0000u)|unsigned(cnt);
            after=s+K;v&=unsigned(0xffffffffULL<<(t+K));
        }
    }
    for(int j=0;j<=m-K;j+=32){
        unsigned v=mask(b.data()+j,m-K-j+1);
        while(v){
            int s=j+__builtin_ctz(v);v&=v-1;
            unsigned k=key(b.data()+s),slot=raw[k&(nb-1)];
            if(((slot^k)>>16)||!slot)continue;
            auto &w=marks[uint16_t(slot)];
            // A tag collision can suppress a seed. Check all bytes before use.
            if(!std::memcmp(a.data()+w.ref,b.data()+s,K))
                w.pos=w.pos?65535:uint16_t(s+1);
        }
    }
    init_ch();
    for(int i=1;i<=cnt;i++)if(marks[i].pos!=65535)push(marks[i].ref,marks[i].pos);
    return cnt;
}
}
