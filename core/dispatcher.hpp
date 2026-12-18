#pragma once
#include "long.hpp"
#include "cuts.hpp"
#include "tiny.hpp"
#include "wide.hpp"
#include "cycle.hpp"
#if defined(__AVX2__)
#include "nano.hpp"
#endif

#include <ctime>
extern "C" {
void* make_wfa(int,int,int,int,int);
int run_wfa(void*,const char*,int,const char*,int,char**,int*);
void free_wfa(void*);
}
struct Profile {
    rim::Stats st;
    cuts::Stat cs;
    const char* method="trivial";
    int sub=0;
};
[[gnu::noinline]] inline int run_dispatch_micro24(const std::string& a,const std::string& b,bool dual,std::string& ops){
    cuts::MicroT<24> micro;
    return micro.run(a.data(),int(a.size()),b.data(),int(b.size()),dual,ops,48,true);
}
[[gnu::noinline]] inline int run_dispatch_micro42(const std::string& a,const std::string& b,bool dual,std::string& ops){
    cuts::MicroT<42> micro;
    return micro.run(a.data(),int(a.size()),b.data(),int(b.size()),dual,ops,84);
}
[[gnu::noinline]] inline Result waypoint_fallback(const std::string& a,const std::string& b,Costs c,Profile& profile){
    const int scale=(c.dual()||((c.x|c.o|c.e)&1))?1:2;
    void* wf=make_wfa(c.x/scale,c.o/scale,c.e/scale,c.o2,c.e2);
    char* data;int len;
    int sc=run_wfa(wf,a.data(),int(a.size()),b.data(),int(b.size()),&data,&len);
    if(sc<0){free_wfa(wf);throw std::runtime_error("WFA2 fallback");}
    Result r{sc*scale,std::string(data,len)};
    std::replace(r.ops.begin(),r.ops.end(),'M','=');
    free_wfa(wf);
    profile.method=(scale==2)?"bi2":"bi";
    return r;
}
inline int exact_period(const std::string& s){
    const int n=int(s.size());
    if(n<40)return 0;
    const char* d=s.data();
    const int pre=std::min(n,128);
    for(int p=1;p<=32 && p<pre;++p){
        if(!std::memcmp(d,d+p,pre-p) && !std::memcmp(d,d+p,n-p))return p;
    }
    return 0;
}
[[gnu::noinline]] inline Result run_cuts_chain(const std::string& a,const std::string& b,Costs c,Profile& profile,cuts::Stat& st){
    const int size=int(std::max(a.size(),b.size()));
    auto sub_fn=[&](int i,int n1,int j,int m1){
        ++profile.sub;
        if(std::max(n1,m1)<=3150){
            auto r=wide::align(a.substr(i,n1),b.substr(j,m1),c);
            if(r.score>=0)return r;
        }
        rim::Stats trial;
        bool sub_cache=(n1+m1>=1500 && n1+m1<100000);
        return (c.dual()?rim::attempt<true>:rim::attempt<false>)(a.substr(i,n1),b.substr(j,m1),c,10,0,0,trial,1800000000,sub_cache);
    };
#if defined(__AVX2__) && defined(__BMI2__)
    return (!c.dual() && size>=6500 && size<=60000)
        ?cuts::solve<decltype(sub_fn),12,true>(a,b,c,st,sub_fn)
        :(size>=20000)
            ?cuts::solve<decltype(sub_fn),13,true>(a,b,c,st,sub_fn)
            :cuts::solve<decltype(sub_fn),11,true>(a,b,c,st,sub_fn);
#else
    return (size>=20000)
        ?cuts::solve<decltype(sub_fn),13,true>(a,b,c,st,sub_fn)
        :cuts::solve<decltype(sub_fn),11,true>(a,b,c,st,sub_fn);
#endif
}
[[gnu::noinline]] inline Result run_plateau_split(const std::string& a,const std::string& b,Costs c,Profile& profile){
    const int si=profile.cs.split_a, sj=profile.cs.split_b, table=profile.cs.split_score;
    auto half=[&](int l,int n1,int t,int m1,int cap)->Result{
        std::string out;
        int z=cuts::simple(a.data()+l,n1,b.data()+t,m1,c.dual(),out);
        if(z>=0)return {z,std::move(out)};
        int residual=cap-cuts::gap(std::abs(n1-m1),c.dual());
        if(residual>=0 && 1LL*(residual+1)*(std::abs(n1-m1)+1+residual/2)<=12LL*(n1+m1)){
            z=cuts::bridge(a.data()+l,n1,b.data()+t,m1,c.dual(),cap,out);
            if(z>=0)return {z,std::move(out)};
        }
        std::string x=a.substr(l,n1), y=b.substr(t,m1);
        cuts::Stat sub{};
        auto r=run_cuts_chain(x,y,c,profile,sub);
        if(r.score>=0)return r;
        if(std::max(n1,m1)<=wide::MAX_N && std::abs(n1-m1)<=(c.dual()?96:248)){
            auto w=wide::align(x,y,c);
            if(w.score>=0)return w;
        }
        rim::Stats st{};
        bool sub_cache=(n1+m1>=1500 && n1+m1<100000);
        return (c.dual()?rim::attempt<true>:rim::attempt<false>)(x,y,c,10,0,0,st,1800000000,sub_cache);
    };
    auto left=half(0,si,0,sj,table);
    if(left.score<0)return {-1,{}};
    auto right=half(si,int(a.size())-si,sj,int(b.size())-sj,profile.cs.pilot-table);
    if(right.score<0)return {-1,{}};
    left.score+=right.score;
    left.ops+=right.ops;
    return left;
}
[[gnu::noinline, gnu::hot]] inline Result dispatchFull(const std::string& a,const std::string& b,Costs c,Profile& profile){
    const int n=a.size(),m=b.size(),size=std::max(n,m);
    if(c.x==4&&c.o==6&&c.e==2&&(!c.dual()||(c.o2==24&&c.e2==1))){
        std::string ops;
        if(size<=3000||!n||!m||(std::abs(n-m)<=32 && (cuts::left(a.data(),b.data(),std::min(64,std::min(n,m)))>=16 || (n>=16 && m>=16 && !std::memcmp(a.data()+n-16,b.data()+m-16,16))))){
            int sc=cuts::simple(a.data(),n,b.data(),m,c.dual(),ops);
            if(sc>=0)return {sc,std::move(ops)};
        }
        if(std::abs(n-m)<16){
            if(size<=260){
                if(cuts::left(a.data(),b.data(),std::min(n,m))>=12
                   || (n>=12 && m>=12 && !std::memcmp(a.data()+n-12,b.data()+m-12,12))){
                    int sc=run_dispatch_micro24(a,b,c.dual(),ops);
                    if(sc>=0){profile.method="micro";return {sc,std::move(ops)};}
                }
            }else if((size<=2500 && (cuts::left(a.data(),b.data(),24)==24
                                     || (n>=24 && m>=24 && !std::memcmp(a.data()+n-24,b.data()+m-24,24))))
                    || (size<=30000 && (cuts::left(a.data(),b.data(),256)==256
                                        || (n>=256 && m>=256 && !std::memcmp(a.data()+n-256,b.data()+m-256,256))))){
                int sc=run_dispatch_micro42(a,b,c.dual(),ops);
                if(sc>=0){profile.method="micro";return {sc,std::move(ops)};}
            }
        }
        if(size<=260){
            auto x=wide::align(a,b,c);
            if(x.score>=0){profile.method="wide";return x;}
        }
        int probe_hits=16;
        if(size>=1153 && size<=3000 && std::abs(n-m)<80){
            // Fast 16-probe local 7-mer hit count (~1.0 us) to route dispatch order cleanly.
            // Dispatch order never affects exactness; every route is exact.
            probe_hits=0;
            const char *ad=a.data(), *bd=b.data();
            for(int t=1;t<=16;++t){
                int i=(t*(n-7))/17;
                unsigned key=0;
                for(int u=0;u<7;++u)key=(key<<2)|((unsigned(ad[i+u])>>1)&3);
                int jc=(i*m)/std::max(1,n);
                int j0=std::max(0,jc-48), j1=std::min(m,jc+55);
                unsigned h=0;
                bool found=false;
                for(int j=j0;j<j1;++j){
                    h=((h<<2)|((unsigned(bd[j])>>1)&3))&16383u;
                    if(j-j0>=6 && h==key){found=true;break;}
                }
                probe_hits+=found;
            }
        }
        auto run_cuts=[&]()->Result{
            profile.cs.allow_split=true;
            return run_cuts_chain(a,b,c,profile,profile.cs);
        };
        bool tried_cuts=false;
        if((size>=1153 && (size>3000 || std::abs(n-m)>=80 || probe_hits>=11 || (size>=1500 && probe_hits>=7)))
           || (size>=600 && std::abs(n-m)>=80)){
            tried_cuts=true;
            Result result=run_cuts();
            if(result.score>=0){profile.method="cuts";return result;}
            if(profile.cs.split_a){
                Result sp=run_plateau_split(a,b,c,profile);
                if(sp.score>=0){profile.method="plateau";return sp;}
            }
        }
        if(size>260 && size<=(c.dual()?(probe_hits>=9?1650:1152):(probe_hits>=8?2550:2000))){ auto x=wide::align(a,b,c); if(x.score>=0){profile.method="wide";return x;} }
        if(!tried_cuts && size>=600 && probe_hits>=4){
            tried_cuts=true;
            Result result=run_cuts();
            if(result.score>=0){profile.method="cuts";return result;}
            if(profile.cs.split_a){
                Result sp=run_plateau_split(a,b,c,profile);
                if(sp.score>=0){profile.method="plateau";return sp;}
            }
        }
        if(tried_cuts && profile.cs.anchors<std::max(8,n/80)){
            if(std::abs(n-m)<=48 && size<=65533){
                std::string dops;
                int dsc=cuts::directed_repeat(a.data(),n,b.data(),m,c.dual(),160,dops);
                if(dsc>=0){profile.method="directed";return {dsc,std::move(dops)};}
            }
            int pa=exact_period(a), pb=exact_period(b);
            if(pa||pb){
                int p_per=(n>m)?pa:pb;
                int ub=-1;
#ifdef RIM_VECTOR16
                if(n!=m && size<=65533){
                    int T=n+m;
                    std::vector<int> lin(T+1);
                    for(int t=0;t<=T;++t)lin[t]=int((int64_t(t)*n)/T);
                    rim::Gates dummy(7,9,128,n,m,c,1);
                    auto pr=(c.dual()?rim::byte_pilot<true,false>:rim::byte_pilot<false,false>)(a,b,c,lin,dummy,nullptr);
                    if(pr.score>=0)ub=pr.score;
                }
#endif
                // Compare structural work: cycle O(p^2 * min(n,m)) vs directed O(res * (diff + res)).
                int diff_nm=std::abs(n-m), e_dir=c.dual()?1:2;
                int res_ub=(ub>=0)?std::max(1,ub-diff_nm*e_dir):1000000;
                bool try_dir_first=(n!=m && size<=65533 && ub>=0 && p_per>0 &&
                    1LL*res_ub*(diff_nm+res_ub)<3LL*p_per*p_per*std::min(n,m));
                if(try_dir_first){
                    std::string dops;
                    int dsc=cuts::directed_exact_cap(a.data(),n,b.data(),m,c.dual(),ub,dops);
                    if(dsc>=0){profile.method="directed";return {dsc,std::move(dops)};}
                }
                auto cy=cycle::align(a,b,c.dual());
                if(cy.score>=0){profile.method="cycle";return {cy.score,std::move(cy.ops)};}
                if(!try_dir_first && n!=m && size<=65533){
                    std::string dops;
                    int dsc=(ub>=0)
                        ?cuts::directed_exact_cap(a.data(),n,b.data(),m,c.dual(),ub,dops)
                        :cuts::directed_repeat(a.data(),n,b.data(),m,c.dual(),1360,dops);
                    if(dsc>=0){profile.method="directed";return {dsc,std::move(dops)};}
                }
                return waypoint_fallback(a,b,c,profile);
            }
        }
    }
    auto& st=profile.st;
    // Store pilot witness via checkpointed byte_pilot (~47 KiB at T=100k) for
    // single-affine >=24k so held.ops stays available with peak RSS below BiWFA.
    bool cache=n+m>=2000&&n+m<300000&&(n+m<100000||c.dual());
    Result r=(c.dual()?rim::attempt<true>:rim::attempt<false>)(a,b,c,10,0,0,st,1800000000,cache);
    profile.method="sweep";
    if(!st.pass)return waypoint_fallback(a,b,c,profile);
    return r;
}

// Keep the ungapped lower-bound test independent of the work buffers for
// larger alignments. The public CLI validates both supported price tuples.
[[gnu::always_inline]] inline Result dispatch(const std::string& a,const std::string& b,Costs c,Profile& p){
#if defined(__AVX2__)
    if(a.size()<=260 && b.size()<=260 && std::max(a.size(),b.size())>40){
        auto r=nano::align(a,b,c);
        if(r.score>=0){p.method="nano";return r;}
    }
#endif
    if(a.size()==b.size()&&a.size()<=1700){
        int hit[4],num=0,n=a.size();
        for(int j=0;j<n;j++)if(a[j]!=b[j]){
            if(num==4)return dispatchFull(a,b,c,p);
            hit[num++]=j;
        }
        std::string path(a);
        std::fill(path.begin(),path.end(),'=');
        for(int j=0;j<num;j++)path[hit[j]]='X';
        return {4*num,std::move(path)};
    }
    return dispatchFull(a,b,c,p);
}
