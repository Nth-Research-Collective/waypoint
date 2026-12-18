#include "long.hpp"
#include "reference.hpp"
#include <fstream>
#include <random>
#include <iostream>
using namespace std;
int main(){
    int hits=0,fail=0;
    auto test=[&]<bool D>(const string&a,const string&b){
        Costs c{4,6,2,D?24:0,D?1:0};
        auto center=rim::guide(a,b);
        rim::Gates g(7,9,128,a.size(),b.size(),c,1);
        g.raw.resize(2*(a.size()+b.size()+1));
        auto u=g,v=g;
        rim::Sweep<int> r(a,b,c,center,16,15);
        auto price=r.run<D,true>(g,2000000000);
        auto f=rim::byte_pilot<D,true>(a,b,c,center,u);
        auto s=rim::byte_pilot<D,false>(a,b,c,center,v);
        if(f.score<0&&s.score<0){fail++;return;}
        if(price!=f.score||price!=s.score||g.cut!=u.cut||g.cut!=v.cut||g.raw!=u.raw||g.raw!=v.raw)
            throw logic_error("pilot mismatch");
        verify(a,b,c,f);hits++;
    };
    mt19937 rng(639);
    auto gen=[&](int n){string a(n,'A');for(auto&x:a)x="ACGTN"[rng()%5];return a;};
    for(int i=0;i<280;i++){
        string a=gen(i<32?i:rng()%2600), b=gen(i<32?31-i:rng()%2600);
        if(i%3==1){
            b=a;
            for(int t=0;t<20&&!b.empty();t++)b[rng()%b.size()]='G';
        }
        if(i%5==0)a.clear();if(i%7==0)b.clear();
        test.operator()<0>(a,b);test.operator()<1>(a,b);
    }
    for(auto name:{"ont-10k-04","ont-10k-14","ont-10k-24","ont-10k-34","ont-10k-44","ont-50k-04","ont-50k-14","ont-50k-24","ont-50k-34","ont-500k-seq05-prefix100k","ont-500k-seq45-prefix100k","sim-100000-15"}){
        ifstream in("data/pairs/"+string(name)+".txt");string a,b;
        if(!(in>>a>>b))throw logic_error("Missing sample");
        test.operator()<0>(a,b);test.operator()<1>(a,b);
    }
    cout<<"MEASURED byte pilot 32-bit agreement "<<hits<<" declined "<<fail<<endl;
#ifdef RIM_VECTOR16
    // Direct partial-vector min_z wrap-guard test for ResidueSweep:
    // active lanes with z < -95 must trigger any_lt_m95 even in narrow/unaligned bands;
    // inactive lanes outside [cur_lo, cur_hi) must never trigger false wrap alarms.
    int minz_checks=0;
    auto check_minz=[&]<bool D>(){
        using RS=rim::ResidueSweep<D>;
        constexpr int S=256, H_ROWS=RS::H_ROWS;
        alignas(32) uint8_t H[H_ROWS*S]{}, prev[H_ROWS*S]{}, pd[S]{}, aa[S]{}, bb[S]{};
        const int base=64;
        auto v0=RS::splat8(0), vx=RS::splat8(4), ve=RS::splat8(2), voe=RS::splat8(8), ve2=RS::splat8(1), voe2=RS::splat8(25);
        int spans[][2]={{-5,-4},{-5,-2},{-13,3},{0,1},{0,5},{3,4},{3,7},{3,16},{15,16},{15,17},{-17,19}};
        for(auto& sp:spans){
            int lo=sp[0], hi=sp[1];
            for(int pos=lo;pos<hi;++pos){
                memset(H,0,sizeof H); memset(prev,0,sizeof prev); memset(pd,0,sizeof pd);
                memset(aa,'A',sizeof aa); memset(bb,'A',sizeof bb);
                // Put z = -100 on active lane `pos` via deletion parent (prev[s + pos - 1] = -100 mod 256)
                prev[S+base+pos-1]=uint8_t(int8_t(-100));
                auto mz=RS::template step_simd_s<false,0>(H+base,prev+base,pd+base,aa+base,bb+base,S,0,lo,hi,v0,vx,ve,voe,ve2,voe2);
                if(!RS::any_lt_m95(mz))throw logic_error("partial-vector min_z missed active wrap");
                ++minz_checks;
            }
            // Put z = -100 ONLY on inactive lanes just outside [lo, hi) inside the same SIMD vector(s)
            memset(H,0,sizeof H); memset(prev,0,sizeof prev); memset(pd,0,sizeof pd);
            memset(aa,'A',sizeof aa); memset(bb,'A',sizeof bb);
            int lo_s=lo&~RS::LMASK, hi_s=(hi+RS::LMASK)&~RS::LMASK;
            for(int pos=lo_s;pos<hi_s;++pos){
                if(pos<lo || pos>=hi) prev[S+base+pos-1]=uint8_t(int8_t(-100));
            }
            auto mz=RS::template step_simd_s<false,0>(H+base,prev+base,pd+base,aa+base,bb+base,S,0,lo,hi,v0,vx,ve,voe,ve2,voe2);
            if(RS::any_lt_m95(mz))throw logic_error("partial-vector min_z false alarm on inactive lane");
            ++minz_checks;
        }
    };
    check_minz.operator()<false>();
    check_minz.operator()<true>();
    cout<<"MEASURED residue partial-vector min_z checks "<<minz_checks<<endl;

    // Direct Theorem 1B directional Gates + fixed_strip_cert<D, 48/64> positive & negative tests:
    int fsc_pos=0, fsc_neg=0;
    auto make_mut=[&](const string& base,double div,int burst){
        string out;
        for(size_t i=0;i<base.size();){
            if(burst>0 && int(i)==int(base.size())/2){
                i+=min<size_t>(burst,base.size()-i);
                burst=0; continue;
            }
            double u=double(rng()%10000)/10000.0;
            if(u<div*0.7){
                char ch="ACGT"[rng()%4];
                if(ch==base[i])ch="CGTA"[rng()%4];
                out.push_back(ch); ++i;
            }else if(u<div*0.85){
                i+=1+(rng()%4);
            }else if(u<div){
                for(int q=0;q<1+int(rng()%4);++q)out.push_back("ACGT"[rng()%4]);
            }else{
                out.push_back(base[i]); ++i;
            }
        }
        return out;
    };
    auto test_fsc=[&]<bool D>(const string& a,const string& b,int expect_mode){
        // expect_mode: 0 = normal (any non-negative score must match exact reference),
        //              1 = forced narrow (-3 required), 2 = corrupted gate (-3 required), 3 = wrap guard (-2/-3 required)
        Costs c=(expect_mode==3)?Costs{20,30,10,D?40:0,D?5:0}:Costs{4,6,2,D?24:0,D?1:0};
        auto center=rim::guide(a,b);
        int T=int(a.size()+b.size());
        rim::Gates g(7,8,64,a.size(),b.size(),c,2);
        g.enable_directional(c);
        if(expect_mode==0 && g.alpha>0){
            long long g_int=1LL*g.mass*c.x;
            int emin=D?min(c.e,c.e2):c.e;
            if(g.alpha>2LL*g.k*emin-g_int)throw logic_error("Theorem 1B alpha exceeds emin bound");
            if(g.alpha>2LL*g.k*(c.o+c.e)-g_int-2LL*g_int*(g.k-1))throw logic_error("Theorem 1B alpha exceeds o+e bound");
        }
        g.raw.resize(2*(T+1));
        rim::Sweep<int> sw(a,b,c,center,16,15);
        int psc=sw.run<D,true>(g,2000000000);
        if(psc<0)return;
        for(int t=1;t<=T;++t)for(int side=0;side<2;++side){
            int u=side?g.r:-g.r;
            int v=g.raw[2*t+side];
            if(v<rim::INF)g.add(center[t]+u,t-center[t]-u,v,side);
        }
        if(!g.build(a,b,center,100000000))return;
        if(expect_mode==2 && g.has_2d){
            for(int r=0;r<int(a.size())/g.L+1;++r)
                for(int d=0;d<g.stride2d;++d){g.VLp[size_t(r)*g.stride2d+d]=1000000000;g.VRp[size_t(r)*g.stride2d+d]=1000000000;}
            for(auto& x:g.needL)x=1000000000;
            for(auto& x:g.needR)x=1000000000;
        }
        int s48=rim::fixed_strip_cert<D,48>(a,b,c,center,g);
        int s64=rim::fixed_strip_cert<D,64>(a,b,c,center,g);
        if(expect_mode==1){
            if(s48!=-3)throw logic_error("fixed_strip_cert<48> failed to reject 120bp indel");
            ++fsc_neg;
        }else if(expect_mode==2){
            if(s48!=-3 || s64!=-3)throw logic_error("fixed_strip_cert failed to reject corrupted gates");
            ++fsc_neg;
        }else if(expect_mode==3){
            if(s48>=0 || s64>=0)throw logic_error("fixed_strip_cert failed wrap guard on inflated costs");
            ++fsc_neg;
        }else{
            if(s48>=0 || s64>=0){
                int ref=reference(a,b,c);
                if(s48>=0 && s48!=ref)throw logic_error("fixed_strip_cert<48> score mismatch");
                if(s64>=0 && s64!=ref)throw logic_error("fixed_strip_cert<64> score mismatch");
                if(s48>=0)++fsc_pos;
                if(s64>=0)++fsc_pos;
            }
        }
    };
    for(int trial=0;trial<20;++trial){
        int len=250+int(rng()%350);
        string a(len,'A');
        for(auto& ch:a)ch="ACGT"[rng()%4];
        double div=(trial%2)?0.12:0.16;
        string b=make_mut(a,div,0);
        test_fsc.operator()<false>(a,b,0);
        test_fsc.operator()<true>(a,b,0);
        if(trial<4){
            test_fsc.operator()<false>(a,b,2);
            test_fsc.operator()<true>(a,b,2);
            test_fsc.operator()<false>(a,b,3);
            test_fsc.operator()<true>(a,b,3);
        }
    }
    // Forced narrow-band negative test: 140-bp deletion in 500-bp identical read (breaks WH=48 band!)
    for(int trial=0;trial<4;++trial){
        string a(500,'A');
        for(auto& ch:a)ch="ACGT"[rng()%4];
        string b=a.substr(0,180)+a.substr(320);
        test_fsc.operator()<false>(a,b,1);
        test_fsc.operator()<true>(a,b,1);
    }
    if(fsc_pos<10 || fsc_neg<20)throw logic_error("insufficient fixed_strip_cert test coverage");
    cout<<"MEASURED Theorem 1B + fixed_strip_cert checks pos="<<fsc_pos<<" neg="<<fsc_neg<<endl;
#endif
}
