#include "wide.hpp"
#include <array>
#include <random>
#include <iostream>
#include <vector>
#include <cassert>
#include <fstream>
using namespace std;
#if defined(__AVX2__) || defined(__aarch64__)
// Scalar DP on the product of the global alignment graph and one bit
// indicating a visit to either |i-j|=W boundary. Both open states in
// both directions survive crossing, including paths returning later.
struct C{
    int h=1000000,d=1000000,i=1000000,f=1000000,g=1000000;
    void include(C b){
        h=min(h,b.h);d=min(d,b.d);i=min(i,b.i);f=min(f,b.f);g=min(g,b.g);
    }
};
int touch_bounds(const string&a,const string&b,int hiW,int loW,bool dual){
    int n=a.size(),m=b.size();
    using pair_t=array<C,2>;
    vector<pair_t> old(m+1),row(m+1);
    for(int i=0;i<=n;i++){
        for(int j=0;j<=m;j++){
            for(int bit=0;bit<2;bit++){
                C cur;
                if(!i&&!j&&!bit)cur.h=0;
                if(i){
                    C p=old[j][bit];
                    cur.d=min(p.h+8,p.d+2);
                    if(dual)cur.f=min(p.h+25,p.f+1);
                }
                if(j){
                    C q=row[j-1][bit];
                    cur.i=min(q.h+8,q.i+2);
                    if(dual)cur.g=min(q.h+25,q.g+1);
                }
                if(i&&j)cur.h=old[j-1][bit].h+4*(a[i-1]!=b[j-1]);
                cur.h=min({cur.h,cur.d,cur.i,cur.f,cur.g});
                row[j][bit]=cur;
            }
            if(i-j==hiW || i-j==loW){
                row[j][1].include(row[j][0]);
                row[j][0]=C{};
            }
        }
        old.swap(row);
    }
    return old[m][1].h;
}
int touch(const string&a,const string&b,int W,bool dual){
    return touch_bounds(a,b,W,-W,dual);
}
int main(int argc,char**argv){
    mt19937 rnd(438);
    int checked=0,raised=0,larger=0,tight=0;
    auto check=[&](const string&a,const string&b,int W,bool dual){
        int k=abs(int(a.size())-int(b.size()));
        assert(k<W&&W<=int(max(a.size(),b.size())));
        auto gap=[&](int x){return dual?min(24+x,6+2*x):6+2*x;};
        int plain=gap(W)+gap(W-k),external=touch(a,b,W,dual);
        assert(external<1000000);
        if(wide::admitted(a,b,dual,W,external+1)){
            cerr<<a<<" "<<b<<" "<<W<<" "<<dual<<" "<<external<<"\n";
            abort();
        }
        // Also verify forward-boundary certificate when W is 32 or 64 and |k| < W-1!
        if((W==32 || W==64) && k<W-1){
            int ext_inner=touch_bounds(a,b,W-1,-W,dual);
            wide::Markers A,B;bool built=false;int ub=-1;
            int n=int(a.size()),m=int(b.size()),sk=n-m,e=dual?1:2;
            A.build(a,b);B.build(b,a);built=true;
            const int L_pos=(W-1)-sk, L_neg=W+sk;
            const int pos_base=e*L_pos+wide::dual_bonus(dual,L_pos)-4;
            const int neg_base=e*L_neg+wide::dual_bonus(dual,L_neg)-4;
            const int pos_gap=short_strip::gap(L_pos,dual);
            const int neg_gap=short_strip::gap(L_neg,dual);
            int exit_lb=100000000;
            auto on_pos=[&](int i,int,int h_val){exit_lb=min(exit_lb,h_val+max(pos_gap,pos_base+4*int(A.suffix[i])));};
            auto on_neg=[&](int,int j,int h_val){exit_lb=min(exit_lb,h_val+max(neg_gap,neg_base+4*int(B.suffix[j])));};
            if(W==32){
                if(dual) short_strip::solve_edges<true,32,1152>(a,b,on_pos,on_neg,[&](int p){ub=p;return false;});
                else     short_strip::solve_edges<false,32,1152>(a,b,on_pos,on_neg,[&](int p){ub=p;return false;});
            }else{
                if(dual) short_strip::solve_edges<true,64,1152>(a,b,on_pos,on_neg,[&](int p){ub=p;return false;});
                else     short_strip::solve_edges<false,64,1152>(a,b,on_pos,on_neg,[&](int p){ub=p;return false;});
            }
            if(exit_lb>ext_inner){
                cerr<<"EDGE CERT VIOLATION W="<<W<<" dual="<<dual<<" exit_lb="<<exit_lb<<" ext_inner="<<ext_inner<<"\n";
                abort();
            }
            if(dual){
                wide::Markers8M2 A2,B2; A2.build(a,b); B2.build(b,a);
                wide::Markers9M2 A9,B9; A9.build(a,b); B9.build(b,a);
                auto [sc1,lb1]=W==32?wide::verify_dual_score<32,0>(a,b,&A,&B,nullptr,nullptr)
                                    :wide::verify_dual_score<64,0>(a,b,&A,&B,nullptr,nullptr);
                auto [sc2,lb2]=W==32?wide::verify_dual_score<32,1>(a,b,nullptr,nullptr,&A2,&B2)
                                    :wide::verify_dual_score<64,1>(a,b,nullptr,nullptr,&A2,&B2);
                auto [sc9,lb9]=W==32?wide::verify_dual_score<32,2>(a,b,nullptr,nullptr,nullptr,nullptr,0,&A9,&B9)
                                    :wide::verify_dual_score<64,2>(a,b,nullptr,nullptr,nullptr,nullptr,0,&A9,&B9);
                if(sc1!=ub || sc2!=ub || sc9!=ub || lb1>ext_inner || lb2>ext_inner || lb9>ext_inner){
                    cerr<<"SCORE_EDGES/M2/M9 VIOLATION W="<<W<<" ub="<<ub<<" sc1="<<sc1<<" sc2="<<sc2<<" sc9="<<sc9
                        <<" lb1="<<lb1<<" lb2="<<lb2<<" lb9="<<lb9<<" ext="<<ext_inner<<"\n";
                    abort();
                }
                int sh=max(-(W/2-2),min(W/2-2,sk/4));
                if(sh!=0 && (W-1+2*sh)>max(0,sk) && (-W+2*sh)<min(0,sk)){
                    int ext_sh=touch_bounds(a,b,W-1+2*sh,-W+2*sh,true);
                    auto [ss1,sl1]=W==32?wide::verify_dual_score<32,0>(a,b,&A,&B,nullptr,nullptr,sh)
                                        :wide::verify_dual_score<64,0>(a,b,&A,&B,nullptr,nullptr,sh);
                    auto [ss2,sl2]=W==32?wide::verify_dual_score<32,1>(a,b,nullptr,nullptr,&A2,&B2,sh)
                                        :wide::verify_dual_score<64,1>(a,b,nullptr,nullptr,&A2,&B2,sh);
                    auto [ss9,sl9]=W==32?wide::verify_dual_score<32,2>(a,b,nullptr,nullptr,nullptr,nullptr,sh,&A9,&B9)
                                        :wide::verify_dual_score<64,2>(a,b,nullptr,nullptr,nullptr,nullptr,sh,&A9,&B9);
                    if(ss1!=ss2 || ss1!=ss9 || (ext_sh<900000 && (sl1>ext_sh || sl2>ext_sh || sl9>ext_sh))){
                        cerr<<"SHIFTED VIOLATION W="<<W<<" sh="<<sh<<" sl1="<<sl1<<" sl2="<<sl2<<" sl9="<<sl9<<" ext="<<ext_sh<<"\n";
                        abort();
                    }
                }
            }
        }
        ++checked;
        int lo=plain,hi=external;
        while(lo<hi){
            int mid=(lo+hi+1)/2;
            if(wide::admitted(a,b,dual,W,mid))lo=mid;
            else hi=mid-1;
        }
        if(lo>plain)raised++;
        if(lo==external)tight++;
        larger=max(larger,lo-plain);
    };
    for(int t=0;t<1200;t++){
        int W=1+rnd()%70;
        int n=W+rnd()%85,m=n+(int(rnd()%(2*W-1))-W+1);
        string a,b;
        int sigma=1+rnd()%5;
        for(int i=0;i<n;i++)a+="ACGTN"[rnd()%sigma];
        for(int j=0;j<m;j++)b+="ACGTN"[rnd()%sigma];
        if(t%3==0)b=(a+a).substr(0,m);
        if(t%7==0){a=string(n,'A');b=string(m,'T');}
        if(t%4==1)swap(a,b);
        check(a,b,W,false);check(a,b,W,true);
    }
    for(int index=1;index<argc;index++){
        ifstream f(argv[index]);string a,b;if(!(f>>a>>b))return 1;
        check(a,b,64,false);check(a,b,64,true);
        check(a,b,128,false);check(a,b,256,true);
    }
    cout<<"MEASURED independent forced-boundary minima "<<checked<<" violations 0 raised "<<raised<<" maximum gain "<<larger<<" exact-bound ties "<<tight<<'\n';
}
#else
int main(){return 77;}
#endif
