#pragma once
#include <algorithm>
#include <array>
#include <cstring>
#include <string>
#include <vector>
#include <utility>
// Supplemental experiment. This is separate from the measured main driver.
// Exact kernel for contracting periodic strings. A negative score declines.
namespace cycle {
using std::string;
constexpr int inf=100000000, cap=32;
using Cost=std::pair<int,int>; // adjusted price, then actual source consumption
struct Answer{int score=-1;string ops;};
struct Trial{int lower=inf;string ops;};
struct Step{unsigned char del=0,prior=0,kind=0,ext=0;};
inline Cost add(Cost s,int price,int length){
    return {s.first+price,s.second+length};
}
inline Trial run(const string&a,const string&b,bool dual,int p,bool lng){
    int n=a.size(),m=b.size(),e=lng?1:2;
    using Row=std::array<Cost,2*cap>;
    const Cost bad={inf,inf};
    Row h,u,v,c;
    h.fill(bad);u.fill(bad);v.fill(bad);
    std::vector<Step> tr(size_t(m+1)*2*p);
    for(int j=0;j<=m;++j){
        Step* t=tr.data()+size_t(j)*2*p;
        if(j==0){c.fill(bad);c[0]={0,0};}
        else for(int z=0;z<2*p;z++){
            int i=z%p;int pred=i?z-1:z+p-1;
            c[z]=add(h[pred],4*(a[pred%p]!=b[j-1]),1);
            auto start=add(h[z],8+e,0),more=add(u[z],2+e,0);
            if(more<start)t[z].ext=1;
            u[z]=std::min(start,more);
            if(u[z]<c[z])c[z]=u[z],t[z].kind=1;
            if(dual){
                start=add(h[z],25+e,0);more=add(v[z],1+e,0);
                if(more<start)t[z].ext|=2;
                v[z]=std::min(start,more);
                if(v[z]<c[z])c[z]=v[z],t[z].kind=2;
            }
        }
        h=c;
        for(int z=0;z<2*p;z++)if(c[z].first<inf){
            int i=z%p;
            for(int d=1;d<=p;d++){
                if(++i==p)i=0;
                auto emit=[&](int dest,int price,bool longGap){
                    auto s=add(c[z],price,d);
                    if(s<h[dest]){
                        h[dest]=s;t[dest].del=d+(longGap?64:0);t[dest].prior=z;
                    }
                };
                emit(i+(!lng||z>=p?p:0),6+(2-e)*d,false);
                if(lng)emit(i+p,24,true);
            }
        }
    }
    int z=n%p+p,j=m;
    if(h[z].first>=inf)return {};
    int extra=n-h[z].second,lower=h[z].first+e*(n-m);
    if(extra<0||extra%p)return {lower,{}};
    string out;out.reserve(n+m);
    int state=0;
    for(;;){
        auto t=tr.data()+size_t(j)*2*p;
        if(!state){
            int d=t[z].del;
            if(d){
                int l=d&63;
                if(!lng||(d&64))l+=extra,extra=0;
                out.append(l,'D');z=t[z].prior;
            }
            if(!j)break;
            state=t[z].kind;
            if(!state){
                z=z%p?z-1:z+p-1;
                out+=(a[z%p]==b[j-1]?'=':'X');
            }
        }
        if(state){
            out+='I';
            if(!(t[z].ext&state))state=0;
        }
        --j;
    }
    if(extra||z)return {lower,{}};
    std::reverse(out.begin(),out.end());
    return {lower,std::move(out)};
}
inline Answer align(const string&aa,const string&bb,bool dual){
    bool flip=aa.size()<bb.size();
    auto &a=flip?bb:aa,&b=flip?aa:bb;
    if(a.size()==b.size()||a.size()>1000000)return {};
    int p=1,n=a.size(),m=b.size();
    for(;p<=cap && p<n;p++)if(!std::memcmp(a.data(),a.data()+p,n-p))break;
    if(p>cap||p>=n)return {};
    if(size_t(m+1)*size_t(2*p)*sizeof(Step)>4000000ULL)return {};
    Trial l;
    if(dual)l=run(a,b,true,p,true);
    if(l.lower>=2*(n-m)+6){
        auto s=run(a,b,dual,p,false);
        if(s.lower<l.lower||(s.lower==l.lower&&l.ops.empty()))l=std::move(s);
    }
    if(l.ops.empty())return {};
    if(flip){for(auto &x:l.ops){if(x=='D')x='I';else if(x=='I')x='D';}}
    return {l.lower,std::move(l.ops)};
}
}
