#include <iostream>
#include <random>
#include "long.hpp"
namespace oldhit {
using namespace std;
using rim::word;
using rim::code;
struct Gates{
    // Bucket the two inner rims by tile. The maximum intercept is shared
    // across all valid re-entry vertices in a tile.
    struct Sink {int i,j; long long val;};
    vector<Sink> sinks[2];
    int r,k,L,n,m,x,O,mass;
    int sh;
    vector<int> raw;
    vector<int> need,needL,needR,cut,rebate;
    vector<int32_t> VL,VR;
    long long visits=0;
    Gates(int r,int k,int L,int n,int m,Costs c,int mass):r(r),k(k),L(L),n(n),m(m),x(c.x),O(max(c.o,c.o2)),mass(mass),sh((L&(L-1))?-1:__builtin_ctz(unsigned(L))){}
    void add(int i,int j,int price,int side){
        long long u=2LL*k*(price+O)-1LL*mass*x*(i+j)+2*mass*x*(k-1);
        auto& v=sinks[side];
        if(sh>=0)i>>=sh,j>>=sh;else i/=L,j/=L;
        if(v.empty()||v.back().i!=i||v.back().j!=j)v.push_back({i,j,u});
        else v.back().val=max(v.back().val,u);
    }
    bool build(const string& a,const string& b,const vector<int>& center,long long limit){
        int N=n/L+1,M=m/L+1;
        using I=long long;
        const I neg=-(1LL<<60);
        vector<I> dpL(M,neg),dpR(M,neg),bothL(N+M,neg),bothR(N+M,neg);
        const bool store2d=(sh>=0 && size_t(N)*size_t(M)<=500000);
        if(store2d){VL.assign(size_t(N)*M,-1000000000);VR.assign(size_t(N)*M,-1000000000);}
        int bits=min(2*k,18);
        vector<int> head(1<<bits,-1),nxt(m);
        unsigned mask=(1u<<bits)-1;
        unsigned h=0;
        for(int j=0;j<m;j++){
            h=((h<<2)|code(b[j]))&mask;
            if(j+1<k)continue;
            int p=j-k+1;
            nxt[p]=head[h];head[h]=p;
        }
        vector<int> count(M);
        int below=n+m,above=n+m,colL=M,colR=M-1;
        unsigned hv=0;
        for(int i=n-1;i>=max(0,n-k+1);i--)hv=(hv>>2)|(code(a[i])<<(2*k-2));
        int tile_shift=max(0,sh);
        for(int row=N-1;row>=0;row--){
            while(!sinks[0].empty()&&sinks[0].back().i==row){
                auto z=sinks[0].back();sinks[0].pop_back();
                dpL[z.j]=max(dpL[z.j],z.val);
            }
            while(!sinks[1].empty()&&sinks[1].back().i==row){
                auto z=sinks[1].back();sinks[1].pop_back();
                dpR[z.j]=max(dpR[z.j],z.val);
            }
            for(int i=min(n-k,(row+1)*L-1);i>=row*L;i--){
                hv=(hv>>2)|(code(a[i])<<(2*k-2));
                while(below>=0&&center[below]>=i-r)--below;
                while(above>=0&&center[above]>i+r)--above;
                int left=below+1-i;
                unsigned span=above-below-1;
                auto emit=[&](unsigned key,int gain){
                    for(int j=head[key&mask];j>=0;j=nxt[j]){
                        if(++visits>limit)return false;
                        if(2*k>bits && word(b,j,k)!=key)continue;
                        int c=sh<0?j/L:j>>tile_shift;
                        count[c]+=gain*(unsigned(j-left)>span);
                    }
                    return true;
                };
                if(!emit(hv,mass))return false;
                if(mass==2)for(int bit=0;bit<2*k;bit+=2)
                    for(unsigned d=1;d<=3;d++)if(!emit(hv^(d<<bit),1))return false;
            }
            int i_min=row*L, i_max=min(n,(row+1)*L-1);
            while(colL>0 && i_min-center[i_min+min(m,colL*L-1)]<=-r)colL--;
            while(colR>=0 && i_max-center[i_max+colR*L]<r)colR--;
            I rightL=neg;
            for(int j=M-1;j>=colL;j--){
                rightL=dpL[j]=max(rightL,dpL[j])+I(2*x)*min(mass*L,count[j]);
                if(store2d)VL[size_t(row)*M+j]=rightL<-900000000?-1000000000:int32_t(rightL);
                bothL[row+j]=max(bothL[row+j],rightL);
            }
            for(int j=colL-1;j>=0;j--)dpL[j]=neg;
            I rightR=neg;
            for(int j=colR;j>=0;j--){
                rightR=dpR[j]=max(rightR,dpR[j])+I(2*x)*min(mass*L,count[j]);
                if(store2d)VR[size_t(row)*M+j]=rightR<-900000000?-1000000000:int32_t(rightR);
                bothR[row+j]=max(bothR[row+j],rightR);
            }
            for(int j=colR+1;j<M;j++)dpR[j]=neg;
            for(int j=0;j<M;j++)count[j]=0;
        }
        rebate.resize(L);
        for(int u=0;u<L;u++)rebate[u]=(L-1-u)*mass*x/(2*k);
        need.resize(N+M);needL.resize(N+M);needR.resize(N+M);
        for(int i=0;i<N+M;i++){
            I vL=max(bothL[i],i?bothL[i-1]:neg);
            I vR=max(bothR[i],i?bothR[i-1]:neg);
            needL[i]=int(max<I>(0,(vL+I(mass)*x*((i+1)*L-1)+2*k-1)/(2*k)));
            needR[i]=int(max<I>(0,(vR+I(mass)*x*((i+1)*L-1)+2*k-1)/(2*k)));
            need[i]=max(needL[i],needR[i]);
        }
        return true;
    }
};

}
using namespace std;
int main(){
 mt19937 eng(753);
 for(int trial=0;trial<200;trial++){
 int n=eng()%900,m=eng()%1100,r=eng()%41;
 int sig=trial%4+1;
 string a(n,'A'),b(m,'C');
 for(auto& c:a)c="ACGT"[eng()%sig];
 for(auto& c:b)c="ACGT"[eng()%sig];
 auto center=rim::guide(a,b);
 for(int k:{8,9})for(int cap:{100000000,500}){
 oldhit::Gates old(r,k,64,n,m,Costs{4,6,2,24,1},2);
 rim::Gates cur(r,k,64,n,m,Costs{4,6,2,24,1},2);
 for(int t=0;t<=n+m;t+=1+eng()%3){
 int x=center[t],v=eng()%1200;
 old.add(x,t-x,v,t&1);cur.add(x,t-x,v,t&1);
 }
 auto o=old.build(a,b,center,cap);
 auto c=cur.build(a,b,center,cap);
 assert(o==c);if(c)assert(old.need==cur.need && old.needL==cur.needL && old.needR==cur.needR && old.visits==cur.visits);
 }
 }
 cerr<<"MEASURED 800 grouped Hamming-neighbor tile comparisons passed\n";
}
