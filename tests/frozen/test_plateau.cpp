#include "plateau.hpp"
#include <cassert>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
constexpr int inf=100000000;
// Independent rolling Gotoh DP. Disable exactly the free diagonals in a run
// to price the cheapest alignment that does not use a single one of them.
static int optimum(const string& a,const string& b,bool dual,int start=0,int end=0,int d=0){
    int n=a.size(),m=b.size();
    auto gap=[&](int l){return !l?0:dual?min(6+2*l,24+l):6+2*l;};
    vector<int> h(m+1),ds(m+1,inf),dl(m+1,inf);
    for(int j=0;j<=m;++j)h[j]=gap(j);
    for(int i=1;i<=n;++i){
        int old=h[0],is=inf,il=inf;
        h[0]=gap(i);
        for(int j=1;j<=m;++j){
            ds[j]=min(ds[j]+2,h[j]+8);
            dl[j]=min(dl[j]+1,h[j]+25);
            is=min(is+2,h[j-1]+8);
            il=min(il+1,h[j-1]+25);
            int q=i-j==d&&i>start&&i<=end?inf:(old+(a[i-1]==b[j-1]?0:4));
            old=h[j]; h[j]=min(q,min(is,ds[j]));
            if(dual)h[j]=min(h[j],min(il,dl[j]));
        }
    }
    return h[m];
}
int main(int argc,char** argv){
    unsigned seed=8912332;
    mt19937 rng(seed);
    auto seq=[&](int n,int sigma){string a;for(int i=0;i<n;++i)a+="ACGTN"[rng()%sigma];return a;};
    int checks=0,accepted=0,strict=0,loose=0;
    auto check=[&](string a,string b,int s,int t,int d){
        int n=a.size(),m=b.size();
        assert(d>max(0,n-m)&&d<=s&&s<t&&t<=n&&t-d<=m);
        assert(a.substr(s,t-s)==b.substr(s-d,t-s));
        for(bool dual:{false,true}){
            auto cert=[&](int c){++checks;bool ok=plateau::certify(a.data(),n,b.data(),m,dual,s,t,d,c);accepted+=ok;return ok;};
            int avoid=optimum(a,b,dual,s,t,d),full=optimum(a,b,dual);
            int x=s+rng()%(t-s+1),y=x-d;
            int cut=optimum(a.substr(0,x),b.substr(0,y),dual)+optimum(a.substr(x),b.substr(y),dual);
            assert(cut>=full&&avoid>=full);
            if(cert(cut)){assert(full==cut&&avoid>=cut);strict++;}
            assert(!cert(avoid+1));
            assert(!cert(avoid+int(1+rng()%100)));
            int c=rng()%(avoid+20)+1;
            if(cert(c)){assert(c<=avoid);loose++;}
            if(cert(avoid))assert(cut==full||avoid==full);
        }
    };
    int it=argc>1?atoi(argv[1]):3000;
    for(int u=0;u<it;++u){
        int n=2+rng()%73;
        if(u%20==0)n+=200;
        if(u%157==0)n+=800;
        int d=1+rng()%(n-1),s=d+rng()%(n-d),t=s+1+rng()%(n-s);
        int m=n-d+1+rng()%n,sigma=1+rng()%5;
        string a=seq(n,sigma),b=seq(m,sigma);
        b.replace(s-d,t-s,a,s,t-s);
        check(a,b,s,t,d);
    }
    for(int i=0;i<120;++i){
        int d=3+i%67,k=1+i%39;
        string p=seq(25+i%45,4),q=seq(90+i%21,4),r=seq(20+i%53,4);
        auto a=p+seq(d,4)+q+r,b=p+q+seq(k,4)+r;
        check(a,b,p.size()+d,p.size()+d+q.size(),d);
    }
    cout<<"seed "<<seed<<" pairs "<<it+120<<" certificate calls "<<checks<<" accepted "<<accepted<<" exact split accepts "<<strict<<" random cap accepts "<<loose<<" failures 0\n";
}
