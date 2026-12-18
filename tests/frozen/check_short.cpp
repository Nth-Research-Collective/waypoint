#include "wide.hpp"
#include "reference.hpp"
#include <random>
#include <iostream>
#include <fstream>
#include <stdexcept>
using namespace std;
int main(int argc,char**argv){
    mt19937 rng(12371);
    int tries=0,ok=0,above=0,markers=0,decl=0;
    auto check=[&](const string&a,const string&b,bool dual,bool useTiny,bool needed){
        Costs c{4,6,2,dual?24:0,dual?1:0};
        auto v=(useTiny?tiny::align:wide::align)(a,b,c);
        ++tries;
        if(v.score<0){
            if(needed)throw logic_error("declined");
            ++decl;return;
        }
        auto want=reference(a,b,c);
        if(want!=v.score)throw logic_error("score");
        verify(a,b,c,v);++ok;
        above+=want>=256;
        int k=abs(int(a.size())-int(b.size()));
        int w=dual?256:128;
        markers+=!useTiny&&want>(dual?2*w-k+48:4*w-2*k+12);
    };
    for(int arg=1;arg<argc;arg++){
        ifstream f(argv[arg]);
        string a,b;if(!(f>>a>>b))return 1;
        for(bool d:{true,false})check(a,b,d,max(a.size(),b.size())<=260,true);
    }
    for(int j=0;j<1500;j++){
        int n=j<270?j: j<900?rng()%260:280+rng()%873;
        int q=(j%11?4:5);
        int rate=(j%220)+1;
        string a,b;
        for(int k=0;k<n;k++){
            char x="ACGTN"[rng()%q];a+=x;
            switch(rng()%1000/rate){
            case 0:b+="ACGTN"[rng()%q];break;
            case 1:if(j%4==1)continue;else if(j%4==2){b+="ACGTN"[rng()%q];b+=x;break;}
            default:b+=x;
            }
        }
        if(j%8==0)b+=string(rng()%150,'C');
        if(j%17==0)b=string(n,'A');
        if(j%23==0)a.clear();
        if(j%3==0)swap(a,b);
        bool dual=rng()&1;
        check(a,b,dual,n<=260,false);
    }
    cout<<"MEASURED trials "<<tries<<", accepted and verified "<<ok<<", declined "<<decl<<", cost >=256 "<<above<<", above gap-only exit limit "<<markers<<'\n';
}
