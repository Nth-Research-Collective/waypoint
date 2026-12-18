#include "reference.hpp"
#include "cuts.hpp"
#include <iostream>
#include <random>
#include <fstream>
using namespace std;
int main(){
 mt19937 eng(66153);int count=0,passes=0,returned=0,offsets=0;
 auto generate=[&](int n,int m){string s;for(int i=0;i<n;i++)s+="ACGTN"[eng()%m];return s;};
 auto run=[&](string a,string b,Costs c){
 int n=a.size(),m=b.size();
 int best=reference(a,b,c);
 if(n>m){swap(n,m);swap(a,b);}
 int r=eng()%30;bool low=r%3==0&&best>0;
 int cap=low?best-1:best+r;
 string ops;
 auto z=(c.dual()?cuts::directed<true>:cuts::directed<false>)(a.data(),n,b.data(),m,cap,ops);
 if(z>=0){verify(a,b,c,{z,ops});if(low||z!=best)throw logic_error("directed score");passes++;}
 else if(!low && n<=125&&m<=125)throw logic_error("unnecessary rejection");
 if(!c.dual()){
    string trial;
    int p=cuts::short_offsets(a.data(),n,b.data(),m,cap,trial);
    if(p>=0){verify(a,b,c,{p,trial});if(low||p!=best)throw logic_error("compact score");offsets++;}
    else if(!low && n<=125&&m<=125)throw logic_error("unnecessary compact rejection");
 }
 if(!(count%5)||n>=700){
   if(count&1){swap(a,b);swap(n,m);}
   cuts::Stat stats;
   auto exact=[&](int i,int l,int j,int k){return Result{-1,{}};};
   auto res=cuts::solve(a,b,c,stats,exact);
   if(res.score>=0){verify(a,b,c,res);if(res.score!=best)throw logic_error("bad cut result");returned++;}
 }
 count++;
 };
 for(int t=0;t<4400;t++){
   int n=eng()%88,m=eng()%88;
   string a=generate(n,5),b=generate(m,5);
   if(t%2==0){b=a;if(m>n)b.insert(eng()%(n+1),generate(m-n,5));else b.erase(0,n-m);
    for(int i=0;i<m;i++)if(eng()%8==0)b[i]="ACGTN"[eng()%5];}
   run(a,b,Costs{4,6,2,0,0});run(a,b,Costs{4,6,2,24,1});
 }
 for(int t=0;t<36;t++){
   int n=700+eng()%300;
   string a=generate(n,5),b=a;b.insert(n/2,generate(eng()%210,3));
   if(t%4==0)b[0]='A';
   if(t%5==0)b.back()='G';
   if(t%3)for(char& v:b)if(eng()%100==0)v="ACGTN"[eng()%5];
   run(a,b,Costs{4,6,2,0,0});run(a,b,Costs{4,6,2,24,1});
 }
 for(int t=0;t<37;t++){
    int n=100+eng()%280;
    auto a=generate(n,4),b=a;
    b.insert(eng()%(n+1),generate(100+eng()%1400,4));
    for(int j=0;j<25;j++)b[eng()%b.size()]="ACGT"[eng()%4];
    run(a,b,Costs{4,6,2,0,0});
 }
 // Regression test for K=11 compact-table key order (catches any bit-reversal mismatch
 // between a-seeding and b-scanning, e.g. BMI2 pext vs big-endian rolling hash).
 int k11_reg=0,k11_hifi_ok=0;
 auto exact_ref=[](const string& aa,const string& bb,Costs c){
   return [&aa,&bb,c](int i,int l,int j,int k)->Result{
     string sa=aa.substr(i,l),sb=bb.substr(j,k);
     // Use exact reference score via simple/directed/reference fallback
     int sc=reference(sa,sb,c);
     string ops;
     int z=(c.dual()?cuts::directed<true>:cuts::directed<false>)(
       sa.size()<=sb.size()?sa.data():sb.data(),min(sa.size(),sb.size()),
       sa.size()<=sb.size()?sb.data():sa.data(),max(sa.size(),sb.size()),sc+10,ops);
     if(z<0)return {-1,{}};
     if(sa.size()>sb.size())for(char& ch:ops)if(ch=='D'||ch=='I')ch^=('D'^'I');
     return {z,std::move(ops)};
   };
 };
 for(int t=0;t<20;t++){
   // Craft a short pair containing repeated reversal-palindromic 11-mer blocks (blocks 10, 20, 30)
   // plus non-palindromic 11-mer anchors that must match in order (caught by the anchor-count guard).
   string pal="ACGTA"; pal+=char("ACGT"[t&3]); pal+="ATGCA"; // 11-mer, pal == rev(pal)
   string a,b;
   for(int blk=0;blk<40;blk++){
     string w=generate(11,4);
     if(blk==10||blk==20||blk==30)w=pal;
     a+=w;
     if(blk==15){
       // Insert a 12-bp detour before block 15 in b, and mutate block 20 below
       b+=generate(12,4)+w;
     }else if(blk==20){
       string m1=w; m1[5]="ACGT"[((m1[5]>>1)+1)&3]; b+=m1;
     }else if(blk==25){
       // Delete 12 bp to bring diagonal back
       b+=w.substr(0,11);
       if(b.size()>12)b.erase(b.size()-12,12);
     }else{
       b+=w;
     }
   }
   for(Costs c : {Costs{4,6,2,0,0},Costs{4,6,2,24,1}}){
     int best=reference(a,b,c);
     cuts::Stat stats;
     auto res=cuts::solve<decltype(exact_ref(a,b,c)),11,true>(a,b,c,stats,exact_ref(a,b,c));
     if(res.score>=0){
       verify(a,b,c,res);
       if(res.score!=best)throw logic_error("k11 palindrome regression score mismatch");
     }
     if(stats.anchors<25)throw logic_error("k11 anchor loss (possible key-order bug)");
     k11_reg++;
   }
 }
 // Also verify cuts::solve<...,11> actually accepts ordinary 1.5 kbp HiFi-like pairs (1% div)
 for(int t=0;t<12;t++){
   string a=generate(1500,4),b=a;
   for(int i=0;i<1500;i++)if(eng()%100==0)b[i]="ACGT"[((b[i]>>1)+1)&3];
   for(Costs c : {Costs{4,6,2,0,0},Costs{4,6,2,24,1}}){
     int best=reference(a,b,c);
     cuts::Stat stats;
     auto no_sub=[](int,int,int,int)->Result{return {-1,{}};};
     auto res=cuts::solve<decltype(no_sub),11,true>(a,b,c,stats,no_sub);
     if(res.score<0)throw logic_error("k11 failed on 1.5 kbp 1% div pair (possible key-order bug)");
     verify(a,b,c,res);
     if(res.score!=best)throw logic_error("k11 1.5 kbp score mismatch");
     k11_hifi_ok++;
   }
 }
 cout<<"MEASURED compact checks "<<offsets<<endl;
 cout<<"MEASURED seed 66153"<<endl;
 cout<<"MEASURED directional checks "<<count<<" accepted "<<passes<<" cut paths "<<returned<<endl;
 cout<<"MEASURED k11_key_order_regression "<<k11_reg<<" hifi_1500_cuts "<<k11_hifi_ok<<endl;
}
