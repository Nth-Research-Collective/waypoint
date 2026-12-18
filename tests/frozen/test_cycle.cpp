#include "cycle.hpp"
#include "reference.hpp"
#include <iostream>
#include <random>
using namespace std;
int main(){
 mt19937 g(771); int total=0,claims=0;
 for(int k=0;k<7001;k++){
  int p=1+g()%((k%20)?6:32),n=2*p+g()%68,m=g()%n;
  string a,b,w;
  for(int j=0;j<p;j++)w.push_back("ACGTN"[g()%5]);
  while(int(a.size())<n)a+=w;a.resize(n);
  for(int j=0;j<m;j++)b+=g()%4==0?"ACGTN"[g()%5]:(k%2?a[g()%n]:a[j]);
  if(!k){a="CCCCCCCCCCAAAAAAAAAACCCCCCCCCCAAAAAAAAAA";b=string(20,'A');}
  for(int d:{0,1})for(int z:{0,1}){
    swap(a,b);auto r=cycle::align(a,b,d);++total;
    Costs c{4,6,2,d?24:0,d};
    if(r.score>=0){
      ++claims;verify(a,b,c,Result{r.score,r.ops});
      if(reference(a,b,c)!=r.score){cerr<<a<<" "<<b<<" "<<d<<"\n";return 2;}
    }
  }
 }
 cout<<"cycle calls "<<total<<" accepted "<<claims<<" declined "<<total-claims<<" failures 0\n";
}
