#define main previous_suite
#include "test.cpp"
#undef main
#include "dispatcher.hpp"
#include <map>
std::map<std::string,int> counts;
int checks=0;
void compare(const string& a,const string& b,Costs c) {
    Profile trace;
    auto result=dispatch(a,b,c,trace);
    verify(a,b,c,result);
    int expected=reference(a,b,c);
    if(result.score!=expected) {
        std::cerr<<trace.method<<" "<<a<<" "<<b<<" "<<result.score<<" vs "<<expected<<std::endl;
        throw std::logic_error("score");
    }
    counts[trace.method]++;
    ++checks;
}
int main() {
    for(int i=1;i<64;i++)for(int j=1;j<64;j++)for(int d=0;d<2;d++)
        compare(binary(i),binary(j),models[d]);
    std::cout<<"MEASURED exhaustive ordered binary strings of lengths 0..5, both costs "<<checks<<std::endl;
    for(int i=0;i<1500;i++){
        int n=draw(301);
        string a=random_seq(n,i%5==0?5:4);
        string b=i%4==0?random_seq(draw(301)):mutate(a,draw(350));
        if(i%7==1)b.insert(draw(b.size()+1),random_seq(17+draw(3)));
        if(i%8==2)std::swap(a,b);
        compare(a,b,models[i%2]);
    }
    for(int i=0;i<180;i++){
        int n=i<10?260+i:400+draw(812);
        auto a=random_seq(n),b=mutate(a,draw(210));
        if(i%13==0)b.insert(75,string(63+draw(4),'A'));
        if(i%17==0)b=random_seq(n);
        if(i%9==0)a=repeat("GGNAC",n),b=mutate(a,20);
        compare(a,b,models[i%2]);
    }
    for(int i=0;i<84;i++){
        int n=i<10?1695+i:1700+draw(1101);
        auto a=random_seq(n,i%7==0?5:4);
        auto b=mutate(a,(i%6)*7);
        if(i%9==1)b.insert(draw(n/2),"AGACGTTTTTTAGCACACTGC");
        if(i%11==0)b.replace(600,240,random_seq(203));
        if(i%13==0)a=repeat("AAGCTT",n),b=mutate(a,draw(240));
        if(i%7==0)std::swap(a,b);
        compare(a,b,models[i%2]);
    }
    for(auto& [k,v]:counts)std::cout<<"MEASURED "<<k<<" "<<v<<'\n';
    std::cout<<"MEASURED dispatcher scores and CIGARs verified "<<checks<<std::endl;
}
