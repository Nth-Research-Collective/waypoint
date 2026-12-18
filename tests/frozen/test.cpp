// Differential tests for the pruning kernel itself, with no BiWFA substitution.
// Build as C++20. A declined kernel attempt counts as a skip, never as a match.
#include "long.hpp"
#include "reference.hpp"
#include <array>
#include <iostream>
#include <random>

namespace {
using std::string;
constexpr unsigned seed=0x4d52494d;
std::mt19937 rng(seed);
int draw(int bound){return int(rng()%unsigned(bound));}
std::array<Costs,5> models{{
    {4,6,2,0,0},{4,6,2,24,1},{3,5,1,0,0},{5,8,3,15,1},{1,0,2,0,0}
}};
int tested=0,skips=0,single=0,dual=0,exact=0,near=0,automatic=0;
int above512=0,above1024=0,improved=0,big_improved=0,max_rad=0;

void check(const string& a,const string& b,Costs c,int r=10,int k=0,int L=0){
    try {
        rim::Stats st;
        Result z=c.dual()?rim::attempt<true>(a,b,c,r,k,L,st)
                         :rim::attempt<false>(a,b,c,r,k,L,st);
        if(z.score<0){++skips;return;}
        if(!st.pass)throw std::runtime_error("inconsistent kernel status");
        verify(a,b,c,z);
        int want=reference(a,b,c);
        if(z.score!=want)
            throw std::runtime_error("observed "+std::to_string(z.score)+
                                     " instead of "+std::to_string(want));
        ++tested;
        (c.dual()?dual:single)++;
        if(st.mass==1)++exact;
        else if(st.mass==2)++near;
        else throw std::runtime_error("unknown window mode");
        automatic+=k==0;
        above512+=a.size()+b.size()>512;
        above1024+=a.size()+b.size()>1024;
        improved+=st.pilot>want;
        big_improved+=(a.size()+b.size()>1024 && st.pilot>want);
        max_rad=std::max(max_rad,st.peak_radius);
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<" after "<<tested<<" checks, "
                 <<"costs "<<c.x<<' '<<c.o<<' '<<c.e<<' '<<c.o2<<' '<<c.e2
                 <<", r,k,L "<<r<<' '<<k<<' '<<L<<"\n"<<a<<"\n"<<b<<'\n';
        throw;
    }
}
string binary(int v){
    string s;
    while(v>1){s+="AC"[v&1];v/=2;}
    return s;
}
string random_seq(int len,int alphabet=4){
    string s(len,'A');
    for(auto& c:s)c="ACGTN"[draw(alphabet)];
    return s;
}
string repeat(const string& motif,int len){
    string s;
    while(int(s.size())<len)s+=motif;
    s.resize(len);
    return s;
}
string mutate(const string& a,int per1000){
    string b;
    for(char c:a){
        if(draw(1000)>=per1000)b+=c;
        else switch(draw(4)){
            case 0: break;
            case 1: b+=random_seq(1);b+=c;break;
            default: b+="ACGT"[draw(4)];break;
        }
    }
    return b;
}
void report(const char* group,int start){
    std::cout<<"MEASURED "<<group<<" checks="<<tested-start<<std::endl;
}
}

int main(){
    std::cout<<"MEASURED mt19937 seed="<<seed<<std::endl;
    // All ordered pairs of binary strings through length four, including empty.
    for(int i=1;i<32;i++)for(int j=1;j<32;j++)for(int d=0;d<2;d++)
        check(binary(i),binary(j),models[d],2,3,4);
    report("exhaustive",0);
    int start=tested;
    for(int i=0;i<6000;i++){
        int n=draw(157);
        string a=random_seq(n,i%17?4:5),b;
        switch(i%6){
            case 0: b=random_seq(draw(173));break;
            case 1: b=mutate(a,10+draw(150));break;
            case 2: b=mutate(a,200+draw(530));break;
            case 3: b=a;b.insert(draw(n+1),random_seq(1+draw(127)));break;
            case 4: a=repeat(random_seq(1+draw(7)),n);b=mutate(a,draw(260));break;
            default: b=mutate(a,draw(150));b+=random_seq(draw(29));break;
        }
        if(draw(2))std::swap(a,b);
        int k=i%13==0?0:(draw(2)?3+draw(4):-(5+draw(3)));
        check(a,b,models[i%models.size()],1+draw(12),k,k?(4<<draw(4)):0);
    }
    report("random_short",start);
    start=tested;
    // Antidiagonal sums just before, on, and just after checkpoint boundaries.
    for(int t : {511,512,513,514,1023,1024,1025,1026,1535,1536,1537,2049}){
        for(int d=0;d<2;d++){
            int n=t/2-23;
            string a=random_seq(n),b=mutate(a,73);
            b.resize(t-n,'T');
            check(a,b,models[d]);
            check(b,a,models[d],4,-8,16);
        }
    }
    report("checkpoint_edges",start);
    start=tested;
    for(int i=0;i<128;i++){
        int n=256+draw(608);
        string a=random_seq(n),b;
        switch(i%8){
            case 0: b=random_seq(n+draw(64));break;
            case 1: b=mutate(a,10+draw(145));break;
            case 2: b=mutate(a,90);b.insert(n/3,random_seq(96+draw(220)));break;
            case 3: b=mutate(a,360);break;
            case 4: a=repeat("ACTACTG",n);b=mutate(a,71);break;
            case 5: b=a.substr(n/3)+a.substr(0,n/3);break;
            case 6: b=a.substr(0,75)+a.substr(n/2);break;
            default:b=mutate(a,30);b.insert(100,string(70,'T'));b.erase(193,64);break;
        }
        if(draw(2))std::swap(a,b);
        int k=i%3==0?0:(i%3==1?-9:6);
        check(a,b,models[(i/3)%4],i%2?2:10,k,k?32:0);
    }
    report("random_medium",start);
    start=tested;
    for(int d=0;d<2;d++){
        for(int gap:{1,17,18,19,513,1025}){
            string a=random_seq(680);
            string b=a.substr(0,289)+string(gap,'C')+a.substr(289);
            check(a,b,models[d]);
            check(b,a,models[d],3,7,8);
        }
        check("",string(1550,'T'),models[d]);
        check(string(1600,'A'),"",models[d]);
        check(string(1277,'A'),string(1111,'A'),models[d]);
        check(string(800,'C'),string(1120,'T'),models[d]);
        string a=random_seq(2311);
        check(a,mutate(a,132),models[d]);
        check(a,a,models[d],2,-10,32);
    }
    report("structured",start);
    std::cout<<"MEASURED total="<<tested<<" passed_score_and_replay="<<tested
             <<" declined="<<skips<<" affine="<<single<<" dual="<<dual<<'\n'
             <<"MEASURED exact_windows="<<exact<<" hamming1_windows="<<near
             <<" automatic_parameter_choice="<<automatic<<" max_radius="<<max_rad<<'\n'
             <<"MEASURED length_sum_gt512="<<above512<<" length_sum_gt1024="<<above1024
             <<" score_below_pilot="<<improved
             <<" score_below_pilot_and_length_sum_gt1024="<<big_improved<<'\n';
    return skips||tested<8000||!near||!exact||!big_improved;
}
