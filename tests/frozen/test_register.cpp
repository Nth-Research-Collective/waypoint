#include <fstream>
#define main old_tests
#include "test.cpp"
#undef main
// Differential test of both 16-bit pilot modes against 32-bit recurrences.
int main(){
    int checked=0;
#ifdef RIM_VECTOR16
    auto compare=[&]<bool D>(const string& a, const string& b){
        Costs c=models[D];
        auto center=rim::guide(a,b);
        int t=a.size()+b.size();
        rim::Gates g(7,9,128,a.size(),b.size(),c,1);
        g.raw.resize(2*(t+1));
        auto u=g,v=g;
        rim::Sweep<int> r(a,b,c,center,16,15);
        rim::Sweep<int16_t> q(a,b,c,center,16,15),p(a,b,c,center,16,15);
        auto price=r.run<D,true>(g,2000000000);
        auto full=q.recorded<D>(u), score=p.recorded<D,false>(v);
        if(price!=full.score||price!=score.score||g.cut!=u.cut||g.cut!=v.cut||g.raw!=u.raw||g.raw!=v.raw)
            throw std::logic_error("pilot boundary mismatch");
        verify(a,b,c,full);checked++;
    };
    for(int j=0;j<800;j++){
        int n=j<32?j:draw(2600);
        auto a=random_seq(n,5), b=j%4==1?mutate(a,draw(300)):random_seq(j<32?31-j:draw(2600),5);
        if(j%11==0)b.clear();
        if(j%13==0)a.clear();
        compare.operator()<false>(a,b);compare.operator()<true>(a,b);
    }
    for(auto f:{"sim-100000-15","sim-100000-07","ont-500k-seq05-prefix100k","ont-50k-44"}){
        std::ifstream file("data/pairs/"+string(f)+".txt");string a,b;
        if(!(file>>a>>b))return 1;
        compare.operator()<false>(a,b);compare.operator()<true>(a,b);
    }
#endif
    std::cout<<"MEASURED 32-bit vs register pilot comparisons="<<checked<<std::endl;
}
