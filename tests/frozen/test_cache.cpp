#define main existing_tests
#include "test.cpp"
#undef main
#include <fstream>
int main(){
    int tests=0,improved=0,overs=0; 
    auto go=[&](const string& a,const string& b,int model,bool small){
        auto c=models[model];rim::Stats x,y;
        auto kernel=model?rim::attempt<true>:rim::attempt<false>;
        auto z=kernel(a,b,c,10,0,0,x,1800000000,true);
        auto u=kernel(a,b,c,10,0,0,y,1800000000,false);
        if(z.score<0||u.score!=z.score||x.pilot!=y.pilot)throw std::logic_error("pilot mismatch");
        verify(a,b,c,z);
        if(small && z.score!=reference(a,b,c))throw std::logic_error("wrong result");
        tests++;improved+=z.score<x.pilot;overs+=z.score>32767;
    };
    for(int t=0;t<120;t++){
        int n=240+draw(1160);
        auto a=random_seq(n,t%7?4:5),b=mutate(a,5+draw(270));
        if(t%3==0)b.insert(n/4,string(35+draw(100),'G'));
        if(t%13==0)a=repeat("ATCGAC",n),b=mutate(a,143);
        go(a,b,t%2,true);
    }
    for(auto f:{"sim-100000-15","sim-100000-07","ont-500k-seq05-prefix100k","ont-50k-44"}){
        std::ifstream file("data/pairs/"+string(f)+".txt");string a,b;
        if(!(file>>a>>b))return 1;
        go(a,b,0,false);go(a,b,1,false);
    }
    std::cout<<"MEASURED pilot checks="<<tests<<" strict_improvements="<<improved<<" above_32767="<<overs<<std::endl;
}
