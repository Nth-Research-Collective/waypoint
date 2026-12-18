#pragma once
// Include inside namespace cuts, immediately before bridge, after short_offsets.
#if defined(__AVX2__)
[[gnu::noinline]] inline int vector_offset(const char *a,int n,const char *b,int m,int cap,string& out,bool safe_guards=false){
    int diff=m-n;
    if(diff<0||cap<2*diff||m>20000||diff>2600)return -1;
    int limit=min((cap-2*diff)/2,422),w=diff+limit/2+20;
    if((limit+6LL)*w>270000)return -1;
    if(!safe_guards && (std::memchr(a,1,n)||std::memchr(b,0,m)))return -1;
    constexpr int bad=-480;
    // t = (ordinary price + 2 * (i - j)) / 2. In this potential an
    // insertion costs 3 regardless of length, and a deletion costs 3 + 2L.
    // The row scans diagonals k = i - j from high to low. A full insertion
    // state is the prefix maximum of the one-step opening candidates, so
    // computation needs a parallel inclusive scan, not a stored I row.
    struct Cell{int16_t h,d;};
    static_assert(sizeof(Cell)==4);
    constexpr Cell empty{bad,bad};
    static thread_local short_strip::RawBytes storage;
    // Missing offsets gain at most t increments and stay negative.
    // A reached offset can overshoot n by at most t. Guard symbols differ
    // from one another and from the opposite input. Padding also covers
    // speculative lanes in the final vector of eight and four-byte loads.
    int pad=limit+704;
    size_t bytes=size_t(limit+6)*w*sizeof(Cell);
    auto p=(Cell*)storage.ensure(bytes+n+m+4*pad);
    if(!p)return -1;
    std::fill_n(p,5*w,empty);
    char *x=(char*)p+bytes+pad,*y=x+n+2*pad;
    std::memset(x-pad,0,pad);std::memcpy(x,a,n);std::memset(x+n,0,pad);
    std::memset(y-pad,1,pad);std::memcpy(y,b,m);std::memset(y+m,1,pad);
    auto hi=[](int t){return t/2;};
    auto lo=[&](int t){return -diff-(limit-t)/2;};
    auto row=[&](int t){return p+(t+5)*w+6;};
    auto at=[&](int t,int k){return row(t)[hi(t)-k];};
    const auto vc=_mm256_set1_epi16(1);
    const auto idx=_mm256_setr_epi32(0,1,2,3,4,5,6,7);
    const auto cnt=_mm256_setr_epi8(0,1,0,2,0,1,0,3,0,1,0,2,0,1,0,4,0,1,0,2,0,1,0,3,0,1,0,2,0,1,0,4);
    auto load=[](Cell* src){return _mm256_loadu_si256((__m256i const*)src);};
    for(int t=0;t<=limit;t++){
        auto z=row(t),dm=row(t-2),op=row(t-5),ip=row(t-3);
        int h=hi(t),l=lo(t),count=h-l+1;
        dm+=hi(t-2)-h;op+=hi(t-5)-h+1;ip+=hi(t-3)-h-1;
        z[-1]=z[-2]=z[-3]=empty;
        if(t==0){
            std::fill_n(z,count+10,empty);z[0].h=left(a,b,n);
        }else{
            __m256i prev=_mm256_set1_epi32(bad);
            for(int j=0;j<count;j+=8){
                auto d=_mm256_max_epi16(_mm256_srli_epi32(load(dm+j+1),16),load(op+j));
                d=_mm256_add_epi16(d,vc);
                auto m1=_mm256_add_epi16(load(dm+j),vc);
                auto v=_mm256_max_epi16(d,m1);
                // Compute independent 4-lane prefixes, carry the bottom
                // maximum across the 128-bit boundary, then across vectors.
                auto r=load(ip+j);
                r=_mm256_max_epi16(r,_mm256_shuffle_epi32(r,_MM_SHUFFLE(2,1,0,0)));
                r=_mm256_max_epi16(r,_mm256_shuffle_epi32(r,_MM_SHUFFLE(1,0,0,0)));
                auto first=_mm256_permutevar8x32_epi32(r,_mm256_setr_epi32(0,0,0,0,3,3,3,3));
                r=_mm256_max_epi16(first,r);
                auto last=_mm256_permutevar8x32_epi32(r,_mm256_set1_epi32(7));
                r=_mm256_max_epi16(prev,r);
                prev=_mm256_max_epi16(prev,last);
                v=_mm256_max_epi16(v,r);
                auto i=_mm256_srai_epi32(_mm256_slli_epi32(v,16),16);
                auto k=_mm256_add_epi32(idx,_mm256_set1_epi32(j-h));
                auto u1=_mm256_i32gather_epi32((int const*)x,i,1);
                auto u2=_mm256_i32gather_epi32((int const*)y,_mm256_add_epi32(i,k),1);
                // Each comparison yields a nibble. Count low-order ones,
                // continuing a full four-letter match with a scalar extension.
                auto eq=_mm256_cmpeq_epi8(u1,u2);
                int flags=_mm256_movemask_epi8(eq);
                auto pick=_mm256_srlv_epi32(_mm256_set1_epi32(flags),_mm256_slli_epi32(idx,2));
                auto run=_mm256_shuffle_epi8(cnt,_mm256_and_si256(pick,_mm256_set1_epi32(15)));
                auto tr=_mm256_blend_epi16(_mm256_add_epi16(i,run),_mm256_slli_epi32(d,16),0xaa);
                _mm256_storeu_si256((__m256i*)(z+j),tr);
                unsigned more=_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(u1,u2)));
                while(more){
                    int at=j+__builtin_ctz(more);more&=more-1;
                    int p=z[at].h,bp=p+at-h;
                    z[at].h+=left(x+p,y+bp,min(n-p,m-bp));
                }
            }
            std::fill_n(z+count,10,empty);
        }
        if(z[h+diff].h<n)continue;
        if(z[h+diff].h!=n)return -1;
        int k=-diff,s=t,i=n;
        size_t mark=out.size();
        auto fail=[&](){out.resize(mark);return -1;};
        // Recover the latest paid step by scanning back through equal
        // letters. Any predecessor reaching this final equal run is valid.
        // An insertion needs no stored state: search the t-3 row for the
        // first predecessor in that run. This walks just emitted I symbols.
        while(s||k){
            int r=i;
            while(r>0&&r>k&&a[r-1]==b[r-k-1])--r;
            int sub=at(s-2,k).h+1;
            if(sub>=r&&sub<=i&&sub>0&&sub>k){
                out.append(i-sub,'=');out+='X';i=sub-1;s-=2;continue;
            }
            int del=at(s,k).d;
            if(del>=r&&del<=i){
                out.append(i-del,'=');i=del;
                for(;;){
                    if(i<=0||s<5)return fail();
                    out+='D';i--;k--;
                    if(at(s-5,k).h==i){s-=5;break;}
                    s-=2;
                }
                continue;
            }
            if(s<3)return fail();
            int j=k+1;
            while(j<=hi(s-3)&&at(s-3,j).h<r)++j;
            if(j>hi(s-3))return fail();
            int q=at(s-3,j).h;
            if(q>i)return fail();
            out.append(i-q,'=');out.append(j-k,'I');i=q;k=j;s-=3;
        }
        out.append(i,'=');std::reverse(out.begin()+mark,out.end());
        return 2*(t+diff);
    }
    return -1;
}
#endif
