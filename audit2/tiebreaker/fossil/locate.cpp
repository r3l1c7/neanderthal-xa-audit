#include <cstdint>
#include <cstring>
#include <immintrin.h>
// Candidate line offsets for diploid GT-first MPI records. The Python parser checks named fields.
extern "C" __declspec(dllexport) int locate(const char *s, int n, int *out, int capacity) {
    int written=0;
    const auto slash=_mm256_set1_epi8('/'), pipe=_mm256_set1_epi8('|');
    auto inspect=[&](int i){
        if(i<2 || i+2>=n || s[i-2]!='\t' || s[i+2]!=':')return;
        if(!((s[i-1]=='1' && (s[i+1]=='0'||s[i+1]=='1'))||(s[i-1]=='0' && s[i+1]=='1')))return;
        int a=i-2; while(a>0 && s[a-1]!='\n')--a;
        int b=i+2; while(b<n && s[b]!='\n')++b;
        if(written<capacity){out[2*written]=a;out[2*written+1]=b;}
        ++written;
    };
    int i=0;
    for(;i+32<=n;i+=32){
        auto v=_mm256_loadu_si256((const __m256i*)(s+i));
        unsigned bits=(unsigned)_mm256_movemask_epi8(_mm256_or_si256(_mm256_cmpeq_epi8(v,slash),_mm256_cmpeq_epi8(v,pipe)));
        while(bits){inspect(i+__builtin_ctz(bits));bits&=bits-1;}
    }
    for(;i<n;++i)if(s[i]=='/'||s[i]=='|')inspect(i);
    return written;
}

