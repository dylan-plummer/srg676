// Compile with C++17, optimization and optionally -fopenmp. Input is graph6, one graph per line.
#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <string>
#include <stdexcept>
#include <cstdint>
#include <set>
using namespace std;
const int n=676, B=(n+63)/64;
using Bits=array<uint64_t,B>;
using Hist=array<int,n>;
void require(bool b){if(!b)throw runtime_error("graph check failed");}
Hist test(const string& s){
    require(s.size()==4+(n*(n-1)/2+5)/6 && s[0]=='~');
    require(((s[1]-63)*64+s[2]-63)*64+s[3]-63==n);
    for(char c:s)require(c>=63 && c<=126);
    array<Bits,n> rows{};
    int t=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++,t++)if((s[4+t/6]-63)>>(5-t%6)&1){
        rows[i][j/64]|=1ull<<(j%64);
        rows[j][i/64]|=1ull<<(i%64);
    }
    Hist f{};
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        Bits common{};
        int size=0;
        for(int h=0;h<B;h++){
            common[h]=rows[i][h]&rows[j][h];
            size+=__builtin_popcountll(common[h]);
        }
        bool edge=rows[i][j/64]>>(j%64)&1;
        require(size==(i==j?324:edge?154:156));
        if(!edge)continue;
        // Edges among common neighbors complete this pair to a K4.
        int twice=0;
        for(int b=0;b<B;b++)for(uint64_t v=common[b];v;v&=v-1){
            int k=64*b+__builtin_ctzll(v);
            for(int h=0;h<B;h++)twice+=__builtin_popcountll(common[h]&rows[k][h]);
        }
        f[i]+=twice;
        f[j]+=twice;
    }
    // Each K4 through i contributes at its three incident edges, twice at each.
    for(int& v:f){require(v%6==0);v/=6;}
    sort(f.begin(),f.end());
    return f;
}
int main(){
    vector<string> data;string s;
    while(getline(cin,s))data.push_back(s);
    vector<Hist> cert(data.size());
    #pragma omp parallel for num_threads(5)
    for(int i=0;i<int(data.size());i++)cert[i]=test(data[i]);
    set<Hist> seen;
    for(auto& f:cert){
        seen.insert(f);
        long long cnt=0;for(int z:f)cnt+=z;
        require(cnt%4==0);
        cout<<cnt/4;
        for(int z:f)cout<<" "<<z;
        cout<<"\n";
    }
    cerr<<"Verified "<<data.size()<<" graphs. Distinct K4 count profiles "<<seen.size()<<endl;
    require(data.size()==128 && seen.size()==data.size());
}
