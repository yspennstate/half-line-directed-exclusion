// Generate the exact prefix by uniformization. Output bytes are in time, site order.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
int main(int argc,char** argv){
    if(argc!=5) return 1;
    const int L=std::stoi(argv[1]), kind=std::stoi(argv[2]), runs=std::stoi(argv[3]);
    const int N=12*L, shown=2*L+4;
    std::mt19937_64 gen(std::stoull(argv[4]));
    std::uniform_int_distribution<int> pick(0,N-1);
    std::poisson_distribution<int> rings(N*(L/40.0));
    int smallest=N;
    for(int r=0;r<runs;++r){
        std::vector<unsigned char> a(N);
        for(int i=0;i<N;i++){
            int eighths=kind==4 ? (i<L ? 4 : 0) : (kind==2 && i>=4*L/5 ? 1 : 2);
            a[i]=kind==3 ? (i%2) : (int)(gen()>>61)<eighths;
        }
        int known=N;
        for(int t=0;t<=60;t++){
            if(t) for(int n=rings(gen);n>0;--n){
                int i=pick(gen);
                if(i+2>=known){known=std::min(known,i); continue;}
                int j=i+(a[i]==a[i+1]?2:1);
                std::swap(a[i],a[j]);
            }
            if(known<shown) return 2; // fail the entire run, never condition by resampling
            std::cout.write(reinterpret_cast<char*>(a.data()),shown);
        }
        smallest=std::min(smallest,known);
    }
    std::cerr<<"minimum certified prefix "<<smallest<<" (needed "<<shown<<")\n";
    return std::cout ? 0:3;
}
