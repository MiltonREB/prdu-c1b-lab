// Independent modular verification of every GMP coefficient.
// Exactness follows from the CRT uniqueness bound product(p)>n*D^2.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using U=__uint128_t;
using u64=uint64_t;
uint32_t modpow(uint32_t a,uint32_t b,uint32_t p){u64 z=1;while(b){if(b&1)z=z*a%p;a=u64(a)*a%p;b>>=1;}return z;}
void ntt(std::vector<uint32_t>& a,bool inv,uint32_t p,uint32_t root){
 const unsigned n=a.size();
 for(unsigned i=1,j=0;i<n;i++){unsigned b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j)std::swap(a[i],a[j]);}
 for(unsigned k=2;k<=n;k<<=1){uint32_t w=modpow(root,(p-1)/k,p);if(inv)w=modpow(w,p-2,p);
 for(unsigned i=0;i<n;i+=k){u64 r=1;for(unsigned j=i;j<i+k/2;j++){
 uint32_t x=a[j],y=r*a[j+k/2]%p;a[j]=x+y>=p?x+y-p:x+y;a[j+k/2]=x>=y?x-y:x+p-y;r=r*w%p;}}}
 if(inv){uint32_t r=modpow(n,p-2,p);for(auto&x:a)x=u64(x)*r%p;}
}
bool prime(uint32_t p){for(uint32_t d=2;u64(d)*d<=p;d++)if(p%d==0)return false;return p>1;}

#include <gmpxx.h>
int main(int argc,char**argv){
 if(argc!=3)return 2;
 std::ifstream a(argv[1],std::ios::binary|std::ios::ate);assert(a);auto bytes=a.tellg();assert(bytes>0&&bytes%16==0);unsigned n=unsigned(bytes)/16;assert(n<=(1u<<20));unsigned N=1;while(N<2*n-1)N<<=1;unsigned m=2*n-1;const U D=U(1)<<64;a.seekg(0);
 std::vector<U> h(n);std::vector<u64> c(3*m);
 std::ifstream b(argv[2],std::ios::binary);
 a.read((char*)h.data(),n*16);assert(a.gcount()==n*16&&a.peek()==EOF);
 b.read((char*)c.data(),m*24);assert(b.gcount()==m*24&&b.peek()==EOF);
 U sum=0;for(auto v:h){assert(v<=D);sum+=v;}assert(2*sum==U(n)*D);
 mpz_class bound=mpz_class(n)<<128, product=1, v;
 for(unsigned i=0;i<m;i++){mpz_import(v.get_mpz_t(),3,-1,8,0,0,&c[3*i]);assert(v<=bound);}
 uint32_t ps[]={998244353,1004535809,469762049,167772161,1224736769,2013265921};
 uint32_t roots[]={3,3,3,3,3,31};
 for(unsigned z=0;z<6;z++){
 uint32_t p=ps[z],root=roots[z]; assert(prime(p)); product*=p;assert((p-1)%N==0); uint32_t r=modpow(root,(p-1)/N,p);assert(modpow(r,N,p)==1&&modpow(r,N/2,p)!=1);
 std::vector<uint32_t>x(N),y(N);
 for(unsigned i=0;i<n;i++){x[i]=h[n-1-i]%p;y[i]=(D-h[i])%p;}
 ntt(x,false,p,root);ntt(y,false,p,root);
 for(unsigned i=0;i<N;i++)x[i]=u64(x[i])*y[i]%p;
 ntt(x,true,p,root);
 const u64 radix=D%p;
 for(unsigned i=0;i<m;i++){u64 v=c[3*i+2]%p;v=(v*radix+c[3*i+1]%p)%p;v=(v*radix+c[3*i]%p)%p;if(x[i]!=v){std::cerr<<"FAIL "<<p<<" "<<i<<"\n";return 1;}}
 for(unsigned i=m;i<N;i++)assert(x[i]==0);
 std::cout<<"PASS "<<p<<" "<<m<<" coefficients"<<std::endl;
 }
 assert(product>bound);
 std::cout<<"CRT product "<<product<<" > bound "<<bound<<std::endl;
 std::cout<<"NTT/CRT uniqueness: PASS, zero discrepancies"<<std::endl;
}
