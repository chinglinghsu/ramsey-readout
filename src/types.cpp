#include <vector>
#include <algorithm>
#include <cassert>
// C[(k*(n+1)+j)*M+y] counts x with |x|=k, |y+Gx|=j
extern "C" void types(int n,const int* g,int* C){
 int M=1<<n;
 for(int x=0;x<M;x++) C[__builtin_popcount(x)*(n+1)*M+g[x]]++;
 for(int k=0;k<=n;k++)for(int j=0;j<n;j++){
  int *p=C+(k*(n+1)+j)*M,*r=p+M;
  for(int i=0;i<n;i++) for(int y=0;y<M;y++) r[y]+=p[y^(1<<i)];
  for(int y=0;y<M;y++){
   if(j) r[y]-=(n-j+1)*p[y-M];
   assert(r[y]>=0 && r[y]%(j+1)==0);r[y]/=j+1;
  }
 }
}
