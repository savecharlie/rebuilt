#define main main_
#include "halves.cpp"
#undef main
int main(int c,char**v){int n=atoi(v[1]),r=atoi(v[2]);ll A=6ll*n*n/r;vector<P> ps;int nid;pieces(A,n,ps,nid);vector<char> u(nid,0);R a{0,2*n,0,n,n,3*n};a=tight(a);vector<Sol> X;Cover C(a,ps,u,1e9,1e5,X);C.go(0);
 set<vector<int>> S;for(auto&s:X)if(S.insert(s.ids).second){printf("set\n");for(auto&p:s.pl){auto z=ps[p[0]].s;printf("   %d %d %d %d %d %d\n",z[0],z[1],z[2],z[3],z[4],z[5]);}emit(stdout,s,ps,a);}}
