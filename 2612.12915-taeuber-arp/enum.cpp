// every partition of hex(n) into exactly r convex lattice pieces, one per line (r*6 ints). enum n r
#define main halves_main
#include "halves.cpp"
#undef main
struct E2{int n,r,H;vector<P> ps;vector<B> occ;vector<array<int,3>> st;ll cnt=0,left;FILE*f=0;function<void(const int*)> cb;
 R last;void put(bool){int o[6*16],j=0;for(auto&a:st){R q=ps[a[0]].r;int X=a[2],Y=a[1];int z[6]={q.x0+X,q.x1+X,q.y0+Y,q.y1+Y,q.s0+X+Y,q.s1+X+Y};for(int i=0;i<6;i++)o[j++]=z[i];}int z[6]={last.x0,last.x1,last.y0,last.y1,last.s0,last.s1};for(int i=0;i<6;i++)o[j++]=z[i];if(cb)cb(o);else fwrite(o,4,j,f);}
 void go(int y){int p=-1;for(;y<H;y++){for(int i=0;i<W;i++)if(~occ[y][i]){p=64*i+__builtin_ctzll(~occ[y][i]);break;}if(p>=0)break;}
  if(p<0)return;
  int k=r-(int)st.size();if(k<=0)return;ll A=left;
  if(k==1){int x0=1e9,x1=-1,y0=y,y1=-1,s0=1e9,s1=-1;for(int q=y;q<H;q++){int lo=-1,hi=-1;for(int i=0;i<W;i++)if(~occ[q][i]){lo=64*i+__builtin_ctzll(~occ[q][i]);break;}if(lo<0)continue;for(int i=W-1;i>=0;i--)if(~occ[q][i]){hi=64*i+63-__builtin_clzll(~occ[q][i]);break;}
     y1=q+1;x0=min(x0,lo/2);x1=max(x1,hi/2+1);s0=min(s0,lo/2+q+(lo&1));s1=max(s1,hi/2+q+1+(hi&1));}
    R z{x0,x1,y0,y1,s0,s1};R t=tight(z);if(area(t)!=A)return;last=t;cnt++;put(true);return;}
  for(int q0=0;q0<(int)ps.size();q0++){P&q=ps[q0];if(q.par!=(p&1)||y+q.h>H)continue;ll z=area(q.r);if(z>A-(k-1))continue;int sh=p-q.iv[0].first;bool ok=true;
   for(int i=0;i<q.h&&ok;i++){int L=q.iv[i].first+sh,E=q.iv[i].second+sh;if(L<0||E>64*W||Cover::hit(occ[y+i],L,E))ok=false;}
   if(!ok)continue;for(int i=0;i<q.h;i++)Cover::flip(occ[y+i],q.iv[i].first+sh,q.iv[i].second+sh);st.push_back({q0,y,sh/2});left-=z;go(y);left+=z;st.pop_back();for(int i=0;i<q.h;i++)Cover::flip(occ[y+i],q.iv[i].first+sh,q.iv[i].second+sh);}}
};
#ifndef NO_ENUM_MAIN
int main(int c,char**v){E2 e;e.n=atoi(v[1]);e.r=atoi(v[2]);int n=e.n;e.left=6*n*n;for(ll A=1;A<6*n*n;A++){int nid;pieces(A,n,e.ps,nid);}
 R hx{0,2*n,0,2*n,n,3*n};vector<char> u;vector<Sol> o;Cover C(hx,e.ps,u,0,0,o);e.occ=C.occ;e.H=2*n;e.f=fopen(v[3],"wb");e.go(0);fclose(e.f);printf("n=%d r=%d partitions %lld\n",n,e.r,e.cnt);}
#endif
