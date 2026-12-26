// Perfect partitions of hex(n) that contain one straight cut from side to side. Each side of the cut is solved
// EXHAUSTIVELY (any arrangement of pieces, not only through-cuts); then look for two solutions that share no shape.
// halves nlo nhi rlo rhi nodes_per_region
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef array<int,6> Sh; typedef unsigned long long u64;
struct R{int x0,x1,y0,y1,s0,s1;};
static R tight(R r){for(;;){R q{max(r.x0,r.s0-r.y1),min(r.x1,r.s1-r.y0),max(r.y0,r.s0-r.x1),min(r.y1,r.s1-r.x0),max(r.s0,r.x0+r.y0),min(r.s1,r.x1+r.y1)};if(!memcmp(&q,&r,sizeof r))return r;r=q;}}
static Sh sides(const R&r){int w=r.x1-r.x0,h=r.y1-r.y0,a=r.s0-r.x0-r.y0,d=r.x1+r.y1-r.s1;return{a,w-a,h-d,d,w-d,h-a};}
static ll area(const R&r){ll w=r.x1-r.x0,h=r.y1-r.y0,a=r.s0-r.x0-r.y0,d=r.x1+r.y1-r.s1;return 2*w*h-a*a-d*d;}
static Sh canon(Sh t){Sh b=t;for(int f=0;f<2;f++){for(int i=0;i<6;i++){rotate(t.begin(),t.begin()+1,t.end());if(t>b)b=t;}reverse(t.begin(),t.end());}return b;}
static void row(const R&r,int y,int&L,int&E){ // cells 2x (up) / 2x+1 (down) in row y, half-open
 int u0=max(r.x0,r.s0-y),u1=min(r.x1-1,r.s1-1-y),d0=max(r.x0,r.s0-1-y),d1=min(r.x1-1,r.s1-2-y);L=1<<30;E=-1;if(u0<=u1)L=2*u0,E=2*u1+1;if(d0<=d1)L=min(L,2*d0+1),E=max(E,2*d1+2);}
const int W=8;typedef array<u64,W> B;
struct P{int id,h,par,x;Sh s;R r;vector<pair<int,int>> iv;};
struct Sol{vector<int> ids;vector<array<int,3>> pl;};
struct Cover{ // all covers of region Q by distinct shapes of area A
 R Q;vector<P>&ps;vector<char>&used;int H;vector<B> occ;ll nodes=0,lim;size_t maxsol;vector<Sol>&out;vector<array<int,3>> st;bool cut=false;
 Cover(R q,vector<P>&p,vector<char>&u,ll l,size_t ms,vector<Sol>&o):Q(q),ps(p),used(u),lim(l),maxsol(ms),out(o){H=q.y1-q.y0;occ.assign(H,B{});for(int y=0;y<H;y++){int L,E;row(q,y+q.y0,L,E);L-=2*q.x0;E-=2*q.x0;for(int b=0;b<64*W;b++)if(b<L||b>=E)occ[y][b>>6]|=1ull<<(b&63);}}
 static bool hit(const B&o,int L,int E){int a=L>>6,b=(E-1)>>6;u64 ma=~0ull<<(L&63),mb=~0ull>>(63-((E-1)&63));if(a==b)return o[a]&ma&mb;if(o[a]&ma||o[b]&mb)return true;for(int i=a+1;i<b;i++)if(o[i])return true;return false;}
 static void flip(B&o,int L,int E){int a=L>>6,b=(E-1)>>6;u64 ma=~0ull<<(L&63),mb=~0ull>>(63-((E-1)&63));if(a==b){o[a]^=ma&mb;return;}o[a]^=ma;o[b]^=mb;for(int i=a+1;i<b;i++)o[i]=~o[i];}
 void go(int y){if(cut)return;int p=-1;for(;y<H;y++){for(int i=0;i<W;i++)if(~occ[y][i]){p=64*i+__builtin_ctzll(~occ[y][i]);break;}if(p>=0)break;}
  if(p<0){Sol s;s.pl=st;for(auto&a:st)s.ids.push_back(ps[a[0]].id);sort(s.ids.begin(),s.ids.end());out.push_back(s);if(out.size()>=maxsol)cut=true;return;}
  if(++nodes>lim){cut=true;return;}
  for(int k=0;k<(int)ps.size();k++){P&q=ps[k];if(q.par!=(p&1)||used[q.id]||y+q.h>H)continue;int sh=p-q.iv[0].first;bool ok=true;
   for(int i=0;i<q.h&&ok;i++){int L=q.iv[i].first+sh,E=q.iv[i].second+sh;if(L<0||E>64*W||hit(occ[y+i],L,E))ok=false;}
   if(!ok)continue;for(int i=0;i<q.h;i++)flip(occ[y+i],q.iv[i].first+sh,q.iv[i].second+sh);used[q.id]=1;st.push_back({k,y,sh/2});
   go(y);st.pop_back();used[q.id]=0;for(int i=0;i<q.h;i++)flip(occ[y+i],q.iv[i].first+sh,q.iv[i].second+sh);if(cut)return;}}
};
static void pieces(ll A,int n,vector<P>&ps,int&nid){map<Sh,int> M;for(int w=1;w<=2*n;w++)for(int h=1;h<=2*n;h++){for(int a=0;a<=min(w,h);a++){ll d2=2ll*w*h-(ll)a*a-A;if(d2<0)break;int d=sqrtl((long double)d2)+.5;if((ll)d*d!=d2||d>min(w,h))continue;if(a+d>w+h)continue;
  R r{0,w,0,h,a,w+h-d};R t=tight(r);if(memcmp(&t,&r,sizeof r))continue;Sh c=canon(sides(r));if(c[0]>2*n)continue;auto it=M.emplace(c,(int)M.size());P p;p.id=it.first->second;p.h=h;p.s=c;p.r=r;for(int y=0;y<h;y++){int L,E;row(r,y,L,E);p.iv.push_back({L,E});}p.par=p.iv[0].first&1;ps.push_back(p);}}nid=M.size();}
static void emit(FILE*f,const Sol&s,const vector<P>&ps,R q){for(auto&a:s.pl){R r=ps[a[0]].r;int X=a[2]+q.x0,Y=a[1]+q.y0;fprintf(f,"%d %d %d %d %d %d\n",r.x0+X,r.x1+X,r.y0+Y,r.y1+Y,r.s0+X+Y,r.s1+X+Y);}}
int main(int c,char**v){int lo=atoi(v[1]),hi=atoi(v[2]),rl=atoi(v[3]),rh=atoi(v[4]);ll lim=atof(v[5]);
 for(int n=lo;n<=hi;n++)for(int r=rl;r<=rh;r++){ll S=6ll*n*n;if(S%r)continue;ll A=S/r;vector<P> ps;int nid=0;pieces(A,n,ps,nid);if(nid<r)continue;vector<char> used(nid,0);
  R hx{0,2*n,0,2*n,n,3*n};
  for(int t=1;t<=n;t++){R a=hx,b=hx;a.y1=t;b.y0=t;a=tight(a);b=tight(b);ll z=area(a);if(z%A)continue;
   vector<Sol> X,Y;Cover ca(a,ps,used,lim,200000,X);ca.go(0);ll nb=0;bool cb=false;size_t ny=0;
   if(X.size()&&t<n){Cover c2(b,ps,used,lim,200000,Y);c2.go(0);nb=c2.nodes;cb=c2.cut;}
   if(t==n)Y=X;ny=Y.size();
   if(X.size()||ca.cut)printf("n=%d r=%d t=%d split %lld+%lld shapes %d: %zu%s x %zu%s nodes %lld %lld\n",n,r,t,z/A,r-z/A,nid,X.size(),ca.cut?"*":"",ny,cb?"*":"",ca.nodes,nb),fflush(stdout);
   // disjoint pair
   int w=(nid+63)/64;auto bits=[&](vector<Sol>&Z){vector<vector<u64>> o;for(auto&s:Z){vector<u64> m(w,0);for(int i:s.ids)m[i>>6]|=1ull<<(i&63);o.push_back(m);}return o;};
   auto bx=bits(X),by=bits(Y);bool f=false;int best=99;for(size_t i=0;i<bx.size()&&!f&&i<20000;i++)for(size_t j=0;j<by.size()&&!f&&j<20000;j++){int k=0;for(int q=0;q<w;q++)k+=__builtin_popcountll(bx[i][q]&by[j][q]);best=min(best,k);
     if(!k){f=true;printf("FOUND n=%d r=%d t=%d\n",n,r,t);char nm[99];sprintf(nm,"perfect_n%d_r%d_t%d.txt",n,r,t);FILE*g=fopen(nm,"w");
      emit(g,X[i],ps,a);
      if(t<n)emit(g,Y[j],ps,b);else for(auto&p:Y[j].pl){R q=ps[p[0]].r;int X0=p[2]+a.x0,Y0=p[1]+a.y0;/* half-turn about the centre (n,n) */
        fprintf(g,"%d %d %d %d %d %d\n",2*n-(q.x1+X0),2*n-(q.x0+X0),2*n-(q.y1+Y0),2*n-(q.y0+Y0),4*n-(q.s1+X0+Y0),4*n-(q.s0+X0+Y0));}
      fclose(g);fflush(stdout);}}
   if(best<99&&best>0)printf("   fewest shapes used twice: %d\n",best);}}
}
