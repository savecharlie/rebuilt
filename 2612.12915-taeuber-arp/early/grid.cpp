// Perfect partitions of hex(n) by straight through-cuts along lattice lines, all whole numbers.
// grid nlo nhi rmax cap seconds_per_case [smooth]   (smooth: only n with no prime factor above it)
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef array<int,6> Sh;
struct R{int x0,x1,y0,y1,s0,s1;};
static R tight(R r){for(;;){R q{max(r.x0,r.s0-r.y1),min(r.x1,r.s1-r.y0),max(r.y0,r.s0-r.x1),min(r.y1,r.s1-r.x0),max(r.s0,r.x0+r.y0),min(r.s1,r.x1+r.y1)};
 if(!memcmp(&q,&r,sizeof r))return r;r=q;}}
static Sh sides(const R&r){int w=r.x1-r.x0,h=r.y1-r.y0,a=r.s0-r.x0-r.y0,d=r.x1+r.y1-r.s1;return{a,w-a,h-d,d,w-d,h-a};}
static ll area(const R&r){ll w=r.x1-r.x0,h=r.y1-r.y0,a=r.s0-r.x0-r.y0,d=r.x1+r.y1-r.s1;return 2*w*h-a*a-d*d;}
static Sh canon(Sh t){Sh b=t;for(int f=0;f<2;f++){for(int i=0;i<6;i++){rotate(t.begin(),t.begin()+1,t.end());if(t>b)b=t;}reverse(t.begin(),t.end());}return b;}
static R from(const Sh&t){int w=t[0]+t[1],h=t[2]+t[3];return{0,w,0,h,t[0],w+h-t[3]};}
struct H{size_t operator()(const Sh&s)const{size_t h=1469598103934665603ull;for(int x:s)h=(h^x)*1099511628211ull,h^=h>>29;return h;}};
typedef vector<int> V;
struct Opt{V ids;int l,ls,r,rs,ax,c;};
struct Node{Sh s;int m;bool done=false;vector<Opt> o;};
struct Solver{int n;ll A;int cap;double secs;deque<Node> N;unordered_map<Sh,int,H> M;chrono::steady_clock::time_point t0;bool to=false;mt19937 g{1};
 int id(const Sh&s,int m){auto it=M.find(s);if(it!=M.end())return it->second;int k=N.size();N.push_back({s,m});M[s]=k;return k;}
 bool late(){return to||(to=chrono::duration<double>(chrono::steady_clock::now()-t0).count()>secs);}
 void go(int k,bool root=false){ if(N[k].done||late())return; int m=N[k].m; if(m==1){N[k].o.push_back({{k},-1,0,-1,0,0,0});N[k].done=true;return;}
  R q=from(N[k].s);int lim[3][2]={{q.x0,q.x1},{q.y0,q.y1},{q.s0,q.s1}}; set<V> seen; vector<array<int,4>> C;
  for(int ax=0;ax<3;ax++)for(int c=lim[ax][0]+1;c<lim[ax][1];c++){R a=q,b=q;(&a.x0)[2*ax+1]=c;(&b.x0)[2*ax]=c;a=tight(a);ll z=area(a);if(z%A)continue;b=tight(b);
    int u=id(canon(sides(a)),z/A),v=id(canon(sides(b)),m-z/A);if(u==v&&N[u].m==1)continue; if(N[u].m>N[v].m)swap(u,v);C.push_back({u,v,ax,c});}
  shuffle(C.begin(),C.end(),g); sort(C.begin(),C.end(),[&](auto&a,auto&b){return N[a[0]].m<N[b[0]].m&&false;});
  int per=max(3,cap/4);
  for(auto&c:C){go(c[0]);if(late())return;if(N[c[0]].o.empty())continue;go(c[1]);if(late())return;int got=0;
    auto&X=N[c[0]].o;auto&Y=N[c[1]].o;
    for(size_t i=0;i<X.size()&&got<per;i++)for(size_t j=0;j<Y.size()&&got<per;j++){V w;w.reserve(m);merge(X[i].ids.begin(),X[i].ids.end(),Y[j].ids.begin(),Y[j].ids.end(),back_inserter(w));
      if(adjacent_find(w.begin(),w.end())!=w.end()||!seen.insert(w).second)continue;N[k].o.push_back({w,c[0],(int)i,c[1],(int)j,c[2],c[3]});got++;if(root)return;}
    if((int)N[k].o.size()>=cap)break;}
  N[k].done=true;}
 void out(int k,int i,FILE*f){auto&p=N[k];auto&o=p.o[i];fprintf(f,"[[%d,%d,%d,%d,%d,%d]",p.s[0],p.s[1],p.s[2],p.s[3],p.s[4],p.s[5]);if(o.l>=0){fprintf(f,",%d,%d,",o.ax,o.c);out(o.l,o.ls,f);fprintf(f,",");out(o.r,o.rs,f);}fprintf(f,"]");}
};
int main(int c,char**v){int lo=atoi(v[1]),hi=atoi(v[2]),rm=atoi(v[3]),cap=atoi(v[4]);double s=atof(v[5]);int sm=c>6?atoi(v[6]):0;
 for(int n=lo;n<=hi;n++){if(sm){int q=n;for(int p=2;p<=sm;p++)while(q%p==0)q/=p;if(q>1)continue;}
  int nt=0;size_t big=0;for(int r=5;r<=rm;r++){ll S=6ll*n*n;if(S%r)continue;Solver Z;Z.n=n;Z.A=S/r;Z.cap=cap;Z.secs=s;Z.t0=chrono::steady_clock::now();
   int k=Z.id({n,n,n,n,n,n},r);Z.go(k,true);nt+=Z.to;big=max(big,Z.N.size());
   if(!Z.N[k].o.empty()){printf("FOUND n=%d r=%d A=%lld\n",n,r,Z.A);char b[99];sprintf(b,"perfect_n%d_r%d.json",n,r);FILE*f=fopen(b,"w");Z.out(k,0,f);fclose(f);fflush(stdout);}}
  if(sm||n%20==0){printf("n=%d done, timeouts %d, most regions %zu\n",n,nt,big);fflush(stdout);}}}
