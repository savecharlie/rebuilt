// forms.py in C++, one pass: enumerate partitions of hex(n) into r pieces, keep each form once up to symmetry,
// slide its cuts to equal areas, report rational answers.   forms n r [starting layouts to try, default 20]
#include <chrono>
#define NO_ENUM_MAIN
#include "enum.cpp"
typedef double D; typedef unsigned __int128 K;
struct Edge{int ax,c,u,v,i,b;};struct Seg{int ax,c,u,v;};
static int N_,R_;static const D HX[6]={0,2,0,2,1,3};
static void lensi(const int*q,int*L){int a=q[4]-q[0]-q[2],d=q[1]+q[3]-q[5],w=q[1]-q[0],h=q[3]-q[2];L[0]=h-a;L[1]=h-d;L[2]=w-a;L[3]=w-d;L[4]=a;L[5]=d;}
struct Form{vector<Seg> s;vector<array<int,3>> Y;int B[16][6];};
static bool form(const int(*P)[6],Form&f){int n=N_,hx[6]={0,2*n,0,2*n,n,3*n};static thread_local vector<Edge> E;E.clear();f.s.clear();f.Y.clear();
 for(int i=0;i<R_;i++){const int*q=P[i];int L[6];lensi(q,L);for(int b=0;b<6;b++){f.B[i][b]=-1;if(L[b]>0&&q[b]!=hx[b]){int u;
   switch(b){case 0:u=q[4]-q[0];break;case 1:u=max(q[2],q[4]-q[1]);break;case 2:u=q[4]-q[2];break;case 3:u=max(q[0],q[4]-q[3]);break;case 4:u=q[0];break;default:u=q[5]-q[3];}
   E.push_back({b/2,q[b],u,u+L[b],i,b});}}}
 sort(E.begin(),E.end(),[](const Edge&a,const Edge&b){return tie(a.ax,a.c,a.u,a.v,a.i,a.b)<tie(b.ax,b.c,b.u,b.v,b.i,b.b);});
 for(auto&e:E){if(f.s.empty()||f.s.back().ax!=e.ax||f.s.back().c!=e.c||e.u>f.s.back().v)f.s.push_back({e.ax,e.c,e.u,e.v});auto&z=f.s.back();z.v=max(z.v,e.v);f.B[e.i][e.b]=f.s.size()-1;}
 int S=f.s.size();static thread_local vector<array<int,3>> pt;pt.clear();
 for(int j=0;j<S;j++){auto&g=f.s[j];for(int t:{g.u,g.v}){int x=g.ax==0?g.c:t,y=g.ax==0?t:g.ax==1?g.c:g.c-t;pt.push_back({x,y,j});}}
 sort(pt.begin(),pt.end());for(size_t i=0;i<pt.size();){size_t j=i;while(j<pt.size()&&pt[j][0]==pt[i][0]&&pt[j][1]==pt[i][1])j++;
  if(j-i==3){int x=pt[i][0],y=pt[i][1];int a=pt[i][2],b=pt[i+1][2],c=pt[i+2][2];if(f.s[a].ax!=f.s[b].ax&&f.s[b].ax!=f.s[c].ax&&f.s[a].ax!=f.s[c].ax&&x>0&&x<2*n&&y>0&&y<2*n&&x+y>n&&x+y<3*n)f.Y.push_back({a,b,c});}i=j;}
 sort(f.Y.begin(),f.Y.end());return S==R_-1+(int)f.Y.size();}
static K key(const Form&f){vector<array<int,6>> b(R_);for(int i=0;i<R_;i++)for(int j=0;j<6;j++)b[i][j]=f.B[i][j];sort(b.begin(),b.end());K h=1469598103934665603ull;K m=((K)0x9E3779B97F4A7C15ull<<64)|0xF39CC0605CEDC835ull;
 auto ad=[&](int x){h=(h^(K)(x+7))*m;h^=h>>61;};for(auto&s:f.s)ad(s.ax);for(auto&y:f.Y)for(int x:y)ad(x+50);for(auto&r:b)for(int x:r)ad(x);return h;}
static void image(const int(*P)[6],int k,int(*O)[6]){static const int pm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};int n=N_;for(int i=0;i<R_;i++){int q[3][2]={{P[i][0]-n,P[i][1]-n},{P[i][2]-n,P[i][3]-n},{2*n-P[i][5],2*n-P[i][4]}},z[3][2];
 for(int j=0;j<3;j++){int*s=q[pm[k/2][j]];if(k&1)z[j][0]=-s[1],z[j][1]=-s[0];else z[j][0]=s[0],z[j][1]=s[1];}O[i][0]=z[0][0]+n;O[i][1]=z[0][1]+n;O[i][2]=z[1][0]+n;O[i][3]=z[1][1]+n;O[i][4]=2*n-z[2][1];O[i][5]=2*n-z[2][0];}}
static void tightd(D*q){for(int t=0;t<6;t++){D z[6]={max(q[0],q[4]-q[3]),min(q[1],q[5]-q[2]),max(q[2],q[4]-q[1]),min(q[3],q[5]-q[0]),max(q[4],q[0]+q[2]),min(q[5],q[1]+q[3])};if(!memcmp(z,q,sizeof z))return;memcpy(q,z,sizeof z);}}
static void lensd(const D*q,D*L){D a=q[4]-q[0]-q[2],d=q[1]+q[3]-q[5],w=q[1]-q[0],h=q[3]-q[2];L[0]=h-a;L[1]=h-d;L[2]=w-a;L[3]=w-d;L[4]=a;L[5]=d;}
static D aread(const D*q){D a=q[4]-q[0]-q[2],d=q[1]+q[3]-q[5];return 2*(q[1]-q[0])*(q[3]-q[2])-a*a-d*d;}
static D ev(const Form&f,const D*c,D*A,D(*J)[32],D(*Rs)[6]){int S=f.s.size();D mn=1e9;if(J)for(int i=0;i<R_+(int)f.Y.size();i++)fill(J[i],J[i]+S,0.);
 for(int i=0;i<R_;i++){D q[6];for(int b=0;b<6;b++)q[b]=f.B[i][b]<0?HX[b]:c[f.B[i][b]];tightd(q);D L[6];lensd(q,L);A[i]=aread(q);memcpy(Rs[i],q,sizeof q);for(int b=0;b<6;b++){int j=f.B[i][b];if(j>=0){D e=fabs(q[b]-c[j]);if(e>1e-12)mn=min(mn,-e);mn=min(mn,L[b]);if(J)J[i][j]+=2*L[b]*(b&1?1:-1);}}mn=min(mn,min(q[1]-q[0],min(q[3]-q[2],q[5]-q[4])));}
 if(J)for(size_t k=0;k<f.Y.size();k++){int a=f.Y[k][0],b=f.Y[k][1],s=f.Y[k][2];J[R_+k][a]=J[R_+k][b]=1;J[R_+k][s]=-1;}return mn;}
static ll nsing=0;
static int solve1(const Form&f,D*c,D(*Rs)[6],bool strict){int S=f.s.size();for(int j=0;j<S;j++)c[j]=(D)f.s[j].c/N_;D A[16],A0[16];static thread_local D J[48][32];D mn=ev(f,c,A0,0,Rs);D su=0;for(int i=0;i<R_;i++)su+=A0[i];if(mn<0||fabs(su-6)>1e-9)return -1;
 D t=0,dt=.25;while(t<1){D t2=min(1.,t+dt),d[32];copy(c,c+S,d);bool ok=false;for(int it=0;it<14;it++){mn=ev(f,d,A,J,Rs);D M[32][33],rs=0;for(int i=0;i<S;i++){int r=i<R_-1?i:i+1;D res;if(r<R_)res=A[r]-(A0[r]+(6./R_-A0[r])*t2);else{auto&y=f.Y[r-R_];res=d[y[0]]+d[y[1]]-d[y[2]];}rs=max(rs,fabs(res));for(int j=0;j<S;j++)M[i][j]=J[r][j];M[i][S]=-res;}
   {D lt=A0[R_-1]+(6./R_-A0[R_-1])*t2;if((strict||t2==1)&&rs<1e-9&&fabs(A[R_-1]-lt)>1e-7){break;}} /* the last area is implied only if the pieces still tile: this catches overlaps */ if(rs<2e-14||(it==13&&rs<1e-12)){ok=mn>-1e-9||(!strict&&t2<1);break;}bool sg=false;for(int i=0;i<S;i++){int p=i;for(int r=i+1;r<S;r++)if(fabs(M[r][i])>fabs(M[p][i]))p=r;if(fabs(M[p][i])<1e-11){sg=true;break;}if(p!=i)swap_ranges(M[p],M[p]+S+1,M[i]);for(int r=i+1;r<S;r++){D k=M[r][i]/M[i][i];if(k)for(int j=i;j<=S;j++)M[r][j]-=k*M[i][j];}}
   if(sg){nsing++;break;}D x[32],mx=0;for(int i=S-1;i>=0;i--){D v=M[i][S];for(int j=i+1;j<S;j++)v-=M[i][j]*x[j];x[i]=v/M[i][i];mx=max(mx,fabs(x[i]));}if(!(mx<1))break;for(int i=0;i<S;i++)d[i]+=x[i];}
  if(ok){copy(d,d+S,c);t=t2;dt=min(.5,dt*2);}else{dt/=2;if(dt<1e-4)return 0;}}
 ev(f,c,A,0,Rs);return 1;}
// First follow the cuts through valid layouts only; if that dies, let them pass through impossible layouts and judge only the end.
static int solve(const Form&f,D*c,D(*Rs)[6]){int z=solve1(f,c,Rs,true);return z==0?solve1(f,c,Rs,false):z;}

static void dumpsol(D(*Rs)[6]){static const int pm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};vector<array<ll,6>> best;for(int k=0;k<12;k++){vector<array<ll,6>> v;for(int i=0;i<R_;i++){D*P=Rs[i];D q[3][2]={{P[0]-1,P[1]-1},{P[2]-1,P[3]-1},{2-P[5],2-P[4]}};array<ll,6> o;for(int j=0;j<3;j++){D*s=q[pm[k/2][j]];D a=k&1?-s[1]:s[0],b=k&1?-s[0]:s[1];o[2*j]=llround(a*1e6);o[2*j+1]=llround(b*1e6);}v.push_back(o);}sort(v.begin(),v.end());if(best.empty()||v<best)best=v;}
 string s="S";for(auto&a:best)for(ll x:a)s+=" "+to_string(x);s+="\n";fputs(s.c_str(),stderr);}
static bool rat(D x,int&p,int&q){D y=x;ll h0=0,h1=1,k0=1,k1=0;for(int i=0;i<20;i++){ll a=floor(y);ll h=a*h1+h0,k=a*k1+k0;if(k>5000)return false;h0=h1;h1=h;k0=k1;k1=k;if(fabs((D)h/k-x)<1e-10){p=h;q=k;return true;}y=1/(y-a);}return false;}
struct KH{size_t operator()(K k)const{return (size_t)(k^(k>>64));}};
static unordered_map<K,unsigned char,KH> seen;static int TRIES=20; /* 255 = solved; else how many starting layouts have failed */ static ll late_=0,nf=0,nsol=0,nno=0,nbad=0,nspec=0,nseen=0;static map<pair<int,int>,ll> tab;static set<vector<ll>> printed;
static void proc(const int(*P)[6]){static Form f;nseen++;if(!form(P,f)){nspec++;return;}auto it=seen.find(key(f));int had=0;if(it!=seen.end()){had=it->second;if(had==255||had>=TRIES)return;}
 D c[32],Rs[16][6];int z=solve(f,c,Rs);int O[16][6];static Form g;for(int k=0;k<12;k++){image(P,k,O);form(O,g);seen[key(g)]=z>0?255:had+1;}
 if(!had)nf++,nno++;if(z<0)nbad++;if(z<=0)return;nno--;nsol++;if(had)late_++;dumpsol(Rs);int S=f.s.size();bool q=true;ll l=1;for(int j=0;j<S&&q;j++){int a,b;q=rat(c[j],a,b);if(q)l=l/__gcd(l,(ll)b)*b;}
 vector<array<ll,6>> sh;for(int i=0;i<R_;i++){D L[6];lensd(Rs[i],L);int o[6]={4,2,1,5,3,0};array<ll,6> t,b;for(int j=0;j<6;j++)t[j]=llround(L[o[j]]*1e7);b=t;for(int e=0;e<2;e++){for(int j=0;j<6;j++){rotate(t.begin(),t.begin()+1,t.end());b=max(b,t);}reverse(t.begin(),t.end());}sh.push_back(b);}
 // congruence with slack: compare sorted shapes to within 3e-7
 int d=0;for(int i=0;i<R_;i++){bool dup=false;for(int j=0;j<i&&!dup;j++){bool same=true;for(int k=0;k<6;k++)same&=llabs(sh[i][k]-sh[j][k])<=3;dup=same;}d+=!dup;}
 tab[{q,d}]++;if(q&&d>=R_-1){sort(sh.begin(),sh.end());vector<ll> k;for(auto&t:sh)k.insert(k.end(),t.begin(),t.end());if(printed.insert(k).second){printf("%s n=%lld different=%d :",d==R_?"PERFECT":"near",l,d);for(int i=0;i<R_;i++){printf(" [");for(int b=0;b<6;b++)printf("%.12g%s",Rs[i][b],b<5?",":"");printf("]");}printf("\n");fflush(stdout);}}}
static ll every=20000000;
#ifndef NO_FORMS_MAIN
int main(int c,char**v){N_=atoi(v[1]);R_=atoi(v[2]);if(c>3)TRIES=atoi(v[3]);E2 e;e.n=N_;e.r=R_;int n=N_;e.left=6*n*n;for(ll A=1;A<6*n*n;A++){int nid;pieces(A,n,e.ps,nid);}
 R hx{0,2*n,0,2*n,n,3*n};vector<char> u;vector<Sol> o;Cover C(hx,e.ps,u,0,0,o);e.occ=C.occ;e.H=2*n;auto t0=chrono::steady_clock::now();
 auto rep=[&]{printf("n=%d r=%d partitions=%lld special=%lld forms=%lld solved=%lld nosol=%lld bad=%lld singular_steps=%lld solved_on_retry=%lld %.0fs\n",n,R_,nseen,nspec,nf,nsol,nno,nbad,nsing,late_,chrono::duration<double>(chrono::steady_clock::now()-t0).count());for(auto&t:tab)printf("   %s different=%d: %lld forms\n",t.first.first?"rational  ":"irrational",t.first.second,t.second);fflush(stdout);};
 e.cb=[&](const int*o){proc((const int(*)[6])o);if(nseen%every==0)rep();};e.go(0);printf("COMPLETE\n");rep();}
#endif
