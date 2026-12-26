// forms.cpp for hexagons of side n<=4, where a set of cells is one 128-bit word. Many threads, one shared table.
// wide n r threads [starting layouts to try per form, default 6] [table bits] [part to start from, to pick up a run that died]
#define NO_FORMS_MAIN
#include "forms_dump.cpp"
#include <thread>
#include <mutex>
#include <atomic>
struct M{u64 w[4];M(){memset(w,0,32);}M(int x){memset(w,0,32);w[0]=x;}
 M operator&(const M&o)const{M r;for(int i=0;i<4;i++)r.w[i]=w[i]&o.w[i];return r;}M operator|(const M&o)const{M r;for(int i=0;i<4;i++)r.w[i]=w[i]|o.w[i];return r;}
 M operator~()const{M r;for(int i=0;i<4;i++)r.w[i]=~w[i];return r;}M&operator|=(const M&o){for(int i=0;i<4;i++)w[i]|=o.w[i];return *this;}
 bool operator==(const M&o)const{return !memcmp(w,o.w,32);}explicit operator bool()const{return w[0]|w[1]|w[2]|w[3];}};
static M bit(int k){M r;r.w[k>>6]=1ull<<(k&63);return r;}
struct Pl{M m;int a;int q[6];};
static vector<Pl> at[256];static vector<pair<M,Pl*>> byM;static M FULL;static int cells=0,amax=0,LOG=26;
static atomic<u64>*tb;static atomic<ll> nform{0},nsolv{0},npart{0},nspecial{0},nlate{0},nfull{0};static mutex mu;static map<pair<int,int>,ll> T2;static set<vector<ll>> pr2;
static int ctz(const M&m){for(int i=0;i<4;i++)if(m.w[i])return 64*i+__builtin_ctzll(m.w[i]);return 255;}
struct HM{size_t operator()(M m)const{u64 h=0;for(int i=0;i<4;i++)h=(h^m.w[i])*0x9E3779B97F4A7C15ull,h^=h>>29;return h;}};
static unordered_map<M,int,HM> idx;static vector<Pl> all;
static atomic<u64>*slot(u64 k){u64 key=k<<8;if(!key)key=256;u64 i=(k*0x9E3779B97F4A7C15ull)>>(64-LOG);for(;;i=(i+1)&((1ull<<LOG)-1)){u64 v=tb[i].load(memory_order_relaxed);if((v>>8)==(key>>8))return tb+i;if(!v){if(tb[i].compare_exchange_strong(v,key)){nfull++;return tb+i;}if((v>>8)==(key>>8))return tb+i;}}}
static atomic<u64>*peek(u64 k){u64 key=k<<8;if(!key)key=256;u64 i=(k*0x9E3779B97F4A7C15ull)>>(64-LOG);for(;;i=(i+1)&((1ull<<LOG)-1)){u64 v=tb[i].load(memory_order_relaxed);if((v>>8)==(key>>8))return tb+i;if(!v)return 0;}}
static u64 k64(const Form&f){K k=key(f);return ((u64)k^(u64)(k>>64))>>8;}
static void leaf(const int(*P)[6]){static thread_local Form f,g;if(!form(P,f)){nspecial++;return;}auto*s=peek(k64(f));int had=s?(int)(s->load()&255):0;if(had==255||had>=TRIES)return;
 D c[32],Rs[16][6];int z=solve(f,c,Rs);bool fresh=false;for(int k=0;k<12;k++){int O[16][6];image(P,k,O);form(O,g);auto*t=slot(k64(g));u64 v=t->load();if(!k)fresh=!(v&255);u64 w=(v&255)==255?255:z>0?255:min<u64>(254,had+1);if(!k&&z>0&&(v&255)==255)z=-5;t->store((v&~255ull)|w);}
 if(fresh)nform++;if(z<=0)return;nsolv++;if(had)nlate++;dumpsol(Rs);
 int S=f.s.size();bool q=true;ll l=1;for(int j=0;j<S&&q;j++){int a,b;q=rat(c[j],a,b);if(q)l=l/__gcd(l,(ll)b)*b;}
 vector<array<ll,6>> sh;for(int i=0;i<R_;i++){D L[6];lensd(Rs[i],L);int o[6]={4,2,1,5,3,0};array<ll,6> t,b;for(int j=0;j<6;j++)t[j]=llround(L[o[j]]*1e7);b=t;for(int e=0;e<2;e++){for(int j=0;j<6;j++){rotate(t.begin(),t.begin()+1,t.end());b=max(b,t);}reverse(t.begin(),t.end());}sh.push_back(b);}
 int d=0;for(int i=0;i<R_;i++){bool dup=false;for(int j=0;j<i&&!dup;j++){bool same=true;for(int k=0;k<6;k++)same&=llabs(sh[i][k]-sh[j][k])<=3;dup=same;}d+=!dup;}
 lock_guard<mutex> lk(mu);T2[{q,d}]++;if(q&&d>=R_-1){sort(sh.begin(),sh.end());vector<ll> k;for(auto&t:sh)k.insert(k.end(),t.begin(),t.end());if(pr2.insert(k).second){printf("%s n=%lld different=%d :",d==R_?"PERFECT":"near",l,d);for(int i=0;i<R_;i++){printf(" [");for(int b=0;b<6;b++)printf("%.12g%s",Rs[i][b],b<5?",":"");printf("]");}printf("\n");fflush(stdout);}}}
struct W2{int P[16][6];ll cnt=0;void go(M free,int left,int d){int k=R_-d;if(k==1){auto it=idx.find(free);if(it==idx.end())return;memcpy(P[d],all[it->second].q,24);cnt++;leaf(P);return;}
  for(auto&p:at[ctz(free)]){if(p.m&~free||left-p.a<k-1)continue;memcpy(P[d],p.q,24);go(free&~p.m,left-p.a,d+1);}}};
int main(int c,char**v){int n=N_=atoi(v[1]);R_=atoi(v[2]);int th=atoi(v[3]);TRIES=c>4?atoi(v[4]):6;if(n>6)return 1;if(c>5)LOG=atoi(v[5]);tb=(atomic<u64>*)calloc(1ull<<LOG,8);
 map<array<int,3>,int> id;R hx{0,2*n,0,2*n,n,3*n};for(int y=0;y<2*n;y++)for(int x=0;x<2*n;x++)for(int t=0;t<2;t++)if(x+y+t>=n&&x+y+t+1<=3*n){int k=id.size();id[{x,y,t}]=k;}cells=id.size();FULL=M();for(int k=0;k<cells;k++)FULL|=bit(k);
 for(int x0=0;x0<2*n;x0++)for(int x1=x0+1;x1<=2*n;x1++)for(int y0=0;y0<2*n;y0++)for(int y1=y0+1;y1<=2*n;y1++)for(int s0=n;s0<3*n;s0++)for(int s1=s0+1;s1<=3*n;s1++){R r{x0,x1,y0,y1,s0,s1};R t=tight(r);if(memcmp(&r,&t,sizeof r))continue;ll a=area(r);if(a<=0||a>=cells)continue;M m=0;int cn=0;for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++)for(int u=0;u<2;u++)if(x+y+u>=s0&&x+y+u+1<=s1)m|=bit(id[{x,y,u}]),cn++;if(cn!=a)continue;Pl p{m,(int)a,{x0,x1,y0,y1,s0,s1}};idx[m]=all.size();all.push_back(p);}
 for(auto&p:all)at[ctz(p.m)].push_back(p);fprintf(stderr,"%d cells, %zu placements\n",cells,all.size());
 vector<array<int,2>> J;for(int i=0;i<(int)at[0].size();i++){M f=FULL&~at[0][i].m;if(R_<3)continue;auto&L=at[ctz(f)];for(int j=0;j<(int)L.size();j++)if(!(L[j].m&~f))J.push_back({i,j});}
 mt19937 g(1);shuffle(J.begin(),J.end(),g);atomic<size_t> nx{(size_t)(c>6?atoll(v[6]):0)};auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 vector<thread> V;for(int t=0;t<th;t++)V.emplace_back([&]{for(size_t i;(i=nx++)<J.size();){W2 w;auto&a=at[0][J[i][0]];M f=FULL&~a.m;auto&b=at[ctz(f)][J[i][1]];memcpy(w.P[0],a.q,24);memcpy(w.P[1],b.q,24);int left=cells-a.a-b.a;if(left>=R_-2)w.go(f&~b.m,left,2);npart+=w.cnt;
   if(i%(J.size()/400+1)==0){lock_guard<mutex> lk(mu);printf("  %zu/%zu partitions %lld forms %lld solved %lld table %.0f%% %.0fs\n",i,J.size(),(ll)npart,(ll)nform,(ll)nsolv,100.*nfull/(1ull<<LOG),el());fflush(stdout);if(nfull>0.9*(1ull<<LOG)){printf("TABLE FULL\n");exit(3);}}}});
 for(auto&t:V)t.join();printf("COMPLETE n=%d r=%d partitions=%lld special=%lld forms=%lld solved=%lld late=%lld tries=%d %.0fs\n",n,R_,(ll)npart,(ll)nspecial,(ll)nform,(ll)nsolv,(ll)nlate,TRIES,el());for(auto&t:T2)printf("   %s different=%d: %lld forms\n",t.first.first?"rational  ":"irrational",t.first.second,t.second);}
