// Positive control. CazzoKenny's nine-piece arrangement (Minimum-Nine.pdf, Fig. 1), squashed onto hex(n) in every way that
// still tiles, areas badly unequal. If forms.cpp is any good, sliding the cuts must land on the perfect hexagon.
#define NO_FORMS_MAIN
#include "forms.cpp"
int main(int c,char**v){int n=N_=atoi(v[1]);R_=9;R hx{0,2*n,0,2*n,n,3*n};ll tiles=0,ok=0,forms_=0;double worst=0;set<K> ks;
 for(int x6=1;x6<2*n;x6++)for(int b=x6+1;b<2*n;b++)for(int X=x6+1;X<2*n;X++)for(int y9=1;y9<2*n;y9++)for(int a=1;a<y9;a++)for(int Y=y9+1;Y<2*n;Y++)for(int d=Y+1;d<2*n;d++)for(int z=n+1,Z=X+Y;z<Z;z++){if(Z>=3*n)continue;
  R p[9]={hx,hx,hx,hx,hx,hx,hx,hx,hx};p[0].x0=x6;p[0].y0=a;p[0].y1=y9; p[1].x0=b;p[1].y1=a; p[2].x0=x6;p[2].x1=b;p[2].y1=a; p[3].x1=x6;p[3].y1=Y; p[4].x0=x6;p[4].y0=y9;p[4].y1=Y;p[4].s1=z; p[5]=p[4];p[5].s0=z;p[5].s1=Z; p[6].x0=X;p[6].y0=y9;p[6].s0=Z; p[7].x1=X;p[7].y0=Y;p[7].y1=d; p[8].x1=X;p[8].y0=d;
  int P[16][6];ll A=0;bool bad=false;for(int i=0;i<9&&!bad;i++){R t=tight(p[i]);if(t.x0>=t.x1||t.y0>=t.y1||t.s0>=t.s1){bad=true;break;}ll q=area(t);if(q<=0)bad=true;A+=q;int z6[6]={t.x0,t.x1,t.y0,t.y1,t.s0,t.s1};memcpy(P[i],z6,sizeof z6);}
  if(bad||A!=6ll*n*n)continue;tiles++;Form f;if(!form(P,f))continue;D cc[32],Rs[16][6];ks.insert(key(f));forms_++;if(solve(f,cc,Rs)<=0)continue;
  ll l=1;bool q=true;for(size_t j=0;j<f.s.size();j++){int u,w;q&=rat(cc[j],u,w);if(q)l=l/__gcd(l,(ll)w)*w;}if(q&&l==4788)ok++;else if(q)printf("rational n=%lld\n",l);}
 printf("hex(%d): %lld squashed layouts tile, %lld are generic (%zu labelled forms), %lld slide to the perfect hexagon of side 4788\n",n,tiles,forms_,ks.size(),ok);}
