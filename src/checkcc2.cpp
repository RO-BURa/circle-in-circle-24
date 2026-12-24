// checkcc2.cpp (checkcc.cpp with up to two free inner points) -- independent rigorous checker (B) for the n-circle search (generic over the configuration header).  Author: AI Assistant.
// Written separately from prove21.cpp/provecc.cpp.  Differences: hardware directed rounding (FPU in round-upward mode, lower bounds by negation) instead of
// ulp widening; angle unit 2^-36; cosine via Horner form with a separate remainder bound; word enumeration by
// bitmasks; its own contraction and splitting rules.  It does not read prover A's output.
#include <bits/stdc++.h>
#include <cfenv>
#pragma STDC FENV_ACCESS ON
// configuration header passed with -include (CSTAR, CORE_N, N_ALL, ANCHOR_IDX, B_LO, B_HI, UTHR, CIN)
using namespace std;
typedef long long ll; typedef unsigned int u32;
// ---- directed-rounding helpers (compile with -frounding-math) ----
// The whole program runs with the FPU in round-upward mode (set once in main).  Upper bounds are plain IEEE
// results; lower bounds use negation: a lower bound of x*y is -((-x)*y) rounded upward, and so on.
static double vd(double x){ volatile double y=x; return y; }
static double add_u(double a,double b){ return vd(a+b);} static double add_d(double a,double b){ return -vd((-a)+(-b));}
static double sub_u(double a,double b){ return vd(a-b);} static double sub_d(double a,double b){ return -vd(b-a);}
static double mul_u(double a,double b){ return vd(a*b);} static double mul_d(double a,double b){ return -vd((-a)*b);}
static double div_u(double a,double b){ return vd(a/b);} static double div_d(double a,double b){ return -vd((-a)/b);}
static double sqrt_u(double a){ return vd(sqrt(a));} static double sqrt_d(double a){ double s=vd(sqrt(a)); return s>0? nextafter(s,0.0) : 0.0; }
// g(r,s)=(r^2+s^2-4)/(2rs), upper bound, r,s>0
static double g_up(double r,double s){ double num=sub_u(add_u(mul_u(r,r),mul_u(s,s)),4.0); double den=mul_d(2.0,mul_d(r,s)); return num>=0? div_u(num,den) : div_u(num,mul_u(2.0,mul_u(r,s))); }
// cos lower/upper bounds for t in [0,3.2] via Taylor in Horner form, N=22 terms; remainder <= t^46/46! < 1e-30
static double CL[23], CH[23]; // enclosures of (-1)^j/(2j)!
static void initCos(){ for(int j=0;j<=22;j++){ double fl=1, fh=1; for(int i=1;i<=2*j;i++){ fl=mul_d(fl,(double)i); fh=mul_u(fh,(double)i);} double cl=div_d(1.0,fh), ch=div_u(1.0,fl); if(j%2){ double a=-ch,b=-cl; cl=a; ch=b; } CL[j]=cl; CH[j]=ch; } }
static void cosLU(double t,double&lo,double&hi){
  // S = sum_{j=0}^{22} (-1)^j t^{2j}/(2j)! by Horner with interval coefficients; for 0<=t<=3.2 the omitted tail
  // is below t^46/46! < 1e-30.
  double x2l=mul_d(t,t), x2h=mul_u(t,t);
  double pl=0, ph=0;
  for(int j=22;j>=0;j--){
    double ql = pl>=0? mul_d(x2l,pl): mul_d(x2h,pl); double qh = ph>=0? mul_u(x2h,ph): mul_u(x2l,ph);
    pl=add_d(CL[j],ql); ph=add_u(CH[j],qh);
  }
  lo=sub_d(pl,1e-29); hi=add_u(ph,1e-29);
}
const int SH=36; const double UNIT=1.0/(double)(1LL<<SH);
static ll TWOPI_B, PI_LOB, PI_HIB; // units 2^-36
// lower bound (units) of acos(x) for x<1
static ll acosLo(double x){
  if(x>=1) return 0; if(x<=-1) return (PI_LOB);
  double c=acos(x); ll q=(ll)floor(c*(double)(1LL<<SH))-4; if(q<0) q=0;
  for(;;){ if(q==0) return 0; double lo,hi; cosLU((double)q*UNIT,lo,hi); if(lo>=x) return q; q-=64; if(q<0) q=0; }
}
static const double RL[15]={0,1,2,2.1547,2.41421,2.7013,3,3,3.30476,3.61312,3.81302,3.9238,4.0296,4.23606,4.32842}; // lower bounds of proven R_j
static double RTH= getenv("RTH")? atof(getenv("RTH")) : 2e-3; // splitting heuristic only: free (rattler) dims narrower than RTH are not split
int n=N_ALL,m,k; int W[32], vix[32]; ll Q_OO;
static ll sOI(double rl,double rh){ if(sub_d(B_LO,rh)>=2) return 0; if(rl<=0) return 0; double g=max(g_up(rl,B_HI),g_up(rh,B_HI)); if(g>=1) return 0; if(g<-1) return -1; return acosLo(g); }
static ll sII(double rl,double rh,double sl,double sh){ if(add_u(rh,sh)<2) return -1; if(sub_d(sl,rh)>=2||sub_d(rl,sh)>=2) return 0; if(rl<=0||sl<=0) return 0;
  double g=max(max(g_up(rl,sl),g_up(rl,sh)),max(g_up(rh,sl),g_up(rh,sh))); if(g>=1) return 0; if(g<-1) return -1; return acosLo(g); }
static ll E[32][32]; static ll Pmax[32][32];
// All-pairs longest paths (Floyd-Warshall, pivot-outer order); returns true if a positive cycle exists.
static bool longest(){
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) Pmax[i][j]=E[i][j];
  for(int p=0;p<n;p++){ const ll* rp=Pmax[p];
    for(int i=0;i<n;i++){ ll a=Pmax[i][p]; ll* ri=Pmax[i]; for(int j=0;j<n;j++){ ll c=a+rp[j]; if(c>ri[j]) ri[j]=c; } }
    if(Pmax[p][p]>0) return true; }
  for(int i=0;i<n;i++) if(Pmax[i][i]>0) return true;
  return false;
}
// forbidden interval for r vs partner radius s (point or [sl,sh] for b), angular distance <= delU
static bool forb(double sl,double sh,ll delU,double&fa,double&fb){
  if(delU>=PI_LOB) return false; double cl,ch; cosLU((double)delU*UNIT,cl,ch); double C=cl; if(C<=-1) return false;
  // q(s)=4-s^2(1-C^2) is decreasing in s; A(s)=sC-sqrt(q(s)), B(s)=sC+sqrt(q(s)).
  // A_up = max_s A <= max(sl*C, sh*C) - sqrt(q(sh));  B_dn = min_s B >= min(sl*C, sh*C) + sqrt(q(sh)).
  double s2=sub_u(1.0,mul_d(C,C));
  double qmin=sub_d(4.0,mul_u(mul_u(sh,sh),s2)); if(qmin<=0) return false;
  double sqmin=sqrt_d(qmin);
  double scU=max(mul_u(sl,C),mul_u(sh,C)), scD=min(mul_d(sl,C),mul_d(sh,C));
  double A=sub_u(scU,sqmin); double B=add_d(scD,sqmin);
  fa=A; fb=B; return fa<fb;
}
static int test(vector<double>&lo,vector<double>&hi){
  for(int round=0;round<8;round++){
    { vector<double> h(hi); sort(h.begin(),h.end()); for(int j=1;j<=min(k,14);j++) if(h[j-1]<sub_d(RL[j],1.0)) return 1; }
    vector<ll> oi(k); vector<vector<ll>> ii(k,vector<ll>(k,0));
    for(int a=0;a<k;a++){ oi[a]=sOI(lo[a],hi[a]); if(oi[a]<0) return 1; for(int c=0;c<a;c++){ ll s=sII(lo[a],hi[a],lo[c],hi[c]); if(s<0) return 1; ii[a][c]=ii[c][a]=s; } }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){ if(i==j){E[i][j]=0;continue;} int a=min(i,j), b=max(i,j); ll s= (!W[a]&&!W[b])?Q_OO: (!W[a]? oi[vix[b]] : (!W[b]? oi[vix[a]] : ii[vix[a]][vix[b]]));
        E[i][j]= (i<j)? s : s-TWOPI_B; }
    if(longest()) return 1;
    bool ch=false;
    for(int i=0;i<n;i++) if(W[i]){ int v=vix[i];
      for(int j=0;j<n;j++) if(j!=i){
        ll L=Pmax[i][j], H=-Pmax[j][i]; if(L<=LLONG_MIN/8||H>=LLONG_MAX/8) continue;
        // reduce: shift so that L in [0, TWOPI_B)
        ll sh=0; while(L+sh<0) sh+=TWOPI_B; while(L+sh>=TWOPI_B) sh-=TWOPI_B; ll L2=L+sh, H2=H+sh; // error from 2pi approx: <= 4 units
        // odd multiple of pi inside [L2-8,H2+8]?
        { bool odd=false; for(int q=0;q<3;q++){ ll a=PI_LOB+q*TWOPI_B-8, b=PI_HIB+q*TWOPI_B+8; if(L2<=b && H2>=a) odd=true; } if(odd) continue; } // [L2,H2] within [0,6pi)
        auto dd=[&](ll t){ ll a=t%TWOPI_B; if(a<0)a+=TWOPI_B; return min(a,TWOPI_B-a)+8; };
        ll del=max(dd(L2),dd(H2));
        double fa,fb; bool ok;
        { // quick floating-point screen (not part of the proof): if even a slightly enlarged forbidden interval
          // contains neither end of [lo,hi], nothing can be removed, so the rigorous step is skipped.
          if(del>=PI_LOB) continue;
          double cc=cos((double)del*UNIT), ss=1-cc*cc, pa=-1e300, pb=1e300; bool any=true;
          double ps[2]={ W[j]? lo[vix[j]] : B_HI, W[j]? hi[vix[j]] : B_HI };
          for(double sv: ps){ double q=4-sv*sv*ss; if(q<=0){ any=false; break; } double r=sqrt(q); pa=max(pa,sv*cc-r); pb=min(pb,sv*cc+r); }
          if(!any) continue; pa-=1e-9; pb+=1e-9;
          if(!((lo[v]>pa&&lo[v]<pb)||(hi[v]>pa&&hi[v]<pb))) continue; }
        if(!W[j]) ok=forb(B_LO,B_HI,del,fa,fb);
        else { double a1,b1,a2,b2; bool o1=forb(lo[vix[j]],lo[vix[j]],del,a1,b1), o2=forb(hi[vix[j]],hi[vix[j]],del,a2,b2); ok=o1&&o2; fa=max(a1,a2); fb=min(b1,b2); ok=ok&&fa<fb; }
        if(!ok) continue;
        if(lo[v]>fa&&hi[v]<fb) return 1;
        double ol=lo[v], oh=hi[v];
        if(lo[v]>fa&&lo[v]<fb) lo[v]=fb; if(hi[v]>fa&&hi[v]<fb) hi[v]=fa; if(lo[v]>hi[v]) return 1;
        if(lo[v]>ol+1e-13||hi[v]<oh-1e-13) ch=true;
      } }
    if(!ch) break;
  }
  return 0;
}
// target identification: remove at most one inner and at most one outer point (the free points), the remaining
// cyclic sequence must equal the C* pattern read forwards or backwards from some start.
struct Id{ int dir; int pos[CORE_N]; int del[2]; int nd; };
static vector<Id> ids; static int freeInner=0;
// up to two free inner points and at most one free outer point
static void mkIds(){ ids.clear();
  int co=0; for(int t=0;t<CORE_N;t++) co+=CSTAR[t].outer; int ex_o=m-co, ex_i=k-(CORE_N-co); freeInner=ex_i;
  if(ex_o<0||ex_i<0||ex_o>1||ex_i>2) return;
  vector<int> inner; for(int p=0;p<n;p++) if(W[p]) inner.push_back(p);
  vector<vector<int>> dsets;
  if(ex_i==0) dsets.push_back({}); else if(ex_i==1) for(int a:inner) dsets.push_back({a}); else for(size_t x=0;x<inner.size();x++) for(size_t y=x+1;y<inner.size();y++) dsets.push_back({inner[x],inner[y]});
  for(auto&ds:dsets) for(int b=-1;b<n;b++){
    if((b>=0) != (ex_o==1)) continue; if(b>=0 && W[b]) continue;
    int seq[32], L=0; for(int p=0;p<n;p++){ if(p==b) continue; bool del=false; for(int q:ds) if(q==p) del=true; if(!del) seq[L++]=p; } if(L!=CORE_N) continue;
    for(int st=0;st<L;st++) for(int dir=0;dir<2;dir++){ Id x; x.dir=dir; x.nd=ds.size(); for(size_t q=0;q<ds.size();q++) x.del[q]=ds[q]; bool ok=true;
      for(int t=0;t<L&&ok;t++){ int p=seq[ dir? ((st-t)%L+L)%L : (st+t)%L ]; if((W[p]==0)!=(CSTAR[t].outer==1)) ok=false; x.pos[t]=p; }
      if(ok) ids.push_back(x); } }
}
static double dispU(const Id&x,const vector<double>&lo,const vector<double>&hi){
  int a=x.pos[ANCHOR_IDX]; double U=0;
  for(int t=0;t<CORE_N;t++){ int p=x.pos[t]; double rl= W[p]?lo[vix[p]]:B_LO, rh= W[p]?hi[vix[p]]:B_HI;
    double dr=max(0.0,max(sub_u(rh,CSTAR[t].rlo),sub_u(CSTAR[t].rhi,rl)));
    double dt=0;
    if(p!=a){ double Lr=mul_d((double)Pmax[a][p],UNIT), Hr=mul_u((double)(-Pmax[p][a]),UNIT); double best=1e300;
      for(int kk=-1;kk<=1;kk++){ double tl= x.dir? -CSTAR[t].ahi : CSTAR[t].alo, th= x.dir? -CSTAR[t].alo : CSTAR[t].ahi;
        double twl=6.283185307179586, twh=6.283185307179587; // 2pi in [twl,twh]
        if(kk>0){ tl=add_d(tl,twl); th=add_u(th,twh);} if(kk<0){ tl=sub_d(tl,twh); th=sub_u(th,twl);} 
        best=min(best,max(sub_u(Hr,tl),sub_u(th,Lr))); }
      dt=max(0.0,best); }
    U=max(U,add_u(dr,mul_u(CSTAR[t].rhi,dt))); }
  return U; }
int main(int argc,char**argv){
  fesetround(FE_UPWARD); if(fegetround()!=FE_UPWARD){ fprintf(stderr,"cannot set rounding mode\n"); return 2; }
  initCos(); m=atoi(argv[1]); k=n-m; int wid=argc>2?atoi(argv[2]):0, nw=argc>3?atoi(argv[3]):1;
  // constants in units 2^-36: 2pi = 6.28318530717958647692528676655900576839...
  { long double s=(long double)(1LL<<SH); TWOPI_B=(ll)ceill(6.28318530717958647692528676655900577L*s)+1; PI_LOB=(ll)floorl(3.14159265358979323846264338327950288L*s)-1; PI_HIB=(ll)ceill(3.14159265358979323846264338327950288L*s)+1; }
  { double x=sub_u(1.0,div_d(2.0,mul_d(B_HI,B_HI))); Q_OO=acosLo(x); }
  // words: bitmasks with k ones, canonical = min over rotations and reflections
  vector<u32> words; u32 full=(1u<<n)-1;
  auto rot=[&](u32 w,int s){ return ((w<<s)|(w>>(n-s)))&full; };
  auto rev=[&](u32 w){ u32 r=0; for(int i=0;i<n;i++) if(w>>i&1) r|=1u<<(n-1-i); return r; };
  for(u32 w=0; w<=full; w++){ if(__builtin_popcount(w)!=k) continue; u32 best=w; u32 rw=rev(w); for(int s=0;s<n;s++){ best=min(best,rot(w,s)); best=min(best,rot(rw,s)); } if(best==w) words.push_back(w); }
  ll tot=0, totA=0; int bad=0, nt=0;
  // optional: ONLYWORD=w SUB=s NSUB=ns processes only word w, its root box split breadth-first and shared among ns
  // sub-workers; SKIPWORD=w removes word w from the ordinary chunks (it must then be run with ONLYWORD).
  long onlyW= getenv("ONLYWORD")? atol(getenv("ONLYWORD")) : -1, skipW= getenv("SKIPWORD")? atol(getenv("SKIPWORD")) : -1;
  int sub= getenv("SUB")? atoi(getenv("SUB")) : 0, nsub= getenv("NSUB")? atoi(getenv("NSUB")) : 1;
  for(size_t wi=0;wi<words.size();wi++){
    if(onlyW>=0){ if((long)wi!=onlyW) continue; } else { if((int)(wi%nw)!=wid) continue; if((long)wi==skipW){ printf("word %zu SKIPPED (run separately)\n",wi); continue; } }
    for(int p=0;p<n;p++) W[p]=(words[wi]>>p)&1; int v=0; for(int p=0;p<n;p++) if(W[p]) vix[p]=v++;
    mkIds(); bool tg=!ids.empty(); if(tg) nt++;
    ll bx=0, ac=0; bool fail=false;
    typedef pair<vector<double>,vector<double>> BX;
    // one step: 0 = excluded, 1 = accepted, 2 = split (children appended), 3 = fail
    auto step=[&](BX&B0,vector<BX>&out)->int{ auto lo=B0.first, hi=B0.second;
      if(test(lo,hi)) return 0;
      int bi=-1; if(tg){ bool ok=false; double bu=1e300; for(size_t q=0;q<ids.size();q++){ double u=dispU(ids[q],lo,hi); if(u<bu){bu=u;bi=q;} if(u<UTHR){ok=true;break;} } if(ok) return 1; }
      int d=-1; double w=-1;
      for(int a=0;a<k;a++){ double ww=hi[a]-lo[a]; if(tg && ww<=0.1){ bool rel= sOI(lo[a],hi[a])>0; for(int c=0;c<k&&!rel;c++) if(c!=a && sII(lo[a],hi[a],lo[c],hi[c])>0) rel=true; if(!rel) continue; } if(tg && freeInner>0 && bi>=0 && ww<RTH){ bool fr=false; for(int z=0;z<ids[bi].nd;z++) if(vix[ids[bi].del[z]]==a && W[ids[bi].del[z]]) fr=true; if(fr) continue; } if(ww>w){w=ww;d=a;} }
      if(d<0||w<1e-10) return 3;
      double mid=lo[d]+(hi[d]-lo[d])*0.5; auto l2=lo,h2=hi; h2[d]=mid; l2[d]=mid; out.push_back({lo,h2}); out.push_back({l2,hi}); return 2; };
    vector<BX> st; st.push_back({vector<double>(k,0.0),vector<double>(k,CIN)});
    if(onlyW>=0 && nsub>1){ // breadth-first frontier, identical in every sub-worker
      vector<BX> fr=st; ll pre=0, pacc=0; bool pf=false;
      while(!fr.empty() && fr.size()<(size_t)(64*nsub)){ vector<BX> nx; for(auto&B0:fr){ pre++; int r=step(B0,nx); if(r==1) pacc++; if(r==3) pf=true; } fr.swap(nx); }
      if(sub==0){ bx+=pre; ac+=pacc; if(pf){ fail=true; fprintf(stderr,"CHECK FAIL word %zu\n",wi);} }
      st.clear(); for(size_t i=0;i<fr.size();i++) if((int)(i%nsub)==sub) st.push_back(fr[i]); reverse(st.begin(),st.end());
      printf("word %zu sub %d/%d frontier %zu mine %zu\n",wi,sub,nsub,fr.size(),st.size());
    }
    while(!st.empty()){ BX B0=st.back(); st.pop_back(); bx++; vector<BX> ch; int r=step(B0,ch);
      if(r==1) ac++; else if(r==3){ fail=true; fprintf(stderr,"CHECK FAIL word %zu\n",wi); break; } else if(r==2){ st.push_back(ch[1]); st.push_back(ch[0]); } }
    tot+=bx; totA+=ac; if(fail) bad++;
    if(tg||fail){ printf("word %zu mask %u %s boxes %lld accepted %lld%s\n",wi,words[wi],tg?"TARGET":"",bx,ac,fail?" FAIL":""); fflush(stdout);}
  }
  printf("CHECK m=%d worker %d/%d words %zu boxes %lld accepted %lld targetwords %d failwords %d\n",m,wid,nw,words.size(),tot,totA,nt,bad);
}
