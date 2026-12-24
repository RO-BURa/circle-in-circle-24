// checkcoupled.cpp -- independent checker (B) for the count-coupled search.  Author: AI Assistant.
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
int n=N_ALL,m,k; int W[32], vix[32]; ll Q_OO;
static ll sOI(double rl,double rh){ if(sub_d(B_LO,rh)>=2) return 0; if(rl<=0) return 0; double g=max(g_up(rl,B_HI),g_up(rh,B_HI)); if(g>=1) return 0; if(g<-1) return -1; return acosLo(g); }
static ll sII(double rl,double rh,double sl,double sh){ if(add_u(rh,sh)<2) return -1; if(sub_d(sl,rh)>=2||sub_d(rl,sh)>=2) return 0; if(rl<=0||sl<=0) return 0;
  double g=max(max(g_up(rl,sl),g_up(rl,sh)),max(g_up(rh,sl),g_up(rh,sh))); if(g>=1) return 0; if(g<-1) return -1; return acosLo(g); }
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
// ---------------- count-coupled check (written separately from coupled.cpp) ----------------
// Inner points 0..k-1 in angular order; X[i][j] lower bound (units 2^-36) on theta_j - theta_i (i>j: wrap, includes -2pi);
// S[i][j] lower bound on (theta_j - a p_j) - (theta_i - a p_i); C[i][j] upper bound on p_j - p_i (p = outer prefix counts).
// a = ALPHA_B is a certified lower bound of 2 asin(1/b) in units.
static ll ALPHA_B; static ll X[32][32], S[32][32]; static ll C[32][32];
static ll fdiv(ll x,ll y){ ll q=x/y; if((x%y!=0)&&((x<0)!=(y<0))) q--; return q; }
// one longest-path / shortest-path closure, pivot order; returns true on a contradiction
static bool closeAll(){
  for(int p=0;p<k;p++){
    for(int i=0;i<k;i++){ ll xa=X[i][p], sa=S[i][p], ca=C[i][p];
      for(int j=0;j<k;j++){ ll v=xa+X[p][j]; if(v>X[i][j]) X[i][j]=v; v=sa+S[p][j]; if(v>S[i][j]) S[i][j]=v; v=ca+C[p][j]; if(v<C[i][j]) C[i][j]=v; } }
    if(X[p][p]>0||S[p][p]>0||C[p][p]<0) return true; }
  for(int i=0;i<k;i++) if(X[i][i]>0||S[i][i]>0||C[i][i]<0) return true;
  return false;
}
static int checkNode(vector<double>&lo,vector<double>&hi,vector<ll>&cnt){ // cnt[i*k+j] = C bound kept in the node
  for(int round=0;round<10;round++){
    // smallest radius on label 0 (labels may be rotated freely)
    double mh=hi[0]; for(int i=1;i<k;i++) mh=min(mh,hi[i]); hi[0]=mh; for(int i=1;i<k;i++) lo[i]=max(lo[i],lo[0]);
    for(int i=0;i<k;i++) if(lo[i]>hi[i]) return 1;
    { vector<double> h(hi); sort(h.begin(),h.end()); double q=0;
      for(int j=1;j<=k;j++){ if(j<=14 && h[j-1]<sub_d(RL[j],1.0)) return 1; q=add_u(q,mul_u(h[j-1],h[j-1])); if(q<0.5*(double)(j*(j-1))) return 1; } }
    vector<ll> ho(k); vector<vector<ll>> hii(k,vector<ll>(k,0));
    for(int a=0;a<k;a++){ ho[a]=sOI(lo[a],hi[a]); if(ho[a]<0) return 1; if(m>0 && 2*ho[a]+(ll)(m-1)*ALPHA_B>TWOPI_B) return 1;
      for(int c=0;c<a;c++){ ll s=sII(lo[a],hi[a],lo[c],hi[c]); if(s<0) return 1; hii[a][c]=hii[c][a]=s; } }
    for(int i=0;i<k;i++) for(int j=0;j<k;j++) C[i][j]=cnt[i*k+j];
    for(int i=0;i<k;i++) for(int j=0;j<k;j++){
      if(i==j){ X[i][j]=0; S[i][j]=0; continue; }
      ll wrap= i>j? 1:0; ll lo_c=m*wrap-C[j][i], hi_c=C[i][j]+m*wrap; if(lo_c>hi_c) return 1;
      ll arc=hii[i][j]; if(lo_c>0) arc=max(arc,ho[i]+ho[j]+(lo_c-1)*ALPHA_B);
      X[i][j]=arc-wrap*TWOPI_B;
      // lower bound of arc - a*c over the admissible c
      ll v1=hii[i][j]-ALPHA_B*hi_c, v2;
      if(hi_c==0) v2=hii[i][j]; else if(lo_c>=1) v2=ho[i]+ho[j]-ALPHA_B; else v2=min(hii[i][j],ho[i]+ho[j]-ALPHA_B);
      S[i][j]=max(v1,v2)-wrap*(TWOPI_B-ALPHA_B*(ll)m); }
    for(int pass=0;pass<10;pass++){
      if(closeAll()) return 1;
      bool any=false;
      for(int i=0;i<k;i++) for(int j=0;j<k;j++){ if(i==j) continue;
        ll t=X[i][j]-ALPHA_B*C[i][j]; if(t>S[i][j]){ S[i][j]=t; any=true; }
        ll c=fdiv(-X[j][i]-S[i][j],ALPHA_B); if(c<C[i][j]){ C[i][j]=c; any=true; if(c< -100000) return 1; }
        ll x=S[i][j]-ALPHA_B*C[j][i]; if(x>X[i][j]){ X[i][j]=x; any=true; }
        ll wrap= i>j? 1:0; ll lo_c=m*wrap-C[j][i]; if(lo_c>C[i][j]+m*wrap) return 1;
        if(lo_c>0){ ll x2=ho[i]+ho[j]+(lo_c-1)*ALPHA_B-wrap*TWOPI_B; if(x2>X[i][j]){ X[i][j]=x2; any=true; } } }
      if(!any) break;
    }
    if(closeAll()) return 1;
    for(int i=0;i<k;i++) for(int j=0;j<k;j++) cnt[i*k+j]=C[i][j];
    // radius contraction against inner partners
    bool ch=false;
    for(int v=0;v<k;v++) for(int j=0;j<k;j++){ if(j==v) continue;
      ll L=X[v][j], H=-X[j][v];
      ll sh=0; while(L+sh<0) sh+=TWOPI_B; while(L+sh>=TWOPI_B) sh-=TWOPI_B; ll L2=L+sh, H2=H+sh;
      { bool odd=false; for(int q=0;q<3;q++){ ll a=PI_LOB+q*TWOPI_B-8, b=PI_HIB+q*TWOPI_B+8; if(L2<=b && H2>=a) odd=true; } if(odd) continue; }
      auto dd=[&](ll t){ ll a=t%TWOPI_B; if(a<0)a+=TWOPI_B; return min(a,TWOPI_B-a)+8; };
      ll del=max(dd(L2),dd(H2)); if(del>=PI_LOB) continue;
      { double cc=cos((double)del*UNIT), ss=1-cc*cc, pa=-1e300, pb=1e300; bool okq=true;
        for(double sv: {lo[j],hi[j]}){ double q=4-sv*sv*ss; if(q<=0){okq=false;break;} double r=sqrt(q); pa=max(pa,sv*cc-r); pb=min(pb,sv*cc+r); }
        if(!okq) continue; pa-=1e-9; pb+=1e-9; if(!((lo[v]>pa&&lo[v]<pb)||(hi[v]>pa&&hi[v]<pb))) continue; }
      double a1,b1,a2,b2; if(!(forb(lo[j],lo[j],del,a1,b1)&&forb(hi[j],hi[j],del,a2,b2))) continue;
      double fa=max(a1,a2), fb=min(b1,b2); if(!(fa<fb)) continue;
      if(lo[v]>fa&&hi[v]<fb) return 1;
      double ol=lo[v], oh=hi[v];
      if(lo[v]>fa&&lo[v]<fb) lo[v]=fb; if(hi[v]>fa&&hi[v]<fb) hi[v]=fa; if(lo[v]>hi[v]) return 1;
      if(lo[v]>ol+1e-13||hi[v]<oh-1e-13) ch=true; }
    if(!ch) break;
  }
  return 0;
}
int main(int argc,char**argv){
  fesetround(FE_UPWARD); if(fegetround()!=FE_UPWARD){ fprintf(stderr,"cannot set rounding mode\n"); return 2; }
  initCos(); m=atoi(argv[1]); k=n-m; int wid=argc>2?atoi(argv[2]):0, nw=argc>3?atoi(argv[3]):1;
  { long double s=(long double)(1LL<<SH); TWOPI_B=(ll)ceill(6.28318530717958647692528676655900577L*s)+1; PI_LOB=(ll)floorl(3.14159265358979323846264338327950288L*s)-1; PI_HIB=(ll)ceill(3.14159265358979323846264338327950288L*s)+1; }
  { double x=sub_u(1.0,div_d(2.0,mul_d(B_HI,B_HI))); ALPHA_B=acosLo(x); }
  if((ll)m*ALPHA_B>TWOPI_B){ printf("CHECKC m=%d worker %d/%d nodes 0 fail 0 (m*alpha>2pi)\n",m,wid,nw); return 0; }
  struct Nd{ vector<double> lo,hi; vector<ll> c; };
  Nd r; r.lo.assign(k,0.0); r.hi.assign(k,CIN); r.c.assign(k*k,0); for(int i=0;i<k;i++) for(int j=0;j<k;j++) r.c[i*k+j]= i<j? m:0;
  ll nodes=0; int fail=0;
  auto kids=[&](Nd&N,vector<Nd>&out){ // split the widest radius; counts only when all radii are narrow
    if(checkNode(N.lo,N.hi,N.c)) return;
    int d=0; for(int i=1;i<k;i++) if(N.hi[i]-N.lo[i]>N.hi[d]-N.lo[d]) d=i;
    if(N.hi[d]-N.lo[d]<1e-4){ int ci=-1; ll rg=0; for(int i=0;i<k;i++){ int j=(i+1)%k; ll w=i>j; ll l=m*w-N.c[j*k+i], h=N.c[i*k+j]+m*w; if(h-l>rg){rg=h-l;ci=i;} }
      if(ci>=0){ int j=(ci+1)%k; ll w=ci>j; ll l=m*w-N.c[j*k+ci], h=N.c[ci*k+j]+m*w, t=l+(h-l)/2; Nd A=N,B=N; A.c[ci*k+j]=t-m*w; B.c[j*k+ci]=m*w-t-1; out.push_back(A); out.push_back(B); return; } }
    if(N.hi[d]-N.lo[d]<1e-10){ fail++; fprintf(stderr,"CHECK FAIL node\n"); return; }
    double mid=N.lo[d]+(N.hi[d]-N.lo[d])*0.5; Nd A=N,B=N; A.hi[d]=mid; B.lo[d]=mid; out.push_back(A); out.push_back(B); };
  vector<Nd> fr{r}; ll pre=0;
  while(nw>1 && !fr.empty() && fr.size()<(size_t)(32*nw)){ vector<Nd> nx; for(auto&N:fr){ pre++; kids(N,nx);} fr.swap(nx); }
  int fail0=fail; if(wid!=0) fail=0; else nodes=pre;
  vector<Nd> st; for(size_t i=0;i<fr.size();i++) if((int)(i%nw)==wid) st.push_back(fr[i]);
  while(!st.empty()){ Nd N=st.back(); st.pop_back(); nodes++; vector<Nd> o; kids(N,o); for(int q=(int)o.size()-1;q>=0;q--) st.push_back(o[q]); }
  (void)fail0;
  printf("CHECKC m=%d k=%d worker %d/%d frontier %zu nodes %lld fail %d alpha %lld\n",m,k,wid,nw,fr.size(),nodes,fail,ALPHA_B);
}
