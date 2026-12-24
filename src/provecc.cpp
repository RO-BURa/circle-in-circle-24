// provecc.cpp -- rigorous branch-and-bound for n equal circles in a circle (prover A, generic version; up to two free inner points).
// Author: AI Assistant.
// Setting (after radial projection, see notes): 21 points, m "outer" at norm b* exactly,
// k=21-m "inner" with norm in [0, CIN], CIN=3.3125 >= c(b*)=b*-4/b*.  Pairwise distance >= 2.
// For every cyclic inner/outer pattern (word, up to rotation+reflection) and every box of inner radii,
// the box is EXCLUDED (no configuration) or ACCEPTED (the 19 core points are within UTHR of C*).
// Arithmetic: interval arithmetic with outward widening by one ulp after each IEEE round-to-nearest op;
// angles are integers in units of 2^-40 rad; longest paths (Floyd-Warshall) are exact int64.
#include <bits/stdc++.h>
// configuration header (CSTAR, B_LO, B_HI, UTHR, CIN, N_ALL, CORE_N, ANCHOR_IDX) is passed with -include
using namespace std;
typedef long long ll;
// outward rounding: an IEEE round-to-nearest result r of an exact value v has |v-r| <= 2^-53|r| + 2^-1075;
// subtracting/adding 2.3e-16|r| + 1e-300 (> one ulp) moves past v.
static inline double dn(double x){ return x-(fabs(x)*2.3e-16+1e-300); }
static inline double up(double x){ return x+(fabs(x)*2.3e-16+1e-300); }
struct I{ double lo,hi; };
static inline I mk(double a){ return {a,a}; }
static inline I add(I a,I b){ return {dn(a.lo+b.lo),up(a.hi+b.hi)}; }
static inline I sub(I a,I b){ return {dn(a.lo-b.hi),up(a.hi-b.lo)}; }
static inline I mul(I a,I b){ double p[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi}; double l=p[0],h=p[0]; for(int i=1;i<4;i++){l=min(l,p[i]);h=max(h,p[i]);} return {dn(l),up(h)}; }
static inline I divi(I a,I b){ assert(b.lo>0); double p[4]={a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi}; double l=p[0],h=p[0]; for(int i=1;i<4;i++){l=min(l,p[i]);h=max(h,p[i]);} return {dn(l),up(h)}; }
static inline I sqrI(I a){ if(a.lo>=0) return {dn(a.lo*a.lo),up(a.hi*a.hi)}; if(a.hi<=0) return {dn(a.hi*a.hi),up(a.lo*a.lo)}; return {0,up(max(a.lo*a.lo,a.hi*a.hi))}; }
static inline I sqrtI(I a){ assert(a.lo>=0); return {max(0.0,dn(sqrt(a.lo))),up(sqrt(a.hi))}; }
// rigorous enclosure of cos(t), t in [0, 3.2]: Taylor to degree 40 + remainder
static I cosI(double t){
  // alternating Taylor series; we sum terms j=0..N where the first omitted term |t|^(2N+2)/(2N+2)! < 1e-24
  // (for t<=3.2 the terms decrease from j>=2, so the tail is bounded by the first omitted term).
  assert(t>=0 && t<=3.2);
  I x=mk(t), x2=sqrI(x), term=mk(1), s=mk(1);
  for(int j=1;j<=24;j++){ term=mul(term,x2); term=divi(term,mk((double)((2*j-1)*(2*j))));
    if(term.hi<1e-25 && j>=3) { return {dn(s.lo-1e-24),up(s.hi+1e-24)}; }
    if(j%2) s=sub(s,term); else s=add(s,term); }
  return {dn(s.lo-1e-24),up(s.hi+1e-24)};
}
const ll UNIT_INV=1LL<<40; const double UNIT=1.0/(double)UNIT_INV;
// largest q with q*UNIT <= acos(x) guaranteed, for x in [-1,1)
static ll acosLoUnits_(double x);
static std::unordered_map<double,ll> acosCache;
static ll acosLoUnits(double x){ // memoised (the value depends only on x)
  auto it=acosCache.find(x); if(it!=acosCache.end()) return it->second;
  if(acosCache.size()>4000000) acosCache.clear();
  ll q=acosLoUnits_(x); acosCache.emplace(x,q); return q; }
static ll acosLoUnits_(double x){
  if(x>=1) return 0;
  double c=acos(x); ll q=(ll)floor((c-1e-12)*(double)UNIT_INV); if(q<0) q=0;
  while(q>0){ I cv=cosI((double)q*UNIT); if(cv.lo>=x) return q; q-=(1LL<<14); if(q<0) q=0; }
  return 0;
}
// proven optimal container radii R_j (j unit circles), lower bounds (truncated), j=1..14
static const double RLO[15]={0,1,2,2.154700,2.414213,2.701301,3,3,3.304761,3.613125,3.813025,3.923804,4.029601,4.236067,4.328428};
// separation lower bounds in units; -1 = pair impossible
static ll Q_OO;
static ll sepOI(double rlo,double rhi){
  // inner radius r in [rlo,rhi], outer at b in [B_LO,B_HI]
  if(sub(mk(B_LO),mk(rhi)).lo>=2) return 0;           // b-r >= 2: no angular constraint
  if(rlo<=0) return 0;
  double gmax=-1e300;
  for(double r: {rlo,rhi}){ I R=mk(r), B=mk(B_HI); I g=divi(sub(add(sqrI(R),sqrI(B)),mk(4)),mul(mk(2),mul(R,B))); gmax=max(gmax,g.hi); }
  if(gmax>=1) return 0; if(gmax<-1) return -1; return acosLoUnits(gmax);
}
static ll sepII(double rlo,double rhi,double slo,double shi){
  if(add(mk(rhi),mk(shi)).hi<2) return -1;
  if(sub(mk(slo),mk(rhi)).lo>=2 || sub(mk(rlo),mk(shi)).lo>=2) return 0;
  if(rlo<=0||slo<=0) return 0;
  double gmax=-1e300;
  for(double r: {rlo,rhi}) for(double s: {slo,shi}){ I R=mk(r),S=mk(s); I g=divi(sub(add(sqrI(R),sqrI(S)),mk(4)),mul(mk(2),mul(R,S))); gmax=max(gmax,g.hi); }
  if(gmax>=1) return 0; if(gmax<-1) return -1; return acosLoUnits(gmax);
}
// forbidden open interval (fa,fb) for r, given partner radius interval S and angular distance <= delta (units).
// returns false if none.  r forbidden iff r^2+s^2-2 r s cos(dt) < 4 for the actual s and the actual distance dt<=delta.
static bool forbidden(I S,ll deltaU,double &fa,double &fb){
  if(deltaU>=PI_LO_U) return false;
  double C=cosI((double)deltaU*UNIT).lo; if(C<=-1) return false; // cos(dt) >= cos(delta) >= C
  I one_m=sub(mk(1),sqrI(mk(C)));                       // 1-C^2 (sin^2 upper-ish); use interval
  I q=sub(mk(4),mul(sqrI(S),one_m)); if(q.lo<=0) return false;
  I sq=sqrtI(q); I sc=mul(S,mk(C));
  I A=sub(sc,sq), Bv=add(sc,sq);
  fa=A.hi; fb=Bv.lo; return fa<fb;
}
// Note on forbidden(): for fixed s and r, r^2+s^2-2rsC<4 <=> r in (sC-sqrt(4-s^2(1-C^2)), sC+sqrt(...)); for partner
// s ranging over an interval we need r forbidden for every s: callers intersect the results for s=slo and s=shi
// (the expression is convex in s), and for the outer radius b use the interval S=[B_LO,B_HI] whose
// enclosure (A.hi, Bv.lo) is valid for every b in it.
static double RTH= getenv("RTH")? atof(getenv("RTH")) : 1e-3; // splitting heuristic only: free (rattler) dims narrower than RTH are not split
int n=N_ALL,m,k; int W[32]; int vid[32];
static ll D[32][32];
long long nContract=0;
static ll cOI[32], cII[32][32]; // direct separation lower bounds of the last tested box
// returns 1 excluded, 0 otherwise; lo/hi may be contracted
static int testBox(vector<double>&lo,vector<double>&hi){
  for(int iter=0;iter<8;iter++){
    vector<double> hs(hi); sort(hs.begin(),hs.end());
    for(int j=1;j<=k&&j<=14;j++) if(hs[j-1]<RLO[j]-1) return 1;
    for(int a=0;a<k;a++){ cOI[a]=sepOI(lo[a],hi[a]); if(cOI[a]<0) return 1; }
    for(int a=0;a<k;a++) for(int b2=a+1;b2<k;b2++){ ll s=sepII(lo[a],hi[a],lo[b2],hi[b2]); if(s<0) return 1; cII[a][b2]=cII[b2][a]=s; }
    for(int i=0;i<n;i++){ D[i][i]=0; for(int j=i+1;j<n;j++){ ll s;
        if(!W[i]&&!W[j]) s=Q_OO;
        else if(!W[i]) s=cOI[vid[j]];
        else if(!W[j]) s=cOI[vid[i]];
        else s=cII[vid[i]][vid[j]];
        D[i][j]=s; D[j][i]=s-TWOPI_U; } }
    for(int t=0;t<n;t++) for(int i=0;i<n;i++){ ll dit=D[i][t]; for(int j=0;j<n;j++){ ll v=dit+D[t][j]; if(v>D[i][j]) D[i][j]=v; } }
    for(int i=0;i<n;i++) if(D[i][i]>0) return 1;
    bool changed=false;
    for(int i=0;i<n;i++) if(W[i]){ int v=vid[i];
      for(int j=0;j<n;j++) if(j!=i){
        ll L=D[i][j], H=-D[j][i];                    // theta_j - theta_i in [L,H] (units)
        // max angular distance over [L,H]; shift into [-2pi,2pi]
        ll dmax;
        auto contains=[&](ll a){ return L<=a && a<=H; };
        bool hitPi=false; for(int kk=-2;kk<=2;kk++){ ll c1=PI_LO_U+kk*TWOPI_U, c2=PI_HI_U+kk*TWOPI_U; if(L<=c2+3 && H>=c1-3) hitPi=true; }
        if(hitPi) continue;
        // no multiple of pi(odd) inside: the distance function is monotone on [L,H] pieces; bound by endpoint distances
        auto dist=[&](ll t){ ll tt=((t%TWOPI_U)+TWOPI_U)%TWOPI_U; ll a=tt, b2=TWOPI_U-tt; return min(a,b2)+2; }; // +2 units slack for 2pi rounding
        dmax=max(dist(L),dist(H));
        double fa,fb; bool ok;
        { // fast non-rigorous pre-filter: skip when the (padded) forbidden interval cannot change [lo,hi].
          // Skipping a contraction is always sound; the rigorous computation below decides every real change.
          if(dmax>=PI_LO_U) continue;
          double Ca=cos((double)dmax*UNIT), S2=1-Ca*Ca; double ea,eb;
          auto apx=[&](double s,double&a2,double&b2)->bool{ double q=4-s*s*S2; if(q<=0) return false; double sq=sqrt(q); a2=s*Ca-sq; b2=s*Ca+sq; return true; };
          bool okA;
          if(!W[j]) okA=apx(B_HI,ea,eb);
          else { double a1,b1,a2,b2; okA=apx(lo[vid[j]],a1,b1)&&apx(hi[vid[j]],a2,b2); ea=max(a1,a2); eb=min(b1,b2); }
          if(!okA) continue; ea-=1e-9; eb+=1e-9;
          bool hitLo= lo[v]>ea && lo[v]<eb, hitHi= hi[v]>ea && hi[v]<eb;
          if(!hitLo && !hitHi) continue; }
        if(!W[j]) ok=forbidden({B_LO,B_HI},dmax,fa,fb);
        else { double a1,b1,a2,b2; bool o1=forbidden(mk(lo[vid[j]]),dmax,a1,b1), o2=forbidden(mk(hi[vid[j]]),dmax,a2,b2); ok=o1&&o2; fa=max(a1,a2); fb=min(b1,b2); ok=ok&&fa<fb; }
        if(!ok) continue;
        double l0=lo[v],h0=hi[v];
        if(lo[v]>fa && hi[v]<fb) return 1;
        if(lo[v]>fa && lo[v]<fb) lo[v]=fb;
        if(hi[v]>fa && hi[v]<fb) hi[v]=fa;
        if(lo[v]>hi[v]) return 1;
        if(lo[v]!=l0||hi[v]!=h0){ if(hi[v]<h0-1e-12||lo[v]>l0+1e-12) changed=true; nContract++; }
      } }
    if(!changed) break;
  }
  return 0;
}
// ---------- target identification ----------
struct Ident{ int dir; int pos[CORE_N]; int del[3]; int ndel; };
vector<Ident> idents; int nDelIn=0;
void buildIdents(){
  idents.clear();
  int nOutC=0; for(int t=0;t<CORE_N;t++) nOutC+=CSTAR[t].outer; int nInC=CORE_N-nOutC;
  int dOut=m-nOutC, dIn=k-nInC; nDelIn=dIn; if(dOut<0||dIn<0||dOut>1||dIn>2) return;
  vector<int> ins,outs; for(int p=0;p<n;p++) (W[p]?ins:outs).push_back(p);
  vector<vector<int>> inSets; if(dIn==0) inSets.push_back({});
  else if(dIn==1) for(int a:ins) inSets.push_back({a});
  else for(size_t i=0;i<ins.size();i++) for(size_t j=i+1;j<ins.size();j++) inSets.push_back({ins[i],ins[j]});
  vector<int> dOuts= dOut? outs : vector<int>{-1};
  for(auto&A:inSets) for(int b2:dOuts){
    vector<int> dl=A; if(b2>=0) dl.push_back(b2);
    vector<int> rest; for(int p=0;p<n;p++) if(find(dl.begin(),dl.end(),p)==dl.end()) rest.push_back(p); int L=rest.size(); if(L!=CORE_N) continue;
    for(int dir=0;dir<2;dir++) for(int s0=0;s0<L;s0++){ Ident I0; I0.dir=dir; I0.ndel=dl.size(); for(size_t q=0;q<dl.size();q++) I0.del[q]=dl[q]; bool ok=true;
      for(int t=0;t<L;t++){ int idx= dir==0? (s0+t)%L : (s0-t+L)%L; int p=rest[idx]; I0.pos[t]=p; if((CSTAR[t].outer==1)!=(W[p]==0)){ok=false;break;} }
      if(ok) idents.push_back(I0); }
  }
}
// rigorous upper bound on max displacement of core vs C* for identification id (needs D from testBox)
static double coreU(const Ident&I0,const vector<double>&lo,const vector<double>&hi){
  int a=I0.pos[ANCHOR_IDX]; double U=0;
  for(int t=0;t<CORE_N;t++){ int p=I0.pos[t];
    double rl,rh; if(W[p]){ rl=lo[vid[p]]; rh=hi[vid[p]]; } else { rl=B_LO; rh=B_HI; }
    double dr=max(sub(mk(rh),mk(CSTAR[t].rlo)).hi, sub(mk(CSTAR[t].rhi),mk(rl)).hi); dr=max(dr,0.0);
    double dth=0;
    if(p!=a){
      // theta_p - theta_a in [L,H] units -> radians (exact scaling)
      double Lr=(double)D[a][p]*UNIT, Hr=(double)(-D[p][a])*UNIT;
      double best=1e300;
      for(int kk=-1;kk<=1;kk++){
        // C* relative angle (sign by direction) shifted by kk*2pi ; 2pi enclosure
        I tw={dn(6.283185307179586),up(6.283185307179587)};
        I T= I0.dir==0? I{CSTAR[t].alo,CSTAR[t].ahi} : I{-CSTAR[t].ahi,-CSTAR[t].alo};
        T=add(T,mul(mk((double)kk),tw));
        double dev=max(sub(mk(Hr),mk(T.lo)).hi, sub(mk(T.hi),mk(Lr)).hi);
        best=min(best,dev);
      }
      dth=max(best,0.0);
    }
    double term=add(mk(dr),mul(mk(CSTAR[t].rhi),mk(dth))).hi;
    U=max(U,term);
  }
  return U;
}
int main(int argc,char**argv){
  m=atoi(argv[1]); k=n-m; int wid=argc>2?atoi(argv[2]):0, nw=argc>3?atoi(argv[3]):1; const char* certf=argc>4?argv[4]:nullptr;
  double MINW=1e-9;
  { I B=mk(B_HI); I x=sub(mk(1),divi(mk(2),sqrI(B))); Q_OO=acosLoUnits(x.hi); }
  // words
  vector<vector<int>> words; { vector<int> sel(n,0); fill(sel.begin(),sel.begin()+k,1); sort(sel.begin(),sel.end());
    do{ vector<int> best=sel; for(int s=0;s<n;s++){ vector<int> a(n),c(n); for(int i=0;i<n;i++){a[i]=sel[(i+s)%n]; c[i]=sel[(s-i+n)%n];} best=min(best,min(a,c)); }
        if(best==sel) words.push_back(sel); }while(next_permutation(sel.begin(),sel.end())); }
  FILE* cf= certf? fopen(certf,"w"): nullptr;
  ll totBoxes=0, totAcc=0; int nTarget=0, fails=0;
  for(size_t wi=0;wi<words.size();wi++){ if((int)(wi%nw)!=wid) continue;
    for(int p=0;p<n;p++) W[p]=words[wi][p]; int v=0; for(int p=0;p<n;p++) if(W[p]) vid[p]=v++;
    buildIdents(); bool target=!idents.empty(); if(target) nTarget++;
    string cert; ll bx=0, acc=0; bool fail=false;
    // recursive DFS with explicit stack; cert in preorder
    struct Node{ vector<double> lo,hi; };
    vector<Node> st; st.push_back({vector<double>(k,0.0),vector<double>(k,CIN)});
    while(!st.empty()){ Node N=st.back(); st.pop_back(); bx++;
      if(getenv("VERB") && bx%2000==0){ fprintf(stderr,"bx %lld acc %lld stack %zu box:",bx,acc,st.size()); for(int q=0;q<k;q++) fprintf(stderr," [%.6g,%.6g]",N.lo[q],N.hi[q]); fprintf(stderr,"\n"); }
      if(testBox(N.lo,N.hi)){ cert+='E'; continue; }
      int bestId=-1; if(target){ bool ok=false; double bu=1e300; for(size_t q=0;q<idents.size();q++){ double u=coreU(idents[q],N.lo,N.hi); if(u<bu){bu=u;bestId=q;} if(u<UTHR){ok=true;break;} } if(ok){ cert+='A'; acc++; continue; } }
      // choose split dim
      int d=-1; double w=-1;
      for(int p=0;p<n;p++) if(W[p]){ int q=vid[p]; double ww=N.hi[q]-N.lo[q]; bool rel= cOI[q]>0; for(int c=0;c<k;c++) if(c!=q && cII[q][c]>0) rel=true; if(target && !(rel||ww>0.1)) continue; if(target && nDelIn>0 && bestId>=0 && ww<RTH){ bool fr=false; for(int z=0;z<idents[bestId].ndel;z++) if(idents[bestId].del[z]==p) fr=true; if(fr) continue; } /* free (rattler) point of the closest identification: refine only coarsely */ if(ww>w){w=ww;d=q;} }
      if(d<0 || w<MINW){ fail=true; cert+='F'; fprintf(stderr,"FAIL word %zu box:",wi); for(int q=0;q<k;q++) fprintf(stderr," [%.12g,%.12g]",N.lo[q],N.hi[q]); fprintf(stderr,"\n"); continue; }
      double mid=0.5*(N.lo[d]+N.hi[d]); if(!(mid>N.lo[d]&&mid<N.hi[d])){ fail=true; cert+='F'; continue; }
      cert+=(char)('a'+d);
      Node A=N,B=N; A.hi[d]=mid; B.lo[d]=mid; st.push_back(B); st.push_back(A);
    }
    totBoxes+=bx; totAcc+=acc; if(fail) fails++;
    if(cf){ fprintf(cf,"W %zu ",wi); for(int p=0;p<n;p++) fprintf(cf,"%d",W[p]); fprintf(cf," %s\n",cert.c_str()); }
    if(true) { printf("word %zu ",wi); for(int p=0;p<n;p++) printf("%d",W[p]); printf(" %s boxes %lld accepted %lld%s\n", target?"TARGET":"", bx,acc, fail?" FAIL":""); fflush(stdout); }
  }
  if(cf) fclose(cf);
  printf("SUMMARY m=%d k=%d worker %d/%d words %zu boxes %lld accepted %lld targetwords %d failwords %d contractions %lld Q_OO %lld\n",m,k,wid,nw,words.size(),totBoxes,totAcc,nTarget,fails,nContract,Q_OO);
}
