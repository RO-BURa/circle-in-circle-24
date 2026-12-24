// coupled.cpp -- count-coupled branch-and-bound without word enumeration (prover A family).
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
// ---------------- count-coupled search ----------------
// The k inner points are labelled 0..k-1 in counterclockwise angular order, lifted so that
// theta_0 <= theta_1 <= ... <= theta_{k-1} < theta_0 + 2pi.  p_i = number of outer points (norm b) whose
// lifted angle lies between theta_0 and theta_i, so the arc i->j (j>i, or wrap j<i) contains
// c = p_j - p_i + m[i>j] outer points.  With a = A (a certified lower bound of the outer spacing alpha)
// and s_i = theta_i - a p_i we keep three matrices of bounds on differences x_j - x_i:
//   Dm  lower bounds on theta_j - theta_i (wrap pairs carry -2pi),
//   Tm  lower bounds on s_j - s_i,
//   Pm  upper bounds on p_j - p_i (integers).
// Every rule below only removes configurations that violate a necessary condition (see notes).
int n=N_ALL,m,k; ll A;
static ll Dm[32][32], Tm[32][32]; static ll hO[32], cI[32][32];
static inline ll floordiv(ll x,ll y){ return x>=0? x/y : -((-x+y-1)/y); }
long long nContract=0;
// returns 1 if the node is impossible; lo,hi,P may be tightened
static int testNode(vector<double>&lo,vector<double>&hi,vector<int>&P){
  auto Pr=[&](int i,int j)->int&{ return P[i*k+j]; };
  bool first=true;
  for(int iter=0;iter<10;iter++){
    // symmetry (rotation of labels): label 0 carries a smallest radius
    for(int i=1;i<k;i++){ if(hi[i]<hi[0]) hi[0]=hi[i]; }
    for(int i=1;i<k;i++){ if(lo[i]<lo[0]) lo[i]=lo[0]; if(lo[i]>hi[i]) return 1; }
    if(lo[0]>hi[0]) return 1;
    // rank bounds and second-moment bounds
    { vector<double> hs(hi); sort(hs.begin(),hs.end()); double s2=0;
      for(int j=1;j<=k;j++){ if(j<=14 && hs[j-1]<RLO[j]-1) return 1; s2=up(s2+up(hs[j-1]*hs[j-1])); if(s2<0.5*j*(j-1)) return 1; } }
    for(int i=0;i<k;i++){ hO[i]=sepOI(lo[i],hi[i]); if(hO[i]<0) return 1; if(m>=1 && 2*hO[i]+(ll)(m-1)*A>TWOPI_U) return 1; }
    for(int i=0;i<k;i++){ cI[i][i]=0; for(int j=i+1;j<k;j++){ ll s=sepII(lo[i],hi[i],lo[j],hi[j]); if(s<0) return 1; cI[i][j]=cI[j][i]=s; } }
    // base bounds from radii and current counts
    for(int i=0;i<k;i++) for(int j=0;j<k;j++){ if(i==j){ if(first){Dm[i][i]=0;Tm[i][i]=0;} continue; }
      int w= i>j; ll cmin=-Pr(j,i)+(ll)m*w, cmax=Pr(i,j)+(ll)m*w; if(cmin>cmax) return 1;
      ll L=cI[i][j]; if(cmin>=1) L=max(L,hO[i]+hO[j]+(cmin-1)*A);
      ll d=L-w*TWOPI_U; if(first||d>Dm[i][j]) Dm[i][j]=d;
      ll base=cI[i][j]-A*cmax; ll alt= cmin>=1? hO[i]+hO[j]-A : (cmax==0? cI[i][j] : min(cI[i][j],hO[i]+hO[j]-A)); base=max(base,alt);
      ll t=base-w*(TWOPI_U-A*(ll)m); if(first||t>Tm[i][j]) Tm[i][j]=t; }
    first=false;
    for(int round=0;round<8;round++){
      for(int t=0;t<k;t++) for(int i=0;i<k;i++){ ll a1=Dm[i][t], a2=Tm[i][t]; int a3=Pr(i,t);
        for(int j=0;j<k;j++){ ll v=a1+Dm[t][j]; if(v>Dm[i][j]) Dm[i][j]=v; v=a2+Tm[t][j]; if(v>Tm[i][j]) Tm[i][j]=v; int u=a3+Pr(t,j); if(u<Pr(i,j)) Pr(i,j)=u; } }
      for(int i=0;i<k;i++) if(Dm[i][i]>0||Tm[i][i]>0||Pr(i,i)<0) return 1;
      bool ch=false;
      for(int i=0;i<k;i++) for(int j=0;j<k;j++) if(i!=j){
        ll t=Dm[i][j]-A*(ll)Pr(i,j); if(t>Tm[i][j]){Tm[i][j]=t;ch=true;}
        ll pm=floordiv(-Dm[j][i]-Tm[i][j],A); if(pm<Pr(i,j)){ if(pm<-1000000) return 1; Pr(i,j)=(int)pm; ch=true; }
        ll d=Tm[i][j]-A*(ll)Pr(j,i); if(d>Dm[i][j]){Dm[i][j]=d;ch=true;}
        int w=i>j; ll cmin=-Pr(j,i)+(ll)m*w, cmax=Pr(i,j)+(ll)m*w; if(cmin>cmax) return 1;
        if(cmin>=1){ ll dd=hO[i]+hO[j]+(cmin-1)*A-w*TWOPI_U; if(dd>Dm[i][j]){Dm[i][j]=dd;ch=true;} }
      }
      if(!ch) break;
    }
    for(int i=0;i<k;i++) if(Dm[i][i]>0||Tm[i][i]>0||Pr(i,i)<0) return 1;
    // radius contraction from angular upper bounds between inner points (as in the word prover)
    bool changed=false;
    for(int v=0;v<k;v++) for(int j=0;j<k;j++) if(j!=v){
      ll L=Dm[v][j], H=-Dm[j][v];
      bool hitPi=false; for(int kk=-2;kk<=2;kk++){ ll c1=PI_LO_U+kk*TWOPI_U, c2=PI_HI_U+kk*TWOPI_U; if(L<=c2+3 && H>=c1-3) hitPi=true; }
      if(hitPi) continue;
      auto dist=[&](ll t){ ll tt=((t%TWOPI_U)+TWOPI_U)%TWOPI_U; ll a=tt, b2=TWOPI_U-tt; return min(a,b2)+2; };
      ll dmax=max(dist(L),dist(H)); if(dmax>=PI_LO_U) continue;
      { double Ca=cos((double)dmax*UNIT), S2=1-Ca*Ca; double a1,b1,a2,b2;
        auto apx=[&](double s,double&x,double&y)->bool{ double q=4-s*s*S2; if(q<=0) return false; double sq=sqrt(q); x=s*Ca-sq; y=s*Ca+sq; return true; };
        if(!(apx(lo[j],a1,b1)&&apx(hi[j],a2,b2))) continue; double ea=max(a1,a2)-1e-9, eb=min(b1,b2)+1e-9;
        bool hitLo= lo[v]>ea && lo[v]<eb, hitHi= hi[v]>ea && hi[v]<eb; if(!hitLo && !hitHi) continue; }
      double a1,b1,a2,b2; bool o1=forbidden(mk(lo[j]),dmax,a1,b1), o2=forbidden(mk(hi[j]),dmax,a2,b2); if(!(o1&&o2)) continue;
      double fa=max(a1,a2), fb=min(b1,b2); if(!(fa<fb)) continue;
      double l0=lo[v],h0=hi[v];
      if(lo[v]>fa && hi[v]<fb) return 1;
      if(lo[v]>fa && lo[v]<fb) lo[v]=fb;
      if(hi[v]>fa && hi[v]<fb) hi[v]=fa;
      if(lo[v]>hi[v]) return 1;
      if(hi[v]<h0-1e-12||lo[v]>l0+1e-12){ changed=true; nContract++; }
    }
    if(!changed) break;
  }
  return 0;
}
int main(int argc,char**argv){
  m=atoi(argv[1]); k=n-m; double WT=argc>2?atof(argv[2]):1.0; long long MAXN=argc>3?atoll(argv[3]):(long long)4e18;
  { I B=mk(B_HI); I x=sub(mk(1),divi(mk(2),sqrI(B))); A=acosLoUnits(x.hi); }
  if(getenv("TESTCSTAR")){ // soundness self-test: the optimal configuration must never be excluded
    double eps=atof(getenv("TESTCSTAR"));
    vector<pair<double,int>> pts; for(int t=0;t<CORE_N;t++){ double a=0.5*(CSTAR[t].alo+CSTAR[t].ahi); if(a<0) a+=6.283185307179586; pts.push_back({a,t}); }
    sort(pts.begin(),pts.end()); vector<int> inn; vector<double> ang; for(auto&q:pts) if(!CSTAR[q.second].outer){ inn.push_back(q.second); ang.push_back(q.first);} 
    m=CORE_N-(int)inn.size(); k=inn.size(); { I B=mk(B_HI); I x=sub(mk(1),divi(mk(2),sqrI(B))); A=acosLoUnits(x.hi); }
    int s0=0; for(int i=0;i<k;i++) if(CSTAR[inn[i]].rlo<CSTAR[inn[s0]].rlo) s0=i;
    vector<double> lo(k),hi(k); vector<int> cnt(k,0);
    for(int i=0;i<k;i++){ int t=inn[(s0+i)%k]; lo[i]=max(0.0,CSTAR[t].rlo-eps); hi[i]=min(CIN,CSTAR[t].rhi+eps);
      double a0=ang[(s0+i)%k], a1=ang[(s0+i+1)%k]; if(a1<=a0) a1+=6.283185307179586;
      for(auto&q:pts) if(CSTAR[q.second].outer){ double b=q.first; while(b<=a0) b+=6.283185307179586; if(b<a1) cnt[i]++; } }
    for(int mode=0;mode<2;mode++){ vector<int> P(k*k); for(int i=0;i<k;i++) for(int j=0;j<k;j++) P[i*k+j]= i<j? m:0;
      if(mode==1){ vector<int> pre(k+1,0); for(int i=0;i<k;i++) pre[i+1]=pre[i]+cnt[i]; for(int i=0;i<k;i++) for(int j=0;j<k;j++) P[i*k+j]=pre[j]-pre[i]; }
      vector<double> l2=lo,h2=hi; int r=testNode(l2,h2,P); printf("TEST eps=%g mode=%s m=%d k=%d -> %s\n",eps,mode?"fixed-counts":"free-counts",m,k,r?"EXCLUDED (BUG)":"kept"); }
    return 0; }
  if((ll)m*A>TWOPI_U){ printf("SUMMARY m=%d excluded at root (m*alpha>2pi)\n",m); return 0; }
  int wid=argc>4?atoi(argv[4]):0, nw=argc>5?atoi(argv[5]):1;
  struct Node{ vector<double> lo,hi; vector<int> P; };
  ll nodes=0, rsplit=0, csplit=0; bool fail=false; size_t maxst=0;
  // expand: returns 0 if excluded, else pushes the two children onto out (A first, then B)
  auto expand=[&](Node&N, vector<Node>&out)->void{
    if(testNode(N.lo,N.hi,N.P)) return;
    double wmax=0; int d=-1; for(int i=0;i<k;i++){ double ww=N.hi[i]-N.lo[i]; if(ww>wmax){wmax=ww;d=i;} }
    int ci=-1; ll best=0, cmn=0, cmx=0;
    for(int i=0;i<k;i++){ int j=(i+1)%k; int w=i>j; ll cmin=-N.P[j*k+i]+(ll)m*w, cmax=N.P[i*k+j]+(ll)m*w; if(cmax-cmin>best){best=cmax-cmin;ci=i;cmn=cmin;cmx=cmax;} }
    if(ci>=0 && (wmax<WT || d<0)){
      int j=(ci+1)%k; int w=ci>j; ll t=(cmn+cmx)/2; csplit++;
      Node X=N, Y=N; X.P[ci*k+j]=(int)(t-(ll)m*w); Y.P[j*k+ci]=(int)((ll)m*w-t-1);
      out.push_back(std::move(X)); out.push_back(std::move(Y)); return; }
    if(d<0 || wmax<1e-9){ fail=true; fprintf(stderr,"FAIL node:"); for(int q=0;q<k;q++) fprintf(stderr," [%.12g,%.12g]",N.lo[q],N.hi[q]); fprintf(stderr,"\n"); return; }
    double mid=0.5*(N.lo[d]+N.hi[d]); rsplit++;
    Node X=N, Y=N; X.hi[d]=mid; Y.lo[d]=mid; out.push_back(std::move(X)); out.push_back(std::move(Y)); };
  Node root; root.lo.assign(k,0.0); root.hi.assign(k,CIN); root.P.assign(k*k,0);
  for(int i=0;i<k;i++) for(int j=0;j<k;j++) root.P[i*k+j]= i<j? m : 0;
  // breadth-first frontier (identical in every worker), then each worker takes every nw-th frontier node
  vector<Node> front; front.push_back(root); ll pre=0;
  while(nw>1 && !front.empty() && front.size()<(size_t)(64*nw)){ vector<Node> nx; for(auto&N:front){ pre++; expand(N,nx); } front.swap(nx); }
  if(wid==0) nodes+=pre; else { rsplit=0; csplit=0; fail=false; }
  vector<Node> st; for(size_t i=0;i<front.size();i++) if((int)(i%nw)==wid) st.push_back(front[i]);
  reverse(st.begin(),st.end());
  ll fronts=st.size();
  while(!st.empty()){ Node N=std::move(st.back()); st.pop_back(); nodes++; maxst=max(maxst,st.size());
    if(nodes>MAXN){ printf("ABORT nodes>%lld stack %zu\n",MAXN,st.size()); break; }
    vector<Node> ch; expand(N,ch); if(ch.size()==2){ st.push_back(std::move(ch[1])); st.push_back(std::move(ch[0])); } }
  printf("WORKER %d/%d frontier %zu mine %lld\n",wid,nw,front.size(),fronts);
  printf("SUMMARY m=%d k=%d nodes %lld rsplit %lld csplit %lld fail %d maxstack %zu contractions %lld A %lld\n",m,k,nodes,rsplit,csplit,(int)fail,maxst,nContract,A);
}
