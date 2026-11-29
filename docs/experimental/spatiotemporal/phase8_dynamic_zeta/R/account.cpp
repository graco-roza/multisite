#include <Rcpp.h>
#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
List st8_account_cpp(const NumericMatrix& x, const IntegerMatrix& before,
                     const IntegerMatrix& after, bool layers, bool crossed) {
  const int n = before.nrow(), q = before.ncol(), S = x.ncol();
  NumericMatrix endpoints(n, 10), components(n, 4), counts(n, 4), cross(n, 4);
  std::vector<double> initial(q), final(q), breaks;
  std::vector<int> first(q), last(q);
  for (int r = 0; r < n; ++r) {
    std::vector<double> sum0(q), sum1(q), low(q), high(q);
    double z0 = 0, z1 = 0, zl = 0, zg = 0, a0 = 0, a1 = 0;
    int UL = 0, UG = 0;
    for (int i=0; i<q; ++i) {
      first[i]=before(r,i)-1;
      last[i]=after(r,i)-1;
    }
    for (int s=0; s<S; ++s) {
      double b0=R_PosInf, b1=R_PosInf, bl=R_PosInf, bg=R_PosInf;
      for (int i=0; i<q; ++i) {
        const double u=x(first[i],s), v=x(last[i],s);
        sum0[i]+=u; sum1[i]+=v;
        b0=std::min(b0,u); b1=std::min(b1,v);
        if (crossed) {
          const double l=std::min(u,v), g=std::max(u,v);
          low[i]+=l; high[i]+=g;
          bl=std::min(bl,l); bg=std::min(bg,g);
        }
      }
      z0+=b0; z1+=b1;
      if (crossed) { zl+=bl; zg+=bg; UL+=(b0>b1); UG+=(b1>b0); }
    }
    for (int i=0; i<q; ++i) { a0+=sum0[i]/q; a1+=sum1[i]/q; }
    const double r0=*std::min_element(sum0.begin(),sum0.end());
    const double r1=*std::min_element(sum1.begin(),sum1.end());
    const double D0=a0>0 ? 1-z0/a0 : NA_REAL, D1=a1>0 ? 1-z1/a1 : NA_REAL;
    const double T0=r0>0 && !layers ? 1-z0/r0 : NA_REAL;
    const double T1=r1>0 && !layers ? 1-z1/r1 : NA_REAL;
    const std::array<double,10> info={D0,D1,z0,z1,a0,a1,T0,T1,D0-T0,D1-T1};
    for (int j=0; j<10; ++j) endpoints(r,j)=info[j];
    for (int j=0; j<4; ++j) cross(r,j)=NA_REAL;
    if (!(a0>0 && a1>0)) {
      for (int j=0; j<4; ++j) components(r,j)=counts(r,j)=NA_REAL;
      continue;
    }

    // Normalize before multiplying to avoid overflow of the quotient denominator.
    const double L=(z0/a0)/a1/q, U=1/a1;
    for (int s=0; s<S; ++s) {
      breaks.assign(1,0);
      bool changed=false;
      for (int i=0; i<q; ++i) {
        initial[i]=x(first[i],s);
        final[i]=x(last[i],s);
        changed |= initial[i]!=final[i];
        if (layers) { breaks.push_back(initial[i]); breaks.push_back(final[i]); }
      }
      if (!changed) continue;
      if (layers) {
        std::sort(breaks.begin(),breaks.end());
        breaks.erase(std::unique(breaks.begin(),breaks.end()),breaks.end());
      } else breaks.push_back(1);
      std::array<double,4> value={0,0,0,0};
      for (std::size_t h=1; h<breaks.size(); ++h) {
        const double lower=breaks[h-1], width=breaks[h]-lower;
        int g=0,l=0,ub0=0,ub1=0;
        // > lower has exactly the values on the open interval to the next break.
        for (int i=0; i<q; ++i) {
          const bool u=initial[i]>lower, v=final[i]>lower;
          g+=!u && v; l+=u && !v; ub0+=u; ub1+=v;
        }
        const double loss = width*(U*(ub0==q && ub1<q)-L*l);
        const double gain = width*(L*g-U*(ub0<q && ub1==q));
        value[loss<0 ? 0 : 1]+=loss;
        value[gain<0 ? 2 : 3]+=gain;
      }
      for (int j=0; j<4; ++j) {
        components(r,j)+=value[j];
        counts(r,j)+=(value[j]!=0.0);
      }
    }
    if (crossed && r0>0 && r1>0) {
      const double m0=r0-z0, m1=r1-z1;
      const double ml=*std::min_element(low.begin(),low.end())-zl;
      const double mg=*std::min_element(high.begin(),high.end())-zg;
      const double TL=((z0/r0)*((ml-m0+m1-mg)/2)+(m0/r0)*UL)/r1;
      const double TG=((z0/r0)*((mg-m0+m1-ml)/2)-(m0/r0)*UG)/r1;
      cross(r,0)=TL; cross(r,1)=TG;
      cross(r,2)=components(r,0)+components(r,1)-TL;
      cross(r,3)=components(r,2)+components(r,3)-TG;
    }
  }
  return List::create(_["endpoint"]=endpoints,_["four"]=components,_["taxa"]=counts,_["cross"]=cross);
}
