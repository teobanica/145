// Exact q-only threshold for free increasing ground levels and two
// independent quadratic upper ladders with no ordering assumption.
// g++ -std=c++17 -O3 qlaw.cpp -o qlaw && ./qlaw
// Run next to qcerts.txt. No LP solver or floating point is used.
#ifdef NDEBUG
#error Run with assertions enabled
#endif
#include <fstream>
#include <climits>
#include <cstdlib>
static_assert(INT_MAX >= 2147483647);
#include <algorithm>
#include <array>
#include <vector>
#include <cstdint>
#include <cassert>
#include <iostream>
using namespace std;
using ll=long long;
constexpr int X[]={6538490,6502545,6463149,6324024,6319908,5310704,4995060,4551834,4017314,3981740,3439884,3044349,2880024,2030658,994049,0};
constexpr int Y[]={7085808,7055712,6832345,6463149,6218296,6011700,5784060,5756844,5557708,5105001,4889332,4311169,3806133,3439884,2583825,2571816,1287904,0};
constexpr int E[]={0,0,1328964,3279675,5800851,8824116,12264000};
constexpr int R=227268;
int T(int j){return j*(j+1)/2;}
// Each strip is l/d <= a + z*b <= h/d. Here d<=13 and z<=49,
// |l|,|h| < 8 million. Products of such bounds use at most 32 bits,
// while comparing rational endpoints needs less than 2*8e6*13*49*13^2.
// The two initial endpoints -1/0 and 1/0 represent unlimited bounds.
struct Entry{
 int l,h,d,z;
};
struct Fraction{
 ll p,d;
 bool operator<(const Fraction &v) const{return p*v.d<v.p*d;}
};
struct Result{
 int rank[7][8]={};
 int lo[6]={}, hi[6]={}, two[6]={};
};
struct List{
 int s,n; const int *x;
 Entry strips[18];
 ll cnt[8]={};
 Result data;
 vector<Result> out;
 bool strip(int i,int j,int k,int &m,Fraction &L,Fraction &H){
   int v=x[data.rank[i][k]]-x[data.rank[i][j]];
   Entry a={v-2*R,v+2*R,T(k)-T(j),T(k)+T(j)};
   for(int p=m-1;p>=0;p--){
     auto &b=strips[p];
     ll low=a.l*b.d-b.h*a.d, hi=a.h*b.d-b.l*a.d;
     ll den=(a.z-b.z)*a.d*b.d;
     if(!den){ if(low>0||hi<0)return false;continue;}
     if(den<0){den=-den;swap(low,hi);low=-low;hi=-hi;}
     L=max(L,Fraction{low,den}); H=min(H,Fraction{hi,den});
     if(H<L)return false;
   }
   strips[m++]=a;
   return true;
 }
 // Fill rows 6 to 1 from right to left. Below a cell, if occupied,
 // the rank must be larger. A new complete rectangle bounds the
 // discrepancy of its two column differences by 4R.
 void add(int i,int j,int available,int m,Fraction L,Fraction H){
    int start=max(1-s,i-1), end=min(6+s,i+1);
    auto &r=data.rank;
    if(j<start){
       if(i<6){
          int g=x[r[i][i]]-x[r[i+1][i]], h=x[r[i][i+1]]-x[r[i+1][i+1]];
          data.lo[i]=min(g,h);data.hi[i]=max(g,h);
       }
       if(i<5)data.two[i]=x[r[i][i+1]]-x[r[i+2][i+1]];
       ++cnt[i];
       if(i==1){out.push_back(data);return;}
       add(i-1,min(6+s,i),available,m,L,H);
       return;
    }
    int choices=available;
    if(i<6 && j>=i)choices &= (1<<r[i+1][j])-1;
    while(choices){
      int a=0;
      while(!(choices & (1<<a)))++a;
      choices&=choices-1;
      r[i][j]=a;
      if(j==i&&i<6){
        int u=x[a]-x[r[i+1][j]], v=x[r[i][j+1]]-x[r[i+1][j+1]];
        if(abs(u-v)>4*R)continue;
      }
      int m1=m;auto L1=L,H1=H;
      if(j<end && !strip(i,j,j+1,m1,L1,H1))continue;
      if(j+1<end && !strip(i,j,j+2,m1,L1,H1))continue;
      add(i,j-1,available^(1<<a),m1,L1,H1);
    }
 }
 List(int k):s(k),n(16+2*s),x(s?Y:X){
   add(6,6+s,(1<<n)-1,0,{-1,0},{1,0});
   cerr<<s;for(int i=6;i>=1;i--)cerr<<" "<<cnt[i];cerr<<"\n";
 }
};
// A path of n <= 3 monotone steps with summed directed length V gives
// h_j - h_i <= V + 2 n eps, hence suffices if 2V <= (3-n)*low.
unsigned paths(const Result& a,const Result& b,int low) {
    int D[7][7]={};
    for(int i=1;i<6;++i) {
       int d=E[i+1]-E[i];
       D[i][i+1]=min(a.lo[i],b.lo[i])-d;
       D[i+1][i]=d-max(a.hi[i],b.hi[i]);
       if(i<5) {
          d=E[i+2]-E[i];
          D[i][i+2]=min(a.two[i],b.two[i])-d;
          D[i+2][i]=d-max(a.two[i],b.two[i]);
       }
    }

    for(int i=1;i<=6;++i)for(int s:{-1,1}) {
        int f[6]={};
        int m=s<0?i-1:6-i;
        for(int k=1;k<=m;++k)f[k]=100000000;
        for(int step=1;step<=3;++step){
          for(int k=min(2*step,m);k>=1;--k){
             int j=i+k*s;
             f[k]=min(f[k],f[k-1]+2*D[j-s][j]+low);
             if(k>=2)f[k]=min(f[k],f[k-2]+2*D[j-2*s][j]+low);
          }
        }
        for(int k=1;k<=m;++k)if(f[k]>3*low)return 1;
    }
    return 0;
}
// Unknowns: e_1,...,e_6, three coefficients per upper polynomial,
// and t = maximum error, all in integer list units (unknowns are real).
// Matrix rows encode inequalities with the left side <= the right side.
using Row = array<ll,13>;
Row matrixA[74];
int id[2][7][8];
constexpr ll num=8375951879LL, den=36855;
void make_matrix(){
   int p=0;
   auto cell=[&](int s,int i,int j) {
       int a=T(j), b=6+3*s;
       id[s][i][j]=p/2;
       for(int sign: {1,-1}){
          Row &u=matrixA[p++];
          u[i-1]=-sign;u[b]=sign;u[b+1]=sign*a;u[b+2]=sign*a*a;u[12]=-1;
       }
   };
   for(int s=0;s<2;s++)for(int j=1;j<=6;j++)
     for(int i=max(1,j-1);i<=min(6,j+1);i++)cell(s,i,j);
   cell(1,1,0);cell(1,6,7);
   assert(p==68);
   for(int i=0;i<5;i++){matrixA[p][i]=1;matrixA[p++][i+1]=-1;}
   matrixA[73][12]=1;
}
struct Cert {
    int i,j;ll d;
    vector<pair<int,ll>> weights;
    ll rhs(const ll *b)const{
        ll v=0;
        for(auto [r,w]:weights)v+=w*b[r];
        return v;
    }
};
vector<Cert> base,spanproof[7][7];
// File rows: i j d m followed by m pairs of zero-based inequality
// index and positive integer multiplier. For i=j=0 the sum has left
// side -d*t. Otherwise the left side is d*(e_j - e_i - 6t).
void read_certs(){
   ifstream in("qcerts.txt");
   assert(in);
   int i,j,n;
   ll d;
   while(in>>i>>j>>d>>n) {
      assert(i>=0 && i<=6 && j>=0 && j<=6 && n>0 && n<=12);
      assert(d>0 && d<=1000000);
      Row z={},goal={};
      Cert c{i,j,d,{}};
      for(int k=0;k<n;++k) {
          int r;ll w;
          in>>r>>w;
          assert(in && 0<=r && r<74 && w>0 && w<=1000000);
          for(int u=0;u<13;u++)z[u]+=w*matrixA[r][u];
          c.weights.emplace_back(r,w);
      }
      if(i==0 && j==0){goal[12]=-d;base.push_back(c);}
      else{
         assert(i && j && i!=j);
         goal[i-1]=-d;goal[j-1]=d;goal[12]=-6*d;
         spanproof[i][j].push_back(c);
      }
      assert(z==goal);
   }
}
ll from_base=0,from_spans=0;
void certify(const Result &a,const Result &b) {
    ll rhs[74]={};
    for(int s:{0,1})for(int j=1-s;j<=6+s;j++)
      for(int i=max(1,j-1);i<=min(6,j+1);i++){
          int p=2*id[s][i][j];
          rhs[p]=s?Y[b.rank[i][j]]:X[a.rank[i][j]];
          rhs[p+1]=-rhs[p];
      }
    rhs[73]=R;
    // At most 12 weights <= 10^6 and |rhs| < 7.1*10^6.
    // Even 12*10^6 * 7100000 * 36855 fits a signed 64-bit integer.
    for(const auto&c:base)if(-c.rhs(rhs)*den>=num*c.d){
         ++from_base;
         return;
    }
    for(int i=1;i<=6;++i)for(int j=1;j<=6;++j)if(i!=j){
        bool ok=false;
        for(const auto&c:spanproof[i][j])if(c.rhs(rhs)<=c.d*(E[j]-E[i])){
            ok=true;break;
        }
        assert(ok);
    }
    ++from_spans;
}
void witness(){
    // Units 1/(884520 * 980) MHz. Rank order is that of make_matrix.
    const ll U=884520;
    const int ranks[]={13,16,9,14,15,10,11,12,6,7,8,3,4,5,1,2,
                       13,17,7,14,16,8,11,12,2,5,6,1,3,4,9,10,15,18};
    Row values={0,2145393138288LL,2674138357800LL,3073262993520LL,
       3496553488728LL,3572163745080LL,1584536688849LL,781172152548LL,
       -19292858013LL,2486467734096LL,952607130124LL,-32380460188LL,
       201022845096LL};
    assert(values[12]*den==num*U);
    bool used[2][19]={};
    for(int p=0;p<34;p++) {
        int s=p>=16,r=ranks[p];
        assert(r>=1 && r<=16+2*s && !used[s][r]);
        used[s][r]=true;
        for(int k=0;k<2;k++){
           ll z=0;
           for(int h=0;h<13;h++)z+=values[h]*matrixA[2*p+k][h];
           assert(z <= (k?-U:U)*(s?Y:X)[r-1]);
        }
    }
    for(int i=0;i<5;i++)assert(values[i]<values[i+1]);
    assert(U*E[6]-values[5]>6*values[12]);
}
int main() {
    make_matrix();read_certs();witness();
    List a(0),b(1);
    ll count=0,failed=0;
    for(const auto&u:a.out)for(const auto&v:b.out){
        int low=0;
        for(int i=1;i<=5;i++){
            low=max(low,max(u.hi[i],v.hi[i])-min(u.lo[i],v.lo[i]));
            if(i<5)low=max(low,abs(u.two[i]-v.two[i]));
            if(low>4*R)break;
        }
        if(low>4*R)continue;
        count++;
        if(paths(u,v,low)){failed++;certify(u,v);}
    }
    cout<<"Joined "<<count<<", needing certificates "<<failed
        <<", excluded "<<from_base<<", span estimates "<<from_spans<<"\n";
    assert(count==14341179 && failed==97624 && from_base==94172 && from_spans==3452);
}
