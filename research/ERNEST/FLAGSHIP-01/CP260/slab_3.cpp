#include <array>
#include <bit>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <cfenv>
// Outward-rounded basic IEEE-754 interval operations. Build without fast-math.
static_assert(std::numeric_limits<double>::is_iec559);
static constexpr double inf=std::numeric_limits<double>::infinity();
inline double up(double z){
 if(!std::isfinite(z))return std::nextafter(z,inf);
 if(z==0)return std::numeric_limits<double>::denorm_min();
 auto u=std::bit_cast<uint64_t>(z);
 return std::bit_cast<double>(z>0 ? u+1 : u-1);
}
inline double down(double z){return -up(-z);}
struct I{ double a,b; I(double x=0):a(x),b(x){} I(double a0,double b0):a(a0),b(b0){} };
inline I operator+(I u,I v){return {down(u.a+v.a),up(u.b+v.b)};}
inline I operator-(I u){return {-u.b,-u.a};}
inline I operator-(I u,I v){return u+(-v);}
inline I operator*(I u,I v){
 double p1=u.a*v.a,p2=u.a*v.b,p3=u.b*v.a,p4=u.b*v.b;
 return {down(std::min({p1,p2,p3,p4})),up(std::max({p1,p2,p3,p4}))};
}
inline I sq(I u){double p=u.a*u.a,q=u.b*u.b;return {u.a<=0&&u.b>=0?0:down(std::min(p,q)),up(std::max(p,q))};}
inline I inv(I u){if(!(u.a>0))throw std::range_error("zero in norm");return {down(1/u.b),up(1/u.a)};}
inline I rat(long long p,long long q){return I(p)*inv(I(q));}
inline double ab(I u){return std::max(std::abs(u.a),std::abs(u.b));}
struct C{ I re,im; };
inline C operator+(C u,C v){return {u.re+v.re,u.im+v.im};}
inline C operator-(C u,C v){return {u.re-v.re,u.im-v.im};}
inline C operator-(C u){return {-u.re,-u.im};}
inline C operator*(C u,C v){return {u.re*v.re-u.im*v.im,u.re*v.im+u.im*v.re};}
inline C operator*(C u,I v){return {u.re*v,u.im*v};}
inline C recip(C u){return C{u.re,-u.im}*inv(sq(u.re)+sq(u.im));}
inline I reprod(C u,C v){return u.re*v.re+u.im*v.im;}
struct DA{C v,dx,dt;};
inline DA operator+(DA u,DA v){return {u.v+v.v,u.dx+v.dx,u.dt+v.dt};}
inline DA operator*(DA u,DA v){return {u.v*v.v,u.dx*v.v+u.v*v.dx,u.dt*v.v+u.v*v.dt};}
inline DA operator*(DA u,I v){return {u.v*v,u.dx*v,u.dt*v};}
struct RealDA{I v,dx,dt;};
inline RealDA pr(DA u,DA v){return {reprod(u.v,v.v),reprod(u.dx,v.v)+reprod(u.v,v.dx),reprod(u.dt,v.v)+reprod(u.v,v.dt)};}
inline RealDA operator-(RealDA u,RealDA v){return {u.v-v.v,u.dx-v.dx,u.dt-v.dt};}
inline RealDA operator+(RealDA u,RealDA v){return {u.v+v.v,u.dx+v.dx,u.dt+v.dt};}
inline C zc(){return {I(0),I(0)};}
inline DA za(){return {zc(),zc(),zc()};}
int W[]={6,8,10,15,23,35,50,80};
long long k[5][8]={{16434,-101134,163561,-188780,172723,89038,-393064,-109546},
{-8562241,58190828,-104328072,144418858,-214275645,271411300,-188158242,98229685},
{4561343,-47225104,109510593,-179984756,289158545,-329291975,-225975314,1517050821},
{-932820,4390119,-7132755,10748555,-26349134,66141338,-106658431,107245471},
{3019031,-17612067,26100512,-27218132,45483903,-99973762,161707103,-179906241}};
RealDA f(I x,I t,bool deriv){
 std::array<std::array<DA,4>,5> S;
 for(auto& arr:S)for(auto& d:arr)d=za();
 I w=I(1)-x;
 for(int j=0;j<8;++j){
  static const auto ws=[](){std::array<I,8> z;for(int i=0;i<8;++i)z[i]=rat(W[i],10);return z;}();
  I d=ws[j]; C z={d,t}; C zz={sq(d)-sq(t),I(2)*d*t};
  C D={x+w*zz.re,w*zz.im};
  C a=recip(D),a2=a*a,a3=a2*a;
  DA Z={z,zc(),{I(0),I(1)}};
  DA J={a2,zc(),zc()},Jp={a3*I(-2),zc(),zc()};
  if(deriv){
   C dDdx=C{I(1),I(0)}-zz;
   C dDdt=C{-t,I(d)}*(I(2)*w);
   J.dx=(a3*dDdx)*I(-2);
   J.dt=(a3*dDdt)*I(-2);
   C a4=a2*a2;
   Jp.dx=(a4*dDdx)*I(6);
   Jp.dt=(a4*dDdt)*I(6);
  } else Z.dt=zc();
  DA H=Z*J,Hp=Z*Jp;
  for(int h=0;h<5;++h){
   static const auto kc=[](){std::array<std::array<I,8>,5> z;for(int a=0;a<5;++a)for(int b=0;b<8;++b)z[a][b]=rat(k[a][b],10000000);return z;}();
   I c=kc[h][j];
   S[h][0]=S[h][0]+H*c; S[h][1]=S[h][1]+J*c;
   S[h][2]=S[h][2]+Hp*c; S[h][3]=S[h][3]+Jp*c;
  }
 }
 RealDA result{I(0),I(0),I(0)};
 for(auto& a:S){
  auto u=pr(a[0],a[1]); auto v=pr(a[0],a[3])-pr(a[1],a[2]);
  result=result+RealDA{I(48)*u.v+I(32)*x*v.v,I(48)*u.dx+I(32)*(v.v+x*v.dx),I(48)*u.dt+I(32)*x*v.dt};
 }
 return result;
}
struct Box{ double x0,x1,t0,t1;int d; };
int main(){
 if(std::fegetround()!=FE_TONEAREST) return 2;
 auto Tmax=rat(903,1000); // 1.902 outward overcoverage
 std::vector<Box> todo{{0.,1.,0.,Tmax.b,0}};
 int count=0,leaves=0,depth=0;double best=inf;
 while(!todo.empty()){
  Box q=todo.back();todo.pop_back();
  ++count; if(count%200000==0)std::cerr<<"progress "<<count<<" leaves "<<leaves<<" x "<<q.x0<<" t "<<q.t0<<" depth "<<q.d<<std::endl;
  if(count>15000000 || q.d>100){std::cerr<<"UNDECIDED "<<q.x0<<" "<<q.x1<<" "<<q.t0<<" "<<q.t1<<" "<<count<<"\n";return 3;}
  double x=std::midpoint(q.x0,q.x1),t=std::midpoint(q.t0,q.t1);
  double dx=up(std::max(x-q.x0,q.x1-x)),dt=up(std::max(t-q.t0,q.t1-t));
  bool splitX=dx>=dt/2;double lower=-inf;
  try{
   auto box=f(I(q.x0,q.x1),I(q.t0,q.t1),true);
   auto at=f(I(x),I(t),false);
   if(at.v.b<=0){std::cerr<<"COUNTEREXAMPLE "<<x<<" "<<t<<" "<<at.v.b<<"\n";return 4;}
   double rx=up(dx*ab(box.dx)),rt=up(dt*ab(box.dt));
   lower=std::max(box.v.a,down(at.v.a-up(rx+rt)));
   splitX=rx>=rt;
  }catch(const std::range_error&){ }
  if(lower>0.01){++leaves;depth=std::max(depth,q.d);best=std::min(best,lower);continue;}
  if(splitX){
   if(x==q.x0||x==q.x1)return 5;
   todo.push_back({x,q.x1,q.t0,q.t1,q.d+1});todo.push_back({q.x0,x,q.t0,q.t1,q.d+1});
  }else{
   if(t==q.t0||t==q.t1)return 5;
   todo.push_back({q.x0,q.x1,t,q.t1,q.d+1});todo.push_back({q.x0,q.x1,q.t0,t,q.d+1});
  }
 }
 std::cout<<std::setprecision(17)<<"{\"leaves\":"<<leaves<<",\"depth\":"<<depth<<",\"visits\":"<<count<<",\"rho_scaled_lower_bound\":"<<best<<",\"time_upper\" : "<<Tmax.b<<"}\n";
 return 0;
}
