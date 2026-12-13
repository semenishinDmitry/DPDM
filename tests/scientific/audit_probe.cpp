// Small numeric probe for independent Python validation; no duplicated solver.
#include "dpd/research/chemistry.hpp"
#include "dpd/research/coagulation.hpp"
#include "dpd/research/transport.hpp"
#include "dpd/dust/constants.hpp"
#include <iostream>
#include <iomanip>
#include <numeric>
#include <cmath>
using namespace dpd; using namespace dpd::research;
int main(int argc,char** argv) { try {
  std::cout<<std::setprecision(17); if(argc<2) return 2;
  const std::string mode=argv[1]; auto x=[&](int i){if(i>=argc) throw std::runtime_error("missing probe argument");return std::stod(argv[i]);};
  using namespace dust::cgs;
  if(mode=="coag") {
    const double q=x(2),loss=x(3),v=x(4),f=x(5);
    const int N=static_cast<int>(std::ceil(std::log(1e8)/std::log(q)))+1;
    Population p; p.mass_g.resize(N);p.number_cm3.assign(N,0);
    const double a0=1e-5,m0=4*pi*3*a0*a0*a0/3;
    p.number_cm3[0]=1e-12/m0;
    std::vector<double> a(N),mu(N);
    for(int i=0;i<N;++i){p.mass_g[i]=m0*std::pow(q,i);a[i]=a0*std::cbrt(std::pow(q,i));mu[i]=4*pi/3*std::pow(a[i],3)*f*100;}
    auto K=[&](std::size_t i,std::size_t j){return focused_kernel(a[i],a[j],p.mass_g[i],p.mass_g[j],mu[i],mu[j],v,1,1000);};
    for(int k=0;k<40;++k) coagulate(p,K,1e6/40,loss);
    const double number=std::accumulate(p.number_cm3.begin(),p.number_cm3.end(),0.0);
    std::cout<<"{\"mean_mass\":"<<(p.total_mass()-p.overflow_mass_gcc)/number<<",\"mass\":"<<p.total_mass()<<",\"number\":"<<number<<",\"bins\":"<<N<<",\"overflow\":"<<p.overflow_mass_gcc<<"}";
  } else if(mode=="settle") {
    const int N=static_cast<int>(x(2));const double dt=x(3),end=x(4);const auto paths=static_cast<std::size_t>(x(5));
    dust::DustModel m({},{});dust::VerticalDiffusion s(m,100,0.01,1e-4);
    const double Hd=s.stationary_Hd(),L=6*Hd,dz=2*L/N,relax=s.relaxation_time();
    std::vector<double> z(N),p(N,1/(2*L));for(int i=0;i<N;++i) z[i]=-L+(i+0.5)*dz;
    p=vertical_density(s,z,p,end*relax,dt*relax); double mass=0,second=0;
    for(int i=0;i<N;++i){mass+=p[i]*dz;second+=p[i]*dz*z[i]*z[i];}
    std::cout<<"{\"exact\":"<<Hd<<",\"fv\":"<<std::sqrt(second/mass)<<",\"mass\":"<<mass;
    if(paths){dust::DiffusionRunConfig c;c.r_au=100;c.a_cm=0.01;c.alpha_turb=1e-4;c.n_paths=paths;c.dt_relax=dt;c.t_end_relax=end;c.seed=argc>6?static_cast<std::uint64_t>(x(6)):17;const auto r=dust::run_vertical_diffusion({}, {},c);if(!ode::is_success(r.status)) throw std::runtime_error(r.message);std::cout<<",\"sde\":"<<r.Hd_simulated_au<<",\"sigma\":"<<r.Hd_stat_error_au;}
    std::cout<<"}";
  } else if(mode=="transport") {
    const int N=static_cast<int>(x(2));const double h=x(3),tau=.2,rho=1e-12,T=100;
    SnapshotField f; f.y_cm={-10,10};f.z_cm={-10,10};f.times_s={0};
    for(int i=0;i<N;++i) f.x_cm.push_back(.5+2.5*i/(N-1));
    for(int k=0;k<4;++k) for(double xx:f.x_cm) f.states.push_back({rho,T,{std::sqrt(xx)+tau/2,0,0},{0,0,0}});
    f.validate();const double a=tau*rho*std::sqrt(8*k_B*T/(pi*2.3*m_p))/3;
    std::vector<Particle> p{{{1,0,0},{1,0,0},a,3,1}};
    const auto budget=transport(p,f,0,1,h);
    std::cout<<"{\"x\":"<<p[0].position_cm[0]<<",\"v\":"<<p[0].velocity_cms[0]<<",\"error\":"<<std::abs(p[0].position_cm[0]-2.25)<<",\"mass\":"<<budget.active_mass_g+budget.escaped_mass_g<<"}";
  } else if(mode=="sde_stall") {
    struct OU final:ode::SdeSystem {ode::Index size()const override{return 1;} void drift(double,std::span<const double>,std::span<double> f)const override{f[0]=0;} void diffusion(double,std::span<const double>,std::span<double> g)const override{g[0]=0;} } system;
    ode::SdeOptions o; o.n_paths=1;o.threads=1;o.dt=1;o.t_out={std::nextafter(1e20,INFINITY)};
    const auto result=ode::simulate(system,1e20,std::vector<double>{0},o);
    std::cout<<"{\"status\":\""<<ode::to_string(result.status)<<"\"}";
  } else if(mode=="chem") {
    ChemistryInput p;p.grains={{x(2),x(3),3}};const auto s=chemical_equilibrium(p);
    const auto d=diffusivities(chemical_species(p,s),.01);
    std::cout<<"{\"ne\":"<<s.electrons_cm3<<",\"ni\":"<<s.ions_cm3<<",\"potential\":"<<s.potential<<",\"Z\":"<<s.charge_number[0]<<",\"etaO\":"<<d.ohmic_cm2_s<<",\"etaH\":"<<d.hall_cm2_s<<",\"etaA\":"<<d.ambipolar_cm2_s<<"}";
  } else throw std::runtime_error("unknown mode");
  std::cout<<'\n';return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
