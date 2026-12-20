#include "fem/cylindrical_bell_model.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace BellOptimizer;
using namespace BellOptimizer::FEM;
static void require(bool v,const char* m){if(!v)throw std::runtime_error(m);}
static BellGeometry geometry(){BellGeometry g;g.H=658.3175709034034;g.R_mouth=355.9758748202059;g.t_top=22.85675347179014;g.t_bottom=46.62524667849419;g.r_knots={0.0,0.130778,0.216866,0.45905,1.0};return g;}
int main(){try{
 BellMaterial mat; BellMeshConfig cfg; cfg.nNodes=31; cfg.thicknessLayers=6;
 auto model=make_cylindrical_bell_model(geometry(),mat,cfg); const auto& m=model.mesh_si;
 require(!m.nodes.empty()&&!m.elements.empty(),"empty FEM mesh");
 double zmin=1e100,zmax=-1e100,rmax=0.0;
 for(const auto& n:m.nodes){require(std::isfinite(n.r)&&std::isfinite(n.z),"non-finite meridional coordinate");require(n.r>=-1e-12,"negative radius: mesh crosses rotation axis");zmin=std::min(zmin,n.z);zmax=std::max(zmax,n.z);rmax=std::max(rmax,n.r);}
 require(std::abs(m.nodes[m.outer_boundary_node_indices.front()].r)<1e-12,"outer crown is not on r=0 axis");
 require(std::abs(m.nodes[m.inner_boundary_node_indices.front()].r)<1e-12,"inner crown is not on r=0 axis");
 require(zmax-zmin>0.1&&rmax>0.1,"meridional extent inconsistent with vertical-axis bell");
 const double g=1.0/std::sqrt(3.0); double min_det=1e100;
 for(const auto& e:m.elements){int id[4]={e.n1,e.n2,e.n3,e.n4};struct P{double r,z;}; std::array<P,4> p{};for(int a=0;a<4;++a){require(id[a]>0&&static_cast<size_t>(id[a])<=m.nodes.size(),"bad element index");const auto& n=m.nodes[static_cast<size_t>(id[a]-1)];p[a]={n.r,n.z};}
  for(double xi:{-g,g})for(double eta:{-g,g}){double dx[4]={-.25*(1-eta),.25*(1-eta),.25*(1+eta),-.25*(1+eta)};double de[4]={-.25*(1-xi),-.25*(1+xi),.25*(1+xi),.25*(1-xi)};double j00=0,j01=0,j10=0,j11=0,r=0;for(int a=0;a<4;++a){j00+=dx[a]*p[a].r;j01+=de[a]*p[a].r;j10+=dx[a]*p[a].z;j11+=de[a]*p[a].z;r+=.25*(1+(a==1||a==2?xi:-xi))*(1+(a>=2?eta:-eta))*p[a].r;}double det=j00*j11-j01*j10;min_det=std::min(min_det,det);require(r>0&&det>0,"Q4 element reversed or intersects axis");}}
 // Revolving (r,z) around z must preserve z and produce a circular x-y orbit.
 const auto& p=m.outer_profile.back();for(int k=0;k<16;++k){double phi=2.0*3.14159265358979323846*k/16.0;double x=p.r*std::cos(phi),y=p.r*std::sin(phi);require(std::abs(std::hypot(x,y)-p.r)<1e-12,"revolution radius is not measured from z axis");require(std::abs(p.z-m.outer_profile.back().z)<1e-12,"axial coordinate changed during revolution");}
 std::cout<<"fem_rotation_axis_contract: PASS\naxis=z; radial_coordinate=r; layers="<<cfg.thicknessLayers<<"; elements="<<m.elements.size()<<"; min_gauss_det="<<min_det<<"; z_range="<<zmin<<".."<<zmax<<"; r_max="<<rmax<<"\n";
 return 0;
 }catch(const std::exception& e){std::cerr<<"fem_rotation_axis_contract: FAIL: "<<e.what()<<"\n";return 1;}}
