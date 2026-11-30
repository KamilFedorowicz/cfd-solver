#include "cfd/geometry/Domain.hpp"
#include "cfd/mesh/CartesianMesh.hpp"
#include "cfd/boundary/Boundary.hpp"
#include "cfd/io/ProjectIO.hpp"
#include "cfd/solver/NavierStokesSolver.hpp"
#include <filesystem>
#include <iostream>
#include <stdexcept>
static void check(bool v,const char*msg){if(!v)throw std::runtime_error(msg);}
static cfd::Fields runBend(bool transpose,double speed,double viscosity,int steps=20,bool poisonSolid=false){
  cfd::Domain domain;domain.addBlock({"base",0,0,transpose?1.:2.,transpose?2.:1.});domain.addBlock({"leg",1,1,1,1});
  cfd::CartesianMesh mesh(domain,.1,.1);cfd::BoundarySet bc;
  cfd::BoundaryPatch inlet{"inlet"},outlet{"outlet"},walls{"walls"};
  inlet.u={cfd::BCType::FixedValue,transpose?0.:speed};inlet.v={cfd::BCType::FixedValue,transpose?speed:0.};
  outlet.p={cfd::BCType::FixedValue,0};walls.u={cfd::BCType::FixedValue,0};walls.v={cfd::BCType::FixedValue,0};
  for(auto face:mesh.externalFaces()){
    const auto& c=mesh.cell(face.cell);
    if((!transpose&&face.direction==cfd::Direction::West&&c.i==0)||(transpose&&face.direction==cfd::Direction::South&&c.j==0))inlet.faces.push_back(face);
    else if((!transpose&&face.direction==cfd::Direction::North&&c.j==19)||(transpose&&face.direction==cfd::Direction::East&&c.i==19))outlet.faces.push_back(face);
    else walls.faces.push_back(face);
  }
  bc.add(inlet);bc.add(outlet);bc.add(walls);cfd::SolverControls controls;controls.dt=.001;controls.maxSteps=steps;controls.endTime=steps*controls.dt;
  cfd::Fields f(mesh);
  if(poisonSolid){
    for(int j=0;j<f.ny;++j)for(int i=0;i<=f.nx;++i)if(mesh.cellId(i-1,j)<0&&mesh.cellId(i,j)<0)f.uf(i,j)=123;
    for(int j=0;j<=f.ny;++j)for(int i=0;i<f.nx;++i)if(mesh.cellId(i,j-1)<0&&mesh.cellId(i,j)<0)f.vf(i,j)=-321;
  }
  cfd::NavierStokesSolver solver(mesh,bc,{1000,viscosity},controls);
  solver.run(f,[&](const cfd::Fields& field,const cfd::Diagnostics& diag){
    check(std::isfinite(diag.courant)&&diag.maxDivergence<1e-8,"Bend flow must stay finite and conserve mass");
    for(auto face:walls.faces){const auto& c=mesh.cell(face.cell);double normal=0;
      switch(face.direction){case cfd::Direction::West:normal=field.uf(c.i,c.j);break;case cfd::Direction::East:normal=field.uf(c.i+1,c.j);break;case cfd::Direction::South:normal=field.vf(c.i,c.j);break;case cfd::Direction::North:normal=field.vf(c.i,c.j+1);break;}
      check(std::abs(normal)<1e-12,"All bend walls must be impermeable");
    }
  });return f;
}
static void testBend(){
  const auto a=runBend(false,1,.1),b=runBend(true,1,.1);
  const auto poisoned=runBend(false,1,.1,20,true);
  for(size_t k=0;k<a.u.size();++k)check(std::abs(a.u[k]-poisoned.u[k])<1e-12&&std::abs(a.v[k]-poisoned.v[k])<1e-12,"Solid-region storage must not leak through internal walls");
  cfd::Domain d;d.addBlock({"base",0,0,2,1});d.addBlock({"leg",1,1,1,1});cfd::CartesianMesh m(d,.1,.1);
  cfd::Domain rotated;rotated.addBlock({"base",0,0,1,2});rotated.addBlock({"leg",1,1,1,1});cfd::CartesianMesh rm(rotated,.1,.1);
  for(int k=0;k<m.cellCount();++k){const auto& c=m.cell(k);const int r=rm.cellId(c.j,c.i);check(std::abs(a.u[k]-b.v[r])<1e-8&&std::abs(a.v[k]-b.u[r])<1e-8,"Bend solution must respect axis exchange");}
  // Without convection an inviscid startup scales linearly with inlet speed.
  // After the first projection, transport must break that linear scaling.
  const auto slow=runBend(false,1,0,2),fast=runBend(false,2,0,2);
  double nonlinear=0;for(size_t k=0;k<slow.u.size();++k)nonlinear=std::max(nonlinear,std::abs(fast.u[k]-2*slow.u[k])+std::abs(fast.v[k]-2*slow.v[k]));
  check(nonlinear>1e-5,"Bend momentum must include nonlinear convection");
}
static cfd::Fields runRotatedChannel(bool vertical){
  cfd::Domain domain;domain.addBlock({"channel",0,0,vertical?1.:4.,vertical?4.:1.});
  cfd::CartesianMesh mesh(domain,.05,.05);cfd::BoundarySet bc;
  cfd::BoundaryPatch inlet{"inlet"},outlet{"outlet"},walls{"walls"};
  inlet.u={cfd::BCType::FixedValue,vertical?0.:1.};inlet.v={cfd::BCType::FixedValue,vertical?1.:0.};
  outlet.p={cfd::BCType::FixedValue,0};walls.u={cfd::BCType::FixedValue,0};walls.v={cfd::BCType::FixedValue,0};
  for(auto face:mesh.externalFaces()){
    if(face.direction==(vertical?cfd::Direction::South:cfd::Direction::West))inlet.faces.push_back(face);
    else if(face.direction==(vertical?cfd::Direction::North:cfd::Direction::East))outlet.faces.push_back(face);
    else walls.faces.push_back(face);
  }
  bc.add(inlet);bc.add(outlet);bc.add(walls);cfd::SolverControls controls;
  controls.dt=.005;controls.maxSteps=40;controls.endTime=.2;
  cfd::Fields fields(mesh);cfd::NavierStokesSolver solver(mesh,bc,{1000,.1},controls);
  solver.run(fields,[](const cfd::Fields&,const cfd::Diagnostics& diag){check(diag.maxDivergence<1e-8,"Rotated channel continuity");});
  // At mid-length, the no-slip side wall must slow the adjacent cell.
  const int wall=vertical?mesh.cellId(0,40):mesh.cellId(40,0);
  const int centre=vertical?mesh.cellId(10,40):mesh.cellId(40,10);
  const auto& velocity=vertical?fields.v:fields.u;
  check(velocity[wall]<.8*velocity[centre],"No-slip wall must produce a velocity profile in either orientation");
  std::cout<<(vertical?"vertical":"horizontal")<<" wall-adjacent="<<velocity[wall]<<" centre="<<velocity[centre]<<'\n';
  return fields;
}
int main(){try{cfd::Domain d;d.addBlock({"A",0,0,2,1});d.addBlock({"B",2,0,1,1});cfd::CartesianMesh m(d,1,1);check(m.cellCount()==3,"active cell count");check(m.cell(1).neighbour[0]>=0,"interface must be internal");check(m.externalFaces().size()==8,"external faces");cfd::Domain bad;bad.addBlock({"A",0,0,1,1});bad.addBlock({"B",.5,0,1,1});check(!bad.validate(1,1).empty(),"misalignment detected");auto file=std::filesystem::temp_directory_path()/"cfd2d_roundtrip.cfd2d";cfd::ProjectIO::writeGeometry(d,file);auto reload=cfd::ProjectIO::readGeometry(file);check(reload.blocks().size()==2,"project roundtrip");std::filesystem::remove(file);
cfd::Domain channel;cfd::BoundarySet bcs;channel.addBlock({"channel",0,0,4,1});cfd::CartesianMesh cm(channel,.1,.1);cfd::BoundaryPatch inlet{"inlet"},outlet{"outlet"},walls{"walls"};inlet.u={cfd::BCType::FixedValue,1};inlet.v={cfd::BCType::FixedValue,0};outlet.p={cfd::BCType::FixedValue,0};walls.u={cfd::BCType::FixedValue,0};walls.v={cfd::BCType::FixedValue,0};for(auto face:cm.externalFaces()){if(face.direction==cfd::Direction::West)inlet.faces.push_back(face);else if(face.direction==cfd::Direction::East)outlet.faces.push_back(face);else walls.faces.push_back(face);}bcs.add(inlet);bcs.add(outlet);bcs.add(walls);cfd::SolverControls ctl;ctl.dt=.001;ctl.endTime=.001;ctl.maxSteps=1;ctl.maxLinearIterations=5000;ctl.linearTolerance=1e-12;cfd::Fields fields(cm);cfd::NavierStokesSolver ns(cm,bcs,{1000,.1},ctl);double maxDiv=0;ns.run(fields,[&](const cfd::Fields&,const cfd::Diagnostics& diag){maxDiv=diag.maxDivergence;});std::cout<<"channel one-step divergence="<<maxDiv<<'\n';check(maxDiv<1e-5,"MAC projection must reduce channel divergence");
const auto horizontal=runRotatedChannel(false),vertical=runRotatedChannel(true);
for(int j=0;j<20;++j)for(int i=0;i<80;++i){
  check(std::abs(horizontal.u[j*80+i]-vertical.v[i*20+j])<1e-8,"Channel velocity must be invariant under axis exchange");
  check(std::abs(horizontal.v[j*80+i]-vertical.u[i*20+j])<1e-8,"Transverse velocity must be invariant under axis exchange");
}
testBend();
std::cout<<"All CFD core tests passed\n";return 0;}catch(std::exception const&e){std::cerr<<"TEST FAILED: "<<e.what()<<'\n';return 1;}}
