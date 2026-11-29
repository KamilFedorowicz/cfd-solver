#include "cfd/geometry/Domain.hpp"
#include "cfd/mesh/CartesianMesh.hpp"
#include "cfd/boundary/Boundary.hpp"
#include "cfd/io/ProjectIO.hpp"
#include "cfd/solver/NavierStokesSolver.hpp"
#include <filesystem>
#include <iostream>
#include <stdexcept>
static void check(bool v,const char*msg){if(!v)throw std::runtime_error(msg);}
int main(){try{cfd::Domain d;d.addBlock({"A",0,0,2,1});d.addBlock({"B",2,0,1,1});cfd::CartesianMesh m(d,1,1);check(m.cellCount()==3,"active cell count");check(m.cell(1).neighbour[0]>=0,"interface must be internal");check(m.externalFaces().size()==8,"external faces");cfd::Domain bad;bad.addBlock({"A",0,0,1,1});bad.addBlock({"B",.5,0,1,1});check(!bad.validate(1,1).empty(),"misalignment detected");auto file=std::filesystem::temp_directory_path()/"cfd2d_roundtrip.cfd2d";cfd::ProjectIO::writeGeometry(d,file);auto reload=cfd::ProjectIO::readGeometry(file);check(reload.blocks().size()==2,"project roundtrip");std::filesystem::remove(file);
cfd::Domain channel;cfd::BoundarySet bcs;channel.addBlock({"channel",0,0,4,1});cfd::CartesianMesh cm(channel,.1,.1);cfd::BoundaryPatch inlet{"inlet"},outlet{"outlet"},walls{"walls"};inlet.u={cfd::BCType::FixedValue,1};inlet.v={cfd::BCType::FixedValue,0};outlet.p={cfd::BCType::FixedValue,0};walls.u={cfd::BCType::FixedValue,0};walls.v={cfd::BCType::FixedValue,0};for(auto face:cm.externalFaces()){if(face.direction==cfd::Direction::West)inlet.faces.push_back(face);else if(face.direction==cfd::Direction::East)outlet.faces.push_back(face);else walls.faces.push_back(face);}bcs.add(inlet);bcs.add(outlet);bcs.add(walls);cfd::SolverControls ctl;ctl.dt=.001;ctl.endTime=.001;ctl.maxSteps=1;ctl.maxLinearIterations=5000;ctl.linearTolerance=1e-12;cfd::Fields fields(cm);cfd::NavierStokesSolver ns(cm,bcs,{1000,.1},ctl);double maxDiv=0;ns.run(fields,[&](const cfd::Fields&,const cfd::Diagnostics& diag){maxDiv=diag.maxDivergence;});std::cout<<"channel one-step divergence="<<maxDiv<<'\n';check(maxDiv<1e-5,"MAC projection must reduce channel divergence");
std::cout<<"All CFD core tests passed\n";return 0;}catch(std::exception const&e){std::cerr<<"TEST FAILED: "<<e.what()<<'\n';return 1;}}
