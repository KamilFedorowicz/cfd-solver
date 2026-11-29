#include "cfd/io/ProjectIO.hpp"
#include "cfd/mesh/CartesianMesh.hpp"
#include <iostream>
int main(int argc,char**argv){if(argc!=2){std::cerr<<"Usage: cfd2d-run project.cfd2d\n";return 2;}try{auto d=cfd::ProjectIO::readGeometry(argv[1]);auto m=cfd::CartesianMesh(d,.01,.01);std::cout<<"Validated "<<m.cellCount()<<" active cells and "<<m.externalFaces().size()<<" external faces.\n";return 0;}catch(std::exception const&e){std::cerr<<"cfd2d-run: "<<e.what()<<'\n';return 1;}}
