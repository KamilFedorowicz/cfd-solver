#pragma once
#include "cfd/mesh/CartesianMesh.hpp"
#include <vector>
namespace cfd {
struct Fields {
  std::vector<double> p,u,v,uFace,vFace;
  int nx{},ny{};
  explicit Fields(const CartesianMesh& m,double pv=0,double uv=0,double vv=0):p(m.cellCount(),pv),u(m.cellCount(),uv),v(m.cellCount(),vv),uFace((m.nx()+1)*m.ny(),uv),vFace(m.nx()*(m.ny()+1),vv),nx(m.nx()),ny(m.ny()){}
  [[nodiscard]] double& uf(int i,int j){return uFace[j*(nx+1)+i];}
  [[nodiscard]] double& vf(int i,int j){return vFace[j*nx+i];}
  [[nodiscard]] double uf(int i,int j)const{return uFace[j*(nx+1)+i];}
  [[nodiscard]] double vf(int i,int j)const{return vFace[j*nx+i];}
};
}
