#pragma once
#include "cfd/boundary/Boundary.hpp"
#include "cfd/fields/Fields.hpp"
#include <functional>
#include <atomic>
namespace cfd {
struct Fluid { double density{1.0}; double kinematicViscosity{1e-3}; };
struct SolverControls { double dt{1e-3}, endTime{1.0}; int maxSteps{10000}, maxNonlinearIterations{30}; double momentumTolerance{1e-7}, continuityTolerance{1e-7}, linearTolerance{1e-10}; int maxLinearIterations{2000}; double outputInterval{0.1}; };
struct Diagnostics { int step{}, iteration{}; double time{}, uResidual{},vResidual{},pResidual{},maxDivergence{},massImbalance{},courant{}; };
class NavierStokesSolver {
public:
 NavierStokesSolver(const CartesianMesh&, const BoundarySet&, Fluid, SolverControls);
 void run(Fields&, const std::function<void(const Fields&,const Diagnostics&)>& progress={}, std::atomic_bool* cancel=nullptr);
 [[nodiscard]] double divergence(const Fields&, int cell) const;
private: const CartesianMesh& m_; const BoundarySet& bc_; Fluid fluid_; SolverControls c_;
 void applyVelocityBC(Fields&) const;
};
}
