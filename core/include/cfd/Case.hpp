#pragma once
#include "cfd/geometry/Domain.hpp"
#include "cfd/solver/NavierStokesSolver.hpp"
namespace cfd { struct Case { Domain domain; double dx{.01},dy{.01}; Fluid fluid; SolverControls controls; }; }
