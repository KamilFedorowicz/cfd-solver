#include "cfd/solver/NavierStokesSolver.hpp"
#include "test_support.hpp"
#include <algorithm>
#include <cmath>

static cfd::Fields runBend(bool transpose, double speed, double viscosity,
                           int steps = 20, bool poisonSolid = false) {
  cfd::Domain domain;
  domain.addBlock({"base", 0, 0, transpose ? 1. : 2., transpose ? 2. : 1.});
  domain.addBlock({"leg", 1, 1, 1, 1});
  cfd::CartesianMesh mesh(domain, .1, .1);
  cfd::BoundarySet bc;
  cfd::BoundaryPatch inlet{"inlet"}, outlet{"outlet"}, walls{"walls"};
  inlet.u = {cfd::BCType::FixedValue, transpose ? 0. : speed};
  inlet.v = {cfd::BCType::FixedValue, transpose ? speed : 0.};
  outlet.p = {cfd::BCType::FixedValue, 0};
  walls.u = {cfd::BCType::FixedValue, 0};
  walls.v = {cfd::BCType::FixedValue, 0};
  for (auto face : mesh.externalFaces()) {
    const auto &c = mesh.cell(face.cell);
    if ((!transpose && face.direction == cfd::Direction::West && c.i == 0) ||
        (transpose && face.direction == cfd::Direction::South && c.j == 0))
      inlet.faces.push_back(face);
    else if ((!transpose && face.direction == cfd::Direction::North &&
              c.j == 19) ||
             (transpose && face.direction == cfd::Direction::East && c.i == 19))
      outlet.faces.push_back(face);
    else
      walls.faces.push_back(face);
  }
  bc.add(inlet);
  bc.add(outlet);
  bc.add(walls);
  cfd::SolverControls controls;
  controls.dt = .001;
  controls.maxSteps = steps;
  controls.endTime = steps * controls.dt;
  cfd::Fields f(mesh);

  // Fill unused faces with extreme values to expose accidental reads across
  // walls.
  if (poisonSolid) {
    for (int j = 0; j < f.ny; ++j)
      for (int i = 0; i <= f.nx; ++i)
        if (mesh.cellId(i - 1, j) < 0 && mesh.cellId(i, j) < 0)
          f.uf(i, j) = 123;
    for (int j = 0; j <= f.ny; ++j)
      for (int i = 0; i < f.nx; ++i)
        if (mesh.cellId(i, j - 1) < 0 && mesh.cellId(i, j) < 0)
          f.vf(i, j) = -321;
  }
  cfd::NavierStokesSolver solver(mesh, bc, {1000, viscosity}, controls);
  solver.run(f, [&](const cfd::Fields &field, const cfd::Diagnostics &diag) {
    check(std::isfinite(diag.courant) && diag.maxDivergence < 1e-8,
          "Bend flow must stay finite and conserve mass");
    for (auto face : walls.faces) {
      const auto &c = mesh.cell(face.cell);
      double normal = 0;
      switch (face.direction) {
      case cfd::Direction::West:
        normal = field.uf(c.i, c.j);
        break;
      case cfd::Direction::East:
        normal = field.uf(c.i + 1, c.j);
        break;
      case cfd::Direction::South:
        normal = field.vf(c.i, c.j);
        break;
      case cfd::Direction::North:
        normal = field.vf(c.i, c.j + 1);
        break;
      }
      check(std::abs(normal) < 1e-12, "All bend walls must be impermeable");
    }
  });
  return f;
}

void testBend() {
  const auto a = runBend(false, 1, .1), b = runBend(true, 1, .1);
  const auto poisoned = runBend(false, 1, .1, 20, true);
  for (size_t k = 0; k < a.u.size(); ++k)
    check(std::abs(a.u[k] - poisoned.u[k]) < 1e-12 &&
              std::abs(a.v[k] - poisoned.v[k]) < 1e-12,
          "Solid-region storage must not leak through internal walls");

  // Match each cell to its counterpart in the transposed bend.
  cfd::Domain d;
  d.addBlock({"base", 0, 0, 2, 1});
  d.addBlock({"leg", 1, 1, 1, 1});
  cfd::CartesianMesh m(d, .1, .1);
  cfd::Domain rotated;
  rotated.addBlock({"base", 0, 0, 1, 2});
  rotated.addBlock({"leg", 1, 1, 1, 1});
  cfd::CartesianMesh rm(rotated, .1, .1);
  for (int k = 0; k < m.cellCount(); ++k) {
    const auto &c = m.cell(k);
    const int r = rm.cellId(c.j, c.i);
    check(std::abs(a.u[k] - b.v[r]) < 1e-8 && std::abs(a.v[k] - b.u[r]) < 1e-8,
          "Bend solution must respect axis exchange");
  }
  // Without convection an inviscid startup scales linearly with inlet speed.
  // After the first projection, transport must break that linear scaling.
  const auto slow = runBend(false, 1, 0, 2), fast = runBend(false, 2, 0, 2);
  double nonlinear = 0;
  for (size_t k = 0; k < slow.u.size(); ++k)
    nonlinear = std::max(nonlinear, std::abs(fast.u[k] - 2 * slow.u[k]) +
                                        std::abs(fast.v[k] - 2 * slow.v[k]));
  check(nonlinear > 1e-5, "Bend momentum must include nonlinear convection");
}
