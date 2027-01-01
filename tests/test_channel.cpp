#include "cfd/solver/NavierStokesSolver.hpp"
#include "test_support.hpp"
#include <cmath>
#include <iostream>

void testChannelProjection() {
  cfd::Domain channel;
  cfd::BoundarySet bcs;
  channel.addBlock({"channel", 0, 0, 4, 1});
  cfd::CartesianMesh cm(channel, .1, .1);
  cfd::BoundaryPatch inlet{"inlet"}, outlet{"outlet"}, walls{"walls"};
  inlet.u = {cfd::BCType::FixedValue, 1};
  inlet.v = {cfd::BCType::FixedValue, 0};
  outlet.p = {cfd::BCType::FixedValue, 0};
  walls.u = {cfd::BCType::FixedValue, 0};
  walls.v = {cfd::BCType::FixedValue, 0};
  for (auto face : cm.externalFaces()) {
    if (face.direction == cfd::Direction::West)
      inlet.faces.push_back(face);
    else if (face.direction == cfd::Direction::East)
      outlet.faces.push_back(face);
    else
      walls.faces.push_back(face);
  }
  bcs.add(inlet);
  bcs.add(outlet);
  bcs.add(walls);

  cfd::SolverControls ctl;
  ctl.dt = .001;
  ctl.endTime = .001;
  ctl.maxSteps = 1;
  ctl.maxLinearIterations = 5000;
  ctl.linearTolerance = 1e-12;
  cfd::Fields fields(cm);
  cfd::NavierStokesSolver ns(cm, bcs, {1000, .1}, ctl);
  double maxDiv = 0;
  ns.run(fields, [&](const cfd::Fields &, const cfd::Diagnostics &diag) {
    maxDiv = diag.maxDivergence;
  });
  std::cout << "channel one-step divergence=" << maxDiv << '\n';
  check(maxDiv < 1e-5, "MAC projection must reduce channel divergence");
  // Accelerating the outlet from rest to 1 m/s over 1 ms requires
  // a 50 kPa drop across the last half-cell (0.05 m).
  check(std::abs(fields.p[39] - 50000) < 1e-5, "Outlet cell pressure");
  check(std::abs(fields.uf(40, 0) - 1) < 1e-10, "Outlet velocity");

  // Shift only the prescribed pressure. From the same zero initial state
  // this should shift all cell pressures equally and preserve velocities.
  outlet.p.value = 500;
  cfd::BoundarySet shiftedBC;
  shiftedBC.add(inlet);
  shiftedBC.add(outlet);
  shiftedBC.add(walls);
  cfd::NavierStokesSolver shiftedSolver(cm, shiftedBC, {1000, .1}, ctl);
  cfd::Fields shifted(cm);
  for (int step = 1; step <= 3; ++step) {
    if (step > 1)
      ns.run(fields);
    shiftedSolver.run(shifted);
    for (int k = 0; k < cm.cellCount(); ++k) {
      check(std::abs(shiftedSolver.divergence(shifted, k)) < 1e-8,
            "Nonzero outlet pressure must preserve continuity");
      check(std::abs(shifted.p[k] - fields.p[k] - 500) < 1e-5,
            "Pressure offset must propagate through the whole channel");
      check(std::abs(shifted.u[k] - fields.u[k]) < 1e-9 &&
                std::abs(shifted.v[k] - fields.v[k]) < 1e-9,
            "Outlet pressure offset changed the velocity field");
    }
  }
}

static cfd::Fields runRotatedChannel(bool vertical) {
  cfd::Domain domain;
  domain.addBlock({"channel", 0, 0, vertical ? 1. : 4., vertical ? 4. : 1.});
  cfd::CartesianMesh mesh(domain, .05, .05);
  cfd::BoundarySet bc;
  cfd::BoundaryPatch inlet{"inlet"}, outlet{"outlet"}, walls{"walls"};
  inlet.u = {cfd::BCType::FixedValue, vertical ? 0. : 1.};
  inlet.v = {cfd::BCType::FixedValue, vertical ? 1. : 0.};
  outlet.p = {cfd::BCType::FixedValue, 0};
  walls.u = {cfd::BCType::FixedValue, 0};
  walls.v = {cfd::BCType::FixedValue, 0};
  for (auto face : mesh.externalFaces()) {
    if (face.direction ==
        (vertical ? cfd::Direction::South : cfd::Direction::West))
      inlet.faces.push_back(face);
    else if (face.direction ==
             (vertical ? cfd::Direction::North : cfd::Direction::East))
      outlet.faces.push_back(face);
    else
      walls.faces.push_back(face);
  }
  bc.add(inlet);
  bc.add(outlet);
  bc.add(walls);
  cfd::SolverControls controls;
  controls.dt = .005;
  controls.maxSteps = 40;
  controls.endTime = .2;
  cfd::Fields fields(mesh);
  cfd::NavierStokesSolver solver(mesh, bc, {1000, .1}, controls);
  solver.run(fields, [](const cfd::Fields &, const cfd::Diagnostics &diag) {
    check(diag.maxDivergence < 1e-8, "Rotated channel continuity");
  });
  // At mid-length, the no-slip side wall must slow the adjacent cell.
  const int wall = vertical ? mesh.cellId(0, 40) : mesh.cellId(40, 0);
  const int centre = vertical ? mesh.cellId(10, 40) : mesh.cellId(40, 10);
  const auto &velocity = vertical ? fields.v : fields.u;
  check(velocity[wall] < .8 * velocity[centre],
        "No-slip wall must produce a velocity profile in either orientation");
  std::cout << (vertical ? "vertical" : "horizontal")
            << " wall-adjacent=" << velocity[wall]
            << " centre=" << velocity[centre] << '\n';
  return fields;
}

void testChannelAxisExchange() {
  const auto horizontal = runRotatedChannel(false),
             vertical = runRotatedChannel(true);
  // Transposing the 80 by 20 grid also swaps u and v.
  for (int j = 0; j < 20; ++j)
    for (int i = 0; i < 80; ++i) {
      check(std::abs(horizontal.u[j * 80 + i] - vertical.v[i * 20 + j]) < 1e-8,
            "Channel velocity must be invariant under axis exchange");
      check(std::abs(horizontal.v[j * 80 + i] - vertical.u[i * 20 + j]) < 1e-8,
            "Transverse velocity must be invariant under axis exchange");
    }
}
