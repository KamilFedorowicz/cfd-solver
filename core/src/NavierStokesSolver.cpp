#include "cfd/solver/NavierStokesSolver.hpp"
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <cmath>
#include <stdexcept>
namespace cfd {
namespace {
int localI(const CartesianMesh &m, const Cell &c) { return c.i - m.minI(); }
int localJ(const CartesianMesh &m, const Cell &c) { return c.j - m.minJ(); }
} // namespace
NavierStokesSolver::NavierStokesSolver(const CartesianMesh &m,
                                       const BoundarySet &b, Fluid f,
                                       SolverControls c)
    : m_(m), bc_(b), fluid_(f), c_(c) {
  if (f.density <= 0 || f.kinematicViscosity < 0 || c.dt <= 0 || c.endTime <= 0)
    throw std::invalid_argument("Invalid properties or controls");
  auto e = b.validate(m);
  if (!e.empty())
    throw std::invalid_argument(e.front());
}
void NavierStokesSolver::applyVelocityBC(Fields &f) const {
  for (auto face : m_.externalFaces()) {
    const auto &c = m_.cell(face.cell);
    const int i = localI(m_, c), j = localJ(m_, c);
    const auto p = bc_.condition(face.cell, face.direction, 'p');
    const bool pressureFace = p && p->type == BCType::FixedValue;
    if (face.direction == Direction::West) {
      auto b = bc_.condition(face.cell, face.direction, 'u');
      if (b && b->type == BCType::FixedValue)
        f.uf(i, j) = b->value;
      else if (!pressureFace)
        f.uf(i, j) = f.uf(i + 1, j);
    }
    if (face.direction == Direction::East) {
      auto b = bc_.condition(face.cell, face.direction, 'u');
      if (b && b->type == BCType::FixedValue)
        f.uf(i + 1, j) = b->value;
      else if (!pressureFace)
        f.uf(i + 1, j) = f.uf(i, j);
    }
    if (face.direction == Direction::South) {
      auto b = bc_.condition(face.cell, face.direction, 'v');
      if (b && b->type == BCType::FixedValue)
        f.vf(i, j) = b->value;
      else if (!pressureFace)
        f.vf(i, j) = f.vf(i, j + 1);
    }
    if (face.direction == Direction::North) {
      auto b = bc_.condition(face.cell, face.direction, 'v');
      if (b && b->type == BCType::FixedValue)
        f.vf(i, j + 1) = b->value;
      else if (!pressureFace)
        f.vf(i, j + 1) = f.vf(i, j);
    }
  }
}
double NavierStokesSolver::divergence(const Fields &f, int id) const {
  const auto &c = m_.cell(id);
  const int i = localI(m_, c), j = localJ(m_, c);
  return (f.uf(i + 1, j) - f.uf(i, j)) / m_.dx() +
         (f.vf(i, j + 1) - f.vf(i, j)) / m_.dy();
}
void NavierStokesSolver::run(
    Fields &f,
    const std::function<void(const Fields &, const Diagnostics &)> &report,
    std::atomic_bool *cancel) {
  const int n = m_.cellCount();
  auto active = [&](int i, int j) {
    return m_.cellId(i + m_.minI(), j + m_.minJ()) >= 0;
  };
  auto id = [&](int i, int j) {
    return m_.cellId(i + m_.minI(), j + m_.minJ());
  };
  applyVelocityBC(f);
  double time = 0;
  // Tangential velocity lives half a cell from a boundary. Mirror the
  // prescribed wall value into a ghost point; zero-gradient faces copy it.
  auto ghost = [&](int a, int b, Direction side, char component,
                   double inside) {
    const auto first = bc_.condition(a, side, component),
               second = bc_.condition(b, side, component);
    if (first && second && first->type == BCType::FixedValue &&
        second->type == BCType::FixedValue)
      return first->value + second->value - inside;
    return inside;
  };
  for (int step = 1; step <= c_.maxSteps && time < c_.endTime - 1e-14; ++step) {
    if (cancel && cancel->load())
      return;
    const double dt = std::min(c_.dt, c_.endTime - time);
    Fields old = f, star = f;

    // First-order upwind convection on the staggered velocity grid.
    auto derivative = [](double minus, double centre, double plus, double speed,
                         double h) {
      return speed >= 0 ? (centre - minus) / h : (plus - centre) / h;
    };
    for (int j = 0; j < f.ny; ++j)
      for (int i = 1; i < f.nx; ++i)
        if (active(i - 1, j) && active(i, j)) {
          const int l = id(i - 1, j), r = id(i, j);
          const double u = old.uf(i, j), east = old.uf(i + 1, j),
                       west = old.uf(i - 1, j);
          // A missing pair of cells means a tangential wall, including internal
          // block edges. With one fluid cell the sample is a normal boundary
          // face.
          const double north = (!active(i - 1, j + 1) && !active(i, j + 1))
                                   ? ghost(l, r, Direction::North, 'u', u)
                                   : old.uf(i, j + 1);
          const double south = (!active(i - 1, j - 1) && !active(i, j - 1))
                                   ? ghost(l, r, Direction::South, 'u', u)
                                   : old.uf(i, j - 1);
          const double v = .25 * (old.vf(i - 1, j) + old.vf(i, j) +
                                  old.vf(i - 1, j + 1) + old.vf(i, j + 1));
          const double convection = u * derivative(west, u, east, u, m_.dx()) +
                                    v * derivative(south, u, north, v, m_.dy());
          const double lap = (east - 2 * u + west) / (m_.dx() * m_.dx()) +
                             (north - 2 * u + south) / (m_.dy() * m_.dy());
          star.uf(i, j) =
              u + dt * (fluid_.kinematicViscosity * lap - convection -
                        (old.p[r] - old.p[l]) / (fluid_.density * m_.dx()));
        }
    for (int j = 1; j < f.ny; ++j)
      for (int i = 0; i < f.nx; ++i)
        if (active(i, j - 1) && active(i, j)) {
          const int southCell = id(i, j - 1), northCell = id(i, j);
          const double v = old.vf(i, j), north = old.vf(i, j + 1),
                       south = old.vf(i, j - 1);
          const double east =
              (!active(i + 1, j - 1) && !active(i + 1, j))
                  ? ghost(southCell, northCell, Direction::East, 'v', v)
                  : old.vf(i + 1, j);
          const double west =
              (!active(i - 1, j - 1) && !active(i - 1, j))
                  ? ghost(southCell, northCell, Direction::West, 'v', v)
                  : old.vf(i - 1, j);
          const double u = .25 * (old.uf(i, j - 1) + old.uf(i + 1, j - 1) +
                                  old.uf(i, j) + old.uf(i + 1, j));
          const double convection = u * derivative(west, v, east, u, m_.dx()) +
                                    v * derivative(south, v, north, v, m_.dy());
          const double lap = (east - 2 * v + west) / (m_.dx() * m_.dx()) +
                             (north - 2 * v + south) / (m_.dy() * m_.dy());
          star.vf(i, j) =
              v + dt * (fluid_.kinematicViscosity * lap - convection -
                        (old.p[northCell] - old.p[southCell]) /
                            (fluid_.density * m_.dy()));
        }
    applyVelocityBC(star);
    bool hasPressure = false;
    for (auto face : m_.externalFaces())
      if (auto p = bc_.condition(face.cell, face.direction, 'p');
          p && p->type == BCType::FixedValue)
        hasPressure = true;
    std::vector<Eigen::Triplet<double>> t;
    Eigen::VectorXd rhs(n);
    for (int k = 0; k < n; ++k) {
      const auto &c = m_.cell(k);
      const bool pin = !hasPressure && k == 0;
      if (pin) {
        t.emplace_back(k, k, 1);
        rhs[k] = 0;
        continue;
      }
      double diag = 0;
      for (int q = 0; q < 4; ++q) {
        const int nb = c.neighbour[q];
        const double h = q < 2 ? m_.dx() : m_.dy();
        if (nb >= 0) {
          t.emplace_back(k, nb, 1 / (h * h));
          diag -= 1 / (h * h);
        } else if (auto p = bc_.condition(k, static_cast<Direction>(q), 'p');
                   p && p->type == BCType::FixedValue) {
          diag -= 2 / (h * h);
        }
      }
      t.emplace_back(k, k, diag);
      rhs[k] = fluid_.density / dt * divergence(star, k);
    }
    Eigen::SparseMatrix<double> A(n, n);
    A.setFromTriplets(t.begin(), t.end());
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lin;
    lin.analyzePattern(A);
    lin.factorize(A);
    Eigen::VectorXd phi = lin.solve(rhs);
    if (lin.info() != Eigen::Success)
      throw std::runtime_error("Pressure solve failed");
    f = star;
    for (int j = 0; j < f.ny; ++j)
      for (int i = 1; i < f.nx; ++i)
        if (active(i - 1, j) && active(i, j))
          f.uf(i, j) -= dt / fluid_.density *
                        (phi[id(i, j)] - phi[id(i - 1, j)]) / m_.dx();
    for (int j = 1; j < f.ny; ++j)
      for (int i = 0; i < f.nx; ++i)
        if (active(i, j - 1) && active(i, j))
          f.vf(i, j) -= dt / fluid_.density *
                        (phi[id(i, j)] - phi[id(i, j - 1)]) / m_.dy();
    for (auto face : m_.externalFaces())
      if (auto p = bc_.condition(face.cell, face.direction, 'p');
          p && p->type == BCType::FixedValue) {
        const auto &c = m_.cell(face.cell);
        const int i = localI(m_, c), j = localJ(m_, c);
        const double pb = p->value - old.p[face.cell];
        if (face.direction == Direction::West)
          f.uf(i, j) -=
              dt / fluid_.density * (phi[face.cell] - pb) / (.5 * m_.dx());
        if (face.direction == Direction::East)
          f.uf(i + 1, j) -=
              dt / fluid_.density * (pb - phi[face.cell]) / (.5 * m_.dx());
        if (face.direction == Direction::South)
          f.vf(i, j) -=
              dt / fluid_.density * (phi[face.cell] - pb) / (.5 * m_.dy());
        if (face.direction == Direction::North)
          f.vf(i, j + 1) -=
              dt / fluid_.density * (pb - phi[face.cell]) / (.5 * m_.dy());
      }
    for (int k = 0; k < n; ++k) {
      f.p[k] += phi[k];
      for (int q = 0; q < 4; ++q)
        if (m_.cell(k).neighbour[q] < 0)
          if (auto p = bc_.condition(k, static_cast<Direction>(q), 'p');
              p && p->type == BCType::FixedValue)
            f.p[k] = p->value;
    }
    applyVelocityBC(f);
    Diagnostics d;
    d.step = step;
    d.iteration = 1;
    d.time = time + dt;
    d.pResidual = (A * phi - rhs).norm() / std::max(1.0, rhs.norm());
    for (int k = 0; k < n; ++k) {
      const auto &c = m_.cell(k);
      const int i = localI(m_, c), j = localJ(m_, c);
      const double un = .5 * (f.uf(i, j) + f.uf(i + 1, j)),
                   vn = .5 * (f.vf(i, j) + f.vf(i, j + 1));
      d.uResidual = std::max(d.uResidual, std::abs(un - f.u[k]));
      d.vResidual = std::max(d.vResidual, std::abs(vn - f.v[k]));
      f.u[k] = un;
      f.v[k] = vn;
      const double q = divergence(f, k);
      d.maxDivergence = std::max(d.maxDivergence, std::abs(q));
      d.massImbalance += q;
      d.courant = std::max(
          d.courant, dt * (std::abs(un) / m_.dx() + std::abs(vn) / m_.dy()));
    }
    time += dt;
    if (report)
      report(f, d);
    if (d.courant > 10.0)
      throw std::runtime_error(
          "Simulation stopped: Courant number exceeded 10 (Co=" +
          std::to_string(d.courant) + "). Reduce the time step or velocity.");
  }
}
} // namespace cfd
