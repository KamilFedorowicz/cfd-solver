#include "cfd/mesh/CartesianMesh.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace cfd {
CartesianMesh::CartesianMesh(const Domain &d, double dx, double dy)
    : dx_(dx), dy_(dy) {
  auto errors = d.validate(dx, dy);
  if (!errors.empty())
    throw std::invalid_argument(errors.front());
  int maxI = -2147483647, maxJ = maxI;
  minI_ = 2147483647;
  minJ_ = minI_;
  for (auto const &b : d.blocks()) {
    int i = std::lround(b.x / dx), j = std::lround(b.y / dy),
        w = std::lround(b.width / dx), h = std::lround(b.height / dy);
    minI_ = std::min(minI_, i);
    minJ_ = std::min(minJ_, j);
    maxI = std::max(maxI, i + w);
    maxJ = std::max(maxJ, j + h);
  }
  nx_ = maxI - minI_;
  ny_ = maxJ - minJ_;
  ids_.assign(nx_ * ny_, -1);
  for (auto const &b : d.blocks()) {
    int x = std::lround(b.x / dx) - minI_, y = std::lround(b.y / dy) - minJ_,
        w = std::lround(b.width / dx), h = std::lround(b.height / dy);
    for (int j = y; j < y + h; ++j)
      for (int i = x; i < x + w; ++i) {
        int &id = ids_[j * nx_ + i];
        if (id >= 0)
          throw std::invalid_argument("Duplicate active cell");
        id = static_cast<int>(cells_.size());
        cells_.push_back({i + minI_, j + minJ_});
      }
  }
  constexpr std::array<int, 4> di{-1, 1, 0, 0}, dj{0, 0, -1, 1};
  for (int id = 0; id < cellCount(); ++id)
    for (int q = 0; q < 4; ++q) {
      auto &c = cells_[id];
      int n = cellId(c.i + di[q], c.j + dj[q]);
      c.neighbour[q] = n;
      if (n < 0)
        faces_.push_back({id, static_cast<Direction>(q)});
    }
  if (cells_.empty())
    throw std::invalid_argument("No active cells");
  std::vector<bool> seen(cells_.size());
  std::vector<int> stack{0};
  seen[0] = true;
  while (!stack.empty()) {
    int id = stack.back();
    stack.pop_back();
    for (int n : cells_[id].neighbour)
      if (n >= 0 && !seen[n]) {
        seen[n] = true;
        stack.push_back(n);
      }
  }
  if (std::find(seen.begin(), seen.end(), false) != seen.end())
    throw std::invalid_argument("Blocks form a disconnected domain");
}
int CartesianMesh::cellId(int i, int j) const {
  i -= minI_;
  j -= minJ_;
  return i < 0 || j < 0 || i >= nx_ || j >= ny_ ? -1 : ids_[j * nx_ + i];
}
bool CartesianMesh::active(int i, int j) const { return cellId(i, j) >= 0; }
} // namespace cfd
