#include "cfd/boundary/Boundary.hpp"
#include <set>
namespace cfd {
void BoundarySet::add(BoundaryPatch p) { patches_.push_back(std::move(p)); }
std::optional<PrimitiveBC> BoundarySet::condition(int c, Direction d,
                                                  char v) const {
  for (auto const &p : patches_)
    for (auto f : p.faces)
      if (f.cell == c && f.direction == d)
        return v == 'u' ? p.u : v == 'v' ? p.v : p.p;
  return {};
}
std::vector<std::string> BoundarySet::validate(const CartesianMesh &m) const {
  std::vector<std::string> e;
  std::set<std::pair<int, int>> claimed;
  bool pin = false;
  for (auto f : m.externalFaces()) {
    auto k = std::pair{f.cell, (int)f.direction};
    auto u = condition(f.cell, f.direction, 'u'),
         v = condition(f.cell, f.direction, 'v'),
         p = condition(f.cell, f.direction, 'p');
    if (!u || !v || !p)
      e.push_back("Incomplete BC on external face");
    else if (!claimed.insert(k).second)
      e.push_back("Conflicting BC assignment");
    if (p && p->type == BCType::FixedValue)
      pin = true;
  }
  if (!pin && m.cellCount() == 0)
    e.push_back("No pressure reference possible");
  return e;
}
} // namespace cfd
