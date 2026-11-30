#include "cfd/geometry/Domain.hpp"
#include <cmath>
#include <stdexcept>
#include <unordered_set>
namespace cfd {
void Domain::addBlock(RectangularBlock b) {
  if (b.id.empty())
    throw std::invalid_argument("Block ID must not be empty");
  blocks_.push_back(std::move(b));
}
std::vector<std::string> Domain::validate(double dx, double dy) const {
  std::vector<std::string> e;
  if (dx <= 0 || dy <= 0) {
    e.push_back("dx and dy must be positive");
    return e;
  }
  if (blocks_.empty())
    e.push_back("Domain has no blocks");
  std::unordered_set<std::string> names;
  auto aligned = [](double v, double h) {
    return std::abs(v / h - std::round(v / h)) < 1e-9;
  };
  for (auto const &b : blocks_) {
    if (!names.insert(b.id).second)
      e.push_back("Duplicate block ID: " + b.id);
    if (b.width <= 0 || b.height <= 0)
      e.push_back("Non-positive extent: " + b.id);
    if (!aligned(b.x, dx) || !aligned(b.y, dy) || !aligned(b.width, dx) ||
        !aligned(b.height, dy))
      e.push_back("Grid misalignment: " + b.id);
  }
  for (size_t a = 0; a < blocks_.size(); ++a)
    for (size_t b = a + 1; b < blocks_.size(); ++b) {
      auto &A = blocks_[a];
      auto &B = blocks_[b];
      if (std::max(A.x, B.x) < std::min(A.x + A.width, B.x + B.width) - 1e-12 &&
          std::max(A.y, B.y) < std::min(A.y + A.height, B.y + B.height) - 1e-12)
        e.push_back("Overlapping blocks: " + A.id + ", " + B.id);
    }
  return e;
}
} // namespace cfd
