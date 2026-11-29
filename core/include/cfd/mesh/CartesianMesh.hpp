#pragma once
#include "cfd/geometry/Domain.hpp"
#include <array>
#include <vector>
#include <optional>
namespace cfd {
enum class Direction { West=0, East=1, South=2, North=3 };
struct Cell { int i{}, j{}; std::array<int,4> neighbour{{-1,-1,-1,-1}}; };
struct BoundaryFace { int cell{}; Direction direction{}; };
class CartesianMesh {
public:
  CartesianMesh(const Domain& domain, double dx, double dy);
  [[nodiscard]] int cellCount() const noexcept { return static_cast<int>(cells_.size()); }
  [[nodiscard]] int nx() const noexcept { return nx_; } [[nodiscard]] int ny() const noexcept { return ny_; }
  [[nodiscard]] int minI() const noexcept { return minI_; } [[nodiscard]] int minJ() const noexcept { return minJ_; }
  [[nodiscard]] double dx() const noexcept { return dx_; } [[nodiscard]] double dy() const noexcept { return dy_; }
  [[nodiscard]] const Cell& cell(int id) const { return cells_.at(id); }
  [[nodiscard]] const std::vector<BoundaryFace>& externalFaces() const noexcept { return faces_; }
  [[nodiscard]] int cellId(int i,int j) const;
  [[nodiscard]] bool active(int i,int j) const;
private:
  double dx_{},dy_{}; int minI_{},minJ_{},nx_{},ny_{};
  std::vector<int> ids_; std::vector<Cell> cells_; std::vector<BoundaryFace> faces_;
};
}
