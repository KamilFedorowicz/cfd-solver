#pragma once
#include "cfd/mesh/CartesianMesh.hpp"
#include <string>
#include <vector>
#include <optional>
namespace cfd {
enum class BCType { FixedValue, ZeroGradient };
struct PrimitiveBC { BCType type{BCType::ZeroGradient}; double value{}; };
struct BoundaryPatch { std::string name; std::vector<BoundaryFace> faces; PrimitiveBC u, v, p; };
class BoundarySet {
public:
 void add(BoundaryPatch patch); [[nodiscard]] std::vector<std::string> validate(const CartesianMesh&) const;
 [[nodiscard]] std::optional<PrimitiveBC> condition(int cell, Direction d, char variable) const;
private: std::vector<BoundaryPatch> patches_;
};
}
