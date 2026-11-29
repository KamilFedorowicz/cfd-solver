#pragma once
#include "cfd/geometry/RectangularBlock.hpp"
#include <vector>
#include <string>
namespace cfd {
class Domain {
public:
  void addBlock(RectangularBlock block);
  [[nodiscard]] const std::vector<RectangularBlock>& blocks() const noexcept { return blocks_; }
  [[nodiscard]] std::vector<std::string> validate(double dx, double dy) const;
private: std::vector<RectangularBlock> blocks_;
};
}
