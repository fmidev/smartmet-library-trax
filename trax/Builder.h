#pragma once

#include "GeometryCollection.h"
#include "JointMerger.h"
#include "Topology.h"
#include <cstddef>
#include <vector>

namespace Trax
{
class JointPool;

class Builder
{
 public:
  Builder(std::size_t width, std::size_t height);
  Builder(Builder&& other) noexcept;

  ~Builder() = default;
  Builder() = delete;
  Builder(const Builder& other) = delete;
  Builder& operator=(const Builder& other) = delete;
  Builder& operator=(Builder&& other) = delete;

  // Get the final result
  GeometryCollection result();

  // Add rings from a single cell
  // void add(CellJoints& edges, std::size_t row);

  // Finalize (partial) results
  void finish_row();
  void finish_isolines(bool strict);
  void finish_isobands(bool strict, const Pinches& pinches = {});

  // Finalize across several band pools (the rings span all of them); the result is
  // accumulated into this builder's geometry. The single-pool variants delegate here.
  // The rings of isobands are split at the pinches of the grid.
  void finish_isolines(const std::vector<JointPool*>& pools, bool strict);
  void finish_isobands(const std::vector<JointPool*>& pools,
                       bool strict,
                       const Pinches& pinches = {});

  JointMerger& merger() { return m_merger; }

 private:
  GeometryCollection m_geom;  // final result

  JointMerger m_merger;  // Joints for all grid rows
};

}  // namespace Trax
