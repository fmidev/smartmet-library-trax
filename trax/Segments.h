#pragma once
#include "Builder.h"
#include "Cell.h"
#include "CellBuilder.h"
#include "GeometryCollection.h"
#include <vector>

namespace Trax
{
// Cells are appended in scan order by each row-band worker.
struct SegmentBatch
{
  std::vector<Cell> cells;
  int firstRow = 0, lastRow = 0;

  Builder* builder = nullptr;
  // Share a 64 MiB cell-buffer allowance among the levels in each worker.
  // Limit by powers of two to avoid an extra vector capacity doubling.
  std::size_t limit = 0;
  bool streaming = false;
  void flush(float level, long until);
  void add(const Cell& c, float level)
  {
    if (!streaming)
    {
      // Exact hits may create junctions or plateaus; missing cells can use diagonals.
      auto regular = [level](float z) { return z < level || z > level; };
      if (regular(c.p1.z) && regular(c.p2.z) && regular(c.p3.z) && regular(c.p4.z) &&
          cells.size() < limit)
      {
        cells.push_back(c);
        return;
      }
      flush(level, c.j);
    }
    CellBuilder::isoline_linear(builder->merger(), c, level, 0);
  }
};
GeometryCollection trace_segments(
    const std::vector<SegmentBatch*>& batches, float level, long first, long width, bool strict);
}  // namespace Trax
