#pragma once

#include "JointPool.h"
#include "Vertex.h"
#include <cstdint>
#include <iterator>
#include <memory>
#include <utility>

namespace Trax
{
struct Cell;
struct Joint;

/*
 * JointMerger merges joints either by appending to the end of the topmost row
 * or by merging with the previous row. The JointMerger is a friend of the JointPool
 * containing the joints in order to be able to find matching joints as quickly
 * as possible without having to use operator[] only, which requires iterative
 * calculations to find the correct buffer and the element in it.
 *
 * Non-copyable since JointPool is.
 */

class JointMerger
{
 public:
  JointMerger() = default;
  ~JointMerger() = default;
  JointMerger(JointMerger&& other) noexcept;

  JointMerger(const JointMerger& other) = delete;
  JointMerger& operator=(const JointMerger& other) = delete;
  JointMerger& operator=(JointMerger&& other) = delete;

  // Create a new joint from the pool
  Joint* create(const Vertex& vertex) { return m_pool.create_impl(vertex); }

  JointPool& pool() { return m_pool; }

  // Adjacent cells can share keys only in columns i and i+1. Clear the
  // previous range once per cell so later pieces of a saddle still meet.
  // Across 66 projected SmartMet fields vs 0b26025, this skipped 92.2%
  // of indirect isoline probes and 78.3% of isoband probes in serial runs.
  // Time saved (one/four threads) was 3.6/3.8% for lines and 1.4/2.2% for bands.
  void begin_cell(std::int32_t column)
  {
    if (column > m_previous_right)
      m_last_cell_start = m_last_cell_end;
    m_previous_right = column + 1;
  }

  // Merge new cell elements to to earlier ones on the same row
  void merge_cell();

  // Merge a full grid cell
  void merge_cell(const Cell& c);

  // Merge a closed ring from a grid cell
  void merge_cell(const Vertices& vertices);

  void finish_cell()
  {
    m_last_cell_start = m_last_cell_end;
    m_last_cell_end = m_pool.end();
    m_cell_merge_end = m_last_cell_end;
  }

  // Only the two rightmost corners can match the next cell on this row.
  void finish_strip(std::int32_t right)
  {
    m_previous_right = right;
    m_cell_merge_end = m_last_cell_end = m_last_cell_start = m_pool.end();
    --m_last_cell_start;
    --m_last_cell_start;
  }

  // Merge new row of elements to the previous one
  void merge_row();

  // Band-join boundaries: the topmost finished row (this band's top edge) and the first
  // finished row (this band's bottom edge). Used to stitch adjacent bands; see join_boundary.
  using Range = std::pair<JointPool::iterator, JointPool::iterator>;
  Range top_row() { return {m_row_start, m_row_end}; }
  Range bottom_row() { return {m_bottom_start, m_bottom_end}; }

 private:
  // The 4 KiB cache (9a5a2b9) reduced combined SmartMet contour time
  // by 4.0% serially and 4.5% with four threads in the four-run comparison.
  // One lazily allocated cache per active contour level and row band.
  // High bit marks a collision. Entries age out with the pool position.
  static constexpr unsigned slots = 1024;
  std::unique_ptr<std::uint32_t[]> m_cache;
  unsigned m_side = 0;
  std::int32_t m_previous_right = 0;

  JointPool m_pool;                                     // joints from one or more merged rows
  JointPool::iterator m_row_start{m_pool.end()};        // start position of topmost finished row
  JointPool::iterator m_row_end{m_pool.end()};          // end position of topmost finished row
  JointPool::iterator m_bottom_start{m_pool.end()};     // start of first finished row (bottom edge)
  JointPool::iterator m_bottom_end{m_pool.end()};       // end of first finished row (bottom edge)
  bool m_cache_complete = false;  // All eligible top-row keys were indexed.
  bool m_bottom_captured = false;                       // has the bottom boundary been captured yet
  JointPool::iterator m_last_cell_start{m_pool.end()};  // range of last cell
  JointPool::iterator m_last_cell_end{m_pool.end()};    // merge may include last cell plus one ring
  JointPool::iterator m_cell_merge_end{m_pool.end()};  // from current cell, this iterator tracks it
  std::int32_t m_maxrow = 0;  // maximum row number in the data so far in the topmost finished row
};

// Stitch the top boundary row of `lower` onto the bottom boundary row of `upper` (one level),
// linking joints across the two pools so that following next/prev/alt traverses both as one
// ring set. Same matching as merge_row. Both mergers must outlive ring building.
void join_boundary(JointMerger& lower, JointMerger& upper);

}  // namespace Trax
