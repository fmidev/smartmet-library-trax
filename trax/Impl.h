#pragma once
#include "Builder.h"
#include "Segments.h"
#include "Cell.h"
#include "Contour.h"
#include "GeometryCollection.h"
#include "InterpolationType.h"
#include "IsobandLimits.h"
#include "IsolineValues.h"
#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace Trax
{
class Grid;

namespace detail
{
struct LevelWork
{
  std::size_t level;
  std::size_t size;
};

// Empty work estimates retain row order. Otherwise there is one entry
// per task, with its original index and estimated finalization cost.
void run_bands(std::vector<std::function<void()>>& tasks, std::vector<LevelWork> order = {});
}  // namespace detail

class Contour::Impl
{
 public:
  Impl() = default;

  void interpolation(InterpolationType itype) { m_itype = itype; }
  void closed_range(bool flag) { m_closed_range = flag; }
  void strict(bool flag) { m_strict = flag; }
  void validate(bool flag) { m_validate = flag; }
  void desliver(bool flag) { m_desliver = flag; }
  void shell(double value) { m_shell = value; }
  void threads(int n) { m_threads = n; }
  void subdivide(int n) { m_subdivide = n; }
  int subdivide() const { return m_subdivide; }

  // Calculate full set of contours
  GeometryCollections isobands(const Grid& grid, const IsobandLimits& limits);
  GeometryCollections isolines(const Grid& grid, const IsolineValues& limits);

 private:
  // Prepare for isoline calculations
  void init(const IsolineValues& values, std::size_t width, std::size_t height);

  // Prepare for isoband calculations
  void init(const IsobandLimits& limits, std::size_t width, std::size_t height);

  // Move the result for the caller
  GeometryCollections result();

  // Update all isolines from a single cell
  void isoline(const Cell& cell);

  // Update all isobands from a single cell
  void isoband(const Cell& cell);

  // Finalize results
  void finish_row();
  void finish_isolines();
  void finish_isobands();

  // Contour cell-rows [bbox.jmin..bbox.jmax] into m_builders without finalizing.
  // Shared by the single-threaded engine and by each parallel band.
  void contour_rows(const Grid& grid, const std::array<long, 4>& bbox, long nx, bool isobands);

  // Number of contiguous row-bands to split into for parallel contouring (>= 1).
  int band_count(long n_rows) const;

  // Grid loop helpers: single-threaded and parallel
  GeometryCollections isobands_impl(const Grid& grid, const std::array<long, 4>& bbox, long nx, long ny);
  GeometryCollections isobands_parallel(const Grid& grid, const std::array<long, 4>& bbox, long nx, long ny);
  GeometryCollections isolines_impl(const Grid& grid, const std::array<long, 4>& bbox, long nx, long ny);
  GeometryCollections isolines_parallel(const Grid& grid, const std::array<long, 4>& bbox, long nx, long ny);

  // Update a specific isoline from a single cell
  void isoline(int index, const Cell& c);

  // Update a specific isoband from a single cell
  void isoband(int index, const Cell& c);

  // Based on min/max values update contour indexes to be checked
  inline bool update_isolines_to_check(const MinMax& minmax);
  inline bool update_isobands_to_check(const MinMax& minmax);

  // ---- Member variables ----

  InterpolationType m_itype = InterpolationType::Linear;

  // Should the last range be closed [lo,hi] instead of half-open [lo,hi[
  bool m_closed_range = false;

  // Do not allow any internal errors in strict mode. Some projections
  // may cause problems for example near the poles due to rounding errors
  // in projection calculations, hence our default is false.
  bool m_strict = false;

  // Perform geometry validation with GEOS. This can be very slow.
  bool m_validate = false;

  // Remove slivers
  bool m_desliver = false;

  // Requested isolines
  IsolineValues m_isoline_values;

  // Requested isobands
  IsobandLimits m_isoband_limits;

  // Largest upper limit of the sorted isobands up to each index: unlike the upper limits it is
  // always in ascending order also when the isobands overlap or are nested
  std::vector<float> m_isoband_max_hi;
  bool m_contour_missing = false;

  // Extra shell extent or NaN if there is none
  double m_shell = 0;

  // Points at which a row of the grid being contoured has collapsed
  Pinches m_pinches;

  // Unfinished geometries, one for each contour
  using Builders = std::vector<Builder>;
  Builders m_builders;
  Vertices m_scratch;  // Private to this row-band worker.
  bool m_direct = false;
  std::vector<SegmentBatch> m_segments;

  // The range of isolinevalues or isobandlimits to be processed.
  //
  // Moving to the next cell to the right adjusts the values based on the assumption that the
  // contours are almost always almost the same.

  std::size_t m_min_index = 0;
  std::size_t m_max_index = 0;

  // Thread count: 1 = single-threaded (default), N>1 = N threads, 0 = auto
  int m_threads = 1;

  // Interior densification count per cell level-curve segment (0 = off, max 4).
  // When >0, inserts (m_subdivide - 1) bilinear samples between the entry and exit
  // edge vertices of the curve segment inside a cell. Edge vertices stay bit-identical
  // to the non-subdivided output, so JointMerger can still stitch cells along shared edges.
  int m_subdivide = 0;
};

}  // namespace Trax
