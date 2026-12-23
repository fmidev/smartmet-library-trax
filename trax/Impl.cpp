#include "Impl.h"
#include "CellBuilder.h"
#include "Geos.h"
#include "Grid.h"
#include "GridPoint.h"
#include "JointMerger.h"
#include "Range.h"
#include <fmt/format.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/operation/valid/IsValidOp.h>
#include <macgyver/Cancellation.h>
#include <macgyver/Exception.h>
#include <macgyver/StringConversion.h>
#include <macgyver/ThreadPool.h>
#include <algorithm>  // std::minmax
#include <cmath>      // std::min and std::max
#include <exception>
#include <functional>  // std::function
#include <future>      // std::packaged_task / std::future
#include <limits>      // std::numeric_limits
#include <list>
#include <memory>  // std::make_shared
#include <mutex>   // std::mutex guarding the shared pool
#include <string>
#include <thread>   // std::thread::hardware_concurrency
#include <utility>  // std::pair and std::make_pair

#if 0
#include <iostream>
#endif

namespace Trax
{
class JointPool;

namespace
{
// Process-wide worker pool that band tasks are dispatched to. It is null until
// set_worker_threads enables it; while null every band runs on the calling thread, so
// contouring is single-threaded. The pool is sized once at startup by the host application.
// PoolHolder's destructor shuts the pool down (joining workers) before it is destroyed.
struct PoolHolder
{
  std::unique_ptr<Fmi::ThreadPool::ThreadPool<>> pool;
  ~PoolHolder()
  {
    if (pool)
      pool->shutdown();
  }
  PoolHolder() = default;
  PoolHolder(const PoolHolder&) = delete;
  PoolHolder& operator=(const PoolHolder&) = delete;
};

std::mutex g_pool_mutex;
PoolHolder g_pool_holder;

// True once set_worker_threads has enabled the shared pool. When false, band-parallel
// contouring has no workers to dispatch to, so callers fall back to the single-threaded
// engine instead of paying the band-decomposition overhead for no parallel gain.
bool worker_pool_enabled()
{
  std::scoped_lock lock(g_pool_mutex);
  return g_pool_holder.pool != nullptr;
}

}  // namespace

// Against 67bcbb9, 24 paired four-thread rounds over 66 projected SmartMet
// fields saved 4.32% for lines and 5.32% for bands (240 cases per mode).
// Use counts already available after row processing, with no geometry scan.
// Run the largest level on the caller. Row tasks retain their original order.
// Dispatch the rest to the shared pool when available. Without workers,
// keep serial execution in the original order. Join all dispatched tasks
// before propagating the first exception in original task order.
// The bands are cancelled along with the request of the calling thread: its cancellation
// token is made current in the pool threads too.
void detail::run_bands(std::vector<std::function<void()>>& tasks, std::vector<LevelWork> order)
{
  Fmi::ThreadPool::ThreadPool<>* pool = nullptr;
  {
    std::scoped_lock lock(g_pool_mutex);
    pool = g_pool_holder.pool.get();
  }

  if (pool == nullptr || tasks.size() <= 1)
  {
    for (auto& task : tasks)
    {
      Fmi::check_cancelled();
      task();
    }
    return;
  }

  // The tasks refer to the data of the caller, hence all dispatched bands must have finished
  // before an exception may leave this function
  auto token = Fmi::current_cancellation_token();
  // Keep futures indexed by original level so the first exception in level
  // order wins even when the caller takes a later level.
  std::sort(order.begin(), order.end(), [](const LevelWork& a, const LevelWork& b) {
    return a.size != b.size ? a.size > b.size : a.level < b.level;
  });
  const auto index = [&](std::size_t i) { return order.empty() ? i : order[i].level; };
  const auto caller = index(0);
  std::vector<std::future<void>> futures(tasks.size());
  std::size_t failed = 0;
  std::exception_ptr error;
  try
  {
    for (std::size_t i = 1; i < tasks.size(); i++)
    {
      const auto level = index(i);
      auto task = std::make_shared<std::packaged_task<void()>>(
          [token, band = std::move(tasks[level])]()
          {
            Fmi::CancellationScope scope(token);
            Fmi::check_cancelled();
            band();
          });
      futures[level] = task->get_future();
      if (!pool->schedule([task]() { (*task)(); }))
        (*task)();  // scheduler full: run inline rather than drop the work
    }

    Fmi::check_cancelled();
    failed = caller;
    tasks[caller]();
  }
  catch (...)
  {
    error = std::current_exception();
  }

  for (std::size_t i = 0; i < futures.size(); ++i)
  {
    auto& future = futures[i];
    if (!future.valid())
      continue;
    try
    {
      future.get();  // wait for the dispatched bands
    }
    catch (...)
    {
      if (!error || i < failed)
      {
        failed = i;
        error = std::current_exception();
      }
    }
  }

  if (error)
    std::rethrow_exception(error);
}

namespace
{
std::string validate_geom(const Trax::GeometryCollection& geom)
{
  const auto factory = geos::geom::GeometryFactory::create();

  auto g = Trax::to_geos_geom(geom, factory);
  geos::operation::valid::IsValidOp validator(g.get());
  if (validator.isValid())
    return {};

  return validator.getValidationError()->toString();
}

void desliver_geoms(std::vector<GeometryCollection>& geoms)
{
  for (auto& geom : geoms)
    geom.desliver();
}

std::list<std::string> validate_isobands(const GeometryCollections& geoms,
                                         const IsobandLimits& limits)
{
  std::list<std::string> details;
  for (auto i = 0UL; i < geoms.size(); i++)
  {
    const auto& tmp = geoms[i];
    std::string err;
    try
    {
      err = validate_geom(tmp);
    }
    catch (const std::exception& e)
    {
      err = e.what();
    }
    if (!err.empty())
    {
      details.emplace_back("Isoband error: " + err);
      details.emplace_back(fmt::format("Limits: {}...{}", limits[i].lo(), limits[i].hi()));
      details.emplace_back("WKT: " + tmp.wkt());
    }
  }
  return details;
}

std::list<std::string> validate_isolines(const GeometryCollections& geoms,
                                         const IsolineValues& limits)
{
  std::list<std::string> details;
  for (auto i = 0UL; i < geoms.size(); i++)
  {
    const auto& tmp = geoms[i];
    auto err = validate_geom(tmp);
    if (!err.empty())
    {
      details.emplace_back("Isoline error: " + err);
      details.emplace_back("Isovalue: " + fmt::format("{}", limits[i]));
      details.emplace_back("WKT: " + tmp.wkt());
    }
  }
  return details;
}

[[noreturn]] void throw_with_details(
    const Grid& grid, long imin, long imax, long jmin, long jmax, long nx, long ny)
{
  std::string details;
  if (nx < 10 && ny < 10)
  {
    details += "\nValues:\n";
    for (int j = jmax + 1; j >= jmin; --j)
    {
      for (int i = imin; i <= imax + 1; ++i)
        details += fmt::format("{}\t", grid(i, j));
      details += "\n";
    }
    details += "Coords:\n";
    for (int j = jmax + 1; j >= jmin; --j)
    {
      for (int i = imin; i <= imax + 1; ++i)
        details += fmt::format("{} {}\t", grid.x(i, j), grid.y(i, j));
      details += "\n";
    }
  }
  Fmi::Exception ex(BCP, "Contouring failed!", nullptr);
  ex.addParameter("nx", Fmi::to_string(nx));
  ex.addParameter("ny", Fmi::to_string(ny));
  if (!details.empty())
    ex.addParameter("details", details);
  throw ex;
}

}  // namespace

// Size (or disable) the process-wide band worker pool. Call once at startup.
void Contour::set_worker_threads(std::size_t n)
{
  std::scoped_lock lock(g_pool_mutex);
  if (g_pool_holder.pool)
  {
    g_pool_holder.pool->shutdown();  // join existing workers before replacing
    g_pool_holder.pool.reset();
  }
  if (n > 0)
  {
    // The "trax" name makes the pool workers show up as "trax-1" ... "trax-N"
    // in top/htop/gdb (Fmi::ThreadPool names its workers "<name>-<n>").
    g_pool_holder.pool = std::make_unique<Fmi::ThreadPool::ThreadPool<>>(
        n, std::numeric_limits<std::size_t>::max(), "trax");
    g_pool_holder.pool->start();
  }
}

// Prepare for isoline calculations
void Contour::Impl::init(const IsolineValues& values, std::size_t width, std::size_t height)
{
  m_segments.clear();
  m_isoline_values = values;

  // Start the level search from the beginning, the levels of a previous call do not apply
  m_min_index = 0;
  m_max_index = 0;
  m_isoband_limits = IsobandLimits();
  m_isoline_values.sort();

  if (!m_isoline_values.valid())
    throw Fmi::Exception(BCP, "Isoline values not valid")
        .addParameter("Limits", m_isoline_values.dump());

  // Flag whether we should contour all valid values for later inversion to missing values
  // Sorting forces this case to be the first one in the list of isolines.
  if (!m_isoline_values.empty())
    m_contour_missing = std::isnan(m_isoline_values[0]);

  m_builders.clear();
  m_builders.reserve(m_isoline_values.size());
  for (auto i = 0UL; i < m_isoline_values.size(); i++)
    m_builders.emplace_back(width, height);
}

// Prepare for isoband calculations
void Contour::Impl::init(const IsobandLimits& limits, std::size_t width, std::size_t height)
{
  m_segments.clear();
  m_isoband_limits = limits;

  // Start the level search from the beginning, the levels of a previous call do not apply
  m_min_index = 0;
  m_max_index = 0;
  m_isoline_values = IsolineValues();
  m_isoband_limits.sort(m_closed_range);

  // The pinches of the grid of a previous call do not apply either
  m_pinches.clear();

  if (!m_isoband_limits.valid())
    throw Fmi::Exception(BCP, "Isoband limits not valid")
        .addParameter("Limits", m_isoband_limits.dump());

  // The isobands are sorted by their lower limits. The upper limits are not necessarily in
  // ascending order (0..100, 10..20, 30..40), but the largest one so far is. NaN is skipped.
  m_isoband_max_hi.clear();
  m_isoband_max_hi.reserve(m_isoband_limits.size());
  auto max_hi = -std::numeric_limits<float>::infinity();
  for (auto i = 0UL; i < m_isoband_limits.size(); i++)
  {
    if (m_isoband_limits[i].hi() > max_hi)
      max_hi = m_isoband_limits[i].hi();
    m_isoband_max_hi.push_back(max_hi);
  }

  // Flag whether we should contour all valid values for later inversion to missing values
  // Range sorting forces this case to be the first one in the list of isobands.
  if (!m_isoband_limits.empty())
    m_contour_missing = m_isoband_limits[0].missing();

  m_builders.clear();
  m_builders.reserve(m_isoband_limits.size());
  for (auto i = 0UL; i < m_isoband_limits.size(); i++)
    m_builders.emplace_back(width, height);
}

// Finish building a row
void Contour::Impl::finish_row()
{
  for (auto& builder : m_builders)
    builder.finish_row();
}

// Finalize results
void Contour::Impl::finish_isolines()
{
  for (auto& builder : m_builders)
    builder.finish_isolines(m_strict);
}

// Finalize results
void Contour::Impl::finish_isobands()
{
  for (auto i = 0UL; i < m_builders.size(); i++)
  {
    try
    {
      m_builders[i].finish_isobands(m_strict, m_pinches);
    }
    catch (...)
    {
      Fmi::Exception ex(BCP, "Failed to finish isoband", nullptr);
      ex.addParameter("lolimit", fmt::format("{}", m_isoband_limits[i].lo()));
      ex.addParameter("hilimit", fmt::format("{}", m_isoband_limits[i].hi()));
      throw ex;
    }
  }
}

// Move the result for the caller
GeometryCollections Contour::Impl::result()
{
  GeometryCollections geoms;
  geoms.resize(m_builders.size());
  for (auto i = 0UL; i < m_builders.size(); i++)
  {
    auto pos = (!m_isoline_values.empty() ? m_isoline_values.original_position(i)
                                          : m_isoband_limits.original_position(i));
    geoms[pos] = m_builders[i].result();
  }
  return geoms;
}

bool Contour::Impl::update_isolines_to_check(const MinMax& minmax)
{
  // Only contouring missing values? Exit now to make later logic easier
  if (m_contour_missing && m_isoline_values.size() == 1)
    return false;

  float minvalue = minmax.first;
  float maxvalue = minmax.second;

  auto n = m_isoline_values.size();
  auto n0 = (m_contour_missing ? 1UL : 0UL);

  m_min_index = std::max(m_min_index, n0);
  m_max_index = std::max(m_max_index, n0);

  while (m_min_index > 0 && minvalue <= m_isoline_values[m_min_index - 1])
    --m_min_index;
  while (m_min_index < n - 1 && minvalue > m_isoline_values[m_min_index])
    ++m_min_index;

  m_max_index = std::max(m_max_index, m_min_index);

  while (m_max_index > n0 && maxvalue < m_isoline_values[m_max_index])
    --m_max_index;
  while (m_max_index < n - 1 && maxvalue >= m_isoline_values[m_max_index + 1])
    ++m_max_index;

  // The range may now be from 0 to 0, we must check the limits to finally accept the interval
  bool ok = (m_min_index <= m_max_index && minvalue <= m_isoline_values[m_min_index] &&
             maxvalue >= m_isoline_values[m_max_index]);

  return ok;
}

bool Contour::Impl::update_isobands_to_check(const MinMax& minmax)
{
  // Only contouring missing values? Exit now to make later logic easier
  if (m_contour_missing && m_isoband_limits.size() == 1)
    return false;

  float minvalue = minmax.first;
  float maxvalue = minmax.second;

#if 0  
  if (std::isnan(minvalue))
    return false;
#endif

  auto n = m_isoband_limits.size();

  // Ignore possible NaN...NaN range in the search, it will be isobanded separately if necessary
  auto n0 = (m_contour_missing ? 1UL : 0UL);
  m_min_index = std::max(m_min_index, n0);
  m_max_index = std::max(m_max_index, n0);

  // Find the first isoband whose upper limit is above the minimum. The search uses the largest
  // upper limit so far, since an earlier isoband may contain the later ones.
  while (m_min_index > n0 && minvalue < m_isoband_max_hi[m_min_index - 1])
    --m_min_index;
  while (m_min_index + 1 < n && minvalue >= m_isoband_max_hi[m_min_index])
    ++m_min_index;

  m_max_index = std::max(m_max_index, m_min_index);

  while (m_max_index > n0 && maxvalue < m_isoband_limits[m_max_index].lo())
    --m_max_index;
  while (m_max_index + 1 < n && maxvalue >= m_isoband_limits[m_max_index + 1].lo())
    ++m_max_index;

  // Final validity check which may fail at index n0 or n-1

  bool ok = (m_min_index < m_isoband_limits.size() &&
             m_isoband_limits[m_min_index].overlaps(minvalue, maxvalue));

  return ok;
}

namespace
{
// Full isoband cells and flat isoline cells share the same four corners.
// Only corners on the lower limit are non-ghosts.
// Preserve the builder's insertion order and all shared-edge cancellations.
void merge_full_cell(JointMerger& merger, const Cell& c, float lo, Vertices& corners)
{
  corners.clear();
  corners.push_back(Vertex(c.i, c.j, VertexType::Corner, c.p1.x, c.p1.y, c.p1.z != lo));
  corners.push_back(Vertex(c.i, c.j + 1, VertexType::Corner, c.p2.x, c.p2.y, c.p2.z != lo));
  corners.push_back(Vertex(c.i + 1, c.j + 1, VertexType::Corner, c.p3.x, c.p3.y, c.p3.z != lo));
  corners.push_back(Vertex(c.i + 1, c.j, VertexType::Corner, c.p4.x, c.p4.y, c.p4.z != lo));
  merger.begin_cell(c.i);
  merger.merge_cell(corners);
  merger.finish_cell();
}

inline bool has_missing(const Cell& c)
{
  return std::isnan(c.p1.z) || std::isnan(c.p2.z) || std::isnan(c.p3.z) || std::isnan(c.p4.z);
}

// Only use ordinary comparisons after excluding NaNs. A partially missing
// cell can still contribute a triangle, so keep minmax(c) for that case.
// Together with inlining the level searches, this saved 0.96% for lines and
// 2.94% for bands vs 2cd9157 in a serial run over 66 projected SmartMet fields.
inline MinMax finite_range(const Cell& c)
{
  const auto values = {c.p1.z, c.p2.z, c.p3.z, c.p4.z};
  return {std::min(values), std::max(values)};
}
}  // namespace

void Contour::Impl::isoline(const Cell& c)
{
  const bool missing = has_missing(c);
  const auto range = missing ? minmax(c) : finite_range(c);
  if (update_isolines_to_check(range))
  {
    for (auto index = m_min_index; index <= m_max_index; ++index)
    {
      if (!m_segments.empty())
        m_segments[index].add(c, m_isoline_values[index]);
      else if (!missing && range.first == range.second && range.first == m_isoline_values[index] &&
               m_itype == InterpolationType::Linear)
        merge_full_cell(m_builders[index].merger(), c, c.p1.z, m_scratch);
      else
        isoline(index, c);
    }
  }

  // Contour valid values if not handled above for later inversion to missing values
  if (m_contour_missing)
    isoline(0, c);
}

void Contour::Impl::isoband(const Cell& c)
{
  const auto range = has_missing(c) ? minmax(c) : finite_range(c);
  if (update_isobands_to_check(range))
  {
    // Process isobands min_index...max_index
    for (auto index = m_min_index; index <= m_max_index; ++index)
      isoband(index, c);
  }

  // Contour valid values if not handled above for later inversion to missing values
  if (m_contour_missing)
    isoband(0, c);
}

void Contour::Impl::isoband(int index, const Cell& c)
{
  auto& builder = m_builders[index];
  auto& merger = builder.merger();
  auto range = m_isoband_limits[index];

  switch (m_itype)
  {
    case InterpolationType::Linear:
      CellBuilder::isoband_linear(merger, c, range, m_subdivide, m_scratch);
      break;
    case InterpolationType::Midpoint:
      CellBuilder::isoband_midpoint(merger, c, range, m_shell);
      break;
    case InterpolationType::Logarithmic:
      CellBuilder::isoband_logarithmic(merger, c, range, m_subdivide);
      break;
  }
}

void Contour::Impl::isoline(int index, const Cell& c)
{
  auto& builder = m_builders[index];
  auto& merger = builder.merger();
  auto limit = m_isoline_values[index];

  switch (m_itype)
  {
    case InterpolationType::Linear:
      CellBuilder::isoline_linear(merger, c, limit, m_subdivide, m_scratch);
      break;
    case InterpolationType::Logarithmic:
      CellBuilder::isoline_logarithmic(merger, c, limit, m_subdivide);
      break;
    case InterpolationType::Midpoint:
      break;
  }
}

namespace
{
// Estimate staging pressure once for the whole grid. All workers must agree
// on the assembly path. Sampling affects cost only, never cell eligibility.
bool prefer_segments(const Grid& grid, const std::array<long, 4>& box, const IsolineValues& levels)
{
  const auto width = box[2] - box[0] + 1;
  const auto height = box[3] - box[1] + 1;
  if (width < 64 || height < 64)
    return true;

  // Stratify the samples, varying the offset to avoid locking onto periodic data.
  constexpr int side = 16;
  unsigned seed = 17;
  auto offset = [&seed](long length, int bin)
  {
    seed = seed * 1664525u + 1013904223u;
    return (bin * 256L + (seed >> 24)) * length / (side * 256L);
  };
  int crossings = 0;
  int hits = 0;
  for (int y = 0; y < side; ++y)
    for (int x = 0; x < side; ++x)
    {
      const auto i = box[0] + offset(width, x);
      const auto j = box[1] + offset(height, y);
      if (!grid.valid(i, j))
        continue;
      const float a = grid(i, j), b = grid(i + 1, j);
      const float c = grid(i, j + 1), d = grid(i + 1, j + 1);
      if (!(std::isfinite(a) && std::isfinite(b) && std::isfinite(c) && std::isfinite(d)))
        continue;
      const float lo = std::min({a, b, c, d});
      const float hi = std::max({a, b, c, d});
      std::size_t first = 0, end = levels.size();
      while (first < end)
      {
        const auto mid = first + (end - first) / 2;
        if (levels[mid] < lo)
          first = mid + 1;
        else
          end = mid;
      }
      // Dense fields exceed the staging budget. Exact hits force replay,
      // but ignore flat background cells when estimating active crossings.
      for (auto k = first; k < levels.size() && levels[k] <= hi; ++k)
      {
        if (lo != hi && ++crossings > side * side / 4)
          return false;
        if (levels[k] == a && ++hits > side * side / 2)
          return false;
      }
    }
  return true;
}

// Extract data from grid valid area. Infinite values are treated as missing
// like NaN, interpolating towards them would produce NaN coordinates. The same
// applies to values <= -1 in logarithmic interpolation, log1p is not finite for them.
void fill_buffers(const Grid& grid,
                  const GridRows* rows,
                  const std::array<long, 4>& area,
                  std::size_t j,
                  bool logarithmic,
                  std::vector<GridPoint>& points)
{
  auto imin = area[0];
  if (rows && rows->read_row(imin, j, points.size(), points.data()))
  {
    for (auto& point : points)
      if (std::isinf(point.z) || (logarithmic && point.z <= -1))
        point.z = std::numeric_limits<float>::quiet_NaN();
    return;
  }
  for (auto i = 0UL; i < points.size(); i++)
  {
    auto ii = i + imin;
    float z = grid(ii, j);
    if (std::isinf(z) || (logarithmic && z <= -1))
      z = std::numeric_limits<float>::quiet_NaN();
    points[i] = GridPoint(grid.x(ii, j), grid.y(ii, j), z);
  }
}
}  // namespace

// Single-threaded grid loop for isobands; caller handles desliver/validate
// Contour the cell-rows [bbox.jmin..bbox.jmax] into m_builders. This is the shared grid
// loop used both by the single-threaded engine and by each parallel band; it stops short
// of finalizing so that bands can be stitched together before rings are built.
void Contour::Impl::contour_rows(const Grid& grid,
                                 const std::array<long, 4>& bbox,
                                 long nx,
                                 bool isobands)
{
  const auto imin = bbox[0];
  const auto jmin = bbox[1];
  const auto imax = bbox[2];
  const auto jmax = bbox[3];

  long shift = grid.shift();
  const auto imid = shift - imin;
  const auto needs_two_passes = (shift != 0 && shift > imin && shift < imax);

  // Accessing data through grid is sometimes slow, so we buffer the values into vectors
  // and just swap them after each row to avoid unnecessary copying.
  std::vector<GridPoint> row1(nx);
  std::vector<GridPoint> row2(nx);
  const bool logarithmic = (m_itype == InterpolationType::Logarithmic);
  // On 54 SmartMet fields, bulk NormalGrid reads cut combined serial contour time
  // by 9.0% in EPSG 3035 and 9.5% in EPSG 3857 versus scalar access (6862ba7).
  const auto* rows = dynamic_cast<const GridRows*>(&grid);
  fill_buffers(grid, rows, bbox, jmin, logarithmic, row1);

  // Boundary strips (9d46651) gave 9.6x on a constant synthetic grid and
  // 1.01x on a dense grid with one thread. Interior coverage matters.
  // Only a single, unambiguous owner may replace a run of ordinary cells.
  bool strips = isobands && !m_contour_missing &&
                m_itype == InterpolationType::Linear && nx >= 5;
  for (std::size_t k = 1; strips && k < m_isoband_limits.size(); ++k)
    strips = m_isoband_limits[k - 1].hi() <= m_isoband_limits[k].lo();

  if (strips)
  {
    // -2 invalid or outside all bands, -1 mixed, otherwise the sole band covering the cell.
    std::vector<int> below(nx, -1), current(nx, -1), above(nx, -1);
    std::vector<GridPoint> row3(nx);
    int hint = 0;
    const int count = static_cast<int>(m_isoband_limits.size());
    auto classify = [&](long j, const auto& bottom, const auto& top, auto& tags)
    {
      auto classify_span = [&](long begin, long end)
      {
        for (long i = begin; i < end; ++i)
        {
          // Skipping missing runs (5969d05) cut serial band time by 5.7% across
          // 240 projected SmartMet field, adapter and projection combinations.
          // A run of missing vertical edges contains no ordinary isoband.
          // Stop at the first mixed cell or the end of this side of the wrap.
          if (std::isnan(bottom[i].z) && std::isnan(top[i].z))
          {
            while (i < end && std::isnan(bottom[i + 1].z) && std::isnan(top[i + 1].z))
              tags[i++] = -2;
            if (i == end)
              break;
          }
          const float z = bottom[i].z;
          while (hint && z < m_isoband_limits[hint].lo())
            --hint;
          while (hint + 1 < count && z >= m_isoband_limits[hint].hi())
            ++hint;
          const auto range = m_isoband_limits[hint];

          // A cell entirely below, between or above the bands contributes nothing even if
          // masked. As for isolines, reuse the shared edge until the run ends.
          // This gave 2.7x on one band of a 2880x1441 temperature grid and 2.1x on seven
          // bands of radar rain, serially vs a93499c. Covering bands cost within 2%.
          const bool under = z < range.lo();
          if (under || z >= range.hi())
          {
            constexpr float inf = std::numeric_limits<float>::infinity();
            const float below_band = (hint > 0 ? m_isoband_limits[hint - 1].hi() : -inf);
            const float above_band = (hint + 1 < count ? m_isoband_limits[hint + 1].lo() : inf);
            const float lo = under ? below_band : range.hi();
            const float hi = under ? range.lo() : above_band;
            auto edge_outside = [&](long x)
            { return bottom[x].z >= lo && bottom[x].z < hi && top[x].z >= lo && top[x].z < hi; };
            if (edge_outside(i))
            {
              while (i < end && edge_outside(i + 1))
                tags[i++] = -2;
              if (i == end)
                break;
            }
          }
          if (!grid.valid(imin + i, j))
          {
            tags[i] = -2;
            continue;
          }
          auto inside = [&](float v) { return v >= range.lo() && v < range.hi(); };
          if (!inside(bottom[i].z) || !inside(top[i].z))
          {
            tags[i] = -1;
            continue;
          }

          // Shifted strips plus shared-edge reuse (4bc4e65) cut band time by 39%
          // on 12 Pacific Mercator wave fields with one thread and 50% with four.
          // Within a full strip the shared edge is already inside this band.
          // Only the two new corners need testing until the strip ends.
          for (;;)
          {
            if (!inside(top[i + 1].z) || !inside(bottom[i + 1].z))
            {
              tags[i] = -1;
              break;
            }
            tags[i] = hint;
            if (++i == end)
              return;
            if (!grid.valid(imin + i, j))
            {
              tags[i] = -2;
              break;
            }
          }
        }
      };
      // Keep the seam check out of the per-cell loop, including on unshifted grids.
      if (needs_two_passes)
      {
        classify_span(0, imid - 1);
        tags[imid - 1] = -2;
        classify_span(imid, nx - 1);
      }
      else
        classify_span(0, nx - 1);
    };
    fill_buffers(grid, rows, bbox, jmin + 1, logarithmic, row2);
    classify(jmin, row1, row2, current);
    for (long j = jmin; j <= jmax; ++j)
    {
      Fmi::check_cancelled();
      if (j < jmax)
      {
        fill_buffers(grid, rows, bbox, j + 2, logarithmic, row3);
        classify(j + 1, row2, row3, above);
      }
      else
        std::fill(above.begin(), above.end(), -1);

      // Keep the scalar traversal order and continuous logical columns across the wrap.
      // The skipped seam cell and the row sentinel terminate strips on each side.
      auto emit = [&](long begin, long end, long column)
      {
        for (long i = begin; i < end; ++i)
        {
          const int level = current[i];
          if (level == -2)
            continue;
          const Cell cell(row1[i], row2[i], row2[i + 1], row1[i + 1], column + i, j);
          if (level < 0)
          {
            isoband(cell);
            continue;
          }

          // Seed the strip using normal left-edge cancellation. A full cell always
          // ends with its upper-right and lower-right corners, in that order.
          auto& merger = m_builders[level].merger();
          const float lo = m_isoband_limits[level].lo();
          merge_full_cell(merger, cell, lo, m_scratch);
          if (current[i + 1] != level)
            continue;

          auto it = merger.pool().end();
          Joint* bottom = *--it;
          Joint* top = *--it;
          do
          {
            ++i;
            const bool last = current[i + 1] != level;
            // Both rows must agree on every suppressed point. Keep the first
            // cell's right edge in BOTH rows, plus every exposed boundary point.
            auto keep = [&](const auto& other)
            { return last || other[i - 1] != level || other[i] != level || other[i + 1] != level; };
            const long x = i + 1;
            if (keep(above))
            {
              const auto& p = row2[x];
              auto* next =
                  merger.create(Vertex(column + x, j + 1, VertexType::Corner, p.x, p.y, p.z != lo));
              top->next = next;
              next->set_prev(top);
              top = next;
            }
            if (keep(below))
            {
              const auto& p = row1[x];
              auto* next =
                  merger.create(Vertex(column + x, j, VertexType::Corner, p.x, p.y, p.z != lo));
              bottom->set_prev(next);
              next->next = bottom;
              bottom = next;
            }
          } while (current[i + 1] == level);
          top->next = bottom;
          bottom->set_prev(top);
          merger.finish_strip(bottom->column);
        }
      };
      if (needs_two_passes)
      {
        emit(imid, nx - 1, imin);
        emit(0, imid - 1, imin + nx - 1);
      }
      else
        emit(0, nx - 1, imin);
      finish_row();
      below.swap(current);
      current.swap(above);
      row1.swap(row2);
      row2.swap(row3);
    }
    return;
  }

  if (!isobands && m_direct && !needs_two_passes)
  {
    m_segments.resize(m_isoline_values.size());
    const auto allowance = (64UL * 1024 * 1024) / sizeof(Cell) / m_segments.size();
    std::size_t limit = 1;
    while (limit <= allowance / 2)
      limit *= 2;
    for (std::size_t k = 0; k < m_segments.size(); ++k)
    {
      auto& batch = m_segments[k];
      batch.limit = limit;
      batch.builder = &m_builders[k];
      batch.firstRow = jmin;
      batch.lastRow = jmax;
    }
  }
  std::vector<long> loop_limits;
  if (!needs_two_passes)
    loop_limits = {0, nx - 1};
  else
    loop_limits = {imid, nx - 1, 0, imid - 1};

  for (auto j = jmin; j <= jmax; j++)
  {
    Fmi::check_cancelled();

    fill_buffers(grid, rows, bbox, j + 1, logarithmic, row2);  // update the 2nd row

    // Keep Cell i,j coordinates continuous by applying a shift in the second loop
    auto ishift = 0;
    for (auto k = 0UL; k < loop_limits.size(); k += 2)
    {
      const auto end = loop_limits[k + 1];
      for (auto i = loop_limits[k]; i < end; ++i)
      {
        // The corresponding isoline saving for 5969d05 was 4.7% across the
        // same 240 projected SmartMet cases with one thread.
        // Skip only fully missing cells. Missing-value contours still need the mask.
        if (!isobands && !m_contour_missing && std::isnan(row1[i].z) && std::isnan(row2[i].z))
        {
          while (i < end && std::isnan(row1[i + 1].z) && std::isnan(row2[i + 1].z))
            ++i;
          if (i == end)
            break;
        }
        // The original interval check (1d549a5) saved 22.6% on a smooth synthetic
        // grid and 4.9% on a dense one, serially. The run extension (3584c1c)
        // saved 2.9% in the four-thread projected confirmation run vs e8d040e
        // with the accompanying strip changes included.
        // A cell strictly between two levels cannot contribute, even if masked.
        // Reuse the shared edge and stop at exact hits, NaNs or the end of this span.
        // The intervals below the first level and above the last one are open-ended. They
        // cover for example the dry areas of precipitation, and almost everything when
        // there is only one level. Infinite values have already been changed to NaN.
        // This gave 2.7x on one isoline of a 2880x1441 temperature grid and 2.2x on eight
        // isolines of radar rain, serially vs a93499c. Covering levels were unaffected.
        if (!isobands && !m_contour_missing)
        {
          constexpr float inf = std::numeric_limits<float>::infinity();
          const std::size_t k = m_min_index;
          const float level = m_isoline_values[k];
          const bool above = row1[i].z > level;
          const float below_level = (k > 0 ? m_isoline_values[k - 1] : -inf);
          const float above_level =
              (k + 1 < m_isoline_values.size() ? m_isoline_values[k + 1] : inf);
          const float lo = above ? level : below_level;
          const float hi = above ? above_level : level;
          auto inside = [lo, hi](float z) { return z > lo && z < hi; };
          auto edge_inside = [&](long x) { return inside(row1[x].z) && inside(row2[x].z); };
          if (edge_inside(i))
          {
            while (i < end && edge_inside(i + 1))
              ++i;
            if (i == end)
              break;
          }
        }
        if (!grid.valid(imin + i, j))
          continue;
        Cell cell(row1[i], row2[i], row2[i + 1], row1[i + 1], imin + i + ishift, j);
        if (isobands)
          isoband(cell);
        else
          isoline(cell);
      }
      ishift = loop_limits[k + 1];
    }

    if (m_segments.empty())
      finish_row();
    else
      for (auto& batch : m_segments)
        if (batch.streaming)
          batch.builder->finish_row();
    std::swap(row1, row2);  // roll down the coordinates to the bottom row
  }
}

GeometryCollections Contour::Impl::isobands_impl(const Grid& grid,
                                                  const std::array<long, 4>& bbox,
                                                  long nx,
                                                  long /* ny */)
{
  contour_rows(grid, bbox, nx, true);
  finish_isobands();
  return result();
}

// Number of contiguous row-bands for parallel contouring. Auto (0) uses hardware
// concurrency; otherwise the requested thread count. Never more bands than cell-rows.
int Contour::Impl::band_count(long n_rows) const
{
  if (n_rows < 2)
    return 1;
  unsigned hw = std::thread::hardware_concurrency();
  unsigned requested = (m_threads <= 0) ? std::max(1U, hw) : static_cast<unsigned>(m_threads);
  long bands = std::min<long>(requested, n_rows);
  return (bands < 1) ? 1 : static_cast<int>(bands);
}

// Parallel isoband contouring by horizontal row-bands.
//
// The grid's cell-rows are split into contiguous bands, each contoured independently into
// its own sub-Impl (one JointMerger/JointPool per level). Adjacent bands are then stitched
// along their single shared boundary row (join_boundary), after which each level's rings are
// assembled across all band pools. This traverses the grid once and scales with grid height
// rather than the number of levels. (Band tasks run serially here; see set_worker_threads for
// pooled parallel dispatch.)
GeometryCollections Contour::Impl::isobands_parallel(const Grid& grid,
                                                      const std::array<long, 4>& bbox,
                                                      long nx,
                                                      long ny)
{
  const auto n = m_isoband_limits.size();
  const auto jmin = bbox[1];
  const auto jmax = bbox[3];
  const long n_rows = jmax - jmin + 1;

  // Fall back to the single-threaded engine when there is nothing to gain: only one band, or no
  // worker pool has been enabled (so bands would just run serially with extra overhead).
  const int b = band_count(n_rows);
  if (b <= 1 || !worker_pool_enabled())
    return isobands_impl(grid, bbox, nx, ny);

  // Full level set in sorted order, so each band's m_builders[L] maps to sorted level L and
  // the parent's original_position(L) maps L back to the caller's order.
  IsobandLimits sub_limits;
  for (auto i = 0UL; i < n; i++)
    sub_limits.add(m_isoband_limits[i].lo(), m_isoband_limits[i].hi());

  // Split cell-rows into b contiguous bands, each with its own sub-Impl.
  std::vector<std::shared_ptr<Impl>> bands;
  std::vector<std::function<void()>> tasks;
  bands.reserve(b);
  tasks.reserve(b);
  const long chunk = (n_rows + b - 1) / b;  // ceiling division
  for (int k = 0; k < b; k++)
  {
    const long band_jmin = jmin + static_cast<long>(k) * chunk;
    if (band_jmin > jmax)
      break;
    const long band_jmax = std::min(band_jmin + chunk - 1, jmax);

    auto sub = std::make_shared<Impl>();
    sub->m_itype = m_itype;
    sub->m_strict = m_strict;
    // The limits have already been adjusted for a closed range, do not adjust them again
    sub->m_closed_range = false;
    sub->m_shell = m_shell;
    sub->m_subdivide = m_subdivide;
    sub->init(sub_limits, nx, ny);

    const std::array<long, 4> band_bbox{bbox[0], band_jmin, bbox[2], band_jmax};
    auto* raw = sub.get();
    tasks.emplace_back([raw, &grid, band_bbox, nx]() { raw->contour_rows(grid, band_bbox, nx, true); });
    bands.push_back(std::move(sub));
  }

  // Contour the bands (band 0 on this thread, the rest on the shared pool if any).
  detail::run_bands(tasks);

  // Stitch adjacent bands along their shared boundary row, per level.
  for (auto L = 0UL; L < n; L++)
    for (std::size_t k = 0; k + 1 < bands.size(); k++)
      join_boundary(bands[k]->m_builders[L].merger(), bands[k + 1]->m_builders[L].merger());

  // Assemble each level's rings across all band pools (rings may span several pools). Levels are
  // independent -- level L touches only the per-band pools for L -- so the assembly runs on the
  // same worker pool, one task per level.
  GeometryCollections final_result(n);
  std::vector<std::function<void()>> finalize_tasks;
  finalize_tasks.reserve(n);
  std::vector<detail::LevelWork> order;
  order.reserve(n);
  for (auto L = 0UL; L < n; L++)
  {
    std::size_t work = 0;
    for (const auto& band : bands)
      work += band->m_builders[L].merger().pool().size();
    order.push_back({L, work});
    finalize_tasks.emplace_back(
        [this, L, &bands, &final_result]()
        {
          std::vector<JointPool*> pools;
          pools.reserve(bands.size());
          for (auto& band : bands)
            pools.push_back(&band->m_builders[L].merger().pool());

          try
          {
            bands[0]->m_builders[L].finish_isobands(pools, m_strict, m_pinches);
          }
          catch (...)
          {
            Fmi::Exception ex(BCP, "Failed to finish isoband", nullptr);
            ex.addParameter("lolimit", fmt::format("{}", m_isoband_limits[L].lo()));
            ex.addParameter("hilimit", fmt::format("{}", m_isoband_limits[L].hi()));
            throw ex;
          }
          final_result[m_isoband_limits.original_position(L)] = bands[0]->m_builders[L].result();
        });
  }
  detail::run_bands(finalize_tasks, std::move(order));
  return final_result;
}

namespace
{
// Points at which a row of the grid has collapsed, such as the poles of a latlon grid in a
// polar map. The cells next to them are triangles, and the ring of an isoband may pass through
// such a point several times via different vertices. The outermost rows and columns may be
// padding outside the data, as in the grids of the contour engine, hence all the rows are
// checked, and only the columns between the outermost ones are compared. A row which has not
// collapsed differs at once.
Pinches find_pinches(const Grid& grid, long imin, long jmin, long imax, long jmax)
{
  Pinches pinches;
  if (imax < imin + 2)
    return pinches;

  for (auto j = jmin; j <= jmax + 1; j++)
  {
    const auto x = grid.x(imin + 1, j);
    const auto y = grid.y(imin + 1, j);
    if (std::isnan(x) || std::isnan(y))
      continue;
    bool collapsed = true;
    for (auto i = imin + 2; collapsed && i <= imax; i++)
      collapsed = (grid.x(i, j) == x && grid.y(i, j) == y);
    if (collapsed)
      pinches.push_back(Pinch{x, y});
  }
  return pinches;
}
}  // namespace

// Contour full grid
GeometryCollections Contour::Impl::isobands(const Grid& grid, const IsobandLimits& limits)
{
  if (limits.empty())
    return {};

  shell(grid.shell());

  const auto bbox = grid.bbox();
  const auto imin = bbox[0];
  const auto jmin = bbox[1];
  const auto imax = bbox[2];
  const auto jmax = bbox[3];

  if (imax < imin || jmax < jmin)
  {
    init(limits, 0, 0);
    return result();
  }

  const auto nx = imax - imin + 2;
  const auto ny = jmax - jmin + 2;

  try
  {
    init(limits, nx, ny);
    m_pinches = find_pinches(grid, imin, jmin, imax, jmax);

    auto res = (m_threads == 1) ? isobands_impl(grid, bbox, nx, ny)
                                 : isobands_parallel(grid, bbox, nx, ny);

    if (m_desliver)
      desliver_geoms(res);

    if (!m_validate)
      return res;

    auto details = validate_isobands(res, limits);

    if (!details.empty())
    {
      if (m_strict)
        throw Fmi::Exception(BCP, "Isoband validation failed").addDetails(details);

      for (const auto& row : details)
        std::cerr << row << '\n';
      std::cerr << std::flush;
    }
    return res;
  }
  catch (...)
  {
    Fmi::rethrow_if_cancelled();
    // Try to provide some info into the logs
    throw_with_details(grid, imin, imax, jmin, jmax, nx, ny);
  }
}

// Single-threaded grid loop for isolines; caller handles desliver/validate
GeometryCollections Contour::Impl::isolines_impl(const Grid& grid,
                                                  const std::array<long, 4>& bbox,
                                                  long nx,
                                                  long /* ny */)
{
  contour_rows(grid, bbox, nx, false);
  if (!m_segments.empty())
  {
    GeometryCollections geoms(m_segments.size());
    for (std::size_t k = 0; k < m_segments.size(); ++k)
      geoms[m_isoline_values.original_position(k)] =
          trace_segments({&m_segments[k]}, m_isoline_values[k], bbox[0], nx, m_strict);
    m_segments.clear();
    return geoms;
  }
  finish_isolines();
  return result();
}

// Parallel isoline contouring by horizontal row-bands (see isobands_parallel).
GeometryCollections Contour::Impl::isolines_parallel(const Grid& grid,
                                                      const std::array<long, 4>& bbox,
                                                      long nx,
                                                      long ny)
{
  const auto n = m_isoline_values.size();
  const auto jmin = bbox[1];
  const auto jmax = bbox[3];
  const long n_rows = jmax - jmin + 1;

  // Fall back to the single-threaded engine when there is nothing to gain: only one band, or no
  // worker pool has been enabled (so bands would just run serially with extra overhead).
  const int b = band_count(n_rows);
  if (b <= 1 || !worker_pool_enabled())
    return isolines_impl(grid, bbox, nx, ny);

  // Full level set in sorted order so each band's m_builders[L] maps to sorted level L.
  IsolineValues sub_values;
  for (auto i = 0UL; i < n; i++)
    sub_values.add(m_isoline_values[i]);

  // Split cell-rows into b contiguous bands, each with its own sub-Impl.
  std::vector<std::shared_ptr<Impl>> bands;
  std::vector<std::function<void()>> tasks;
  bands.reserve(b);
  tasks.reserve(b);
  const long chunk = (n_rows + b - 1) / b;  // ceiling division
  for (int k = 0; k < b; k++)
  {
    const long band_jmin = jmin + static_cast<long>(k) * chunk;
    if (band_jmin > jmax)
      break;
    const long band_jmax = std::min(band_jmin + chunk - 1, jmax);

    auto sub = std::make_shared<Impl>();
    sub->m_itype = m_itype;
    sub->m_strict = m_strict;
    sub->m_shell = m_shell;
    sub->m_subdivide = m_subdivide;
    sub->init(sub_values, nx, ny);
    sub->m_direct = m_direct;

    const std::array<long, 4> band_bbox{bbox[0], band_jmin, bbox[2], band_jmax};
    auto* raw = sub.get();
    tasks.emplace_back([raw, &grid, band_bbox, nx]() { raw->contour_rows(grid, band_bbox, nx, false); });
    bands.push_back(std::move(sub));
  }

  // Contour the bands (band 0 on this thread, the rest on the shared pool if any).
  detail::run_bands(tasks);

  // Segment batches join only when a level needs legacy assembly.
  if (bands.front()->m_segments.empty())
    for (auto L = 0UL; L < n; L++)
      for (std::size_t k = 0; k + 1 < bands.size(); k++)
        join_boundary(bands[k]->m_builders[L].merger(), bands[k + 1]->m_builders[L].merger());

  // Assemble each level's lines across all band pools (chains may span several pools). Levels are
  // independent, so assembly runs on the same worker pool, one task per level.
  GeometryCollections final_result(n);
  std::vector<std::function<void()>> finalize_tasks;
  finalize_tasks.reserve(n);
  std::vector<detail::LevelWork> order;
  order.reserve(n);
  for (auto L = 0UL; L < n; L++)
  {
    std::size_t work = 0;
    for (const auto& band : bands)
    {
      work += band->m_builders[L].merger().pool().size();
      // Each batch may have staged cells or already have switched to joints.
      if (!band->m_segments.empty())
        work += band->m_segments[L].cells.size();
    }
    order.push_back({L, work});
    finalize_tasks.emplace_back(
        [this, L, &bands, &final_result, nx, &bbox]()
        {
          if (!bands.front()->m_segments.empty())
          {
            std::vector<SegmentBatch*> inputs;
            for (auto& band : bands)
              inputs.push_back(&band->m_segments[L]);
            final_result[m_isoline_values.original_position(L)] =
                trace_segments(inputs, m_isoline_values[L], bbox[0], nx, m_strict);
            return;
          }
          std::vector<JointPool*> pools;
          pools.reserve(bands.size());
          for (auto& band : bands)
            pools.push_back(&band->m_builders[L].merger().pool());

          bands[0]->m_builders[L].finish_isolines(pools, m_strict);
          final_result[m_isoline_values.original_position(L)] = bands[0]->m_builders[L].result();
        });
  }
  detail::run_bands(finalize_tasks, std::move(order));
  return final_result;
}

// Contour full grid for isolines
GeometryCollections Contour::Impl::isolines(const Grid& grid, const IsolineValues& limits)
{
  if (limits.empty())
    return {};

  shell(grid.shell());

  auto bbox = grid.bbox();
  auto imin = bbox[0];
  auto jmin = bbox[1];
  auto imax = bbox[2];
  auto jmax = bbox[3];

  if (imax < imin || jmax < jmin)
  {
    init(limits, 0, 0);
    return result();
  }

  auto nx = imax - imin + 2;
  auto ny = jmax - jmin + 2;

  try
  {
    init(limits, nx, ny);

    m_direct = !m_contour_missing && m_subdivide < 2 && m_itype == InterpolationType::Linear &&
               grid.shift() == 0 && prefer_segments(grid, bbox, m_isoline_values);
    auto res = (m_threads == 1) ? isolines_impl(grid, bbox, nx, ny)
                                 : isolines_parallel(grid, bbox, nx, ny);

    if (m_desliver)
      desliver_geoms(res);

    if (!m_validate)
      return res;

    auto details = validate_isolines(res, limits);

    if (!details.empty())
    {
      if (m_strict)
        throw Fmi::Exception(BCP, "Isoband validation failed").addDetails(details);

      for (const auto& row : details)
        std::cerr << row << '\n';
      std::cerr << std::flush;
    }
    return res;
  }
  catch (...)
  {
    Fmi::rethrow_if_cancelled();
    // Try to provide some info into the logs
    throw_with_details(grid, imin, imax, jmin, jmax, nx, ny);
  }
}

}  // namespace Trax
