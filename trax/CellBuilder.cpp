#include "CellBuilder.h"
#include "Cell.h"
#include "GridPoint.h"
#include "JointMerger.h"
#include "Place.h"
#include "Range.h"
#include "Vertex.h"
#include "VertexType.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#if 0
#include <fmt/format.h>
#include <iostream>

bool print_it = true;
#endif

namespace Trax
{
namespace
{
struct point
{
  double x;
  double y;
  VertexType type;
  int di;
  int dj;
};

// Identifies one of the four cell edges when densifying a level-curve segment.
enum class Edge : std::uint8_t
{
  Left,    // p1 -> p2
  Top,     // p2 -> p3
  Right,   // p4 -> p3
  Bottom   // p1 -> p4
};

/*
 * Private small builder class to connect the vertices properly in a single grid cell.
 */

template <bool Logarithmic>
class JointBuilder
{
 public:
  JointBuilder(JointMerger& joints, const Range& range, Vertices& scratch)
      : m_range(range), m_joints(joints), m_vertices(scratch)
  {
    m_vertices.clear();
  }

  void build_linear(const Cell& c);
  void build_midpoint(const Cell& c, double shell);
  void build_missing(const Cell& c);  // with linear interpolation

  void set_isoline_mode() { m_isoline = true; }
  void set_subdivide(int n) { m_subdivide = n; }

  // Emit (m_subdivide - 1) Interior sample points on the bilinear level curve
  // of value `limit` between the edge intersection on ea and the one on eb.
  // Does nothing when m_subdivide <= 1. Edge intersection endpoints are added
  // separately by the caller to keep their (column, row, type, x, y) bit-identical
  // to the non-subdivided path, preserving JointMerger's ability to stitch
  // adjacent cells along the shared edge.
  void densify(const Cell& c, Edge ea, Edge eb, float limit);

 private:
  // Saddle point cases of build_linear
  void build_saddle_AIAI(const Cell& c);
  void build_saddle_BIBI(const Cell& c);
  void build_saddle_IAIA(const Cell& c);
  void build_saddle_IBIB(const Cell& c);
  void build_saddle_BIBA(const Cell& c);
  void build_saddle_AIAB(const Cell& c);
  void build_saddle_BABI(const Cell& c);
  void build_saddle_ABAI(const Cell& c);
  void build_saddle_IBAB(const Cell& c);
  void build_saddle_IABA(const Cell& c);
  void build_saddle_ABIB(const Cell& c);
  void build_saddle_BAIA(const Cell& c);
  void build_saddle_BABA(const Cell& c);
  void build_saddle_ABAB(const Cell& c);

  void build_edge(VertexType type,
                  int di,
                  int dj,
                  Place c1,
                  float z1,
                  int i1,
                  int j1,
                  const GridPoint& g1,
                  Place c2,
                  float z2,
                  int i2,
                  int j2,
                  const GridPoint& g2);
  void add(std::int32_t column, std::int32_t row, const point& p, float z);
  void add(std::int32_t column, std::int32_t row, VertexType vtype, const GridPoint& p);
  void add(std::int32_t column, std::int32_t row, VertexType vtype, const GridPoint& p, bool ghost);
  void add(std::int32_t column, std::int32_t row, VertexType vtype, double x, double y, float z);
  void add(std::int32_t column, std::int32_t row, VertexType vtype, double x, double y, bool ghost);
  void close();
  void finish_cell();

  point intersect(
      const GridPoint& p1, const GridPoint& p2, int di, int dj, VertexType type, float value) const;
  point intersect_left(const Cell& c, VertexType type) const;
  point intersect_top(const Cell& c, VertexType type) const;
  point intersect_right(const Cell& c, VertexType type) const;
  point intersect_bottom(const Cell& c, VertexType type) const;
  Place center_place(const Cell& c) const;

  // Lazy log1p cache: pointers to the 4 cell corners set at start of build_linear,
  // values computed on first use (NaN = not yet computed). Only active when Logarithmic=true.
  double get_lz(const GridPoint& p) const;
  const GridPoint* m_gp[4] = {nullptr, nullptr, nullptr, nullptr};
  mutable double m_lz[4] = {std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::quiet_NaN()};

  Range m_range;
  JointMerger& m_joints;
  Vertices& m_vertices;
  bool m_isoline = false;
  int m_subdivide = 0;  // 0 = off; N>0 = insert N-1 Interior samples per curve segment
};

template <bool Logarithmic>
point JointBuilder<Logarithmic>::intersect(
    const GridPoint& p1, const GridPoint& p2, int di, int dj, VertexType type, float value) const
{
  // These equality tests are necessary for handling value==lolimit cases without any rounding
  // errors! std::cout << fmt::format("{},{},{} - {},{},{} at {}\n", x1, y1, z1, x2, y2, z2, value);
  // This can happen for example when contouring MEPS forecasts where precipation is stored at
  // one decimal precision and the isoband range is for example 0.1...0.2.
  if (p1.z == value)
    return {p1.x, p1.y, VertexType::Corner, 0, 0};
  if (p2.z == value)
    return {p2.x, p2.y, VertexType::Corner, di, dj};

  // Note: If we do not convert value to double, we get a bit less accurate results in tests.
  //       If we do convert to doublen we'll have to clamp s to range [0...1]
  double z = value;

  if (p1.x < p2.x || (p1.x == p2.x && p1.y < p2.y))  // lexicographic sorting to guarantee the same
  {  // result even if input x1,y1 and x2,y2 are swapped
    double s = NAN;
    if constexpr (Logarithmic)
      s = (std::log1p(z) - get_lz(p2)) / (get_lz(p1) - get_lz(p2));
    else
      s = (z - p2.z) / (p1.z - p2.z);

    // std::clamp in C++17
    if (s < 0)
      s = 0;
    else if (s > 1)
      s = 1;

    auto x = p2.x + s * (p1.x - p2.x);
    auto y = p2.y + s * (p1.y - p2.y);
    if (x == p1.x && y == p1.y)
      return {x, y, VertexType::Corner, 0, 0};
    if (x == p2.x && y == p2.y)
      return {x, y, VertexType::Corner, di, dj};
    return {x, y, type, 0, 0};
  }

  double s = NAN;
  if constexpr (Logarithmic)
    s = (std::log1p(z) - get_lz(p1)) / (get_lz(p2) - get_lz(p1));
  else
    s = (z - p1.z) / (p2.z - p1.z);

  // std::clamp in C++17
  if (s < 0)
    s = 0;
  else if (s > 1)
    s = 1;

  auto x = p1.x + s * (p2.x - p1.x);
  auto y = p1.y + s * (p2.y - p1.y);
  if (x == p1.x && y == p1.y)
    return {x, y, VertexType::Corner, 0, 0};
  if (x == p2.x && y == p2.y)
    return {x, y, VertexType::Corner, di, dj};
  return {x, y, type, 0, 0};
}

// Utilities to avoid highly likely typos in repetitive code. As luck would have it,
// I managed to mess up all four the first time...
template <bool Logarithmic>
point JointBuilder<Logarithmic>::intersect_left(const Cell& c, VertexType type) const
{
  const auto limit = (type == VertexType::Vertical_lo ? m_range.lo() : m_range.hi());
  return intersect(c.p1, c.p2, 0, 1, type, limit);
}

template <bool Logarithmic>
point JointBuilder<Logarithmic>::intersect_top(const Cell& c, VertexType type) const
{
  const auto limit = (type == VertexType::Horizontal_lo ? m_range.lo() : m_range.hi());
  return intersect(c.p2, c.p3, 1, 0, type, limit);
}

template <bool Logarithmic>
point JointBuilder<Logarithmic>::intersect_right(const Cell& c, VertexType type) const
{
  const auto limit = (type == VertexType::Vertical_lo ? m_range.lo() : m_range.hi());
  return intersect(c.p4, c.p3, 0, 1, type, limit);
}

template <bool Logarithmic>
point JointBuilder<Logarithmic>::intersect_bottom(const Cell& c, VertexType type) const
{
  const auto limit = (type == VertexType::Horizontal_lo ? m_range.lo() : m_range.hi());
  return intersect(c.p1, c.p4, 1, 0, type, limit);
}

template <bool Logarithmic>
Place JointBuilder<Logarithmic>::center_place(const Cell& c) const
{
  if constexpr (!Logarithmic)
  {
    const auto z = (c.p1.z + c.p2.z + c.p3.z + c.p4.z) / 4;
    return place(z, m_range);
  }
  else
  {
    const auto z = std::expm1((get_lz(c.p1) + get_lz(c.p2) + get_lz(c.p3) + get_lz(c.p4)) / 4);
    return place(z, m_range);
  }
}

// Return log1p(p.z) with lazy caching keyed by GridPoint pointer.
// In linear mode this is never called; the if constexpr guard below is for
// the compiler so it can dead-code-eliminate the body for Logarithmic=false.
template <bool Logarithmic>
double JointBuilder<Logarithmic>::get_lz(const GridPoint& p) const
{
  if constexpr (!Logarithmic)
    return 0.0;  // unreachable in linear mode
  else
  {
    for (int i = 0; i < 4; ++i)
    {
      if (m_gp[i] == &p)
      {
        if (std::isnan(m_lz[i]))
          m_lz[i] = std::log1p(p.z);
        return m_lz[i];
      }
    }
    return std::log1p(p.z);  // fallback for GridPoints not in the cell (build_edge rare path)
  }
}

// Emit interior bilinear samples between two edge intersections at value `limit`.
// Endpoints are added separately by the caller and stay bit-identical to the
// non-subdivided path, so JointMerger's cross-cell stitching on the shared edges
// is unaffected. Interior vertices get sentinel (column, row) that cannot collide
// with any edge-intersection key and a VertexType::Interior that merge predicates
// skip explicitly.
// Edge parameter s along the directed edge (value from za to zb).
double edge_s(Edge e, double z1, double z2, double z3, double z4, double zc)
{
  double za = 0;
  double zb = 0;
  switch (e)
  {
    case Edge::Left:
      za = z1;
      zb = z2;
      break;
    case Edge::Top:
      za = z2;
      zb = z3;
      break;
    case Edge::Right:
      za = z4;
      zb = z3;
      break;
    case Edge::Bottom:
      za = z1;
      zb = z4;
      break;
  }
  if (za == zb)
    return 0.0;
  double s = (zc - za) / (zb - za);
  if (s < 0.0)
    s = 0.0;
  else if (s > 1.0)
    s = 1.0;
  return s;
}

// The (u,v) cell coordinates of edge parameter s along the edge
void edge_uv(Edge e, double s, double& u, double& v)
{
  switch (e)
  {
    case Edge::Left:
      u = 0.0;
      v = s;
      break;
    case Edge::Top:
      u = s;
      v = 1.0;
      break;
    case Edge::Right:
      u = 1.0;
      v = s;
      break;
    case Edge::Bottom:
      u = s;
      v = 0.0;
      break;
  }
}

// Solve the other coordinate of the bilinear level curve z1 + P*w + Q*x + D*w*x == zc
// given the dominant coordinate w, using the linear fallback if the denominator vanishes
double solve_other(double w, double fallback, double Q, double P, double z1, double zc, double D)
{
  const double denom = Q + D * w;
  if (std::abs(denom) < 1e-20)
    return fallback;
  return (zc - z1 - P * w) / denom;
}

// Clamp the value to [0,1] (NaN is passed through)
double clamp_unit(double value)
{
  if (value < 0.0)
    return 0.0;
  if (value > 1.0)
    return 1.0;
  return value;
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::densify(const Cell& c, Edge ea, Edge eb, float limit)
{
  if (m_subdivide < 2)
    return;

  // Corner values in the chosen space (raw or log1p).
  double z1 = NAN;
  double z2 = NAN;
  double z3 = NAN;
  double z4 = NAN;
  double zc = NAN;
  if constexpr (Logarithmic)
  {
    zc = std::log1p(static_cast<double>(limit));
    // intersect() snaps exact hits to the corner. Use the same value here:
    // get_lz caches log1p(float), which can differ from log1p(double) and
    // turn a single corner into a short arc with two coincident endpoints.
    auto corner = [&](const GridPoint& p) { return p.z == limit ? zc : get_lz(p); };
    z1 = corner(c.p1);
    z2 = corner(c.p2);
    z3 = corner(c.p3);
    z4 = corner(c.p4);
  }
  else
  {
    z1 = c.p1.z;
    z2 = c.p2.z;
    z3 = c.p3.z;
    z4 = c.p4.z;
    zc = limit;
  }

  // f(u,v) = z1 + B*u + C*v + D*u*v, solve f == zc for the level curve.
  const double B = z4 - z1;
  const double C = z2 - z1;
  const double D = (z1 + z3) - (z2 + z4);

  // Skip densification when the level curve is linear in (u, v). For rectilinear
  // grids that also implies a straight segment in world coords, so the samples
  // would just duplicate the straight edge the caller already draws.
  if (std::abs(D) < 1e-20)
    return;

  double ua = 0;
  double va = 0;
  double ub = 0;
  double vb = 0;
  edge_uv(ea, edge_s(ea, z1, z2, z3, z4, zc), ua, va);
  edge_uv(eb, edge_s(eb, z1, z2, z3, z4, zc), ub, vb);

  // At an exact corner hit the two intersections may be the same point.
  // Interior vertices would keep that point from collapsing during merging.
  if (ua == ub && va == vb)
    return;

  // At an edge equal to the contour, no interior samples are needed.
  if ((c.p1.z == limit || c.p3.z == limit) && (c.p2.z == limit || c.p4.z == limit))
    return;

  // If a constant edge is straddled by the opposite edge, the level at
  // that edge splits into two straight branches. Use the same linear
  // fallback for every level in this cell, including adjacent bands, so
  // a curved contour cannot cross the straight marching-squares segment.
  auto splits = [](float a, float b, float x, float y) {
    return a == b && ((x < a && y > a) || (x > a && y < a));
  };
  if (splits(c.p1.z, c.p2.z, c.p3.z, c.p4.z) || splits(c.p2.z, c.p3.z, c.p4.z, c.p1.z) ||
      splits(c.p3.z, c.p4.z, c.p1.z, c.p2.z) || splits(c.p4.z, c.p1.z, c.p2.z, c.p3.z))
    return;

  const bool u_dominant = std::abs(ub - ua) >= std::abs(vb - va);
  const bool ghost = (static_cast<double>(limit) != static_cast<double>(m_range.lo()));

  // Bail out if the bilinear level curve has an asymptote between the two edge
  // intersections. We solve one coordinate from the other via
  //   v = (zc - z1 - B*u) / (C + D*u)   (u dominant), or
  //   u = (zc - z1 - C*v) / (B + D*v)   (v dominant),
  // and step the dominant variable linearly from a to b. If the denominator
  // changes sign across [a..b] the curve diverges to +-infinity inside the
  // segment: the two endpoints sit on different hyperbola branches (a saddle
  // cell), so no single in-cell arc connects them. Linearly stepped samples
  // would jump across the asymptote and clamp onto a cell corner, producing a
  // spurious spike that self-intersects the polygon. Fall back to the straight
  // marching-squares segment (no interior samples) exactly as the linear
  // |D|~0 case above does; the endpoints the caller emits stay valid.
  {
    const double denom_a = u_dominant ? (C + D * ua) : (B + D * va);
    const double denom_b = u_dominant ? (C + D * ub) : (B + D * vb);
    if (denom_a * denom_b < 0.0)
      return;
  }

  // Unique (column, row) per interior sample. Vertex equality is integer-based on
  // (column, row, type), and VertexType::Interior plus sentinel columns keep these
  // out of collision range of any cell-edge vertex in the same pool.
  const std::int32_t base_col = std::numeric_limits<std::int32_t>::min() / 2 + c.i;
  const std::int32_t base_row = std::numeric_limits<std::int32_t>::min() / 2 + c.j * 16;

  for (int k = 1; k < m_subdivide; ++k)
  {
    const double t = static_cast<double>(k) / static_cast<double>(m_subdivide);
    double u = NAN;
    double v = NAN;
    if (u_dominant)
    {
      u = ua + t * (ub - ua);
      v = solve_other(u, va + t * (vb - va), C, B, z1, zc, D);
    }
    else
    {
      v = va + t * (vb - va);
      u = solve_other(v, ua + t * (ub - ua), B, C, z1, zc, D);
    }

    u = clamp_unit(u);
    v = clamp_unit(v);

    // Spatial bilinear mapping from (u, v) to world coords. Supports curvilinear cells.
    const double omu = 1.0 - u;
    const double omv = 1.0 - v;
    const double w1 = omu * omv;
    const double w2 = omu * v;
    const double w3 = u * v;
    const double w4 = u * omv;
    const double x = w1 * c.p1.x + w2 * c.p2.x + w3 * c.p3.x + w4 * c.p4.x;
    const double y = w1 * c.p1.y + w2 * c.p2.y + w3 * c.p3.y + w4 * c.p4.y;

    add(base_col, base_row + k, VertexType::Interior, x, y, ghost);
  }
}

// Connect from previous to next by default, close() will fix the necessary prev/next indices
// for the first and last vertices. Note that if we push the same coordinate twice in a row,
// we assume we have situations like a B-A-B corner where the "Above" corner actually has
// the isoband hi limit value. In such cases the horizontal and vertical locations cancel
// and only the corner remains. We assume that the vertices are processed in such an order
// so that close() will not have to worry about such details.
// An implementation detail is how consecutive horizontal/vertical and vertical/horizontal
// coordinates merge. Since we're upgrading to a corner, at least one of row/column must increase
// and neither can decrease (both row&column are equal at the bottom left corner). Hence a simple
// std::max solution is enough to merge the two vertices.

template <bool Logarithmic>
inline void JointBuilder<Logarithmic>::add(std::int32_t column, std::int32_t row, const point& p, float z)
{
  add(column + p.di, row + p.dj, p.type, p.x, p.y, z);
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::add(std::int32_t column, std::int32_t row, VertexType vtype, const GridPoint& p)
{
  add(column, row, vtype, p.x, p.y, p.z);
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::add(
    std::int32_t column, std::int32_t row, VertexType vtype, const GridPoint& p, bool ghost)
{
  add(column, row, vtype, p.x, p.y, ghost);
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::add(
    std::int32_t column, std::int32_t row, VertexType vtype, double x, double y, float z)
{
  // Note that NaN is always marked a ghost as needed for midpoint algorithm
  const bool ghost = z != m_range.lo();
  add(column, row, vtype, x, y, ghost);
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::add(
    std::int32_t column, std::int32_t row, VertexType vtype, double x, double y, bool ghost)
{
  Vertex vertex(column, row, vtype, x, y, ghost);

  const auto n = m_vertices.size();
  if (n == 0)
    m_vertices.push_back(vertex);        // NOLINT(bugprone-branch-clone)
  else if (m_vertices.back() == vertex)  // avoid consecutive duplicates
  {
  }
#ifdef HANDLE_REDUNDANCIES
  else if (match(m_vertices.back(), vertex))  // same coordinates but different type?
  {
    if (m_vertices.back().type != VertexType::Corner)  // prefer corners over edges
      m_vertices.back() = vertex;
  }
  else if (n >= 2 && m_vertices[n - 2] == vertex)  // return back to same vertex?
  {
    m_vertices.pop_back();  // cancel the protruding line possibly caused
    m_vertices.pop_back();  // by rounding errors
  }
#endif
  else
    m_vertices.push_back(vertex);
}

// Close the ring.
template <bool Logarithmic>
void JointBuilder<Logarithmic>::close()
{
#if 0
  if (print_it)
  {
    std::cout << "Vertices closed:\n";
    for (auto i = 0UL; i < m_vertices.size(); i++)
    {
      const auto& v = m_vertices[i];
      std::cout << fmt::format("\t{}:\t{},{}\t{},{}\t{}\t{}\n",
                               i,
                               v.x,
                               v.y,
                               v.column,
                               v.row,
                               v.ghost ? "G" : "-",
                               to_string(v.type));
    }
  }
#endif

  // Special case where the isoband covers only one edge needs removal:

  if (m_vertices[0] == m_vertices.back())
    m_vertices.pop_back();

  // Discard empty rings
  if (m_vertices.size() >= 3)
    m_joints.merge_cell(m_vertices);

  m_vertices.clear();
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::finish_cell()
{
  m_joints.finish_cell();
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_linear(const Cell& c)
{
  if (m_range.missing())
  {
    build_missing(c);
    return;
  }

  // Store corner pointers so get_lz() can lazily cache log1p(corner.z) on first use
  if constexpr (Logarithmic)
  {
    m_gp[0] = &c.p1;
    m_gp[1] = &c.p2;
    m_gp[2] = &c.p3;
    m_gp[3] = &c.p4;
  }

  auto c1 = place(c.p1.z, m_range);
  auto c2 = place(c.p2.z, m_range);
  auto c3 = place(c.p3.z, m_range);
  auto c4 = place(c.p4.z, m_range);

  // With three equal corners, the bilinear surface is strictly on the
  // fourth corner's side of that value everywhere inside the cell. The
  // limiting contour follows two edges, not the diagonal between them.
  // Classify the edges from the interior so adjacent bands retain the same
  // curved boundary at their other limit. Keep linear and missing cells as-is.
  if (m_subdivide >= 2 && !m_isoline && c1 != Place::Invalid && c2 != Place::Invalid &&
      c3 != Place::Invalid && c4 != Place::Invalid)
  {
    auto three_at = [&](float z) {
      return (c.p1.z == z) + (c.p2.z == z) + (c.p3.z == z) + (c.p4.z == z) == 3;
    };
    if (three_at(m_range.lo()) &&
        (c1 == Place::Below || c2 == Place::Below || c3 == Place::Below || c4 == Place::Below))
    {
      finish_cell();
      return;
    }
    if (three_at(m_range.hi()) &&
        (c1 != Place::Above || c2 != Place::Above || c3 != Place::Above || c4 != Place::Above))
    {
      if (c1 == Place::Above) c1 = Place::Inside;
      if (c2 == Place::Above) c2 = Place::Inside;
      if (c3 == Place::Above) c3 = Place::Inside;
      if (c4 == Place::Above) c4 = Place::Inside;
    }
  }

  // Note that clockwise orientation must be produced at all times to
  // make sure shell / hole winding rules will be obeyed in the final
  // result and can be utilized when extracting the correct rings from
  // available alternative paths passing through grid cell
  // corners. Always turning right extracts the a single shell and all
  // the holes touching it. Then turning left will extract the holes
  // and the exterior shell as rings.

  // !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  // Always produce the vertices at the left vertical edge first for fastest
  // possible detection of edge cancellation in JointMerger::merge_cell.
  // Note that this includes A-A edges on the left in case either value is
  // equal to range.hi()
  // !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#if 0
  print_it = true;
  if (print_it)
  {
    std::cout << fmt::format(
        "\n{},{}\t{} {}\t\t{},{}\t{},{}\t{} {}\n\t{} {}\t\t{},{}\t{},{}\t{} {}\t\trange={}...{}\n",
        c.i,
        c.j,
        c.p2.z,
        c.p3.z,
        c.p2.x,
        c.p2.y,
        c.p3.x,
        c.p3.y,
        to_string(c2),
        to_string(c3),
        c.p1.z,
        c.p4.z,
        c.p1.x,
        c.p1.y,
        c.p4.x,
        c.p4.y,
        to_string(c1),
        to_string(c4),
        m_range.lo(),
        m_range.hi());
  }
#endif

  switch (place_hash(c1, c2, c3, c4))
  {
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Above, Place::Above):
      break;

    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);          // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // |****|
      close();                                          // I----I
      break;
    }

    // Corner triangles
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, p1, m_range.lo());              // B----B
      densify(c, Edge::Bottom, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p2, m_range.lo());          // |    |
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |   /|
      close();                                      // |  /*|
      break;                                        // B----I
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i, c.j + 1, p2, m_range.lo());              // B----I
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |  \*|
      add(c.i + 1, c.j, p1, m_range.lo());              // |   \|
      densify(c, Edge::Right, Edge::Top, m_range.lo()); // (curve closes back to p2 via wraparound)
      close();                                          // |    |
      break;                                            // B----B
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());              // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |*/  |
      add(c.i, c.j + 1, p2, m_range.lo());          // |/   |
      densify(c, Edge::Top, Edge::Left, m_range.lo()); // (curve closes back to p1 via wraparound)
      close();                                      // |    |
      break;                                        // B----B
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);  // B----B
      add(c.i, c.j, p1, m_range.lo());          // |    |
      densify(c, Edge::Left, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p2, m_range.lo());          // |\   |
      close();                                  // |*\  |
      break;                                    // I----B
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);  // A----A
      add(c.i, c.j, p1, m_range.hi());          // |    |
      densify(c, Edge::Left, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p2, m_range.hi());          // |\   |
      close();                                  // |*\  |
      break;                                    // I----A
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());              // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |*/  |
      add(c.i, c.j + 1, p2, m_range.hi());          // |/   |
      densify(c, Edge::Top, Edge::Left, m_range.hi()); // (curve closes back to p1 via wraparound)
      close();                                      // |    |
      break;                                        // A----A
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j + 1, p1, m_range.hi());              // A----I
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |  \*|
      add(c.i + 1, c.j, p2, m_range.hi());              // |   \|
      densify(c, Edge::Right, Edge::Top, m_range.hi()); // (curve closes back to p1 via wraparound)
      close();                                          // |    |
      break;                                            // A----A
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());              // A----A
      densify(c, Edge::Bottom, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());          // |    |
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |   /|
      close();                                      // |  /*|
      break;                                        // A----I
    }

    // Side rectangles
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());                  // B----I
      densify(c, Edge::Bottom, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());              // |  |*|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |  |*|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // |  |*|
      close();                                          // B----I
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, p1, m_range.lo());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |----|
      add(c.i + 1, c.j, p2, m_range.lo());              // |    |
      densify(c, Edge::Right, Edge::Left, m_range.lo()); // (curve closes back to p1 via wraparound)
      close();                                          // B----B

      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);      // B----B
      add(c.i, c.j, p1, m_range.lo());              // |    |
      densify(c, Edge::Left, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p2, m_range.lo());          // |----|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |****|
      close();                                      // I----I
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Below):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |*|  |
      add(c.i, c.j + 1, p1, m_range.lo());          // |*|  |
      densify(c, Edge::Top, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p2, m_range.lo());              // |*|  |
      close();                                      // I----B
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Above, Place::Above):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |*|  |
      add(c.i, c.j + 1, p1, m_range.hi());          // |*|  |
      densify(c, Edge::Top, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p2, m_range.hi());              // |*|  |
      close();                                      // I----A
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);      // A----A
      add(c.i, c.j, p1, m_range.hi());              // |    |
      densify(c, Edge::Left, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());          // |----|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |****|
      close();                                      // I----I
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |----|
      add(c.i + 1, c.j, p2, m_range.hi());              // |    |
      densify(c, Edge::Right, Edge::Left, m_range.hi()); // (curve closes back to p1 via wraparound)
      close();                                          // A----A
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());                  // A----I
      densify(c, Edge::Bottom, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());              // |  |*|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |  |*|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // |  |*|
      close();                                          // A----I
      break;
    }

      // Side stripes
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Above):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());      // B----B
      add(c.i, c.j, p2, m_range.lo());      // |    |
      densify(c, Edge::Bottom, Edge::Right, m_range.lo()); // lo-level curve p2->p3
      add(c.i + 1, c.j, p3, m_range.lo());  // |   /|
      add(c.i + 1, c.j, p4, m_range.hi());  // |  //|
      densify(c, Edge::Right, Edge::Bottom, m_range.hi()); // hi-level curve p4->p1 via wraparound
      close();                              // B----A
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Above, Place::Below):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i + 1, c.j, p1, m_range.lo());  // B----A
      densify(c, Edge::Right, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());  // |  \\|
      add(c.i, c.j + 1, p3, m_range.hi());  // |   \|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p4, m_range.hi());  // |    |
      close();                              // B----B
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());      // A----B
      add(c.i, c.j, p2, m_range.hi());      // |//  |
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p3, m_range.hi());  // |/   |
      add(c.i, c.j + 1, p4, m_range.lo());  // |    |
      densify(c, Edge::Top, Edge::Left, m_range.lo()); // wraps back to p1
      close();                              // B----B
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());  // A----A
      add(c.i, c.j, p2, m_range.hi());  // |    |
      densify(c, Edge::Left, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p3, m_range.hi());  // |\   |
      add(c.i, c.j, p4, m_range.lo());  // |\\  |
      densify(c, Edge::Bottom, Edge::Left, m_range.lo()); // wraps back to p1
      close();                          // B----A
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());  // B----B
      add(c.i, c.j, p2, m_range.lo());  // |    |
      densify(c, Edge::Left, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p3, m_range.lo());  // |\   |
      add(c.i, c.j, p4, m_range.hi());  // |\\  |
      densify(c, Edge::Bottom, Edge::Left, m_range.hi()); // wraps back to p1
      close();                          // A----B
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_top(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());      // B----A
      add(c.i, c.j, p2, m_range.lo());      // |//  |
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p3, m_range.lo());  // |/   |
      add(c.i, c.j + 1, p4, m_range.hi());  // |    |
      densify(c, Edge::Top, Edge::Left, m_range.hi()); // wraps back to p1
      close();                              // A----A
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Below, Place::Above):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i + 1, c.j, p1, m_range.hi());  // A----B
      densify(c, Edge::Right, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());  // |  \\|
      add(c.i, c.j + 1, p3, m_range.lo());  // |   \|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p4, m_range.lo());  // |    |
      close();                              // A----A
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Above, Place::Below):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.hi());      // A----A
      densify(c, Edge::Bottom, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());  // |    |
      add(c.i + 1, c.j, p3, m_range.lo());  // |   /|
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());      // |  //|
      close();                              // A----B  A may be H!
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Above, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, p1, m_range.lo());      // A----A
      add(c.i, c.j, p2, m_range.hi());      // |    |
      add(c.i + 1, c.j, p3, m_range.hi());  // |====|
      add(c.i + 1, c.j, p4, m_range.lo());  // |    |
      close();                              // B----B
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Below, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());      // B----B
      add(c.i, c.j, p2, m_range.lo());      // |    |
      add(c.i + 1, c.j, p3, m_range.lo());  // |====|
      add(c.i + 1, c.j, p4, m_range.hi());  // |    |
      close();                              // A----A
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Below, Place::Below):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.hi());      // A----B
      add(c.i, c.j + 1, p2, m_range.hi());  // | || |
      add(c.i, c.j + 1, p3, m_range.lo());  // | || |
      add(c.i, c.j, p4, m_range.lo());      // | || |
      close();                              // A----B
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Above, Place::Above):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_top(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());      // B----A
      add(c.i, c.j, p2, m_range.lo());      // | || |
      add(c.i, c.j + 1, p3, m_range.lo());  // | || |
      add(c.i, c.j + 1, p4, m_range.hi());  // | || |
      close();                              // B----A
      break;
    }

    // Pentagons
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // B----I
      add(c.i + 1, c.j, p1, m_range.hi());              // | |**|
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p2, m_range.hi());                  // | |**|
      add(c.i, c.j, p3, m_range.lo());                  // | |*/|
      densify(c, Edge::Bottom, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p4, m_range.lo());              // B----A
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Above, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, p1, m_range.lo());              // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|
      add(c.i, c.j + 1, p2, m_range.hi());          // |****|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p3, m_range.hi());          // |----|
      add(c.i + 1, c.j, p4, m_range.lo());          // B----B
      densify(c, Edge::Right, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());              // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |**| |
      add(c.i, c.j + 1, p2, m_range.hi());          // |**| |
      densify(c, Edge::Top, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p3, m_range.hi());              // |\*| |
      add(c.i, c.j, p4, m_range.lo());              // B----A
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, p1, m_range.lo());                  // A----I
      add(c.i, c.j, p2, m_range.hi());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p3, m_range.hi());              // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |----|
      add(c.i + 1, c.j, p4, m_range.lo());              // B----B
      densify(c, Edge::Right, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // B----A
      add(c.i, c.j, p1, m_range.lo());              // | |\ |
      densify(c, Edge::Bottom, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());          // | |*\|
      add(c.i, c.j + 1, p3, m_range.hi());          // | |**|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p4, m_range.hi());          // B----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\***|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // | \**|
      add(c.i, c.j, p2, m_range.lo());                  // B----I
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());              // A----A
      add(c.i, c.j, p2, m_range.hi());              // |    |
      densify(c, Edge::Left, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p3, m_range.hi());          // |----|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |\***|
      add(c.i, c.j, p4, m_range.lo());              // B----I
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);  // B----B
      add(c.i, c.j, p1, m_range.lo());          // |    |
      densify(c, Edge::Left, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p2, m_range.lo());      // |----|
      add(c.i + 1, c.j, p3, m_range.hi());      // |***/|
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p4, m_range.hi());          // I----A
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);          // B----I
      add(c.i, c.j, p1, m_range.lo());                  // | /**|
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());              // |/***|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // I----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Above, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);  // B----A
      add(c.i, c.j, p1, m_range.lo());          // |/*| |
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());      // |**| |
      add(c.i, c.j + 1, p3, m_range.hi());      // |**| |
      densify(c, Edge::Top, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p4, m_range.hi());          // I----A
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |**\ |
      add(c.i, c.j + 1, p1, m_range.lo());          // |***\|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p2, m_range.lo());          // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // I----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_lo);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);          // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |***/|
      add(c.i + 1, c.j, p1, m_range.lo());              // |**/ |
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p2, m_range.lo());                  // I----B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_right(c, VertexType::Vertical_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);          // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |***/|
      add(c.i + 1, c.j, p1, m_range.hi());              // |**/ |
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p2, m_range.hi());                  // I----A
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |**\ |
      add(c.i, c.j + 1, p1, m_range.hi());          // |***\|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());          // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // I----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);  // A----B
      add(c.i, c.j, p1, m_range.hi());          // |/*| |
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());      // |**| |
      add(c.i, c.j + 1, p3, m_range.lo());      // |**| |
      densify(c, Edge::Top, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());          // I----B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);          // A----I
      add(c.i, c.j, p1, m_range.hi());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());              // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // I----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Above, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);  // A----A
      add(c.i, c.j, p1, m_range.hi());          // |----|
      densify(c, Edge::Left, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());      // |****|
      add(c.i + 1, c.j, p3, m_range.lo());      // |***/|
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());          // I----B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());              // B----B
      add(c.i, c.j, p2, m_range.lo());              // |    |
      densify(c, Edge::Left, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p3, m_range.lo());          // |----|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // |\***|
      add(c.i, c.j, p4, m_range.hi());              // A----I
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());                  // B----I
      add(c.i, c.j, p2, m_range.lo());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p3, m_range.lo());              // |----|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |    |
      add(c.i + 1, c.j, p4, m_range.hi());              // A----A
      densify(c, Edge::Right, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Below, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());              // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |**| |
      add(c.i, c.j + 1, p2, m_range.lo());          // |**| |
      densify(c, Edge::Top, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p3, m_range.lo());              // |\*| |
      add(c.i, c.j, p4, m_range.hi());              // A----B
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Below, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, p1, m_range.hi());              // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|
      add(c.i, c.j + 1, p2, m_range.lo());          // |****|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p3, m_range.lo());          // |----|
      add(c.i + 1, c.j, p4, m_range.hi());          // A----A
      densify(c, Edge::Right, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |****|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // |\***|
      add(c.i, c.j, p2, m_range.hi());                  // A----I
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // A----B
      add(c.i, c.j, p1, m_range.hi());              // | |*\|
      densify(c, Edge::Bottom, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());          // | |**|
      add(c.i, c.j + 1, p3, m_range.lo());          // | |**|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p4, m_range.lo());          // A----I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.hi());                  // A----I
      densify(c, Edge::Bottom, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());              // | |**|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // | |**|
      add(c.i + 1, c.j, p3, m_range.lo());              // | |*/|
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());                  // A----B
      close();
      break;
    }

    // Hexagons
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Above):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|
      add(c.i, c.j + 1, p1, m_range.lo());          // |****|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p2, m_range.lo());          // |***/|
      add(c.i + 1, c.j, p3, m_range.hi());          // I----A
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p4, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Above, Place::Below):
    {
      const auto p1 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);      // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|
      add(c.i, c.j + 1, p1, m_range.hi());          // |****|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p2, m_range.hi());          // |***/|
      add(c.i + 1, c.j, p3, m_range.lo());          // I----B
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_left(c, VertexType::Vertical_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());                  // A----I
      add(c.i, c.j, p2, m_range.hi());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p3, m_range.hi());              // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\***|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // B----I
      add(c.i, c.j, p4, m_range.lo());
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Inside, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_left(c, VertexType::Vertical_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());                  // B----I
      add(c.i, c.j, p2, m_range.lo());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p3, m_range.lo());              // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\***|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);      // A----I
      add(c.i, c.j, p4, m_range.hi());
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_right(c, VertexType::Vertical_hi);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\***|
      add(c.i + 1, c.j, p2, m_range.hi());              // | \*/|
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p3, m_range.hi());                  // B----A
      add(c.i, c.j, p4, m_range.lo());
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_right(c, VertexType::Vertical_lo);
      const auto p3 = intersect_bottom(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());                  // I----I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |****|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\***|
      add(c.i + 1, c.j, p2, m_range.lo());              // | \*/|
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p3, m_range.lo());                  // A----B
      add(c.i, c.j, p4, m_range.hi());
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p4 = intersect_right(c, VertexType::Vertical_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);  // B----A
      add(c.i, c.j, p1, m_range.lo());          // | /*\|
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());      // |/**\|
      add(c.i, c.j + 1, p3, m_range.hi());      // |****|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p4, m_range.hi());      // I----I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p4 = intersect_right(c, VertexType::Vertical_lo);
      add(c.i, c.j, VertexType::Corner, c.p1);  // A----B
      add(c.i, c.j, p1, m_range.hi());          // | /*\|
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());      // |/**\|
      add(c.i, c.j + 1, p3, m_range.lo());      // |****|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p4, m_range.lo());      // I----I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }

    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Above, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.lo());              // I----A
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |**\ |
      add(c.i, c.j + 1, p2, m_range.hi());          // |\**\|
      densify(c, Edge::Top, Edge::Right, m_range.hi());
      add(c.i + 1, c.j, p3, m_range.hi());          // | \**|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // B----I
      add(c.i, c.j, p4, m_range.lo());
      densify(c, Edge::Bottom, Edge::Left, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Below, Place::Inside):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, p1, m_range.hi());              // I----B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|
      add(c.i, c.j + 1, p2, m_range.lo());          // |****|
      densify(c, Edge::Top, Edge::Right, m_range.lo());
      add(c.i + 1, c.j, p3, m_range.lo());          // |\***|
      add(c.i + 1, c.j, VertexType::Corner, c.p4);  // A----I
      add(c.i, c.j, p4, m_range.hi());
      densify(c, Edge::Bottom, Edge::Left, m_range.hi());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Inside, Place::Below):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_hi);
      const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
      const auto p3 = intersect_right(c, VertexType::Vertical_lo);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
      add(c.i, c.j, p1, m_range.hi());                  // A----I
      densify(c, Edge::Left, Edge::Top, m_range.hi());
      add(c.i, c.j + 1, p2, m_range.hi());              // |/***|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |****|
      add(c.i + 1, c.j, p3, m_range.lo());              // |***/|
      densify(c, Edge::Right, Edge::Bottom, m_range.lo());
      add(c.i, c.j, p4, m_range.lo());                  // I----B
      add(c.i, c.j, VertexType::Corner, c.p1);
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Above):
    {
      const auto p1 = intersect_left(c, VertexType::Vertical_lo);
      const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
      const auto p3 = intersect_right(c, VertexType::Vertical_hi);
      const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
      add(c.i, c.j, VertexType::Corner, c.p1);          // B----I
      add(c.i, c.j, p1, m_range.lo());                  // |/***|
      densify(c, Edge::Left, Edge::Top, m_range.lo());
      add(c.i, c.j + 1, p2, m_range.lo());              // |***/|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |**/ |
      add(c.i + 1, c.j, p3, m_range.hi());              // I----A
      densify(c, Edge::Right, Edge::Bottom, m_range.hi());
      add(c.i, c.j, p4, m_range.hi());
      close();
      break;
    }

    // Saddle point cases need to be resolved by the value at the center of the
    // grid cell.
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Above, Place::Inside):
      build_saddle_AIAI(c);
      break;
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Inside):
      build_saddle_BIBI(c);
      break;

    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Inside, Place::Above):
      build_saddle_IAIA(c);
      break;
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Below):
      build_saddle_IBIB(c);
      break;

    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Above):
      build_saddle_BIBA(c);
      break;
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Above, Place::Below):
      build_saddle_AIAB(c);
      break;
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Below, Place::Inside):
      build_saddle_BABI(c);
      break;
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Above, Place::Inside):
      build_saddle_ABAI(c);
      break;
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Above, Place::Below):
      build_saddle_IBAB(c);
      break;
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Below, Place::Above):
      build_saddle_IABA(c);
      break;
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Inside, Place::Below):
      build_saddle_ABIB(c);
      break;
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Inside, Place::Above):
      build_saddle_BAIA(c);
      break;

    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Below, Place::Above):
      build_saddle_BABA(c);
      break;

    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Above, Place::Below):
      build_saddle_ABAB(c);
      break;

    // Cases with exactly one corner missing
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Invalid, Place::Below):
      break;

    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Above, Place::Inside, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Below, Place::Inside, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Invalid, Place::Inside, Place::Inside, Place::Inside):
    {
      // clang-format off
      build_edge(VertexType::Horizontal_lo, 1, 0,
                 c2, c.p2.z, c.i, c.j + 1, c.p2,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3);
      build_edge(VertexType::Vertical_lo, 0, -1,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3,
                 c4, c.p4.z, c.i + 1, c.j, c.p4);
      build_edge(VertexType::Diagonal_lo, -1, 0,
                 c4, c.p4.z, c.i + 1, c.j, c.p4,
                 c2, c.p2.z, c.i, c.j + 1, c.p2);
      // clang-format on
      close();
      break;
    }

    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Invalid, Place::Inside, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Below, Place::Invalid, Place::Inside, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Above, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Above, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Above, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Below, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Below, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Below, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Inside, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Inside, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Invalid, Place::Inside, Place::Inside):
    {
      // clang-format off
      build_edge(VertexType::Diagonal_lo, 1, 1,
                 c1, c.p1.z, c.i, c.j, c.p1,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3);
      build_edge(VertexType::Vertical_lo, 0, -1,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3,
                 c4, c.p4.z, c.i + 1, c.j, c.p4);
      build_edge(VertexType::Horizontal_lo, -1, 0,
                 c4, c.p4.z, c.i + 1, c.j, c.p4,
                 c1, c.p1.z, c.i, c.j, c.p1);
      // clang-format on
      close();
      break;
    }

    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Invalid, Place::Inside):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Invalid, Place::Above):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Invalid, Place::Below):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Invalid, Place::Inside):
    {
      // clang-format off
      build_edge(VertexType::Vertical_lo, 0, 1,
                 c1, c.p1.z, c.i, c.j, c.p1,
                 c2, c.p2.z, c.i, c.j + 1, c.p2);
      build_edge(VertexType::Diagonal_lo, 1, -1,
                 c2, c.p2.z, c.i, c.j + 1, c.p2,
                 c4, c.p4.z, c.i + 1, c.j, c.p4);
      build_edge(VertexType::Horizontal_lo, -1, 0,
                 c4, c.p4.z, c.i + 1, c.j, c.p4,
                 c1, c.p1.z, c.i, c.j, c.p1);
      // clang-format on
      close();
      break;
    }

    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Above, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Below, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Above, Place::Inside, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Above, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Above, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Above, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Invalid):
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Invalid):
    {
      // clang-format off
      build_edge(VertexType::Vertical_lo, 0, 1,
                 c1, c.p1.z, c.i, c.j, c.p1,
                 c2, c.p2.z, c.i, c.j + 1, c.p2);
      build_edge(VertexType::Horizontal_lo, 1, 0,
                 c2, c.p2.z, c.i, c.j + 1, c.p2,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3);
      build_edge(VertexType::Diagonal_lo, -1, -1,
                 c3, c.p3.z, c.i + 1, c.j + 1, c.p3,
                 c1, c.p1.z, c.i, c.j, c.p1);
      // clang-format on
      close();
      break;
    }

      // At least two corner values are NaN
    default:
      break;
  }
  finish_cell();
}

// Saddle point case Above Inside Above Inside
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_AIAI(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p3 = intersect_right(c, VertexType::Vertical_hi);
  const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
  const bool melt = (c.p1.z == m_range.hi() && c.p3.z == m_range.hi());

  add(c.i, c.j, p1, m_range.hi());              // I----A   I----A
  add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|   |*/  |
  add(c.i, c.j + 1, p2, m_range.hi());          // |**I*|   |/ X/|
  if (cc != Place::Inside && !melt)             // |\***|   |  /*|
  {                                             // A----I   A----I
    densify(c, Edge::Top, Edge::Left, m_range.hi());
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.hi());
  }
  add(c.i + 1, c.j, p3, m_range.hi());
  add(c.i + 1, c.j, VertexType::Corner, c.p4);
  add(c.i, c.j, p4, m_range.hi());
  if (cc != Place::Inside && !melt)
    densify(c, Edge::Bottom, Edge::Right, m_range.hi());
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.hi());
  close();
}

// Saddle point case Below Inside Below Inside
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_BIBI(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p3 = intersect_right(c, VertexType::Vertical_lo);
  const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
  add(c.i, c.j, p1, m_range.lo());              // I----B   I----B
  add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|   |*/  |
  add(c.i, c.j + 1, p2, m_range.lo());          // |**I*|   |/ B/|
  if (cc != Place::Inside)                      // |\***|   |  /*|
  {                                             // B----I   B----I
    densify(c, Edge::Top, Edge::Left, m_range.lo()); // ring1 curve p2->p1 via wrap
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.lo()); // connected hexagon: p2->p3 curve
  }
  add(c.i + 1, c.j, p3, m_range.lo());
  add(c.i + 1, c.j, VertexType::Corner, c.p4);
  add(c.i, c.j, p4, m_range.lo());
  if (cc != Place::Inside)
    densify(c, Edge::Bottom, Edge::Right, m_range.lo()); // ring2 curve p4->p3 via wrap
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.lo()); // hexagon curve p4->p1 via wrap
  close();
}

// Saddle point case Inside Above Inside Above
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_IAIA(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p3 = intersect_right(c, VertexType::Vertical_hi);
  const auto p4 = intersect_bottom(c, VertexType::Horizontal_hi);
  const bool melt = (c.p2.z == m_range.hi() && c.p4.z == m_range.hi());
  if (cc == Place::Inside || melt)
  {
    add(c.i, c.j, VertexType::Corner, c.p1);          // A----I
    add(c.i, c.j, p1, m_range.hi());                  // |/***|
    densify(c, Edge::Left, Edge::Top, m_range.hi());
    add(c.i, c.j + 1, p2, m_range.hi());              // |**I*|
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |***/|
    add(c.i + 1, c.j, p3, m_range.hi());              // I----A
    densify(c, Edge::Right, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p4, m_range.hi());
    close();
  }
  else
  {
    add(c.i, c.j, VertexType::Corner, c.p1);  // A----I
    add(c.i, c.j, p1, m_range.hi());          // |  \*|
    densify(c, Edge::Left, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p4, m_range.hi());          // |\ A\|
    close();                                  // |*\  |
    add(c.i, c.j + 1, p2, m_range.hi());      // I----A
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);
    add(c.i + 1, c.j, p3, m_range.hi());
    densify(c, Edge::Right, Edge::Top, m_range.hi()); // wraps back to p2
    close();
  }
}

// Saddle point case Inside Below Inside Below
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_IBIB(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p3 = intersect_right(c, VertexType::Vertical_lo);
  const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
  if (cc == Place::Inside)
  {
    add(c.i, c.j, VertexType::Corner, c.p1);          // B----I
    add(c.i, c.j, p1, m_range.lo());                  // | /**|
    densify(c, Edge::Left, Edge::Top, m_range.lo());
    add(c.i, c.j + 1, p2, m_range.lo());              // |/*I/|
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |**/ |
    add(c.i + 1, c.j, p3, m_range.lo());              // I----B
    densify(c, Edge::Right, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p4, m_range.lo());
    close();
  }
  else
  {
    add(c.i, c.j, VertexType::Corner, c.p1);          // B----I
    add(c.i, c.j, p1, m_range.lo());                  // |  \*|
    densify(c, Edge::Left, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p4, m_range.lo());                  // |\ B\|
    close();                                          // |*\  |
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // I----B
    add(c.i + 1, c.j, p3, m_range.lo());
    densify(c, Edge::Right, Edge::Top, m_range.lo());
    add(c.i, c.j + 1, p2, m_range.lo());
    close();
  }
}

// Saddle point cases with three levels have only one ambiguous level: the lower limit when
// two opposite corners are below the band, and the upper limit when two are above it. The
// band is split only when the center is on the same side of that limit as the two corners.
// A center beyond the other limit does not split the band, the neighbouring band resolves
// the same level the same way.

// Saddle point case Below Inside Below Above
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_BIBA(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p3 = intersect_right(c, VertexType::Vertical_lo);
  const auto p4 = intersect_right(c, VertexType::Vertical_hi);
  const auto p5 = intersect_bottom(c, VertexType::Horizontal_hi);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_lo);
  add(c.i, c.j, p1, m_range.lo());              // I----B    I----B
  add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|    |*/  |
  add(c.i, c.j + 1, p2, m_range.lo());          // |\*I*|    |/ X/|  X = A or B
  if (cc == Place::Below)                      // | \*/|    |  //|
  {                                             // B----A    B----A
    densify(c, Edge::Top, Edge::Left, m_range.lo());
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.lo());
  }
  add(c.i + 1, c.j, p3, m_range.lo());
  add(c.i + 1, c.j, p4, m_range.hi());
  densify(c, Edge::Right, Edge::Bottom, m_range.hi());
  add(c.i, c.j, p5, m_range.hi());
  add(c.i, c.j, p6, m_range.lo());
  if (cc == Place::Below)
    densify(c, Edge::Bottom, Edge::Right, m_range.lo());
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.lo());
  close();
}

// Saddle point case Above Inside Above Below
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_AIAB(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p3 = intersect_right(c, VertexType::Vertical_hi);
  const auto p4 = intersect_right(c, VertexType::Vertical_lo);
  const auto p5 = intersect_bottom(c, VertexType::Horizontal_lo);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_hi);
  const bool melt = (c.p1.z == m_range.hi() && c.p3.z == m_range.hi());
  add(c.i, c.j, p1, m_range.hi());              // I----A   I----A
  add(c.i, c.j + 1, VertexType::Corner, c.p2);  // |***\|   |*/  |
  add(c.i, c.j + 1, p2, m_range.hi());          // |**I*|   |/ X/| X = A or B
  if (cc == Place::Above && !melt)             // |\**/|   |  //|
  {                                             // A----B   A----B
    densify(c, Edge::Top, Edge::Left, m_range.hi());
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.hi());
  }
  add(c.i + 1, c.j, p3, m_range.hi());
  add(c.i + 1, c.j, p4, m_range.lo());
  densify(c, Edge::Right, Edge::Bottom, m_range.lo());
  add(c.i, c.j, p5, m_range.lo());
  add(c.i, c.j, p6, m_range.hi());
  if (cc == Place::Above && !melt)
    densify(c, Edge::Bottom, Edge::Right, m_range.hi());
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.hi());
  close();
}

// Saddle point case Below Above Below Inside
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_BABI(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_left(c, VertexType::Vertical_hi);
  const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p4 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p5 = intersect_right(c, VertexType::Vertical_lo);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_lo);
  add(c.i, c.j, p1, m_range.lo());      // A----B    A----B
  add(c.i, c.j, p2, m_range.hi());      // |/**\|    |//  |
  densify(c, Edge::Left, Edge::Top, m_range.hi());
  add(c.i, c.j + 1, p3, m_range.hi());  // |**I*|    |/ X/| X = A or B
  add(c.i, c.j + 1, p4, m_range.lo());  // |\***|    |  /*|
  if (cc == Place::Below)              // B----I    B----I
  {
    densify(c, Edge::Top, Edge::Left, m_range.lo());
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.lo());
  }
  add(c.i + 1, c.j, p5, m_range.lo());
  add(c.i + 1, c.j, VertexType::Corner, c.p4);
  add(c.i, c.j, p6, m_range.lo());
  if (cc == Place::Below)
    densify(c, Edge::Bottom, Edge::Right, m_range.lo());
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.lo());
  close();
}

// Saddle point case Above Below Above Inside
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_ABAI(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_left(c, VertexType::Vertical_lo);
  const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p4 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p5 = intersect_right(c, VertexType::Vertical_hi);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_hi);
  const bool melt = (c.p1.z == m_range.hi() && c.p3.z == m_range.hi());
  add(c.i, c.j, p1, m_range.hi());      // B----A    B----A
  add(c.i, c.j, p2, m_range.lo());      // |/**\|    |//  |
  densify(c, Edge::Left, Edge::Top, m_range.lo());
  add(c.i, c.j + 1, p3, m_range.lo());  // |**I*|    |/ X/| X = A or B
  add(c.i, c.j + 1, p4, m_range.hi());  // |\***|    |  /*|
  if (cc == Place::Above && !melt)     // A----I    A----I
  {
    densify(c, Edge::Top, Edge::Left, m_range.hi());
    close();
  }
  else
  {
    densify(c, Edge::Top, Edge::Right, m_range.hi());
  }
  add(c.i + 1, c.j, p5, m_range.hi());
  add(c.i + 1, c.j, VertexType::Corner, c.p4);
  add(c.i, c.j, p6, m_range.hi());
  if (cc == Place::Above && !melt)
    densify(c, Edge::Bottom, Edge::Right, m_range.hi());
  else
    densify(c, Edge::Bottom, Edge::Left, m_range.hi());
  close();
}

// Saddle point case Inside Below Above Below
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_IBAB(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p4 = intersect_right(c, VertexType::Vertical_hi);
  const auto p5 = intersect_right(c, VertexType::Vertical_lo);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_lo);
  if (cc != Place::Below)
  {
    add(c.i, c.j, VertexType::Corner, c.p1);  // B----A
    add(c.i, c.j, p1, m_range.lo());          // |/*\ |
    densify(c, Edge::Left, Edge::Top, m_range.lo());
    add(c.i, c.j + 1, p2, m_range.lo());      // |**I\|
    add(c.i, c.j + 1, p3, m_range.hi());      // |***/|
    densify(c, Edge::Top, Edge::Right, m_range.hi());
    add(c.i + 1, c.j, p4, m_range.hi());      // I----B
    add(c.i + 1, c.j, p5, m_range.lo());
    densify(c, Edge::Right, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p6, m_range.lo());
    close();
  }
  else
  {
    add(c.i, c.j, VertexType::Corner, c.p1);  // B----A
    add(c.i, c.j, p1, m_range.lo());          // |  \\|
    densify(c, Edge::Left, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p6, m_range.lo());          // |\ X\| X = A or B
    close();                                  // |*\  |
    add(c.i, c.j + 1, p2, m_range.lo());      // I----B
    add(c.i, c.j + 1, p3, m_range.hi());
    densify(c, Edge::Top, Edge::Right, m_range.hi());
    add(c.i + 1, c.j, p4, m_range.hi());
    add(c.i + 1, c.j, p5, m_range.lo());
    densify(c, Edge::Right, Edge::Top, m_range.lo());
    close();
  }
}

// Saddle point case Inside Above Below Above
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_IABA(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p4 = intersect_right(c, VertexType::Vertical_lo);
  const auto p5 = intersect_right(c, VertexType::Vertical_hi);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_hi);
  const bool melt = (c.p2.z == m_range.hi() && c.p4.z == m_range.hi());
  if (cc != Place::Above || melt)
  {
    add(c.i, c.j, VertexType::Corner, c.p1);  // A----B
    add(c.i, c.j, p1, m_range.hi());          // |/**\|
    densify(c, Edge::Left, Edge::Top, m_range.hi());
    add(c.i, c.j + 1, p2, m_range.hi());      // |**I*|
    add(c.i, c.j + 1, p3, m_range.lo());      // |***/|
    densify(c, Edge::Top, Edge::Right, m_range.lo());
    add(c.i + 1, c.j, p4, m_range.lo());      // I----A
    add(c.i + 1, c.j, p5, m_range.hi());
    densify(c, Edge::Right, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p6, m_range.hi());
    close();
  }
  else
  {
    add(c.i, c.j, VertexType::Corner, c.p1);  // A----B
    add(c.i, c.j, p1, m_range.hi());          // |  \\|
    densify(c, Edge::Left, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p6, m_range.hi());          // |\ X\| X = A or B
    close();                                  // |*\  |
    add(c.i, c.j + 1, p2, m_range.hi());      // I----A
    add(c.i, c.j + 1, p3, m_range.lo());
    densify(c, Edge::Top, Edge::Right, m_range.lo());
    add(c.i + 1, c.j, p4, m_range.lo());
    add(c.i + 1, c.j, p5, m_range.hi());
    densify(c, Edge::Right, Edge::Top, m_range.hi());
    close();
  }
}

// Saddle point case Above Below Inside Below
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_ABIB(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_left(c, VertexType::Vertical_lo);
  const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p4 = intersect_right(c, VertexType::Vertical_lo);
  const auto p5 = intersect_bottom(c, VertexType::Horizontal_lo);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_hi);
  if (cc != Place::Below)
  {
    add(c.i, c.j, p1, m_range.hi());                  // B----I
    add(c.i, c.j, p2, m_range.lo());                  // |/***|
    densify(c, Edge::Left, Edge::Top, m_range.lo());
    add(c.i, c.j + 1, p3, m_range.lo());              // |**I*|
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\**/|
    add(c.i + 1, c.j, p4, m_range.lo());              // A----B
    densify(c, Edge::Right, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p5, m_range.lo());
    add(c.i, c.j, p6, m_range.hi());
    densify(c, Edge::Bottom, Edge::Left, m_range.hi());
    close();
  }
  else
  {
    add(c.i, c.j, p1, m_range.hi());  // B----I
    add(c.i, c.j, p2, m_range.lo());  // |  \*|
    densify(c, Edge::Left, Edge::Bottom, m_range.lo());
    add(c.i, c.j, p5, m_range.lo());  // |\ X\| X = A or B
    add(c.i, c.j, p6, m_range.hi());  // |\\  |
    densify(c, Edge::Bottom, Edge::Left, m_range.hi());
    close();                          // A----B
    add(c.i, c.j + 1, p3, m_range.lo());
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);
    add(c.i + 1, c.j, p4, m_range.lo());
    densify(c, Edge::Right, Edge::Top, m_range.lo());
    close();
  }
}

// Saddle point case Below Above Inside Above
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_BAIA(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_left(c, VertexType::Vertical_hi);
  const auto p3 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p4 = intersect_right(c, VertexType::Vertical_hi);
  const auto p5 = intersect_bottom(c, VertexType::Horizontal_hi);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_lo);
  const bool melt = (c.p2.z == m_range.hi() && c.p4.z == m_range.hi());
  if (cc != Place::Above || melt)
  {
    add(c.i, c.j, p1, m_range.lo());                  // A----I
    add(c.i, c.j, p2, m_range.hi());                  // |/***|
    densify(c, Edge::Left, Edge::Top, m_range.hi());
    add(c.i, c.j + 1, p3, m_range.hi());              // |**I*|
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // |\**/|
    add(c.i + 1, c.j, p4, m_range.hi());              // B----A
    densify(c, Edge::Right, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p5, m_range.hi());
    add(c.i, c.j, p6, m_range.lo());
    densify(c, Edge::Bottom, Edge::Left, m_range.lo());
    close();
  }
  else
  {
    add(c.i, c.j, p1, m_range.lo());  // A----I
    add(c.i, c.j, p2, m_range.hi());  // |  \*|
    densify(c, Edge::Left, Edge::Bottom, m_range.hi());
    add(c.i, c.j, p5, m_range.hi());  // |\ X\| X = A or B
    add(c.i, c.j, p6, m_range.lo());  // |\\  |
    densify(c, Edge::Bottom, Edge::Left, m_range.lo());
    close();                          // B----A
    add(c.i, c.j + 1, p3, m_range.hi());
    add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);
    add(c.i + 1, c.j, p4, m_range.hi());
    densify(c, Edge::Right, Edge::Top, m_range.hi());
    close();
  }
}

// Saddle point case Below Above Below Above
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_BABA(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_lo);
  const auto p2 = intersect_left(c, VertexType::Vertical_hi);
  const auto p3 = intersect_bottom(c, VertexType::Horizontal_hi);
  const auto p4 = intersect_bottom(c, VertexType::Horizontal_lo);
  const auto p5 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p6 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p7 = intersect_right(c, VertexType::Vertical_lo);
  const auto p8 = intersect_right(c, VertexType::Vertical_hi);
  const bool melt = (c.p2.z == m_range.hi() && c.p4.z == m_range.hi());
  if (cc == Place::Inside || melt)
  {
    add(c.i, c.j, p1, m_range.lo());      // A----B
    add(c.i, c.j, p2, m_range.hi());      // |***\|
    add(c.i, c.j + 1, p5, m_range.hi());  // |\*I\| or A=H
    add(c.i, c.j + 1, p6, m_range.lo());  // | \**|
    add(c.i + 1, c.j, p7, m_range.hi());  // B----A
    add(c.i + 1, c.j, p8, m_range.lo());
    add(c.i, c.j, p3, m_range.lo());
    add(c.i, c.j, p4, m_range.hi());
    close();
  }
  else if (cc == Place::Below)
  {
    add(c.i, c.j, p1, m_range.lo());      // A----B
    add(c.i, c.j, p2, m_range.hi());      // |//  |
    add(c.i, c.j + 1, p5, m_range.hi());  // |/ B/|
    add(c.i, c.j + 1, p6, m_range.lo());  // |  //|
    close();                              // B----A
    add(c.i + 1, c.j, p7, m_range.lo());
    add(c.i + 1, c.j, p8, m_range.hi());
    add(c.i, c.j, p3, m_range.hi());
    add(c.i, c.j, p4, m_range.lo());
    close();
  }
  else
  {
    add(c.i, c.j, p1, m_range.lo());  // A----B
    add(c.i, c.j, p2, m_range.hi());  // |  \\|
    add(c.i, c.j, p3, m_range.hi());  // |\ A\|
    add(c.i, c.j, p4, m_range.lo());  // |\\  |
    close();                          // B----A
    add(c.i, c.j + 1, p5, m_range.hi());
    add(c.i, c.j + 1, p6, m_range.lo());
    add(c.i + 1, c.j, p7, m_range.lo());
    add(c.i + 1, c.j, p8, m_range.hi());
    close();
  }
}

// Saddle point case Above Below Above Below
template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_saddle_ABAB(const Cell& c)
{
  const auto cc = center_place(c);
  const auto p1 = intersect_left(c, VertexType::Vertical_hi);
  const auto p2 = intersect_left(c, VertexType::Vertical_lo);
  const auto p3 = intersect_top(c, VertexType::Horizontal_lo);
  const auto p4 = intersect_top(c, VertexType::Horizontal_hi);
  const auto p5 = intersect_bottom(c, VertexType::Horizontal_lo);
  const auto p6 = intersect_bottom(c, VertexType::Horizontal_hi);
  const auto p7 = intersect_right(c, VertexType::Vertical_hi);
  const auto p8 = intersect_right(c, VertexType::Vertical_lo);
  const bool melt = (c.p1.z == m_range.hi() && c.p3.z == m_range.hi());
  if (cc == Place::Inside)
  {
    add(c.i, c.j, p1, m_range.hi());      // B----A
    add(c.i, c.j, p2, m_range.lo());      // |***\|
    add(c.i, c.j + 1, p3, m_range.lo());  // |\*I\|
    add(c.i, c.j + 1, p4, m_range.hi());  // | \**|
    add(c.i + 1, c.j, p7, m_range.hi());  // A----B
    add(c.i + 1, c.j, p8, m_range.lo());
    add(c.i, c.j, p5, m_range.lo());
    add(c.i, c.j, p6, m_range.hi());
    close();
  }
  else if (cc == Place::Below)
  {
    add(c.i, c.j, p1, m_range.hi());  // B----A
    add(c.i, c.j, p2, m_range.lo());  // |  \\|
    add(c.i, c.j, p5, m_range.lo());  // |\ B\|
    add(c.i, c.j, p6, m_range.hi());  // |\\  |
    close();                          // A----B
    add(c.i, c.j + 1, p3, m_range.lo());
    add(c.i, c.j + 1, p4, m_range.hi());
    add(c.i + 1, c.j, p7, m_range.hi());
    add(c.i + 1, c.j, p8, m_range.lo());
    close();
  }
  else
  {
    add(c.i, c.j, p1, m_range.hi());      // B----A
    add(c.i, c.j, p2, m_range.lo());      // |//  |
    add(c.i, c.j + 1, p3, m_range.lo());  // |/ A/|
    add(c.i, c.j + 1, p4, m_range.hi());  // |  //|
    if (!melt)                            // A----B
      close();
    add(c.i + 1, c.j, p7, m_range.hi());
    add(c.i + 1, c.j, p8, m_range.lo());
    add(c.i, c.j, p5, m_range.lo());
    add(c.i, c.j, p6, m_range.hi());
    close();
  }
}


// Grid cells with one corner missing are contoured as triangles. Such cases
// have no ambiguities about saddle points, and can be processed one edge
// at a time. Since there are 4*27=108 such triangles, and grid cells with
// exactly one missing cell should be rare, we prefer this approach over
// the faster handling of fully valid rectangles above.
// Note that due to the merge algorithm, we must still process the left
// edge first. Hence reducing the size of the switch for triangles at the
// end of the above 'build_linear' method could be tricky.

template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_edge(VertexType type,
                              int di,
                              int dj,
                              Place c1,
                              float z1,
                              int i1,
                              int j1,
                              const GridPoint& g1,
                              Place c2,
                              float z2,
                              int i2,
                              int j2,
                              const GridPoint& g2)
{
  // never add the second inside corner, it will be inserted by the next edge
  switch (place_hash(c1, c2))
  {
    case TRAX_EDGE_HASH(Place::Below, Place::Below):
    {
      break;
    }
    case TRAX_EDGE_HASH(Place::Below, Place::Inside):
    {
      if (z2 != m_range.lo())
      {
        const auto p = intersect(g1, g2, di, dj, lo(type), m_range.lo());
        add(std::min(i1, i2), std::min(j1, j2), p, m_range.lo());
      }
      break;
    }
    case TRAX_EDGE_HASH(Place::Below, Place::Above):
    {
      const auto p1 = intersect(g1, g2, di, dj, lo(type), m_range.lo());
      const auto p2 = intersect(g1, g2, di, dj, hi(type), m_range.hi());
      add(std::min(i1, i2), std::min(j1, j2), p1, m_range.lo());
      if (p2.type != VertexType::Corner)  // in case z2==range.hi()
        add(std::min(i1, i2), std::min(j1, j2), p2, m_range.hi());
      break;
    }
    case TRAX_EDGE_HASH(Place::Inside, Place::Below):
    {
      // The corner is always part of the ring. If it is exactly at the lower limit the
      // intersection is the corner itself and must not be added twice.
      add(i1, j1, VertexType::Corner, g1);
      if (z1 != m_range.lo())
      {
        const auto p = intersect(g1, g2, di, dj, lo(type), m_range.lo());
        add(std::min(i1, i2), std::min(j1, j2), p, m_range.lo());
      }
      break;
    }
    case TRAX_EDGE_HASH(Place::Inside, Place::Inside):
    {
      add(i1, j1, VertexType::Corner, g1);
      break;
    }
    case TRAX_EDGE_HASH(Place::Inside, Place::Above):
    {
      const auto p = intersect(g1, g2, di, dj, hi(type), m_range.hi());
      add(i1, j1, VertexType::Corner, g1);
      if (p.type != VertexType::Corner)  // in case z2==range.hi()
        add(std::min(i1, i2), std::min(j1, j2), p, m_range.hi());
      break;
    }
    case TRAX_EDGE_HASH(Place::Above, Place::Below):
    {
      const auto p1 = intersect(g1, g2, di, dj, hi(type), m_range.hi());
      const auto p2 = intersect(g1, g2, di, dj, lo(type), m_range.lo());
      if (g1.z != m_range.hi())
        add(std::min(i1, i2), std::min(j1, j2), p1, m_range.hi());
      else
        add(i1, j1, p1, m_range.hi());
      add(std::min(i1, i2), std::min(j1, j2), p2, m_range.lo());
      break;
    }
    case TRAX_EDGE_HASH(Place::Above, Place::Inside):
    {
      const auto p = intersect(g1, g2, di, dj, hi(type), m_range.hi());
      if (g1.z != m_range.hi())
        add(std::min(i1, i2), std::min(j1, j2), p, m_range.hi());
      else
        add(i1, j1, p, m_range.hi());
      add(i2, j2, VertexType::Corner, g2);
      break;
    }
    case TRAX_EDGE_HASH(Place::Above, Place::Above):
    {
      if (g1.z == m_range.hi() && g2.z == m_range.hi())
        add(i1, j1, VertexType::Corner, g1);
      break;
    }
    // To avoid compiler warnings on non-enumerated switches
    default:
      break;
  }
}

// Isoband for missing values with linear interpolation must complement what is
// done in build_linear, namely handling triangles similarly. Hence we *cannot*
// use build_midpoint, since it will connect centers of edges instead of
// the corners like build_linear does.

template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_missing(const Cell& c)
{
  auto hash = nan_hash(c.p1.z, c.p2.z, c.p3.z, c.p4.z);

  switch (hash)
  {
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Below):
      break;
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1, !m_isoline);          // B--B
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3, !m_isoline);  // | /|
      add(c.i + 1, c.j, VertexType::Corner, c.p4, true);            // B--I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Below):
    {
      add(c.i, c.j + 1, VertexType::Corner, c.p2, !m_isoline);  // B--I
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3, true);    // | \|
      add(c.i + 1, c.j, VertexType::Corner, c.p4, !m_isoline);  // B--B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1, !m_isoline);          // I--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2, true);            // |/ |
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3, !m_isoline);  // B--B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1, true);            // B--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2, !m_isoline);  // |\ |
      add(c.i + 1, c.j, VertexType::Corner, c.p4, !m_isoline);  // I--B
      close();
      break;
    }
    default:
    {
      // at least two missing values, hence full cell is missing
      add(c.i, c.j, VertexType::Corner, c.p1, true);
      add(c.i, c.j + 1, VertexType::Corner, c.p2, true);
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3, true);
      add(c.i + 1, c.j, VertexType::Corner, c.p4, true);
      close();
      break;
    }
  }
  finish_cell();
}

template <bool Logarithmic>
void JointBuilder<Logarithmic>::build_midpoint(const Cell& c, double shell)
{
  // Abort if not contouring missing values and in the shell regions. Note that if there is no
  // shell, the value is NaN, and hence all comparisons will fail.
  if (!m_range.missing())
    if (c.p1.x == -shell || c.p1.y == -shell || c.p2.x == -shell || c.p2.y == +shell ||
        c.p3.x == +shell || c.p3.y == +shell || c.p4.x == +shell || c.p4.y == -shell)
      return;

  auto xa = (c.p4.x + c.p1.x) / 2;  // bottom center
  auto ya = (c.p4.y + c.p1.y) / 2;
  auto xb = (c.p1.x + c.p2.x) / 2;  // left center
  auto yb = (c.p1.y + c.p2.y) / 2;
  auto xc = (c.p2.x + c.p3.x) / 2;  // top center
  auto yc = (c.p2.y + c.p3.y) / 2;
  auto xd = (c.p3.x + c.p4.x) / 2;  // right center
  auto yd = (c.p3.y + c.p4.y) / 2;

  std::size_t hash = 0;
  if (m_range.missing())
    hash = nan_hash(c.p1.z, c.p2.z, c.p3.z, c.p4.z);
  else
  {
    const auto c1 = discrete_place(c.p1.z, m_range);
    const auto c2 = discrete_place(c.p2.z, m_range);
    const auto c3 = discrete_place(c.p3.z, m_range);
    const auto c4 = discrete_place(c.p4.z, m_range);
    hash = place_hash(c1, c2, c3, c4);
  }

  switch (hash)
  {
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Below):
    {
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Below, Place::Inside):
    {
      add(c.i + 1, c.j, VertexType::Corner, c.p4);                       // B--B
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());    // | /|
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());  // B--I
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Below):
    {
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);                     // B--I
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());    // | \|
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // B--B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Below, Place::Inside, Place::Inside):
    {
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);                 // B--I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);                     // | ||
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());  // B--I
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Below):
    {
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());        // I--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                         // |/ |
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // B--B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Below, Place::Inside):
    {
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());        // I--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                         // |//|
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // B--I
      close();
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Below):
    {
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());  // I--I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                   // |--|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);               // B--B
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Below, Place::Inside, Place::Inside, Place::Inside):
    {
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());  // I--I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                   // |\ |
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);               // B--I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                         // B--B
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());    // |\ |
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());  // I--B
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Below, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                           // B--B
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());      // |--|
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());  // I--I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                         // B--I
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());    // |\\|
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());  // I--B
      close();
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Below, Place::Inside, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                             // B--I
      add(c.i, c.j, VertexType::Vertical_lo, xb, yb, m_range.lo());        // |/ |
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // I--I
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                             // I--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                         // || |
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // I--B
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Below, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);                             // I--B
      add(c.i, c.j + 1, VertexType::Corner, c.p2);                         // | \|
      add(c.i, c.j + 1, VertexType::Horizontal_lo, xc, yc, m_range.lo());  // I--I
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Below):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);          // I--I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // | /|
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // I--B
      add(c.i + 1, c.j, VertexType::Vertical_lo, xd, yd, m_range.lo());
      add(c.i, c.j, VertexType::Horizontal_lo, xa, ya, m_range.lo());
      close();
      break;
    }
    case TRAX_RECT_HASH(Place::Inside, Place::Inside, Place::Inside, Place::Inside):
    {
      add(c.i, c.j, VertexType::Corner, c.p1);          // I--I
      add(c.i, c.j + 1, VertexType::Corner, c.p2);      // |  |
      add(c.i + 1, c.j + 1, VertexType::Corner, c.p3);  // I--I
      add(c.i + 1, c.j, VertexType::Corner, c.p4);
      close();
      break;
    }
    // To avoid compiler warnings on non-enumerated switches
    default:
      break;
  }
  finish_cell();
}

}  // namespace

// ----------------------------------------------------------------------

namespace CellBuilder
{
void isoband_linear(JointMerger& joints, const Cell& c, const Range& range, int subdivide)
{
  Vertices scratch;
  isoband_linear(joints, c, range, subdivide, scratch);
}

void isoband_linear(
    JointMerger& joints, const Cell& c, const Range& range, int subdivide, Vertices& scratch)
{
  JointBuilder<false> b(joints, range, scratch);
  b.set_subdivide(subdivide);
  joints.begin_cell(c.i);
  b.build_linear(c);
}

void isoline_linear(JointMerger& joints, const Cell& c, float limit, int subdivide)
{
  Vertices scratch;
  isoline_linear(joints, c, limit, subdivide, scratch);
}

void isoline_linear(JointMerger& joints, const Cell& c, float limit, int subdivide, Vertices& scratch)
{
  auto hilimit = (std::isnan(limit) ? limit : std::numeric_limits<float>::infinity());
  Range range(limit, hilimit);
  JointBuilder<false> b(joints, range, scratch);
  b.set_isoline_mode();
  b.set_subdivide(subdivide);
  joints.begin_cell(c.i);
  b.build_linear(c);
}

void isoband_logarithmic(JointMerger& joints, const Cell& c, const Range& range, int subdivide)
{
  Vertices scratch;
  JointBuilder<true> b(joints, range, scratch);
  b.set_subdivide(subdivide);
  joints.begin_cell(c.i);
  b.build_linear(c);
}

void isoline_logarithmic(JointMerger& joints, const Cell& c, float limit, int subdivide)
{
  auto hilimit = (std::isnan(limit) ? limit : std::numeric_limits<float>::infinity());
  Range range(limit, hilimit);
  Vertices scratch;
  JointBuilder<true> b(joints, range, scratch);
  b.set_isoline_mode();
  b.set_subdivide(subdivide);
  joints.begin_cell(c.i);
  b.build_linear(c);
}

void isoband_midpoint(JointMerger& joints, const Cell& c, const Range& range, double shell)
{
  Vertices scratch;
  JointBuilder<false> b(joints, range, scratch);
  joints.begin_cell(c.i);
  b.build_midpoint(c, shell);
}

}  // namespace CellBuilder

}  // namespace Trax
