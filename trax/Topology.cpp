#include "Topology.h"
#include "BBox.h"
#include "Joint.h"
#include "JointPool.h"
#include "PolylineBuilder.h"
#include "SmallVector.h"
#include "Vertex.h"
#include "VertexType.h"
// Packing instantiates Boost.Container's out-of-line length-error helper.
// Keep it local on ELF so it does not add a PLT entry and shift the hot
// contour loops in the shared library.
#if defined(__GNUC__) && defined(__ELF__)
#pragma GCC visibility push(hidden)
#include <boost/container/throw_exception.hpp>
#pragma GCC visibility pop
#endif
#include <boost/geometry.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <fmt/format.h>
#include <macgyver/Exception.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <list>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>

#if 0
#include <iostream>
#endif

namespace Trax
{
// Geometry types for r-tree searches
namespace bg = boost::geometry;
namespace bgi = boost::geometry::index;
using bg_point = bg::model::point<double, 2, bg::cs::cartesian>;
using bg_box = bg::model::box<bg_point>;
using bg_value = std::pair<bg_box, Polygons::iterator>;
constexpr std::size_t node_capacity = 16;
using bg_rtree = bgi::rtree<bg_value, bgi::rstar<node_capacity>>;

// We may sort polylines base on the head coordinate or the tail coordinate. Head sort
// is for appending to a growing polyline, tail for prepending. Appending is sufficient
// for isobands since the rings always close. Prepending may be needed to grow isolines
// to their maximum possible length.

struct JoinCoordinate
{
  double x;
  double y;

  bool operator<(const JoinCoordinate& other) const
  {
    if (x != other.x)
      return (x < other.x);
    return (y < other.y);
  }
};

using Duplicates = SmallVector<Joint*, 8UL>;

using SortedPolylines = std::multimap<JoinCoordinate, Polyline>;

using JoinCandidate = SortedPolylines::iterator;
using JoinCandidates = std::list<JoinCandidate>;

// Together with scratch reuse and moving completed rings, this index
// (5c69f08) cut band time by 9.6% serially and 12.3% with four threads
// on 54 SmartMet fields. These figures cover the combined change.
// A block covers 32 consecutive edges, including both endpoints.
// Build the index only if a large shell needs a second point test.
struct ShellEdgeIndex
{
  bool queried = false;
  std::vector<std::pair<double, double>> bounds;

  bool contains(const Polyline& ring, const Polyline& hole)
  {
    if (!queried)
    {
      queried = true;
      return ring.contains(hole);
    }
    const auto& pts = ring.m_points;
    constexpr std::size_t step = 32;
    if (bounds.empty())
    {
      bounds.reserve((pts.size() + step - 2) / step);
      for (std::size_t i = 1; i < pts.size(); i += step)
      {
        double lo = pts[i - 1].y, hi = lo;
        const auto end = std::min(i + step, pts.size());
        for (auto k = i; k < end; ++k)
        {
          lo = std::min(lo, pts[k].y);
          hi = std::max(hi, pts[k].y);
        }
        bounds.emplace_back(lo, hi);
      }
    }
    // The original ray test counts edges straddling y with a strict > comparison.
    // The minimum is inclusive and the maximum is exclusive, even at shared endpoints.
    const auto [x, y] = hole.inside_point();
    bool inside = false;
    for (std::size_t b = 0; b < bounds.size(); ++b)
    {
      if (y < bounds[b].first || y >= bounds[b].second)
        continue;
      const auto end = std::min(1 + (b + 1) * step, pts.size());
      for (auto i = 1 + b * step; i < end; ++i)
      {
        const auto& a = pts[i - 1];
        const auto& z = pts[i];
        if ((a.y > y) != (z.y > y) && x < (a.x - z.x) * (y - z.y) / (a.y - z.y) + z.x)
          inside = !inside;
      }
    }
    return inside;
  }
};
namespace
{
void add_exception_details(Fmi::Exception& ex,
                           bool verbose,
                           const Polylines& polylines,
                           const Polyline& polyline)
{
  if (verbose)
  {
    auto i = 0UL;
    for (const auto& line : polylines)
      ex.addParameter(fmt::format("Line {}", ++i).c_str(), line.wkt());
    ex.addParameter("Current line", polyline.wkt());
  }
}

double turn_angle(double angle1, double angle2)
{
  // max turn left > -180 and max turn right < 180
  auto turn = fmod(angle1 - angle2, 360.0);
  if (turn < -180)
    turn += 360;
  else if (turn > 180)
    turn -= 360;
  return turn;
}

inline bool has_duplicates(Joint* j)
{
  return (j->alt() != nullptr);
}

inline bool is_pinch(const Joint& vertex, const Pinches& pinches)
{
  for (const auto& pinch : pinches)
    if (vertex.x == pinch.x && vertex.y == pinch.y)
      return true;
  return false;
}

// Find unused joints with the same vertex (including the joint itself)
Duplicates get_duplicates(Joint* j)
{
  Duplicates ret;
  if (!j->used())
    ret.push_back(j);

  auto* i = j;
  while ((i = i->alt()) != j)  // push until reached j again
  {
    if (!i->used())
      ret.push_back(i);
  }

  return ret;
}

JoinCandidates find_append_candidates(const Polyline& polyline, SortedPolylines& polylines)
{
  JoinCandidates result;

  const auto x = polyline.xend();
  const auto y = polyline.yend();

  auto it = polylines.find(JoinCoordinate{x, y});

  for (auto end = polylines.end(); it != end; ++it)
  {
    const auto& coord = it->first;
    if (x == coord.x && y == coord.y)
      result.push_back(it);
    else
      break;
  }
  return result;
}

// Assumes !polylines.empty()
JoinCandidate select_turn(const Polyline& polyline, JoinCandidates& candidates, bool turn_right)
{
  // std::list::size is slow: if (candidates.size() == 1)
  if (++candidates.begin() == candidates.end())
    return candidates.front();

  // Tail angle of the polyline to append a candidate to
  const auto end_angle = polyline.end_angle();

  // Find best candidate
  auto best_candidate = candidates.front();
  double best_turn = (turn_right ? -999.0 : 999.0);  // anything above 180 will do

#if 0
  std::cout << "Polyline : " << polyline.wkt() << " angle = " << end_angle << "\n";
#endif

  for (const auto& candidate : candidates)
  {
    const auto start_angle = candidate->second.start_angle();

#if 0
    std::cout << "\tCandidate angle " << start_angle << " : " << candidate->second.wkt() << "\n";
#endif

    // max turn left > -180 and max turn right < 180
    auto turn = fmod(end_angle - start_angle, 360.0);
    if (turn < -180)
      turn += 360;
    else if (turn > 180)
      turn -= 360;

#if 0
    std::cout << "\tTurn angle = " << turn << "\n";
#endif

    bool better_turn = (turn_right ? turn > best_turn : turn < best_turn);

    if (better_turn)
    {
      best_candidate = candidate;
      best_turn = turn;
    }
  }

  return best_candidate;
}

Joint* select_right_turn(const Joint& vertex,
                         const Polylines& polylines,
                         const Duplicates& duplicates)
{
  // Safety check
  if (duplicates.empty())
    throw Fmi::Exception(BCP, "No remaining alternative path for selecting a right turn");

  // Avoid angle calculations if there is only one candidate. Removing this may also be
  // unsafe since rings are built in two phases, skipped_joints in the second loop.

  if (duplicates.size() == 1)
    return duplicates[0];

  // Select free joint with the rightmost turn

  using boost::math::double_constants::radian;
  const auto angle1 = polylines.back().end_angle();

  Joint* best = nullptr;
  double best_turn = -999;  // possible range is -180...180

  for (auto* j : duplicates)
  {
    if (!j->used())  // Ignore used joints, we only needed them for the num_joints test
    {
      const auto& next_vertex = *j->next;
      const auto angle2 = atan2(next_vertex.y - vertex.y, next_vertex.x - vertex.x) * radian;
      const auto turn = turn_angle(angle1, angle2);
      if (turn > best_turn)
      {
        best = j;
        best_turn = turn;
      }
    }
  }

  if (best_turn == -999)
    throw Fmi::Exception(BCP, fmt::format("All joints already used at {},{}", vertex.x, vertex.y));

  return best;
}

bool finish_right_turning_sequence(Polylines& polylines, Polyline& polyline)
{
  if (polylines.empty() && PolylineBuilder::closed(polyline))
  {
    polylines.emplace_back(std::move(polyline));
    return true;
  }
  if (!polylines.empty() && polylines.front().xbegin() == polyline.xend() &&
      polylines.front().ybegin() == polyline.yend())
  {
    polylines.emplace_back(std::move(polyline));
    return true;
  }
  return false;
}

Polylines extract_right_turning_sequence(Joint* joint,
                                         bool strict,
                                         bool verbose,
                                         const Pinches& pinches)
{
  Polylines polylines;  // polylines extracted by taking right turns split at double joints
  Polyline polyline;    // grow a polyline until a double joint is encountered
  try
  {
#if 0
    std::cout << "RIGHT\n";
#endif

    while (true)
    {
      const auto& vertex = *joint;

#if 0
      std::cout << fmt::format("\t{},{}\n", vertex.x, vertex.y);
#endif

      PolylineBuilder::append(polyline, vertex.x, vertex.y, vertex.ghost());

      // Stop when exterior (and holes attached to it) becomes closed
      if (finish_right_turning_sequence(polylines, polyline))
        return polylines;

      // Choose rightmost turn. If there are multiple connections, start a new polyline
      // so that we can choose the leftmost turns later on to separate holes touching
      // the exterior. Note that if we have only one vertex so far, we do not need to
      // care about possible duplicates, since we can choose any continuation since
      // there is no need to take the rightmost turn.

      if (joint->simple_continuation() && pinches.empty())
      {
        joint->mark_used();
        joint = joint->next;
        continue;
      }
      if (!has_duplicates(joint) || polyline.size() == 1)
      {
        // Trivial case of only one possible continuation
        if (joint->used())
        {
          if (polyline.size() == 1)  // collapsed to a corner point, just discard it
            return polylines;
          if (!strict)
          {
            // Ignore the built polyline and try to continue. This problem can happen
            // near the poles when projected coordinates may be inaccurate.
            polylines.clear();
            return polylines;
          }

          throw Fmi::Exception(BCP,
                               fmt::format("Only joint already used at {},{}", vertex.x, vertex.y))
              .addParameter("Column", fmt::format("{}", vertex.column))
              .addParameter("Row", fmt::format("{}", vertex.row))
              .addParameter("Type", to_string(vertex.type()));
        }
        joint->mark_used();

        // Split the polyline also where the ring passes through a pinch. The ring may pass
        // through it several times via different vertices, and the holes touching the
        // exterior there are then separated like those touching it at a vertex with
        // alternative paths.
        if (polyline.size() > 1 && is_pinch(vertex, pinches))
        {
          polylines.emplace_back(std::move(polyline));
          polyline = Polyline{vertex.x, vertex.y};
        }

        joint = joint->next;
      }
      else
      {
        // Start new polyline so we can extract holes later on unless it contains the
        // current vertex only
        if (polyline.size() > 1)
        {
          polylines.emplace_back(std::move(polyline));
          polyline = Polyline{vertex.x, vertex.y};
        }

        // Note that we do not remove the best joint from the sequence of alternatives
        // since eventually we'd lose information on which vertices contain alternatives
        // and hence would not know when to interrupt the right turning sequence.
        // Keep the chain intact but only follow unused outgoing edges.

        auto duplicates = get_duplicates(joint);
        // Like an exhausted single continuation above, a depleted junction
        // cannot complete the path. Never revisit an already consumed edge.
        if (duplicates.empty() && !strict)
          return {};
        auto* best = select_right_turn(vertex, polylines, duplicates);
        best->mark_used();
        joint = best->next;
      }
    }
  }
  catch (...)
  {
    Fmi::Exception ex(BCP, "Failed to extract right turning sequence", nullptr);
    add_exception_details(ex, verbose, polylines, polyline);
    throw ex;
  }
}

// Extract a polyline by always taking a left turn
Polyline extract_left_turning_polyline(SortedPolylines& polylines)
{
  try
  {
    // Start from the first available polyline
    auto it = polylines.begin();
    Polyline result = std::move(it->second);
    polylines.erase(it);

    const bool turn_right = false;

    // Note: The first selection may already be a closed hole
    while (!result.closed())
    {
      auto candidates = find_append_candidates(result, polylines);
      if (candidates.empty())
        return result;

      auto candidate = select_turn(result, candidates, turn_right);

      result.append(candidate->second);
      polylines.erase(candidate);
    }
    return result;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Failed to extract left turning polyline");
  }
}

void extract_left_turning_sequence(Polylines& polylines, Polylines& shells, Holes& holes)
{
  try
  {
    // Quick exit if there is only one polyline
    if (polylines.size() == 1)
    {
      polylines.front().update_bbox();
      if (polylines.front().clockwise())
        shells.emplace_back(std::move(polylines.front()));
      else
        holes.emplace_back(std::move(polylines.front()));
      return;
    }

    // Create a search structure for finding the left turns quickly
    SortedPolylines sorted_polylines;
    for (auto&& polyline : polylines)
    {
      JoinCoordinate xy{polyline.xbegin(), polyline.ybegin()};
      sorted_polylines.insert(std::make_pair(xy, polyline));
    }
    polylines.clear();

    Polylines new_shells;
    Holes new_holes;

    while (!sorted_polylines.empty())
    {
      auto polyline = extract_left_turning_polyline(sorted_polylines);

#if 0
      std::cout << "Left turning polyline: " << polyline.wkt() << "\n";
#endif

      polyline.update_bbox();
      if (polyline.clockwise())
        shells.emplace_back(std::move(polyline));
      else
        holes.emplace_back(std::move(polyline));
    }
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Failed to extract left turning sequence");
  }
}

bg_box make_bg_box(const BBox& bbox)
{
  return {bg_point(bbox.xmin(), bbox.ymin()), bg_point(bbox.xmax(), bbox.ymax())};
}

bg_rtree build_rtree(Polygons& polygons)
{
  bg_rtree rtree;

  for (auto it = polygons.begin(), end = polygons.end(); it != end; ++it)
    rtree.insert(std::make_pair(make_bg_box(it->exterior().bbox()), it));

  return rtree;
}

// Use the stable polygon iterators directly instead of staging a second copy
// of every box. Boost keeps its own array of centers and input iterators.
// A named function object instead of a lambda: the packing algorithm assigns the transform
// iterators, and a lambda is not copy-assignable before C++20 (GCC 8 on RHEL 8 rejects it)
struct MakeRtreeValue
{
  bg_value operator()(Polygons::iterator it) const
  {
    return bg_value{make_bg_box(it->exterior().bbox()), it};
  }
};

bg_rtree packed_rtree(Polygons& polygons)
{
  const MakeRtreeValue value;
  const auto begin = boost::make_counting_iterator(polygons.begin());
  const auto end = boost::make_counting_iterator(polygons.end());
  return bg_rtree(boost::make_transform_iterator(begin, value),
                  boost::make_transform_iterator(end, value));
}

std::list<Polygons::iterator> possible_rtree_shells(const bg_rtree& rtree, const Polyline& hole)
{
  auto query_box = make_bg_box(hole.bbox());
  std::vector<bg_value> results;
  rtree.query(bgi::contains(query_box), std::back_inserter(results));

  // Accept only those that contain the hole bbox (should be true for all elements)
  std::list<Polygons::iterator> ret;

  for (const auto& result : results)
    if (result.second->bbox_contains(hole))
      ret.push_back(result.second);

  return ret;
}

using ShellIndex = std::unordered_map<const Polyline*, ShellEdgeIndex>;

std::list<Polygons::iterator> possible_shells(const bg_rtree& rtree,
                                              const Polyline& hole,
                                              ShellIndex& index)
{
  auto ret = possible_rtree_shells(rtree, hole);

  // We assume all holes have an exterior to avoid an expensive contains() test

#if 0
  if (ret.size() < 2)  // std::list::size is slow
    return ret;
#else
  if (ret.empty())
    return ret;
  if (++ret.begin() == ret.end())
    return ret;
#endif

  // Find ones that actually contain the point

  for (auto it = ret.begin(), end = ret.end(); it != end;)
  {
    const auto& ring = (*it)->exterior();
    if (ring.size() < 512 ? ring.contains(hole) : index[&ring].contains(ring, hole))
      ++it;
    else
      it = ret.erase(it);
  }

  return ret;
}

Polygons::iterator innermost_polygon(const std::list<Polygons::iterator>& polygons)
{
  // For valid touching rule polygons the innermost polygon must necessarily have
  // a bbox that is contained by the bbox of all the other available choices since
  // polygons may touch only at a single vertex.

  auto ret = polygons.front();  // first candidate

  for (const auto& it : polygons)
    if (ret != it && ret->exterior().bbox().contains(it->exterior().bbox()))
      ret = it;

  return ret;
}

// The traversal order cannot change the choice if one box is contained
// by every other candidate and equal to none of them.
bool unique_innermost(Polygons::iterator polygon, const std::list<Polygons::iterator>& candidates)
{
  const auto& box = polygon->exterior().bbox();
  for (const auto& other : candidates)
  {
    if (other == polygon)
      continue;
    const auto& outer = other->exterior().bbox();
    if (!outer.contains(box) || box.contains(outer))
      return false;
  }
  return true;
}

// Trace a ring starting from the joint turning right, then separate the holes touching the
// shell by turning left
void trace_ring(Joint* joint,
                Polylines& shells,
                Holes& holes,
                bool strict,
                bool verbose,
                const Pinches& pinches)
{
  auto polylines = extract_right_turning_sequence(joint, strict, verbose, pinches);

  if (!polylines.empty())  // the sequence may have been discarded due to a problem
    extract_left_turning_sequence(polylines, shells, holes);  // separate holes touching shell
}

// Add the joints, shells and holes to the exception for debugging
void add_ring_details(Fmi::Exception& ex,
                      const std::vector<JointPool*>& pools,
                      const Polylines& shells,
                      const Holes& holes)
{
  for (auto* pool : pools)
    ex.addParameter("Joints", "\n" + to_string(*pool, true));
  auto i = 0UL;
  for (const auto& shell : shells)
    ex.addParameter(fmt::format("Shell {}", ++i).c_str(), shell.wkt());
  i = 0UL;
  for (const auto& hole : holes)
    ex.addParameter(fmt::format("Hole {}", ++i).c_str(), hole.wkt());
}

}  // namespace

/*
 * Build rings by
 *   1. picking the next unused edge from the joints
 *   2. selecting right turn at all branch points
 *   3. until the path closes
 *   4. iterate through the selected vertices but take left turns
 *   5. result will be one clockwise exterior and 0-N holes directly attached
 *      to the exterior or via a chain of holes
 * The process is repeated until all edges have been processed, and the
 * output is polygons and holes which were not in contact with any exterior.
 */

void build_rings(Polylines& shells,
                 Holes& holes,
                 const std::vector<JointPool*>& pools,
                 bool strict,
                 const Pinches& pinches)
{
  std::size_t total = 0;
  for (auto* pool : pools)
    total += pool->size();
  const bool verbose = (total < 256);
  try
  {
    // Some joints are bad first candidates since we cannot decide which path turns most to the left
    // if there is no prior point.
    std::list<Joint*> skipped_joints;

    // A ring is closed when it returns to the coordinates where it started. A ring started at a
    // pinch would be closed when it returns to the pinch via another vertex, hence the joints at
    // pinches are used as seeds only when nothing else remains.
    std::list<Joint*> pinch_joints;

    // Scan candidate seed joints across all band pools, in band order. extract_*_turning_sequence
    // follows next/prev/alt pointers which may cross pool boundaries (stitched by join_boundary);
    // JointPool addresses are stable, so cross-pool traversal is safe while the pools live.
    for (auto* pool : pools)
      for (auto* joint : *pool)
      {
        // Skip fully used joints
        if (joint->used())
          continue;

        // If the next vertex has duplicates, we cannot calculate the angle from which to turn most
        // to the right. On the other hand, if the first vertex has duplicates, we are free to
        // choose any continuation we want, no need to select the rightmost turn.

        if (is_pinch(*joint, pinches))
          pinch_joints.push_back(joint);
        else if (has_duplicates(joint->next))
          skipped_joints.push_back(joint);
        else
          trace_ring(joint, shells, holes, strict, verbose, pinches);
      }

    // Make sure skipped joints were processed
    for (auto* joint : skipped_joints)
    {
      if (!joint->used())
        trace_ring(joint, shells, holes, strict, verbose, pinches);
    }
    for (auto* joint : pinch_joints)
    {
      if (!joint->used())
        trace_ring(joint, shells, holes, strict, verbose, pinches);
    }
  }
  catch (...)
  {
    Fmi::Exception ex(BCP, "Failed to build rings", nullptr);
    ex.addParameter("Number of joints", std::to_string(total));
    if (verbose)
      add_ring_details(ex, pools, shells, holes);
    throw ex;
  }
}

void build_rings(Polylines& shells, Holes& holes, JointPool& joints, bool strict)
{
  std::vector<JointPool*> pools{&joints};
  build_rings(shells, holes, pools, strict);
}

/*
 * Assign holes to polygons utilizing bbox information for speed.
 * If a hole is in multiple polygons, we must choose the innermost
 * polygon to obey topology rules for polygons. Note that in isoline
 * mode there may be unassigned holes if the exterior is cut at the
 * grid borders.
 */

static void assemble_polygons(Polygons& polygons, Polylines& shells, Holes& holes, bool consume)
{
  try
  {
#if 0
    int counter = 0;
    std::cout << fmt::format(
        "{} : Assigning {} holes to {} polygons\n", ++counter, holes.size(), shells.size());

    auto i = 0UL;
    for (const auto& shell : shells)
      std::cout << "Shell " << i++ << " " << shell.wkt() << "\n\tbbox = " << shell.bbox().wkt()
                << "\n";
    i = 0UL;
    for (const auto& hole : holes)
      std::cout << "Hole " << i++ << " " << hole.wkt() << "\n\tbbox = " << hole.bbox().wkt()
                << "\n";
    counter = 0;
#endif

    for (auto&& shell : shells)
    {
      if (shell.size() >= 4)  // discard too small shells
      {
        if (consume)
          polygons.emplace_back(std::move(shell));
        else
          polygons.emplace_back(shell);
      }
    }

    if (holes.empty())
      return;

    // Packing (0b26025) cut band time by 7.6% serially and 6.9% with four
    // threads over 240 projected SmartMet cases, including ambiguity retries.
    // A single leaf needs no packing.
    bool packed = polygons.size() > node_capacity;
    auto rtree = packed ? packed_rtree(polygons) : build_rtree(polygons);
    ShellIndex index;

    for (auto it = holes.begin(); it != holes.end();)
    {
      auto& hole = *it;  // shorthand variable

      // Unassigned holes are promoted to shells below. Remove collapsed
      // rings here so they cannot reach the Polygon constructor.
      if (hole.size() < 4)
        it = holes.erase(it);
      else
      {
        auto candidates = possible_shells(rtree, hole, index);
#if 0
        std::cout << fmt::format("\t{} candidates for hole {}\n", candidates.size(), counter++);
#endif
        if (candidates.empty())
          ++it;  // should be isolated hole when calculating isolines
        else
        {
          auto polygon = innermost_polygon(candidates);
          if (packed && candidates.size() > 1 && !unique_innermost(polygon, candidates))
          {
            // Retry this hole in the original query order. Release packed nodes
            // first and keep the incremental tree for all subsequent holes.
            rtree.clear();
            rtree = build_rtree(polygons);
            packed = false;
            continue;
          }
#if 0
          std::cout << fmt::format("\tInnermost polygon: {}\n", polygon->wkt());
#endif
          polygon->hole(std::move(hole));
          it = holes.erase(it);
        }
      }
    }

    // Convert any remaining holes to shells. This can happen when an exterior shell has
    // been stripped of ghost lines when calculating isolines.
    for (auto&& hole : holes)
    {
      hole.reverse();
      polygons.emplace_back(std::move(hole));
    }
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Failed to build polygons");
  }
}

void build_polygons(Polygons& polygons, Polylines& shells, Holes& holes)
{
  assemble_polygons(polygons, shells, holes, false);
}

void build_polygons(Polygons& polygons, Polylines&& shells, Holes& holes)
{
  assemble_polygons(polygons, shells, holes, true);
}

}  // namespace Trax
