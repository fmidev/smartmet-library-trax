#define BOOST_TEST_MODULE TraxTopology
#include "Topology.h"
#include <boost/geometry.hpp>
#include <boost/test/included/unit_test.hpp>
#include <algorithm>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

namespace
{
namespace bg = boost::geometry;
namespace bgi = bg::index;
using Point = bg::model::point<double, 2, bg::cs::cartesian>;
using Box = bg::model::box<Point>;
using Entry = std::pair<Box, std::size_t>;

Box bounds(const Trax::Polyline& line)
{
  const auto& b = line.bbox();
  return {Point(b.xmin(), b.ymin()), Point(b.xmax(), b.ymax())};
}

// Both central shells contain both holes. Derive their original visitation order
// from incremental insertion because it can differ between Boost versions.
void check_ownership(const Trax::Polyline& second, bool equal_boxes)
{
  for (const int count : {16, 17, 33})
  {
    std::vector<Trax::Polyline> rings{{-10, -10, -10, 10, 10, 10, 10, -10, -10, -10}, second};
    for (int i = 2; i < count; ++i)
    {
      const double x = 20 + 4 * i;
      rings.push_back({x, 0, x, 2, x + 2, 2, x + 2, 0, x, 0});
    }

    for (int offset = 0; offset < count; ++offset)
    {
      BOOST_TEST_CONTEXT("shells=" << count << ", rotation=" << offset)
      {
        bgi::rtree<Entry, bgi::rstar<16>> reference;
        for (std::size_t i = 0; i < rings.size(); ++i)
          reference.insert({bounds(rings[i]), i});

        Trax::Holes holes{{-2, 0, -1, 0, -1, 1, -2, 1, -2, 0},
                          {1, 0, 2, 0, 2, 1, 1, 1, 1, 0}};
        std::vector<Entry> matches;
        reference.query(bgi::contains(bounds(holes.front())), std::back_inserter(matches));
        BOOST_REQUIRE_EQUAL(matches.size(), 2U);
        // Equal boxes replace the first match. Incomparable boxes keep it.
        const auto owner = (equal_boxes ? matches.back() : matches.front()).second;
        Trax::Polylines shells(rings.begin(), rings.end());
        Trax::Polygons polygons;
        Trax::build_polygons(polygons, std::move(shells), holes);
        BOOST_REQUIRE_EQUAL(polygons.size(), rings.size());
        BOOST_CHECK_EQUAL(std::next(polygons.begin(), owner)->holes().size(), 2U);
      }
      std::rotate(rings.begin(), rings.begin() + 1, rings.end());
    }
  }
}
}  // namespace

BOOST_AUTO_TEST_CASE(equal_shell_boxes)
{
  check_ownership({0, -10, -10, 0, 0, 10, 10, 0, 0, -10}, true);
}

BOOST_AUTO_TEST_CASE(incomparable_shell_boxes)
{
  check_ownership({-12, -7, -12, 7, 12, 7, 12, -7, -12, -7}, false);
}

BOOST_AUTO_TEST_CASE(innermost_shell_and_unassigned_hole)
{
  Trax::Polylines shells{{-10, -10, -10, 10, 10, 10, 10, -10, -10, -10},
                         {-5, -5, -5, 5, 5, 5, 5, -5, -5, -5}};
  for (int i = 0; i < 15; ++i)
  {
    const double x = 20 + 4 * i;
    shells.push_back({x, 0, x, 2, x + 2, 2, x + 2, 0, x, 0});
  }
  Trax::Holes holes{{0, 0, 1, 0, 1, 1, 0, 1, 0, 0},
                    {-40, 0, -39, 0, -39, 1, -40, 1, -40, 0}};
  Trax::Polygons polygons;
  Trax::build_polygons(polygons, shells, holes);
  BOOST_REQUIRE_EQUAL(polygons.size(), shells.size() + 1);
  BOOST_CHECK(polygons.front().holes().empty());
  BOOST_CHECK_EQUAL(std::next(polygons.begin())->holes().size(), 1U);
  BOOST_CHECK_EQUAL(polygons.back().exterior().bbox().xmin(), -40);
}
