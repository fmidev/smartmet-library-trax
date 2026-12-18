#include "Cell.h"
#include "CellBuilder.h"
#include "Joint.h"
#include "JointMerger.h"
#include "JointPool.h"
#include "Range.h"
#include "Vertex.h"
#include "VertexType.h"
#include <boost/test/included/unit_test.hpp>
#include <cstring>
#include <string>

using namespace boost::unit_test;

test_suite* init_unit_test_suite(int argc, char* argv[])
{
  const char* name = "Trax::JointPool tests";
  unit_test_log.set_threshold_level(log_messages);

  framework::master_test_suite().p_name.value = name;
  BOOST_TEST_MESSAGE("");
  BOOST_TEST_MESSAGE(name);
  BOOST_TEST_MESSAGE(std::string(std::strlen(name), '='));
  return NULL;
}

BOOST_AUTO_TEST_CASE(create)
{
  BOOST_TEST_MESSAGE("+ [Trax::JointPool::create]");

  const int n = 100;

  Trax::JointPool pool(8);
  for (int i = 0; i < n; i++)
    pool.create(Trax::Vertex(i, i, Trax::VertexType::Corner, i, i, false));

  int i = 0;
  for (auto it = pool.begin(), end = pool.end(); it != end; ++it, i++)
  {
    auto* j = *it;
    auto& vertex = j->vertex;
    BOOST_CHECK_EQUAL(vertex.column, i);
  }
}

BOOST_AUTO_TEST_CASE(shared_edge_after_column_gap)
{
  Trax::JointMerger merger;
  const Trax::Range band(0, 2);
  const auto add = [&](int i) {
    const auto point = [](int x, int y) { return Trax::GridPoint(x, y, 1); };
    const Trax::Cell c(point(i, 0), point(i, 1), point(i + 1, 1), point(i + 1, 0), i, 0);
    Trax::CellBuilder::isoband_linear(merger, c, band);
  };

  // A gap starts a fresh ring. Equality at the next left edge must still
  // cancel the shared edge, even when logical columns cross zero.
  add(-5);
  add(-1);
  BOOST_REQUIRE_EQUAL(merger.pool().size(), 8U);
  add(0);
  BOOST_REQUIRE_EQUAL(merger.pool().size(), 10U);

  auto it = merger.pool().begin();
  for (const int length : {4, 6})
  {
    auto* start = *it;
    auto* joint = start;
    for (int k = 0; k < length; ++k, ++it)
    {
      BOOST_REQUIRE(joint->next);
      BOOST_CHECK(joint->next->prev == joint);
      joint = joint->next;
      BOOST_CHECK_EQUAL(joint == start, k + 1 == length);
    }
  }
}
