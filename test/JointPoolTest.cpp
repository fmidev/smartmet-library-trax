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
    auto& vertex = *j;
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
      BOOST_CHECK(joint->next->prev() == joint);
      joint = joint->next;
      BOOST_CHECK_EQUAL(joint == start, k + 1 == length);
    }
  }
}

namespace
{
void add_full_cell(Trax::JointMerger& merger, int i, int j)
{
  const auto point = [](int x, int y) { return Trax::GridPoint(x, y, 1); };
  const Trax::Cell c(point(i, j), point(i, j + 1), point(i + 1, j + 1), point(i + 1, j), i, j);
  Trax::CellBuilder::isoband_linear(merger, c, Trax::Range(0, 2));
}

std::size_t cancelled_joints(Trax::JointMerger& merger)
{
  std::size_t count = 0;
  for (const auto* joint : merger.pool())
    if (joint->used())
      ++count;
  return count;
}
}  // namespace

BOOST_AUTO_TEST_CASE(row_cache_unchanged_maximum)
{
  // The initial maximum is zero. A padded cell below row zero does not
  // advance it, so its top edge is absent from the cache but still matches.
  Trax::JointMerger merger;
  add_full_cell(merger, -1, -1);
  merger.merge_row();
  add_full_cell(merger, -1, 0);
  merger.merge_row();
  BOOST_CHECK_EQUAL(cancelled_joints(merger), 2U);
}

BOOST_AUTO_TEST_CASE(row_cache_collision_and_stale_slot)
{
  // Columns 512 apart alias in a cache bank. Both shared edges must
  // cancel even though the second cell overwrites the first cell's slots.
  Trax::JointMerger merger;
  for (int j = 0; j < 2; ++j)
  {
    add_full_cell(merger, 0, j);
    add_full_cell(merger, 512, j);
    merger.merge_row();
  }
  BOOST_CHECK_EQUAL(cancelled_joints(merger), 4U);

  // Reuse a bank with old collision entries. Only column 20 has an edge
  // on the immediately preceding row.
  add_full_cell(merger, 20, 2);
  merger.merge_row();
  add_full_cell(merger, 0, 3);
  add_full_cell(merger, 20, 3);
  merger.merge_row();
  BOOST_CHECK_EQUAL(cancelled_joints(merger), 6U);
}

BOOST_AUTO_TEST_CASE(compact_ring_at_pool_boundary)
{
  using namespace Trax;
  // Vary the space remaining before the first block ends. Exercise both
  // a complete ring and a shared edge replaced by only one new joint.
  for (std::size_t remaining = 0; remaining <= 6; ++remaining)
  {
    JointMerger merger;
    const auto padding = 16384 - remaining;
    for (std::size_t i = 0; i < padding; ++i)
      merger.create(Vertex{});
    merger.finish_cell();
    merger.begin_cell(10);
    Vertices square;
    square.push_back(Vertex(10, 0, VertexType::Corner, 10, 0, false));
    square.push_back(Vertex(10, 1, VertexType::Corner, 10, 1, false));
    square.push_back(Vertex(11, 1, VertexType::Corner, 11, 1, false));
    square.push_back(Vertex(11, 0, VertexType::Corner, 11, 0, false));
    merger.merge_cell(square);
    merger.finish_cell();
    merger.begin_cell(11);
    Vertices triangle;
    triangle.push_back(square[3]);
    triangle.push_back(square[2]);
    triangle.push_back(Vertex(12, 1, VertexType::Diagonal_hi, 11.5, 0.5, true));
    merger.merge_cell(triangle);
    BOOST_REQUIRE_EQUAL(merger.pool().size(), padding + 5);
    auto it = merger.pool().end();
    auto* tip = *--it;
    BOOST_CHECK(tip->ghost());
    BOOST_CHECK(tip->matches(triangle[2]));
    BOOST_CHECK(tip->prev()->matches(square[2]));
    BOOST_CHECK(tip->next->matches(square[3]));
    auto* joint = tip;
    for (int i = 0; i < 5; ++i)
    {
      BOOST_REQUIRE(joint->next);
      BOOST_CHECK(joint->next->prev() == joint);
      joint = joint->next;
      BOOST_CHECK_EQUAL(joint == tip, i == 4);
    }
  }
}

BOOST_AUTO_TEST_CASE(compact_joint_link_tags)
{
  using namespace Trax;
  if constexpr (sizeof(void*) == 8)
    BOOST_CHECK_EQUAL(sizeof(Joint), 48U);

  for (unsigned k = 0; k <= static_cast<unsigned>(VertexType::Interior); ++k)
    for (bool ghost : {false, true})
    {
      const Vertex v(INT32_MIN, INT32_MAX, static_cast<VertexType>(k), 1.234567890123, -1e20, ghost);
      Joint other;
      Joint joint(v, &other, &other);
      BOOST_CHECK(joint.prev() == &other && joint.next == &other);
      BOOST_CHECK(joint.matches(v));
      Joint* links[] = {&joint, &other, nullptr};
      for (bool used : {false, true})
      {
        if (used)
        {
          joint.set_alt(&other);
          joint.mark_used();
          BOOST_CHECK(joint.alt() == &other);
        }
        for (auto* alt : links)
          for (auto* prev : links)
          {
            joint.set_alt(alt);
            joint.set_prev(prev);
            BOOST_CHECK(joint.prev() == prev && joint.alt() == alt);
            BOOST_CHECK_EQUAL(joint.simple_continuation(), !used && !alt);
            BOOST_CHECK_EQUAL(joint.used(), used);
            BOOST_CHECK_EQUAL(joint.ghost(), ghost);
            BOOST_CHECK(joint.matches(v));
            BOOST_CHECK_EQUAL(joint.x, v.x);
            BOOST_CHECK_EQUAL(joint.y, v.y);
          }
      }
    }
}
