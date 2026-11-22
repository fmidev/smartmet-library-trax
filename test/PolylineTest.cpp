#include "Polyline.h"
#include <boost/test/included/unit_test.hpp>
#include <cstring>
#include <string>

using namespace boost::unit_test;

test_suite* init_unit_test_suite(int argc, char* argv[])
{
  const char* name = "Trax::Polyline tests";
  unit_test_log.set_threshold_level(log_messages);

  framework::master_test_suite().p_name.value = name;
  BOOST_TEST_MESSAGE("");
  BOOST_TEST_MESSAGE(name);
  BOOST_TEST_MESSAGE(std::string(std::strlen(name), '='));
  return NULL;
}

BOOST_AUTO_TEST_CASE(wkt)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::wkt]");

  Trax::Polyline line1{0, 1, 2, 3};
  BOOST_CHECK_EQUAL(line1.wkt(), "LINESTRING (0 1,2 3)");

  Trax::Polyline line2{0, 1, 2, 3, 4, 5};
  BOOST_CHECK_EQUAL(line2.wkt(), "LINESTRING (0 1,2 3,4 5)");
}

BOOST_AUTO_TEST_CASE(closed)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::closed]");
  Trax::Polyline line1{0, 0, 0, 1, 1, 1, 0, 0};
  BOOST_CHECK(line1.closed() == true);

  Trax::Polyline line2{0, 0, 0, 1, 1, 1, 0, 1};
  BOOST_CHECK(line2.closed() == false);

  Trax::Polyline line3{0, 0, 0, 1, 1, 1, 1, 0};
  BOOST_CHECK(line3.closed() == false);
}

BOOST_AUTO_TEST_CASE(clockwise)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::clockwise]");
  Trax::Polyline line1{0, 0, 0, 1, 1, 1, 0, 0};
  BOOST_CHECK(line1.clockwise() == true);

  Trax::Polyline line2{0, 0, 1, 0, 1, 1, 0, 0};
  BOOST_CHECK(line2.clockwise() == false);
}

BOOST_AUTO_TEST_CASE(reverse)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::reverse]");
  Trax::Polyline line1{0, 1, 2, 3};
  line1.reverse();
  BOOST_CHECK_EQUAL(line1.wkt(), "LINESTRING (2 3,0 1)");

  Trax::Polyline line2{0, 1, 2, 3, 4, 5};
  line2.reverse();
  BOOST_CHECK_EQUAL(line2.wkt(), "LINESTRING (4 5,2 3,0 1)");
}

BOOST_AUTO_TEST_CASE(normalize)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::normalize]");

  Trax::Polyline line1{0, 0, 1, 1};
  BOOST_CHECK_EQUAL(line1.normalize().wkt(), "LINESTRING (0 0,1 1)");

  Trax::Polyline line2{0, 0, 0, 1, 1, 1, 1, 0, 0, 0};
  BOOST_CHECK_EQUAL(line2.normalize().wkt(), "LINESTRING (0 0,0 1,1 1,1 0,0 0)");

  Trax::Polyline line3{0, 1, 1, 1, 1, 0, 0, 0, 0, 1};
  BOOST_CHECK_EQUAL(line3.normalize().wkt(), "LINESTRING (0 0,0 1,1 1,1 0,0 0)");

  Trax::Polyline line4{1, 1, 1, 0, 0, 0, 0, 1, 1, 1};
  BOOST_CHECK_EQUAL(line4.normalize().wkt(), "LINESTRING (0 0,0 1,1 1,1 0,0 0)");
}

BOOST_AUTO_TEST_CASE(desliver_open)
{
  BOOST_TEST_MESSAGE("+ [Trax::Polyline::desliver open polylines]");

  // A spike out to x=1 and back to almost x=0 is removed, the rest of the line remains
  Trax::Polyline line1{0, 0, 1, 0, 1e-8, 0, -1, 0};
  BOOST_CHECK(!line1.desliver());
  BOOST_CHECK_EQUAL(line1.wkt(), "LINESTRING (0 0,-1 0)");

  // A line that is only a spike vanishes instead of leaving a single vertex
  Trax::Polyline line2{0, 0, 1, 0, 1e-8, 0};
  BOOST_CHECK(line2.desliver());
  BOOST_CHECK(line2.empty());

  // After a spike at the start only one vertex remains: the next vertex has no two
  // predecessors to form a sliver with and must simply be kept
  Trax::Polyline line4{5, 5, 6, 5, 5 + 1e-8, 5, 1e-9, 1e-9, 3, 3};
  BOOST_CHECK(!line4.desliver());
  BOOST_REQUIRE_EQUAL(line4.size(), 3U);
  BOOST_CHECK_EQUAL(line4.xend(), 3);

  // A line without slivers is unchanged
  Trax::Polyline line3{0, 0, 1, 0, 1, 1};
  BOOST_CHECK(!line3.desliver());
  BOOST_CHECK_EQUAL(line3.wkt(), "LINESTRING (0 0,1 0,1 1)");
}
