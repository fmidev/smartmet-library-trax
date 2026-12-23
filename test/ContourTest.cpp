#include "Cell.h"
#include "CellBuilder.h"
#include "JointMerger.h"
#include "Contour.h"
#include "GeometryCollection.h"
#include "GridPoint.h"
#include "Geos.h"
#include "InterpolationType.h"
#include "Impl.h"
#include "IsobandLimits.h"
#include "IsolineValues.h"
#include "Polygon.h"
#include "Polyline.h"
#include "TestGrid.h"
#include "Topology.h"
#include <boost/test/included/unit_test.hpp>
#include <fmt/format.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/operation/valid/IsValidOp.h>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

const bool WRITE_SCRIPT = false;

using namespace boost::unit_test;
// In place trim
void trim(std::string& value)
{
  const char* spaces = " \t\n\v\f\r";
  value.erase(value.find_last_not_of(spaces) + 1);
  value.erase(0, value.find_first_not_of(spaces));
}

std::string validate(const Trax::GeometryCollection& geom)
{
  const auto factory = geos::geom::GeometryFactory::create();

  auto g = Trax::to_geos_geom(geom, factory);
  geos::operation::valid::IsValidOp validator(g.get());
  if (validator.isValid())
    return {};

  return validator.getValidationError()->toString();
}

float parse_value(const std::string& str)
try
{
  if (str == "-")
    return std::numeric_limits<float>::quiet_NaN();
  if (str == "-inf")
    return -std::numeric_limits<float>::infinity();
  if (str == "inf")
    return std::numeric_limits<float>::infinity();
  return std::stof(str);
}
catch (std::exception& e)
{
  std::cerr << "Invalid number: " << str << "\n";
  throw;
}

void run_file_tests(const std::string& filename, int threads = 1)
{
  // Default contouring settings
  Trax::Contour contourer;
  contourer.threads(threads);

  std::unique_ptr<Trax::TestGrid> grid;
  double x1 = 0;
  double y1 = 0;
  double x2 = 1;
  double y2 = 1;

  // Generate a script for the test to be able to patch a large number of tests simultaneously

  std::string script;

  std::ifstream in(filename);
  if (!in)
    throw std::runtime_error("Failed to open '" + filename + "' for reading");

  std::string command;
  while (in >> command)
  {
    if (command[0] == '#')
    {
      std::getline(in, command);
      script += "#" + command + "\n";
    }
    else if (command == "interpolation")
    {
      in >> command;
      contourer.interpolation(Trax::to_interpolation_type(command));
      script += "interpolation " + command + "\n";
    }
    else if (command == "desliver")
    {
      in >> command;
      contourer.desliver(parse_value(command) != 0);
    }
    else if (command == "bbox")
    {
      in >> x1 >> y1 >> x2 >> y2;
      script += fmt::format("bbox {} {} {} {}\n", x1, y1, x2, y2);
    }
    else if (command == "grid")
    {
      int nx = 0;
      int ny = 0;
      in >> nx >> ny;
      if (nx < 2 || ny < 2)
        throw std::runtime_error("Invalid grid dimensions: " + std::to_string(nx) + ',' +
                                 std::to_string(ny));

      grid.reset(new Trax::TestGrid(nx, ny, x1, y1, x2, y2));

      int row = ny - 1;
      int col = 0;
      int n = nx * ny;
      std::string svalue;
      while (n-- > 0 && in >> svalue)
      {
        auto value = parse_value(svalue);
        grid->set(col++, row, value);
        if (col >= nx)
        {
          col = 0;
          --row;
        }
      }
      if (n > 0)
        throw std::runtime_error("Invalid number of grid elements provided");

      // Update script output
      script += fmt::format("\ngrid {} {}\n", nx, ny);
      for (auto j = ny; j > 0; j--)
      {
        for (auto i = 0; i < nx; i++)
        {
          if (i > 0)
            script += ' ';
          script += fmt::format("{}", (*grid)(i, j - 1));
        }
        script += '\n';
      }
    }
    else if (command == "coords")
    {
      std::string sx, sy;
      double x, y;
      int nx = grid->width();
      int ny = grid->height();
      int n = nx * ny;
      int row = ny - 1;
      int col = 0;
      while (n-- > 0 && in >> sx >> sy)
      {
        x = parse_value(sx);
        y = parse_value(sy);
        grid->set(col++, row, x, y);
        if (col >= nx)
        {
          col = 0;
          --row;
        }
      }
    }
    else if (command == "isoband")
    {
      std::string slo, shi;
      in >> slo >> shi;
      auto lo = parse_value(slo);
      auto hi = parse_value(shi);
      Trax::IsobandLimits limits;
      limits.add(lo, hi);

      std::string wkt;
      std::getline(in, wkt);
      trim(wkt);

#if 0
      std::cout << "Grid of size " << grid->width() << 'x' << grid->height() << ":\n" + grid->dump("        ") << "\n";
#endif

      BOOST_TEST_INFO("Isoband: " << lo << "..." << hi);
      BOOST_TEST_INFO("BBOX: " << x1 << ',' << y1 << " ... " << x2 << ',' << y2);
      BOOST_TEST_INFO("Grid of size " << grid->width() << 'x' << grid->height()
                                      << ":\n" + grid->dump("        "));
      auto result = contourer.isobands(*grid, limits);
      auto result_wkt = result[0].normalize().wkt();
      BOOST_CHECK_EQUAL(result_wkt, wkt);

      auto msg = validate(result[0]);
      if (!msg.empty())
      {
        BOOST_TEST_INFO("Topology error: " << msg);
        BOOST_TEST_INFO("WKT: " << result_wkt);
        BOOST_TEST_INFO("Isoband: " << lo << "..." << hi);
        BOOST_TEST_INFO("BBOX: " << x1 << ',' << y1 << " ... " << x2 << ',' << y2);
        BOOST_TEST_INFO("Grid of size " << grid->width() << 'x' << grid->height()
                                        << ":\n" + grid->dump("        "));
        BOOST_CHECK(msg.empty());
      }

      script += fmt::format("isoband {} {} {}\n", lo, hi, result_wkt);
    }
    else if (command == "isoline")
    {
      std::string svalue;
      in >> svalue;
      auto value = parse_value(svalue);

      Trax::IsolineValues values;
      values.add(value);

      std::string wkt;
      std::getline(in, wkt);
      trim(wkt);

      BOOST_TEST_INFO("Isoline: " << value);
      BOOST_TEST_INFO("BBOX: " << x1 << ',' << y1 << " ... " << x2 << ',' << y2);
      BOOST_TEST_INFO("Grid of size " << grid->width() << 'x' << grid->height()
                                      << ":\n" + grid->dump("        "));
      auto result = contourer.isolines(*grid, values);
      auto result_wkt = result[0].normalize().wkt();
      BOOST_CHECK_EQUAL(result_wkt, wkt);

      auto msg = validate(result[0]);
      if (!msg.empty())
      {
        BOOST_TEST_INFO("Topology error: " << msg);
        BOOST_TEST_INFO("WKT: " << result_wkt);
        BOOST_TEST_INFO("Isoline: " << value);
        BOOST_TEST_INFO("BBOX: " << x1 << ',' << y1 << " ... " << x2 << ',' << y2);
        BOOST_TEST_INFO("Grid of size " << grid->width() << 'x' << grid->height()
                                        << ":\n" + grid->dump("        "));
        BOOST_CHECK(msg.empty());
      }

      script += fmt::format("isoline {} {}\n", value, result_wkt);
    }
    else if (command == "quit")
    {
      script += "quit\n";

      BOOST_TEST_MESSAGE("    quit command encountered");
      break;
    }
    else
      throw std::runtime_error("Unknown command '" + command + "' in '" + filename + "'");
  }

  if (WRITE_SCRIPT)
    // Use this if you need a bulk update of expected results
    std::cout << script;
}

test_suite* init_unit_test_suite(int argc, char* argv[])
{
  const char* name = "Trax::Contour tests";
  unit_test_log.set_threshold_level(log_messages);

  framework::master_test_suite().p_name.value = name;
  BOOST_TEST_MESSAGE("");
  BOOST_TEST_MESSAGE(name);
  BOOST_TEST_MESSAGE(std::string(std::strlen(name), '='));
  return NULL;
}

BOOST_AUTO_TEST_CASE(isoband_2x2)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 2x2]");
  run_file_tests("data/isoband_2x2.txt");
}

BOOST_AUTO_TEST_CASE(isoband_2x2_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 2x2 missing data]");
  run_file_tests("data/isoband_2x2_missing.txt");
}

BOOST_AUTO_TEST_CASE(midpoint_2x2)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband midpoint 2x2]");
  run_file_tests("data/midpoint_2x2.txt");
}

BOOST_AUTO_TEST_CASE(midpoint_2x2_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband midpoint 2x2 missing data]");
  run_file_tests("data/midpoint_2x2_missing.txt");
}

BOOST_AUTO_TEST_CASE(midpoint_4x3)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband midpoint 4x3]");
  run_file_tests("data/midpoint_4x3.txt");
}

BOOST_AUTO_TEST_CASE(isoband_3x3)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 3x3]");
  run_file_tests("data/isoband_3x3.txt");
}

BOOST_AUTO_TEST_CASE(isoband_3x3_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 3x3 missing data]");
  run_file_tests("data/isoband_3x3_missing.txt");
}

BOOST_AUTO_TEST_CASE(isoband_3x3_inf)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 3x3 inf limits]");
  run_file_tests("data/isoband_3x3_inf.txt");
}

BOOST_AUTO_TEST_CASE(isoband_4x4)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 4x4]");
  run_file_tests("data/isoband_4x4.txt");
}

BOOST_AUTO_TEST_CASE(isoline_2x2)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoline 2x2]");
  run_file_tests("data/isoline_2x2.txt");
}

BOOST_AUTO_TEST_CASE(isoline_2x2_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoline 2x2 missing data]");
  run_file_tests("data/isoline_2x2_missing.txt");
}

BOOST_AUTO_TEST_CASE(isoline_3x3)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoline 3x3]");
  run_file_tests("data/isoline_3x3.txt");
}

BOOST_AUTO_TEST_CASE(isoline_4x4)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoline 4x4]");
  run_file_tests("data/isoline_4x4.txt");
}

BOOST_AUTO_TEST_CASE(isoband_debug)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband debug cases");
  run_file_tests("data/isoband_debug.txt");
}

// Run all data files with a fixed thread count or with automatic thread selection.
// Results must be identical to the single-threaded runs above.

void run_all_file_tests(int threads)
{
  run_file_tests("data/isoband_2x2.txt", threads);
  run_file_tests("data/isoband_2x2_missing.txt", threads);
  run_file_tests("data/midpoint_2x2.txt", threads);
  run_file_tests("data/midpoint_2x2_missing.txt", threads);
  run_file_tests("data/midpoint_4x3.txt", threads);
  run_file_tests("data/isoband_3x3.txt", threads);
  run_file_tests("data/isoband_3x3_missing.txt", threads);
  run_file_tests("data/isoband_3x3_inf.txt", threads);
  run_file_tests("data/isoband_4x4.txt", threads);
  run_file_tests("data/isoline_2x2.txt", threads);
  run_file_tests("data/isoline_2x2_missing.txt", threads);
  run_file_tests("data/isoline_3x3.txt", threads);
  run_file_tests("data/isoline_4x4.txt", threads);
  run_file_tests("data/isoband_debug.txt", threads);
}

BOOST_AUTO_TEST_CASE(all_tests_4_threads)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour all tests with 4 threads]");
  // Enable a real worker pool so bands are dispatched across threads (not just run inline),
  // exercising the cross-pool join and parallel execution. Results must still match.
  Trax::Contour::set_worker_threads(4);
  run_all_file_tests(4);
  Trax::Contour::set_worker_threads(0);
}

BOOST_AUTO_TEST_CASE(all_tests_auto_threads)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour all tests with automatic thread selection]");
  Trax::Contour::set_worker_threads(8);
  run_all_file_tests(0);
  Trax::Contour::set_worker_threads(0);
}

// A pole of a latlon grid in a polar map: the last row of the grid has collapsed into a point,
// and the cells next to it are triangles. The values differ at the pole, as those of the
// components of the wind do, and the isoband -8...-6 is a horseshoe whose ends meet at the
// pole via different vertices: the hole between the ends touches the exterior there, and the
// ring of the exterior must not touch itself.
BOOST_AUTO_TEST_CASE(isobands_meeting_at_a_pole)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour isobands meeting at a pole]");

  // Meridians from 0 to 350 every 10 degrees, the pole on the last row. A column repeating the
  // first one at 360 would leave the isobands across it a slit there, as the columns are not
  // joined.
  const int nx = 36;
  const int ny = 4;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, 1.0, 1.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double lon = i * 10 * M_PI / 180;
      const double r = ny - 1 - j;
      grid.set(i, j, r * std::sin(lon), -r * std::cos(lon));
      grid.set(i, j, static_cast<float>(10 * std::sin(lon) + r));
    }

  Trax::IsobandLimits limits;
  for (int lo = -10; lo < 14; lo += 2)
    limits.add(lo, lo + 2);

  // Several threads contour bands of rows and join them, the pole being in the last band
  Trax::Contour::set_worker_threads(4);

  for (int threads : {1, 4})
  {
    Trax::Contour contourer;
    contourer.threads(threads);
    auto result = contourer.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(result.size(), limits.size());

    // The isobands must be valid and cover the polygon of the grid exactly once
    const auto factory = geos::geom::GeometryFactory::create();
    double area = 0;
    for (auto i = 0UL; i < result.size(); i++)
    {
      auto msg = validate(result[i]);
      BOOST_CHECK_MESSAGE(msg.empty(),
                          fmt::format("Isoband {}...{} with {} threads is not valid: {}",
                                      limits[i].lo(),
                                      limits[i].hi(),
                                      threads,
                                      msg));
      area += Trax::to_geos_geom(result[i], factory)->getArea();
    }
    BOOST_CHECK_CLOSE(area, 0.5 * 35 * 9 * std::sin(10 * M_PI / 180), 1e-6);
  }

  Trax::Contour::set_worker_threads(0);
}

// Radar-style test: a single peak of 10 surrounded by zeros. Linear interpolation
// lets the high value dominate (intersections land near the zero corners), while
// logarithmic interpolation pulls intersections towards the peak, shrinking the
// covered area. This verifies that the interpolation mode actually affects the
// output geometry for a classic radar precipitation pattern.
BOOST_AUTO_TEST_CASE(logarithmic_vs_linear_peak)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour logarithmic vs linear single-peak isoband]");

  // 3x3 grid on a 0..20 viewbox with a single peak of 10 in the center.
  // The four cells sharing the peak all have three zero corners and one 10 corner.
  const int nx = 3;
  const int ny = 3;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, 20.0, 20.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      grid.set(i, j, 0.0f);
  grid.set(1, 1, 10.0f);

  // Contour the isoband [1, inf]: everything with value >= 1. The lo-limit of 1
  // is what makes linear and logarithmic behaviour diverge visibly (log1p(1)/log1p(10)
  // ~= 0.29 vs the linear 1/10 = 0.10).
  Trax::IsobandLimits limits;
  limits.add(1.0f, std::numeric_limits<float>::infinity());

  Trax::Contour linear_contourer;
  linear_contourer.interpolation(Trax::InterpolationType::Linear);
  auto linear_result = linear_contourer.isobands(grid, limits);

  Trax::Contour log_contourer;
  log_contourer.interpolation(Trax::InterpolationType::Logarithmic);
  auto log_result = log_contourer.isobands(grid, limits);

  BOOST_REQUIRE_EQUAL(linear_result.size(), 1u);
  BOOST_REQUIRE_EQUAL(log_result.size(), 1u);

  const auto factory = geos::geom::GeometryFactory::create();
  auto linear_geom = Trax::to_geos_geom(linear_result[0], factory);
  auto log_geom = Trax::to_geos_geom(log_result[0], factory);

  const double linear_area = linear_geom->getArea();
  const double log_area = log_geom->getArea();

  BOOST_TEST_INFO("Linear WKT : " << linear_result[0].wkt());
  BOOST_TEST_INFO("Log WKT    : " << log_result[0].wkt());
  BOOST_TEST_INFO("Linear area: " << linear_area);
  BOOST_TEST_INFO("Log area   : " << log_area);

  // Both contours must be non-empty and cover a real region.
  BOOST_CHECK_GT(linear_area, 0.0);
  BOOST_CHECK_GT(log_area, 0.0);

  // Logarithmic interpolation must produce a strictly smaller isoband than linear
  // for this single-peak-in-zeros case. The 0-surrounded peak should not dominate
  // as much under log interpolation.
  BOOST_CHECK_LT(log_area, linear_area);

  // The two geometries must differ. If logarithmic interpolation had no effect
  // (e.g. silently falling back to linear), the WKT strings would be identical.
  BOOST_CHECK_NE(linear_result[0].wkt(), log_result[0].wkt());

  // Analytical expectations for this specific grid:
  //   Linear  : diamond with corners (1,10), (10,1), (19,10), (10,19), area = 162
  //   Log     : diamond with corners (~2.89,10), (10,~2.89), ..., area ~= 101.24
  // Use loose bounds to stay robust against future minor refactors.
  BOOST_CHECK_CLOSE(linear_area, 162.0, 1.0);
  BOOST_CHECK_CLOSE(log_area, 101.24, 2.0);
}

// Bilinear subdivision replaces the straight diagonal of a corner-triangle cell
// with N-1 samples on the true bilinear level curve. On the single-peak grid the
// resulting isoband is the four-lobed bilinear region bounded by hyperbolas instead
// of a sharp diamond; its area is the same across subdivide values once every cell
// already sees the curve (the four cells contribute identical shapes by symmetry),
// so we verify (a) subdivide==0 reproduces the linear baseline exactly and
// (b) any subdivide >= 2 converges to the analytical bilinear area within tolerance.
BOOST_AUTO_TEST_CASE(subdivide_peak_bilinear_curve)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour subdivide single-peak bilinear curve]");

  const int nx = 3;
  const int ny = 3;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, 20.0, 20.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      grid.set(i, j, 0.0f);
  grid.set(1, 1, 10.0f);

  Trax::IsobandLimits limits;
  limits.add(1.0f, std::numeric_limits<float>::infinity());

  auto area_for = [&](int n) {
    Trax::Contour c;
    c.interpolation(Trax::InterpolationType::Linear);
    c.subdivide(n);
    auto res = c.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(res.size(), 1u);
    const auto factory = geos::geom::GeometryFactory::create();
    return Trax::to_geos_geom(res[0], factory)->getArea();
  };

  // subdivide == 0 is the linear baseline (straight diagonal diamond, area == 162)
  const double base = area_for(0);
  BOOST_CHECK_CLOSE(base, 162.0, 1.0);

  // subdivide == 1 is a no-op by construction (one sub-segment, zero interior samples).
  BOOST_CHECK_EQUAL(area_for(1), base);

  // Analytical bilinear area per cell: integral over the unit square of
  // [f(u,v) > 1] where f(u,v) = 10 u (1-v)  is 0.9 + 0.1*ln(0.1) = 0.6697.
  // Four cells * 100 world units = 267.88.
  const double bilinear_ref = 4.0 * (0.9 + 0.1 * std::log(0.1)) * 100.0;

  // Densification adds samples that pull the straight line to the hyperbola.
  // Each step should bring the area closer to the analytical bilinear reference.
  const double a2 = area_for(2);
  const double a4 = area_for(4);
  const double a8 = area_for(8);
  const double a10 = area_for(10);

  BOOST_TEST_INFO("subdivide=0  area : " << base);
  BOOST_TEST_INFO("subdivide=2  area : " << a2);
  BOOST_TEST_INFO("subdivide=4  area : " << a4);
  BOOST_TEST_INFO("subdivide=8  area : " << a8);
  BOOST_TEST_INFO("subdivide=10 area : " << a10);
  BOOST_TEST_INFO("bilinear analytical area : " << bilinear_ref);

  // Monotone approach toward the bilinear reference (from below: the piecewise-linear
  // approximation undershoots the true area of the region bounded by the hyperbola).
  BOOST_CHECK_GT(a2, base);
  BOOST_CHECK_GT(a4, a2);
  BOOST_CHECK_GT(a8, a4);
  BOOST_CHECK_GE(a10, a8);
  BOOST_CHECK_LT(a10, bilinear_ref);

  // At subdivide=8 the piecewise-linear approximation is within a couple percent of
  // the analytical bilinear reference; at subdivide=10 even closer.
  BOOST_CHECK_CLOSE(a8, bilinear_ref, 3.0);
  BOOST_CHECK_CLOSE(a10, bilinear_ref, 2.0);
}

// Regression test for a bilinear-subdivision self-intersection (FMI WMS clipping bug).
//
// This 12x12 field is a window of real FMI radar PrecipitationRate data around a
// rain cell. Contouring the 0.2..0.5 isoband with bilinear subdivision >= 4 used to
// emit a self-intersecting (OGC-invalid) polygon: in saddle cells the bilinear level
// curve has an asymptote between the two edge intersections, and stepping the
// dominant parameter linearly across it made an interior sample diverge and clamp
// onto a cell corner, producing a spurious spike. The invalid polygon then made
// downstream rectangle clipping (Fmi::OGR::polyclip) fill the whole map tile.
//
// densify() now falls back to the straight marching-squares segment whenever the
// asymptote lies inside the segment, so every subdivide level stays valid.
BOOST_AUTO_TEST_CASE(subdivide_saddle_stays_valid)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour subdivision keeps saddle isobands valid]");

  // clang-format off
  static const float Z[12][12] = {
    {0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f},
    {0.039f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.000f},
    {0.000f,0.039f,0.000f,0.031f,0.000f,0.000f,0.039f,0.000f,0.000f,0.000f,0.000f,0.000f},
    {0.083f,0.000f,0.077f,0.071f,0.053f,0.097f,0.045f,0.049f,0.000f,0.000f,0.000f,0.000f},
    {0.066f,0.113f,0.121f,0.239f,0.131f,0.206f,0.049f,0.049f,0.017f,0.000f,0.000f,0.000f},
    {0.191f,0.438f,0.278f,0.349f,0.349f,0.164f,0.090f,0.018f,0.000f,0.000f,0.000f,0.000f},
    {0.592f,0.929f,0.741f,0.406f,0.258f,0.131f,0.045f,0.000f,0.000f,0.000f,0.000f,0.000f},
    {0.549f,0.862f,0.376f,0.191f,0.141f,0.061f,0.049f,0.000f,0.000f,0.021f,0.000f,0.036f},
    {0.206f,0.239f,0.152f,0.090f,0.053f,0.000f,0.000f,0.049f,0.020f,0.033f,0.036f,0.045f},
    {0.104f,0.029f,0.000f,0.053f,0.045f,0.036f,0.000f,0.021f,0.036f,0.071f,0.066f,0.042f},
    {0.000f,0.000f,0.000f,0.000f,0.000f,0.045f,0.029f,0.057f,0.121f,0.045f,0.029f,0.018f},
    {0.000f,0.000f,0.000f,0.000f,0.000f,0.000f,0.042f,0.077f,0.036f,0.000f,0.018f,0.000f},
  };
  // clang-format on

  const int nx = 12;
  const int ny = 12;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, static_cast<double>(nx - 1), static_cast<double>(ny - 1));
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      grid.set(i, j, Z[j][i]);

  Trax::IsobandLimits limits;
  limits.add(0.2f, 0.5f);

  for (int n : {0, 1, 2, 3, 4, 6, 8, 10})
  {
    Trax::Contour c;
    c.interpolation(Trax::InterpolationType::Linear);
    c.closed_range(true);
    c.subdivide(n);
    auto result = c.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(result.size(), 1u);
    auto err = validate(result[0]);
    BOOST_TEST_INFO("subdivide=" << n);
    BOOST_CHECK_MESSAGE(err.empty(), "subdivide=" << n << " produced an invalid isoband: " << err);
  }
}

// #define RUN_REALLY_BIG_TESTS 1
#ifdef RUN_REALLY_BIG_TESTS
BOOST_AUTO_TEST_CASE(isoband_4x3)
{
  BOOST_TEST_MESSAGE("+ [Trax::Builder::isoband 4x3]");
  run_file_tests("data/isoband_4x3.txt");
}
#endif

namespace
{
bool all_finite(const std::vector<double>& values)
{
  for (auto v : values)
    if (!std::isfinite(v))
      return false;
  return true;
}
}  // namespace

BOOST_AUTO_TEST_CASE(infinite_values_are_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour infinite grid values are treated as missing]");

  // A 4x4 ramp with one +inf and one -inf value
  const int nx = 4;
  const int ny = 4;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, 30.0, 30.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      grid.set(i, j, static_cast<float>(i + j));
  grid.set(1, 1, std::numeric_limits<float>::infinity());
  grid.set(2, 2, -std::numeric_limits<float>::infinity());

  Trax::IsobandLimits limits;
  limits.add(0.5f, 3.5f);
  limits.add(3.5f, std::numeric_limits<float>::infinity());

  Trax::IsolineValues values;
  values.add(1.5f);
  values.add(4.5f);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Linear);

  for (const auto& geom : contourer.isobands(grid, limits))
    for (const auto& polygon : geom.polygons())
    {
      BOOST_CHECK(all_finite(polygon.exterior().xcoordinates()));
      BOOST_CHECK(all_finite(polygon.exterior().ycoordinates()));
    }

  for (const auto& geom : contourer.isolines(grid, values))
    for (const auto& line : geom.polylines())
    {
      BOOST_CHECK(all_finite(line.xcoordinates()));
      BOOST_CHECK(all_finite(line.ycoordinates()));
    }
}

namespace
{
double ring_area(const Trax::Polyline& ring)
{
  const auto x = ring.xcoordinates();
  const auto y = ring.ycoordinates();
  double sum = 0;
  for (std::size_t i = 0; i + 1 < x.size(); i++)
    sum += x[i] * y[i + 1] - x[i + 1] * y[i];
  return std::abs(sum) / 2;
}

double total_area(const Trax::GeometryCollection& geom)
{
  double sum = 0;
  for (const auto& polygon : geom.polygons())
  {
    sum += ring_area(polygon.exterior());
    for (const auto& hole : polygon.holes())
      sum -= ring_area(hole);
  }
  return sum;
}
}  // namespace

BOOST_AUTO_TEST_CASE(contourer_can_be_reused_with_fewer_levels)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour reused with fewer levels]");

  Trax::TestGrid grid(2, 2, 0.0, 0.0, 10.0, 10.0);
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 2; ++i)
      grid.set(i, j, 35.0F);

  Trax::Contour contourer;

  Trax::IsobandLimits limits4;
  limits4.add(0, 10);
  limits4.add(10, 20);
  limits4.add(20, 30);
  limits4.add(30, 40);
  auto result4 = contourer.isobands(grid, limits4);
  BOOST_REQUIRE_EQUAL(result4.size(), 4U);
  BOOST_CHECK_CLOSE(total_area(result4[3]), 100.0, 1e-6);

  // The level reached in the previous call must not be remembered
  Trax::IsobandLimits limits1;
  limits1.add(0, 100);
  auto result1 = contourer.isobands(grid, limits1);
  BOOST_REQUIRE_EQUAL(result1.size(), 1U);
  BOOST_CHECK_CLOSE(total_area(result1[0]), 100.0, 1e-6);
}

BOOST_AUTO_TEST_CASE(subdivide_10_saddle_with_three_curves)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour maximum subdivision of a three level saddle]");

  // A connected three level saddle has three curved edges: 7 + 3*9 = 34 vertices in a ring
  Trax::TestGrid grid(2, 2, 0.0, 0.0, 10.0, 10.0);
  grid.set(0, 0, 0);
  grid.set(0, 1, 5);
  grid.set(1, 1, 0);
  grid.set(1, 0, 100);

  Trax::IsobandLimits limits;
  limits.add(4, 30);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Linear);
  contourer.subdivide(10);
  auto result = contourer.isobands(grid, limits);
  BOOST_REQUIRE_EQUAL(result.size(), 1U);
  BOOST_REQUIRE_EQUAL(result[0].polygons().size(), 1U);
  BOOST_CHECK_EQUAL(result[0].polygons()[0].exterior().size(), 35U);
}

namespace
{
// A grid whose values cannot be read by the calling thread. The other threads are slow, and
// notice if the contouring call has already ended when they read the grid.
class FailingGrid : public Trax::TestGrid
{
 public:
  FailingGrid(long nx, long ny) : Trax::TestGrid(nx, ny, 0.0, 0.0, 10.0, 10.0) {}

  float operator()(long i, long j) const override
  {
    using namespace std::chrono;

    if (std::this_thread::get_id() == m_caller)
    {
      // Fail once another thread is known to be working (or after 5 seconds)
      for (int n = 0; n < 5000 && m_started == 0; n++)
        std::this_thread::sleep_for(milliseconds(1));
      throw std::runtime_error("Grid value is not available");
    }

    if (!m_slept.exchange(true))
    {
      ++m_started;
      std::this_thread::sleep_for(milliseconds(300));
      ++m_finished;
    }

    if (m_returned)
    {
      m_late_access = true;
      throw std::runtime_error("The contouring call has already ended");
    }

    return Trax::TestGrid::operator()(i, j);
  }

  const std::thread::id m_caller = std::this_thread::get_id();
  mutable std::atomic<bool> m_slept{false};
  mutable std::atomic<int> m_started{0};
  mutable std::atomic<int> m_finished{0};
  std::atomic<bool> m_returned{false};
  mutable std::atomic<bool> m_late_access{false};
};

// Returns true if the grid was read after the contouring call had ended
template <typename Contouring>
bool grid_used_after_failure(FailingGrid& grid, const Contouring& contouring)
{
  Trax::Contour::set_worker_threads(2);
  BOOST_CHECK_THROW(contouring(), std::exception);
  grid.m_returned = true;

  // Let a possibly still running thread finish before the grid is destroyed
  for (int n = 0; n < 5000 && grid.m_finished < grid.m_started; n++)
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  std::this_thread::sleep_for(std::chrono::milliseconds(100));
  Trax::Contour::set_worker_threads(0);

  BOOST_CHECK_EQUAL(grid.m_started.load(), 1);  // another thread did take part
  return grid.m_late_access;
}
}  // namespace

BOOST_AUTO_TEST_CASE(threads_are_finished_when_contouring_fails)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour a failure waits for the other threads]");

  Trax::IsobandLimits limits;
  limits.add(0, 10);

  Trax::IsolineValues values;
  values.add(5);

  Trax::Contour contourer;
  contourer.threads(2);

  {
    FailingGrid grid(3, 3);
    BOOST_CHECK(!grid_used_after_failure(grid, [&]() { contourer.isobands(grid, limits); }));
  }
  {
    FailingGrid grid(3, 3);
    BOOST_CHECK(!grid_used_after_failure(grid, [&]() { contourer.isolines(grid, values); }));
  }
}

BOOST_AUTO_TEST_CASE(closed_range_is_the_same_with_threads)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour a closed range has the same upper limit with threads]");

  // The grid value is the next float above the upper limit of the last isoband. A closed
  // range includes the limit but nothing above it, hence the isoband is empty. The limit used
  // to be raised twice when contouring with threads, which made the value belong to the isoband.
  const float hi = 100;
  const float value = std::nextafter(hi, 200.0F);

  Trax::TestGrid grid(4, 4, 0.0, 0.0, 3.0, 3.0);
  for (int j = 0; j < 4; j++)
    for (int i = 0; i < 4; i++)
      grid.set(i, j, value);

  Trax::IsobandLimits limits;
  limits.add(90, hi);

  std::string single;
  std::string threaded;
  {
    Trax::Contour contourer;
    contourer.closed_range(true);
    auto result = contourer.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(result.size(), 1U);
    single = result[0].wkt();
  }
  {
    Trax::Contour::set_worker_threads(2);
    Trax::Contour contourer;
    contourer.closed_range(true);
    contourer.threads(2);
    auto result = contourer.isobands(grid, limits);
    Trax::Contour::set_worker_threads(0);
    BOOST_REQUIRE_EQUAL(result.size(), 1U);
    threaded = result[0].wkt();
  }

  BOOST_CHECK_EQUAL(single, "GEOMETRYCOLLECTION EMPTY");
  BOOST_CHECK_EQUAL(threaded, single);
}

BOOST_AUTO_TEST_CASE(saddle_with_three_levels_leaves_no_gap)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour three level saddles]");

  // bottom left, top left, top right, bottom right
  const float cells[2][4] = {{0, 5, 0, 100},      // saddle at the lower limit, center above the band
                             {11, 5, 11, -100}};  // saddle at the upper limit, center below the band

  // All four rotations of both cells
  for (const auto& z : cells)
    for (int rot = 0; rot < 4; rot++)
  {
    Trax::TestGrid grid(2, 2, 0.0, 0.0, 10.0, 10.0);
    grid.set(0, 0, z[rot % 4]);
    grid.set(0, 1, z[(rot + 1) % 4]);
    grid.set(1, 1, z[(rot + 2) % 4]);
    grid.set(1, 0, z[(rot + 3) % 4]);

    Trax::IsobandLimits limits;
    limits.add(-std::numeric_limits<float>::infinity(), 4);
    limits.add(4, 10);
    limits.add(10, std::numeric_limits<float>::infinity());

    Trax::Contour contourer;
    contourer.interpolation(Trax::InterpolationType::Linear);
    auto result = contourer.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(result.size(), 3U);

    // The bands must cover the cell exactly once
    const double area = total_area(result[0]) + total_area(result[1]) + total_area(result[2]);
    BOOST_CHECK_MESSAGE(std::abs(area - 100) < 1e-6,
                        "Rotation " << rot << ": bands cover area " << area << " of 100:\n"
                                            << result[0].wkt() << "\n"
                                            << result[1].wkt() << "\n"
                                            << result[2].wkt());
  }
}

BOOST_AUTO_TEST_CASE(missing_corner_and_corner_at_lower_limit)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour triangle with a corner at the lower limit]");

  // top left 5, top right 3, bottom left missing, bottom right 1
  Trax::TestGrid grid(2, 2, 0.0, 0.0, 10.0, 10.0);
  grid.set(0, 1, 5);
  grid.set(1, 1, 3);
  grid.set(0, 0, std::numeric_limits<float>::quiet_NaN());
  grid.set(1, 0, 1);

  Trax::IsobandLimits limits;
  limits.add(3, 10);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Linear);
  auto result = contourer.isobands(grid, limits);
  BOOST_REQUIRE_EQUAL(result.size(), 1U);
  BOOST_CHECK_EQUAL(result[0].wkt(), "POLYGON ((0 10,10 10,5 5,0 10))");
}

BOOST_AUTO_TEST_CASE(duplicate_levels_get_their_own_results)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour duplicate isovalues and limits]");

  Trax::TestGrid grid(2, 2, 0.0, 0.0, 10.0, 10.0);
  grid.set(0, 0, 0);
  grid.set(0, 1, 0);
  grid.set(1, 1, 20);
  grid.set(1, 0, 20);

  Trax::IsolineValues values;
  values.add(10);
  values.add(10);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Linear);
  auto lines = contourer.isolines(grid, values);
  BOOST_REQUIRE_EQUAL(lines.size(), 2U);
  BOOST_CHECK(!lines[0].empty());
  BOOST_CHECK_EQUAL(lines[0].wkt(), lines[1].wkt());

  Trax::IsobandLimits limits;
  limits.add(5, 15);
  limits.add(5, 15);
  auto bands = contourer.isobands(grid, limits);
  BOOST_REQUIRE_EQUAL(bands.size(), 2U);
  BOOST_CHECK(!bands[0].empty());
  BOOST_CHECK_EQUAL(bands[0].wkt(), bands[1].wkt());
}

BOOST_AUTO_TEST_CASE(nested_isobands)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour an isoband containing later isobands is not skipped]");

  // Columns 150, 150, 35, 35: when the isobands are sorted by their lower limits, the upper
  // limits 100, 20, 40 are not in ascending order.
  Trax::TestGrid grid(4, 2, 0.0, 0.0, 30.0, 10.0);
  for (int j = 0; j < 2; ++j)
  {
    grid.set(0, j, 150.0f);
    grid.set(1, j, 150.0f);
    grid.set(2, j, 35.0f);
    grid.set(3, j, 35.0f);
  }

  Trax::IsobandLimits limits;
  limits.add(0.0f, 100.0f);
  limits.add(10.0f, 20.0f);
  limits.add(30.0f, 40.0f);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Linear);
  auto result = contourer.isobands(grid, limits);

  // The same isobands one by one

  Trax::GeometryCollections expected;
  for (const auto& range : {std::make_pair(0.0f, 100.0f),
                            std::make_pair(10.0f, 20.0f),
                            std::make_pair(30.0f, 40.0f)})
  {
    Trax::IsobandLimits single;
    single.add(range.first, range.second);
    Trax::Contour single_contourer;
    single_contourer.interpolation(Trax::InterpolationType::Linear);
    expected.push_back(single_contourer.isobands(grid, single).at(0));
  }

  BOOST_REQUIRE_EQUAL(result.size(), 3U);
  BOOST_CHECK(!expected[0].empty());
  for (auto i = 0UL; i < result.size(); i++)
    BOOST_CHECK_EQUAL(result[i].wkt(), expected[i].wkt());
}

BOOST_AUTO_TEST_CASE(logarithmic_values_without_logarithm_are_missing)
{
  BOOST_TEST_MESSAGE("+ [Trax::Contour values <= -1 are missing in logarithmic interpolation]");

  // log1p is -inf for -1 and NaN for values below it
  const int nx = 4;
  const int ny = 4;
  Trax::TestGrid grid(nx, ny, 0.0, 0.0, 30.0, 30.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      grid.set(i, j, 10.0F);
  grid.set(1, 1, -2.0F);
  grid.set(2, 2, -1.0F);

  Trax::IsobandLimits limits;
  limits.add(0.0F, 5.0F);
  limits.add(5.0F, 20.0F);

  Trax::IsolineValues values;
  values.add(5.0F);

  Trax::Contour contourer;
  contourer.interpolation(Trax::InterpolationType::Logarithmic);

  for (const auto& geom : contourer.isobands(grid, limits))
    for (const auto& polygon : geom.polygons())
    {
      BOOST_CHECK(all_finite(polygon.exterior().xcoordinates()));
      BOOST_CHECK(all_finite(polygon.exterior().ycoordinates()));
      for (const auto& hole : polygon.holes())
      {
        BOOST_CHECK(all_finite(hole.xcoordinates()));
        BOOST_CHECK(all_finite(hole.ycoordinates()));
      }
    }

  for (const auto& geom : contourer.isolines(grid, values))
    for (const auto& line : geom.polylines())
    {
      BOOST_CHECK(all_finite(line.xcoordinates()));
      BOOST_CHECK(all_finite(line.ycoordinates()));
    }

  // The result is the same as with missing values in the grid

  Trax::TestGrid missing_grid(nx, ny, 0.0, 0.0, 30.0, 30.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      missing_grid.set(i, j, 10.0F);
  missing_grid.set(1, 1, std::numeric_limits<float>::quiet_NaN());
  missing_grid.set(2, 2, std::numeric_limits<float>::quiet_NaN());

  const auto bands = contourer.isobands(grid, limits);
  const auto missing_bands = contourer.isobands(missing_grid, limits);
  BOOST_REQUIRE_EQUAL(bands.size(), missing_bands.size());
  for (auto i = 0UL; i < bands.size(); i++)
    BOOST_CHECK_EQUAL(bands[i].wkt(), missing_bands[i].wkt());
  BOOST_CHECK(!bands[1].empty());
}

BOOST_AUTO_TEST_CASE(subdivision_at_exact_corners_terminates)
{
  // Reduced from a short-shell exception and a loop in parallel ring tracing.
  // The maximum is reached only along edges and at isolated points.
  const float fields[][9] = {{1, 1, 0, 1, 0, 0, 0, 0, 0},
                             {5, 5, -0.5F, 5, 1.5F, 5, 5, 5, 5}};
  Trax::Contour::set_worker_threads(3);
  struct ResetPool
  {
    ~ResetPool() { Trax::Contour::set_worker_threads(0); }
  } reset;

  for (const auto& z : fields)
  {
    Trax::TestGrid grid(3, 3, 0, 0, 2, 2);
    for (int i = 0; i < 9; ++i)
      grid.set(i % 3, i / 3, z[i]);
    Trax::IsobandLimits limits;
    limits.add(z[0], z[0] + 1);
    limits.add(-1, z[0]);
    for (int n : {2, 3, 10})
    {
      std::string serial;
      for (int threads : {1, 4})
      {
        Trax::Contour c;
        c.threads(threads);
        c.strict(true);
        c.validate(true);
        c.subdivide(n);
        auto result = c.isobands(grid, limits);
        BOOST_REQUIRE_EQUAL(result.size(), 2U);
        BOOST_CHECK(result[0].empty());
        BOOST_CHECK_CLOSE(total_area(result[1]), 4.0, 1e-6);
        if (threads == 1)
          serial = result[1].wkt();
        else
          BOOST_CHECK_EQUAL(result[1].wkt(), serial);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(subdivision_samples_do_not_hide_row_matches)
{
  // A backward row search must look past the synthetic interior columns.
  Trax::TestGrid grid(3, 3, 0, 0, 2, 2);
  for (int i = 0; i < 9; ++i)
    grid.set(i % 3, i / 3, 0.5F);
  // Mask just the upper-right cell. With all four cells valid, the
  // next match moves the search hint and hides the original failure.
  grid.set(2, 2, NAN, NAN);
  grid.set(1, 0, 6.5F);
  grid.set(1, 1, 1.5F);
  Trax::IsobandLimits limits;
  limits.add(1, 2);
  Trax::Contour c;
  c.subdivide(2);
  c.strict(true);
  c.validate(true);
  auto result = c.isobands(grid, limits);
  BOOST_REQUIRE_EQUAL(result[0].polygons().size(), 1U);
  BOOST_CHECK(validate(result[0]).empty());
}

BOOST_AUTO_TEST_CASE(subdivided_bands_share_the_same_boundary)
{
  Trax::TestGrid grid(2, 2, 0, 0, 1, 1);
  Trax::IsobandLimits limits;
  limits.add(-2, 3);
  limits.add(3, 4);
  limits.add(4, 6);
  for (float opposite : {4.0F, 5.0F})
  {
    grid.set(0, 0, -1.0F);
    grid.set(0, 1, 4.0F);
    grid.set(1, 1, 4.0F);
    grid.set(1, 0, opposite);
    Trax::Contour c;
    c.subdivide(3);
    c.strict(true);
    c.validate(true);
    auto result = c.isobands(grid, limits);
    BOOST_CHECK_CLOSE(total_area(result[0]) + total_area(result[1]) + total_area(result[2]),
                      1.0, 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(repeated_hole_tests_in_a_large_concave_shell)
{
  // Both shell boxes enclose all three holes. Only the outer shell contains
  // the last one. The second test ray passes through a 32-edge block boundary.
  Trax::Polyline inner;
  auto add = [&](int x, int y)
  {
    inner.append(Trax::Vertex(x, y, Trax::VertexType::Corner, x, y, false));
  };
  for (int y = 0; y <= 160; ++y)
    add(0, y);
  for (int x = 1; x <= 80; ++x)
    add(x, 160);
  for (int y = 159; y >= 80; --y)
    add(80, y);
  for (int x = 81; x <= 160; ++x)
    add(x, 80);
  for (int y = 79; y >= 0; --y)
    add(160, y);
  for (int x = 159; x >= 0; --x)
    add(x, 0);
  inner.update_bbox();
  Trax::Polylines shells{{-1, -1, -1, 161, 161, 161, 161, -1, -1, -1}, inner};
  Trax::Holes holes{{5, 5, 7, 5, 7, 7, 5, 5},
                    {20, 128, 22, 128, 22, 130, 20, 128},
                    {100, 100, 102, 100, 102, 102, 100, 100}};
  Trax::Polygons copied, moved;
  auto other = holes;
  Trax::build_polygons(copied, shells, holes);
  BOOST_REQUIRE_EQUAL(shells.back().size(), inner.size());
  Trax::build_polygons(moved, std::move(shells), other);
  for (const auto* result : {&copied, &moved})
  {
    BOOST_REQUIRE_EQUAL(result->size(), 2U);
    BOOST_CHECK_EQUAL(result->front().holes().size(), 1U);
    BOOST_CHECK_EQUAL(result->back().holes().size(), 2U);
  }
  BOOST_CHECK_EQUAL(copied.front().wkt(), moved.front().wkt());
  BOOST_CHECK_EQUAL(copied.back().wkt(), moved.back().wkt());
}

BOOST_AUTO_TEST_CASE(collapsed_holes_are_not_promoted_to_shells)
{
  Trax::Polygons polygons;
  Trax::Polylines shells;
  Trax::Holes holes{{0, 0, 1, 0, 0, 0}, {0, 0, 1, 0, 0, 1, 0, 0}};
  Trax::build_polygons(polygons, shells, holes);
  BOOST_REQUIRE_EQUAL(polygons.size(), 1U);
  BOOST_CHECK_EQUAL(polygons.front().exterior().size(), 4U);
}

BOOST_AUTO_TEST_CASE(subdivision_does_not_inflate_a_corner_hit)
{
  // Both intersections land on the same corner. Check before ring assembly,
  // which can otherwise hide the zero-area cell by dropping its shell.
  const Trax::Cell cell({0, 0, 1}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}, 0, 0);
  Trax::JointMerger merger;
  Trax::CellBuilder::isoband_linear(merger, cell, Trax::Range(1, 2), 3);
  BOOST_CHECK_EQUAL(merger.pool().size(), 0U);
}

BOOST_AUTO_TEST_CASE(subdivision_does_not_inflate_a_threshold_edge)
{
  // Only the bottom edge meets the lower limit. Unequal top corners make
  // the bilinear coefficient nonzero, but there is no area to contour.
  const Trax::Cell cell({0, 0, 1}, {0, 1, 0}, {1, 1, 0.5F}, {1, 0, 1}, 0, 0);
  Trax::JointMerger merger;
  Trax::CellBuilder::isoband_linear(merger, cell, Trax::Range(1, 2), 3);
  BOOST_CHECK_EQUAL(merger.pool().size(), 0U);
}

BOOST_AUTO_TEST_CASE(exhausted_junction_cannot_close_a_ring)
{
  // Both outgoing edges at C are consumed. Following C -> A again would
  // fabricate a triangle. This finite graph tests the cycle guard directly.
  for (bool strict : {false, true})
  {
    Trax::JointPool pool;
    auto corner = [&](int x, int y) {
      return pool.create(Trax::Vertex(x, y, Trax::VertexType::Corner, x, y, false));
    };
    auto* a = corner(0, 0);
    auto* b = corner(0, 1);
    auto* c = corner(1, 0);
    auto* alt = corner(1, 0);
    a->next = b;
    b->next = c;
    c->next = a;
    a->set_prev(c);
    b->set_prev(a);
    c->set_prev(b);
    alt->set_prev(alt->next = alt);
    c->set_alt(alt);
    alt->set_alt(c);
    c->mark_used();
    alt->mark_used();
    Trax::Polylines shells;
    Trax::Holes holes;
    if (strict)
      BOOST_CHECK_THROW(Trax::build_rings(shells, holes, pool, strict), std::exception);
    else
      BOOST_CHECK_NO_THROW(Trax::build_rings(shells, holes, pool, strict));
    BOOST_CHECK(shells.empty());
    BOOST_CHECK(holes.empty());
  }
}

BOOST_AUTO_TEST_CASE(bulk_rows_match_scalar_grid)
{
  struct Scalar : Trax::TestGrid
  {
    Scalar() : TestGrid(97, 81, 300000, 6100000, 360000, 6200000)
    {
      for (long j = 0; j < 81; ++j)
        for (long i = 0; i < 97; ++i)
          set(i, j, float((i + 2 * j) % 17 - 2));
      set(7, 9, std::numeric_limits<float>::infinity());
      set(9, 8, -std::numeric_limits<float>::infinity());
      set(20, 33, std::numeric_limits<float>::quiet_NaN());
    }
    std::array<long, 4> bbox() const override { return {3, 5, 90, 75}; }
  } scalar;
  struct Bulk : Scalar, Trax::GridRows
  {
    mutable std::atomic<int> reads{0};
    mutable std::atomic<int> declines{0};
    bool read_row(long i, long j, std::size_t n, Trax::GridPoint* out) const override
    {
      if (i != 3 || n != 89 || j < 5 || j > 76)
        throw std::logic_error("Incorrect grid row span");
      if (j % 5 == 0)
      {
        ++declines;
        out[0] = {0, 0, 0};
        return false;
      }
      ++reads;
      for (std::size_t k = 0; k < n; ++k)
        out[k] = {x(i + k, j), y(i + k, j), get(i + k, j)};
      return true;
    }
  } bulk;
  Trax::IsolineValues lines;
  lines.add({1.5f, 4.f, 8.f});
  Trax::IsobandLimits bands;
  bands.add(1.5f, 4.f);
  bands.add(4.f, 8.f);
  for (auto mode : {Trax::InterpolationType::Linear, Trax::InterpolationType::Midpoint,
                    Trax::InterpolationType::Logarithmic})
    for (bool band : {false, true})
    {
      auto encode = [&](const Trax::Grid& grid)
      {
        Trax::Contour c;
        c.interpolation(mode);
        auto result = band ? c.isobands(grid, bands) : c.isolines(grid, lines);
        std::ostringstream bytes;
        for (auto& geometry : result)
          geometry.wkb(bytes);
        return bytes.str();
      };
      bulk.reads = bulk.declines = 0;
      const auto expected = encode(scalar);
      // Midpoint interpolation only generates isobands.
      BOOST_REQUIRE_EQUAL(expected.empty(), !band && mode == Trax::InterpolationType::Midpoint);
      BOOST_CHECK(encode(bulk) == expected);
      BOOST_CHECK_GT(bulk.reads.load(), 0);
      BOOST_CHECK_GT(bulk.declines.load(), 0);
    }
}

BOOST_AUTO_TEST_CASE(shifted_isoband_strips)
{
  // Cropped physical columns 2..13 include a duplicate wrap point. Start at
  // column 7 and skip cell 6, so the two passes form one continuous grid.
  struct Shifted : Trax::TestGrid
  {
    Shifted() : TestGrid(16, 9, 0, 0, 15, 8) {}
    std::size_t shift() const override { return 7; }
    std::array<long, 4> bbox() const override { return {2, 0, 12, 7}; }
    bool valid(long i, long j) const override
    {
      if (i == 6)
        throw std::logic_error("Accessed the discontinuity between shifted columns");
      return TestGrid::valid(i, j);
    }
  } shifted;
  Trax::TestGrid flat(11, 9, 0, 0, 10, 8);
  Trax::IsobandLimits levels;
  levels.add(0, 1);
  levels.add(1, 2);
  for (int pattern = 0; pattern < 2; ++pattern)
  {
    for (long j = 0; j < 9; ++j)
      for (long i = 2; i <= 13; ++i)
      {
        const long x = (i - 7 + 11) % 11;
        float z = 0.5f;
        if (pattern && j >= 2 && j <= 6 && x >= 3 && x <= 8)
          z = 1.5f;
        if (pattern && x == 6 && j == 4)
          z = std::numeric_limits<float>::quiet_NaN();
        shifted.set(i, j, double(x), double(j));
        shifted.set(i, j, z);
        flat.set(x, j, z);
      }
    auto encode = [&](const Trax::Grid& grid)
    {
      Trax::Contour contour;
      std::vector<std::string> bytes;
      for (const auto& geometry : contour.isobands(grid, levels))
      {
        std::ostringstream stream;
        geometry.wkb(stream);
        bytes.push_back(stream.str());
      }
      return bytes;
    };
    const auto expected = encode(flat);
    BOOST_REQUIRE(!expected.front().empty());
    BOOST_CHECK(encode(shifted) == expected);
  }
}

BOOST_AUTO_TEST_CASE(full_isoband_strips_match_individual_cells)
{
  struct MaskedGrid : Trax::TestGrid
  {
    MaskedGrid() : TestGrid(15, 8, 0, 0, 14, 7) {}
    bool valid(long i, long j) const override { return !(i == 5 && j >= 2 && j <= 4); }
  } grid;

  // Include exact lower limits, mixed cells, and a strip restarting after a mask.
  for (long j = 0; j < 8; ++j)
    for (long i = 0; i < 15; ++i)
      grid.set(i, j, (i < 9 ? 0.0f : 1.0f) + ((i + j) % 3 == 0 ? 0.5f : 0.0f));
  grid.set(12, 3, std::numeric_limits<float>::quiet_NaN());

  Trax::IsobandLimits levels;
  levels.add(0, 1);
  levels.add(1, 2);
  auto encode = [&](const Trax::IsobandLimits& limits)
  {
    Trax::Contour contour;
    std::vector<std::string> bytes;
    for (const auto& geometry : contour.isobands(grid, limits))
    {
      std::ostringstream stream;
      geometry.wkb(stream);
      bytes.push_back(stream.str());
    }
    return bytes;
  };
  const auto strips = encode(levels);
  // Overlapping ranges force ordinary per-cell construction for the same two bands.
  levels.add(1, 2);
  const auto cells = encode(levels);
  BOOST_REQUIRE_EQUAL(strips.size(), 2U);
  BOOST_REQUIRE_EQUAL(cells.size(), 3U);
  BOOST_CHECK(strips[0] == cells[0]);
  BOOST_CHECK(strips[1] == cells[1]);
}

BOOST_AUTO_TEST_CASE(isoline_skips_inactive_runs_but_checks_crossings)
{
  struct MaskedGrid : Trax::TestGrid
  {
    MaskedGrid() : TestGrid(32, 5, 0, 0, 31, 4) {}
    mutable int checks = 0;
    bool valid(long i, long) const override
    {
      ++checks;
      return i != 11;  // Mask the first crossing after a long inactive run.
    }
  } grid;
  for (long j = 0; j < 5; ++j)
    for (long i = 0; i < 32; ++i)
      grid.set(i, j, i == 21 ? 1.0f : (i >= 12 && i < 21 ? 1.5f : 0.5f));

  Trax::IsolineValues levels;
  levels.add(0);
  levels.add(1);
  levels.add(2);
  Trax::Contour contour;
  contour.threads(1);
  const auto lines = contour.isolines(grid, levels);
  BOOST_REQUIRE_EQUAL(lines.size(), 3U);
  BOOST_CHECK(lines[0].empty());
  BOOST_CHECK(!lines[1].empty());
  BOOST_CHECK(lines[2].empty());
  BOOST_CHECK_LT(grid.checks, 31 * 4);

  // The intervals outside a single level are open-ended. The exact hit must survive.
  Trax::IsolineValues single;
  single.add(1);
  Trax::Contour reference;
  reference.threads(1);
  const auto expected = reference.isolines(grid, single);
  BOOST_CHECK_EQUAL(lines[1].wkt(), expected[0].wkt());
}

BOOST_AUTO_TEST_CASE(isoline_skips_runs_outside_all_levels)
{
  struct CountingGrid : Trax::TestGrid
  {
    CountingGrid() : TestGrid(32, 5, 0, 0, 31, 4) {}
    mutable int checks = 0;
    bool valid(long, long) const override
    {
      ++checks;
      return true;
    }
  } grid;
  // Below the level on the left, above it on the right, with an exact hit and a missing value.
  for (long j = 0; j < 5; ++j)
    for (long i = 0; i < 32; ++i)
      grid.set(i, j, i == 24 ? 1.0f : (i < 16 ? 0.5f : 1.5f));
  grid.set(5, 2, std::numeric_limits<float>::quiet_NaN());

  Trax::IsolineValues single;
  single.add(1);
  Trax::Contour contour;
  contour.threads(1);
  const auto line = contour.isolines(grid, single);
  BOOST_REQUIRE_EQUAL(line.size(), 1U);
  BOOST_CHECK(!line[0].empty());
  BOOST_CHECK_LT(grid.checks, 31 * 4 / 2);

  // Finite neighbouring levels which are never reached must not change the result
  Trax::IsolineValues levels;
  levels.add(0);
  levels.add(1);
  levels.add(2);
  Trax::Contour reference;
  reference.threads(1);
  BOOST_CHECK_EQUAL(line[0].wkt(), reference.isolines(grid, levels)[1].wkt());
}

BOOST_AUTO_TEST_CASE(isoband_skips_runs_outside_all_bands)
{
  struct CountingGrid : Trax::TestGrid
  {
    CountingGrid() : TestGrid(40, 5, 0, 0, 39, 4) {}
    mutable int checks = 0;
    bool valid(long, long) const override
    {
      ++checks;
      return true;
    }
  } grid;
  // Below, inside, between and above the bands, with exact lower and upper limits.
  for (long j = 0; j < 5; ++j)
    for (long i = 0; i < 40; ++i)
    {
      float z = 6.0f;
      if (i < 10)
        z = 0.5f;
      else if (i < 14)
        z = (i == 10 ? 1.0f : 1.5f);
      else if (i < 24)
        z = (i == 14 ? 2.0f : 3.0f);
      else if (i < 27)
        z = 4.5f;
      else if (i == 27)
        z = 5.0f;
      grid.set(i, j, z);
    }
  grid.set(5, 2, std::numeric_limits<float>::quiet_NaN());

  Trax::IsobandLimits limits;
  limits.add(1, 2);
  limits.add(4, 5);
  Trax::Contour contour;
  contour.threads(1);
  const auto bands = contour.isobands(grid, limits);
  BOOST_REQUIRE_EQUAL(bands.size(), 2U);
  BOOST_CHECK(!bands[0].empty());
  BOOST_CHECK(!bands[1].empty());
  BOOST_CHECK_LT(grid.checks, 39 * 4 / 2);

  // Overlapping ranges force ordinary per-cell construction for the same two bands
  limits.add(4, 5);
  const auto cells = contour.isobands(grid, limits);
  BOOST_CHECK_EQUAL(bands[0].wkt(), cells[0].wkt());
  BOOST_CHECK_EQUAL(bands[1].wkt(), cells[1].wkt());
}

BOOST_AUTO_TEST_CASE(logarithmic_subdivision_at_shared_upper_corner)
{
  // Three cells meet at the maximum. The missing left point and masked
  // upper-right cell leave two polygons touching only at the peak.
  Trax::TestGrid grid(3, 3, 0, 0, 2, 2);
  const float values[] = {0.5F, 0.5F, -0.5F, NAN, 5, 0.5F, 0.5F, 0.5F, 0.5F};
  for (int i = 0; i < 9; ++i)
    grid.set(i % 3, i / 3, values[i]);
  grid.set(2, 2, NAN, NAN);

  auto contour = [&](float hi, int subdivisions)
  {
    Trax::IsobandLimits limits;
    limits.add(4, hi);
    Trax::Contour c;
    c.interpolation(Trax::InterpolationType::Logarithmic);
    c.subdivide(subdivisions);
    c.strict(true);
    const auto result = c.isobands(grid, limits);
    BOOST_REQUIRE_EQUAL(result.size(), 1U);
    BOOST_CHECK_EQUAL(result.front().polygons().size(), 2U);
    BOOST_CHECK(validate(result.front()).empty());
    return result.front().wkt();
  };
  // Raising the upper bound above the isolated peak cannot change the
  // polygon boundary. In particular there is no upper arc to subdivide.
  for (int n : {5, 2, 10})
  {
    const auto expected = contour(6, n);
    BOOST_CHECK_EQUAL(contour(5, n), expected);
  }
}

BOOST_AUTO_TEST_CASE(cell_range_with_one_missing_corner)
{
  // Every remaining triangle spans the threshold. In particular a NaN in
  // the first position must not hide the finite extrema from the level search.
  Trax::Contour c;
  c.threads(1);
  c.strict(true);
  Trax::IsolineValues lines;
  lines.add(0.5F);
  Trax::IsobandLimits bands;
  bands.add(0, 0.5F);
  bands.add(0.5F, 1);
  for (int corner = 0; corner < 4; ++corner)
  {
    Trax::TestGrid grid(2, 2, 0, 0, 1, 1);
    grid.set(1, 0, 1);
    grid.set(0, 1, 1);
    grid.set(corner % 2, corner / 2, NAN);
    BOOST_CHECK(!c.isolines(grid, lines).front().empty());
    const auto result = c.isobands(grid, bands);
    BOOST_REQUIRE_EQUAL(result.size(), 2);
    BOOST_CHECK(!result[0].empty());
    BOOST_CHECK(!result[1].empty());
  }
}

BOOST_AUTO_TEST_CASE(skip_fully_missing_cell_runs)
{
  struct Grid : Trax::TestGrid
  {
    Grid() : TestGrid(15, 5, 0, 0, 14, 4) {}
    mutable int missing_checks = 0;
    bool valid(long i, long) const override
    {
      if (i < 5 || i >= 9)
        ++missing_checks;
      return true;
    }
  } grid;

  // The only finite columns are 6..8. Keep the partially missing cells at
  // both ends and compare the ordinary contours with the finite strip.
  Trax::TestGrid strip(3, 5, 6, 0, 8, 4);
  for (int j = 0; j < 5; ++j)
    for (int i = 0; i < 15; ++i)
    {
      grid.set(i, j, i >= 6 && i <= 8 ? float(i - 6) : NAN);
      if (i >= 6 && i <= 8)
        strip.set(i - 6, j, float(i - 6));
    }

  Trax::Contour c;
  c.threads(1);
  c.strict(true);
  Trax::IsolineValues lines;
  lines.add(0.5F);
  Trax::IsobandLimits bands;
  bands.add(0.5F, 1.5F);
  const auto line = c.isolines(grid, lines);
  BOOST_CHECK_EQUAL(grid.missing_checks, 0);
  BOOST_CHECK_EQUAL(line.front().wkt(), c.isolines(strip, lines).front().wkt());
  grid.missing_checks = 0;
  const auto band = c.isobands(grid, bands);
  BOOST_CHECK_EQUAL(grid.missing_checks, 0);
  BOOST_CHECK_EQUAL(band.front().wkt(), c.isobands(strip, bands).front().wkt());

  // A request for missing values must still consult the mask in those runs.
  Trax::IsobandLimits missing;
  missing.add(NAN, NAN);
  c.isobands(grid, missing);
  BOOST_CHECK_GT(grid.missing_checks, 0);
}

BOOST_AUTO_TEST_CASE(largest_first_level_dispatch)
{
  using Tasks = std::vector<std::function<void()>>;
  const std::vector<Trax::detail::LevelWork> work{{0, 1}, {1, 0}, {2, 30}, {3, 30}, {4, 4}};
  const auto caller = std::this_thread::get_id();
  std::vector<int> serial;
  Tasks tasks;
  for (int i = 0; i < 5; ++i)
    tasks.emplace_back([&, i] { serial.push_back(i); });
  Trax::detail::run_bands(tasks, work);
  BOOST_CHECK((serial == std::vector<int>{0, 1, 2, 3, 4}));

  // One worker makes dispatch order observable without relying on timings.
  Trax::Contour::set_worker_threads(1);
  struct ResetPool
  {
    ~ResetPool() { Trax::Contour::set_worker_threads(0); }
  } reset;

  int owner = -1;
  std::vector<int> queued;
  auto dispatch = [&](const std::vector<Trax::detail::LevelWork>& order) {
    owner = -1;
    queued.clear();
    tasks.clear();
    for (int i = 0; i < 5; ++i)
      tasks.emplace_back([&, i] {
        if (std::this_thread::get_id() == caller)
          owner = i;
        else
          queued.push_back(i);
      });
    Trax::detail::run_bands(tasks, order);
  };

  dispatch(work);
  BOOST_CHECK_EQUAL(owner, 2);
  BOOST_CHECK((queued == std::vector<int>{3, 4, 0, 1}));
  dispatch({});  // Row processing retains its original order.
  BOOST_CHECK_EQUAL(owner, 0);
  BOOST_CHECK((queued == std::vector<int>{1, 2, 3, 4}));
}

BOOST_AUTO_TEST_CASE(level_failures_follow_original_order)
{
  Trax::Contour::set_worker_threads(2);
  struct ResetPool
  {
    ~ResetPool() { Trax::Contour::set_worker_threads(0); }
  } reset;

  // Level 2 runs on the caller. An earlier failing worker takes precedence,
  // but a later failing worker must not override the caller's exception.
  for (int first : {1, 2})
  {
    std::atomic<int> completed{0};
    std::vector<std::function<void()>> tasks;
    for (int i = 0; i < 4; ++i)
      tasks.emplace_back([&, i] {
        ++completed;
        if (i >= first)
          throw std::runtime_error(std::to_string(i));
      });

    const std::vector<Trax::detail::LevelWork> work{{0, 0}, {1, 1}, {2, 30}, {3, 20}};
    BOOST_CHECK_EXCEPTION(Trax::detail::run_bands(tasks, work), std::runtime_error,
                          [first](const std::runtime_error& e) {
                            return e.what() == std::to_string(first);
                          });
    BOOST_CHECK_EQUAL(completed.load(), 4);
  }
}
