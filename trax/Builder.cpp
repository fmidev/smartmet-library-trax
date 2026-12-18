#include "Builder.h"
#include "Polygon.h"
#include "Polyline.h"
#include "Topology.h"
#include <macgyver/Exception.h>
#include <list>
#include <string>
#include <utility>

namespace Trax
{
class JointPool;

namespace
{
void remove_ghosts(Polylines& rings, Polylines& lines)
{
  for (auto it = rings.begin(), end = rings.end(); it != end;)
  {
    if (!it->has_ghosts())
      ++it;
    else
    {
      it->remove_ghosts(lines);
      it = rings.erase(it);
    }
  }
}

}  // namespace

Builder::Builder(Builder&& other) noexcept
    : m_geom(std::move(other.m_geom)), m_merger(std::move(other.m_merger))
{
}

Builder::Builder(std::size_t /* width */, std::size_t /* height */) {}

void Builder::finish_isolines(const std::vector<JointPool*>& pools, bool strict)
{
  try
  {
    Polylines shells;
    Holes holes;
    build_rings(shells, holes, pools, strict);

    // We do not build multipolygons out of the shells and holes since
    // the algorithm does not guarantee there will not be nested shells
    // which in turn could break geometry algorithms.

    Polylines lines;
    remove_ghosts(shells, lines);
    remove_ghosts(holes, lines);

    for (auto&& shell : shells)
      m_geom.add(std::move(shell));
    for (auto&& hole : holes)
      m_geom.add(std::move(hole));
    for (auto&& line : lines)
      m_geom.add(std::move(line));
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Failed to finish isolines");
  }
}

void Builder::finish_isolines(bool strict)
{
  finish_isolines(std::vector<JointPool*>{&m_merger.pool()}, strict);
}

void Builder::finish_isobands(const std::vector<JointPool*>& pools,
                              bool strict,
                              const Pinches& pinches)
{
  try
  {
    Polylines shells;
    Holes holes;
    build_rings(shells, holes, pools, strict, pinches);

    Polygons polygons;
    build_polygons(polygons, std::move(shells), holes);

    for (auto&& poly : polygons)
      m_geom.add(std::move(poly));
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Failed to finish isobands");
  }
}

void Builder::finish_isobands(bool strict, const Pinches& pinches)
{
  finish_isobands(std::vector<JointPool*>{&m_merger.pool()}, strict, pinches);
}

void Builder::finish_row()
{
  m_merger.merge_row();
}

GeometryCollection Builder::result()
{
  return std::move(m_geom);
}

}  // namespace Trax
