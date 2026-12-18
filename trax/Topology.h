#pragma once

#include "Polygon.h"
#include "Polyline.h"
#include <vector>

namespace Trax
{
class JointPool;

// A point at which a row of the grid has collapsed, such as a pole of a latlon grid in a polar
// map. The ring of an isoband may pass through it several times via different vertices.
struct Pinch
{
  double x;
  double y;
};

using Pinches = std::vector<Pinch>;

void build_rings(Polylines& shells, Holes& holes, JointPool& joints, bool strict);

// Build rings from several band pools at once. The joint graph spans all pools (linked by
// join_boundary); pools are scanned in order so seed-joint visit order matches the
// single-threaded bottom-to-top order, keeping output identical. The rings are split at the
// pinches to separate the holes touching the exterior there.
void build_rings(Polylines& shells,
                 Holes& holes,
                 const std::vector<JointPool*>& pools,
                 bool strict,
                 const Pinches& pinches = {});

void build_polygons(Polygons& polygons, Polylines& shells, Holes& holes);

// Callers that no longer need the shells can transfer their point buffers.
void build_polygons(Polygons& polygons, Polylines&& shells, Holes& holes);

}  // namespace Trax
