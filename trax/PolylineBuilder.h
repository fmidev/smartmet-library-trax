#pragma once

#include "Polyline.h"
#include "Vertex.h"

namespace Trax
{
// Share the per-vertex operations with ring tracing without exposing the
// internal Vertex definition in the installed Polyline header.
struct PolylineBuilder
{
  static bool closed(const Polyline& line)
  {
    return line.size() >= 3 && line.xbegin() == line.xend() && line.ybegin() == line.yend();
  }

  [[gnu::always_inline]] static void append(Polyline& line, const Vertex& vertex)
  {
    auto& points = line.m_points;
    if (points.empty())
      points.reserve(8);
    else if (points.back().x == vertex.x && points.back().y == vertex.y)
      return;

    points.emplace_back(vertex.x, vertex.y, vertex.ghost);
  }
};
}  // namespace Trax
