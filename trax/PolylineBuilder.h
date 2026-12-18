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

  // Forcing this inline (20ca66a) saved 1.35% of serial isoline time and
  // 0.59% of band time on 240 projected SmartMet cases per mode.
  [[gnu::always_inline]] static void append(Polyline& line, const Vertex& vertex)
  {
    auto& points = line.m_points;
    // Eight points (e8d040e) reduced mean peak RSS by 6% serially and 18%
    // with four threads. Pacific Mercator wave bands initially took 6.4%
    // longer with four threads, before shifted strips were introduced.
    if (points.empty())
      points.reserve(8);
    else if (points.back().x == vertex.x && points.back().y == vertex.y)
      return;

    points.emplace_back(vertex.x, vertex.y, vertex.ghost);
  }
};
}  // namespace Trax
