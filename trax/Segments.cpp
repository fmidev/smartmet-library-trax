#include "Segments.h"
#include "Builder.h"
#include "CellBuilder.h"
#include <macgyver/Cancellation.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
namespace Trax
{
// Switch a level to the reference builder once, preserving its row boundaries.
// After the switch all later cells stream directly to that builder.
void SegmentBatch::flush(float level, long until)
{
  if (streaming)
    return;
  long row = firstRow;
  for (const Cell& c : cells)
  {
    while (row < c.j)
    {
      Fmi::check_cancelled();
      builder->finish_row();
      ++row;
    }
    CellBuilder::isoline_linear(builder->merger(), c, level, 0);
  }
  while (row < until)
  {
    builder->finish_row();
    ++row;
  }
  std::vector<Cell>().swap(cells);
  streaming = true;
}

namespace
{
constexpr int none = -1;
struct Node
{
  double x, y;
  int next = none;
  int owner = none;
  bool incoming = false;
  bool seen = false;
};
struct EdgeSlot
{
  int row = -1;
  int node = none;
};

// Preserve the original order of arithmetic, including float subtraction.
int crossing(std::vector<Node>& nodes, const GridPoint& a, const GridPoint& b, float level)
{
  const bool reverse = a.x < b.x || (a.x == b.x && a.y < b.y);
  const auto& p = reverse ? b : a;
  const auto& q = reverse ? a : b;
  const double s = (static_cast<double>(level) - p.z) / (q.z - p.z);
  const double x = p.x + s * (q.x - p.x), y = p.y + s * (q.y - p.y);
  if (!(s > 0 && s < 1) || !std::isfinite(x) || !std::isfinite(y) || (x == p.x && y == p.y) ||
      (x == q.x && y == q.y))
    return none;
  nodes.push_back({x, y});
  return static_cast<int>(nodes.size() - 1);
}

// Replay only the active cells. Keep row-band boundaries for the original
// topology code, including its allocation and line ordering conventions.
GeometryCollection replay(const std::vector<SegmentBatch*>& batches, float level, bool strict)
{
  std::vector<JointPool*> pools;
  Builder* previous = nullptr;
  for (auto* batch : batches)
  {
    batch->flush(level, static_cast<long>(batch->lastRow) + 1);
    auto& builder = *batch->builder;
    pools.push_back(&builder.merger().pool());
    if (previous)
      join_boundary(previous->merger(), builder.merger());
    previous = &builder;
  }
  auto& first = *batches.front()->builder;
  first.finish_isolines(pools, strict);
  return first.result();
}
// The reference order of multiple open chains depends on the temporary
// perimeter around the high side. Only touching cells can share that
// perimeter. Group active cells into 8-connected components (conservative
// even when two cells share only a low corner) and replay the components
// containing open chains. Disjoint closed curves need no temporary rings.
GeometryCollection order_open(const std::vector<SegmentBatch*>& batches,
                              const std::vector<Node>& nodes,
                              size_t count,
                              float level,
                              bool strict)
{
  struct Run
  {
    int left, right, row, parent;
    bool open;
  };
  std::vector<Run> runs;
  std::vector<int> owners;
  owners.reserve(count);
  auto root = [&](int k)
  {
    while (runs[k].parent != k)
    {
      runs[k].parent = runs[runs[k].parent].parent;
      k = runs[k].parent;
    }
    return k;
  };
  for (auto* batch : batches)
    for (auto& cell : batch->cells)
    {
      if (runs.empty() || runs.back().row != cell.j || runs.back().right + 1 != cell.i)
        runs.push_back({cell.i, cell.i, cell.j, static_cast<int>(runs.size()), false});
      else
        runs.back().right = cell.i;
      owners.push_back(static_cast<int>(runs.size() - 1));
    }
  size_t prev = 0;
  for (size_t i = 0; i < runs.size(); ++i)
  {
    const auto& r = runs[i];
    while (prev < i && (runs[prev].row < r.row - 1 ||
                        (runs[prev].row == r.row - 1 && runs[prev].right < r.left - 1)))
      ++prev;
    for (size_t j = prev; j < i && runs[j].row == r.row - 1 && runs[j].left <= r.right + 1; ++j)
      runs[root(j)].parent = root(i);
  }
  for (const auto& n : nodes)
    if (!n.incoming)
      runs[root(owners[n.owner])].open = true;
  size_t pos = 0;
  for (auto* batch : batches)
  {
    size_t dst = 0;
    for (auto& c : batch->cells)
    {
      if (runs[root(owners[pos++])].open)
      {
        if (&batch->cells[dst] != &c)
          batch->cells[dst] = c;
        ++dst;
      }
    }
    batch->cells.erase(batch->cells.begin() + dst, batch->cells.end());
  }
  return replay(batches, level, strict);
}
}  // namespace

// The adaptive tracer and scratch reuse (1b6eea4) cut serial time by 23.9%
// on 144 synthetic peaks but cost 1.5% on the smooth test vs 1d549a5.
GeometryCollection trace_segments(
    const std::vector<SegmentBatch*>& batches, float level, long first, long width, bool strict)
{
  size_t count = 0;
  for (auto* b : batches)
  {
    if (b->streaming)
      return replay(batches, level, strict);
    count += b->cells.size();
  }
  if (!count)
    return {};
  if (count > static_cast<size_t>(std::numeric_limits<int>::max() / 4))
    return replay(batches, level, strict);
  std::vector<Node> nodes;
  nodes.reserve(count + std::min(count, static_cast<size_t>(width)));
  std::vector<EdgeSlot> horizontal(width);
  int right = none, row = 0, col = 0;
  size_t processed = 0;
  for (const auto* batch : batches)
    for (const auto& c : batch->cells)
    {
      if ((processed++ & 4095) == 0)
        Fmi::check_cancelled();
      const GridPoint* p[] = {&c.p1, &c.p2, &c.p3, &c.p4};
      const int mask = (c.p1.z > level) | ((c.p2.z > level) << 1) | ((c.p3.z > level) << 2) |
                       ((c.p4.z > level) << 3);
      int edges[4] = {none, none, none, none};
      int src = none, dst = none;
      auto& slot = horizontal[c.i - first];
      // Walk the perimeter clockwise. A high-to-low transition starts
      // a directed segment, leaving values above the level on the right.
      // A split lower-left/upper-right saddle emits the lower triangle
      // first, then its upper triangle starts on the right, not the top.
      const bool split = mask == 5 && (c.p1.z + c.p2.z + c.p3.z + c.p4.z) / 4 < level;
      constexpr int order[] = {0, 3, 2, 1};
      for (int k = 0; k < 4; ++k)
      {
        const int e = split ? order[k] : k;
        const int other = (e + 1) % 4;
        if (((mask >> e) & 1) == ((mask >> other) & 1))
          continue;
        int id = none;
        if (e == 0 && row == c.j && col + 1 == c.i)
          id = right;
        if (e == 3 && slot.row == c.j)
          id = slot.node;
        if (id == none)
        {
          id = crossing(nodes, *p[e], *p[other], level);
          if (id != none)
            nodes[id].owner = static_cast<int>(processed - 1);
        }
        if (id == none)
          return replay(batches, level, strict);
        edges[e] = id;
        if (mask & (1 << e))
          src = id;
        else
          dst = id;
      }
      slot = {c.j + 1, edges[1]};
      right = edges[2];
      row = c.j;
      col = c.i;
      auto connect = [&](int a, int b)
      {
        if (a == none || b == none || nodes[a].next != none || nodes[b].incoming)
          return false;
        nodes[a].next = b;
        nodes[b].incoming = true;
        return true;
      };
      if (mask == 5 || mask == 10)
      {
        bool high = (c.p1.z + c.p2.z + c.p3.z + c.p4.z) / 4 >= level;
        for (int e = 0; e < 4; ++e)
          if ((mask & (1 << e)) && !connect(edges[e], edges[(e + (high ? 1 : 3)) % 4]))
            return replay(batches, level, strict);
      }
      else if (!connect(src, dst))
        return replay(batches, level, strict);
    }
  // Trace closed loops in crossing allocation order. Mark all open paths
  // first so none of their interior vertices becomes a loop seed.
  int start = none;
  int starts = 0;
  for (size_t i = 0; i < nodes.size(); ++i)
    if (!nodes[i].incoming)
    {
      start = static_cast<int>(i);
      ++starts;
    }
  if (starts > 1)
    for (auto& n : nodes)
      if (!n.incoming)
        for (Node* p = &n; p != nullptr; p = p->next == none ? nullptr : &nodes[p->next])
          p->seen = true;

  auto follow = [&](int seed)
  {
    Polyline line;
    int i = seed;
    while (i != none && !nodes[i].seen)
    {
      auto& n = nodes[i];
      if ((processed++ & 4095) == 0)
        Fmi::check_cancelled();
      n.seen = true;
      line.append(Vertex(0, 0, VertexType::Horizontal_lo, n.x, n.y, false));
      i = n.next;
    }
    if (i == seed)
      line.append(Vertex(0, 0, VertexType::Horizontal_lo, nodes[i].x, nodes[i].y, false));
    return line;
  };
  Polyline open;
  if (starts == 1)
  {
    open = follow(start);
    if (open.size() < 2 || open.closed())
      return replay(batches, level, strict);
  }
  GeometryCollection result;
  Polylines holes;
  for (size_t i = 0; i < nodes.size(); ++i)
    if (!nodes[i].seen)
    {
      auto line = follow(static_cast<int>(i));
      if (!line.closed() || line.size() < 4)
        return replay(batches, level, strict);
      line.update_bbox();
      if (line.clockwise())
        result.add(std::move(line));
      else
        holes.emplace_back(std::move(line));
    }
  for (auto& h : holes)
    result.add(std::move(h));
  if (starts == 1)
    result.add(std::move(open));
  else if (starts > 1)
  {
    auto ordered = order_open(batches, nodes, count, level, strict);
    for (const auto& line : ordered.polylines())
      if (!line.closed())
        result.add(Polyline(line));
  }
  return result;
}
}  // namespace Trax
