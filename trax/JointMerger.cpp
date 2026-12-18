#include "JointMerger.h"
#include "Joint.h"
#include "VertexType.h"
#include <algorithm>

#if 0
#include <fmt/format.h>
#include <iostream>
#endif

namespace Trax
{
namespace
{
// Find match for joint from the end of the current row
Joint* find_match(const Joint& vertex,
                  const JointPool::iterator& begin,
                  const JointPool::iterator& end)
{
  auto it = end;

  while (it != begin)
  {
    --it;
    auto* j = *it;

    if (j->matches(vertex) && !j->used())
      return j;
  }
  return nullptr;
}

// Find match for joint from the previous row near hinted position in range
JointPool::iterator find_match(const Joint& vertex,
                               const JointPool::iterator& hint,
                               const JointPool::iterator& begin,
                               const JointPool::iterator& end)
{
  // Search forward first
  for (auto it = hint; it != end; ++it)
  {
    auto* j = *it;
    if (j->matches(vertex) && !j->used())
      return it;
    if (j->column > vertex.column + 1)
      break;
  }

  // Search backward next
  for (auto it = hint; it != begin;)
  {
    --it;
    auto* j = *it;
    if (j->matches(vertex) && !j->used())
      return it;
    // Subdivision samples have sentinel columns, outside the sorted grid.
    // They cannot bound the search for a matching edge in this cell.
    if (!is_interior(j->type()) && j->column + 1 < vertex.column)
      break;
  }

  return end;
}

void remove_alt(Joint* joint)
{
  if (joint->alt() == nullptr)
    return;

  // Find element pointing to joint

  auto* j = joint;
  while (j->alt() != joint)
  {
    j = j->alt();
  }

  // Remove joint from the middle
  j->set_alt(joint->alt());
  joint->set_alt(nullptr);

  // Check if we're down to one last joint
  if (j->alt() == j)
    j->set_alt(nullptr);  // no alternatives left
}

// See if two joints belong to the same path of alternatives. This is true
// if the the match is found in the ring for the given joint.
bool is_alt_merged(const Joint* match, Joint* joint)
{
  auto* j = joint;
  while (j->alt() != match)  // terminate search if the match is found
  {
    j = j->alt();
    if (j == joint)  // terminate search when the ring has been traversed
      return false;
  }
  return true;
}

// Find an edge to cancel if any
Joint* find_cancellation(Joint* joint, Joint* match)
{
  const auto& vertex = *joint->next;

  // Quick handling of an immediate match
  if (vertex.matches(*match->prev()))
    return match;

  // Search other alternates if there are any
  if (match->alt() == nullptr)
    return nullptr;

  // search circular ring for alternative whose prev vertex matches the next vertex for joint
  auto* j = match;
  while ((j = j->alt()) != match)
    if (vertex.matches(*j->prev()))
      return j;

  return nullptr;
}

// Merge alternatives
void add_alt(Joint* match, Joint* joint)
{
  // std::cout << "\tadd alt match=" << match << " joint=" << joint << "\n";
  // Add alternative path for match
  if (match->alt() == nullptr && joint->alt() == nullptr)
  {
    // std::cout << "Alt 1\n";
    joint->set_alt(match);  // start new chain
    match->set_alt(joint);
  }
  else if (match->alt() == nullptr)
  {
    // std::cout << "Alt 2\n";
    match->set_alt(joint->alt());  // insert match to chain joint is in
    joint->set_alt(match);
  }
  else if (joint->alt() == nullptr)
  {
    // std::cout << "Alt 3\n";
    joint->set_alt(match->alt());  // insert joint to chain match is in
    match->set_alt(joint);
  }
  else if (!is_alt_merged(match, joint))
  {
    // std::cout << "Alt 4\n";
    auto* tmp = joint->alt();
    joint->set_alt(match->alt());
    match->set_alt(tmp);
  }
  else
  {
    // std::cout << "No alt added\n";
  }
}

void cancel_edge(Joint* joint, Joint* j)
{
  // std::cout << "\t\tcanceling\n";
  // Cancel the edge
  auto* prev1 = joint->prev();
  auto* next1 = joint->next;
  auto* prev2 = j->prev();
  prev1->next = j;
  prev2->next = next1->next;
  next1->next->set_prev(j->prev());  // note the order of these 2 rows
  j->set_prev(joint->prev());
  next1->mark_used();
  joint->mark_used();

  // Update chain of alternatives to skip deleted joints
  // std::cout << "Removing alt from " << joint << "\n";
  // std::cout << "Removing alt from " << next1 << "\n";
  remove_alt(joint);
  remove_alt(next1);
}

// Match is the previously inserted one, joint the one to be merged
void merge_joint(Joint* joint, Joint* match)
{
  // Find out if there is a match for the edge to the next vertex in the duplicates
  // listed for the match which could be cancelled. If not, we must add a new duplicate.

  Joint* j = find_cancellation(joint, match);
  if (j == nullptr)
  {
#if 0
    std::cout << "Adding ALT\n";
#endif
    add_alt(match, joint);
  }
  else
  {
#if 0
    std::cout << "Cancelling edge\n";
#endif
    cancel_edge(joint, j);
  }
}

}  // namespace

JointMerger::JointMerger(JointMerger&& other) noexcept
    : m_cache(std::move(other.m_cache)),
      m_side(other.m_side),
      m_previous_right(other.m_previous_right),
      m_pool(std::move(other.m_pool)),
      m_row_start(other.m_row_start),
      m_row_end(other.m_row_end),
      m_bottom_start(other.m_bottom_start),
      m_bottom_end(other.m_bottom_end),
      m_cache_complete(other.m_cache_complete),
      m_bottom_captured(other.m_bottom_captured),
      m_cell_merge_end(other.m_cell_merge_end),
      m_maxrow(other.m_maxrow)

{
}

// Merge vertices from a grid cell to the end of the row. Note that we do not
// create joints if there is an edge to be cancelled, since creating Joints to
// memory buffers is quite slow compared to the other parts of contouring.
// Note that CellBuilder guarantees that the possible edge to be cancelled
// is defined by the first two vertices. If there are no matches for both,
// we proceed normally and possibly even create one duplicate vertex if
// just one vertex matches.

void JointMerger::merge_cell(const Vertices& vertices)
{
  if (vertices.size() <= 2)  // safety check
    return;

  // Find matches for the first two vertices from the previous cell on this row.
  // In the common case the vertices are on the shared left edge, j2->next is j1
  // in the previous cell's ring, and we can break early for speed. However, near
  // the poles of global grids projected coordinates may be nearly degenerate,
  // causing accidental vertex matches from non-adjacent edges (e.g. triangle
  // cases where a missing corner shifts vertices[0..1] to the top edge instead
  // of the left edge). The j2->next==j1 check validates that the matched pair
  // actually forms a consecutive shared edge before accepting the early exit.

  Joint* j1 = nullptr;
  Joint* j2 = nullptr;

  for (auto it = m_last_cell_start, end = m_last_cell_end; it != end; ++it)
  {
    auto* j = *it;
    if (j->matches(vertices[0]))
    {
      j1 = j;
      if (j2 && j2->next == j1)
        break;
    }
    else if (j->matches(vertices[1]))
    {
      j2 = j;
      if (j1 && j2->next == j1)
        break;
    }
  }

#if 0
  if (m_last_cell_start != m_last_cell_end)
  {
    std::cout << "Merging cell vertices\n";
    for (auto i = 0UL; i < vertices.size(); i++)
      std::cout << fmt::format("{},{} --> ", vertices[i].x, vertices[i].y);
    std::cout << "\n";
  }
#endif

  // Direct merge is valid only when j2->next==j1, meaning they form a consecutive
  // edge in the previous cell's ring that can be replaced with the new vertices.
  // If the scan found accidental matches (degenerate polar coordinates), fall
  // through to the safer indirect merge instead.

  const bool splice = j1 && j2 && j2->next == j1;
  const std::size_t offset = splice ? 2 : 0;
  const auto count = vertices.size() - offset;
  if (auto* first = m_pool.reserve_run(count))
  {
    auto* last = first + count - 1;
    auto link = [&](std::size_t n) {
      auto* back = splice ? j2 : last;
      for (std::size_t i = 0; i + 1 < n; ++i)
      {
        auto* joint = first + i;
        new (joint) Joint(vertices[offset + i], back, joint + 1);
        back = joint;
      }
      new (last) Joint(vertices[offset + n - 1], back, splice ? j1 : first);
    };
    switch (count)
    {
      case 1: link(1); break;
      case 2: link(2); break;
      case 3: link(3); break;
      case 4: link(4); break;
      default: link(count); break;
    }
    if (splice)
    {
      j2->next = first;
      j1->set_prev(last);
    }
  }
  else
  {
    // First allocation or a ring spanning two blocks.
    first = m_pool.create_impl(vertices[offset]);
    auto* last = first;
    for (auto i = offset + 1; i < vertices.size(); ++i)
    {
      auto* joint = m_pool.create_impl(vertices[i]);
      last->next = joint;
      joint->set_prev(last);
      last = joint;
    }
    auto* back = splice ? j2 : last;
    auto* forward = splice ? j1 : first;
    back->next = first;
    first->set_prev(back);
    last->next = forward;
    forward->set_prev(last);
  }
  if (splice || m_last_cell_start == m_cell_merge_end)
    m_cell_merge_end = m_pool.end();
  else
    merge_cell();
}

// Merge elements to earlier ones on the same row. New vertices may only
// merge with the adjacent cell earlier on the same row.
void JointMerger::merge_cell()
{
  bool empty_merge = (m_last_cell_start == m_cell_merge_end);
#if 0
  std::cout << fmt::format("Joints before cell merge:\n {}\n", to_string(m_pool));
#endif

  if (!empty_merge)
  {
    for (auto it = m_cell_merge_end, end = m_pool.end(); it != end; ++it)
    {
      auto* joint = *it;
      const auto& vertex = *joint;

      // Only corners and verticals at the left edge can merge.
      // Interior densification samples never participate in cross-cell merging.
      const auto type = vertex.type();
      if (!joint->used() && type != VertexType::Horizontal_lo &&
          type != VertexType::Horizontal_hi && type != VertexType::Interior)
      {
#if 0
        std::cout << fmt::format("\tSearching for {},{} from range {}..{}\n",
                                 vertex.x,
                                 vertex.y,
                                 reinterpret_cast<void*>(*m_last_cell_start),
                                 reinterpret_cast<void*>(*m_cell_merge_end));
#endif
        auto* vertex_match = find_match(vertex, m_last_cell_start, m_cell_merge_end);
        if (vertex_match != nullptr)
        {
          merge_joint(joint, vertex_match);
#if 0
          std::cout << "      after joint " << vertex.x << "," << vertex.y << ":\n"
                    << to_string(m_pool) << "\n";
#endif
        }
      }
    }
  }

  m_cell_merge_end = m_pool.end();

#if 0
  std::cout << "Joints now:\n" << to_string(m_pool) << "\n";
#endif
}

// Merge new row of elements to the previous one. The assumption is that only
// vertices on the shared horizontal border may merge, and that adjacent cells
// are very likely to occur on both rows, and can be skipped quickly when not.
// In fact, when there is a match, it is very likely that there is a whole
// sequence of matches that can be handled immediately without resorting to
// separate find calls for the vertices.

void JointMerger::merge_row()
{
  // no need to search for matches if the previous row was empty
  const bool prev_row_empty = (m_row_start == m_row_end);

#if 0
  if (!prev_row_empty)
  {
    std::cout << "\n\n\n\nJoints before merging a new row:\n" << to_string(m_pool) << "\n";
    std::cout << fmt::format("\trange {}..{}\n",
                             reinterpret_cast<void*>(*m_row_start),
                             reinterpret_cast<void*>(*m_row_end));
  }
#endif

  // Only vertices with row == m_maxrow (current value!) have a chance of being merged
  // Only corner and horizontal vertices can be on the bottom row, verticals can be discarded

  auto new_maxrow = m_maxrow;  // calculate new maxrow from the merge (usually just +1)

  auto hint = m_row_start;  // we expect matches to begin at the start of the rows

  // Block sizes double, so block_size + pos is a continuous, strictly
  // increasing identifier, including when a row straddles two blocks.
  const auto end = m_pool.end();
  const auto first = m_row_start.block_size + m_row_start.pos;
  const auto stop = m_row_end.block_size + m_row_end.pos;
  constexpr std::uint32_t collision = 1U << 31;
  // On 66 projected SmartMet fields vs fc0ad4c, this avoided 56.7% of
  // isoline and 19.5% of isoband fallback searches. The repeat benchmark
  // saved 1.25% and 0.68% of isoline time with one and four threads.
  // PaddedGrid isolines averaged 0.67% less time across 12 four-thread
  // rounds against two identical controls. Band timings were near neutral.
  // A stale slot proves absence only if the previous row was fully indexed.
  // Keep the ordered search for live collisions and incomplete rows.
  const auto negative_limit = m_cache_complete ? first : 0;
  if (!m_cache && m_row_end != end)
    m_cache = std::make_unique<std::uint32_t[]>(slots);
  const unsigned read = m_side;
  m_side ^= slots / 2;
  const unsigned write = m_side;
  constexpr unsigned mask = slots / 2 - 1;
  for (auto it = m_row_end; it != end; ++it)
  {
    auto* joint = *it;
    const auto& vertex = *joint;
    new_maxrow = std::max(new_maxrow, vertex.row);
    const auto type = vertex.type();
    if (joint->used() || type == VertexType::Vertical_lo || type == VertexType::Vertical_hi ||
        type == VertexType::Interior)
      continue;

    // A hit requires an exact vertex match. Keys sharing a slot in one row
    // are ambiguous and use the original ordered search instead.
    const auto key = (static_cast<unsigned>(vertex.column) +
                      static_cast<unsigned>(type) * 157U) & mask;
    if (vertex.row > m_maxrow)
    {
      const auto id = it.block_size + it.pos;
      if (id < collision)
      {
        auto& slot = m_cache[write + key];
        slot = static_cast<std::uint32_t>(id) | ((slot & ~collision) >= stop ? collision : 0U);
      }
    }
    else if (!prev_row_empty && vertex.row == m_maxrow)
    {
      const auto id = m_cache[read + key];
      if ((id & ~collision) < negative_limit)
        continue;
      if (id >= first && id < stop && id < collision &&
          id - m_row_start.block_size < m_row_start.block_size)
      {
        auto match = m_row_start;
        match.pos = id - match.block_size;
        auto* candidate = *match;
        if (candidate->matches(vertex) && !candidate->used())
        {
          merge_joint(joint, candidate);
          hint = match;
          continue;
        }
      }
      auto match = find_match(vertex, hint, m_row_start, m_row_end);
      if (match != m_row_end)
      {
        merge_joint(joint, *match);
        hint = match;
      }
    }
  }

  // New finished row
  m_row_start = m_row_end;
  m_row_end = m_pool.end();

  // Only rows above the old maximum were cached. If the maximum did
  // not advance, some potential matches were looked up instead of stored.
  // The exclusive end also bounds all IDs below the collision bit.
  m_cache_complete = new_maxrow > m_maxrow && end.block_size + end.pos <= collision;
  m_maxrow = new_maxrow;

  // The first finished row is this band's bottom boundary: the joints on the band's lowest
  // data-row, which a parallel join must later stitch onto the band below. Capture it once;
  // later rows advance m_row_start past it. (For a single-row band bottom == top == this row.)
  if (!m_bottom_captured)
  {
    m_bottom_start = m_row_start;
    m_bottom_end = m_row_end;
    m_bottom_captured = true;
  }

  // No cell yet on the next row to be processed
  m_last_cell_start = m_pool.end();
  m_last_cell_end = m_pool.end();
  m_cell_merge_end = m_pool.end();

#if 0
  std::cout << "Joints after row merge:\n" << to_string(m_pool) << "\n";
  std::cout << "Finished row = " << *m_row_start << " ... " << *m_row_end << "\n";
  std::cout << "--------------------------------------------------------------\n";
#endif
}

// Stitch two adjacent bands along their shared data-row. `lower`'s top boundary row and
// `upper`'s bottom boundary row are the same data-row, each computed independently by its
// band; this is exactly the situation one merge_row resolves, applied across the two pools.
void join_boundary(JointMerger& lower, JointMerger& upper)
{
  auto lower_top = lower.top_row();        // shared data-row, joints in lower's pool
  auto upper_bottom = upper.bottom_row();  // same data-row, joints in upper's pool

  const auto begin = lower_top.first;
  const auto end = lower_top.second;
  if (begin == end)
    return;  // lower's top row is empty: nothing to stitch onto

  auto hint = begin;
  for (auto it = upper_bottom.first; it != upper_bottom.second; ++it)
  {
    auto* joint = *it;
    const auto& vertex = *joint;

    // Same gate as merge_row, minus the explicit row check. The only data-row shared between
    // lower's top row and upper's bottom row is the boundary row itself, and find_match
    // compares the full vertex (column,row,type) -- so only genuine boundary duplicates can
    // match. Vertices internal to a band were already marked used by its own merge_row, and
    // vertical / densification vertices never lie on a horizontal boundary.
    if (!joint->used() && !is_vertical(vertex.type()) && !is_interior(vertex.type()))
    {
      auto match_iter = find_match(vertex, hint, begin, end);
      if (match_iter != end)
      {
        merge_joint(joint, *match_iter);
        hint = match_iter;
      }
    }
  }
}

}  // namespace Trax
