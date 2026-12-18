#pragma once

#include "Vertex.h"

namespace Trax
{
// 48 instead of 56 bytes on x86-64 (-14.3%). Ring traversal needs only
// the first 32 bytes. Keep next untagged on the serial pointer chase.
// Stable, eight-byte-aligned pool addresses leave three low bits per link.
// The first tagged layout cost 1.51% on serial lines. With batched linking,
// short runs and the continuation check, 12 paired rounds vs 8c260ee on
// 66 projected SmartMet fields saved 0.37/1.09% on lines and 1.18/1.08%
// on bands (1/4 threads). Mean peak process RSS fell 3.95-6.49%.
struct alignas(8) Joint
{
  explicit Joint(const Vertex& v, Joint* back = nullptr, Joint* forward = nullptr)
      : next(forward),
        x(v.x),
        y(v.y),
        alternate(v.ghost ? ghost_bit : 0),
        previous(reinterpret_cast<std::uintptr_t>(back) | static_cast<std::uintptr_t>(v.type)),
        column(v.column),
        row(v.row)
  {
  }
  Joint() = default;

  Joint* next = nullptr;
  double x = 0;
  double y = 0;

 private:
  static constexpr std::uintptr_t used_bit = 2, ghost_bit = 1, flags = 3, types = 7;
  static_assert(static_cast<unsigned>(VertexType::Interior) <= types);
  std::uintptr_t alternate = 0;
  std::uintptr_t previous = 0;

 public:
  std::int32_t column = 0;
  std::int32_t row = 0;

  // Both ghost states of an unused joint without alternatives fit in [0,1].
  bool simple_continuation() const { return alternate <= ghost_bit; }
  bool used() const { return alternate & used_bit; }
  void mark_used() { alternate |= used_bit; }
  bool ghost() const { return alternate & ghost_bit; }
  VertexType type() const { return static_cast<VertexType>(previous & types); }
  Joint* prev() const { return reinterpret_cast<Joint*>(previous & ~types); }
  Joint* alt() const { return reinterpret_cast<Joint*>(alternate & ~flags); }
  void set_prev(Joint* p) { previous = reinterpret_cast<std::uintptr_t>(p) | (previous & types); }
  void set_alt(Joint* p) { alternate = reinterpret_cast<std::uintptr_t>(p) | (alternate & flags); }
  bool matches(const Joint& v) const
  {
    return column == v.column && row == v.row && type() == v.type();
  }
  bool matches(const Vertex& v) const
  {
    return column == v.column && row == v.row && type() == v.type;
  }
};
}  // namespace Trax
