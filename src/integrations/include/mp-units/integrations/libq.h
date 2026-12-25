// The MIT License (MIT)
//
// Copyright (c) 2018 Mateusz Pusz
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.


#pragma once

// Integration with libq (https://github.com/PeterNeiss/libq).
//
// `q::id<"[0..500] 1/1000">` is a number that states its range and its step in its type, and each
// operator returns the type of its exact result. This header makes it a representation type:
//
// - `operator*(id, UnitMagnitude)` scales a value exactly. The result has a type of its own, so
//   12.5 km in metres is an integer in [0, 500000] and nothing can overflow or be truncated.
// - `representation_range_traits` tells the framework that the type follows the value, and gives it
//   the offsets between point origins (273.15 K) as constants of the same family of types.
// - `representation_values` offers `zero()` and `one()` where the range holds them.
//
// The whole header is inert unless libq is actually available, so it is always safe to include.

#if __has_include(<q/id.hpp>)

#include <mp-units/framework/customization_points.h>
#include <mp-units/framework/unit_magnitude.h>
#include <q/id.hpp>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

namespace mp_units::detail {

// The factor `M` as a constant of libq. Only a rational factor has one, with a numerator and a denominator
// that fit `std::intmax_t`.
template<auto M>
concept LibqFactor = is_rational(M) && try_get_value<std::intmax_t>(numerator(M)).has_value() &&
                     try_get_value<std::intmax_t>(denominator(M)).has_value();

template<auto M>
  requires LibqFactor<M>
constexpr q::grid_number libq_factor =
  q::grid_number(get_value<std::intmax_t>(numerator(M))) / q::grid_number(get_value<std::intmax_t>(denominator(M)));

}  // namespace mp_units::detail

namespace q {

// called by mp-units during a unit conversion, with the conversion factor
template<key K, mp_units::UnitMagnitude M>
  requires mp_units::detail::LibqFactor<M{}>
[[nodiscard]] constexpr auto operator*(const id<K>& value, M)
{
  return value * std::cw<mp_units::detail::libq_factor<M{}>>;
}

}  // namespace q

template<q::key K>
struct mp_units::representation_range_traits<q::id<K>> {
  template<std::intmax_t Value>
  static constexpr auto constant = q::id<q::key{q::grid{q::grid_number(Value)}}>{std::cw<Value>};
};

template<q::key K>
struct mp_units::representation_values<q::id<K>> {
  [[nodiscard]] static constexpr q::id<K> min() { return std::numeric_limits<q::id<K>>::lowest(); }
  [[nodiscard]] static constexpr q::id<K> max() { return std::numeric_limits<q::id<K>>::max(); }

  [[nodiscard]] static constexpr q::id<K> zero()
    requires std::constructible_from<q::id<K>, std::constant_wrapper<0>>
  {
    return q::id<K>{std::cw<0>};
  }

  [[nodiscard]] static constexpr q::id<K> one()
    requires std::constructible_from<q::id<K>, std::constant_wrapper<1>>
  {
    return q::id<K>{std::cw<1>};
  }
};

#endif  // __has_include(<q/id.hpp>)
