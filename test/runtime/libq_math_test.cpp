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

// The functions of an angle for a quantity that holds a libq number. The reference is `long double`, which has 11
// bits more than the finest result here needs, and the exact values where there are some.

#include <catch2/catch_test_macros.hpp>
#include <mp-units/core.h>
#include <mp-units/integrations/libq_math.h>
#include <mp-units/systems/si.h>
#include <q/id.hpp>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <numbers>

using namespace mp_units;
using namespace mp_units::si::unit_symbols;

namespace {

template<q::key K>
using num = q::id<K>;

template<typename T>
[[nodiscard]] T at(std::int64_t count)
{
  const auto made = T::try_make(num<"[-1000000000..1000000000]">::try_make(count).value());
  REQUIRE(made.has_value());
  return *made;
}

// `value` is the multiple of `1/Steps` nearest to `exact`
template<std::int64_t Steps, typename T>
[[nodiscard]] bool nearest(const T& value, long double exact)
{
  return value * std::cw<Steps> == std::llroundl(exact * Steps);
}

constexpr long double half_turn = std::numbers::pi_v<long double>;
inline constexpr auto turn = mag<2> * mp_units::pi * si::radian;

using sine = num<"[-1..1] 1/1000000000 round_half_away">;
using degrees = quantity<deg, num<"[-180..180] 1/1000000 round_half_away">>;

// the library's own `value_cast` has no result for these, and this one asks for a number type of libq
template<auto U, typename Rep, typename Q>
concept castable = requires(const Q& qty) { value_cast<U, Rep>(qty); };
static_assert(castable<rad, num<"[0..7] 1/1000 round_half_away">, quantity<deg, num<"[0..360]">>>);
static_assert(!castable<rad, double, quantity<deg, num<"[0..360]">>>);
static_assert(!castable<m, num<"[0..7] 1/1000 round_half_away">, quantity<deg, num<"[0..360]">>>);

}  // namespace

TEST_CASE("libq sine, cosine and tangent of degrees", "[libq]")
{
  bool same = true;
  for (std::int64_t count = -720; count <= 720; ++count) {
    const quantity angle = at<num<"[-720..720]">>(count) * deg;
    // reduced exactly for the reference as well
    const long double reference = static_cast<long double>(count % 360) * half_turn / 180;
    same = same && nearest<1'000'000'000>(si::sin<sine>(angle).numerical_value_in(one), std::sin(reference)) &&
           nearest<1'000'000'000>(si::cos<sine>(angle).numerical_value_in(one), std::cos(reference));
  }
  CHECK(same);
  CHECK(si::sin<sine>(at<num<"[0..360]">>(30) * deg).numerical_value_in(one) * std::cw<2> == 1);
  CHECK(si::cos<sine>(at<num<"[0..360]">>(120) * deg).numerical_value_in(one) * std::cw<-2> == 1);
  CHECK(si::tan<num<"[-1000..1000] 1/1000 round_half_away">>(at<num<"[0..89]">>(45) * deg).numerical_value_in(one) ==
        1);
}

TEST_CASE("libq functions of turns and radians", "[libq]")
{
  bool same = true;
  for (std::int64_t count = 0; count <= 256; ++count) {
    const auto part = at<num<"[0..256]">>(count) * std::cw<q::per<256>>;
    same = same &&
           nearest<1'000'000'000>(si::sin<sine>(part * turn).numerical_value_in(one),
                                  std::sin(2 * half_turn * static_cast<long double>(count) / 256)) &&
           nearest<1'000'000'000>(si::sin<sine>(part * rad).numerical_value_in(one),
                                  std::sin(static_cast<long double>(count) / 256));
  }
  CHECK(same);
}

TEST_CASE("libq conversion across a factor of pi", "[libq]")
{
  bool same = true;
  for (std::int64_t count = -360; count <= 360; ++count) {
    const quantity angle = at<num<"[-360..360]">>(count) * deg;
    const auto radians = value_cast<rad, num<"[-7..7] 1/1000000000 round_half_away">>(angle);
    same = same &&
           nearest<1'000'000'000>(radians.numerical_value_in(rad), static_cast<long double>(count) * half_turn / 180);
    const quantity back = at<num<"[-360..360]">>(count) * rad;
    const auto in_degrees = value_cast<deg, num<"[-21000..21000] 1/1000000 round_half_away">>(back);
    same =
      same && nearest<1'000'000>(in_degrees.numerical_value_in(deg), static_cast<long double>(count) * 180 / half_turn);
  }
  CHECK(same);
  const quantity right = at<num<"[0..360]">>(90) * deg;
  CHECK(value_cast<rad, num<"[0..7] 1/1000 round_half_away">>(right, q::round_floor).numerical_value_in(rad) *
          std::cw<1000> ==
        1570);
}

TEST_CASE("libq angles from their sine, cosine and tangent", "[libq]")
{
  bool same = true;
  for (std::int64_t count = -64; count <= 64; ++count) {
    const quantity ratio{at<num<"[-64..64]">>(count) * std::cw<q::per<64>>, one};
    const long double reference = static_cast<long double>(count) / 64;
    same =
      same &&
      nearest<1'000'000>(si::asin<degrees>(ratio).numerical_value_in(deg), std::asin(reference) * 180 / half_turn) &&
      nearest<1'000'000>(si::acos<degrees>(ratio).numerical_value_in(deg), std::acos(reference) * 180 / half_turn) &&
      nearest<1'000'000>(si::atan<degrees>(ratio).numerical_value_in(deg), std::atan(reference) * 180 / half_turn);
    for (std::int64_t other = -3; other <= 3; ++other) {
      if (count == 0 && other == 0) continue;
      const quantity rise = at<num<"[-64..64]">>(count) * m;
      const quantity run = at<num<"[-3..3]">>(other) * km;
      same = same && nearest<1'000'000>(si::atan2<degrees>(rise, run).numerical_value_in(deg),
                                        std::atan2(static_cast<long double>(count), 1000.0L * other) * 180 / half_turn);
    }
  }
  CHECK(same);
}

TEST_CASE("libq whole numbers of a unit", "[libq]")
{
  using std::floor, std::ceil;
  for (std::int64_t count = -2500; count <= 2500; count += 250) {
    const quantity length = at<num<"[-3000..3000]">>(count) * m;
    CHECK(floor<km>(length).numerical_value_in(km) ==
          static_cast<std::int64_t>(std::floor(static_cast<double>(count) / 1000)));
    CHECK(ceil<km>(length).numerical_value_in(km) ==
          static_cast<std::int64_t>(std::ceil(static_cast<double>(count) / 1000)));
    CHECK(round<km>(length).numerical_value_in(km) ==
          static_cast<std::int64_t>(std::round(static_cast<double>(count) / 1000)));
    CHECK(abs(length).numerical_value_in(m) == (count < 0 ? -count : count));
  }
  static_assert(std::same_as<decltype(floor<km>(quantity<m, num<"[-3000..3500]">>{}))::rep, num<"[-3..3]">>);
}
