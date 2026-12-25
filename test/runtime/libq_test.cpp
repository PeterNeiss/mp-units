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

// `q::id` of libq as a representation type. Every value is compared with plain integer arithmetic.

#include <catch2/catch_test_macros.hpp>
#include <mp-units/compat_macros.h>
#include <mp-units/core.h>
#include <mp-units/integrations/libq.h>
#include <mp-units/systems/isq.h>
#include <mp-units/systems/si.h>
#include <mp-units/systems/usc.h>
#include <q/id.hpp>
#include <q/id/io.hpp>
#include <concepts>
#include <cstdint>
#include <format>
#include <functional>
#include <sstream>
#include <type_traits>

using namespace mp_units;
using namespace mp_units::si::unit_symbols;

namespace {

template<q::key K>
using num = q::id<K>;

using distance_km = quantity<km, num<"[0..500] 1/1000">>;
using distance_m = quantity<m, num<"[0..1000]">>;

template<typename T, typename Rep>
concept has_rep = std::same_as<typename T::rep, Rep>;

// the value `count / Steps`, which the grid holds
template<typename T, std::int64_t Steps = 1>
[[nodiscard]] T at(std::int64_t count)
{
  const auto made = T::try_make(num<"[-1000000000..1000000000]">::try_make(count).value() / std::cw<Steps>);
  REQUIRE(made.has_value());
  return *made;
}

// `value` is exactly `count / Steps`
template<std::int64_t Steps = 1, typename T>
[[nodiscard]] bool is(const T& value, std::int64_t count)
{
  return value * std::cw<Steps> == count;
}

// ranges that hold zero are representations
static_assert(RepresentationOf<num<"[0..500] 1/1000">, quantity_tensor_order::scalar>);
static_assert(RepresentationOf<num<"[-1..1] 1/3">, quantity_field::real>);

// the type of a scaled value and of a result
static_assert(has_rep<decltype(distance_km{}.in(m)), num<"[0..500000]">>);
static_assert(has_rep<decltype(distance_km{}.in(m).in(km)), num<"[0..500] 1/1000">>);
static_assert(has_rep<decltype(distance_km{} + distance_m{}), num<"[0..501000]">>);
static_assert(has_rep<decltype(distance_km{} - distance_m{}), num<"[-1000..500000]">>);
static_assert(
  std::same_as<std::common_type_t<distance_km, quantity<m, num<"[-5..10]">>>, quantity<m, num<"[-5..500000]">>>);

// a conversion that might not fit doesn't exist
static_assert(std::convertible_to<distance_km, quantity<m, num<"[0..500000]">>>);
static_assert(std::convertible_to<quantity<m, num<"[0..500000]">>, distance_km>);
static_assert(!std::constructible_from<distance_m, distance_km>);
static_assert(!std::constructible_from<quantity<km, num<"[0..500]">>, distance_m>);
static_assert(!std::constructible_from<quantity<m, num<"[0..500000]">>, quantity<km, int>>);

// unless the type names what to do then
static_assert(std::convertible_to<distance_km, quantity<m, num<"[0..1000] clamp">>>);

template<typename Q1, typename Q2>
concept divisible = requires(const Q1& lhs, const Q2& rhs) { lhs / rhs; };
static_assert(divisible<distance_km, quantity<h, num<"[1..24]">>>);
static_assert(!divisible<distance_km, quantity<h, num<"[0..24]">>>);  // may divide by zero

template<typename Q, auto U>
concept convertible_to_unit = requires(const Q& qty) { qty.in(U); };
static_assert(convertible_to_unit<quantity<deg, num<"[0..360]">>, si::arcminute>);
static_assert(!convertible_to_unit<quantity<deg, num<"[0..360]">>, rad>);  // irrational

template<typename Q1, typename Q2>
concept addable_in_place = requires(Q1& lhs, const Q2& rhs) { lhs += rhs; };
static_assert(!addable_in_place<distance_m, distance_km>);
static_assert(addable_in_place<quantity<m, num<"[0..1000] clamp">>, distance_km>);

}  // namespace

TEST_CASE("libq number scales exactly", "[libq]")
{
  bool same = true;
  for (std::int64_t count = 0; count <= 500'000; ++count) {
    const distance_km trip{at<num<"[0..500] 1/1000">, 1000>(count), km};
    const auto metres = trip.in(m);
    same = same && is(metres.numerical_value_in(m), count) && is<1000>(metres.in(km).numerical_value_in(km), count) &&
           metres == trip && is<1000>(distance_km{metres}.numerical_value_in(km), count);
  }
  CHECK(same);
}

TEST_CASE("libq number scales by a negative and by a large factor", "[libq]")
{
  constexpr auto backwards = mag<-2> * m;
  constexpr auto light_year = mag<9'460'730'472'580'800> * m;
  for (std::int64_t count = 0; count <= 5; ++count) {
    const num<"[0..5]"> number = at<num<"[0..5]">>(count);
    CHECK(quantity{number, backwards}.in(m).numerical_value_in(m) == -2 * count);
    CHECK(quantity{number, light_year}.in(m).numerical_value_in(m) == 9'460'730'472'580'800 * count);
    CHECK((quantity{number, backwards} < quantity{at<num<"[0..5]">>(3), backwards}) == (count > 3));
  }
}

TEST_CASE("libq operands are scaled in their own types", "[libq]")
{
  bool same = true;
  for (std::int64_t count = 0; count <= 500'000; count += 499) {
    const distance_km trip{at<num<"[0..500] 1/1000">, 1000>(count), km};
    for (std::int64_t other = 0; other <= 1000; other += 7) {
      const distance_m walk{at<num<"[0..1000]">>(other), m};
      same = same && is((trip + walk).numerical_value_in(m), count + other) &&
             is((trip - walk).numerical_value_in(m), count - other) &&
             is((trip * walk).numerical_value_in(m * m), count * other) && (trip < walk) == (count < other) &&
             (trip == walk) == (count == other) && (trip <=> walk) == (count <=> other);
      const quantity<h, num<"[1..1001]">> time{at<num<"[1..1001]">>(other + 1), h};
      same = same && is((trip / time).numerical_value_in(m / h) * time.numerical_value_in(h), count);
    }
  }
  CHECK(same);
}

TEST_CASE("libq remainder of quantities in different units", "[libq]")
{
  bool same = true;
  for (std::int64_t count = 0; count <= 1000; ++count)
    for (std::int64_t other = 1; other <= 5; ++other) {
      const quantity whole = at<num<"[0..1000]">>(count) * m;
      const quantity part = at<num<"[1..5]">>(other) * dam;
      same = same && is((whole % part).numerical_value_in(m), count % (10 * other));
    }
  CHECK(same);
}

TEST_CASE("libq compound assignment scales the other operand", "[libq]")
{
  quantity<m, num<"[0..1000000] clamp">> total{at<num<"[0..1000000] clamp">>(5), m};
  const distance_km trip{at<num<"[0..500] 1/1000">, 1000>(12'500), km};
  total += trip;
  CHECK(is(total.numerical_value_in(m), 12'505));
  total -= trip;
  CHECK(is(total.numerical_value_in(m), 5));
  const quantity<m, num<"[0..1000] clamp">> limited = trip;
  CHECK(is(limited.numerical_value_in(m), 1000));
}

TEST_CASE("libq points move between origins exactly", "[libq]")
{
  bool same = true;
  for (std::int64_t count = 300; count <= 450; ++count) {
    const quantity_point body = point<deg_C>(at<num<"[30..45] 1/10">, 10>(count));
    const auto kelvins = body.in(K);
    const auto fahrenheit = body.in(usc::degree_Fahrenheit);
    same = same && is<100>(kelvins.numerical_value_in(K), 10 * count + 27'315) &&
           is<100>(fahrenheit.numerical_value_in(usc::degree_Fahrenheit), 18 * count + 3200) &&
           is<10>(fahrenheit.in(deg_C).numerical_value_in(deg_C), count) && kelvins == body && fahrenheit == kelvins;
  }
  CHECK(same);
}

TEST_CASE("libq values are checked against the bounds of an origin", "[libq]")
{
  using grams = num<"[-10..10]">;
  using mass = quantity_point<isq::mass[g], natural_point_origin<isq::mass>, grams>;
  for (std::int64_t count = -10; count <= 10; ++count)
    CHECK(mass::is_within_bounds(at<grams>(count) * isq::mass[g]) == (count >= 0));
}

TEST_CASE("libq text output", "[libq]")
{
  const distance_km trip{at<num<"[0..500] 1/1000">, 1000>(12'500), km};
  std::ostringstream out;
  out << trip << ", " << trip.in(m);
  CHECK(out.str() == "12.500 km, 12500 m");
  CHECK(std::format("{::N[.1f]}", trip) == "12.5 km");
}
