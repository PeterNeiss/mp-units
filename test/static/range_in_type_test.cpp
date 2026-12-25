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

// A representation type that states the range of its values in its type (`representation_range_traits`)

#include "test_tools.h"
#include <mp-units/bits/hacks.h>
#include <mp-units/framework.h>
#include <mp-units/math.h>
#include <mp-units/systems/isq.h>
#include <mp-units/systems/si.h>
#ifdef MP_UNITS_IMPORT_STD
import std;
#else
#include <algorithm>
#include <compare>
#include <concepts>
#include <cstdint>
#include <functional>
#include <numeric>
#include <type_traits>
#endif

namespace {

// The multiples of `1/Den` from `Min/Den` to `Max/Den`. Each operator returns the type of its exact result.
// It has no division, as it can't state the type of every quotient.
template<std::int64_t Min, std::int64_t Max, std::int64_t Den = 1>
class ranged {
  std::int64_t raw_;
public:
  static constexpr std::int64_t lowest = Min;
  static constexpr std::int64_t highest = Max;
  static constexpr std::int64_t den = Den;

  ranged() = default;
  constexpr explicit ranged(std::int64_t raw) : raw_(raw) {}

  template<std::int64_t Min2, std::int64_t Max2, std::int64_t Den2>
    requires(Den % Den2 == 0) && (Min2 * (Den / Den2) >= Min) && (Max2 * (Den / Den2) <= Max)
  // NOLINTNEXTLINE(google-explicit-constructor, hicpp-explicit-conversions)
  constexpr explicit(false) ranged(const ranged<Min2, Max2, Den2>& other) : raw_(other.raw() * (Den / Den2))
  {
  }

  [[nodiscard]] constexpr std::int64_t raw() const { return raw_; }

  [[nodiscard]] constexpr auto operator-() const { return ranged<-Max, -Min, Den>{-raw_}; }

  template<mp_units::UnitMagnitude M>
    requires(is_rational(M{}))
  [[nodiscard]] friend constexpr auto operator*(const ranged & value, M)
  {
    constexpr auto num = get_value<std::int64_t>(numerator(M{}));
    constexpr auto factor_den = get_value<std::int64_t>(denominator(M{}));
    constexpr std::int64_t shared = std::gcd(num, Den);
    constexpr std::int64_t scale = num / shared;
    return ranged<Min * scale, Max * scale, Den / shared * factor_den>{value.raw_ * scale};
  }
};

template<typename T1, typename T2>
constexpr std::int64_t common_den = std::lcm(T1::den, T2::den);

template<typename T1, typename T2>
constexpr std::int64_t raw_factor = common_den<T1, T2> / T1::den;

template<typename T>
constexpr bool is_ranged = false;
template<std::int64_t Min, std::int64_t Max, std::int64_t Den>
constexpr bool is_ranged<ranged<Min, Max, Den>> = true;

template<typename T>
concept Ranged = is_ranged<T>;

template<Ranged T1, Ranged T2>
[[nodiscard]] constexpr auto operator+(const T1& lhs, const T2& rhs)
{
  constexpr std::int64_t f1 = raw_factor<T1, T2>;
  constexpr std::int64_t f2 = raw_factor<T2, T1>;
  return ranged<T1::lowest * f1 + T2::lowest * f2, T1::highest * f1 + T2::highest * f2, common_den<T1, T2>>{
    lhs.raw() * f1 + rhs.raw() * f2};
}

template<Ranged T1, Ranged T2>
[[nodiscard]] constexpr auto operator-(const T1& lhs, const T2& rhs)
{
  return lhs + -rhs;
}

template<Ranged T1, Ranged T2>
[[nodiscard]] constexpr auto operator*(const T1& lhs, const T2& rhs)
{
  constexpr std::int64_t lowest =
    std::min({T1::lowest * T2::lowest, T1::lowest * T2::highest, T1::highest * T2::lowest, T1::highest * T2::highest});
  constexpr std::int64_t highest =
    std::max({T1::lowest * T2::lowest, T1::lowest * T2::highest, T1::highest * T2::lowest, T1::highest * T2::highest});
  return ranged<lowest, highest, T1::den * T2::den>{lhs.raw() * rhs.raw()};
}

template<Ranged T1, Ranged T2>
[[nodiscard]] constexpr bool operator==(const T1& lhs, const T2& rhs)
{
  return lhs.raw() * raw_factor<T1, T2> == rhs.raw() * raw_factor<T2, T1>;
}

template<Ranged T1, Ranged T2>
[[nodiscard]] constexpr auto operator<=>(const T1& lhs, const T2& rhs)
{
  return lhs.raw() * raw_factor<T1, T2> <=> rhs.raw() * raw_factor<T2, T1>;
}

// the bounds of a point origin are plain integers
template<Ranged T>
[[nodiscard]] constexpr auto operator<=>(const T& lhs, std::int64_t rhs)
{
  return lhs.raw() <=> rhs * T::den;
}

}  // namespace

template<Ranged T1, Ranged T2>
struct std::common_type<T1, T2> {
  using type = ranged<std::min(T1::lowest* raw_factor<T1, T2>, T2::lowest* raw_factor<T2, T1>),
                      std::max(T1::highest* raw_factor<T1, T2>, T2::highest* raw_factor<T2, T1>), common_den<T1, T2>>;
};

template<std::int64_t Min, std::int64_t Max, std::int64_t Den>
struct mp_units::representation_range_traits<ranged<Min, Max, Den>> {
  template<std::intmax_t Value>
  static constexpr auto constant = ranged<Value, Value>{Value};
};

namespace {

using namespace mp_units;
using namespace mp_units::si::unit_symbols;

using thousandths = ranged<0, 500'000, 1000>;  // [0, 500] in steps of 1/1000
using whole = ranged<0, 1000>;                 // [0, 1000]

// a range that holds zero needs no quotient
static_assert(RepresentationOf<thousandths, quantity_tensor_order::scalar>);
static_assert(RepresentationOf<whole, quantity_field::real>);

inline constexpr quantity trip = thousandths{12'500} * km;  // 12.5 km
inline constexpr quantity walk = whole{800} * m;

template<typename T, typename Rep>
concept has_rep = std::is_same_v<typename T::rep, Rep>;

// a change of unit scales the type with the value
static_assert(has_rep<decltype(trip.in(m)), ranged<0, 500'000>>);
static_assert(trip.in(m).numerical_value_in(m).raw() == 12'500);
static_assert(has_rep<decltype(trip.in(m).in(km)), thousandths>);
static_assert(trip.in(m).in(km).numerical_value_in(km).raw() == 12'500);
static_assert(trip.numerical_value_in(m).raw() == 12'500);
static_assert(has_rep<decltype(trip.in(m, truncated)), ranged<0, 500'000>>);
static_assert(has_rep<decltype(value_cast<m>(trip)), ranged<0, 500'000>>);
static_assert(has_rep<decltype(trip.in<ranged<0, 600'000>>(m)), ranged<0, 600'000>>);

// a conversion is implicit when the destination holds every scaled value, and doesn't exist otherwise
static_assert(std::convertible_to<quantity<km, thousandths>, quantity<m, ranged<0, 500'000>>>);
static_assert(std::convertible_to<quantity<m, ranged<0, 500'000>>, quantity<km, thousandths>>);
static_assert(!std::constructible_from<quantity<m, whole>, quantity<km, thousandths>>);
static_assert(!std::constructible_from<quantity<km, ranged<0, 500>>, quantity<km, thousandths>>);
static_assert(!std::constructible_from<quantity<km, ranged<0, 500>>, quantity<m, whole>>);
static_assert(quantity<km, thousandths>{trip.in(m)} == trip);

template<auto ToU, typename ToRep, typename Q>
concept castable_to = requires(const Q& qty) { value_cast<ToU, ToRep>(qty); };

static_assert(castable_to<m, ranged<0, 500'000>, quantity<km, thousandths>>);
static_assert(!castable_to<m, whole, quantity<km, thousandths>>);

// the number of an `int` quantity says nothing about its range
static_assert(!std::constructible_from<quantity<m, ranged<0, 500'000>>, quantity<km, int>>);
static_assert(!castable_to<m, ranged<0, 500'000>, quantity<km, int>>);

// an irrational factor has no exact scaling
template<typename Q, auto U>
concept convertible_to_unit = requires(const Q& qty) { qty.in(U); };

static_assert(convertible_to_unit<quantity<si::degree, whole>, si::arcminute>);
static_assert(!convertible_to_unit<quantity<si::degree, whole>, rad>);

// each operand is scaled in a type of its own, and the operator states the type of the result
static_assert(has_rep<decltype(trip + walk), ranged<0, 501'000>>);
static_assert((trip + walk).numerical_value_in(m).raw() == 13'300);
static_assert(has_rep<decltype(trip - walk), ranged<-1000, 500'000>>);
static_assert((trip - walk).numerical_value_in(m).raw() == 11'700);
static_assert(has_rep<decltype(-trip), ranged<-500'000, 0, 1000>>);
static_assert(has_rep<decltype(ranged<0, 10>{4} * m - ranged<5, 6>{5} * m), ranged<-6, 5>>);
static_assert(has_rep<decltype(trip * walk), ranged<0, 500'000'000, 1000>>);
static_assert(!std::invocable<std::plus<>, quantity<km, thousandths>, quantity<s, whole>>);

// comparisons
static_assert(trip > walk);
static_assert(walk != trip);
static_assert(trip == trip.in(m));
static_assert(std::is_same_v<std::common_type_t<quantity<km, thousandths>, quantity<m, ranged<-5, 10>>>,
                             quantity<m, ranged<-5, 500'000>>>);
static_assert(std::totally_ordered_with<quantity<km, thousandths>, quantity<m, ranged<-5, 10>>>);

// the offset between point origins is a constant, so it shifts the range
inline constexpr quantity_point body = point<deg_C>(ranged<300, 450, 10>{366});  // 36.6 °C

// 273.15 K is 5463 times 1/20 K, the unit in which both terms are whole numbers
static_assert(has_rep<decltype(body.in(K)), ranged<6063, 6363, 20>>);
static_assert(body.in(K).numerical_value_in(K).raw() == 6195);  // 309.75 K
static_assert(has_rep<decltype(body.in(K).in(deg_C)), ranged<600, 900, 20>>);
static_assert(body.in(K).in(deg_C).numerical_value_in(deg_C).raw() == 732);
static_assert(body.in(K) == body);
static_assert(body.in(K)-body == delta<K>(ranged<0, 0>{0}));
static_assert(
  quantity_point<si::kelvin, si::absolute_zero, ranged<30'000, 32'000, 100>>{body}.numerical_value_in(K).raw() ==
  30'975);

template<typename ToQP, typename QP>
concept point_castable_to = requires(const QP& qp) { value_cast<ToQP>(qp); };
using kelvins = quantity_point<si::kelvin, si::absolute_zero, ranged<30'000, 32'000, 100>>;
using few_kelvins = quantity_point<si::kelvin, si::absolute_zero, ranged<0, 45'000, 1000>>;
static_assert(point_castable_to<kelvins, std::remove_const_t<decltype(body)>>);
static_assert(value_cast<kelvins>(body).numerical_value_in(K).raw() == 30'975);
static_assert(
  !point_castable_to<few_kelvins, std::remove_const_t<decltype(body)>>);  // holds the number in °C, but not in kelvins

// the bounds of an origin are compared exactly, in their own unit
inline constexpr struct tank_bottom final : absolute_point_origin<isq::height, check_in_range{0 * m, 100 * m}> {
} tank_bottom;
inline constexpr struct pump final : relative_point_origin<tank_bottom + 3 * isq::height[m]> {
} pump;

template<auto Origin, auto R, typename Rep>
[[nodiscard]] consteval bool within(Rep number)
{
  return quantity_point<R, Origin, Rep>::is_within_bounds(quantity{number, R}, Origin);
}

static_assert(within<tank_bottom, isq::height[mm]>(ranged<-1, 200'000>{100'000}));
static_assert(!within<tank_bottom, isq::height[mm]>(ranged<-1, 200'000>{100'001}));
static_assert(!within<tank_bottom, isq::height[mm]>(ranged<-1, 200'000>{-1}));
static_assert(within<pump, isq::height[mm]>(ranged<-5000, 200'000>{97'000}));
static_assert(!within<pump, isq::height[mm]>(ranged<-5000, 200'000>{97'001}));
static_assert(within<pump, isq::height[mm]>(ranged<-5000, 200'000>{-3000}));
static_assert(!within<pump, isq::height[mm]>(ranged<-5000, 200'000>{-3001}));

// the library's rounding steps by one, which such a type doesn't
template<typename Q>
concept roundable = requires(const Q& qty) { floor<km>(qty); } || requires(const Q& qty) { ceil<km>(qty); } ||
                    requires(const Q& qty) { round<km>(qty); };
static_assert(roundable<quantity<m, std::int64_t>>);
static_assert(!roundable<quantity<m, whole>>);

}  // namespace
