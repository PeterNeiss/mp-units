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

#pragma once

// The functions of an angle for a quantity that holds a number of libq, correctly rounded, and the conversion
// between units a factor of pi apart. It needs `<q/units/math.hpp>`, so it is a header of its own.
//
// - `si::sin(angle)`, `si::cos`, `si::tan` take the angle in its own unit. One in degrees or turns is reduced
//   exactly, before pi is used, so the sine of 30 degrees is exactly 1/2. `si::sin<Out>(angle)` and
//   `si::sin<q::per<1024>>(angle)` name the number type of the result, or its step.
// - `si::asin<Q>(x)`, `si::acos<Q>`, `si::atan<Q>` and `si::atan2<Q>(y, x)` round once into the quantity type `Q`,
//   such as `quantity<si::degree, q::id<"[-180..180] 1/100 round_half_away">>`.
// - `value_cast<si::radian, Rep>(angle)` rounds once into the number type `Rep`.
//
// - `floor<U>(quantity)`, `ceil<U>` and `round<U>` give a whole number of the unit `U`, and `abs(quantity)` keeps the
//   unit. Each result has the range that follows.
//
// Those that round onto a step take flags of libq after their arguments, such as `q::round_floor`.

#if __has_include(<q/units/math.hpp>)

#include <mp-units/framework.h>
#include <mp-units/integrations/libq.h>
#include <mp-units/systems/isq/space_and_time.h>
#include <mp-units/systems/si/non_si.h>
#include <mp-units/systems/si/units.h>
#include <q/units/math.hpp>
#include <cstdint>
#include <type_traits>
#include <utility>

namespace mp_units::detail {

// An angle in radians or in a rational multiple of them is handed to libq in radians, and one in degrees, turns, or
// another rational multiple of pi in degrees. The number is scaled exactly to either.
template<auto U>
concept RationalInRadians =
  LibqFactor<mp_units::detail::get_canonical_unit(U).mag / mp_units::detail::get_canonical_unit(si::radian).mag>;

template<auto U>
concept RationalInDegrees =
  LibqFactor<mp_units::detail::get_canonical_unit(U).mag / mp_units::detail::get_canonical_unit(si::degree).mag>;

template<auto R>
concept AngleReference = (mp_units::utility::implicitly_convertible(get_quantity_spec(R), isq::angular_measure) ||
                          mp_units::utility::is_derived_from(get_quantity_spec(R), isq::angular_measure)) &&
                         (RationalInRadians<get_unit(R)> || RationalInDegrees<get_unit(R)>);

template<auto U>
[[nodiscard]] consteval Unit auto angular_base()
{
  if constexpr (RationalInRadians<U>)
    return si::radian;
  else
    return si::degree;
}

template<auto U>
[[nodiscard]] consteval auto libq_angular_base()
{
  if constexpr (RationalInRadians<U>)
    return q::si::radian;
  else
    return q::si::degree;
}

template<auto R, q::key K>
  requires AngleReference<R>
[[nodiscard]] constexpr auto libq_angle(const quantity<R, q::id<K>>& angle)
{
  return angle.numerical_value_in(angular_base<get_unit(R)>()) * libq_angular_base<get_unit(R)>();
}

template<typename Q>
concept LibqAngle = Quantity<Q> && RangeInType<typename Q::rep> && AngleReference<Q::reference>;

// The number type `Rep` of an angle in the unit `U`, scaled to the unit that libq computes in
template<auto U, typename Rep>
using angular_base_rep_t = scaled_representation_t<Rep, U, angular_base<U>()>;

template<LibqAngle Q>
using libq_angle_t = q::id<q::quantity_key<libq_angular_base<Q::unit>(), angular_base_rep_t<Q::unit, typename Q::rep>>>;

// Back from a value of `libq_angle_t<Q>`, exactly
template<LibqAngle Q, typename T>
[[nodiscard]] constexpr Q from_libq_angle(const T& angle)
{
  return quantity{angle.numerical_value_in(libq_angular_base<Q::unit>()),
                  make_reference(Q::quantity_spec, angular_base<Q::unit>())};
}

}  // namespace mp_units::detail

namespace mp_units::si {

#define MP_UNITS_LIBQ_FUNCTION_OF_ANGLE(name)                                                  \
  template<auto... Step, auto R, q::key K, typename... Flags>                                  \
    requires detail::AngleReference<R>                                                         \
  [[nodiscard]] constexpr auto name(const quantity<R, q::id<K>>& angle, const Flags&... flags) \
  {                                                                                            \
    return quantity{q::math::name<Step...>(detail::libq_angle(angle), flags...), one};         \
  }                                                                                            \
  template<q::num_like Out, auto R, q::key K, typename... Flags>                               \
    requires detail::AngleReference<R>                                                         \
  [[nodiscard]] constexpr auto name(const quantity<R, q::id<K>>& angle, const Flags&... flags) \
  {                                                                                            \
    return quantity{q::math::name<Out>(detail::libq_angle(angle), flags...), one};             \
  }

MP_UNITS_LIBQ_FUNCTION_OF_ANGLE(sin)
MP_UNITS_LIBQ_FUNCTION_OF_ANGLE(cos)
MP_UNITS_LIBQ_FUNCTION_OF_ANGLE(tan)
#undef MP_UNITS_LIBQ_FUNCTION_OF_ANGLE

#define MP_UNITS_LIBQ_ANGLE_OF(name)                                                                    \
  template<detail::LibqAngle Out, auto R, q::key K, typename... Flags>                                  \
    requires detail::ImplicitFromNumber<R>                                                              \
  [[nodiscard]] constexpr Out name(const quantity<R, q::id<K>>& number, const Flags&... flags)          \
  {                                                                                                     \
    return detail::from_libq_angle<Out>(                                                                \
      q::math::name<detail::libq_angle_t<Out>>(number.numerical_value_ref_in(one) * q::one, flags...)); \
  }

MP_UNITS_LIBQ_ANGLE_OF(asin)
MP_UNITS_LIBQ_ANGLE_OF(acos)
MP_UNITS_LIBQ_ANGLE_OF(atan)
#undef MP_UNITS_LIBQ_ANGLE_OF

template<detail::LibqAngle Out, auto R1, q::key K1, auto R2, q::key K2, typename... Flags>
  requires requires { mp_units::detail::find_common_reference(R1, R2); }
[[nodiscard]] constexpr Out atan2(const quantity<R1, q::id<K1>>& rise, const quantity<R2, q::id<K2>>& run,
                                  const Flags&... flags)
{
  constexpr Unit auto common = get_unit(mp_units::detail::find_common_reference(R1, R2));
  // the angle depends on the ratio only, so any unit does for libq
  return detail::from_libq_angle<Out>(q::math::atan2<detail::libq_angle_t<Out>>(
    rise.numerical_value_in(common) * q::si::metre, run.numerical_value_in(common) * q::si::metre, flags...));
}

}  // namespace mp_units::si

namespace mp_units {

// The library's own versions step by one and return the representation that they were given.
#define MP_UNITS_LIBQ_WHOLE(name)                                                                                 \
  template<Unit auto To, auto R, q::key K>                                                                        \
    requires UnitOf<MP_UNITS_NTTP_HACK(decltype(To)), get_quantity_spec(R)>                                       \
  [[nodiscard]] constexpr auto name(const quantity<R, q::id<K>>& qty)                                             \
  {                                                                                                               \
    return quantity{q::math::name(qty.numerical_value_in(To)), detail::make_reference(get_quantity_spec(R), To)}; \
  }

MP_UNITS_LIBQ_WHOLE(floor)
MP_UNITS_LIBQ_WHOLE(ceil)
MP_UNITS_LIBQ_WHOLE(round)
#undef MP_UNITS_LIBQ_WHOLE

template<auto R, q::key K>
[[nodiscard]] constexpr auto abs(const quantity<R, q::id<K>>& qty)
{
  return quantity{q::math::abs(qty.numerical_value_ref_in(get_unit(R))), R};
}

// Between two units a factor of pi apart, where the exact result has no type: rounded once into `ToRep`
template<Unit auto ToU, detail::RangeInType ToRep, auto R, q::key K, typename... Flags>
  requires UnitOf<MP_UNITS_NTTP_HACK(decltype(ToU)), get_quantity_spec(R)> &&
           detail::LibqAngle<quantity<detail::make_reference(get_quantity_spec(R), ToU), ToRep>> &&
           detail::AngleReference<R> && (detail::RationalInRadians<get_unit(R)> != detail::RationalInRadians<ToU>)
[[nodiscard]] constexpr auto value_cast(const quantity<R, q::id<K>>& angle, const Flags&... flags)
{
  using result = quantity<detail::make_reference(get_quantity_spec(R), ToU), ToRep>;
  return detail::from_libq_angle<result>(
    q::value_cast<detail::libq_angle_t<result>>(detail::libq_angle(angle), flags...));
}

}  // namespace mp_units

#endif  // __has_include(<q/units/math.hpp>)
