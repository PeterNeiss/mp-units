# mp-units with the numbers of libq

The branch `libq` of this fork lets a quantity of mp-units hold a number of
[libq](https://github.com/PeterNeiss/libq), a C++26 library for numbers whose range and step
size are part of the type. It is an experiment and not connected with the mp-units project.
Like mp-units, it is under the MIT license.

```cpp
#include <mp-units/core.h>
#include <mp-units/integrations/libq.h>
#include <mp-units/systems/si.h>

using namespace mp_units::si::unit_symbols;

mp_units::quantity trip = q::id<"[0..500] 1/1000">{12.5} * km;
mp_units::quantity walk = q::id<"[0..1000]">{800} * m;

trip.in(m)    // 12500 m, an integer in [0, 500000]
trip + walk   // 13300 m, an integer in [0, 501000]

mp_units::quantity<m, q::id<"[0..500000]">> held = trip;   // always fits
mp_units::quantity<m, q::id<"[0..1000]">>   small = trip;  // doesn't compile
```

mp-units keeps the units and the kinds of quantities apart. libq keeps the values exact: no
result overflows or is rounded, and a value that might not fit doesn't compile.

Angles have a header of their own, `<mp-units/integrations/libq_math.h>`. An angle in degrees or turns is
reduced exactly, before π is used, and each result is rounded once:

```cpp
using sine    = q::id<"[-1..1] 1/1000 round_half_away">;
using bearing = mp_units::quantity<deg, q::id<"[-180..180] 1/100 round_half_away">>;

mp_units::quantity angle = q::id<"[0..360]">{30} * deg;
si::sin<sine>(angle)                                                  // exactly 0.5
value_cast<rad, q::id<"[0..7] 1/1000 round_half_away">>(angle)        // 0.524 rad
si::atan2<bearing>(rise, run)                                         // 36.87° for 300 m and 0.4 km
```

## What stood in the way

mp-units already lets a number scale itself in a change of unit, with an
`operator*(T, UnitMagnitude)` that may return another type. Around that call, four rules
assumed that the type stays the same:

| Rule | Effect on a range in the type | Now |
|---|---|---|
| A scalar divides by itself | A range that holds 0 was no representation, as `x / x` may fail | The product is enough |
| The factor has to fit the type | `[0, 500]` km did not convert to metres, as 1000 > 500 | The scaled type holds the result |
| A sum has the type of the unscaled numbers | km + m was typed `[0, 1500]` metres | Each operand is scaled first, in a type of its own |
| An origin offset is an `int` | 36.6 °C did not convert to kelvins, as an `int` can have any value | The offset is a constant |

A type opts in with
[`representation_range_traits`](docs/users_guide/advanced_topics/representation_types.md#representation_range_traits).
Every other type takes the same path as before. The change is in the headers of
[`src/core`](src/core/include/mp-units/framework), and the adapter for libq is
[`integrations/libq.h`](src/integrations/include/mp-units/integrations/libq.h).

## Results

- **Exact.** [`libq_test.cpp`](test/runtime/libq_test.cpp) compares each number with plain
  integer arithmetic: all 500 001 values of `[0..500] 1/1000` from km to m and back, 143 000
  pairs in km and m under `+`, `-`, `*`, `/` and the comparisons, and 36.6 °C as 309.75 K and
  97.88 °F.
- **Angles.** [`libq_math_test.cpp`](test/runtime/libq_math_test.cpp) compares sines, cosines and
  tangents of degrees, turns and radians, their inverse functions, and conversions between degrees and
  radians with `long double`, to nine decimals. Sines and cosines that are 1/2 come out exactly.
- **No regression.** The tests of mp-units pass with GCC 16 in C++26 mode with contracts. The example
  `glide_computer` doesn't build in that mode, here as in the original, over a warning of GCC 16.
  [`range_in_type_test.cpp`](test/static/range_in_type_test.cpp) tests the new rules without libq.
- **No cost at run time.** Kilometres to metres and °C to kelvins take no arithmetic, as only
  the type changes. A sum of km and m takes three instructions, as with `int` and `double`.
- **Compile time.** Four of the larger tests of mp-units take between 0 and 3 % more
  instructions to compile.

## Limits

- A division needs a divisor whose range leaves out 0. libq returns a `std::expected`
  otherwise, which is no representation.
- An irrational factor has no exact result, so `angle.in(rad)` of an angle in degrees doesn't
  compile. `value_cast` with a number type rounds once.
- A factor whose numerator or denominator exceeds 64 bits doesn't compile.
- `sqrt`, `pow` and the other functions of mp-units don't take these numbers, but for `floor`, `ceil`,
  `round` and `abs`, which `libq_math.h` provides. The functions of `q::math` apply to the number itself.
- An `int` quantity converts to a libq number in the same unit only, and only as a constant.

## Build and test

It needs GCC 16 and an installed libq (tested with 0.18.0):

```sh
cmake -S libq -B libq/build -DCMAKE_CXX_COMPILER=g++-16 -DCMAKE_INSTALL_PREFIX=$PWD/prefix
cmake --install libq/build
cmake -S . -B build -DCMAKE_CXX_COMPILER=g++-16 -DCMAKE_CXX_STANDARD=26 \
  -DMP_UNITS_API_CONTRACTS=NONE -Dlibq_ROOT=$PWD/prefix
cmake --build build --target libq_test unit_tests_static
build/test/runtime/libq_test
```
