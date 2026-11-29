/* Sparse Linear Algebra
Version 0.3.0
https://github.com/FrancoisCarouge/SparseLinearAlgebra

SPDX-License-Identifier: Unlicense

This is free and unencumbered software released into the public domain.

Anyone is free to copy, modify, publish, use, compile, sell, or
distribute this software, either in source code form or as a compiled
binary, for any purpose, commercial or non-commercial, and by any
means.

In jurisdictions that recognize copyright laws, the author or authors
of this software dedicate any and all copyright interest in the
software to the public domain. We make this dedication for the benefit
of the public at large and to the detriment of our heirs and
successors. We intend this dedication to be an overt act of
relinquishment in perpetuity of all present and future rights to this
software under copyright law.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS BE LIABLE FOR ANY CLAIM, DAMAGES OR
OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE,
ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
OTHER DEALINGS IN THE SOFTWARE.

For more information, please refer to <https://unlicense.org> */

#include "fcarouge/sparse_linear_algebra.hpp"

#include <cassert>
#include <complex>
#include <cstddef>

namespace fcarouge::test {
namespace {
//! @test Verifies every operation of matrices of structured patterns computes
//! the values of the same operation of their dense matrices, into the
//! structure of its result: structural constants, and shared elements.
[[maybe_unused]] const auto test{[] -> int {
  // Not a constant expression: every operation below is `constexpr`, and this
  // test would otherwise be evaluated at compile time, and never at run time.
  [[maybe_unused]] const volatile int run_time{0};

  assert(run_time == 0);

  // Whether two matrices of the same shape, of any patterns, have the same
  // value at every position, read at run time.
  const auto same_values{[]<typename Type, auto Lhs, auto Rhs>(
                             const sparse_matrix<Type, Lhs> &lhs,
                             const sparse_matrix<Type, Rhs> &rhs) -> bool {
    for (std::size_t row{0}; row < Lhs.rows; ++row) {
      for (std::size_t column{0}; column < Lhs.columns; ++column) {
        if (not(lhs[row, column] == rhs[row, column])) {
          return false;
        }
      }
    }

    return true;
  }};

  using literals::_m;
  using literals::operator""_c;
  using literals::operator""_o;
  using dense = sparse_matrix<double, sparse::dense<3, 3>>;
  using complex = std::complex<double>;

  const sparse_matrix<double, sparse::symmetric<sparse::dense<3, 3>>> s1{
      {1., 2., 3.}, //
      {_m, 4., 5.}, //
      {_m, _m, 6.}};
  const sparse_matrix<double, sparse::symmetric<sparse::dense<3, 3>>> s2{
      {-0.5, 0.25, 1.5}, //
      {_m, 2., -1.},     //
      {_m, _m, 0.75}};
  const sparse_matrix<double, sparse::skew_symmetric<sparse::dense<3, 3>>> w{
      {0_c, 1., -2.}, //
      {_m, 0_c, 3.},  //
      {_m, _m, 0_c}};
  const sparse_matrix<double, sparse::identity<3>> identity;
  const dense a{{1., -2., 0.5}, //
                {3., 0.25, -1.},
                {2., 1., 4.}};
  const dense d1{s1};
  const dense d2{s2};
  const dense dw{w};
  const dense di{identity};

  // Element-wise.
  const auto sum{s1 + s2};

  static_assert(decltype(sum)::structure.stored == 6);
  assert(same_values(sum, d1 + d2));

  const auto difference{s1 - s2};

  static_assert(decltype(difference)::structure.stored == 6);
  assert(same_values(difference, d1 - d2));

  const auto mixed{s1 + w};

  static_assert(decltype(mixed)::structure.stored == 9);
  assert(same_values(mixed, d1 + dw));
  assert(same_values(a - w, a - dw));

  const auto twice{identity + identity};

  static_assert(decltype(twice)::structure.stored == 0);
  assert(same_values(twice, di + di));

  const auto negation{-w};

  static_assert(decltype(negation)::structure.stored == 3);
  assert(same_values(negation, -dw));
  assert(same_values(-identity, -di));

  // Scaling.
  const auto scaled{s1 * 2.};

  static_assert(decltype(scaled)::structure.stored == 6);
  assert(same_values(scaled, d1 * 2.));
  assert(same_values(0.5 * w, 0.5 * dw));
  assert(same_values(s2 / 4., d2 / 4.));

  const auto scalar{identity * 3.};

  static_assert(decltype(scalar)::structure.stored == 1);
  assert(same_values(scalar, di * 3.));

  // Transposition.
  const auto transposed_skew{transposed(w)};

  static_assert(decltype(transposed_skew)::structure.stored == 3);
  assert(same_values(transposed_skew, transposed(dw)));
  assert(same_values(transposed(s1), d1));

  // Products.
  const auto through_identity{identity * s1};

  static_assert(decltype(through_identity)::structure.stored == 6);
  assert(same_values(through_identity, d1));

  const auto product{s1 * s2};

  static_assert(decltype(product)::structure.stored == 9);
  assert(same_values(product, d1 * d2));
  assert(same_values(a * w, a * dw));
  assert(same_values(w * a, dw * a));

  constexpr sparse::pattern transition_pattern{
      sparse::shape<2, 2>, {{0, 0, 1_c}, {0, 1}, {1, 1, 1_c}}};
  const sparse_matrix<double, transition_pattern> f{{1_c, 0.5}, //
                                                    {0_o, 1_c}};
  const sparse_matrix<double, sparse::symmetric<sparse::dense<2, 2>>> p{
      {2., 1.}, //
      {_m, 3.}};
  const sparse_matrix<double, sparse::dense<2, 2>> df{f};
  const sparse_matrix<double, sparse::dense<2, 2>> dp{p};
  const auto propagated{f * p * transposed(f)};

  assert(same_values(propagated, df * dp * transposed(df)));

  const auto squared{f * f};

  static_assert(decltype(squared)::structure.stored == 1);
  assert(same_values(squared, df * df));

  // Division.
  assert(same_values(a / s1, a / d1));
  assert(same_values(s2 / identity, d2));

  // Scalar results.
  const sparse_matrix<double, sparse::dense<3, 1>> vector{{1.}, {-2.}, {0.5}};
  constexpr sparse::pattern constant_pattern{sparse::shape<3, 1>,
                                             {{0, 0},
                                              {1, 0, sparse::mirror_of(0, 0)},
                                              {2, 0, sparse::mirror_of(0, 0)}}};
  const sparse_matrix<double, constant_pattern> constant{{2.}, {_m}, {_m}};

  assert(dot(constant, vector) ==
         dot(sparse_matrix<double, sparse::dense<3, 1>>{constant}, vector));
  assert(matrix_frob_norm(s1) == matrix_frob_norm(d1));
  assert(matrix_inf_norm(w) == matrix_inf_norm(dw));
  assert(matrix_one_norm(s2) == matrix_one_norm(d2));
  assert(s1 == d1);
  assert(not(s1 == d2));
  assert(identity == di);

  // Hermitian, of a complex element type.
  using hermitian =
      sparse_matrix<complex, sparse::hermitian<sparse::dense<2, 2>>>;
  using complex_dense = sparse_matrix<complex, sparse::dense<2, 2>>;

  const hermitian h1{{complex{1., 0.}, complex{2., 3.}}, //
                     {_m, complex{4., 0.}}};
  const hermitian h2{{complex{0.5, 0.}, complex{-1., 0.25}}, //
                     {_m, complex{2., 0.}}};
  const auto hermitian_sum{h1 + h2};

  static_assert(decltype(hermitian_sum)::structure.stored == 3);
  assert(same_values(hermitian_sum, complex_dense{h1} + complex_dense{h2}));

  const auto hermitian_scaled{h1 * complex{0., 1.}};

  static_assert(decltype(hermitian_scaled)::structure.stored == 4);
  assert(same_values(hermitian_scaled, complex_dense{h1} * complex{0., 1.}));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
