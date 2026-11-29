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
#include <type_traits>

namespace fcarouge::test {
namespace {
//! @test Verifies the construction, the reads, and the writes of the
//! structured patterns, at run time: a mirror reads the stored element of its
//! first position as its element says, a write through a mirror writes the
//! shared element, the last write wins, and a structural constant reads its
//! value.
[[maybe_unused]] const auto test{[] -> int {
  // Not a constant expression: every operation below is `constexpr`, and this
  // test would otherwise be evaluated at compile time, and never at run time.
  [[maybe_unused]] const volatile int run_time{0};

  assert(run_time == 0);

  using literals::_m;
  using literals::operator""_c;
  using literals::operator""_o;
  using complex = std::complex<double>;

  sparse_matrix<double, sparse::symmetric<sparse::dense<3, 3>>> symmetric{
      {1., 2., 3.}, //
      {_m, 4., 5.}, //
      {_m, _m, 6.}};

  assert((symmetric.at<2, 0>() == 3.));
  assert((symmetric[2, 1] == 5.));
  assert((symmetric[std::integral_constant<std::size_t, 1>{},
                    std::integral_constant<std::size_t, 0>{}] == 2.));

  symmetric.at<1, 0>() = 7.;
  assert((symmetric.at<0, 1>() == 7.));
  symmetric[2, 1] = 8.;
  assert((symmetric[1, 2] == 8.));
  symmetric[std::integral_constant<std::size_t, 0>{},
            std::integral_constant<std::size_t, 2>{}] = 9.;
  assert((symmetric[2, 0] == 9.));

  const sparse_matrix<double, sparse::skew_symmetric<sparse::dense<3, 3>>> skew{
      {0_c, 1., 2.}, //
      {_m, 0_o, 3.}, //
      {_m, _m, 0_c}};

  assert((skew.at<1, 0>() == -1.));
  assert((skew[2, 1] == -3.));
  assert((skew[0, 0] == 0.));
  assert((skew.at<2, 2>() == 0.));

  const sparse_matrix<complex, sparse::hermitian<sparse::dense<2, 2>>>
      hermitian{{complex{1., 0.}, complex{2., 3.}}, //
                {_m, complex{4., 0.}}};

  assert((hermitian.at<1, 0>() == complex{2., -3.}));
  assert((hermitian[1, 0] == complex{2., -3.}));
  assert((hermitian[0, 1] == complex{2., 3.}));

  const sparse_matrix<complex, sparse::skew_hermitian<sparse::dense<2, 2>>>
      skew_hermitian{{complex{0., 1.}, complex{2., 3.}}, //
                     {_m, complex{0., 4.}}};

  assert((skew_hermitian.at<1, 0>() == complex{-2., 3.}));
  assert((skew_hermitian[1, 0] == complex{-2., 3.}));

  // A real element type has no conjugate: a real Hermitian matrix reads as a
  // symmetric one.
  const sparse_matrix<double, sparse::hermitian<sparse::dense<2, 2>>> real{
      {1., 2.}, //
      {_m, 3.}};

  assert((real.at<1, 0>() == 2.));
  assert((real[1, 0] == 2.));

  const sparse_matrix<double, sparse::toeplitz<sparse::dense<3, 3>>> toeplitz{
      {1., 2., 3.}, //
      {4., _m, _m}, //
      {5., _m, _m}};

  assert((toeplitz[2, 2] == 1.));
  assert((toeplitz[1, 2] == 2.));
  assert((toeplitz.at<2, 1>() == 4.));

  using sparse::pattern;
  using sparse::shape;

  constexpr pattern transition_pattern{shape<2, 2>,
                                       {{0, 0, 1_c}, {0, 1}, {1, 1, -1_c}}};
  sparse_matrix<double, transition_pattern> transition{{1_c, 0.5}, //
                                                       {0_o, -1_c}};

  assert((transition.at<0, 0>() == 1.));
  assert((transition[1, 1] == -1.));
  assert((transition[1, 0] == 0.));
  transition.at<0, 1>() = 0.25;
  assert((transition[0, 1] == 0.25));

  const sparse_matrix<double, sparse::scalar<2>> scalar{2.};

  assert((scalar[1, 1] == 2.));
  assert((scalar[0, 1] == 0.));

  const sparse_matrix<double, sparse::identity<2>> identity;

  assert((identity[0, 0] == 1.));
  assert((identity.at<0, 1>() == 0.));

  // The conversions that cannot lose a value.
  const sparse_matrix<double, sparse::dense<3, 3>> dense{symmetric};

  assert((dense[1, 0] == 7.));
  assert((dense[2, 1] == 8.));

  const sparse_matrix<double, sparse::dense<3, 3>> dense_skew{skew};

  assert((dense_skew[2, 0] == -2.));

  const sparse_matrix<complex, sparse::dense<2, 2>> dense_hermitian{hermitian};

  assert((dense_hermitian[1, 0] == complex{2., -3.}));

  const sparse_matrix<double, sparse::symmetric<sparse::dense<2, 2>>>
      from_identity{identity};

  assert((from_identity[1, 1] == 1.));
  assert((from_identity[1, 0] == 0.));

  const sparse_matrix<double, transition_pattern> same{transition};

  assert((same[0, 1] == 0.25));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
