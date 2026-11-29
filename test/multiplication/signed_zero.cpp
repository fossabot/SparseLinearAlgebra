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
#include <cmath>
#include <cstddef>

namespace fcarouge::test {
namespace {
//! @test Verifies a product starts each result element at its first
//! elementary product rather than adding it to a zero: a sum of negative zero
//! products stays a negative zero, in the expanded products and in the products
//! accumulated by rows alike.
[[maybe_unused]] const auto test{[] -> int {
  // Not a constant expression: every operation below is `constexpr`, and this
  // test would otherwise be evaluated at compile time, and never at run time.
  [[maybe_unused]] const volatile int run_time{0};

  assert(run_time == 0);

  const sparse_matrix<double, sparse::dense<1, 2>> negative_zeros{-0., -0.};
  const sparse_matrix<double, sparse::dense<2, 1>> ones{1., 1.};

  assert(std::signbit((negative_zeros * ones).at<0, 0>()));
  assert(std::signbit(dot(negative_zeros, ones)));

  // Beyond the expanded products: 17 x 17 x 17 elementary products.
  sparse_matrix<double, sparse::dense<17, 17>> lhs;
  sparse_matrix<double, sparse::dense<17, 17>> rhs;

  for (std::size_t column{0}; column < 17; ++column) {
    lhs[0, column] = -0.;
  }

  for (double &element : rhs.values) {
    element = 1.;
  }

  const auto product{lhs * rhs};

  assert(std::signbit(product.at<0, 0>()));
  assert((product.at<0, 0>() == 0.));
  assert(not std::signbit(product.at<1, 0>()));

  return 0;
}()};
} // namespace
} // namespace fcarouge::test
