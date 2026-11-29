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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MATRIX_INF_NORM_TPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MATRIX_INF_NORM_TPP

#include "fcarouge/sparse_linear_algebra/internal/utility.hpp"
#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <cstddef>

namespace fcarouge {
//! @brief The infinity norm of a matrix: its largest absolute row sum.
//!
//! @details Of every shape, a vector included: the infinity norm of a row
//! vector is the sum of its absolute elements, the infinity norm of a column
//! vector is its largest absolute element.
//!
//! @see std::linalg::matrix_inf_norm
//!
//! @complexity Linear in the count of stored elements and of rows.
template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
matrix_inf_norm(const sparse_matrix<Type, Pattern> &value) -> Type {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    constexpr const auto &bounds{
        sparse_linear_algebra::internal::row_bounds<Pattern>};
    Type result{};

    // The stored elements of a row are contiguous: each row sum accumulates in
    // turn, rather than into an array of sums indexed by the row of each
    // position.
    for (std::size_t row{0}; row < Pattern.rows; ++row) {
      Type sum{};

      for (std::size_t i{bounds[row]}; i < bounds[row + 1]; ++i) {
        sum += sparse_linear_algebra::internal::absolute(value.values[i]);
      }

      result = result < sum ? sum : result;
    }

    return result;
  } else {
    return matrix_inf_norm(sparse_linear_algebra::internal::expand(value));
  }
}
} // namespace fcarouge

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MATRIX_INF_NORM_TPP
