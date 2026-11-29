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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_TRANSPOSED_TPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_TRANSPOSED_TPP

#include "fcarouge/sparse_linear_algebra/internal/utility.hpp"
#include "fcarouge/sparse_linear_algebra/pattern_algebra.hpp"
#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <array>
#include <cstddef>

namespace fcarouge {
namespace sparse_linear_algebra::internal {
//! @brief For each stored element of the transposed pattern, the index of its
//! mirrored stored element.
template <auto Pattern>
inline constexpr auto transpose_indexes{[] {
  std::array<std::size_t,
             sparse_linear_algebra::internal::position_count<Pattern>>
      result{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Pattern>; ++i) {
    result[transpose_places<Pattern>[i]] = i;
  }

  return result;
}()};
} // namespace sparse_linear_algebra::internal

//! @brief The transposed matrix, of the transposed pattern.
//!
//! @details Returns a matrix, by value, rather than a view.
//!
//! @see std::linalg::transposed
//!
//! @complexity Linear in the count of stored elements.
template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
transposed(const sparse_matrix<Type, Pattern> &value)
    -> sparse_matrix<Type, sparse::pattern_transpose<Pattern>> {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    sparse_matrix<Type, sparse::pattern_transpose<Pattern>> result;

    // Without a structural zero, the storage is row-major: the transposition is
    // the arithmetic of the indexes, in the order of the stored elements of the
    // result, rather than a walk through a table of indexes.
    if constexpr (sparse_linear_algebra::internal::is_dense<Pattern>) {
      for (std::size_t column{0}; column < Pattern.columns; ++column) {
        for (std::size_t row{0}; row < Pattern.rows; ++row) {
          result.values[(column * Pattern.rows) + row] =
              value.values[(row * Pattern.columns) + column];
        }
      }
    } else {
      constexpr const auto &indexes{
          sparse_linear_algebra::internal::transpose_indexes<Pattern>};

      for (std::size_t i{0};
           i < sparse_linear_algebra::internal::position_count<Pattern>; ++i) {
        result.values[i] = value.values[indexes[i]];
      }
    }

    return result;
  } else {
    return sparse_linear_algebra::internal::compress<
        sparse::pattern_transpose<Pattern>>(
        transposed(sparse_linear_algebra::internal::expand(value)));
  }
}
} // namespace fcarouge

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_TRANSPOSED_TPP
