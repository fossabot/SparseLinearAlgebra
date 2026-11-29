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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP

#include "fcarouge/sparse_linear_algebra_forward.hpp"

namespace fcarouge {
//! @brief Negation, of the same pattern, its structural constants negated.
//!
//! @complexity Linear in the count of stored elements.
template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
operator-(const sparse_matrix<Type, Pattern> &value)
    -> sparse_matrix<Type, sparse::pattern_negation<Pattern>> {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    sparse_matrix<Type, Pattern> result{value};

    for (Type &element : result.values) {
      element = -element;
    }

    return result;
  } else {
    return sparse_linear_algebra::internal::compress<
        sparse::pattern_negation<Pattern>>(
        -sparse_linear_algebra::internal::expand(value));
  }
}
} // namespace fcarouge

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_ALGORITHM_MINUS_TPP
