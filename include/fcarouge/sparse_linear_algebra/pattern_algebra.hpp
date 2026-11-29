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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_ALGEBRA_HPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_ALGEBRA_HPP

//! @file
//! @brief The pattern algebra: the compile-time computations the operations
//! derive the patterns of their results with.

#include "fcarouge/sparse_linear_algebra/internal/structure.hpp"
#include "fcarouge/sparse_linear_algebra/internal/utility.hpp"
#include "fcarouge/sparse_linear_algebra/pattern.hpp"
#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <cstddef>

namespace fcarouge::sparse {
//! @name Pattern Algebra
//! @{

//! @brief The positions listed by either pattern of the same shape, each a
//! stored element of its own: the pattern of a sum or a difference of patterns
//! of stored elements of their own.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
inline constexpr auto pattern_union{sparse_linear_algebra::internal::to_pattern<
    Lhs.rows, Lhs.columns,
    sparse_linear_algebra::internal::merge_positions<Lhs, Rhs, true>()>()};

//! @brief The positions listed by both patterns of the same shape, each a
//! stored element of its own.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
inline constexpr auto pattern_intersection{
    sparse_linear_algebra::internal::to_pattern<
        Lhs.rows, Lhs.columns,
        sparse_linear_algebra::internal::merge_positions<Lhs, Rhs, false>()>()};

//! @brief The pattern of an element-wise sum.
//!
//! @details Of patterns of stored elements of their own, their union.
//! Otherwise, the structure of the sum found from the symbolic values of its
//! positions: a sum of structural constants is a structural constant, a zero a
//! structural zero, and positions of the same value, up to a negation, a
//! conjugation, or both, share a stored element: the sum of two symmetric
//! matrices is symmetric.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
inline constexpr auto pattern_sum{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Lhs> and
                sparse_linear_algebra::internal::is_plain<Rhs>) {
    return pattern_union<Lhs, Rhs>;
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::sum_operation<Lhs, Rhs, false>>;
  }
}()};

//! @brief The pattern of an element-wise difference.
//!
//! @details Of patterns of stored elements of their own, their union.
//! Otherwise, the structure of the difference found from the symbolic values
//! of its positions, as of a sum.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
inline constexpr auto pattern_difference{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Lhs> and
                sparse_linear_algebra::internal::is_plain<Rhs>) {
    return pattern_union<Lhs, Rhs>;
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::sum_operation<Lhs, Rhs, true>>;
  }
}()};

//! @brief The pattern of a negation: the same pattern, its structural
//! constants negated.
template <sparsity_pattern auto Pattern>
inline constexpr auto pattern_negation{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    return Pattern;
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::negation_operation<Pattern>>;
  }
}()};

//! @brief The pattern of a scaling by a scalar factor, or a division by a
//! scalar divisor, of any value.
//!
//! @details Of a pattern of stored elements of its own, the same pattern.
//! Otherwise, the structure found from the symbolic values of its positions:
//! the structural constants become stored elements, shared by the positions of
//! the same constant, and a conjugated mirror is not, as the scalar may not be
//! real: the identity scaled is a scalar matrix.
template <sparsity_pattern auto Pattern>
inline constexpr auto pattern_scaled{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    return Pattern;
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::scaled_operation<Pattern>>;
  }
}()};

//! @brief The transposed pattern.
//!
//! @details Of a pattern of stored elements of its own, its transposed
//! positions. Otherwise, the structure of the transposed matrix found from the
//! symbolic values of its positions: the transposed matrix of a symmetric one
//! is symmetric, of a skew-symmetric one skew-symmetric.
template <sparsity_pattern auto Pattern>
inline constexpr auto pattern_transpose{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Pattern>) {
    return sparse_linear_algebra::internal::to_pattern<
        Pattern.columns, Pattern.rows,
        sparse_linear_algebra::internal::transpose_positions<Pattern>()>();
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::transpose_operation<Pattern>>;
  }
}()};

//! @brief The count of elementary products of a matrix product.
//!
//! @details The count of the scalar multiplications, not of the stored
//! positions of the result: several products may reach one position.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.columns == Rhs.rows)
inline constexpr std::size_t product_term_count{
    sparse_linear_algebra::internal::term_count<Lhs, Rhs>};

//! @brief The structural pattern of a matrix product.
//!
//! @details A position is listed whenever a term reaches it, even if the
//! values of the terms may cancel each other out at run time. Of patterns of
//! stored elements of their own, each a stored element of its own. Otherwise,
//! the structure of the product found from the symbolic values of its
//! positions: the identity times a symmetric matrix is symmetric, while the
//! product of two symmetric matrices is not.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.columns == Rhs.rows)
inline constexpr auto pattern_product{[] {
  if constexpr (sparse_linear_algebra::internal::is_plain<Lhs> and
                sparse_linear_algebra::internal::is_plain<Rhs>) {
    return sparse_linear_algebra::internal::to_pattern<
        Lhs.rows, Rhs.columns,
        sparse_linear_algebra::internal::product_positions<Lhs, Rhs>()>();
  } else {
    return sparse_linear_algebra::internal::structured_pattern<
        sparse_linear_algebra::internal::product_operation<Lhs, Rhs>>;
  }
}()};

//! @brief The structural rank of a pattern: the largest count of its positions
//! no two of which share a row or a column.
//!
//! @details The rank of a matrix is at most the structural rank of its
//! pattern, and equal to it for almost every value of its stored elements. A
//! square matrix of a pattern of a structural rank below its size is singular,
//! whatever the values of its stored elements.
template <sparsity_pattern auto Pattern>
inline constexpr std::size_t structural_rank{
    sparse_linear_algebra::internal::maximum_matching<Pattern>().size};

//! @brief The structural pattern of a matrix division, the quotient `x` of
//! `x * rhs = lhs`, by a square denominator of full structural rank.
//!
//! @details A position is stored whenever the solution reaches it from a stored
//! element of the numerator: a diagonal denominator keeps the numerator's
//! pattern, a triangular one closes it along its substitution, and an
//! irreducible diagonal block of the denominator's block triangular form fills
//! every row of the numerator it reaches. A position is stored even if its
//! value cancels out at run time.
template <sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Rhs.rows == Rhs.columns and Lhs.columns == Rhs.rows and
           structural_rank<Rhs> == Rhs.rows)
inline constexpr auto pattern_quotient{
    sparse_linear_algebra::internal::to_pattern<
        Lhs.rows, Rhs.columns,
        sparse_linear_algebra::internal::quotient_positions<Lhs, Rhs>()>()};

//! @brief Whether a pattern stores every position of another, of the same
//! shape.
template <sparsity_pattern auto Inner, sparsity_pattern auto Outer>
inline constexpr bool is_subset_of{[] -> bool {
  if constexpr (Inner.rows != Outer.rows or Inner.columns != Outer.columns) {
    return false;
  } else {
    return sparse_linear_algebra::internal::position_count<
               pattern_intersection<Inner, Outer>> ==
           sparse_linear_algebra::internal::position_count<Inner>;
  }
}()};

//! @brief Whether a pattern is square and stores the transposed position of
//! each of its positions.
//!
//! @details A symmetric matrix has a structurally symmetric pattern, but a
//! structurally symmetric pattern does not make its matrix symmetric: the
//! values of the stored elements are not constrained. A rectangular pattern is
//! not structurally symmetric.
template <sparsity_pattern auto Pattern>
inline constexpr bool is_structurally_symmetric{
    is_subset_of<pattern_transpose<Pattern>, Pattern>};

//! @brief The structural pattern of the Cholesky factor `L` of a symmetric
//! positive definite matrix `A = L * transposed(L)`, from the pattern of `A`.
//!
//! @details The factor is lower triangular. It stores the diagonal, the
//! positions of the lower triangle of the pattern, and the positions the
//! elimination fills in. The factor `L` of `A = L * D * transposed(L)`, of a
//! diagonal `D`, has the same pattern. A position is stored even if its value
//! cancels out at run time. The factorization of a positive definite matrix
//! does not pivot: unlike that of a division, the pattern of the factor does
//! not depend on the values of the matrix.
//!
//! The pattern is structurally symmetric and stores its diagonal: a positive
//! definite matrix is symmetric and has a positive diagonal, which a structural
//! zero can never hold.
//!
//! @note The rows and the columns keep the order of the pattern: no
//! permutation reduces the fill-in, so the order of the rows and the columns
//! decides it. The same pattern factors without fill-in when its densest rows
//! and columns come last, and fills the whole lower triangle when they come
//! first.
template <sparsity_pattern auto Pattern>
  requires(is_structurally_symmetric<Pattern> and
           is_subset_of<diagonal<Pattern.rows>, Pattern>)
inline constexpr auto pattern_cholesky{
    sparse_linear_algebra::internal::to_pattern<
        Pattern.rows, Pattern.columns,
        sparse_linear_algebra::internal::cholesky_positions<Pattern>()>()};

//! @}
} // namespace fcarouge::sparse

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_ALGEBRA_HPP
