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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_HPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_HPP

//! @file
//! @brief Compile-time sparsity pattern linear algebra.
//!
//! @details The positions of the stored elements are part of the matrix type.
//! Every other element is a structural zero: it occupies no memory and costs no
//! operation. Each operation computes the pattern of its result, and the exact
//! arithmetic terms it needs, at compile time. There is no memory allocation,
//! no exception, no input-output, and every operation is `constexpr`. A pattern
//! without a structural zero behaves as any dense storage.
//!
//! @note Freestanding compatible. The formatting support requires a hosted
//! implementation.
//!
//! @note A structural zero stays an exact zero: no term exists for it. Unlike
//! a dense computation, a non-finite operand does not propagate through it, for
//! example `0 * infinity` is never computed, and is not a not-a-number value.

#include "sparse_linear_algebra/internal/utility.hpp"
#include "sparse_linear_algebra/pattern.hpp"
#include "sparse_linear_algebra/pattern_algebra.hpp"
#include "sparse_linear_algebra_forward.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <type_traits>

namespace fcarouge {
//! @name Types
//! @{

//! @brief Compile-time sparsity pattern matrix.
//!
//! @details Stores only the stored elements of the pattern, in the row-major
//! order of their first positions, in place. Every other position is a
//! structural constant, a structural zero when not listed: it occupies no
//! memory and costs no operation. Several positions may read the same stored
//! element, as is, negated, or conjugated: a symmetric matrix stores its upper
//! triangle only. A read of a structural constant yields its value. A
//! structural constant has no element to refer to, nor a position reading its
//! stored element negated or conjugated, so no write can reach it and no value
//! can be lost: a write to it does not compile. A write to a position reading
//! its stored element as is writes the element every position reading it
//! shares: the last write wins. A pattern without a structural constant or a
//! shared element behaves as any dense storage.
//!
//! @tparam Type The matrix element type.
//! @tparam Pattern The sparsity pattern of the matrix.
template <typename Type, auto Pattern>
  requires sparsity_pattern<decltype(Pattern)>
class sparse_matrix
    : public sparse_linear_algebra::internal::storage<Type, Pattern> {
public:
  //! @name Public Member Variables
  //! @{

  //! @brief The sparsity pattern of the matrix.
  static constexpr auto structure{Pattern};

  //! @brief The stored elements, zero-initialized, in the row-major order of
  //! their first positions.
  using sparse_linear_algebra::internal::storage<Type, Pattern>::values;

  //! @}

  //! @name Public Member Functions
  //! @{

  //! @brief Construct a zero matrix.
  constexpr sparse_matrix() = default;

  //! @brief Construct from every row, in order, each a braced list of the value
  //! of every column: the matrix as it reads.
  //!
  //! @details The first position of each stored element is exactly of the
  //! element type, another position reading it is the `_m` placeholder, each
  //! structural constant is its `_c` literal, `1_c`, and a structural zero is
  //! `0_c` or `0_o`: a value at a structural constant or a mirrored position,
  //! even a zero, does not compile, nor does a placeholder at the first
  //! position of a stored element.
  //!
  //! @complexity Linear in the count of positions.
  using sparse_linear_algebra::internal::storage<Type, Pattern>::storage;

  //! @brief Construct from every stored element, in the row-major order of
  //! their first positions.
  //!
  //! @details Each element is exactly of the element type, and there is at
  //! least one: a structural constant takes no value, nor a mirrored position.
  //!
  //! @param stored The stored elements, in the row-major order of their first
  //! positions.
  template <std::same_as<Type>... Values>
    requires(sizeof...(Values) == Pattern.stored and Pattern.stored > 0)
  constexpr explicit sparse_matrix(const Values &...stored);

  //! @brief Convert from a matrix whose every value this pattern represents,
  //! which cannot lose an element.
  //!
  //! @details This pattern's structural constants are the other's, and the
  //! positions sharing a stored element of this pattern read the same stored
  //! element of the other the same way, or the same structural constants: a
  //! symmetric matrix converts to a dense one, and not the other way around.
  //! Between patterns of stored elements of their own only, the other
  //! pattern's positions are all stored by this one, whose other positions are
  //! zero.
  //!
  //! @param other The matrix of a pattern this pattern represents.
  template <auto Other>
    requires(sparsity_pattern<decltype(Other)> and
             sparse_linear_algebra::internal::is_representable<Other, Pattern>)
  constexpr explicit(false)
      sparse_matrix(const sparse_matrix<Type, Other> &other);

  //! @brief Read the element at the given position, by value.
  //!
  //! @details A structural constant reads as its value, a structural zero as
  //! a zero of the element type, a mirrored position as its stored element,
  //! negated or conjugated as it reads it.
  //!
  //! @param row The row of the element.
  //! @param column The column of the element.
  //!
  //! @complexity Logarithmic in the count of listed positions. Constant for a
  //! dense storage.
  [[nodiscard]] constexpr auto operator[](std::size_t row,
                                          std::size_t column) const -> Type;

  //! @brief The element at the given position, of a pattern whose every
  //! position reads a stored element as is: every position is addressable, as
  //! in any dense storage, and the positions sharing an element refer to it.
  //!
  //! @param row The row of the element.
  //! @param column The column of the element.
  //!
  //! @complexity Constant for a dense storage, logarithmic in the count of
  //! listed positions otherwise.
  [[nodiscard]] constexpr auto operator[](std::size_t row, std::size_t column)
      -> Type &
    requires sparse_linear_algebra::internal::is_referenceable<Pattern>;

  //! @brief The stored element at the given compile-time position.
  //!
  //! @details A structural constant has nothing to refer to, nor a position
  //! reading its stored element negated or conjugated, and no such access. The
  //! position's type is the standard type of the compile-time index of a
  //! linear algebra library, for a generic access by position.
  //!
  //! @tparam Row The row of the element.
  //! @tparam Column The column of the element.
  //!
  //! @param row The compile-time row of the element.
  //! @param column The compile-time column of the element.
  //!
  //! @complexity Constant.
  template <std::size_t Row, std::size_t Column>
    requires(sparse_linear_algebra::internal::reads_as_is<Pattern, Row, Column>)
  [[nodiscard]] constexpr auto
  operator[](std::integral_constant<std::size_t, Row> row,
             std::integral_constant<std::size_t, Column> column) -> Type &;

  //! @brief Read the element at the given compile-time position, by value.
  //!
  //! @details A structural constant reads as its value, a mirrored position as
  //! its stored element, negated or conjugated as it reads it. The position's
  //! type is the standard type of the compile-time index of a linear algebra
  //! library, for a generic read by position. Selected for a structural
  //! constant, or a negated or conjugated position, of a modifiable matrix
  //! too: the read is a value, not a reference, so that an assignment to the
  //! element of an arithmetic type, a write that would be lost, does not
  //! compile.
  //!
  //! @tparam Row The row of the element.
  //! @tparam Column The column of the element.
  //!
  //! @param row The compile-time row of the element.
  //! @param column The compile-time column of the element.
  //!
  //! @complexity Constant.
  template <std::size_t Row, std::size_t Column>
    requires(Row < Pattern.rows and Column < Pattern.columns)
  [[nodiscard]] constexpr auto
  operator[](std::integral_constant<std::size_t, Row> row,
             std::integral_constant<std::size_t, Column> column) const -> Type;

  //! @brief The stored element at the given compile-time position.
  //!
  //! @details A structural constant has nothing to refer to, nor a position
  //! reading its stored element negated or conjugated, and no such access: the
  //! read-only overload reads it, by value. A position sharing its stored
  //! element refers to it: the last write wins.
  //!
  //! @tparam Row The row of the element.
  //! @tparam Column The column of the element.
  //!
  //! @complexity Constant.
  template <std::size_t Row, std::size_t Column>
    requires(sparse_linear_algebra::internal::reads_as_is<Pattern, Row, Column>)
  [[nodiscard]] constexpr auto at() -> Type &;

  //! @brief Read the element at the given compile-time position, by value.
  //!
  //! @details A structural constant reads as its value, a mirrored position as
  //! its stored element, negated or conjugated as it reads it. Selected for a
  //! structural constant, or a negated or conjugated position, of a modifiable
  //! matrix too: the read is a value, not a reference, so that an assignment to
  //! the element of an arithmetic type, a write that would be lost, does not
  //! compile.
  //!
  //! @tparam Row The row of the element.
  //! @tparam Column The column of the element.
  //!
  //! @complexity Constant.
  template <std::size_t Row, std::size_t Column>
    requires(Row < Pattern.rows and Column < Pattern.columns)
  [[nodiscard]] constexpr auto at() const -> Type;

  //! @}
};

//! @}

//! @name Literals
//! @{

namespace literals {
//! @brief The structural zero literal, the value of a structural zero in a
//! construction from every row: `0_o`, or `0._o`.
//!
//! @details Does not participate in overload resolution unless the literal is
//! a zero: `1_o` does not compile.
template <char... Characters>
  requires sparse_linear_algebra::internal::is_zero_literal<Characters...>
[[nodiscard]] consteval auto operator""_o() noexcept
    -> sparse_linear_algebra::internal::structural_zero;

//! @brief The structural constant literal, the value of a structural constant
//! in a construction from every row, and of a listed position of a pattern:
//! `1_c`, `0_c`, or negated, `-1_c`.
//!
//! @details Does not participate in overload resolution unless the literal is
//! a decimal integer: `1.5_c` does not compile.
template <char... Characters>
  requires sparse_linear_algebra::internal::is_integer_literal<Characters...>
[[nodiscard]] consteval auto operator""_c() noexcept
    -> sparse::structural_constant<
        sparse_linear_algebra::internal::integer_of<Characters...>>;

//! @brief The mirror placeholder, the value of a position reading the stored
//! element of an earlier position, in a construction from every row.
inline constexpr sparse_linear_algebra::internal::mirrored_element _m{};
} // namespace literals

//! @}
} // namespace fcarouge

#include "sparse_linear_algebra/algorithm/add.tpp"
#include "sparse_linear_algebra/algorithm/divide.tpp"
#include "sparse_linear_algebra/algorithm/dot.tpp"
#include "sparse_linear_algebra/algorithm/equal_to.tpp"
#include "sparse_linear_algebra/algorithm/matrix_frob_norm.tpp"
#include "sparse_linear_algebra/algorithm/matrix_inf_norm.tpp"
#include "sparse_linear_algebra/algorithm/matrix_one_norm.tpp"
#include "sparse_linear_algebra/algorithm/minus.tpp"
#include "sparse_linear_algebra/algorithm/product.tpp"
#include "sparse_linear_algebra/algorithm/subtract.tpp"
#include "sparse_linear_algebra/algorithm/transposed.tpp"
#include "sparse_linear_algebra/format.tpp"
#include "sparse_linear_algebra/literals.tpp"
#include "sparse_linear_algebra/sparse_linear_algebra.tpp"

namespace fcarouge {
//! @name Algorithms
//! @{

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires((Lhs.rows == 1 or Lhs.columns == 1) and
           (Rhs.rows == 1 or Rhs.columns == 1) and
           Lhs.rows * Lhs.columns == Rhs.rows * Rhs.columns)
[[nodiscard]] constexpr auto dot(const sparse_matrix<Type, Lhs> &lhs,
                                 const sparse_matrix<Type, Rhs> &rhs) -> Type;

template <std::floating_point Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
matrix_frob_norm(const sparse_matrix<Type, Pattern> &value) -> Type;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
matrix_inf_norm(const sparse_matrix<Type, Pattern> &value) -> Type;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
matrix_one_norm(const sparse_matrix<Type, Pattern> &value) -> Type;

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
[[nodiscard]] constexpr auto operator==(const sparse_matrix<Type, Lhs> &lhs,
                                        const sparse_matrix<Type, Rhs> &rhs)
    -> bool;

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
[[nodiscard]] constexpr auto operator+(const sparse_matrix<Type, Lhs> &lhs,
                                       const sparse_matrix<Type, Rhs> &rhs)
    -> sparse_matrix<Type, sparse::pattern_sum<Lhs, Rhs>>;

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.rows == Rhs.rows and Lhs.columns == Rhs.columns)
[[nodiscard]] constexpr auto operator-(const sparse_matrix<Type, Lhs> &lhs,
                                       const sparse_matrix<Type, Rhs> &rhs)
    -> sparse_matrix<Type, sparse::pattern_difference<Lhs, Rhs>>;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
operator-(const sparse_matrix<Type, Pattern> &value)
    -> sparse_matrix<Type, sparse::pattern_negation<Pattern>>;

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Lhs.columns == Rhs.rows)
[[nodiscard]] constexpr auto operator*(const sparse_matrix<Type, Lhs> &lhs,
                                       const sparse_matrix<Type, Rhs> &rhs)
    -> sparse_matrix<Type, sparse::pattern_product<Lhs, Rhs>>;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto operator*(const sparse_matrix<Type, Pattern> &lhs,
                                       const std::type_identity_t<Type> &rhs)
    -> sparse_matrix<Type, sparse::pattern_scaled<Pattern>>;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto operator*(const std::type_identity_t<Type> &lhs,
                                       const sparse_matrix<Type, Pattern> &rhs)
    -> sparse_matrix<Type, sparse::pattern_scaled<Pattern>>;

template <typename Type, sparsity_pattern auto Lhs, sparsity_pattern auto Rhs>
  requires(Rhs.rows == Rhs.columns and Lhs.columns == Rhs.rows and
           sparse::structural_rank<Rhs> == Rhs.rows)
[[nodiscard]] constexpr auto operator/(const sparse_matrix<Type, Lhs> &lhs,
                                       const sparse_matrix<Type, Rhs> &rhs)
    -> sparse_matrix<Type, sparse::pattern_quotient<Lhs, Rhs>>;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto operator/(const sparse_matrix<Type, Pattern> &lhs,
                                       const std::type_identity_t<Type> &rhs)
    -> sparse_matrix<Type, sparse::pattern_scaled<Pattern>>;

template <typename Type, sparsity_pattern auto Pattern>
[[nodiscard]] constexpr auto
transposed(const sparse_matrix<Type, Pattern> &value)
    -> sparse_matrix<Type, sparse::pattern_transpose<Pattern>>;

//! @}
} // namespace fcarouge

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_HPP
