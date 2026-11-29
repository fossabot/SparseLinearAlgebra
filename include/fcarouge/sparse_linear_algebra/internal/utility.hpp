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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP

//! @file
//! @brief The internal implementation details: the pattern computations the
//! operations derive their results and their arithmetic terms with.

#include "fcarouge/sparse_linear_algebra/pattern.hpp"
#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <array>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

#if __STDC_HOSTED__

#include <cmath>

#endif

namespace fcarouge::sparse_linear_algebra::internal {
//! @brief Whether a type is a sparse matrix.
template <typename Type> inline constexpr bool is_matrix{false};

template <typename Type, sparsity_pattern auto Pattern>
inline constexpr bool is_matrix<sparse_matrix<Type, Pattern>>{true};

//! @brief The element type of a sparse matrix.
template <typename Matrix> struct element {};

template <typename Type, sparsity_pattern auto Pattern>
struct element<sparse_matrix<Type, Pattern>> {
  using type = Type;
};

//! @brief The element type of a sparse matrix.
template <typename Matrix> using element_t = element<Matrix>::type;

//! @brief Whether a pattern stores every position, each a stored element of its
//! own: a dense row-major storage, without a structural constant.
template <auto Pattern>
inline constexpr bool is_dense{
    is_plain<Pattern> and
    sparse_linear_algebra::internal::position_count<Pattern> ==
        Pattern.rows * Pattern.columns};

//! @brief The type of the value of a structural zero in a construction from
//! every row, the result of the `_o` literal.
struct structural_zero {};

//! @brief The type of the value of a mirrored position in a construction from
//! every row, the `_m` placeholder: a position reading the stored element of
//! an earlier position.
struct mirrored_element {
  //! @brief Construct the placeholder.
  explicit mirrored_element() = default;
};

//! @brief Whether the characters of a literal spell a zero: zero digits, at
//! least one, and at most one decimal point.
template <char... Characters>
inline constexpr bool is_zero_literal{
    ((Characters == '0' or Characters == '.') and ...) and
    ((Characters == '0' ? 1 : 0) + ... + 0) >= 1 and
    ((Characters == '.' ? 1 : 0) + ... + 0) <= 1};

//! @brief Whether the characters of a literal spell a decimal integer of at
//! most 18 digits, which a `std::int64_t` holds.
template <char... Characters>
inline constexpr bool is_integer_literal{
    sizeof...(Characters) >= 1 and sizeof...(Characters) <= 18 and
    ((Characters >= '0' and Characters <= '9') and ...)};

//! @brief The value of the decimal integer the characters of a literal spell.
template <char... Characters>
inline constexpr std::int64_t integer_of{[] -> std::int64_t {
  std::int64_t result{0};

  ((result = (result * 10) + (Characters - '0')), ...);

  return result;
}()};

//! @brief For each stored element of a pattern, its first position, in
//! row-major order, which reads it as is.
template <auto Pattern>
inline constexpr auto first_positions{[] {
  std::array<sparse::position, Pattern.stored> result{};
  std::array<bool, Pattern.stored> seen{};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    const sparse::element &value{Pattern.elements[i]};

    if (not value.constant and not seen[value.slot]) {
      seen[value.slot] = true;
      result[value.slot] = Pattern.positions[i];
    }
  }

  return result;
}()};

//! @brief What a linear position of a pattern takes in a construction from
//! every row: the first position of a stored element a value, another position
//! of a stored element the `_m` placeholder, a structural constant its `_c`
//! literal.
//!
//! @details An integer rather than an enumeration, for clang-tidy, which takes
//! an enumeration template argument of a variable template's initializer for a
//! C-style cast.
template <auto Pattern, std::size_t Position>
inline constexpr int given_kind{[] -> int {
  constexpr std::size_t row{Position / Pattern.columns};
  constexpr std::size_t column{Position % Pattern.columns};
  constexpr sparse::element value{Pattern.element_at(row, column)};

  if constexpr (value.constant) {
    return 2;
  } else {
    return first_positions<Pattern>[value.slot] == sparse::position{row, column}
               ? 0
               : 1;
  }
}()};

//! @brief The value of the structural constant of a linear position of a
//! pattern, zero for a stored element.
template <auto Pattern, std::size_t Position>
inline constexpr std::int64_t constant_at{
    Pattern.element_at(Position / Pattern.columns, Position % Pattern.columns)
        .value};

//! @brief Whether a value may be given at a linear position of a pattern: the
//! first position of a stored element only takes a value of exactly the
//! element type, another position of a stored element the `_m` placeholder,
//! a structural constant its `_c` literal, or a structural zero the `_o`
//! literal.
//!
//! @details Partially specialized variable templates rather than immediately
//! invoked templated lambdas, for the constraints' evaluation by MSVC.
template <typename Value, typename Type, auto Pattern, std::size_t Position,
          int Kind = given_kind<Pattern, Position>>
inline constexpr bool is_given_at{std::same_as<Value, Type>};

template <typename Value, typename Type, auto Pattern, std::size_t Position>
inline constexpr bool is_given_at<Value, Type, Pattern, Position, 1>{
    std::same_as<Value, mirrored_element>};

template <typename Value, typename Type, auto Pattern, std::size_t Position>
inline constexpr bool is_given_at<Value, Type, Pattern, Position, 2>{
    std::same_as<Value,
                 sparse::structural_constant<constant_at<Pattern, Position>>> or
    (constant_at<Pattern, Position> == 0 and
     std::same_as<Value, structural_zero>)};

template <typename Type, auto Pattern, std::size_t Row, typename Columns,
          typename... Values>
inline constexpr bool are_given_in_row_at{false};

template <typename Type, auto Pattern, std::size_t Row, std::size_t... Columns,
          typename... Values>
inline constexpr bool are_given_in_row_at<
    Type, Pattern, Row, std::index_sequence<Columns...>, Values...>{
    (is_given_at<Values, Type, Pattern, Row * Pattern.columns + Columns> and
     ...)};

//! @brief Whether the values may be given at every column of a row of a
//! pattern, in order.
template <typename Type, auto Pattern, std::size_t Row, typename... Values>
inline constexpr bool are_given_in_row{
    are_given_in_row_at<Type, Pattern, Row, std::index_sequence_for<Values...>,
                        Values...>};

//! @brief The count of stored elements whose first position is in a row of a
//! pattern: the values the row gives.
template <auto Pattern, std::size_t Row>
inline constexpr std::size_t stored_in_row{[] consteval -> std::size_t {
  std::size_t count{0};

  for (const sparse::position &first : first_positions<Pattern>) {
    if (first.row == Row) {
      ++count;
    }
  }

  return count;
}()};

//! @brief Write a given value into the next stored element, unless it is a
//! placeholder: the stored elements are the values given at their first
//! positions, in row-major order.
template <typename Type, std::size_t Count, typename Value>
constexpr void store_given(std::array<Type, Count> &stored, std::size_t &index,
                           const Value &value) {
  if constexpr (std::same_as<Value, Type>) {
    stored[index] = value;
    ++index;
  }
}

//! @brief Append the stored elements of a row to the stored elements of a
//! matrix.
template <typename Type, std::size_t Count, std::size_t RowCount>
constexpr void append_row(std::array<Type, Count> &stored, std::size_t &index,
                          const std::array<Type, RowCount> &elements) {
  for (const Type &element : elements) {
    stored[index] = element;
    ++index;
  }
}

//! @brief The stored elements whose first position is in a row of a matrix,
//! given at every column: a value of exactly the element type at the first
//! position of a stored element, the `_m` placeholder at another of its
//! positions, the `_c` literal of a structural constant, or the `0_o` literal
//! at a structural zero.
//!
//! @details Implicitly constructed from a braced row of a matrix declaration.
template <typename Type, auto Pattern, std::size_t Row> struct row {
  //! @brief The stored elements of the row, in column order.
  std::array<Type, stored_in_row<Pattern, Row>> elements{};

  //! @brief Construct from the value of every column of the row.
  template <typename... Values>
    requires(sizeof...(Values) == Pattern.columns and
             are_given_in_row<Type, Pattern, Row, Values...>)
  constexpr explicit(false) row(const Values &...values) {
    std::size_t index{0};

    (store_given(elements, index, values), ...);
  }
};

//! @brief The conjugate of an element: by a `conj` function found by
//! argument-dependent lookup, the element itself without one, a real element.
template <typename Type>
[[nodiscard]] constexpr auto conjugate(const Type &value) -> Type {
  if constexpr (requires { conj(value); }) {
    return static_cast<Type>(conj(value));
  } else {
    return value;
  }
}

//! @brief The value of a position of a stored element, read as its element
//! says: negated, conjugated, or both.
template <sparse::element Element, typename Type>
[[nodiscard]] constexpr auto transform(const Type &value) -> Type {
  if constexpr (Element.negated and Element.conjugated) {
    return -conjugate(value);
  } else if constexpr (Element.negated) {
    return -value;
  } else if constexpr (Element.conjugated) {
    return conjugate(value);
  } else {
    return value;
  }
}

//! @brief The element of the value of an integer: its binary expansion, of
//! additions of the element one, rather than a conversion from the integer,
//! which an element type need not offer, and which may lose precision.
template <typename Type>
[[nodiscard]] consteval auto from_integer(std::int64_t value) -> Type {
  const Type one(1);
  Type result{};
  Type power{one};
  std::uint64_t magnitude{value < 0
                              ? static_cast<std::uint64_t>(-(value + 1)) + 1
                              : static_cast<std::uint64_t>(value)};

  while (magnitude > 0) {
    if ((magnitude & 1U) != 0) {
      result = result + power;
    }

    power = power + power;
    magnitude >>= 1U;
  }

  return value < 0 ? -result : result;
}

//! @brief The value of a structural constant, of the element type.
template <typename Type, std::int64_t Value>
inline constexpr Type constant_value{from_integer<Type>(Value)};

//! @brief The value of a position of a matrix, of its stored elements: a
//! structural constant, or a stored element read as its element says.
template <auto Pattern, std::size_t Row, std::size_t Column, typename Type,
          std::size_t Count>
[[nodiscard]] constexpr auto read(const std::array<Type, Count> &values)
    -> Type {
  static constexpr sparse::element value{Pattern.element_at(Row, Column)};

  if constexpr (value.constant and value.value == 0) {
    return Type{};
  } else if constexpr (value.constant) {
    return constant_value<Type, value.value>;
  } else {
    return transform<value>(values[value.slot]);
  }
}

//! @brief The count of rows of a pattern.
//!
//! @details Named, for CppCheck, which misparses a member access in a template
//! argument list.
template <auto Pattern> inline constexpr std::size_t row_count{Pattern.rows};

//! @brief The count of columns of a pattern.
//!
//! @details Named, for CppCheck, which misparses a member access in a template
//! argument list.
template <auto Pattern>
inline constexpr std::size_t column_count{Pattern.columns};

//! @brief For each row of a pattern, the index of its first stored element,
//! then the count of stored elements: the stored elements of a row are
//! contiguous, from its bound to the next.
template <auto Pattern>
inline constexpr auto row_bounds{
    [] -> std::array<std::size_t, row_count<Pattern> + 1> {
      std::array<std::size_t, row_count<Pattern> + 1> result{};

      for (std::size_t row{0}; row <= Pattern.rows; ++row) {
        result[row] = Pattern.lower_bound({row, 0});
      }

      return result;
    }()};

//! @brief The storage of a matrix, and its construction from every row.
//!
//! @details A base of the matrix: the parameters of the construction from every
//! row are of a type each, the pack expansion of the rows of the pattern.
template <typename Type, auto Pattern,
          typename Rows = std::make_index_sequence<row_count<Pattern>>>
struct storage;

template <typename Type, auto Pattern, std::size_t... Rows>
struct storage<Type, Pattern, std::index_sequence<Rows...>> {
  //! @brief The stored elements, zero-initialized, in row-major order.
  std::array<Type, Pattern.stored> values{};

  //! @brief Construct a zero matrix.
  constexpr storage() = default;

  //! @brief Construct from every row, in order.
  //!
  //! @param rows The rows, each of the value of every column.
  constexpr explicit storage(const row<Type, Pattern, Rows> &...rows) {
    std::size_t index{0};

    (append_row(values, index, rows.elements), ...);
  }
};

//! @brief A growing list of positions, of a known maximum size, from which the
//! pattern of an operation's result is sized.
template <std::size_t Capacity> struct position_list {
  std::array<sparse::position, (Capacity > 0 ? Capacity : 1)> items{};
  std::size_t size{0};

  constexpr void push(sparse::position value) {
    items[size] = value;
    ++size;
  }
};

//! @brief The pattern of the positions of a list.
//!
//! @details The list is in row-major order: the construction of the pattern
//! verifies it in linear time.
template <std::size_t Rows, std::size_t Columns, auto List>
[[nodiscard]] consteval auto to_pattern()
    -> sparse::pattern<Rows, Columns, List.size> {
  if constexpr (List.size == 0) {
    return sparse::pattern{sparse::shape<Rows, Columns>};
  } else {
    std::array<sparse::position, List.size> items{};

    for (std::size_t i{0}; i < List.size; ++i) {
      items[i] = List.items[i];
    }

    return sparse::pattern<Rows, Columns, List.size>{
        sparse::shape<Rows, Columns>, sorted_positions, items};
  }
}

//! @brief Merge two patterns, keeping the positions of both, or only those in
//! common, in ascending order.
template <auto Lhs, auto Rhs, bool KeepAll>
[[nodiscard]] consteval auto merge_positions() {
  position_list<sparse_linear_algebra::internal::position_count<Lhs> +
                sparse_linear_algebra::internal::position_count<Rhs>>
      list;
  std::size_t i{0};
  std::size_t j{0};

  while (i < sparse_linear_algebra::internal::position_count<Lhs> ||
         j < sparse_linear_algebra::internal::position_count<Rhs>) {
    if (j == sparse_linear_algebra::internal::position_count<Rhs> ||
        (i < sparse_linear_algebra::internal::position_count<Lhs> &&
         Lhs.positions[i] < Rhs.positions[j])) {
      if constexpr (KeepAll) {
        list.push(Lhs.positions[i]);
      }
      ++i;
    } else if (i == sparse_linear_algebra::internal::position_count<Lhs> ||
               Rhs.positions[j] < Lhs.positions[i]) {
      if constexpr (KeepAll) {
        list.push(Rhs.positions[j]);
      }
      ++j;
    } else {
      list.push(Lhs.positions[i]);
      ++i;
      ++j;
    }
  }

  return list;
}

//! @brief For each stored element of a pattern, the index of its position in
//! the transposed pattern.
//!
//! @details A counting sort of the positions by column: ascending rows within
//! each column are already what the transposed row-major order requires.
//! Linear in the count of stored elements and of columns, rather than a pass
//! over the stored elements for each column, which exceeds Clang's default
//! constant evaluation step limit on large patterns.
template <auto Pattern>
inline constexpr auto transpose_places{[] {
  std::array<std::size_t, column_count<Pattern> + 1> next{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Pattern>; ++i) {
    ++next[Pattern.positions[i].column + 1];
  }

  for (std::size_t column{0}; column < Pattern.columns; ++column) {
    next[column + 1] += next[column];
  }

  std::array<std::size_t,
             sparse_linear_algebra::internal::position_count<Pattern>>
      result{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Pattern>; ++i) {
    result[i] = next[Pattern.positions[i].column];
    ++next[Pattern.positions[i].column];
  }

  return result;
}()};

//! @brief The positions of a transposed pattern, in ascending order.
template <auto Pattern> [[nodiscard]] consteval auto transpose_positions() {
  position_list<sparse_linear_algebra::internal::position_count<Pattern>> list;

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Pattern>; ++i) {
    list.items[transpose_places<Pattern>[i]] = {Pattern.positions[i].column,
                                                Pattern.positions[i].row};
  }

  list.size = sparse_linear_algebra::internal::position_count<Pattern>;

  return list;
}

//! @brief The count of elementary products of a matrix product.
template <auto Lhs, auto Rhs>
inline constexpr std::size_t term_count{[] -> std::size_t {
  constexpr const auto &bounds{row_bounds<Rhs>};
  std::size_t result{0};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Lhs>; ++i) {
    const std::size_t row{Lhs.positions[i].column};

    result += bounds[row + 1] - bounds[row];
  }

  return result;
}()};

//! @brief The count of 64-bit words of a row of reached columns.
template <auto Pattern>
inline constexpr std::size_t word_count{(Pattern.columns + 63) / 64};

//! @brief For each row of a matrix product, the set of its columns reached by
//! at least one term, a bit per column.
//!
//! @details A row of the product reaches the union of the rows of `Rhs` that
//! the stored elements of the same row of `Lhs` select. Linear in the count of
//! stored elements of both patterns, a word of columns at a time, rather than
//! in the count of terms, which exceeds Clang's default constant evaluation
//! step limit on large patterns.
template <auto Lhs, auto Rhs> [[nodiscard]] consteval auto reached_columns() {
  using row_set = std::array<std::uint64_t, word_count<Rhs>>;

  std::array<row_set, row_count<Rhs>> selected{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Rhs>; ++i) {
    const auto [row, column]{Rhs.positions[i]};

    selected[row][column / 64] |= std::uint64_t{1} << (column % 64);
  }

  std::array<row_set, row_count<Lhs>> result{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<Lhs>; ++i) {
    const auto [row, inner]{Lhs.positions[i]};

    for (std::size_t word{0}; word < word_count<Rhs>; ++word) {
      result[row][word] |= selected[inner][word];
    }
  }

  return result;
}

//! @brief The count of positions reached by at least one term of a matrix
//! product.
template <auto Lhs, auto Rhs>
inline constexpr std::size_t product_position_count{[] -> std::size_t {
  std::size_t result{0};

  for (const auto &row : reached_columns<Lhs, Rhs>()) {
    for (const std::uint64_t word : row) {
      result += static_cast<std::size_t>(std::popcount(word));
    }
  }

  return result;
}()};

//! @brief The positions reached by at least one term of a matrix product.
template <auto Lhs, auto Rhs> [[nodiscard]] consteval auto product_positions() {
  position_list<product_position_count<Lhs, Rhs>> list;
  const auto reached{reached_columns<Lhs, Rhs>()};

  for (std::size_t row{0}; row < Lhs.rows; ++row) {
    for (std::size_t column{0}; column < Rhs.columns; ++column) {
      if (((reached[row][column / 64] >> (column % 64)) & 1U) != 0) {
        list.push({row, column});
      }
    }
  }

  return list;
}

//! @brief For each position of `To`, its stored element index in `From`, or
//! `absent`.
//!
//! @details Both patterns store their positions in ascending order: a single
//! merge of their positions finds every index, linear in their counts of
//! stored elements, rather than a search per position, which exceeds Clang's
//! default constant evaluation step limit on large patterns.
template <auto From, auto To>
inline constexpr auto projection{[] {
  std::array<std::size_t, sparse_linear_algebra::internal::position_count<To>>
      result{};
  std::size_t index{0};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<To>; ++i) {
    while ((index < sparse_linear_algebra::internal::position_count<From>) and
           (From.positions[index] < To.positions[i])) {
      ++index;
    }

    result[i] =
        (index < sparse_linear_algebra::internal::position_count<From>) and
                (From.positions[index] == To.positions[i])
            ? index
            : sparse::absent;
  }

  return result;
}()};

//! @brief An elementary product of a matrix product, or of a dot product: the
//! index of the result element it accumulates into, and the indexes of its two
//! factors. Or an element of an element-wise operation: the index of its result
//! element, and the indexes of its two operands.
struct term {
  std::size_t result{0};
  std::size_t lhs{0};
  std::size_t rhs{0};
};

//! @brief The most elementary products a fold expression expands.
//!
//! @details An operation expands its table of elementary products at compile
//! time, each product a separate expression of compile-time indexes, in fold
//! expressions of at most this many products: Clang 20 rejects a fold
//! expression beyond its expression nesting limit, 256, and each fold
//! expression is one instantiation, so the compile-time cost stays linear in
//! the products.
inline constexpr std::size_t fold_size{256};

//! @brief The count of fold expressions expanding the given count of products.
template <std::size_t Count>
inline constexpr std::size_t fold_count{(Count + fold_size - 1) / fold_size};

//! @brief The count of products of the given fold expression of the given
//! count of products.
template <std::size_t Count, std::size_t Fold>
inline constexpr std::size_t fold_term_count{
    Count - (Fold * fold_size) < fold_size ? Count - (Fold * fold_size)
                                           : fold_size};

//! @brief The counts of positions of a pattern stored by both of two other
//! patterns, by the left one only, and by the right one only.
struct stored_counts {
  std::size_t both{0};
  std::size_t lhs_only{0};
  std::size_t rhs_only{0};
};

//! @brief The counts of positions of `To` stored by both `Lhs` and `Rhs`, by
//! `Lhs` only, and by `Rhs` only.
template <auto Lhs, auto Rhs, auto To>
inline constexpr stored_counts stored_count{[] -> stored_counts {
  constexpr const auto &lhs_indexes{projection<Lhs, To>};
  constexpr const auto &rhs_indexes{projection<Rhs, To>};
  stored_counts result{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<To>; ++i) {
    const bool in_lhs{lhs_indexes[i] != sparse::absent};
    const bool in_rhs{rhs_indexes[i] != sparse::absent};

    if (in_lhs and in_rhs) {
      ++result.both;
    } else if (in_lhs) {
      ++result.lhs_only;
    } else if (in_rhs) {
      ++result.rhs_only;
    }
  }

  return result;
}()};

//! @brief The elements of an element-wise operation, grouped by the operands
//! storing them.
template <stored_counts Counts> struct stored_table {
  std::array<term, Counts.both> both{};
  std::array<term, Counts.lhs_only> lhs_only{};
  std::array<term, Counts.rhs_only> rhs_only{};
};

//! @brief The positions of `To` stored by both `Lhs` and `Rhs`, by `Lhs` only,
//! and by `Rhs` only: for each, its stored element index in `To`, in `Lhs`, and
//! in `Rhs`, an index of an operand not storing it being `absent`.
//!
//! @details An element-wise operation walks each group, with no run-time branch
//! on `absent`, and never reads an `absent` index.
template <auto Lhs, auto Rhs, auto To>
inline constexpr auto stored_terms{[] {
  constexpr const auto &lhs_indexes{projection<Lhs, To>};
  constexpr const auto &rhs_indexes{projection<Rhs, To>};
  stored_table<stored_count<Lhs, Rhs, To>> result{};
  stored_counts index{};

  for (std::size_t i{0};
       i < sparse_linear_algebra::internal::position_count<To>; ++i) {
    const term element{
        .result = i, .lhs = lhs_indexes[i], .rhs = rhs_indexes[i]};
    const bool in_lhs{element.lhs != sparse::absent};
    const bool in_rhs{element.rhs != sparse::absent};

    if (in_lhs and in_rhs) {
      result.both[index.both] = element;
      ++index.both;
    } else if (in_lhs) {
      result.lhs_only[index.lhs_only] = element;
      ++index.lhs_only;
    } else if (in_rhs) {
      result.rhs_only[index.rhs_only] = element;
      ++index.rhs_only;
    }
  }

  return result;
}()};

//! @brief The position along a vector of the given stored element.
template <auto Pattern>
[[nodiscard]] constexpr auto vector_index(std::size_t i) -> std::size_t {
  return (Pattern.positions[i].row * Pattern.columns) +
         Pattern.positions[i].column;
}

//! @brief The elementary products of the dot product of two vectors, of the
//! same size and of any orientation.
template <auto Lhs, auto Rhs>
inline constexpr auto dot_terms{[] {
  constexpr std::size_t count{[] -> std::size_t {
    std::size_t result{0};

    for (std::size_t i{0}, j{0};
         (i < sparse_linear_algebra::internal::position_count<Lhs>) &&
         (j < sparse_linear_algebra::internal::position_count<Rhs>);) {
      if (vector_index<Lhs>(i) < vector_index<Rhs>(j)) {
        ++i;
      } else if (vector_index<Rhs>(j) < vector_index<Lhs>(i)) {
        ++j;
      } else {
        ++result;
        ++i;
        ++j;
      }
    }

    return result;
  }()};
  std::array<term, count> result{};
  std::size_t index{0};

  for (std::size_t i{0}, j{0};
       (i < sparse_linear_algebra::internal::position_count<Lhs>) &&
       (j < sparse_linear_algebra::internal::position_count<Rhs>);) {
    if (vector_index<Lhs>(i) < vector_index<Rhs>(j)) {
      ++i;
    } else if (vector_index<Rhs>(j) < vector_index<Lhs>(i)) {
      ++j;
    } else {
      result[index] = {.result = index, .lhs = i, .rhs = j};
      ++index;
      ++i;
      ++j;
    }
  }

  return result;
}()};

//! @brief A maximum matching of the rows and the columns of a pattern: the row
//! matched to each column, or `absent`, and the count of matched pairs.
template <std::size_t Columns> struct matching {
  std::array<std::size_t, Columns> row{};
  std::size_t size{0};
};

//! @brief Match a row to a column, by an augmenting path: a breadth-first
//! search of the columns reachable from the row through the rows of the columns
//! already matched, until a column not matched, then the reassignment of the
//! columns of the path, each to the row it was reached from.
template <auto Pattern>
[[nodiscard]] consteval auto augment(std::size_t start,
                                     matching<Pattern.columns> &matched)
    -> bool {
  std::array<bool, Pattern.columns> visited{};
  std::array<std::size_t, Pattern.columns> previous{};
  std::array<std::size_t, Pattern.columns> queue{};
  std::size_t head{0};
  std::size_t tail{0};
  std::size_t row{start};
  std::size_t from{sparse::absent};

  while (row != sparse::absent) {
    const std::size_t end{Pattern.lower_bound({row + 1, 0})};

    for (std::size_t i{Pattern.lower_bound({row, 0})}; i < end; ++i) {
      const std::size_t column{Pattern.positions[i].column};

      if (not visited[column]) {
        visited[column] = true;
        previous[column] = from;

        if (matched.row[column] == sparse::absent) {
          for (std::size_t current{column}; current != sparse::absent;
               current = previous[current]) {
            matched.row[current] = previous[current] == sparse::absent
                                       ? start
                                       : matched.row[previous[current]];
          }

          return true;
        }

        queue[tail] = column;
        ++tail;
      }
    }

    row = sparse::absent;

    if (head < tail) {
      from = queue[head];
      row = matched.row[from];
      ++head;
    }
  }

  return false;
}

//! @brief A maximum matching of the rows and the columns of a pattern.
//!
//! @details The stored diagonal positions are matched first, so that a pattern
//! storing its diagonal keeps it, then each row left is matched by an
//! augmenting path.
template <auto Pattern>
[[nodiscard]] consteval auto maximum_matching() -> matching<Pattern.columns> {
  matching<Pattern.columns> result{};
  std::array<bool, Pattern.rows> placed{};

  for (std::size_t column{0}; column < Pattern.columns; ++column) {
    result.row[column] = sparse::absent;
  }

  for (std::size_t row{0}; row < Pattern.rows; ++row) {
    if (row < Pattern.columns && Pattern.stores(row, row)) {
      result.row[row] = row;
      placed[row] = true;
      ++result.size;
    }
  }

  for (std::size_t row{0}; row < Pattern.rows; ++row) {
    if (not placed[row] && augment<Pattern>(row, result)) {
      ++result.size;
    }
  }

  return result;
}

//! @brief The block triangular form of the system `x * rhs = lhs`, of a square
//! denominator of full structural rank, read as the system `rhsᵀ * xᵀ = lhsᵀ`
//! of an equation per column of the denominator and an unknown per row.
//!
//! @details Each unknown is matched to an equation storing it, the diagonal of
//! the permuted system. An unknown depends on the other unknowns its matched
//! equation stores. The blocks are the strongly connected components of these
//! dependencies, listed in the order of their solution: a block only depends
//! on the blocks before it.
template <std::size_t Size> struct block_triangular {
  //! @brief The equation, the column of the denominator, of each unknown.
  std::array<std::size_t, Size> equation{};

  //! @brief The unknowns, block by block, in the order of their solution.
  std::array<std::size_t, Size> order{};

  //! @brief The index of each unknown in the order.
  std::array<std::size_t, Size> rank{};

  //! @brief The block of each unknown.
  std::array<std::size_t, Size> block{};

  //! @brief The index in the order of the first unknown of each block, and the
  //! end of the last block.
  std::array<std::size_t, Size + 1> begin{};

  //! @brief The count of blocks.
  std::size_t blocks{0};
};

//! @brief The state of the search for the strongly connected components of the
//! dependencies of the unknowns: Tarjan's algorithm.
template <std::size_t Size> struct component_search {
  std::array<std::size_t, Size> index{};
  std::array<std::size_t, Size> lowest{};
  std::array<bool, Size> stacked{};
  std::array<std::size_t, Size> stack{};
  std::size_t stack_size{0};
  std::size_t visits{0};
  std::size_t ordered{0};
};

//! @brief Number an unknown in the order of its visit, and stack it.
template <std::size_t Size>
consteval void enter_component(std::size_t unknown,
                               component_search<Size> &search) {
  ++search.visits;
  search.index[unknown] = search.visits;
  search.lowest[unknown] = search.visits;
  search.stack[search.stack_size] = unknown;
  ++search.stack_size;
  search.stacked[unknown] = true;
}

//! @brief Close the block of an unknown, the first visited of its block: its
//! unknowns are the stacked ones down to it, ordered ascending.
template <std::size_t Size>
consteval void close_component(std::size_t unknown,
                               component_search<Size> &search,
                               block_triangular<Size> &result) {
  const std::size_t first{search.ordered};
  std::size_t member{sparse::absent};

  result.begin[result.blocks] = first;

  while (member != unknown) {
    --search.stack_size;
    member = search.stack[search.stack_size];
    search.stacked[member] = false;
    result.order[search.ordered] = member;
    result.block[member] = result.blocks;
    ++search.ordered;
  }

  // The unknowns of a block in ascending order: the elimination of a block
  // follows the order of the system.
  for (std::size_t i{first + 1}; i < search.ordered; ++i) {
    const std::size_t moved{result.order[i]};
    std::size_t j{i};

    while (j > first && result.order[j - 1] > moved) {
      result.order[j] = result.order[j - 1];
      --j;
    }

    result.order[j] = moved;
  }

  for (std::size_t i{first}; i < search.ordered; ++i) {
    result.rank[result.order[i]] = i;
  }

  ++result.blocks;
  result.begin[result.blocks] = search.ordered;
}

//! @brief Visit an unknown and its dependencies, the columns of the transposed
//! denominator its matched equation stores, depth first, closing a block at
//! its first visited unknown once its dependencies are closed.
//!
//! @details The depth-first search keeps its own stack of the unknowns being
//! visited, and of the next dependency of each, rather than recursing.
template <auto Transposed>
consteval void visit_component(std::size_t root,
                               component_search<Transposed.rows> &search,
                               block_triangular<Transposed.rows> &result) {
  std::array<std::size_t, Transposed.rows> visiting{};
  std::array<std::size_t, Transposed.rows> next{};
  std::size_t depth{1};

  enter_component(root, search);
  visiting[0] = root;
  next[0] = Transposed.lower_bound({result.equation[root], 0});

  while (depth > 0) {
    const std::size_t unknown{visiting[depth - 1]};
    const std::size_t end{
        Transposed.lower_bound({result.equation[unknown] + 1, 0})};

    if (next[depth - 1] < end) {
      const std::size_t dependency{
          Transposed.positions[next[depth - 1]].column};

      ++next[depth - 1];

      if (search.index[dependency] == 0) {
        enter_component(dependency, search);
        visiting[depth] = dependency;
        next[depth] = Transposed.lower_bound({result.equation[dependency], 0});
        ++depth;
      } else if (search.stacked[dependency] &&
                 search.index[dependency] < search.lowest[unknown]) {
        search.lowest[unknown] = search.index[dependency];
      }
    } else {
      if (search.lowest[unknown] == search.index[unknown]) {
        close_component(unknown, search, result);
      }

      --depth;

      if (depth > 0 &&
          search.lowest[unknown] < search.lowest[visiting[depth - 1]]) {
        search.lowest[visiting[depth - 1]] = search.lowest[unknown];
      }
    }
  }
}

//! @brief The block triangular form of the division by a square matrix of the
//! pattern, of full structural rank.
template <auto Pattern>
inline constexpr auto block_triangular_form{[] consteval {
  constexpr auto transposed{to_pattern<Pattern.columns, Pattern.rows,
                                       transpose_positions<Pattern>()>()};
  constexpr auto matched{maximum_matching<Pattern>()};
  block_triangular<Pattern.rows> result{};
  component_search<Pattern.rows> search{};

  for (std::size_t column{0}; column < Pattern.columns; ++column) {
    result.equation[matched.row[column]] = column;
  }

  for (std::size_t unknown{0}; unknown < Pattern.rows; ++unknown) {
    if (search.index[unknown] == 0) {
      visit_component<transposed>(unknown, search, result);
    }
  }

  return result;
}()};

//! @brief The rows of the quotient `x` of `x * rhs = lhs` storing each of its
//! columns, the unknowns.
//!
//! @details An unknown is reached from the columns of the numerator its matched
//! equation stores, and from the unknowns it depends on. The unknowns of a
//! block depend on each other: they are reached alike.
template <auto Lhs, auto Rhs>
inline constexpr auto quotient_reach{[] {
  constexpr auto form{block_triangular_form<Rhs>};
  constexpr auto transposed{
      to_pattern<Rhs.columns, Rhs.rows, transpose_positions<Rhs>()>()};
  constexpr auto lhs_transposed{
      to_pattern<Lhs.columns, Lhs.rows, transpose_positions<Lhs>()>()};
  std::array<std::array<bool, Lhs.rows>, Rhs.rows> result{};

  for (std::size_t block{0}; block < form.blocks; ++block) {
    std::array<bool, Lhs.rows> reached{};

    for (std::size_t k{form.begin[block]}; k < form.begin[block + 1]; ++k) {
      const std::size_t equation{form.equation[form.order[k]]};
      const std::size_t lhs_end{lhs_transposed.lower_bound({equation + 1, 0})};
      const std::size_t end{transposed.lower_bound({equation + 1, 0})};

      for (std::size_t i{lhs_transposed.lower_bound({equation, 0})};
           i < lhs_end; ++i) {
        reached[lhs_transposed.positions[i].column] = true;
      }

      for (std::size_t i{transposed.lower_bound({equation, 0})}; i < end; ++i) {
        const std::size_t dependency{transposed.positions[i].column};

        for (std::size_t row{0}; row < Lhs.rows; ++row) {
          reached[row] = reached[row] || result[dependency][row];
        }
      }
    }

    for (std::size_t k{form.begin[block]}; k < form.begin[block + 1]; ++k) {
      result[form.order[k]] = reached;
    }
  }

  return result;
}()};

//! @brief The positions of the quotient `x` of `x * rhs = lhs`, in ascending
//! order.
template <auto Lhs, auto Rhs>
[[nodiscard]] consteval auto quotient_positions() {
  constexpr auto reached{quotient_reach<Lhs, Rhs>};
  position_list<Lhs.rows * Rhs.columns> list;

  for (std::size_t row{0}; row < Lhs.rows; ++row) {
    for (std::size_t column{0}; column < Rhs.columns; ++column) {
      if (reached[column][row]) {
        list.push({row, column});
      }
    }
  }

  return list;
}

//! @brief For each row of the Cholesky factor of a pattern, the set of its
//! columns, a bit per column.
//!
//! @details The up-looking symbolic factorization: a row of the factor stores
//! its diagonal, and the columns reached from each column of the lower triangle
//! of the same row of the pattern, by climbing the elimination tree, built
//! along the way, up to the row or to a column already reached for that row.
//! The climbs of a row never visit a column twice: the computation is linear in
//! the stored positions of the factor.
template <auto Pattern> [[nodiscard]] consteval auto cholesky_columns() {
  using row_set = std::array<std::uint64_t, word_count<Pattern>>;

  std::array<row_set, row_count<Pattern>> result{};
  std::array<std::size_t, row_count<Pattern>> parent{};
  std::array<std::size_t, row_count<Pattern>> reached_by{};

  for (std::size_t row{0}; row < Pattern.rows; ++row) {
    const std::size_t end{Pattern.lower_bound({row + 1, 0})};

    parent[row] = sparse::absent;
    reached_by[row] = row;

    for (std::size_t i{Pattern.lower_bound({row, 0})};
         i < end && Pattern.positions[i].column < row; ++i) {
      for (std::size_t column{Pattern.positions[i].column};
           reached_by[column] != row; column = parent[column]) {
        if (parent[column] == sparse::absent) {
          parent[column] = row;
        }

        reached_by[column] = row;
        result[row][column / 64] |= std::uint64_t{1} << (column % 64);
      }
    }

    result[row][row / 64] |= std::uint64_t{1} << (row % 64);
  }

  return result;
}

//! @brief The count of positions of the Cholesky factor of a pattern.
template <auto Pattern>
inline constexpr std::size_t cholesky_position_count{[] -> std::size_t {
  std::size_t result{0};

  for (const auto &row : cholesky_columns<Pattern>()) {
    for (const std::uint64_t word : row) {
      result += static_cast<std::size_t>(std::popcount(word));
    }
  }

  return result;
}()};

//! @brief The positions of the Cholesky factor of a pattern, in ascending
//! order.
template <auto Pattern> [[nodiscard]] consteval auto cholesky_positions() {
  position_list<cholesky_position_count<Pattern>> list;
  const auto reached{cholesky_columns<Pattern>()};

  for (std::size_t row{0}; row < Pattern.rows; ++row) {
    for (std::size_t column{0}; column <= row; ++column) {
      if (((reached[row][column / 64] >> (column % 64)) & 1U) != 0) {
        list.push({row, column});
      }
    }
  }

  return list;
}

//! @brief The absolute value, without a hosted implementation.
template <typename Type>
[[nodiscard]] constexpr auto absolute(const Type &value) -> Type {
  return value < Type{} ? -value : value;
}

//! @brief The square root, without a hosted implementation or at compile time
//! by Newton's method, descending from above the root.
//!
//! @note The result is not guaranteed to be identical to the last digit to
//! that of `std::sqrt`.
template <std::floating_point Type>
[[nodiscard]] constexpr auto square_root(Type value) -> Type {
#if __STDC_HOSTED__
  if (not std::is_constant_evaluated()) {
    return std::sqrt(value);
  }
#endif

  // A zero, a negative, a not-a-number, or an infinite value has no iteration.
  if (not(value > Type{0}) || value > std::numeric_limits<Type>::max()) {
    return value;
  }

  Type estimate{value < Type{1} ? Type{1} : value};
  Type next{(estimate + (value / estimate)) / Type{2}};

  // The estimates decrease strictly until the root, where the iteration stops.
  while (next < estimate) {
    estimate = next;
    next = (estimate + (value / estimate)) / Type{2};
  }

  return estimate;
}

//! @brief The listed positions of a pattern, a table of their own.
//!
//! @details A run-time read of a member of a pattern, a template parameter
//! object, places the whole object in the program's data, its elements
//! included: the run-time operations read the tables they need instead.
template <auto Pattern>
inline constexpr auto positions_table{[] {
  std::array<sparse::position, position_count<Pattern>> result{};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    result[i] = Pattern.positions[i];
  }

  return result;
}()};

//! @brief The column of each listed position of a pattern.
template <auto Pattern>
inline constexpr auto columns_table{[] {
  std::array<std::size_t, position_count<Pattern>> result{};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    result[i] = Pattern.positions[i].column;
  }

  return result;
}()};

//! @brief The stored element each listed position of a pattern reads, of
//! those reading one.
template <auto Pattern>
inline constexpr auto slots_table{[] {
  std::array<std::size_t, position_count<Pattern>> result{};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    result[i] = Pattern.elements[i].slot;
  }

  return result;
}()};

//! @brief How each listed position of a pattern reads its value.
template <auto Pattern>
inline constexpr auto elements_table{[] {
  std::array<sparse::element, position_count<Pattern>> result{};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    result[i] = Pattern.elements[i];
  }

  return result;
}()};

//! @brief The index of a listed position of a pattern, or `absent` for a
//! position not listed.
//!
//! @complexity Logarithmic in the count of listed positions.
template <auto Pattern>
[[nodiscard]] constexpr auto listed_index(std::size_t row, std::size_t column)
    -> std::size_t {
  constexpr const auto &positions{positions_table<Pattern>};
  const sparse::position value{row, column};
  std::size_t first{0};
  std::size_t size{position_count<Pattern>};

  while (size > 0) {
    const std::size_t half{size / 2};

    if (positions[first + half] < value) {
      first += half + 1;
      size -= half + 1;
    } else {
      size = half;
    }
  }

  return first < position_count<Pattern> and positions[first] == value
             ? first
             : sparse::absent;
}

//! @brief The value of a listed position of a matrix, of its stored elements:
//! a structural constant, or a stored element read as its element says.
template <auto Pattern, typename Type, std::size_t Count>
[[nodiscard]] constexpr auto read_listed(const std::array<Type, Count> &values,
                                         std::size_t index) -> Type {
  static constexpr auto constants{[] {
    std::array<Type, position_count<Pattern>> result{};

    for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
      if (Pattern.elements[i].constant) {
        result[i] = from_integer<Type>(Pattern.elements[i].value);
      }
    }

    return result;
  }()};
  const sparse::element &value{elements_table<Pattern>[index]};

  if (value.constant) {
    return constants[index];
  }

  const Type stored{value.conjugated ? conjugate(values[value.slot])
                                     : values[value.slot]};

  return value.negated ? -stored : stored;
}

//! @brief The value of a run-time position of a matrix, of its stored
//! elements: a structural constant, or a stored element read as its element
//! says.
//!
//! @complexity Logarithmic in the count of listed positions.
template <auto Pattern, typename Type, std::size_t Count>
[[nodiscard]] constexpr auto read_at(const std::array<Type, Count> &values,
                                     std::size_t row, std::size_t column)
    -> Type {
  const std::size_t index{listed_index<Pattern>(row, column)};

  return index == sparse::absent ? Type{} : read_listed<Pattern>(values, index);
}

//! @brief The count of stored elements of a pattern.
//!
//! @details Named, for CppCheck, which misparses a member access in a template
//! argument list.
template <auto Pattern>
inline constexpr std::size_t stored_count_of{Pattern.stored};

//! @brief Whether a pattern represents every value of another: its structural
//! constants are the other's, and the positions sharing one of its stored
//! elements read the same stored element of the other the same way, relative
//! to its first position, or the same structural constants.
//!
//! @details Between patterns of stored elements of their own only: whether the
//! other's positions are all listed by the pattern.
template <auto From, auto To>
inline constexpr bool is_representable{[] -> bool {
  if constexpr (From.rows != To.rows or From.columns != To.columns) {
    return false;
  } else if constexpr (is_plain<From> and is_plain<To>) {
    // Whether the other's positions are all listed, by a merge of the
    // positions, linear rather than a lookup each.
    std::size_t j{0};

    for (std::size_t i{0}; i < position_count<From>; ++i) {
      while (j < position_count<To> and To.positions[j] < From.positions[i]) {
        ++j;
      }

      if (j == position_count<To> or To.positions[j] != From.positions[i]) {
        return false;
      }
    }

    return true;
  } else {
    // A position the other lists and the pattern does not would be lost.
    for (std::size_t i{0}; i < position_count<From>; ++i) {
      const sparse::position place{From.positions[i]};
      const sparse::element target{To.element_at(place.row, place.column)};

      if (target.constant and target.value == 0) {
        return false;
      }
    }

    for (std::size_t i{0}; i < position_count<To>; ++i) {
      const sparse::position place{To.positions[i]};
      const sparse::element target{To.elements[i]};
      const sparse::element source{From.element_at(place.row, place.column)};

      if (target.constant) {
        if (not source.constant or source.value != target.value) {
          return false;
        }
      } else {
        const sparse::position first{first_positions<To>[target.slot]};
        const sparse::element origin{From.element_at(first.row, first.column)};

        if (origin.constant) {
          const std::int64_t expected{target.negated ? -origin.value
                                                     : origin.value};

          if (not source.constant or source.value != expected) {
            return false;
          }
        } else if (source.constant or source.slot != origin.slot or
                   source.negated != (origin.negated != target.negated) or
                   source.conjugated !=
                       (origin.conjugated != target.conjugated)) {
          return false;
        }
      }
    }

    return true;
  }
}()};

//! @brief The stored elements of a pattern, each the value of its first
//! position in a matrix of another pattern.
template <auto To, auto From, typename Type, std::size_t Count,
          std::size_t... Slots>
[[nodiscard]] constexpr auto gather(const std::array<Type, Count> &values,
                                    std::index_sequence<Slots...> slots)
    -> std::array<Type, To.stored> {
  static_cast<void>(slots);

  return {read<From, first_positions<To>[Slots].row,
               first_positions<To>[Slots].column>(values)...};
}
} // namespace fcarouge::sparse_linear_algebra::internal

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_UTILITY_HPP
