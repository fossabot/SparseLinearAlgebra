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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_HPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_HPP

//! @file
//! @brief The sparsity patterns: the positions of a matrix, how each reads its
//! value, a stored element or a structural constant, their construction, and
//! the named patterns.

#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace fcarouge {
namespace sparse_linear_algebra::internal {
//! @brief Called by a pattern's invalid construction: never defined, its call
//! ends the constant evaluation, and is the name the compiler's diagnostic
//! reports.
void position_out_of_range_or_duplicate();

//! @brief Called by a pattern listing a structural constant of zero, which is a
//! position not listed: never defined, its call ends the constant evaluation.
void structural_zero_listed_as_constant();

//! @brief Called by a pattern listing a mirror of a position that does not
//! read a stored element of its own: never defined, its call ends the constant
//! evaluation.
void mirror_of_a_position_not_stored();

//! @brief The tag of the construction of a pattern from positions already in
//! strictly ascending row-major order, each a stored element of its own: the
//! pattern algebra's results, without the verification and the numbering of
//! listed entries, which a large pattern could not afford within the
//! compilers' constant evaluation limits.
struct sorted_positions_t {
  //! @brief Construct the tag.
  explicit sorted_positions_t() = default;
};

//! @brief The tag of the construction of a pattern from sorted positions.
inline constexpr sorted_positions_t sorted_positions{};

//! @brief The predicate of every position.
inline constexpr auto every{[](std::size_t row, std::size_t column) -> bool {
  static_cast<void>(row);
  static_cast<void>(column);

  return true;
}};

//! @brief The predicate of the positions of the `Lower` sub-diagonals, the main
//! diagonal, and the `Upper` super-diagonals.
template <std::size_t Lower, std::size_t Upper>
inline constexpr auto within_band{
    [](std::size_t row, std::size_t column) -> bool {
      return row <= column + Lower && column <= row + Upper;
    }};

//! @brief Concept of a predicate of a row and a column, stateless, so that its
//! type alone determines the positions it selects.
template <typename Predicate>
concept position_predicate =
    std::is_empty_v<Predicate> and std::default_initializable<Predicate> and
    std::predicate<const Predicate &, std::size_t, std::size_t>;

//! @brief The count of the positions of a matrix of the given shape satisfying
//! a stateless predicate.
//!
//! @details A constrained function rather than a variable template, so that a
//! deduction guide naming it with an argument that is not a predicate is a
//! substitution failure, not a hard error, on compilers that substitute the
//! guide's result before checking its constraints.
template <std::size_t Rows, std::size_t Columns, position_predicate Predicate>
[[nodiscard]] consteval auto count_of() -> std::size_t {
  const Predicate predicate{};
  std::size_t result{0};

  for (std::size_t row{0}; row < Rows; ++row) {
    for (std::size_t column{0}; column < Columns; ++column) {
      result += predicate(row, column) ? std::size_t{1} : std::size_t{0};
    }
  }

  return result;
}
} // namespace sparse_linear_algebra::internal

namespace sparse {
//! @name Patterns
//! @{

//! @brief The shape of a matrix, the tag type of `shape`.
//!
//! @tparam Rows The count of rows of the matrix.
//! @tparam Columns The count of columns of the matrix.
template <std::size_t Rows, std::size_t Columns> struct shape_t {
  //! @brief Construct the tag.
  explicit shape_t() = default;
};

//! @brief The shape of a matrix, the first argument of the construction of a
//! pattern, from which its counts of rows and columns are deduced.
template <std::size_t Rows, std::size_t Columns>
inline constexpr shape_t<Rows, Columns> shape{};

//! @brief The index of a position a pattern does not store.
inline constexpr std::size_t absent{std::numeric_limits<std::size_t>::max()};

//! @brief The row and column of a listed position.
struct position {
  //! @brief The row of the element.
  std::size_t row{0};

  //! @brief The column of the element.
  std::size_t column{0};

  //! @brief The origin position.
  constexpr position() = default;

  //! @brief The position of the given row and column.
  constexpr position(std::size_t row_index, std::size_t column_index)
      : row{row_index}, column{column_index} {}

  //! @brief Whether two positions are the same.
  [[nodiscard]] friend constexpr auto operator==(const position &lhs,
                                                 const position &rhs)
      -> bool = default;

  //! @brief The row-major order.
  [[nodiscard]] friend constexpr auto operator<(const position &lhs,
                                                const position &rhs) -> bool {
    return lhs.row < rhs.row || (lhs.row == rhs.row && lhs.column < rhs.column);
  }
};

//! @brief How a listed position reads its value: a structural constant, or a
//! stored element, as is, negated, conjugated, or both.
//!
//! @details A position not listed is the structural constant zero, a
//! structural zero. Several positions may read the same stored element: the
//! first of them in row-major order reads it as is, and the stored elements are
//! numbered in the row-major order of their first position.
struct element {
  //! @brief Whether the position is a structural constant rather than a stored
  //! element.
  bool constant{false};

  //! @brief The value of a structural constant.
  std::int64_t value{0};

  //! @brief The index of the stored element the position reads.
  std::size_t slot{0};

  //! @brief Whether the position reads the negated stored element.
  bool negated{false};

  //! @brief Whether the position reads the conjugated stored element.
  //!
  //! @details The conjugate of an element type with a `conj` function found by
  //! argument-dependent lookup, the element itself otherwise.
  bool conjugated{false};

  //! @brief Whether two elements read the same value.
  [[nodiscard]] friend constexpr auto operator==(const element &lhs,
                                                 const element &rhs)
      -> bool = default;
};

//! @brief A structural constant, the type of the value of the `_c` literal: an
//! integer known at compile time.
//!
//! @tparam Value The value of the constant.
template <std::int64_t Value> struct structural_constant {
  //! @brief The value of the constant.
  static constexpr std::int64_t value{Value};

  //! @brief The negated constant: `-1_c`.
  [[nodiscard]] constexpr auto operator-() const noexcept
      -> structural_constant<-Value> {
    return {};
  }
};

//! @brief The mirror of a listed position: the position reads the stored
//! element of another, as is, negated, or conjugated.
struct mirror {
  //! @brief The position whose stored element is read.
  position of;

  //! @brief Whether the stored element is read negated.
  bool negated{false};

  //! @brief Whether the stored element is read conjugated.
  bool conjugated{false};

  //! @brief The negated mirror.
  [[nodiscard]] friend constexpr auto operator-(mirror value) -> mirror {
    value.negated = not value.negated;

    return value;
  }

  //! @brief The conjugated mirror.
  [[nodiscard]] friend constexpr auto conj(mirror value) -> mirror {
    value.conjugated = not value.conjugated;

    return value;
  }
};

//! @brief The mirror of the given position: `mirror_of(0, 1)`,
//! `-mirror_of(0, 1)`, `conj(mirror_of(0, 1))`.
[[nodiscard]] constexpr auto mirror_of(std::size_t row, std::size_t column)
    -> mirror {
  return {.of = {row, column}};
}

//! @brief A listed position of the construction of a pattern: a stored element
//! of its own, a structural constant, or the mirror of another position.
struct entry {
  //! @brief The value of a structural constant.
  std::int64_t value{0};

  //! @brief The position.
  position place;

  //! @brief The mirrored position, and how it is read.
  mirror target;

  //! @brief Whether the position is a structural constant.
  bool constant{false};

  //! @brief Whether the position mirrors another.
  bool mirrored{false};

  //! @brief The origin position, of a stored element of its own.
  constexpr entry() = default;

  //! @brief The given row and column, of a stored element of its own.
  constexpr entry(std::size_t row, std::size_t column) : place{row, column} {}

  //! @brief The given row and column, of a structural constant: `1_c`.
  template <std::int64_t Value>
  constexpr entry(std::size_t row, std::size_t column,
                  structural_constant<Value> constant_value)
      : value{constant_value.value}, place{row, column}, constant{true} {}

  //! @brief The given row and column, of the mirror of another position.
  constexpr entry(std::size_t row, std::size_t column, mirror of)
      : place{row, column}, target{of}, mirrored{true} {}
};

//! @brief The positions of a matrix and how each reads its value.
//!
//! @details A structural type, usable as a template argument, of strictly
//! ascending row-major listed positions, each reading a stored element, as is,
//! negated, or conjugated, or a structural constant: two equal patterns are
//! one and the same type of matrix. Every position not listed is a structural
//! zero. Its constructors establish that order, from listed entries or from a
//! predicate, and the class template arguments are deduced from them:
//! `pattern{shape<2, 3>, {{0, 2}, {1, 0}}}`.
//!
//! @tparam Rows The count of rows of the matrix.
//! @tparam Columns The count of columns of the matrix.
//! @tparam Count The count of listed positions of the matrix: the positions of
//! its stored elements, their mirrors, and its structural constants other than
//! zero.
template <std::size_t Rows, std::size_t Columns, std::size_t Count>
struct pattern {
  //! @brief The count of rows of the matrix.
  std::size_t rows{Rows};

  //! @brief The count of columns of the matrix.
  std::size_t columns{Columns};

  //! @brief The count of stored elements of the matrix: its values in memory.
  std::size_t stored{Count};

  //! @brief The count of structural constants of the matrix, structural zeros
  //! included: its positions reading no stored element.
  std::size_t constants{(Rows * Columns) - Count};

  //! @brief The listed positions, in row-major order.
  //!
  //! @details One unused position when none is listed: not every standard
  //! library's empty array is a structural type.
  std::array<position, (Count > 0 ? Count : 1)> positions{};

  //! @brief How each listed position reads its value, in the order of the
  //! positions.
  std::array<element, (Count > 0 ? Count : 1)> elements{};

  //! @brief The pattern without any listed position.
  //!
  //! @param dimensions The shape of the matrix.
  consteval explicit pattern([[maybe_unused]] shape_t<Rows, Columns> dimensions)
    requires(Count == 0)
  {}

  //! @brief The pattern of the given entries, in any order.
  //!
  //! @details A position out of the matrix, a duplicate position, a listed
  //! constant of zero, or a mirror of a position that is not a stored element
  //! of its own, does not compile. A position of a stored element of its own,
  //! `{0, 2}`, a structural constant, `{0, 0, 1_c}`, or the mirror of another
  //! position, `{1, 0, mirror_of(0, 1)}`, `{1, 0, -mirror_of(0, 1)}`,
  //! `{1, 0, conj(mirror_of(0, 1))}`.
  //!
  //! @param dimensions The shape of the matrix.
  //! @param listed The listed entries, in any order.
  //!
  //! @tparam Size The count of the given entries, a template parameter of its
  //! own: an array of no entry is not a type.
  //!
  //! @complexity Quadratic in the count of listed positions, linear when they
  //! are given in row-major order, and logarithmic per mirror.
  template <std::size_t Size>
    requires(Size == Count)
  consteval pattern([[maybe_unused]] shape_t<Rows, Columns> dimensions,
                    const entry (&listed)[Size]) {
    std::array<entry, Count> sorted{};

    for (std::size_t i{0}; i < Count; ++i) {
      const entry value{listed[i]};
      std::size_t j{i};

      if (value.place.row >= Rows || value.place.column >= Columns ||
          (value.constant && value.value == 0)) {
        if (value.constant && value.value == 0) {
          sparse_linear_algebra::internal::structural_zero_listed_as_constant();
        }

        sparse_linear_algebra::internal::position_out_of_range_or_duplicate();
      }

      for (; j > 0 && value.place < sorted[j - 1].place; --j) {
        sorted[j] = sorted[j - 1];
      }

      if (j > 0 && value.place == sorted[j - 1].place) {
        sparse_linear_algebra::internal::position_out_of_range_or_duplicate();
      }

      sorted[j] = value;
    }

    for (std::size_t i{0}; i < Count; ++i) {
      positions[i] = sorted[i].place;
    }

    // The stored element of each position reading one: its own listed index,
    // or the index of the position it mirrors.
    std::array<std::size_t, Count> owner{};

    for (std::size_t i{0}; i < Count; ++i) {
      owner[i] = i;

      if (sorted[i].mirrored) {
        const std::size_t target{lower_bound(sorted[i].target.of)};

        if (target >= Count || positions[target] != sorted[i].target.of ||
            sorted[target].constant || sorted[target].mirrored) {
          sparse_linear_algebra::internal::mirror_of_a_position_not_stored();
        }

        owner[i] = target;
      }
    }

    // Number the stored elements in the row-major order of their first
    // position, which reads its element as is: the other positions read it
    // relative to the first.
    std::array<std::size_t, Count> number{};
    std::array<bool, Count> numbered{};
    std::array<bool, Count> flip_negated{};
    std::array<bool, Count> flip_conjugated{};
    std::size_t next{0};
    std::size_t reading{0};

    for (std::size_t i{0}; i < Count; ++i) {
      if (sorted[i].constant) {
        elements[i] = {.constant = true, .value = sorted[i].value};
      } else {
        const std::size_t root{owner[i]};
        const bool negated{sorted[i].mirrored && sorted[i].target.negated};
        const bool conjugated{sorted[i].mirrored &&
                              sorted[i].target.conjugated};

        if (not numbered[root]) {
          numbered[root] = true;
          number[root] = next;
          flip_negated[root] = negated;
          flip_conjugated[root] = conjugated;
          ++next;
        }

        elements[i] = {.slot = number[root],
                       .negated = negated != flip_negated[root],
                       .conjugated = conjugated != flip_conjugated[root]};
        ++reading;
      }
    }

    stored = next;
    constants = (Rows * Columns) - reading;
  }

  //! @brief The pattern of positions already in strictly ascending row-major
  //! order, each a stored element of its own.
  //!
  //! @details The construction of the pattern algebra's results: not verified.
  //!
  //! @param dimensions The shape of the matrix.
  //! @param tag The tag of the construction from sorted positions.
  //! @param sorted The positions, in strictly ascending row-major order.
  //!
  //! @complexity Linear in the count of positions.
  consteval pattern(
      [[maybe_unused]] shape_t<Rows, Columns> dimensions,
      [[maybe_unused]] sparse_linear_algebra::internal::sorted_positions_t tag,
      const std::array<position, Count> &sorted)
    requires(Count > 0)
  {
    for (std::size_t i{0}; i < Count; ++i) {
      positions[i] = sorted[i];
      elements[i] = {.slot = i};
    }
  }

  //! @brief The pattern of the positions satisfying a predicate, each of a
  //! stored element of its own.
  //!
  //! @param dimensions The shape of the matrix.
  //! @param predicate A stateless predicate of a row and a column.
  //!
  //! @complexity Linear in the count of positions of the matrix.
  template <sparse_linear_algebra::internal::position_predicate Predicate>
    requires(
        sparse_linear_algebra::internal::count_of<Rows, Columns, Predicate>() ==
        Count)
  consteval pattern([[maybe_unused]] shape_t<Rows, Columns> dimensions,
                    const Predicate &predicate) {
    std::size_t index{0};

    for (std::size_t row{0}; row < Rows; ++row) {
      for (std::size_t column{0}; column < Columns; ++column) {
        if (predicate(row, column)) {
          positions[index] = {row, column};
          elements[index] = {.slot = index};
          ++index;
        }
      }
    }
  }

  //! @brief The index of the first listed position not before the given one.
  //!
  //! @complexity Logarithmic in the count of listed positions.
  [[nodiscard]] constexpr auto lower_bound(position value) const
      -> std::size_t {
    std::size_t first{0};
    std::size_t size{Count};

    while (size > 0) {
      const std::size_t half{size / 2};

      if (positions[first + half] < value) {
        first += half + 1;
        size -= half + 1;
      } else {
        size = half;
      }
    }

    return first;
  }

  //! @brief How the given row and column reads its value: a structural zero
  //! when it is not listed.
  //!
  //! @complexity Logarithmic in the count of listed positions.
  [[nodiscard]] constexpr auto element_at(std::size_t row,
                                          std::size_t column) const -> element {
    const position value{row, column};
    const std::size_t index{lower_bound(value)};

    if (index < Count && positions[index] == value) {
      return elements[index];
    }

    return {.constant = true};
  }

  //! @brief The index of the stored element the given row and column reads, or
  //! `absent` for a structural constant.
  //!
  //! @complexity Logarithmic in the count of listed positions.
  [[nodiscard]] constexpr auto index_of(std::size_t row,
                                        std::size_t column) const
      -> std::size_t {
    const element value{element_at(row, column)};

    return value.constant ? absent : value.slot;
  }

  //! @brief Whether the given row and column reads a stored element.
  //!
  //! @complexity Logarithmic in the count of listed positions.
  [[nodiscard]] constexpr auto stores(std::size_t row, std::size_t column) const
      -> bool {
    return index_of(row, column) != absent;
  }
};

//! @brief Whether two patterns, of any sizes, list the same positions of the
//! same shape, reading their values the same way.
template <std::size_t LhsRows, std::size_t LhsColumns, std::size_t LhsCount,
          std::size_t RhsRows, std::size_t RhsColumns, std::size_t RhsCount>
[[nodiscard]] constexpr auto
operator==(const pattern<LhsRows, LhsColumns, LhsCount> &lhs,
           const pattern<RhsRows, RhsColumns, RhsCount> &rhs) -> bool {
  if constexpr (LhsRows != RhsRows || LhsColumns != RhsColumns ||
                LhsCount != RhsCount) {
    return false;
  } else {
    return lhs.positions == rhs.positions && lhs.elements == rhs.elements;
  }
}

//! @brief Deduce the pattern without any listed position.
template <std::size_t Rows, std::size_t Columns>
pattern(shape_t<Rows, Columns>) -> pattern<Rows, Columns, 0>;

//! @brief Deduce the pattern of the given entries.
template <std::size_t Rows, std::size_t Columns, std::size_t Count>
pattern(shape_t<Rows, Columns>, const entry (&)[Count])
    -> pattern<Rows, Columns, Count>;

//! @brief Deduce the pattern of the positions satisfying a predicate.
template <std::size_t Rows, std::size_t Columns,
          sparse_linear_algebra::internal::position_predicate Predicate>
pattern(shape_t<Rows, Columns>, Predicate) -> pattern<
    Rows, Columns,
    sparse_linear_algebra::internal::count_of<Rows, Columns, Predicate>()>;

//! @brief Every position is stored: a matrix without structural zeros.
template <std::size_t Rows, std::size_t Columns>
inline constexpr pattern dense{shape<Rows, Columns>,
                               sparse_linear_algebra::internal::every};

//! @brief No position is stored: the zero matrix.
template <std::size_t Rows, std::size_t Columns>
inline constexpr pattern zero{shape<Rows, Columns>};

//! @brief The positions of the `Lower` sub-diagonals, the main diagonal, and
//! the `Upper` super-diagonals.
template <std::size_t Rows, std::size_t Columns, std::size_t Lower,
          std::size_t Upper>
inline constexpr pattern banded{
    shape<Rows, Columns>,
    sparse_linear_algebra::internal::within_band<Lower, Upper>};

//! @brief The main diagonal of a square matrix.
template <std::size_t Size>
inline constexpr auto diagonal{banded<Size, Size, 0, 0>};

//! @brief The three central diagonals of a square matrix.
template <std::size_t Size>
inline constexpr auto tridiagonal{banded<Size, Size, 1, 1>};

//! @brief The main diagonal and below of a square matrix.
template <std::size_t Size>
inline constexpr auto lower_triangular{banded<Size, Size, Size, 0>};

//! @brief The main diagonal and above of a square matrix.
template <std::size_t Size>
inline constexpr auto upper_triangular{banded<Size, Size, 0, Size>};

//! @}
} // namespace sparse

namespace sparse_linear_algebra::internal {
//! @brief The count of listed positions of a pattern, its class template
//! argument.
template <typename Pattern> struct listed_count {};

template <std::size_t Rows, std::size_t Columns, std::size_t Count>
struct listed_count<sparse::pattern<Rows, Columns, Count>> {
  static constexpr std::size_t value{Count};
};

//! @brief The count of listed positions of a pattern.
template <auto Pattern>
inline constexpr std::size_t position_count{
    listed_count<std::remove_cvref_t<decltype(Pattern)>>::value};

//! @brief Whether each listed position of a pattern is a stored element of its
//! own, read as is: a pattern of positions only, whose stored elements are its
//! listed positions in row-major order.
template <auto Pattern>
inline constexpr bool is_plain{[] -> bool {
  if (Pattern.stored != position_count<Pattern>) {
    return false;
  }

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    const sparse::element &value{Pattern.elements[i]};

    if (value.constant || value.negated || value.conjugated) {
      return false;
    }
  }

  return true;
}()};

//! @brief Whether every position of a pattern reads a stored element as is:
//! every position has an element to refer to.
template <auto Pattern>
inline constexpr bool is_referenceable{[] -> bool {
  if (Pattern.constants != 0) {
    return false;
  }

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    if (Pattern.elements[i].negated || Pattern.elements[i].conjugated) {
      return false;
    }
  }

  return true;
}()};

//! @brief Whether a position of a pattern reads a stored element as is: a
//! position with an element to refer to.
template <auto Pattern, std::size_t Row, std::size_t Column>
inline constexpr bool reads_as_is{[] -> bool {
  const sparse::element value{Pattern.element_at(Row, Column)};

  return not value.constant && not value.negated && not value.conjugated;
}()};

//! @brief The listed entries of a pattern of the given positions, each mirrored
//! across the main diagonal below it, as given: the positions on the diagonal
//! are stored, or omitted as structural zeros.
template <auto Pattern, bool Negated, bool Conjugated, bool ZeroDiagonal>
inline constexpr std::size_t mirrored_count{[] -> std::size_t {
  std::size_t result{0};

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    const sparse::position place{Pattern.positions[i]};

    result += (ZeroDiagonal && place.row == place.column) ? 0 : 1;
  }

  return result;
}()};

//! @brief The pattern of the positions of a structurally symmetric pattern,
//! each below the main diagonal mirroring its transposed position, as given.
template <auto Pattern, bool Negated, bool Conjugated, bool ZeroDiagonal>
[[nodiscard]] consteval auto mirrored_pattern() {
  constexpr std::size_t count{
      mirrored_count<Pattern, Negated, Conjugated, ZeroDiagonal>};

  if constexpr (count == 0) {
    return sparse::pattern{sparse::shape<Pattern.rows, Pattern.columns>};
  } else {
    sparse::entry items[count]{};
    std::size_t index{0};

    for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
      const sparse::position place{Pattern.positions[i]};

      if (place.row > place.column) {
        sparse::mirror target{sparse::mirror_of(place.column, place.row)};

        target.negated = Negated;
        target.conjugated = Conjugated;
        items[index] = {place.row, place.column, target};
        ++index;
      } else if (place.row < place.column || not ZeroDiagonal) {
        items[index] = {place.row, place.column};
        ++index;
      }
    }

    return sparse::pattern{sparse::shape<Pattern.rows, Pattern.columns>, items};
  }
}

//! @brief The pattern of the positions of a pattern, each reading the stored
//! element of the first position of its diagonal, in row-major order.
template <auto Pattern> [[nodiscard]] consteval auto toeplitz_pattern() {
  constexpr std::size_t count{position_count<Pattern>};

  if constexpr (count == 0) {
    return sparse::pattern{sparse::shape<Pattern.rows, Pattern.columns>};
  } else {
    sparse::entry items[count]{};

    for (std::size_t i{0}; i < count; ++i) {
      const sparse::position place{Pattern.positions[i]};
      std::size_t first{i};

      for (std::size_t j{0}; j < i; ++j) {
        const sparse::position other{Pattern.positions[j]};

        if (other.column + place.row == place.column + other.row) {
          first = j;
          break;
        }
      }

      if (first == i) {
        items[i] = {place.row, place.column};
      } else {
        items[i] = {place.row, place.column,
                    sparse::mirror_of(Pattern.positions[first].row,
                                      Pattern.positions[first].column)};
      }
    }

    return sparse::pattern{sparse::shape<Pattern.rows, Pattern.columns>, items};
  }
}

//! @brief The pattern of a structural constant of one on the main diagonal.
template <std::size_t Size> [[nodiscard]] consteval auto identity_pattern() {
  if constexpr (Size == 0) {
    return sparse::pattern{sparse::shape<0, 0>};
  } else {
    sparse::entry items[Size]{};

    for (std::size_t i{0}; i < Size; ++i) {
      items[i] = {i, i, sparse::structural_constant<1>{}};
    }

    return sparse::pattern{sparse::shape<Size, Size>, items};
  }
}

//! @brief Whether a pattern stores the transposed position of each of its
//! positions, a square pattern.
template <auto Pattern>
inline constexpr bool lists_transposed{[] -> bool {
  if (Pattern.rows != Pattern.columns) {
    return false;
  }

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    const sparse::position place{Pattern.positions[i]};
    const std::size_t index{Pattern.lower_bound({place.column, place.row})};

    if (index >= position_count<Pattern> ||
        Pattern.positions[index] != sparse::position{place.column, place.row}) {
      return false;
    }
  }

  return true;
}()};
} // namespace sparse_linear_algebra::internal

namespace sparse {
//! @name Patterns
//! @{

//! @brief The symmetric matrix of the positions of a structurally symmetric
//! pattern: each position below the main diagonal reads the stored element of
//! its transposed position.
template <sparsity_pattern auto Pattern>
  requires sparse_linear_algebra::internal::lists_transposed<Pattern>
inline constexpr auto symmetric{
    sparse_linear_algebra::internal::mirrored_pattern<Pattern, false, false,
                                                      false>()};

//! @brief The skew-symmetric matrix of the positions of a structurally
//! symmetric pattern: each position below the main diagonal reads the negated
//! stored element of its transposed position, and the main diagonal is a
//! structural zero.
template <sparsity_pattern auto Pattern>
  requires sparse_linear_algebra::internal::lists_transposed<Pattern>
inline constexpr auto skew_symmetric{
    sparse_linear_algebra::internal::mirrored_pattern<Pattern, true, false,
                                                      true>()};

//! @brief The Hermitian matrix of the positions of a structurally symmetric
//! pattern: each position below the main diagonal reads the conjugated stored
//! element of its transposed position.
//!
//! @note The main diagonal is stored as any element: its values are not
//! constrained to be real.
template <sparsity_pattern auto Pattern>
  requires sparse_linear_algebra::internal::lists_transposed<Pattern>
inline constexpr auto hermitian{
    sparse_linear_algebra::internal::mirrored_pattern<Pattern, false, true,
                                                      false>()};

//! @brief The skew-Hermitian matrix of the positions of a structurally
//! symmetric pattern: each position below the main diagonal reads the negated
//! conjugated stored element of its transposed position.
//!
//! @note The main diagonal is stored as any element: its values are not
//! constrained to be imaginary.
template <sparsity_pattern auto Pattern>
  requires sparse_linear_algebra::internal::lists_transposed<Pattern>
inline constexpr auto skew_hermitian{
    sparse_linear_algebra::internal::mirrored_pattern<Pattern, true, true,
                                                      false>()};

//! @brief The Toeplitz matrix of the positions of a pattern: the positions of a
//! diagonal read the stored element of its first position.
template <sparsity_pattern auto Pattern>
inline constexpr auto toeplitz{
    sparse_linear_algebra::internal::toeplitz_pattern<Pattern>()};

//! @brief The scalar matrix: one stored element on the main diagonal of a
//! square matrix.
template <std::size_t Size>
inline constexpr auto scalar{toeplitz<diagonal<Size>>};

//! @brief The identity matrix: the structural constant one on the main
//! diagonal of a square matrix, and no stored element.
template <std::size_t Size>
inline constexpr auto identity{
    sparse_linear_algebra::internal::identity_pattern<Size>()};

//! @}
} // namespace sparse
} // namespace fcarouge

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_PATTERN_HPP
