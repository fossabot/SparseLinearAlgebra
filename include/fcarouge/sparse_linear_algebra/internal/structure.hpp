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

#ifndef FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_STRUCTURE_HPP
#define FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_STRUCTURE_HPP

//! @file
//! @brief The structure of the result of an operation on a pattern with
//! structural constants or shared elements, found from the symbolic terms of
//! its elements, and the evaluation of such an operation through its patterns
//! of positions only.

#include "fcarouge/sparse_linear_algebra/internal/utility.hpp"
#include "fcarouge/sparse_linear_algebra/pattern.hpp"
#include "fcarouge/sparse_linear_algebra_forward.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace fcarouge::sparse_linear_algebra::internal {
//! @brief The positions listed by a pattern.
template <auto Pattern> [[nodiscard]] consteval auto listed_positions() {
  position_list<position_count<Pattern>> list;

  for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
    list.push(Pattern.positions[i]);
  }

  return list;
}

//! @brief The pattern of the listed positions of a pattern, each a stored
//! element of its own: the same pattern, for one of stored elements of their
//! own only.
template <auto Pattern>
inline constexpr auto support{
    to_pattern<Pattern.rows, Pattern.columns, listed_positions<Pattern>()>()};

//! @brief A symbol of the symbolic value of an element: a stored element of an
//! operand, conjugated or not, or a scalar operand.
struct symbol {
  //! @brief The operand.
  std::size_t operand{0};

  //! @brief The stored element of the operand.
  std::size_t slot{0};

  //! @brief Whether the stored element is conjugated.
  bool conjugated{false};

  [[nodiscard]] friend constexpr auto operator==(const symbol &lhs,
                                                 const symbol &rhs)
      -> bool = default;

  [[nodiscard]] friend constexpr auto operator<(const symbol &lhs,
                                                const symbol &rhs) -> bool {
    if (lhs.operand != rhs.operand) {
      return lhs.operand < rhs.operand;
    }

    if (lhs.slot != rhs.slot) {
      return lhs.slot < rhs.slot;
    }

    return not lhs.conjugated and rhs.conjugated;
  }
};

//! @brief The most symbols of a symbolic term: a product of two elements, or
//! of an element and a scalar.
inline constexpr std::size_t symbol_capacity{2};

//! @brief A symbolic term: an integer coefficient times a product of symbols,
//! none for a structural constant.
struct symbolic_term {
  //! @brief The integer coefficient.
  std::int64_t coefficient{0};

  //! @brief The count of symbols.
  std::size_t count{0};

  //! @brief The symbols, in ascending order once canonical.
  std::array<symbol, symbol_capacity> symbols{};

  //! @brief Whether two terms are of the same symbols.
  [[nodiscard]] constexpr auto same_symbols(const symbolic_term &other) const
      -> bool {
    if (count != other.count) {
      return false;
    }

    for (std::size_t i{0}; i < count; ++i) {
      if (symbols[i] != other.symbols[i]) {
        return false;
      }
    }

    return true;
  }

  //! @brief The order of the symbols of terms: by count, then the symbols.
  [[nodiscard]] constexpr auto before(const symbolic_term &other) const
      -> bool {
    if (count != other.count) {
      return count < other.count;
    }

    for (std::size_t i{0}; i < count; ++i) {
      if (symbols[i] != other.symbols[i]) {
        return symbols[i] < other.symbols[i];
      }
    }

    return false;
  }
};

//! @brief The symbolic value of an element: a sum of terms.
template <std::size_t Capacity> struct term_list {
  //! @brief The count of terms.
  std::size_t size{0};

  //! @brief The terms.
  std::array<symbolic_term, (Capacity > 0 ? Capacity : 1)> items{};

  //! @brief Append a term.
  constexpr void push(const symbolic_term &value) {
    items[size] = value;
    ++size;
  }

  //! @brief Whether the value is a structural constant: no term of a symbol.
  [[nodiscard]] constexpr auto is_constant() const -> bool {
    for (std::size_t i{0}; i < size; ++i) {
      if (items[i].count > 0) {
        return false;
      }
    }

    return true;
  }

  //! @brief The value of a structural constant.
  [[nodiscard]] constexpr auto constant_value() const -> std::int64_t {
    std::int64_t result{0};

    for (std::size_t i{0}; i < size; ++i) {
      result += items[i].coefficient;
    }

    return result;
  }

  //! @brief The lexicographic order of the values: by size, then the terms.
  [[nodiscard]] constexpr auto before(const term_list &other) const -> bool {
    if (size != other.size) {
      return size < other.size;
    }

    for (std::size_t i{0}; i < size; ++i) {
      if (not items[i].same_symbols(other.items[i])) {
        return items[i].before(other.items[i]);
      }

      if (items[i].coefficient != other.items[i].coefficient) {
        return items[i].coefficient < other.items[i].coefficient;
      }
    }

    return false;
  }

  //! @brief Whether the values are the same.
  [[nodiscard]] constexpr auto same(const term_list &other) const -> bool {
    return not before(other) and not other.before(*this);
  }
};

//! @brief The symbolic term of the element of a position of an operand, if
//! not a structural zero.
consteval void push_element(auto &list, const sparse::element &value,
                            std::size_t operand, std::int64_t sign) {
  if (value.constant) {
    if (value.value != 0) {
      list.push({.coefficient = sign * value.value});
    }
  } else {
    list.push({.coefficient = value.negated ? -sign : sign,
               .count = 1,
               .symbols = {symbol{.operand = operand,
                                  .slot = value.slot,
                                  .conjugated = value.conjugated}}});
  }
}

//! @brief The product of two symbolic terms.
[[nodiscard]] consteval auto multiply(const symbolic_term &lhs,
                                      const symbolic_term &rhs)
    -> symbolic_term {
  symbolic_term result{lhs};

  result.coefficient *= rhs.coefficient;

  for (std::size_t i{0}; i < rhs.count; ++i) {
    result.symbols[result.count] = rhs.symbols[i];
    ++result.count;
  }

  return result;
}

//! @brief The canonical form of a symbolic value: the symbols of each term in
//! ascending order, as multiplication commutes, the terms in ascending order
//! and those of the same symbols merged, as addition commutes. A merged term
//! of a zero coefficient is kept: a cancellation is not a structural zero.
template <std::size_t Capacity>
[[nodiscard]] consteval auto canonical(term_list<Capacity> value)
    -> term_list<Capacity> {
  for (std::size_t t{0}; t < value.size; ++t) {
    symbolic_term &item{value.items[t]};

    if (item.count == symbol_capacity and item.symbols[1] < item.symbols[0]) {
      const symbol first{item.symbols[0]};

      item.symbols[0] = item.symbols[1];
      item.symbols[1] = first;
    }
  }

  for (std::size_t t{1}; t < value.size; ++t) {
    const symbolic_term item{value.items[t]};
    std::size_t u{t};

    for (; u > 0 and item.before(value.items[u - 1]); --u) {
      value.items[u] = value.items[u - 1];
    }

    value.items[u] = item;
  }

  term_list<Capacity> result;

  for (std::size_t t{0}; t < value.size; ++t) {
    if (result.size > 0 and
        result.items[result.size - 1].same_symbols(value.items[t])) {
      result.items[result.size - 1].coefficient += value.items[t].coefficient;
    } else {
      result.push(value.items[t]);
    }
  }

  return result;
}

//! @brief A symbolic value negated, conjugated, or both, in canonical form.
template <std::size_t Capacity>
[[nodiscard]] consteval auto transformed(term_list<Capacity> value,
                                         bool negated, bool conjugated)
    -> term_list<Capacity> {
  for (std::size_t t{0}; t < value.size; ++t) {
    symbolic_term &item{value.items[t]};

    if (negated) {
      item.coefficient = -item.coefficient;
    }

    if (conjugated) {
      for (std::size_t i{0}; i < item.count; ++i) {
        item.symbols[i].conjugated = not item.symbols[i].conjugated;
      }
    }
  }

  return canonical(value);
}

//! @brief How the positions of the result of an operation read their values:
//! the structural zeros, the structural constants, and for each other
//! position, the first position of its stored element and how it reads it.
template <std::size_t Size> struct layout {
  std::array<bool, (Size > 0 ? Size : 1)> zero{};
  std::array<bool, (Size > 0 ? Size : 1)> constant{};
  std::array<std::int64_t, (Size > 0 ? Size : 1)> value{};
  std::array<std::size_t, (Size > 0 ? Size : 1)> first{};
  std::array<bool, (Size > 0 ? Size : 1)> negated{};
  std::array<bool, (Size > 0 ? Size : 1)> conjugated{};
  std::size_t listed{0};
};

//! @brief The layout of the result of an operation, from the symbolic values
//! of the positions of its pattern of positions only: a value of constants
//! only is a structural constant, a zero a structural zero, and positions of
//! the same value up to a negation, a conjugation, or both, share a stored
//! element.
//!
//! @details Each value's key is the least of its four transformed canonical
//! forms, and the positions sorted by key, stably, by merges: those of a key
//! share the stored element of the first of them in row-major order.
//!
//! @complexity Linearithmic in the count of positions, times the count of
//! terms of a value.
template <typename Operation>
inline constexpr auto structure_layout{[] {
  constexpr auto positions{Operation::positions};
  constexpr std::size_t size{position_count<positions>};
  constexpr std::size_t capacity{Operation::capacity};

  layout<size> result;
  std::array<term_list<capacity>, (size > 0 ? size : 1)> keys{};
  std::array<bool, (size > 0 ? size : 1)> key_negated{};
  std::array<bool, (size > 0 ? size : 1)> key_conjugated{};
  std::array<std::size_t, (size > 0 ? size : 1)> order{};
  std::size_t variables{0};

  for (std::size_t p{0}; p < size; ++p) {
    const term_list<capacity> value{canonical(Operation::terms(p))};

    if (value.is_constant()) {
      result.value[p] = value.constant_value();
      result.zero[p] = result.value[p] == 0;
      result.constant[p] = not result.zero[p];
    } else {
      keys[p] = value;

      for (std::size_t t{1}; t < 4; ++t) {
        const bool negated{(t & 1U) != 0};
        const bool conjugated{(t & 2U) != 0};
        const term_list<capacity> other{
            transformed(value, negated, conjugated)};

        if (other.before(keys[p])) {
          keys[p] = other;
          key_negated[p] = negated;
          key_conjugated[p] = conjugated;
        }
      }

      order[variables] = p;
      ++variables;
    }

    result.listed += result.zero[p] ? std::size_t{0} : std::size_t{1};
  }

  // A stable bottom-up merge sort of the positions of a variable value by key.
  std::array<std::size_t, (size > 0 ? size : 1)> buffer{};

  for (std::size_t width{1}; width < variables; width *= 2) {
    for (std::size_t begin{0}; begin < variables; begin += 2 * width) {
      const std::size_t middle{begin + width < variables ? begin + width
                                                         : variables};
      const std::size_t end{
          begin + (2 * width) < variables ? begin + (2 * width) : variables};
      std::size_t i{begin};
      std::size_t j{middle};

      for (std::size_t k{begin}; k < end; ++k) {
        if (i < middle and
            (j >= end or not keys[order[j]].before(keys[order[i]]))) {
          buffer[k] = order[i];
          ++i;
        } else {
          buffer[k] = order[j];
          ++j;
        }
      }
    }

    for (std::size_t k{0}; k < variables; ++k) {
      order[k] = buffer[k];
    }
  }

  for (std::size_t k{0}; k < variables; ++k) {
    const std::size_t p{order[k]};
    const std::size_t first{(k > 0 and keys[order[k - 1]].same(keys[p]))
                                ? result.first[order[k - 1]]
                                : p};

    result.first[p] = first;
    result.negated[p] = key_negated[p] != key_negated[first];
    result.conjugated[p] = key_conjugated[p] != key_conjugated[first];
  }

  return result;
}()};

//! @brief The pattern of the result of an operation, of its layout.
template <typename Operation>
inline constexpr auto structured_pattern{[] {
  constexpr auto positions{Operation::positions};
  constexpr const auto &value{structure_layout<Operation>};
  constexpr std::size_t count{value.listed};

  if constexpr (count == 0) {
    return sparse::pattern{sparse::shape<positions.rows, positions.columns>};
  } else {
    sparse::entry items[count]{};
    std::size_t index{0};

    for (std::size_t p{0}; p < position_count<positions>; ++p) {
      const sparse::position place{positions.positions[p]};

      if (value.constant[p]) {
        items[index].place = place;
        items[index].constant = true;
        items[index].value = value.value[p];
        ++index;
      } else if (not value.zero[p]) {
        if (value.first[p] == p) {
          items[index] = {place.row, place.column};
        } else {
          const sparse::position first{positions.positions[value.first[p]]};

          items[index] = {place.row, place.column,
                          sparse::mirror{.of = first,
                                         .negated = value.negated[p],
                                         .conjugated = value.conjugated[p]}};
        }

        ++index;
      }
    }

    return sparse::pattern{sparse::shape<positions.rows, positions.columns>,
                           items};
  }
}()};

//! @brief The element-wise sum, or difference, of two patterns.
template <auto Lhs, auto Rhs, bool Subtract> struct sum_operation {
  static constexpr auto positions{
      to_pattern<Lhs.rows, Lhs.columns, merge_positions<Lhs, Rhs, true>()>()};
  static constexpr std::size_t capacity{2};

  [[nodiscard]] static consteval auto terms(std::size_t index)
      -> term_list<capacity> {
    const sparse::position place{positions.positions[index]};
    term_list<capacity> result;

    push_element(result, Lhs.element_at(place.row, place.column), 0, 1);
    push_element(result, Rhs.element_at(place.row, place.column), 1,
                 Subtract ? -1 : 1);

    return result;
  }
};

//! @brief The negation of a pattern.
template <auto Pattern> struct negation_operation {
  static constexpr auto positions{support<Pattern>};
  static constexpr std::size_t capacity{1};

  [[nodiscard]] static consteval auto terms(std::size_t index)
      -> term_list<capacity> {
    term_list<capacity> result;

    push_element(result, Pattern.elements[index], 0, -1);

    return result;
  }
};

//! @brief The scaling of a pattern by a scalar, of any value: a symbol of its
//! own.
template <auto Pattern> struct scaled_operation {
  static constexpr auto positions{support<Pattern>};
  static constexpr std::size_t capacity{1};

  [[nodiscard]] static consteval auto terms(std::size_t index)
      -> term_list<capacity> {
    term_list<1> element;
    term_list<capacity> result;

    push_element(element, Pattern.elements[index], 0, 1);
    result.push(multiply(
        element.items[0],
        {.coefficient = 1, .count = 1, .symbols = {symbol{.operand = 1}}}));

    return result;
  }
};

//! @brief The transposition of a pattern.
template <auto Pattern> struct transpose_operation {
  static constexpr auto positions{to_pattern<Pattern.columns, Pattern.rows,
                                             transpose_positions<Pattern>()>()};
  static constexpr std::size_t capacity{1};

  [[nodiscard]] static consteval auto terms(std::size_t index)
      -> term_list<capacity> {
    const sparse::position place{positions.positions[index]};
    term_list<capacity> result;

    push_element(result, Pattern.element_at(place.column, place.row), 0, 1);

    return result;
  }
};

//! @brief The matrix product of two patterns.
template <auto Lhs, auto Rhs> struct product_operation {
  static constexpr auto positions{
      to_pattern<Lhs.rows, Rhs.columns, product_positions<Lhs, Rhs>()>()};
  static constexpr std::size_t capacity{Lhs.columns};

  [[nodiscard]] static consteval auto terms(std::size_t index)
      -> term_list<capacity> {
    const sparse::position place{positions.positions[index]};
    constexpr const auto &bounds{row_bounds<Lhs>};
    term_list<capacity> result;

    for (std::size_t i{bounds[place.row]}; i < bounds[place.row + 1]; ++i) {
      const std::size_t inner{Lhs.positions[i].column};
      term_list<1> lhs;
      term_list<1> rhs;

      push_element(lhs, Lhs.elements[i], 0, 1);
      push_element(rhs, Rhs.element_at(inner, place.column), 1, 1);

      if (lhs.size > 0 and rhs.size > 0) {
        result.push(multiply(lhs.items[0], rhs.items[0]));
      }
    }

    return result;
  }
};

//! @brief A matrix of the pattern of its listed positions, each a stored
//! element of its own: the value of each position as it reads it.
template <typename Type, auto Pattern>
[[nodiscard]] constexpr auto expand(const sparse_matrix<Type, Pattern> &value)
    -> sparse_matrix<Type, support<Pattern>> {
  if constexpr (is_plain<Pattern>) {
    return value;
  } else {
    sparse_matrix<Type, support<Pattern>> result;

    for (std::size_t i{0}; i < position_count<Pattern>; ++i) {
      result.values[i] = read_listed<Pattern>(value.values, i);
    }

    return result;
  }
}

//! @brief A matrix of a pattern, of the values of a matrix of a pattern of
//! stored elements of their own listing its positions: each stored element is
//! the value of its first position.
template <auto Target, typename Type, auto Source>
[[nodiscard]] constexpr auto compress(const sparse_matrix<Type, Source> &value)
    -> sparse_matrix<Type, Target> {
  static constexpr auto indexes{[] {
    std::array<std::size_t, Target.stored> result{};

    for (std::size_t i{0}; i < Target.stored; ++i) {
      const sparse::position first{first_positions<Target>[i]};

      result[i] = Source.index_of(first.row, first.column);
    }

    return result;
  }()};

  sparse_matrix<Type, Target> result;

  for (std::size_t i{0}; i < Target.stored; ++i) {
    result.values[i] = value.values[indexes[i]];
  }

  return result;
}
} // namespace fcarouge::sparse_linear_algebra::internal

#endif // FCAROUGE_SPARSE_LINEAR_ALGEBRA_INTERNAL_STRUCTURE_HPP
