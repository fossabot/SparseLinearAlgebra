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

#include <complex>
#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace fcarouge::test {
namespace {
using literals::operator""_c;

template <typename Matrix, std::size_t Row, std::size_t Column>
concept writable_at =
    std::same_as<
        decltype(std::declval<
                 Matrix &>()[std::integral_constant<std::size_t, Row>{},
                             std::integral_constant<std::size_t, Column>{}]),
        typename decltype(std::declval<Matrix &>().values)::value_type &> and
    std::same_as<
        decltype(std::declval<Matrix &>().template at<Row, Column>()),
        typename decltype(std::declval<Matrix &>().values)::value_type &>;

template <typename Matrix>
concept run_time_writable = requires(Matrix value) {
  { value[std::size_t{0}, std::size_t{1}] } -> std::same_as<double &>;
};

using symmetric = sparse_matrix<double, sparse::symmetric<sparse::dense<2, 2>>>;
using skew = sparse_matrix<double, sparse::skew_symmetric<sparse::dense<2, 2>>>;
using hermitian =
    sparse_matrix<std::complex<double>, sparse::hermitian<sparse::dense<2, 2>>>;
using toeplitz = sparse_matrix<double, sparse::toeplitz<sparse::dense<2, 2>>>;
inline constexpr sparse::pattern transition_pattern{
    sparse::shape<2, 2>, {{0, 0, 1_c}, {0, 1}, {1, 1, 1_c}}};
using transition = sparse_matrix<double, transition_pattern>;
using identity = sparse_matrix<double, sparse::identity<2>>;

//! @test Verifies a position reading its stored element as is has a reference,
//! its mirror as is included, and a structural constant, or a position
//! reading its stored element negated or conjugated, has none.
static_assert(writable_at<symmetric, 0, 1>);
static_assert(writable_at<symmetric, 1, 0>);
static_assert(writable_at<skew, 0, 1>);
static_assert(not writable_at<skew, 1, 0>);
static_assert(not writable_at<skew, 0, 0>);
static_assert(writable_at<hermitian, 0, 1>);
static_assert(not writable_at<hermitian, 1, 0>);
static_assert(writable_at<toeplitz, 1, 1>);
static_assert(writable_at<transition, 0, 1>);
static_assert(not writable_at<transition, 0, 0>);
static_assert(not writable_at<identity, 0, 0>);

//! @test Verifies the run-time reference access of every pattern whose every
//! position reads a stored element as is, and of no other.
static_assert(run_time_writable<symmetric>);
static_assert(run_time_writable<toeplitz>);
static_assert(run_time_writable<sparse_matrix<double, sparse::dense<2, 2>>>);
static_assert(not run_time_writable<skew>);
static_assert(not run_time_writable<transition>);
static_assert(
    not run_time_writable<sparse_matrix<double, sparse::diagonal<2>>>);

//! @test Verifies the storage holds the stored elements only.
static_assert(sizeof(symmetric) == 3 * sizeof(double));
static_assert(sizeof(skew) == sizeof(double));
static_assert(sizeof(transition) == sizeof(double));

//! @test Verifies the conversions which cannot lose a value, and only them.
static_assert(std::is_convertible_v<
              symmetric, sparse_matrix<double, sparse::dense<2, 2>>>);
static_assert(
    std::is_convertible_v<skew, sparse_matrix<double, sparse::dense<2, 2>>>);
static_assert(std::is_convertible_v<
              identity, sparse_matrix<double, sparse::diagonal<2>>>);
static_assert(std::is_convertible_v<identity, transition>);
static_assert(std::is_convertible_v<identity, symmetric>);
static_assert(not std::is_convertible_v<
              sparse_matrix<double, sparse::dense<2, 2>>, symmetric>);
static_assert(not std::is_convertible_v<symmetric, skew>);
static_assert(not std::is_convertible_v<transition, identity>);
static_assert(not std::is_convertible_v<symmetric, toeplitz>);
} // namespace
} // namespace fcarouge::test
