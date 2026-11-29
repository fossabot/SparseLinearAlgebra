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

#include <cstddef>

namespace fcarouge::test {
namespace {
using literals::operator""_c;
using sparse::mirror_of;
using sparse::pattern;
using sparse::shape;

//! @test Verifies the named patterns store only their distinct values.
static_assert(sparse::symmetric<sparse::dense<3, 3>>.stored == 6);
static_assert(sparse::symmetric<sparse::dense<3, 3>>.constants == 0);
static_assert(sparse::symmetric<sparse::tridiagonal<4>>.stored == 7);
static_assert(sparse::symmetric<sparse::tridiagonal<4>>.constants == 6);
static_assert(sparse::skew_symmetric<sparse::dense<3, 3>>.stored == 3);
static_assert(sparse::skew_symmetric<sparse::dense<3, 3>>.constants == 3);
static_assert(sparse::hermitian<sparse::dense<3, 3>>.stored == 6);
static_assert(sparse::skew_hermitian<sparse::dense<3, 3>>.stored == 6);
static_assert(sparse::toeplitz<sparse::dense<3, 3>>.stored == 5);
static_assert(sparse::toeplitz<sparse::tridiagonal<4>>.stored == 3);
static_assert(sparse::scalar<3>.stored == 1);
static_assert(sparse::scalar<3>.constants == 6);
static_assert(sparse::identity<3>.stored == 0);
static_assert(sparse::identity<3>.constants == 9);

//! @test Verifies how each position reads its value: a mirror reads the stored
//! element of its first position, as is, negated, conjugated, or both, and a
//! structural constant its value.
inline constexpr auto symmetric{sparse::symmetric<sparse::dense<2, 2>>};
inline constexpr auto skew{sparse::skew_symmetric<sparse::dense<2, 2>>};
inline constexpr auto hermitian{sparse::hermitian<sparse::dense<2, 2>>};
inline constexpr auto skew_hermitian{
    sparse::skew_hermitian<sparse::dense<2, 2>>};

static_assert(symmetric.index_of(1, 0) == symmetric.index_of(0, 1));
static_assert(symmetric.stores(1, 0));
static_assert(not symmetric.element_at(1, 0).negated);
static_assert(skew.element_at(1, 0).negated);
static_assert(not skew.element_at(1, 0).conjugated);
static_assert(not skew.stores(0, 0));
static_assert(skew.element_at(0, 0).constant);
static_assert(skew.element_at(0, 0).value == 0);
static_assert(hermitian.element_at(1, 0).conjugated);
static_assert(not hermitian.element_at(1, 0).negated);
static_assert(skew_hermitian.element_at(1, 0).conjugated);
static_assert(skew_hermitian.element_at(1, 0).negated);
static_assert(sparse::identity<2>.element_at(1, 1).value == 1);
static_assert(sparse::identity<2>.index_of(1, 1) == sparse::absent);

//! @test Verifies a listed pattern is normalized: the first position of a
//! stored element in row-major order reads it as is, whichever position the
//! entries name the mirror of, so that equal structures are one type.
inline constexpr pattern listed_skew{shape<2, 2>,
                                     {{1, 0}, {0, 1, -mirror_of(1, 0)}}};

static_assert(listed_skew == skew);
static_assert(not listed_skew.element_at(0, 1).negated);
static_assert(listed_skew.element_at(1, 0).negated);

inline constexpr pattern listed_hermitian{
    shape<2, 2>, {{0, 0}, {0, 1}, {1, 0, conj(mirror_of(0, 1))}, {1, 1}}};

static_assert(listed_hermitian == hermitian);

//! @test Verifies a listed structural constant is counted as a constant, and
//! a pattern of stored elements of their own only is the pattern of its
//! positions.
inline constexpr pattern transition{shape<2, 2>,
                                    {{0, 0, 1_c}, {0, 1}, {1, 1, 1_c}}};

static_assert(transition.stored == 1);
static_assert(transition.constants == 3);
static_assert(transition.element_at(0, 0).constant);
static_assert(transition.index_of(0, 1) == 0);
static_assert(pattern{shape<2, 2>, {{0, 0}, {0, 1}, {1, 0}, {1, 1}}} ==
              sparse::dense<2, 2>);
static_assert(not(symmetric == sparse::dense<2, 2>));

//! @test Verifies the structure of the results of the operations, found from
//! the symbolic values of their positions.
inline constexpr auto dense{sparse::dense<3, 3>};
inline constexpr auto s3{sparse::symmetric<sparse::dense<3, 3>>};
inline constexpr auto w3{sparse::skew_symmetric<sparse::dense<3, 3>>};
inline constexpr auto t3{sparse::toeplitz<sparse::dense<3, 3>>};
inline constexpr auto h3{sparse::hermitian<sparse::dense<3, 3>>};

static_assert(sparse::pattern_sum<s3, s3> == s3);
static_assert(sparse::pattern_difference<s3, s3> == s3);
static_assert(sparse::pattern_negation<s3> == s3);
static_assert(sparse::pattern_scaled<s3> == s3);
static_assert(sparse::pattern_transpose<s3> == s3);
static_assert(sparse::pattern_product<sparse::identity<3>, s3> == s3);
static_assert(sparse::pattern_product<s3, s3> == dense);
static_assert(sparse::pattern_sum<w3, w3> == w3);
static_assert(sparse::pattern_transpose<w3> == w3);
static_assert(sparse::pattern_sum<s3, w3> == dense);
static_assert(sparse::pattern_sum<t3, t3> == t3);
static_assert(sparse::pattern_product<t3, t3> == dense);
static_assert(sparse::pattern_sum<h3, h3> == h3);
static_assert(sparse::pattern_scaled<h3> == dense);
static_assert(sparse::pattern_sum<s3, h3> == dense);
static_assert(sparse::pattern_sum<sparse::scalar<3>, sparse::scalar<3>> ==
              sparse::scalar<3>);
static_assert(sparse::pattern_scaled<sparse::identity<3>> == sparse::scalar<3>);

//! @test Verifies the structural constants of a result: a sum of constants is
//! a constant, a zero a structural zero.
static_assert(
    sparse::pattern_sum<sparse::identity<2>, sparse::identity<2>>.stored == 0);
static_assert(sparse::pattern_sum<sparse::identity<2>, sparse::identity<2>>
                  .element_at(0, 0)
                  .value == 2);
static_assert(
    sparse::pattern_difference<sparse::identity<2>, sparse::identity<2>> ==
    sparse::zero<2, 2>);
static_assert(
    sparse::pattern_negation<sparse::identity<2>>.element_at(1, 1).value == -1);
static_assert(sparse::pattern_product<transition, transition>.stored == 1);
static_assert(
    sparse::pattern_product<transition, transition>.element_at(1, 1).value ==
    1);

//! @test Verifies the symmetry of a product of a matrix with the transposed of
//! the same matrix is not found: it depends on the operands being the same
//! object, which their types cannot tell.
static_assert(sparse::pattern_product<sparse::pattern_product<dense, s3>,
                                      sparse::pattern_transpose<dense>> ==
              dense);
} // namespace
} // namespace fcarouge::test
