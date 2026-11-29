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
using sparse::diagonal;
using sparse::lower_triangular;
using sparse::pattern;
using sparse::pattern_intersection;
using sparse::pattern_product;
using sparse::pattern_transpose;
using sparse::pattern_union;
using sparse::shape;
using sparse::tridiagonal;
using sparse::upper_triangular;

inline constexpr pattern rectangular{shape<2, 3>, {{0, 2}, {1, 0}}};
inline constexpr pattern first_row{shape<3, 3>, {{0, 0}, {0, 1}, {0, 2}}};
inline constexpr pattern last_column{shape<3, 3>, {{0, 2}, {1, 2}, {2, 2}}};

//! @test Verifies the union, and that it is commutative and idempotent.
static_assert(pattern_union<first_row, last_column>.stored == 5);
static_assert(pattern_union<first_row, last_column> ==
              pattern_union<last_column, first_row>);
static_assert(pattern_union<first_row, first_row> == first_row);
static_assert(pattern_union<first_row, sparse::zero<3, 3>> == first_row);
static_assert(pattern_union<diagonal<3>, tridiagonal<3>> == tridiagonal<3>);
static_assert(pattern_union<lower_triangular<3>, upper_triangular<3>> ==
              sparse::dense<3, 3>);

//! @test Verifies the intersection.
static_assert(pattern_intersection<first_row, last_column> ==
              pattern{shape<3, 3>, {{0, 2}}});
static_assert(pattern_intersection<first_row, sparse::zero<3, 3>>.stored == 0);
static_assert(pattern_intersection<lower_triangular<3>, upper_triangular<3>> ==
              diagonal<3>);

//! @test Verifies the transposition, its shape, and that it is an involution
//! that keeps the row-major order.
static_assert(pattern_transpose<rectangular> ==
              pattern{shape<3, 2>, {{0, 1}, {2, 0}}});
static_assert(pattern_transpose<pattern_transpose<rectangular>> == rectangular);
static_assert(pattern_transpose<lower_triangular<3>> == upper_triangular<3>);
static_assert(pattern_transpose<diagonal<3>> == diagonal<3>);
static_assert(pattern_transpose<first_row> ==
              pattern{shape<3, 3>, {{0, 0}, {1, 0}, {2, 0}}});

//! @test Verifies the structural product of well-known families.
static_assert(pattern_product<diagonal<3>, diagonal<3>> == diagonal<3>);
static_assert(pattern_product<diagonal<3>, tridiagonal<3>> == tridiagonal<3>);
static_assert(pattern_product<tridiagonal<3>, diagonal<3>> == tridiagonal<3>);
static_assert(pattern_product<tridiagonal<4>, tridiagonal<4>> ==
              sparse::banded<4, 4, 2, 2>);
static_assert(pattern_product<lower_triangular<3>, lower_triangular<3>> ==
              lower_triangular<3>);
static_assert(pattern_product<upper_triangular<3>, upper_triangular<3>> ==
              upper_triangular<3>);
static_assert(pattern_product<lower_triangular<3>, upper_triangular<3>> ==
              sparse::dense<3, 3>);

//! @test Verifies a structural zero annihilates the product.
static_assert(pattern_product<sparse::zero<3, 3>, sparse::dense<3, 3>>.stored ==
              0);
static_assert(pattern_product<sparse::dense<3, 3>, sparse::zero<3, 3>>.stored ==
              0);

//! @test Verifies the product of two non-empty patterns that never meet.
inline constexpr pattern first_column{shape<2, 2>, {{0, 0}, {1, 0}}};
inline constexpr pattern second_row{shape<2, 2>, {{1, 0}, {1, 1}}};

static_assert(pattern_product<first_column, second_row>.stored == 0);

//! @test Verifies the product's shape.
static_assert(pattern_product<rectangular, sparse::dense<3, 4>>.rows == 2);
static_assert(pattern_product<rectangular, sparse::dense<3, 4>>.columns == 4);

//! @test Verifies transposition reverses the product.
static_assert(pattern_transpose<pattern_product<first_row, last_column>> ==
              pattern_product<pattern_transpose<last_column>,
                              pattern_transpose<first_row>>);

//! @test Verifies the count of elementary products, not of result positions.
static_assert(sparse::product_term_count<diagonal<3>, diagonal<3>> == 3);
static_assert(sparse::product_term_count<tridiagonal<3>, tridiagonal<3>> == 17);
static_assert(
    sparse::product_term_count<sparse::dense<3, 3>, sparse::dense<3, 3>> == 27);

//! @test Verifies the subset relation.
static_assert(sparse::is_subset_of<diagonal<3>, tridiagonal<3>>);
static_assert(not sparse::is_subset_of<tridiagonal<3>, diagonal<3>>);
static_assert(sparse::is_subset_of<sparse::zero<3, 3>, diagonal<3>>);
static_assert(sparse::is_subset_of<diagonal<3>, diagonal<3>>);
static_assert(not sparse::is_subset_of<diagonal<3>, diagonal<2>>);

//! @test Verifies the structural rank, of square and rectangular patterns, and
//! of a pattern whose matching reassigns a row to reach its maximum.
inline constexpr pattern reassigned{shape<2, 2>, {{0, 0}, {0, 1}, {1, 0}}};
inline constexpr pattern anti_diagonal{shape<3, 3>, {{0, 2}, {1, 1}, {2, 0}}};

static_assert(sparse::structural_rank<diagonal<4>> == 4);
static_assert(sparse::structural_rank<sparse::dense<3, 2>> == 2);
static_assert(sparse::structural_rank<sparse::dense<2, 3>> == 2);
static_assert(sparse::structural_rank<sparse::zero<3, 3>> == 0);
static_assert(sparse::structural_rank<first_row> == 1);
static_assert(sparse::structural_rank<last_column> == 1);
static_assert(sparse::structural_rank<reassigned> == 2);
static_assert(sparse::structural_rank<pattern{
                  shape<3, 3>, {{0, 0}, {0, 1}, {1, 1}, {1, 2}, {2, 0}}}> == 3);
static_assert(sparse::structural_rank<anti_diagonal> == 3);
static_assert(sparse::structural_rank<rectangular> == 2);

//! @test Verifies the structural symmetry, of symmetric families, of patterns
//! asymmetric by a single position, and of rectangular patterns.
static_assert(sparse::is_structurally_symmetric<diagonal<3>>);
static_assert(sparse::is_structurally_symmetric<tridiagonal<4>>);
static_assert(sparse::is_structurally_symmetric<sparse::banded<4, 4, 2, 2>>);
static_assert(sparse::is_structurally_symmetric<sparse::dense<3, 3>>);
static_assert(sparse::is_structurally_symmetric<sparse::zero<3, 3>>);
static_assert(sparse::is_structurally_symmetric<sparse::dense<1, 1>>);
static_assert(sparse::is_structurally_symmetric<anti_diagonal>);
static_assert(sparse::is_structurally_symmetric<reassigned>);
static_assert(not sparse::is_structurally_symmetric<first_row>);
static_assert(not sparse::is_structurally_symmetric<lower_triangular<3>>);
static_assert(
    not sparse::is_structurally_symmetric<sparse::banded<4, 4, 1, 2>>);
static_assert(not sparse::is_structurally_symmetric<pattern{
                  shape<2, 2>, {{0, 0}, {0, 1}, {1, 1}}}>);
static_assert(not sparse::is_structurally_symmetric<sparse::dense<2, 3>>);
static_assert(not sparse::is_structurally_symmetric<sparse::zero<2, 3>>);

//! @test Verifies the structural quotient: a diagonal denominator keeps the
//! numerator's pattern, a triangular one closes it in the direction of its
//! substitution, a block-diagonal one by blocks, and an irreducible one fills
//! the rows it reaches.
inline constexpr pattern first_of_row{shape<1, 3>, {{0, 0}}};
inline constexpr pattern last_of_row{shape<1, 3>, {{0, 2}}};
inline constexpr pattern blocks{shape<3, 3>,
                                {{0, 0}, {0, 1}, {1, 0}, {1, 1}, {2, 2}}};

static_assert(sparse::pattern_quotient<diagonal<3>, diagonal<3>> ==
              diagonal<3>);
static_assert(sparse::pattern_quotient<tridiagonal<3>, diagonal<3>> ==
              tridiagonal<3>);
static_assert(sparse::pattern_quotient<first_of_row, diagonal<3>> ==
              first_of_row);
static_assert(sparse::pattern_quotient<first_of_row, upper_triangular<3>> ==
              sparse::dense<1, 3>);
static_assert(sparse::pattern_quotient<first_of_row, lower_triangular<3>> ==
              first_of_row);
static_assert(sparse::pattern_quotient<last_of_row, lower_triangular<3>> ==
              sparse::dense<1, 3>);
static_assert(sparse::pattern_quotient<diagonal<3>, lower_triangular<3>> ==
              lower_triangular<3>);
static_assert(sparse::pattern_quotient<diagonal<3>, upper_triangular<3>> ==
              upper_triangular<3>);
static_assert(sparse::pattern_quotient<diagonal<3>, blocks> == blocks);
static_assert(sparse::pattern_quotient<first_of_row, blocks> ==
              pattern{shape<1, 3>, {{0, 0}, {0, 1}}});
static_assert(sparse::pattern_quotient<diagonal<3>, tridiagonal<3>> ==
              sparse::dense<3, 3>);
static_assert(sparse::pattern_quotient<diagonal<3>, anti_diagonal> ==
              anti_diagonal);
static_assert(sparse::pattern_quotient<sparse::zero<2, 3>, tridiagonal<3>> ==
              sparse::zero<2, 3>);
static_assert(sparse::pattern_quotient<rectangular, diagonal<3>> ==
              rectangular);

//! @test Verifies the pattern of the Cholesky factor: the lower triangle of a
//! diagonal, a band, or block-diagonal pattern without fill-in, of a dense
//! pattern the lower triangle, and of a cycle the single position its
//! elimination fills in.
inline constexpr pattern cycle{shape<4, 4>,
                               {{0, 0},
                                {0, 1},
                                {0, 3},
                                {1, 0},
                                {1, 1},
                                {1, 2},
                                {2, 1},
                                {2, 2},
                                {2, 3},
                                {3, 0},
                                {3, 2},
                                {3, 3}}};

static_assert(sparse::pattern_cholesky<diagonal<4>> == diagonal<4>);
static_assert(sparse::pattern_cholesky<tridiagonal<4>> ==
              sparse::banded<4, 4, 1, 0>);
static_assert(sparse::pattern_cholesky<sparse::banded<5, 5, 2, 2>> ==
              sparse::banded<5, 5, 2, 0>);
static_assert(sparse::pattern_cholesky<blocks> ==
              pattern{shape<3, 3>, {{0, 0}, {1, 0}, {1, 1}, {2, 2}}});
static_assert(sparse::pattern_cholesky<sparse::dense<3, 3>> ==
              lower_triangular<3>);
static_assert(sparse::pattern_cholesky<sparse::dense<1, 1>> ==
              sparse::dense<1, 1>);
static_assert(sparse::pattern_cholesky<cycle> == pattern{shape<4, 4>,
                                                         {{0, 0},
                                                          {1, 0},
                                                          {1, 1},
                                                          {2, 1},
                                                          {2, 2},
                                                          {3, 0},
                                                          {3, 1},
                                                          {3, 2},
                                                          {3, 3}}});

//! @test Verifies the order of the rows and the columns decides the fill-in: an
//! arrow pattern factors without fill-in when its dense row and column come
//! last, and fills the whole lower triangle when they come first.
inline constexpr pattern arrow_last{
    shape<4, 4>, [](std::size_t row, std::size_t column) -> bool {
      return row == column || row == 3 || column == 3;
    }};
inline constexpr pattern arrow_first{
    shape<4, 4>, [](std::size_t row, std::size_t column) -> bool {
      return row == column || row == 0 || column == 0;
    }};

static_assert(sparse::pattern_cholesky<arrow_last> ==
              pattern_intersection<arrow_last, lower_triangular<4>>);
static_assert(sparse::pattern_cholesky<arrow_first> == lower_triangular<4>);

//! @test Verifies the product of the factor and its transpose stores every
//! position of the factored pattern.
static_assert(
    sparse::is_subset_of<
        cycle,
        pattern_product<sparse::pattern_cholesky<cycle>,
                        pattern_transpose<sparse::pattern_cholesky<cycle>>>>);
static_assert(sparse::is_subset_of<
              arrow_first,
              pattern_product<
                  sparse::pattern_cholesky<arrow_first>,
                  pattern_transpose<sparse::pattern_cholesky<arrow_first>>>>);

//! @test Verifies the factor rejects a pattern not structurally symmetric,
//! rectangular, or without its diagonal.
template <auto Pattern>
concept factorable = requires { sparse::pattern_cholesky<Pattern>; };

static_assert(factorable<tridiagonal<3>>);
static_assert(not factorable<lower_triangular<3>>);
static_assert(not factorable<sparse::dense<2, 3>>);
static_assert(not factorable<anti_diagonal>);
static_assert(not factorable<sparse::zero<3, 3>>);
} // namespace
} // namespace fcarouge::test
