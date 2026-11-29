#[[ Sparse Linear Algebra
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

For more information, please refer to <https://unlicense.org> ]]

if(NOT BUILD_TESTING OR CMAKE_CROSSCOMPILING)
  return()
endif()

add_subdirectory("addition")
add_subdirectory("amalgamate")
add_subdirectory("assign")
add_subdirectory("at")
add_subdirectory("constexpr")
add_subdirectory("constructor")
add_subdirectory("differential")
add_subdirectory("division")
add_subdirectory("dot")
add_subdirectory("equal_to")
add_subdirectory("format")
add_subdirectory("freestanding")
add_subdirectory("install")
add_subdirectory("matrix_frob_norm")
add_subdirectory("matrix_inf_norm")
add_subdirectory("matrix_one_norm")
add_subdirectory("minus")
add_subdirectory("multiplication")
add_subdirectory("non_finite")
add_subdirectory("operation_count")
add_subdirectory("pattern")
add_subdirectory("pattern_algebra")
add_subdirectory("realtime")
add_subdirectory("scalability")
add_subdirectory("scale")
add_subdirectory("singleton")
add_subdirectory("square_root")
add_subdirectory("storage")
add_subdirectory("structure")
add_subdirectory("subtraction")
add_subdirectory("transposed")
