# Make autodiff's Eigen support build with Eigen 5, where
# Eigen::internal::SingleRange became a class template. autodiff 1.1.2 (its
# latest release) names it as a plain type in two VectorTraits
# specializations. Run as the FetchContent PATCH_COMMAND in the autodiff source
# directory; running it again leaves a patched file unchanged.

set(_file "autodiff/common/eigen.hpp")
file(READ "${_file}" _content)

if(_content MATCHES "SingleRange<N>")
  return()
endif()

set(_old_guard "#if EIGEN_VERSION_AT_LEAST(3, 3, 90)\n")
set(_old_row "Eigen::IndexedView<VectorType, IndicesType, Eigen::internal::SingleRange>")
set(_old_col "Eigen::IndexedView<VectorType, Eigen::internal::SingleRange, IndicesType>")
foreach(_needle IN ITEMS _old_guard _old_row _old_col)
  string(FIND "${_content}" "${${_needle}}" _pos)
  if(_pos EQUAL -1)
    message(FATAL_ERROR "autodiff-eigen5.cmake: unexpected ${_file}; the patch needs updating.")
  endif()
endforeach()

# Extract the block between the version guard and its #endif, then emit an
# Eigen 5 variant (template SingleRange<N>) ahead of the original one.
string(FIND "${_content}" "${_old_guard}" _begin)
string(LENGTH "${_old_guard}" _guard_len)
math(EXPR _body_begin "${_begin} + ${_guard_len}")
string(SUBSTRING "${_content}" ${_body_begin} -1 _rest)
string(FIND "${_rest}" "#endif" _body_len)
string(SUBSTRING "${_rest}" 0 ${_body_len} _body)

set(_body5 "${_body}")
string(REPLACE "template<typename VectorType, typename IndicesType>"
               "template<typename VectorType, typename IndicesType, Eigen::Index N>" _body5 "${_body5}")
string(REPLACE "Eigen::internal::SingleRange>" "Eigen::internal::SingleRange<N>>" _body5 "${_body5}")
string(REPLACE "Eigen::internal::SingleRange," "Eigen::internal::SingleRange<N>," _body5 "${_body5}")

string(SUBSTRING "${_content}" 0 ${_begin} _head)
string(SUBSTRING "${_rest}" ${_body_len} -1 _tail)
set(_content "${_head}#if EIGEN_VERSION_AT_LEAST(5, 0, 0)\n${_body5}#elif EIGEN_VERSION_AT_LEAST(3, 3, 90)\n${_body}${_tail}")

file(WRITE "${_file}" "${_content}")
message(STATUS "Patched ${_file} for Eigen 5")
