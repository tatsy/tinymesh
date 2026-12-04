# ----------
# Components
# ----------
if (TINYMESH_BUILD_SHARED)
  add_library(${TINYMESH_LIBRARY} SHARED)
  target_compile_definitions(${TINYMESH_LIBRARY} PUBLIC TINYMESH_SHARED PRIVATE TINYMESH_API_EXPORT)
else()
  add_library(${TINYMESH_LIBRARY} STATIC)
endif()

add_library(tinymesh::tinymesh ALIAS ${TINYMESH_LIBRARY})

set(TINYMESH_SOURCES
  core/bvh.cpp
  core/completion.cpp
  core/eigen.cpp
  core/external.cpp
  core/face.cpp
  core/halfedge.cpp
  core/mesh.cpp
  core/triangle.cpp
  core/vertex.cpp
  filters/denoise.cpp
  filters/smooth.cpp
  ops/dcharts.cpp
  ops/features.cpp
  ops/metrics.cpp
  ops/operators.cpp
  remesh/remesh.cpp
  remesh/simplify.cpp
  restore/completion.cpp
)

target_sources(${TINYMESH_LIBRARY} PRIVATE ${TINYMESH_SOURCES})
source_group(TREE "${CMAKE_CURRENT_SOURCE_DIR}" FILES ${TINYMESH_SOURCES})

target_compile_features(${TINYMESH_LIBRARY} PUBLIC cxx_std_20)
set_target_properties(${TINYMESH_LIBRARY} PROPERTIES POSITION_INDEPENDENT_CODE ON)

if (TINYMESH_BUILD_PYTHON)
  target_compile_definitions(${TINYMESH_LIBRARY}
    PUBLIC TINYMESH_PYTHON_MODULE=1)

  target_link_libraries(${TINYMESH_LIBRARY} PUBLIC pybind11::module)

  if (MSVC)
    target_compile_options(${TINYMESH_LIBRARY} PUBLIC /utf-8)
    target_compile_definitions(${TINYMESH_LIBRARY} PUBLIC _CRT_SECURE_NO_WARNINGS)
  endif()
endif()

if(MSVC)
  target_compile_options(${TINYMESH_LIBRARY} PRIVATE /MP /wd4251 /wd4819)
  set_property(SOURCE core/external.cpp APPEND PROPERTY COMPILE_OPTIONS /w)
else()
  target_compile_options(${TINYMESH_LIBRARY} PRIVATE -Wall)
  set_property(SOURCE core/external.cpp APPEND PROPERTY COMPILE_OPTIONS -w)
endif()

target_include_directories(${TINYMESH_LIBRARY}
  PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/.."
    "${CMAKE_CURRENT_SOURCE_DIR}"
)

target_link_libraries(${TINYMESH_LIBRARY}
  PUBLIC
    tinymesh::eigen
  PRIVATE
    tinymesh::spectra
    tinymesh::tinyobjloader
    tinymesh::tinyply
)

if(OpenMP_CXX_FOUND)
  target_link_libraries(${TINYMESH_LIBRARY} PUBLIC OpenMP::OpenMP_CXX)
endif()
