cmake_minimum_required(VERSION 3.20)

project(bvp_solve LANGUAGES Fortran)

include(CTest)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(BVP_STANDARD_FLAGS -std=f2018 -pedantic-errors)

set(BVP_WARNING_FLAGS
  -Wall
  -Wextra
  -Wpedantic
  -Wimplicit-interface
  -Wsurprising
)

set(BVP_DEBUG_COMPILE_FLAGS
  -g3
  -O0
  -fcheck=all
  -fbacktrace
  -finit-real=snan
  -finit-integer=-999999
  -ffpe-trap=invalid,zero,overflow
  -fno-omit-frame-pointer
  -fsanitize=address,undefined
)

set(BVP_DEBUG_LINK_FLAGS
  -fsanitize=address,undefined
  -fno-omit-frame-pointer
)

set(BVP_RELEASE_COMPILE_FLAGS
  -O3
  -march=native
  -funroll-loops
  -flto
  -fno-math-errno
)

set(BVP_RELEASE_LINK_FLAGS
  -flto
)

function(configure_bvp_target target)
  target_compile_options(${target} PRIVATE ${BVP_STANDARD_FLAGS})
  target_compile_options(${target} PRIVATE ${BVP_WARNING_FLAGS})

  foreach(flag IN LISTS BVP_DEBUG_COMPILE_FLAGS)
    target_compile_options(${target} PRIVATE $<$<CONFIG:Debug>:${flag}>)
  endforeach()

  foreach(flag IN LISTS BVP_RELEASE_COMPILE_FLAGS)
    target_compile_options(${target} PRIVATE $<$<CONFIG:Release>:${flag}>)
  endforeach()
endfunction()

function(configure_bvp_link_target target)
  foreach(flag IN LISTS BVP_DEBUG_LINK_FLAGS)
    target_link_options(${target} PRIVATE $<$<CONFIG:Debug>:${flag}>)
  endforeach()

  foreach(flag IN LISTS BVP_RELEASE_LINK_FLAGS)
    target_link_options(${target} PRIVATE $<$<CONFIG:Release>:${flag}>)
  endforeach()
endfunction()

function(configure_bvp_executable target)
  configure_bvp_target(${target})
  configure_bvp_link_target(${target})
endfunction()

function(setup_library target)
  set(MOD_DIR "${CMAKE_CURRENT_BINARY_DIR}/modules/${target}")

  file(MAKE_DIRECTORY "${MOD_DIR}")

  set_target_properties(${target} PROPERTIES
    Fortran_MODULE_DIRECTORY "${MOD_DIR}"
  )

  target_include_directories(${target} PUBLIC
    "${MOD_DIR}"
  )
endfunction()

add_library(common STATIC
  lib/common/precision_mod.f90
  lib/common/write_result.f90
)

setup_library(common)
configure_bvp_target(common)

add_library(newton_nd STATIC
  lib/newton_nd/function_interfaces.f90
  lib/newton_nd/derivative_matrix.f90
  lib/newton_nd/Gaussian_elimination.f90
  lib/newton_nd/newton-nd.f90
)

setup_library(newton_nd)
configure_bvp_target(newton_nd)
target_link_libraries(newton_nd PUBLIC common)

add_library(ode_solver STATIC
  lib/ode_solver/step_count.f90
  lib/ode_solver/rhs_function_interface.f90
  lib/ode_solver/rk4.f90
)

setup_library(ode_solver)
configure_bvp_target(ode_solver)
target_link_libraries(ode_solver PUBLIC common)

add_library(bvp_solver STATIC
  src/problem.f90
  src/shooting.f90
  src/grid_method.f90
)

setup_library(bvp_solver)
configure_bvp_target(bvp_solver)
target_link_libraries(bvp_solver PUBLIC ode_solver newton_nd)

add_executable(bvp_solve
  app/main.f90
)

target_link_libraries(bvp_solve PRIVATE bvp_solver)
configure_bvp_executable(bvp_solve)

if(BUILD_TESTING)
  add_subdirectory(test)
endif()
