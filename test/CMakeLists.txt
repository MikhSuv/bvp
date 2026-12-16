add_library(bvp_test_support STATIC
  test_support.f90
)

setup_library(bvp_test_support)
configure_bvp_target(bvp_test_support)
target_link_libraries(bvp_test_support PUBLIC bvp_solver)

function(add_bvp_test name)
  add_executable(${name} ${name}.f90)
  target_link_libraries(${name} PRIVATE bvp_test_support)
  configure_bvp_executable(${name})

  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    LABELS "unit"
  )
endfunction()

add_bvp_test(test_problem)
add_bvp_test(test_shooting)
add_bvp_test(test_grid)
