add_executable(pseudo3D_stokes EXCLUDE_FROM_ALL main.cc)
target_compile_definitions(pseudo3D_stokes PUBLIC GRID_DIM=2)

dune_symlink_to_source_files(FILES "runStokesGeneric.py" "run_simulations.sh" "run_simulations_test.sh" "run_simulations_periodic_test.sh" "run_simulations_periodic_test_brinkman.sh" "genericInput.input" "genericInputPeriodic.input" "test_singlePrecipitate_2d_total_stokes" "test_periodic_BC" "test_singlePrecipitate_permCheck_stokes.py" "test_singlePrecipitate_permCheck_brinkmanVA.py" "references" "test_singlePrecipitate_2d_total_brinkmanVA" "run_simulations_test_stokes.sh" "run_simulations_test_brinkmanVA.sh" "test_singlePrecipitate_heightAveraged" "run_simulations_test_heightAveraged.sh")

dumux_add_test(NAME test_stokesSinglePrecipitate_permeabilityTestStokes
               TARGET pseudo3D_stokes
               COMMAND ./test_singlePrecipitate_permCheck_stokes.py)

dumux_add_test(NAME test_stokesSinglePrecipitate_permeabilityTestBrinkmanVA
               TARGET pseudo3D_stokes
               COMMAND ./test_singlePrecipitate_permCheck_brinkmanVA.py)

dumux_add_test(NAME test_stokesSinglePrecipitate_no_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_no_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_no-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_no.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_quarter_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_quarter_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_quarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_quarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_half_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_half_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_half-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_half.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_threeQuarter_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_threeQuarter_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_threeQuarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_threeQuarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_full_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_full_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_full-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_full.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_fiveQuarter_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_fiveQuarter_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_fiveQuarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_fiveQuarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_threeHalf_stokes
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_threeHalf_stokes-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes/hx_singlePrecipitate_threeHalf-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_threeHalf.input")
                       
dumux_add_test(NAME test_stokesSinglePrecipitate_no_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_no_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_no-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_no.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_quarter_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_quarter_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_quarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_quarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_half_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_half_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_half-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_half.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_threeQuarter_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_threeQuarter_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_threeQuarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_threeQuarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_full_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_full_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_full-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_full.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_fiveQuarter_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_fiveQuarter_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_fiveQuarter-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_fiveQuarter.input")

dumux_add_test(NAME test_stokesSinglePrecipitate_threeHalf_brinkmanVA
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/singlePrecipitate_threeHalf_brinkmanVA-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA/hx_singlePrecipitate_threeHalf-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes hx_singlePrecipitate_threeHalf.input")

dumux_add_test(NAME test_pipesPeriodicBrinkman
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/pipesPeriodicBrinkman-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_periodic_BC/pipesPeriodic-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes pipesPeriodicBrinkman.input")

dumux_add_test(NAME test_ellipsePeriodicBrinkman
              TARGET pseudo3D_stokes
              COMMAND ${CMAKE_SOURCE_DIR}/../dumux/bin/testing/dumux_runtest.py
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_CURRENT_BINARY_DIR}/references/ellipsePeriodicBrinkman-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/test_periodic_BC/ellipsePeriodic-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/pseudo3D_stokes ellipsePeriodicBrinkman.input")

foreach(test_name_singlePrecipitate_stokes IN ITEMS test_stokesSinglePrecipitate_no_stokes
                           test_stokesSinglePrecipitate_quarter_stokes
                           test_stokesSinglePrecipitate_half_stokes
                           test_stokesSinglePrecipitate_threeQuarter_stokes
                           test_stokesSinglePrecipitate_full_stokes
                           test_stokesSinglePrecipitate_fiveQuarter_stokes
                           test_stokesSinglePrecipitate_threeHalf_stokes)
set_tests_properties(${test_name_singlePrecipitate_stokes} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_stokes)
endforeach()

foreach(test_name_singlePrecipitate_brinkmanVA IN ITEMS test_stokesSinglePrecipitate_no_brinkmanVA
                           test_stokesSinglePrecipitate_quarter_brinkmanVA
                           test_stokesSinglePrecipitate_half_brinkmanVA
                           test_stokesSinglePrecipitate_threeQuarter_brinkmanVA
                           test_stokesSinglePrecipitate_full_brinkmanVA
                           test_stokesSinglePrecipitate_fiveQuarter_brinkmanVA
                           test_stokesSinglePrecipitate_threeHalf_brinkmanVA)
set_tests_properties(${test_name_singlePrecipitate_brinkmanVA} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_singlePrecipitate_2d_total_brinkmanVA)
endforeach()

foreach(test_name_periodic IN ITEMS test_pipesPeriodicBrinkman
                           test_ellipsePeriodicBrinkman)
set_tests_properties(${test_name_periodic} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_periodic_BC)
endforeach()

# The permeability campaign tests re-run every simulation inside the two
# test data directories, writing the same input and vtu files that the
# per-geometry tests produce and compare. Under parallel ctest
# execution this races. 
set(stokesDataLocks "")
set(brinkmanVADataLocks "")
foreach(geom IN ITEMS no quarter half threeQuarter full fiveQuarter threeHalf)
    set_property(TEST test_stokesSinglePrecipitate_${geom}_stokes PROPERTY RESOURCE_LOCK stokesData_${geom})
    set_property(TEST test_stokesSinglePrecipitate_${geom}_brinkmanVA PROPERTY RESOURCE_LOCK brinkmanVAData_${geom})
    list(APPEND stokesDataLocks stokesData_${geom})
    list(APPEND brinkmanVADataLocks brinkmanVAData_${geom})
endforeach()
set_property(TEST test_stokesSinglePrecipitate_permeabilityTestStokes PROPERTY RESOURCE_LOCK ${stokesDataLocks})
set_property(TEST test_stokesSinglePrecipitate_permeabilityTestBrinkmanVA PROPERTY RESOURCE_LOCK ${brinkmanVADataLocks})
