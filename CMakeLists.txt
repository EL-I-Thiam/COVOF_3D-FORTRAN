cmake_minimum_required(VERSION 3.20)
project(COVOF_3D_FORTRAN LANGUAGES Fortran)

# Exigence stricte : Fortran 2018 pur sans extensions non standard
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)
set(CMAKE_Fortran_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Type de build (Debug, Release, RelWithDebInfo)" FORCE)
endif()

find_package(MPI REQUIRED COMPONENTS Fortran)

option(COVOF3D_STRICT_F18 "Activer la vérification stricte -std=f2018 -Wall -Wextra" ON)
option(COVOF3D_ENABLE_TESTS "Activer les tests CTest" ON)

set(COVOF3D_FLAGS "")
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    if(COVOF3D_STRICT_F18)
        list(APPEND COVOF3D_FLAGS -std=f2018 -fimplicit-none -Wall -Wextra -Wimplicit-interface)
    endif()
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native -funroll-loops")
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow")
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
    if(COVOF3D_STRICT_F18)
        list(APPEND COVOF3D_FLAGS -stand f18 -warn all)
    endif()
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -xHost")
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -check all -traceback -fpe0")
endif()

set(COVOF3D_CORE_SOURCES
    src/module_precision.f90
    src/module_constants.f90
    src/module_eos.f90
    src/module_json.f90
    src/module_config.f90
    src/module_mesh_3d.f90
    src/module_fields_3d.f90
    src/module_mpi_comm_3d.f90
    src/module_vtk_writer_3d.f90
    src/module_checkpoint_3d.f90
    src/module_multigrid_3d.f90
    src/module_navier_stokes_3d.f90
    src/module_linear_solvers_3d.f90
    src/module_interface_reconstruction_3d.f90
    src/module_markers_3d.f90
    src/module_interface_vof_3d.f90
    src/module_compressible_3d.f90
    src/module_turbulence_3d.f90
    src/module_biofilm_3d.f90
    src/module_scalar_vsm_3d.f90
    src/module_simulation_3d.f90
)

add_library(covof3d_core STATIC ${COVOF3D_CORE_SOURCES})
target_compile_options(covof3d_core PRIVATE ${COVOF3D_FLAGS})
target_link_libraries(covof3d_core PUBLIC MPI::MPI_Fortran)
set_target_properties(covof3d_core PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules"
)
target_include_directories(covof3d_core PUBLIC "${CMAKE_CURRENT_BINARY_DIR}/modules")

add_executable(covof3d_fortran src/covof3d_main.f90)
target_compile_options(covof3d_fortran PRIVATE ${COVOF3D_FLAGS})
target_link_libraries(covof3d_fortran PRIVATE covof3d_core MPI::MPI_Fortran)

if(APPLE)
    target_link_libraries(covof3d_fortran PRIVATE "-framework Accelerate")
else()
    find_package(LAPACK QUIET)
    if(LAPACK_FOUND)
        target_link_libraries(covof3d_fortran PRIVATE LAPACK::LAPACK)
    endif()
endif()

set_target_properties(covof3d_fortran PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin"
)

if(COVOF3D_ENABLE_TESTS)
    enable_testing()

    add_executable(test_f18_mpi_smoke tests/test_f18_mpi_smoke.f90)
    target_compile_options(test_f18_mpi_smoke PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_f18_mpi_smoke PRIVATE covof3d_core MPI::MPI_Fortran)
    add_test(
        NAME s0_smoke_f18_mpi_4ranks
        COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:test_f18_mpi_smoke>
    )

    add_executable(test_eos_config_3d tests/test_eos_config_3d.f90)
    target_compile_options(test_eos_config_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_eos_config_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    add_test(
        NAME s1_j1_eos_config_json_3d
        COMMAND $<TARGET_FILE:test_eos_config_3d>
    )

    add_executable(test_mesh_fields_3d tests/test_mesh_fields_3d.f90)
    target_compile_options(test_mesh_fields_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_mesh_fields_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 3 8 12)
        add_test(
            NAME s1_j1_mesh_fields_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_mesh_fields_3d>
        )
    endforeach()

    add_executable(test_mpi_comm_3d tests/test_mpi_comm_3d.f90)
    target_compile_options(test_mpi_comm_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_mpi_comm_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 4 8 12)
        add_test(
            NAME s1_j2_mpi_comm_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_mpi_comm_3d>
        )
    endforeach()

    add_executable(test_vtk_binary_3d tests/test_vtk_binary_3d.f90)
    target_compile_options(test_vtk_binary_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_vtk_binary_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_test(
        NAME s1_j2_vtk_binary_write_np8
        COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} 8 $<TARGET_FILE:test_vtk_binary_3d>
    )
    add_test(
        NAME s1_j2_vtk_binary_verify_python
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vtk_binary_3d.py ${CMAKE_CURRENT_BINARY_DIR}/output_vtk_test_3d
    )
    set_tests_properties(s1_j2_vtk_binary_verify_python PROPERTIES DEPENDS s1_j2_vtk_binary_write_np8)

    add_executable(test_laplacian_mg_3d tests/test_laplacian_mg_3d.f90)
    target_compile_options(test_laplacian_mg_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_laplacian_mg_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s1_j34_laplacian_mg_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_laplacian_mg_3d>
        )
    endforeach()

    add_executable(test_navier_stokes_3d tests/test_navier_stokes_3d.f90)
    target_compile_options(test_navier_stokes_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_navier_stokes_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s1_j34_navier_stokes_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_navier_stokes_3d>
        )
    endforeach()

    add_executable(bench_j5_solvers_3d tests/bench_j5_solvers_3d.f90)
    target_compile_options(bench_j5_solvers_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(bench_j5_solvers_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    add_test(
        NAME s1_j5_solver_confrontation_quick_np8
        COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} 8 $<TARGET_FILE:bench_j5_solvers_3d> --quick
    )

    add_executable(test_vof_plic_3d tests/test_vof_plic_3d.f90)
    target_compile_options(test_vof_plic_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_vof_plic_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s2_j12_vof_plic_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_vof_plic_3d>
        )
    endforeach()

    add_executable(test_markers_cvi_3d tests/test_markers_cvi_3d.f90)
    target_compile_options(test_markers_cvi_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_markers_cvi_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s2_j34_markers_cvi_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_markers_cvi_3d>
        )
    endforeach()

    add_executable(test_scalar_vsm_3d tests/test_scalar_vsm_3d.f90)
    target_compile_options(test_scalar_vsm_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_scalar_vsm_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s3_j12_scalar_vsm_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_scalar_vsm_3d>
        )
    endforeach()

    add_executable(test_les_biofilm_3d tests/test_les_biofilm_3d.f90)
    target_compile_options(test_les_biofilm_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_les_biofilm_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s3_j34_les_biofilm_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_les_biofilm_3d>
        )
    endforeach()

    add_executable(test_elouafa_fc_bt_3d tests/test_elouafa_fc_bt_3d.f90)
    target_compile_options(test_elouafa_fc_bt_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_elouafa_fc_bt_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s3_elouafa_fc_bt_incomp_comp_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_elouafa_fc_bt_3d>
        )
    endforeach()

    add_executable(test_tensorial_aal_3d tests/test_tensorial_aal_3d.f90)
    target_compile_options(test_tensorial_aal_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_tensorial_aal_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s3_tensorial_aal_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_tensorial_aal_3d>
        )
    endforeach()

    add_executable(test_compressible_nasg_3d tests/test_compressible_nasg_3d.f90)
    target_compile_options(test_compressible_nasg_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_compressible_nasg_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s4_compressible_nasg_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP} $<TARGET_FILE:test_compressible_nasg_3d>
        )
    endforeach()

    add_executable(bench_s4_hpc_scaling_3d tests/bench_s4_hpc_scaling_3d.f90)
    target_compile_options(bench_s4_hpc_scaling_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(bench_s4_hpc_scaling_3d PRIVATE covof3d_core MPI::MPI_Fortran)

    add_executable(test_checkpoint_restart_3d tests/test_checkpoint_restart_3d.f90)
    target_compile_options(test_checkpoint_restart_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_checkpoint_restart_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    add_test(
        NAME s5_checkpoint_restart_write_np4
        COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} 4
                $<TARGET_FILE:test_checkpoint_restart_3d> --write
    )
    add_test(
        NAME s5_checkpoint_restart_verify_np8
        COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} 8
                $<TARGET_FILE:test_checkpoint_restart_3d> --verify
    )
    set_tests_properties(s5_checkpoint_restart_verify_np8 PROPERTIES DEPENDS s5_checkpoint_restart_write_np4)

    add_executable(test_v1_production_3d tests/test_v1_production_3d.f90)
    target_compile_options(test_v1_production_3d PRIVATE ${COVOF3D_FLAGS})
    target_link_libraries(test_v1_production_3d PRIVATE covof3d_core MPI::MPI_Fortran)
    foreach(NP 1 8)
        add_test(
            NAME s5_v1_production_3d_np${NP}
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${NP}
                    $<TARGET_FILE:test_v1_production_3d>
        )
    endforeach()
endif()
