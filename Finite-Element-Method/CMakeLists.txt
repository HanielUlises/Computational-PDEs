cmake_minimum_required(VERSION 3.22)
project(FiniteElementMethod CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
	set(CMAKE_BUILD_TYPE Release)
endif()

file(GLOB EXECUTABLE_SOURCES "src/main/*.cc")

set(FEM_EXECUTABLES "")
foreach(exe_src IN LISTS EXECUTABLE_SOURCES)
	get_filename_component(exe_name ${exe_src} NAME_WE)
	add_executable(${exe_name} ${exe_src})
	target_include_directories(${exe_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
	target_compile_options(${exe_name} PRIVATE -Wall -Wextra -Wpedantic)
	list(APPEND FEM_EXECUTABLES ${exe_name})
endforeach()

# `cmake --build build --target plots` runs every solver and renders the figures
# into build/results/. Each entry pairs an executable with its gnuplot script.
set(FEM_PROBLEMS
	fem_basics:basics
	fem_1d_poisson:poisson_1d
	fem_2d_poisson:poisson_2d
	fem_2d_heat:heat_2d
	fem_adaptive:adaptive
	fem_eigenmodes:eigenmodes
	fem_wave:wave
	fem_elasticity:elasticity
	fem_supg:supg
	fem_topopt:topopt)
find_program(GNUPLOT_EXECUTABLE gnuplot)
if(GNUPLOT_EXECUTABLE)
	set(PLOT_COMMANDS "")
	foreach(entry IN LISTS FEM_PROBLEMS)
		string(REPLACE ":" ";" pair ${entry})
		list(GET pair 0 exe)
		list(GET pair 1 script)
		list(APPEND PLOT_COMMANDS
			COMMAND ${exe}
			COMMAND ${GNUPLOT_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/plots/${script}.gp)
	endforeach()
	add_custom_target(plots
		${PLOT_COMMANDS}
		WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
		DEPENDS ${FEM_EXECUTABLES}
		COMMENT "Running FEM solvers and rendering figures with gnuplot"
		VERBATIM)
endif()
