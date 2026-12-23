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
# into build/results/.
find_program(GNUPLOT_EXECUTABLE gnuplot)
if(GNUPLOT_EXECUTABLE)
	add_custom_target(plots
		COMMAND fem_1d_poisson
		COMMAND fem_2d_poisson
		COMMAND fem_2d_heat
		COMMAND ${GNUPLOT_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/plots/poisson_1d.gp
		COMMAND ${GNUPLOT_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/plots/poisson_2d.gp
		COMMAND ${GNUPLOT_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/plots/heat_2d.gp
		WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
		DEPENDS ${FEM_EXECUTABLES}
		COMMENT "Running FEM solvers and rendering figures with gnuplot"
		VERBATIM)
endif()
