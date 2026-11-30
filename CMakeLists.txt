cmake_minimum_required (VERSION 3.16 FATAL_ERROR)

project ("gridLife")

set(CMAKE_EXPORT_COMPILE_COMMANDS true)

option(interactive_sim "Build with gui" OFF)
option(GRID_CHECK_CRASH "Make ADD_CHECK abort immediately when any check fires (debug builds)" OFF)
option(collect_stats "Collect simulation statistics (exposed through Block::stats)" OFF)

if (interactive_sim)
	set(SFML_VERSION "3.1.0")
	
	include(FetchContent)

	FetchContent_Declare(
    sfml
    GIT_REPOSITORY "https://github.com/SFML/SFML.git"
    GIT_TAG        "${SFML_VERSION}"
	)

	FetchContent_GetProperties(sfml)
	if(NOT sfml_POPULATED)
    FetchContent_MakeAvailable(sfml)
	endif()
endif()

if (interactive_sim)
	message("Building with gui!")
	add_compile_definitions(INTERACTIVE_SIM)
else()
	message("Building without gui!")
endif()

if (GRID_CHECK_CRASH)
	message("ADD_CHECKs crash immediately on failure!")
	add_compile_definitions(GRID_CHECK_CRASH)
endif()

if (collect_stats)
	message("Collecting statistics!")
	add_compile_definitions(COLLECT_STATS)
endif()

set(CMAKE_CXX_FLAGS "-march=native -mtune=native -fno-omit-frame-pointer")
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O3 -g -DNDEBUG")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)

set (OSBitness 32)
if (CMAKE_SIZEOF_VOID_P EQUAL 8)
  set (OSBitness 64)
endif()
set (FullOutputDir "${CMAKE_SOURCE_DIR}/out/${CMAKE_SYSTEM_NAME}${OSBitness}/${CMAKE_BUILD_TYPE}")
set (CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${FullOutputDir}/static libs")
set (CMAKE_LIBRARY_OUTPUT_DIRECTORY "${FullOutputDir}")
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY "${FullOutputDir}")

# Include sub-projects.
add_subdirectory("gridLife")

unset(interactive_sim CACHE)
unset(GRID_CHECK_CRASH CACHE)
unset(collect_stats CACHE)
