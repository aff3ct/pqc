cmake_minimum_required(VERSION 3.22.1)

project (pqc LANGUAGES CXX)

include(CTest)

# set CMAKE_INSTALL_BINDIR, CMAKE_INSTALL_LIBDIR, CMAKE_INSTALL_INCLUDEDIR and CMAKE_INSTALL_DATAROOTDIR variables
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

## StreamPU runtime system

### Link with the "Threads library (required to link with StreamPU after)
set(CMAKE_THREAD_PREFER_PTHREAD ON)
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/streampu/include/streampu.hpp")
    message(STATUS "Using sub-project StreamPU in ${CMAKE_CURRENT_SOURCE_DIR}/streampu/")
    option(SPU_COMPILE_STATIC_LIB "" ON)
    option(SPU_COMPILE_SHARED_LIB "" OFF)
    option(SPU_TESTS "" OFF)
    add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/streampu/)
    set(PQC_SPU_LIB spu-static-lib)
else()
    message(STATUS "Looking for pre-installed StreamPU")
    find_package(cpptrace REQUIRED)
    find_package(StreamPU REQUIRED)
    set(PQC_SPU_LIB spu::spu-static-lib)
endif()

# Flint lib
find_package(PkgConfig REQUIRED)
pkg_check_modules(FLINT REQUIRED flint)
pkg_check_modules(GF2X REQUIRED gf2x)

# ##########
message(STATUS "FLINT libraries: ${FLINT_LIBRARIES}; dirs: ${FLINT_LIBRARY_DIRS}; ldflags: ${FLINT_LDFLAGS}")
message(STATUS "GF2X libraries: ${GF2X_LIBRARIES}; dirs: ${GF2X_LIBRARY_DIRS}; ldflags: ${GF2X_LDFLAGS}")

# NTL
find_library(NTL_STATIC_LIBRARY ntl PATHS "$ENV{NTL_DIR}/lib")

## Check
if (NOT NTL_STATIC_LIBRARY)
    message(FATAL_ERROR "NTL library not found in $ENV{NTL_DIR}/lib")
endif()

# pqc lib
file(GLOB_RECURSE COMMON_SRC ${CMAKE_CURRENT_SOURCE_DIR}/src/*)
add_library(pqc-static-lib STATIC ${COMMON_SRC})

target_include_directories(pqc-static-lib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/pqc>)
target_link_libraries(pqc-static-lib PUBLIC ${PQC_SPU_LIB})
target_include_directories(pqc-static-lib PUBLIC ${FLINT_INCLUDE_DIRS} ${GF2X_INCLUDE_DIRS})
target_link_directories(pqc-static-lib PUBLIC ${FLINT_LIBRARY_DIRS} ${GF2X_LIBRARY_DIRS})
target_link_libraries(pqc-static-lib PUBLIC flint ${FLINT_LIBRARIES} ${GF2X_LIBRARIES})
target_link_options(pqc-static-lib PUBLIC ${FLINT_LDFLAGS_OTHER} ${GF2X_LDFLAGS_OTHER})
target_include_directories(pqc-static-lib PUBLIC "$ENV{NTL_DIR}/include")
target_link_libraries(pqc-static-lib PUBLIC ${NTL_STATIC_LIBRARY})


if(WIN32)
    target_link_libraries(pqc-static-lib PUBLIC bcrypt)
endif()

set_target_properties(pqc-static-lib PROPERTIES OUTPUT_NAME "pqc")

install(TARGETS pqc-static-lib
        EXPORT pqc-config
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}/
        COMPONENT library)

install(EXPORT
        pqc-config
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/pqc"
        NAMESPACE pqc::
        COMPONENT library)

install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/pqc
        COMPONENT headers
        FILES_MATCHING PATTERN "*.hpp")

# Examples
add_executable(pqc-bike ${CMAKE_CURRENT_SOURCE_DIR}/examples/main_bike.cpp)
target_link_libraries(pqc-bike PRIVATE pqc-static-lib)

add_executable(pqc-cm ${CMAKE_CURRENT_SOURCE_DIR}/examples/main_cm.cpp)
target_link_libraries(pqc-cm PRIVATE pqc-static-lib)

add_executable(pqc-hqc ${CMAKE_CURRENT_SOURCE_DIR}/examples/main_hqc.cpp)
target_link_libraries(pqc-hqc PRIVATE pqc-static-lib)

add_executable(pqc-mlkem ${CMAKE_CURRENT_SOURCE_DIR}/examples/main_mlkem.cpp)
target_link_libraries(pqc-mlkem PRIVATE pqc-static-lib)

install(TARGETS pqc-bike pqc-cm pqc-hqc pqc-mlkem
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/pqc/examples"
    COMPONENT examples)

if(BUILD_TESTING)
    add_executable(pqc-mlkem-tests ${CMAKE_CURRENT_SOURCE_DIR}/tests/mlkem/test_ml_kem.cpp)
    target_include_directories(pqc-mlkem-tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests/vectors)
    target_compile_features(pqc-mlkem-tests PRIVATE cxx_std_17)
    target_link_libraries(pqc-mlkem-tests PRIVATE pqc-static-lib)
    add_test(NAME bike-level1-roundtrip COMMAND pqc-bike --level 1)
    add_test(NAME classic-mceliece-level1-roundtrip COMMAND pqc-cm --level 1)
    add_test(NAME hqc-level1-roundtrip COMMAND pqc-hqc --level 1)
    add_test(NAME mlkem-fips203-kats COMMAND pqc-mlkem-tests)
    add_test(NAME mlkem-streampu-roundtrip COMMAND pqc-mlkem)
    set_tests_properties(
        bike-level1-roundtrip
        classic-mceliece-level1-roundtrip
        hqc-level1-roundtrip
        mlkem-fips203-kats
        mlkem-streampu-roundtrip
        PROPERTIES TIMEOUT 180)
endif()

