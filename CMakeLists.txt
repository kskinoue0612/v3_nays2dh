cmake_minimum_required(VERSION 3.16)
project(nays2dh
    VERSION 1.5.300
    LANGUAGES Fortran
)

if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(OpenMP REQUIRED COMPONENTS Fortran)
find_package(iricmilib REQUIRED)

add_executable(Nays2DH src/Nays2DH.f90)

target_link_libraries(Nays2DH
    PRIVATE
        iricmi::iricmi
        OpenMP::OpenMP_Fortran
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" OR
    CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
    if (MSVC)
        target_compile_options(Nays2DH PRIVATE $<$<CONFIG:Release>:/O3>)
    else()
        target_compile_options(Nays2DH PRIVATE $<$<CONFIG:Release>:-O3>)
    endif()
elseif (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(Nays2DH PRIVATE $<$<CONFIG:Release>:-O3>)
endif()

include(GNUInstallDirs)
install(TARGETS Nays2DH RUNTIME DESTINATION .)
install(FILES
        solver/definition.xml
        solver/translation_ja_JP.ts
    DESTINATION .
)
