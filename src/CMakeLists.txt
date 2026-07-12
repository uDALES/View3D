project(View3D_Exes)

cmake_minimum_required(VERSION 2.8)

if(MSVC)
  add_definitions( -D_CRT_SECURE_NO_DEPRECATE )
endif()

set(SRCS ctrans.c
         getdat.c
         heap.c
         misc.c
         polygn.c
         readvf.c
         savevf.c
         test3d.c
         v3main.c
         view3d.c
         viewobs.c
         viewpp.c
         viewunob.c
         tmpstore.c)
 
set(HDRS prtyp.h
         view3d.h
         tmpstore.h
         types.h)

add_executable(view3d ${HDRS} ${SRCS})

find_package(OpenMP)
if(OpenMP_C_FOUND)
    include(CheckCSourceCompiles)

    if(APPLE)
        find_path(VIEW3D_LIBOMP_INCLUDE_DIR omp.h
            HINTS
                "$ENV{HOMEBREW_PREFIX}/opt/libomp"
            PATHS
                /opt/homebrew/opt/libomp
                /usr/local/opt/libomp
            PATH_SUFFIXES include)
        find_library(VIEW3D_LIBOMP_LIBRARY
            NAMES omp libomp
            HINTS
                "$ENV{HOMEBREW_PREFIX}/opt/libomp"
            PATHS
                /opt/homebrew/opt/libomp
                /usr/local/opt/libomp
            PATH_SUFFIXES lib)

        if(VIEW3D_LIBOMP_INCLUDE_DIR AND NOT OpenMP_C_INCLUDE_DIRS)
            set(OpenMP_C_INCLUDE_DIRS ${VIEW3D_LIBOMP_INCLUDE_DIR})
        endif()
        if(VIEW3D_LIBOMP_LIBRARY AND NOT OpenMP_C_LIBRARIES)
            set(OpenMP_C_LIBRARIES ${VIEW3D_LIBOMP_LIBRARY})
        endif()
    endif()

    set(VIEW3D_SAVE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS}")
    set(VIEW3D_SAVE_REQUIRED_INCLUDES "${CMAKE_REQUIRED_INCLUDES}")
    set(VIEW3D_SAVE_REQUIRED_LIBRARIES "${CMAKE_REQUIRED_LIBRARIES}")

    set(CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_REQUIRED_INCLUDES ${OpenMP_C_INCLUDE_DIRS})
    set(CMAKE_REQUIRED_LIBRARIES ${OpenMP_C_LIBRARIES})
    check_c_source_compiles("
#include <omp.h>
int main(void)
{
  return omp_get_max_threads() > 0 ? 0 : 1;
}
" VIEW3D_OPENMP_C_WORKS)

    set(CMAKE_REQUIRED_FLAGS "${VIEW3D_SAVE_REQUIRED_FLAGS}")
    set(CMAKE_REQUIRED_INCLUDES ${VIEW3D_SAVE_REQUIRED_INCLUDES})
    set(CMAKE_REQUIRED_LIBRARIES ${VIEW3D_SAVE_REQUIRED_LIBRARIES})

    if(VIEW3D_OPENMP_C_WORKS)
        if(OpenMP_C_INCLUDE_DIRS)
            include_directories(${OpenMP_C_INCLUDE_DIRS})
        endif()
        set_target_properties(view3d PROPERTIES
            COMPILE_FLAGS "${OpenMP_C_FLAGS}")
        if(OpenMP_C_LIBRARIES)
            target_link_libraries(view3d ${OpenMP_C_LIBRARIES})
        else()
            target_link_libraries(view3d ${OpenMP_C_FLAGS})
        endif()
    else()
        message(WARNING
            "OpenMP_C was found, but View3D could not compile omp.h; "
            "building View3D without OpenMP")
    endif()
endif()

if(NOT MSVC)
    target_link_libraries(view3d m)
endif()
