cmake_minimum_required(VERSION 3.10)
project(gauss_method CXX)

set(CMAKE_CXX_STANDARD 17)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(gauss_method
    Gauss_method/main.cpp
    Gauss_method/fill_matrix.cpp
    Gauss_method/gauss.cpp
    Gauss_method/metricans.cpp
    Gauss_method/optimal_param.cpp
)

if(MINGW)
    target_link_options(gauss_method PRIVATE -static)
endif()
