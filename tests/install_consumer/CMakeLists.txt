# A project that uses an installed cellAdmix core the way another tool would:
# find_package(celladmix CONFIG), link celladmix::core, include the declared
# interface. Configure it with the install prefix on CMAKE_PREFIX_PATH:
#
#   cmake -S tests/install_consumer -B <build> -DCMAKE_PREFIX_PATH=<prefix>
#   cmake --build <build> && <build>/celladmix_install_consumer

cmake_minimum_required(VERSION 3.16)
project(celladmix_install_consumer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(celladmix 0.1 CONFIG REQUIRED)

add_executable(celladmix_install_consumer main.cpp)
target_link_libraries(celladmix_install_consumer PRIVATE celladmix::core)
