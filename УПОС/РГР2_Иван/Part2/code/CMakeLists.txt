cmake_minimum_required(VERSION 3.16)
project(am_demod LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(Eigen3 REQUIRED NO_MODULE)

add_executable(main main.cpp)
target_link_libraries(main PRIVATE Eigen3::Eigen)

add_custom_target(run
    COMMAND $<TARGET_FILE:main>
    DEPENDS main
    WORKING_DIRECTORY ${CMAKE_PROJECT_DIR}
    USES_TERMINAL
    COMMENT "Запуск программы..."
)
