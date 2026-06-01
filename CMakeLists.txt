cmake_minimum_required(VERSION 3.10)
project(ddg_phase_field_backend)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_compile_options(-fopenmp)

set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "-Ofast")

find_package(Eigen3 REQUIRED)
set(MKLROOT /opt/intel/oneapi/mkl/latest)

link_directories(
    ${MKLROOT}/lib/intel64
)

add_executable(simDER
    src/app/main.cpp
    src/control/SimulationController.cpp
    src/io/SimulationInput.cpp
    src/io/SimulationOutput.cpp
    src/io/SimulationStateJson.cpp
    src/solver/GeometryUtils.cpp
    src/solver/HalfedgeMesh.cpp
    src/solver/dampingForce.cpp
    src/solver/elasticForce.cpp
    src/solver/elasticPlate.cpp
    src/solver/externalGravityForce.cpp
    src/solver/inertialForce.cpp
    src/solver/timeStepper.cpp
    src/solver/world.cpp
)

target_include_directories(simDER PRIVATE
    ${EIGEN3_INCLUDE_DIR}
    ${MKLROOT}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/src/control
    ${CMAKE_CURRENT_SOURCE_DIR}/src/io
    ${CMAKE_CURRENT_SOURCE_DIR}/src/model
    ${CMAKE_CURRENT_SOURCE_DIR}/src/solver
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party
)

target_link_libraries(simDER
    -Wl,--start-group
    mkl_intel_lp64
    mkl_intel_thread
    mkl_core
    -Wl,--end-group
    iomp5
    pthread
    m
    dl   # 很多时候漏掉 dl 库会导致 MKL 加载失败
)
