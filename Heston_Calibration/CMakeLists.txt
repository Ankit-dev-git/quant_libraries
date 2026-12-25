add_library(heston_calibration
    heston_calibration.cpp
    market_quotes.cpp
)

target_include_directories(heston_calibration PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(heston_calibration PRIVATE project_warnings Eigen3::Eigen recover_density PUBLIC core)

add_executable(run_market_calibration run_market_calibration.cpp)
target_link_libraries(run_market_calibration PRIVATE heston_calibration project_warnings)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()