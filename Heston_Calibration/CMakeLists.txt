add_library(heston_calibration
    heston_calibration.cpp
)

target_include_directories(heston_calibration PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(heston_calibration PRIVATE project_warnings Eigen3::Eigen recover_density core)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()