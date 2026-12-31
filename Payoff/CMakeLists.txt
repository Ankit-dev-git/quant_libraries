add_library(payoff
    payoff.cpp
    barrier_payoff.cpp
    asian_payoff.cpp
    payoff_factory.cpp
)

target_include_directories(payoff PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(payoff PRIVATE project_warnings PUBLIC core)

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()