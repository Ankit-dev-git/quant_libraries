add_executable(payoff_tests test_payoff.cpp)
target_link_libraries(payoff_tests PRIVATE payoff GTest::gtest_main project_warnings core) 

include(GoogleTest)
gtest_discover_tests(payoff_tests)