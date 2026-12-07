find_package(Threads REQUIRED)

foreach(test_name IN ITEMS constants decimal error math numerical_context scalar_traits)
    add_executable(core_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(core_test_${test_name} PRIVATE mahoqc::core mahoqc_warnings Threads::Threads)
    add_test(NAME core-${test_name} COMMAND core_test_${test_name})
    set_tests_properties(core-${test_name} PROPERTIES LABELS "M0;core")
endforeach()
