add_executable(mahoqc-fcidump main.cpp)
target_link_libraries(mahoqc-fcidump PRIVATE mahoqc::io mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-fcidump)
