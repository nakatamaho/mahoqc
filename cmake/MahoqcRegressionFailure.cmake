# Script mode only: cmake -DMESSAGE_FILE=<file> -P MahoqcRegressionFailure.cmake
#
# The command of the placeholder test regression:configuration-error
# (cmake/MahoqcRegression.cmake). It prints the message written at configure
# time and always fails.

if(NOT DEFINED MESSAGE_FILE OR NOT EXISTS "${MESSAGE_FILE}")
    message(FATAL_ERROR "The regression files could not be listed when this build was configured.")
endif()
file(READ "${MESSAGE_FILE}" text)
message(FATAL_ERROR "${text}")
