# Copies the fixture data directory SOURCE to DESTINATION (removed first) and
# changes one digit of an exponent of its data file, the first "3.375" of
# test-set.json becoming "3.376", without changing its provenance record. The
# test basis-data-records-modified-copy then runs tools/check-basis-data.py on
# the copy, which must fail with the SHA-256 message
# (docs/verification/basis.md, "Data files").
#
#   cmake -DSOURCE=<fixture directory> -DDESTINATION=<copy> -P make-modified-copy.cmake

if(NOT DEFINED SOURCE OR NOT DEFINED DESTINATION)
    message(FATAL_ERROR "make-modified-copy: SOURCE and DESTINATION are required")
endif()
file(REMOVE_RECURSE "${DESTINATION}")
file(COPY "${SOURCE}/" DESTINATION "${DESTINATION}")
file(READ "${DESTINATION}/test-set.json" text)
string(FIND "${text}" "\"3.375\"" position)
if(position EQUAL -1)
    message(FATAL_ERROR "make-modified-copy: the exponent 3.375 is not in the fixture")
endif()
string(SUBSTRING "${text}" 0 ${position} before)
math(EXPR after_start "${position} + 7")
string(SUBSTRING "${text}" ${after_start} -1 after)
file(WRITE "${DESTINATION}/test-set.json" "${before}\"3.376\"${after}")
