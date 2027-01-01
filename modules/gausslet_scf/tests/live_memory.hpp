#pragma once
#include "allocations.hpp"

// Bytes in use now, from which the largest use is counted, and that use above them. Nothing if
// they are not counted.
mahoqc::Index begin_peak();
std::optional<mahoqc::Index> peak_since(mahoqc::Index begin);
