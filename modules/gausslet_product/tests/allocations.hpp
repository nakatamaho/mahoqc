#pragma once
#include "mahoqc/core/index.hpp"

#include <optional>

// Calls of operator new so far, or nothing if they are not counted.
std::optional<mahoqc::Index> allocations();

// Bytes of the largest one since the begin.
void begin_largest_allocation();
std::optional<mahoqc::Index> largest_allocation();
