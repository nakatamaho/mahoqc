#pragma once
#include "mahoqc/core/index.hpp"

#include <optional>

// Calls of operator new so far, or nothing if they are not counted.
std::optional<mahoqc::Index> allocations();
