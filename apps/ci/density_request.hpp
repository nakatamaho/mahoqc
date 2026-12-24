// Included in the application namespace.
#pragma once

// The object `ci.density`.
struct DensityRequest {
    Index max_order{};
    std::vector<Index> write; // increasing
    bool three_index{}, transitions{};
    bool writes(Index order) const {
        return std::find(write.begin(), write.end(), order) != write.end();
    }
};
