// Included in the application namespace. The memory of a run with `ci.density`:
// docs/design/rdm.md, "Memory". A charge is the payload of the arrays, not a bound
// of the heap.
#pragma once

struct PlannedLabel {
    const ci::CiSpace* space;
    Index roots, states; // returned, and of the requested spin
};

struct DensityPlan {
    std::vector<Index> retained;  // H_l for each label, then H_end
    std::vector<Index> solve;     // peak while label l is solved
    std::vector<Index> densities; // peak while the matrices of label l are built
    Index pairs = 0;              // peak of the transitions, zero without pairs
    Index state = 0, pair = 0;    // the state and the pair peak on their own
};

// The largest writer buffer for the files of one root, or of one pair.
template <mahoqc::RealScalar R>
Index root_writer_bytes(const std::vector<Index>& orders, Index orbitals) {
    Index bytes = 0;
    for (const Index order : orders) {
        bytes = std::max(
            bytes, io::side_car_buffer_bytes<R>(mahoqc::rdm::density_length(orbitals, order)));
        if (order <= 2)
            bytes = std::max(
                bytes, io::side_car_buffer_bytes<R>(mahoqc::rdm::spin_sum_length(orbitals, order)));
    }
    return bytes;
}

// The labels of the tuples of the largest spin block.
Index tuple_label_bytes(Index orbitals, Index max_order) {
    Index tuples = 0;
    for (Index order = 1; order <= max_order; ++order)
        for (Index k = 0; k <= order; ++k)
            tuples = std::max(tuples, mahoqc::rdm::block_dimension(orbitals, order, k));
    return product(tuples, sizeof(ci::LabelCode));
}

template <mahoqc::RealScalar R>
Index state_peak(const DensityRequest& request, const ci::ActiveOrbitals& orbitals,
                 mahoqc::rdm::Electrons electrons) {
    const auto charge =
        ci::state_charge<R>(orbitals, electrons, request.max_order, request.three_index);
    const Index n = std::ssize(orbitals.labels);
    const Index held = sum(sum(charge.density.matrices, charge.density.spin_sums),
                           charge.eigenvalues.natural_orbitals);
    const Index further =
        std::max(root_writer_bytes<R>(request.write, n), tuple_label_bytes(n, request.max_order));
    return std::max(charge.peak, sum(held, further));
}

template <mahoqc::RealScalar R>
Index pair_peak(Index orbitals, mahoqc::rdm::Electrons electrons, Index labels) {
    const auto charge = ci::transition_charge<R>(orbitals, electrons, labels);
    return std::max(charge.peak,
                    sum(charge.matrices,
                        io::side_car_buffer_bytes<R>(mahoqc::rdm::transition_length(orbitals))));
}

// The index maps of a determinant space.
Index space_bytes(const ci::CiSpace& space) {
    const Index groups =
        product(std::ssize(space.alpha().groups()), std::ssize(space.beta().groups()));
    // The list of the blocks grows element by element.
    return sum(product(groups, sizeof(Index)),
               product(std::ssize(space.blocks()), 2 * sizeof(ci::Block)));
}

void require_phase(Index charge, Index limit, const std::string& phase) {
    if (charge > limit)
        throw_invalid_input("ci.memory_mib", "The payload of " + phase + " is " +
                                                 std::to_string(charge) + " bytes; the limit is " +
                                                 std::to_string(limit));
}

// Before the SCF, from counts that are known then: `orbitals` is a lower bound of
// the active orbitals, `pairs` says that the run has more than one root for certain.
template <mahoqc::RealScalar R>
void require_density_bound(const DensityRequest& request, Index orbitals,
                           mahoqc::rdm::Electrons electrons, bool pairs, Index limit) {
    const Index square = product(orbitals, orbitals);
    Index peak = ci::density_charge<R>(orbitals, electrons, 1, request.max_order).peak;
    if (request.transitions && pairs)
        peak = std::max(peak, pair_peak<R>(orbitals, electrons, 1));
    require_phase(sum(product(sum(product(square, square), square), slot_bytes<R>()), peak), limit,
                  "the density matrices of at least " + std::to_string(orbitals) +
                      " active orbitals");
}

// `live` are the integrals and strings that the run holds already. Every size is
// computed before the first one is compared with the limit.
template <mahoqc::RealScalar R>
DensityPlan
plan_densities(const DensityRequest& request, const ci::ActiveOrbitals& orbitals,
               mahoqc::rdm::Electrons electrons, const std::vector<PlannedLabel>& labels,
               const ci::SolverOptions<R>& solver, const std::optional<ci::AngularRoute<R>>& route,
               Index live, Index limit) {
    DensityPlan plan;
    std::vector<ci::LabelColumns> columns;
    Index roots = 0, maps = 0;
    for (const auto& label : labels) {
        columns.push_back({label.space->dimension(), request.transitions ? label.roots : 0});
        roots = sum(roots, label.roots);
        maps = sum(maps, space_bytes(*label.space));
    }
    const Index base = sum(live, maps);
    plan.retained = ci::retained_columns<R>(columns);
    plan.state = state_peak<R>(request, orbitals, electrons);
    for (std::size_t l = 0; l < labels.size(); ++l) {
        const auto& [space, returned, states] = labels[l];
        const Index before = sum(base, plan.retained[l]);
        Index solving = 0, held = 0;
        if (returned > 0) {
            auto options = solver;
            options.roots = returned;
            precharge(*space, options, states, route, Budget{0, &solving});
            // The columns with their energies, residuals and spins.
            held = product(product(sum(space->dimension(), 3), returned), slot_bytes<R>());
            held = sum(held, plan.state);
        }
        plan.solve.push_back(sum(before, solving));
        plan.densities.push_back(sum(before, held));
    }
    if (request.transitions && roots > 1) {
        plan.pair =
            pair_peak<R>(std::ssize(orbitals.labels), electrons, std::ssize(orbitals.label_order));
        plan.pairs = sum(sum(base, plan.retained.back()), plan.pair);
    }
    for (std::size_t l = 0; l < labels.size(); ++l) {
        const std::string label = " of label " + std::to_string(labels[l].space->target());
        require_phase(plan.solve[l], limit, "the solution" + label);
        require_phase(plan.densities[l], limit, "the density matrices" + label);
    }
    require_phase(plan.pairs, limit, "the transition matrices");
    return plan;
}
