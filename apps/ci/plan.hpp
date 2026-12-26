// Included in the application namespace. Checked payload accounting, not an RSS limit.
#pragma once

Index product(Index a, Index b) {
    Index result;
    if (__builtin_mul_overflow(a, b, &result))
        throw Error(ErrorKind::unsupported, "CI storage extent overflow");
    return result;
}
Index sum(Index a, Index b) {
    Index result;
    if (__builtin_add_overflow(a, b, &result))
        throw Error(ErrorKind::unsupported, "CI storage sum overflow");
    return result;
}

// One definition of the size of a scalar for the solver and the densities.
template <mahoqc::RealScalar R> Index slot_bytes() { return mahoqc::rdm::scalar_bytes<R>(); }

// Copy the remaining allowance at phase boundaries so that buffers which
// have gone out of scope are not charged again in a later phase or label.
struct Budget {
    Index remaining;
    // With a peak nothing is refused but a size beyond Index: the copies raise the
    // peak together, each counting from its own `used`.
    Index* peak = nullptr;
    Index used = 0;
    void charge(Index count, Index bytes) {
        const Index cost = product(count, bytes);
        if (peak) {
            used = sum(used, cost);
            *peak = std::max(*peak, used);
            return;
        }
        if (cost > remaining)
            throw_invalid_input("ci.memory_mib", "CI payload needs " + std::to_string(cost) +
                                                     " bytes with " + std::to_string(remaining) +
                                                     " remaining");
        remaining -= cost;
    }
    void strings(Index n, Index e, Index labels) {
        const Index count = ci::binomial(n, e);
        charge(n, sizeof(ci::OrbitalClass) + sizeof(ci::LabelCode));
        charge(labels, sizeof(Index) + sizeof(ci::LabelCode));
        charge(count, product(e + 2, sizeof(Index))); // occupations, ranks, groups
        // Enumeration: second list, combination, keys, label positions,
        // order and stable sort scratch. At most one group per string.
        Budget building = *this;
        building.charge(e, sizeof(Index));
        building.charge(count, sum(product(e + 3, sizeof(Index)),
                                   sizeof(ci::ClassKey) + sizeof(ci::StringGroup)));
    }
    void table(const ci::StringSpace& strings, const std::vector<Index>& groups) {
        Index covered = 0;
        for (Index g : groups)
            covered += strings.groups()[static_cast<std::size_t>(g)].size;
        const auto counts = ci::replacement_counts(strings, covered);
        charge(std::ssize(strings.groups()), sizeof(char));
        charge(sum(strings.size(), 1), 2 * sizeof(Index));
        charge(counts.singles, sizeof(ci::SingleReplacement));
        charge(counts.pairs, sizeof(ci::PairReplacement));
        Budget building = *this;
        building.charge(strings.orbital_count(), sizeof(char));
        building.charge(strings.electrons(), sizeof(Index));
    }
};

struct Groups {
    std::vector<Index> alpha, beta;
    static void merge(std::vector<Index>& a, const std::vector<Index>& b) {
        a.insert(a.end(), b.begin(), b.end());
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }
    void include(const ci::CiSpace& space) {
        merge(alpha, space.alpha_groups());
        merge(beta, space.beta_groups());
    }
};

template <mahoqc::RealScalar R>
Groups precharge(const ci::CiSpace& space, const ci::SolverOptions<R>& options, Index states,
                 const std::optional<ci::AngularRoute<R>>& route, Budget budget) {
    const auto& a = space.alpha();
    const auto& b = space.beta();
    Groups groups;
    groups.include(space);
    Index image = 0;
    if (route) {
        for (const auto& axis : route->generators) {
            ci::CiSpace to(a, b, space.model(), space.twice_spin(), space.target() ^ axis.code);
            groups.include(to);
            image = std::max(image, to.dimension());
        }
    }
    if (&a == &b)
        Groups::merge(groups.alpha, groups.beta);
    budget.table(a, groups.alpha);
    if (&a != &b)
        budget.table(b, groups.beta);
    const Index n = space.dimension(), roots = options.roots, slot = slot_bytes<R>();
    budget.charge(product(n, roots), slot); // returned columns
    budget.charge(product(2, roots), slot); // returned values and residuals
    // Part E reuses a single image and two source work vectors after the solve.
    if (route) {
        auto angular = budget;
        angular.charge(sum(image, product(2, n)), slot);
    }
    if (ci::selected_solver<R>(options.solver, n) == ci::Solver::dense) {
        budget.charge(product(n, n), slot);
        // Energies, work and spin image coexist with the ranking indices.
        budget.charge(n, sum(product(3, slot), sizeof(Index)));
    } else {
        const Index m = std::min(states, std::max<Index>(24, product(8, roots)));
        budget.charge(product(n, sum(product(2, m), 4)), slot);
        budget.charge(n, sizeof(Index));    // ranked candidates
        budget.charge(product(m, m), slot); // projected Hamiltonian
    }
    return groups;
}

template <mahoqc::RealScalar R>
ci::BlockResult<R> solve(const ci::CiSpace& space, const ci::ActiveHamiltonian<R>& ham,
                         const ci::SolverOptions<R>& options, Index states,
                         const std::optional<ci::AngularRoute<R>>& route, Budget budget) {
    // No table is constructed until both spins and solver storage fit.
    const auto groups = precharge(space, options, states, route, budget);
    const auto& a = space.alpha();
    const auto& b = space.beta();
    const ci::ReplacementTable alpha(a, groups.alpha);
    std::optional<ci::ReplacementTable> beta;
    if (&a != &b)
        beta.emplace(b, groups.beta);
    return ci::solve_block<R>(space, {alpha, beta ? *beta : alpha}, ham, options,
                              route ? &*route : nullptr);
}
