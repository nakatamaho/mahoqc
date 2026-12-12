#include "competition.hpp"
#include "embedding.hpp"
#include "fit.hpp"
#include "orientation.hpp"
#include <charconv>

namespace mahoqc::symmetry::detail {
[[noreturn]] inline void invalid_group(const std::string& reason) {
    throw Error(ErrorKind::invalid_input, reason, "symmetry.point_group");
}

// Build an abstract action in a reference frame. The coordinates of the
// input sites play no part in generating these matrices or their cosets.
template <RealScalar Real> struct Model {
    using Q = Frame<Real>;
    const Q id = identity<Real>();
    const Real a = gate<Real>(3);
    std::vector<Q> matrices{id};
    std::vector<Indices> table;
    std::vector<Set> stabilizers;
    bool axial = false;
    Q turn(const Site<Real>& z, Index n) const {
        const Real angle = Real(2) * math::pi<Real>() / from_integer<Real>(n);
        const Real c = math::cos(angle), s = math::sin(angle);
        Q q;
        for (Index i = 0; i < 3; ++i)
            q[slot(i)] = add(add(scale(id[slot(i)], c), scale(z, z[slot(i)] * (Real(1) - c))),
                             scale(cross(z, id[slot(i)]), s));
        return q;
    }
    Index find(const Q& q) const {
        for (Index i = 0; i < std::ssize(matrices); ++i)
            if (defect(q, matrices[slot(i)]) <= a)
                return i;
        return std::ssize(matrices);
    }
    Model(std::string name, Index count) {
        Q h = id, v = id, inv = id;
        h[2][2] = -1;
        v[1][1] = -1;
        for (Index i = 0; i < 3; ++i)
            inv[slot(i)][slot(i)] = -1;
        const Q two = product(v, h);
        std::vector<Q> generators;
        Index order = 1;
        if (name == "S2")
            name = "Ci";
        if (name == "C1") {
        } else if (name == "Cs" || name == "Ci") {
            generators.push_back(name == "Cs" ? h : inv);
            order = 2;
        } else if (name == "T" || name == "Th" || name == "Td" || name == "O" || name == "Oh" ||
                   name == "I" || name == "Ih") {
            generators = {two, Q{id[1], id[2], id[0]}};
            order = 12;
            if (name[0] == 'O') {
                generators.push_back(turn(id[2], 4));
                order = 24;
            }
            if (name[0] == 'I') {
                const Real phi = (Real(1) + math::sqrt(Real(5))) / Real(2);
                generators.push_back(turn(unit(Site<Real>{Real(0), Real(1), phi}), 5));
                order = 60;
            }
            if (name.size() == 2) {
                generators.push_back(name == "Td" ? Q{id[1], id[0], id[2]} : inv);
                order *= 2;
            }
        } else {
            if (name == "O(3)") {
                if (count > 1)
                    invalid_group("O(3) would coincide atoms 0 and 1");
            } else if (name == "Cinfv" || name == "Dinfh") {
                axial = true;
                if (name == "Dinfh") {
                    generators = {inv};
                    order = 2;
                }
            } else {
                if (name.size() < 2)
                    invalid_group("Unknown point group");
                Index k = 0;
                const char* end = name.data() + name.size();
                const std::from_chars_result parsed = std::from_chars(name.data() + 1, end, k);
                const std::string suffix(parsed.ptr, end);
                const bool cyclic = name[0] == 'C', dihedral = name[0] == 'D',
                           improper = name[0] == 'S';
                if (parsed.ec != std::errc{} || k < 2 || name[1] == '0' ||
                    !((cyclic && (suffix.empty() || suffix == "v" || suffix == "h")) ||
                      (dihedral && (suffix.empty() || suffix == "d" || suffix == "h")) ||
                      (improper && k % 2 == 0 && suffix.empty())))
                    invalid_group("Unknown point group");
                const Index n = improper ? k / 2 : k;
                if (n > count) {
                    axial = true;
                    if (!cyclic || suffix == "h") {
                        generators = {inv};
                        order = 2;
                    }
                } else {
                    order = n;
                    if (improper || suffix == "d") {
                        generators.push_back(product(h, turn(id[2], 2 * n)));
                        order *= 2;
                    } else
                        generators.push_back(turn(id[2], n));
                    if (dihedral) {
                        generators.push_back(two);
                        order *= 2;
                    }
                    if (suffix == "h" || suffix == "v") {
                        generators.push_back(suffix == "h" ? h : v);
                        order *= 2;
                    }
                }
            }
        }
        for (Index i = 0; i < std::ssize(matrices); ++i)
            for (const auto& g : generators) {
                const auto q = product(g, matrices[slot(i)]);
                if (find(q) == std::ssize(matrices))
                    matrices.push_back(q);
                require(std::ssize(matrices) <= order, "Requested generators failed to close");
            }
        require(std::ssize(matrices) == order, "Incorrect requested group order");
        table.assign(slot(order), Indices(slot(order)));
        for (Index i = 0; i < order; ++i)
            for (Index j = 0; j < order; ++j) {
                table[slot(i)][slot(j)] = find(product(matrices[slot(i)], matrices[slot(j)]));
                if (table[slot(i)][slot(j)] == order) {
                    const auto expected = product(matrices[slot(i)], matrices[slot(j)]);
                    Real closest = defect(expected, id);
                    for (const auto& q : matrices)
                        closest = math::min(closest, defect(expected, q));
                    require(false, "Requested product unresolved: model map " + std::to_string(i) +
                                       " * " + std::to_string(j) + " defect=" +
                                       format_decimal(closest) + " gate=" + format_decimal(a));
                }
            }
        // In three dimensions the only nonzero special positions are on
        // mirror planes or proper rotation axes. Include the origin too.
        std::set<Set> choices{{0}};
        Set all;
        const std::vector<Site<Real>> empty;
        for (Index i = 0; i < order; ++i) {
            all.insert(i);
            if (!i || axial)
                continue;
            const auto& q = matrices[slot(i)];
            if (dot(q[0], cross(q[1], q[2])) < 0) {
                if (table[slot(i)][slot(i)] == 0 && defect(q, inv) > a)
                    choices.insert({0, i});
            } else {
                const auto axis = Axes<Real>{empty}.axis(q, false);
                Set fixed;
                for (Index j = 0; j < order; ++j)
                    if (norm(sub(transform(matrices[slot(j)], axis), axis)) <= a)
                        fixed.insert(j);
                choices.insert(fixed);
            }
        }
        choices.insert(all);
        // Conjugate stabilizers give different assignments at the first
        // atom, so retain all of them.
        for (const auto& s : choices)
            if (order / std::ssize(s) <= count)
                stabilizers.push_back(s);
    }
};

template <RealScalar Real> struct RequestedFit {
    using Q = Frame<Real>;
    using Sites = std::vector<Site<Real>>;
    const system::Molecule<Real>& mol;
    const Index n;
    Model<Real> model;
    std::string request;
    Q winner = identity<Real>();
    std::vector<Indices> winning_maps;
    std::optional<Real> unresolved;
    std::string reason;
    std::vector<Candidate<Real>> candidates;
    const Site<Real> center;
    Real radius = 0, guard = 0;
    Sites y;
    std::vector<Indices> maps;
    std::optional<Projection<Real>> best;
    Real cost = 0, search_distance = 0;
    std::string collision;
    std::vector<Q> starts;
    using Key = typename Candidate<Real>::Key;
    const Real a = gate<Real>(3);
    RequestedFit(const system::Molecule<Real>& m, const std::string& name)
        : mol(m), n(std::ssize(m.nuclei())), model(name, n), request(name), center(centroid(m)),
          y(slot(n)), maps(model.matrices.size(), Indices(slot(n), -1)) {
        for (Index i = 0; i < n; ++i) {
            y[slot(i)] = sub(m.nuclei()[slot(i)].position, center);
            radius = math::max(radius, norm(y[slot(i)]));
        }
    }
    void prepare() {
        guard = Real(8) *
                from_integer<Real>(1 + std::bit_width(static_cast<std::uint64_t>(n - 1))) *
                scalar_traits<Real>::epsilon();
        Matrix<Real> data(3, n);
        for (Index i = 0; i < n; ++i) {
            y[slot(i)] = scale(y[slot(i)], Real(1) / radius);
            for (Index j = 0; j < 3; ++j)
                data(j, i) = y[slot(i)][slot(j)];
        }
        if (request == "Ci" || request == "S2" || request == "C1")
            return;
        auto d = svd(data);
        const auto x = column(d.left, 0), v = column(d.left, 1);
        for (auto f : {identity<Real>(), Q{x, v, unit(cross(x, v))}})
            for (Index j = 0; j < 3; ++j) {
                starts.push_back(f);
                std::rotate(f.begin(), f.begin() + 1, f.end());
            }
    }
    // SYM-EQ-002 in canonical coordinates. For a continuous line the
    // transverse average vanishes before the possible inversion average.
    Sites project(const Q& frame) const {
        Sites z(slot(n));
        const auto back = transpose(frame);
        const Index size = std::ssize(maps);
        for (Index i = 0; i < n; ++i) {
            z[slot(i)] = scale(sum<Real>(0, size,
                                         [&](Index j) {
                                             return transform(
                                                 transpose(model.matrices[slot(j)]),
                                                 transform(back, y[slot(maps[slot(j)][slot(i)])]));
                                         }),
                               Real(1) / from_integer<Real>(size));
            if (model.axial)
                z[slot(i)][0] = z[slot(i)][1] = 0;
        }
        return z;
    }
    Q align(const Sites& z, bool proper = true) const {
        Matrix<Real> c(3, 3);
        for (Index i = 0; i < 3; ++i)
            for (Index j = 0; j < 3; ++j)
                for (Index k = 0; k < n; ++k)
                    c(i, j) += y[slot(k)][slot(i)] * z[slot(k)][slot(j)];
        auto d = svd(c);
        Q left{}, right{};
        for (Index j = 0; j < 3; ++j) {
            left[slot(j)] = column(d.left, j);
            right[slot(j)] = column(d.right_transpose, j);
        }
        Q f = product(left, right);
        if (proper && dot(f[0], cross(f[1], f[2])) < 0) {
            left[2] = scale(left[2], -1);
            f = product(left, right);
        }
        return f;
    }
    Key key(const Q& frame) const {
        Key out;
        for (Index i = 0; i < std::ssize(maps); ++i) {
            const auto op = product(product(frame, model.matrices[slot(i)]), transpose(frame));
            std::array<Real, 9> flat{};
            Index j = 0;
            for (Index r : {2, 0, 1})
                for (Index c : {2, 0, 1})
                    flat[slot(j++)] = op[slot(c)][slot(r)];
            out.emplace_back(flat, maps[slot(i)]);
        }
        if (model.axial) {
            std::array<Real, 9> projector{};
            Index j = 0;
            for (Index r : {2, 0, 1})
                for (Index c : {2, 0, 1})
                    projector[slot(j++)] = frame[2][slot(r)] * frame[2][slot(c)];
            out.emplace_back(projector, Indices{});
        }
        return out;
    }
    void defer(const Real& lower, const std::string& why) {
        if (!unresolved || lower < *unresolved) {
            unresolved = lower;
            reason = why + " assignment";
            for (const auto& p : maps)
                reason += " " + label(p);
        }
    }
    void finish() {
        const Real guarded = math::sqrt(cost) + a * math::sqrt(from_integer<Real>(n));
        const Real limit = guarded * guarded;
        if (unresolved && (candidates.empty() || *unresolved <= limit))
            require(false, "Requested orientation unresolved: " + reason + " lower=" +
                               format_decimal(*unresolved) + " cost gate=" + format_decimal(limit));
        if (candidates.empty())
            invalid_group(collision.empty() ? "Incompatible charges or counts" : collision);
        auto chosen = choose(candidates, radius);
        winner = chosen.frame;
        winning_maps = std::move(chosen.maps);
        best = std::move(chosen.projection);
        search_distance = chosen.distance;
    }
    Real lower_cost() const {
        Real bound = 0;
        for (const auto& p : maps)
            for (Index i = 0; i < n; ++i) {
                bound = math::max(
                    bound,
                    Real(math::abs(Real(norm(y[slot(i)]) - norm(y[slot(p[slot(i)])]))) / Real(2)));
                for (Index j = 0; j < i; ++j) {
                    const Real before = norm(sub(y[slot(i)], y[slot(j)]));
                    const Real after = norm(sub(y[slot(p[slot(i)])], y[slot(p[slot(j)])]));
                    bound = math::max(bound, Real(math::abs(Real(before - after)) / Real(4)));
                }
            }
        bound = math::max(Real(0), Real(bound - a));
        return bound * bound;
    }
    // Evaluate B on the actual rounded candidate, using the same anchored
    // centroid as detection. A rejected candidate never becomes a Molecule.
    Real allowance(const Sites& positions) const {
        const auto& anchor = positions.front();
        const auto origin = add(
            anchor, scale(sum<Real>(0, n, [&](Index i) { return sub(positions[slot(i)], anchor); }),
                          Real(1) / from_integer<Real>(n)));
        Real scale_max = 0;
        for (const auto& x : positions)
            scale_max = math::max(scale_max, math::max(norm(x), norm(sub(x, origin))));
        return guard * scale_max;
    }
    bool separated(const Sites& positions, const Real& b) {
        const Real limit = Real(33) * b;
        for (Index i = 0; i < n; ++i)
            for (Index j = 0; j < i; ++j) {
                const Real distance = norm(sub(positions[slot(i)], positions[slot(j)]));
                if (distance <= limit) {
                    collision = "Projected atoms " + std::to_string(j) + " and " +
                                std::to_string(i) +
                                " coincide or are too close: value=" + format_decimal(distance) +
                                " gate=" + format_decimal(limit);
                    return false;
                }
            }
        return true;
    }
    bool contained(const PointGroup<Real>& parent) const {
        if (n == 1)
            return true; // O(3) contains every valid model, with the sole site fixed.
        if (!parent.continuous && model.axial)
            return false;
        auto child = parent.continuous
                         ? line_embedding(parent, model.matrices, model.axial, request)
                         : embedded(parent, std::ssize(maps), request == "S2" ? "Ci" : request);
        if (!child)
            return false;
        check_embedding(*child, parent);
        return true;
    }
    // Return the measured cost of every separated fit, even if dominated.
    std::optional<Real> consider(Q frame, bool coupled = false) {
        Sites z = project(frame);
        for (Index step = 0; coupled; ++step) {
            Q next = align(z);
            auto updated = project(next);
            Real change = 0;
            for (Index i = 0; i < n; ++i)
                change = math::max(change, norm(sub(transform(next, updated[slot(i)]),
                                                    transform(frame, z[slot(i)]))));
            z = std::move(updated);
            frame = next;
            const Real convergence = guard;
            if (change <= convergence)
                break;
            if (step >= 4096) {
                defer(lower_cost(), "a competitive coupled-frame start did not converge: change=" +
                                        format_decimal(change) +
                                        " gate=" + format_decimal(convergence));
                return std::nullopt;
            }
        }
        Sites positions(slot(n)), delta(slot(n));
        Real value = 0, maximum = 0;
        for (Index i = 0; i < n; ++i) {
            const auto r = transform(frame, z[slot(i)]);
            positions[slot(i)] = add(center, scale(r, radius));
            delta[slot(i)] = sub(positions[slot(i)], mol.nuclei()[slot(i)].position);
            maximum = math::max(maximum, norm(delta[slot(i)]));
            const auto diff = sub(r, y[slot(i)]);
            value += dot(diff, diff);
        }
        const Real b = allowance(positions);
        if (!separated(positions, b))
            return std::nullopt;
        const Real tie = cost_gate(math::max(value, cost));
        if (!candidates.empty() && value > cost + tie)
            return value;
        if (value + tie < cost)
            candidates.clear();
        if (candidates.empty() || value < cost)
            cost = value;
        candidates.push_back({frame,
                              maps,
                              key(frame),
                              {mol.with_positions(positions), std::move(delta), maximum},
                              value,
                              Real(8) * b});
        return value;
    }
    void directions(const AxisFit<Real>& fit) {
        const Axes<Real> axes{y};
        const auto submit = [&](const Site<Real>& v) {
            const auto z = unit(v);
            return consider(axes.frame(z, axes.free_axis(z, true)));
        };
        // Singular uncertainty is not a cost tie. Compare actual projections
        // before trying a generic completion of the extremal subspace.
        std::vector<Real> costs;
        for (const auto& v : fit.directions)
            if (const std::optional<Real> value = submit(v))
                costs.push_back(*value);
        std::sort(costs.begin(), costs.end());
        if (!fit.ambiguity.empty()) {
            if (costs.empty() || costs.front() > guard * guard)
                defer(math::max(fit.lower, lower_cost()), fit.ambiguity);
            return;
        }
        const auto& basis = fit.basis;
        if (basis.empty() || (costs.size() == fit.directions.size() &&
                              costs.back() > costs.front() + cost_gate(costs.back())))
            return;
        const Index trials = n * (n - 1) + 1;
        for (Index k = 1; k <= trials; ++k) {
            Site<Real> v{};
            for (auto it = basis.rbegin(); it != basis.rend(); ++it)
                v = add(*it, scale(v, from_integer<Real>(k)));
            if (submit(v))
                return;
        }
    }
    // First nonzero column of the stabilizer average. On a vertex
    // orbit this selects a seed up to sign; the square uses only xy.
    Site<Real> seed(Index site, Index dimension) const {
        for (Index j = 0; j < dimension; ++j) {
            Site<Real> v{};
            for (std::size_t i = 0; i < maps.size(); ++i)
                if (maps[i][slot(site)] == site)
                    v = add(v, model.matrices[i][slot(j)]);
            if (norm(v) > a)
                return unit(v);
        }
        return {};
    }
    // Relax the shared frame. For a one-dimensional stabilizer image each
    // orbit is a scaled template. Reproducing all independent optima in one
    // frame certifies the assignment, without relying on iteration progress.
    bool compatible_orbits() {
        Set seen;
        Sites optimum(slot(n));
        Q frame = model.id;
        std::size_t largest = 0;
        for (Index site = 0; site < n; ++site) {
            if (seen.contains(site))
                continue;
            Real trace = 0;
            Set orbit;
            for (std::size_t i = 0; i < maps.size(); ++i) {
                const Index target = maps[i][slot(site)];
                orbit.insert(target);
                if (target == site) {
                    const auto& q = model.matrices[i];
                    trace += q[0][0] + q[1][1] + q[2][2];
                }
            }
            seen.insert(orbit.begin(), orbit.end());
            const Real rank = trace / from_integer<Real>(std::ssize(maps) / std::ssize(orbit));
            if (math::abs(rank) <= a)
                continue;
            if (math::abs(Real(rank - Real(1))) > a)
                return false;
            Sites vertices(slot(n));
            const auto first = seed(site, 3);
            for (std::size_t i = 0; i < maps.size(); ++i)
                vertices[slot(maps[i][slot(site)])] = transform(model.matrices[i], first);
            const auto local = align(vertices, false);
            if (orbit.size() > largest) {
                largest = orbit.size();
                frame = local;
            }
            Real correlation = 0;
            for (Index j : orbit) {
                optimum[slot(j)] = transform(local, vertices[slot(j)]);
                correlation += dot(y[slot(j)], optimum[slot(j)]);
            }
            const Real length = correlation / from_integer<Real>(std::ssize(orbit));
            for (Index j : orbit)
                optimum[slot(j)] = scale(optimum[slot(j)], length);
        }
        const auto z = project(frame);
        for (Index i = 0; i < n; ++i)
            if (norm(sub(transform(frame, z[slot(i)]), optimum[slot(i)])) > a)
                return false;
        consider(frame);
        return true;
    }
    // SYM-EQ-001/002: the pair lies in the kernel mirror, perpendicular
    // to the exchanging mirror. Use the original sites for the thin bend.
    bool exact_triple() {
        if (n != 3 || request != "C2v")
            return false;
        const auto& turn = maps[1];
        Index i = 0;
        while (i < n && turn[slot(i)] == i)
            ++i;
        if (i == n)
            return false;
        const Index j = turn[slot(i)], k = 3 - i - j;
        const auto& atoms = mol.nuclei();
        const auto& u = atoms[slot(i)].position;
        const auto& v = atoms[slot(j)].position;
        const auto x = unit(sub(u, v));
        const Site<Real> midpoint = add(scale(u, Real(1) / Real(2)), scale(v, Real(1) / Real(2)));
        const auto bend = off_axis(sub(atoms[slot(k)].position, midpoint), x);
        if (norm(bend) <= guard * radius)
            return false;
        const Axes<Real> axes{y};
        const auto z = unit(off_axis(bend, x));
        const auto lab = axes.frame(z, x);
        const auto canonical = axes.frame(model.id[2], seed(i, 2));
        const auto frame = product(lab, transpose(canonical));
        const auto value = consider(frame);
        if (!value || *value > guard * guard)
            return false;
        for (std::size_t h = 2; h < maps.size(); ++h) {
            const auto mirror = product(product(frame, model.matrices[h]), transpose(frame));
            for (Index site = 0; site < n; ++site)
                if (norm(sub(transform(mirror, y[slot(site)]), y[slot(maps[h][slot(site)])])) >
                    guard)
                    return false;
        }
        return true;
    }
    bool square() {
        if ((n != 4 && n != 5) || !(request == "C4" || request == "C4v" || request == "C4h" ||
                                    request == "D4" || request == "D4h"))
            return false;
        const auto& cycle = maps[1];
        Index site = -1;
        for (Index i = 0; i < n; ++i) {
            if (cycle[slot(cycle[slot(i)])] != i)
                site = i;
            else if ((request == "C4" || request == "C4v") && norm(y[slot(i)]) > guard)
                return false; // Free singleton height couples to the normal.
        }
        if (site < 0)
            return false;
        const auto first = seed(site, 2);
        if (norm(first) == 0) {
            collision = "Projected atoms " + std::to_string(site) + " and " +
                        std::to_string(cycle[slot(site)]) + " collapse on the axis";
            return true;
        }
        consider(square_frame(y, cycle, site, first));
        return true;
    }
    void orient() {
        if (model.axial) {
            directions(line_axes(y, maps.size() == 1 ? Indices{} : maps[1]));
            return;
        }
        if (request == "Ci" || request == "S2") {
            consider(identity<Real>());
            return;
        }
        if (request == "C2" || request == "Cs") {
            directions(involution_axes(y, maps[1], request == "Cs"));
            return;
        }
        // If the principal turn fixes every site, the orbit is axial.
        // Any z-reversing element gives the same pairing on that line.
        bool axial_kernel = false;
        for (std::size_t i = 1; i < maps.size(); ++i) {
            const auto& q = model.matrices[i];
            if (maps[i] == maps[0] && norm(sub(q[2], model.id[2])) <= a &&
                dot(q[0], cross(q[1], q[2])) > 0)
                axial_kernel = true;
        }
        if (axial_kernel &&
            std::all_of(model.matrices.begin(), model.matrices.end(),
                        [&](const Q& q) -> bool { return math::abs(q[2][2]) > Real(1) - a; })) {
            Indices reverse;
            for (std::size_t i = 0; i < maps.size(); ++i)
                if (model.matrices[i][2][2] < 0)
                    reverse = maps[i];
            directions(line_axes(y, reverse));
            return;
        }
        if (exact_triple() || square() || compatible_orbits())
            return;
        for (const auto& f : starts)
            consider(f, true);
    }
    // A radial difference is bounded by the sum of two shifts. A matched
    // pair difference uses four shifts, each site occurring at most twice.
    bool possible(Index i, Index j, Index op) const {
        if (candidates.empty())
            return true;
        const Real bound = math::sqrt(cost) + a;
        if (math::abs(Real(norm(y[slot(i)]) - norm(y[slot(j)]))) > Real(2) * bound)
            return false;
        for (Index k = 0; k < n; ++k)
            if (maps[slot(op)][slot(k)] >= 0 &&
                math::abs(Real(norm(sub(y[slot(i)], y[slot(k)])) -
                               norm(sub(y[slot(j)], y[slot(maps[slot(op)][slot(k)])])))) >
                    Real(4) * bound)
                return false;
        return true;
    }
    // Once a partial orbit has three sites, compare all already assigned
    // pairs whose images are known, even before completing the orbit.
    bool consistent(const Indices& sites, const Indices& coset, const Indices& reps) const {
        if (candidates.empty() || sites.size() < 3)
            return true;
        const Real bound = Real(4) * (math::sqrt(cost) + a);
        const Index k = std::ssize(sites);
        for (const auto& row : model.table) {
            for (Index i = 0; i < k; ++i) {
                const Index u = coset[slot(row[slot(reps[slot(i)])])];
                if (u >= k)
                    continue;
                for (Index j = 0; j < i; ++j) {
                    const Index v = coset[slot(row[slot(reps[slot(j)])])];
                    if (v >= k || (i != k - 1 && u != k - 1 && v != k - 1))
                        continue;
                    const Real before = norm(sub(y[slot(sites[slot(i)])], y[slot(sites[slot(j)])]));
                    const Real after = norm(sub(y[slot(sites[slot(u)])], y[slot(sites[slot(v)])]));
                    if (math::abs(Real(before - after)) > bound)
                        return false;
                }
            }
        }
        return true;
    }
    void enumerate() {
        Index first = 0;
        while (first < n && maps[0][slot(first)] >= 0)
            ++first;
        if (first == n) {
            orient();
            return;
        }
        const Index size = std::ssize(maps);
        for (const auto& fixed : model.stabilizers) {
            Indices reps, coset(slot(size), -1), sites{first};
            for (Index i = 0; i < size; ++i)
                if (coset[slot(i)] < 0) {
                    for (Index j : fixed)
                        coset[slot(model.table[slot(i)][slot(j)])] = std::ssize(reps);
                    reps.push_back(i);
                }
            const auto available = [&](Index j) {
                return maps[0][slot(j)] < 0 && mol.nuclei()[slot(first)].atomic_number ==
                                                   mol.nuclei()[slot(j)].atomic_number;
            };
            Index count = 0;
            for (Index j = first; j < n; ++j)
                if (available(j))
                    ++count;
            if (count < std::ssize(reps))
                continue;
            // Two singleton orbits cannot both occupy a zero-dimensional
            // common fixed space. Detect this before rounding the projection.
            if (reps.size() == 1 && size > 1) {
                Real trace = 0;
                for (const auto& q : model.matrices)
                    for (Index i = 0; i < 3; ++i)
                        trace += q[slot(i)][slot(i)];
                if (math::abs(trace) < a) {
                    bool occupied = false;
                    for (Index i = 0; i < first; ++i)
                        if (std::all_of(maps.begin(), maps.end(),
                                        [&](const Indices& p) { return p[slot(i)] == i; })) {
                            occupied = true;
                            if (collision.empty())
                                collision = "Incompatible charges or counts: atoms " +
                                            std::to_string(i) + " and " + std::to_string(first) +
                                            " would both occupy the center";
                            break;
                        }
                    if (occupied)
                        continue;
                }
            }
            const auto fill = [&](const auto& recurse) -> void {
                const Index k = std::ssize(sites);
                if (k == std::ssize(reps)) {
                    for (Index i = 0; i < size; ++i)
                        for (Index h = 0; h < k; ++h)
                            maps[slot(i)][slot(sites[slot(h)])] =
                                sites[slot(coset[slot(model.table[slot(i)][slot(reps[slot(h)])])])];
                    enumerate();
                    for (auto& p : maps)
                        for (Index j : sites)
                            p[slot(j)] = -1;
                    return;
                }
                for (Index j = first + 1; j < n; ++j)
                    if (available(j) && std::find(sites.begin(), sites.end(), j) == sites.end() &&
                        possible(first, j, reps[slot(k)])) {
                        sites.push_back(j);
                        if (consistent(sites, coset, reps))
                            recurse(recurse);
                        sites.pop_back();
                    }
            };
            fill(fill);
        }
    }
};

template <RealScalar Real> Realization<Real> force_action(RequestedFit<Real>& fit) {
    const auto& mol = fit.mol;
    const auto& name = fit.request;
    fit.prepare();
    if (name == "C1") {
        std::vector<Site<Real>> positions;
        for (const auto& atom : mol.nuclei())
            positions.push_back(atom.position);
        const Real b = fit.allowance(positions);
        if (!fit.separated(positions, b))
            invalid_group(fit.collision);
        fit.search_distance = Real(8) * b;
        fit.winning_maps = {sequence(fit.n)};
        fit.best = Projection<Real>{mol, std::vector<Site<Real>>(slot(fit.n)), Real(0)};
    } else {
        fit.enumerate();
        fit.finish();
    }
    const auto& projected = fit.best->molecule;
    // Search only. No second projection: both certificates refer to the
    // winning coordinates, even when a larger group is proposed.
    Fit<Real> search(projected);
    search.fixed_sites = true;
    search.initialize({fit.search_distance});
    PointGroup<Real> requested = search.g;
    requested.axes = fit.winner;
    requested.name = name == "S2" ? "Ci" : name;
    if (fit.model.axial) {
        requested.continuous = true;
        requested.rank = 1;
        requested.name = fit.winning_maps.size() == 1 ? "Cinfv" : "Dinfh";
        if (fit.winning_maps.size() > 1)
            requested.reversal = fit.winning_maps[1];
    } else {
        for (std::size_t i = 0; i < fit.winning_maps.size(); ++i) {
            const auto q =
                product(product(fit.winner, fit.model.matrices[i]), transpose(fit.winner));
            requested.operations.push_back({q, fit.winning_maps[i]});
        }
    }
    const auto witness = mismatch(projected, requested);
    const Real budget = site_limit(requested);
    require(witness.value <= budget,
            "Requested action fails fixed-site check:" + witness.describe(budget));
    requested.max_mismatch = witness.value;
    auto& g = search.g;
    try {
        search.solve();
        const Real limit = site_limit(g);
        auto error = mismatch(projected, g);
        if (g.continuous && !g.reversal.empty() && error.value > limit) {
            g.reversal.clear();
            g.name = "Cinfv";
            error = mismatch(projected, g);
        }
        require(error.value <= limit,
                "Higher symmetry fails fixed-site check:" + error.describe(limit));
        g.max_mismatch = error.value;
        check_embedding(requested, g);
        return {std::move(*fit.best), std::move(g)};
    } catch (const Error& e) {
        if (e.kind() != ErrorKind::invalid_input && e.kind() != ErrorKind::numerical_failure)
            throw;
        requested.higher_symmetry_unresolved = e.what();
        if (!requested.continuous) {
            try {
                // The rejected parent's rank is not a lift discriminator.
                const Axes<Real> axes{search.y};
                Site<Real> normal{};
                for (std::size_t i = 1; i < requested.operations.size(); ++i) {
                    const auto& op = requested.operations[i];
                    if (op.permutation != requested.operations.front().permutation)
                        continue;
                    const auto& q = op.matrix;
                    if (dot(q[0], cross(q[1], q[2])) > 0) {
                        requested.rank = 1;
                        break;
                    }
                    requested.rank = 2;
                    normal = axes.axis(q, true);
                }
                if (!requested.rank) {
                    Matrix<Real> data(3, fit.n);
                    for (Index j = 0; j < fit.n; ++j)
                        for (Index i = 0; i < 3; ++i)
                            data(i, j) = search.y[slot(j)][slot(i)];
                    const auto d = svd(data);
                    for (Index i = 0; i < d.values.size(); ++i)
                        if (d.values(i) > gate<Real>(std::max(Index(3), fit.n)) * d.values(0))
                            ++requested.rank;
                    if (requested.rank == 2)
                        normal = unit(cross(column(d.left, 0), column(d.left, 1)));
                }
                if (requested.rank == 1)
                    certify(requested);
                else
                    canonicalize(requested, normal);
                axes.classify(requested);
            } catch (const Error& failure) {
                throw Error(failure.kind(),
                            requested.higher_symmetry_unresolved +
                                "; finite fallback: " + failure.what(),
                            failure.location());
            }
        }
        return {std::move(*fit.best), std::move(requested)};
    }
}
} // namespace mahoqc::symmetry::detail

namespace mahoqc::symmetry {
template <RealScalar Real>
Realization<Real> realize(const system::Molecule<Real>& mol, const std::string& name,
                          const Options<Real>& options) {
    detail::RequestedFit<Real> fit(mol, name);
    std::string cause;
    try {
        auto parent = detect(mol, options);
        if (fit.contained(parent))
            return {symmetrize(mol, parent), std::move(parent)};
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::numerical_failure &&
            (error.kind() != ErrorKind::invalid_input || error.location() != "system.geometry"))
            throw;
        cause = error.what();
    }
    try {
        return detail::force_action(fit);
    } catch (const Error& error) {
        if (cause.empty())
            throw;
        throw Error(error.kind(), "Input detection: " + cause + "; realization: " + error.what(),
                    error.location());
    }
}
#define INSTANTIATE(Real)                                                                          \
    template Realization<Real> realize(const system::Molecule<Real>&, const std::string&,          \
                                       const Options<Real>&);
INSTANTIATE(std::type_identity_t<Binary32>)
INSTANTIATE(std::type_identity_t<Binary64>)
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE(std::type_identity_t<Binary128>)
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE(std::type_identity_t<MultiPrecision>)
#endif
} // namespace mahoqc::symmetry
