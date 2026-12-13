// Spatial<R> restart checks. Exact discrete metadata; parse continuous
// quantities at active precision before applying the appropriate gate.
R gate(Index q) const {
    const R x = mahoqc::math::from_integer<R>(q) * mahoqc::scalar_traits<R>::epsilon();
    check_restart(R(129) * x < R(1), "Vacuous restart symmetry tolerance");
    return R(32) * x / (R(1) - x);
}

R site_budget() const {
    return parent.arithmetic + gate(std::max(Index(3), parent.site_terms)) * parent.radius;
}

bool matches(const J& expected, const J& saved, std::string_view key = {}, Index order = 1,
             Index degree = 1) const {
    if (expected == saved)
        return true;
    if (expected.kind() == JsonKind::object) {
        if (saved.kind() != JsonKind::object || expected.members().size() != saved.members().size())
            return false;
        if (const auto* ops = expected.find("operations"))
            order = std::ssize(ops->elements());
        if (const auto* group = expected.find("working"); group && !group->is_null())
            if (const auto* ops = group->find("operations"))
                order = std::ssize(ops->elements());
        if (const J* d = expected.find("degree"))
            degree = read_integer(*d, "degree");
        for (const auto& field : expected.members()) {
            const auto* v = saved.find(field.key);
            if (!v)
                return false;
            if (key == "max_displacement" && field.key == "value") {
                const R value = io::read_real<R>(*v, "max_displacement");
                const R delta = value - io::read_real<R>(field.value, "max_displacement");
                if (value < R(0) || !mahoqc::math::is_finite(value) ||
                    mahoqc::math::abs(delta) > site_budget())
                    return false;
            } else if (!matches(field.value, *v, field.key == "values" ? key : std::string_view(field.key),
                                order, degree))
                return false;
        }
        return true;
    }
    if (expected.kind() == JsonKind::array) {
        if (saved.kind() != JsonKind::array ||
            expected.elements().size() != saved.elements().size())
            return false;
        const auto& a = expected.elements();
        const auto& b = saved.elements();
        const bool site = key == "position" || key == "center" || key == "displacements";
        const bool frame = key == "matrix" || key == "axes" || key == "working_axes" ||
                           key == "axis" || key == "mirror_normal";
        if (site || frame ||
            (key == "characters" && !a.empty() && a.front().kind() != JsonKind::array)) {
            R limit = gate(3);
            if (site)
                limit = site_budget();
            if (key == "characters")
                limit = gate(order) * mahoqc::math::from_integer<R>(degree);
            R norm = 0;
            for (std::size_t i = 0; i < a.size(); ++i) {
                const R d = io::read_real<R>(a[i], "symmetry") - io::read_real<R>(b[i], "symmetry");
                if (!mahoqc::math::is_finite(d) || mahoqc::math::abs(d) > limit)
                    return false;
                if (limit > R(0))
                    norm += (d / limit) * (d / limit);
                if (!site || i % 3 == 2) {
                    if (norm > R(1))
                        return false;
                    if (site)
                        norm = 0;
                }
            }
            return true;
        }
        for (std::size_t i = 0; i < a.size(); ++i)
            if (!matches(a[i], b[i], key, order, degree))
                return false;
        return true;
    }
    if (!expected.is_null() &&
        (key == "cutoff" || key == distance_key || key == "distance_override" || key == "value"))
        return io::read_real<R>(expected, "symmetry") == io::read_real<R>(saved, "symmetry");
    return same_json(expected, saved);
}

void restart(const J& saved, Index rank, scf::Labels& labels) {
    check_restart(member(saved, "enabled") == J::boolean(enabled), "Restart symmetry mode differs");
    if (!enabled) {
        check_restart(saved.members().size() == 1, "Invalid off record");
        return;
    }
    check_restart(rank == adapted.frame.columns(), "Restart rank differs");
    if (const auto* event = saved.find("descent")) {
        check_restart(!view.fixed, "Explicit occupations cannot inherit descent");
        const std::size_t t = species_index(adapted.blocks, *event, "method.guess");
        const Index step = read_integer(member(*event, "step"), "step");
        const Index left = read_integer(member(*event, "remaining"), "remaining");
        const std::size_t spin = member(*event, "spin") == J::string("beta") ? 1 : 0;
        const auto& block = adapted.blocks[t];
        check_restart(step >= 0 && step < std::numeric_limits<Index>::max() &&
                          left > 0 && left <= counts[spin] && block.copies > 0 &&
                          left < block.dimension && counts[spin] - left <= rank - block.dimension &&
                          !(spin && options.method == scf::Method::rhf),
                      "Invalid descent boundary");
        descend({step, spin, t, left});
        if (event->find("inherited"))
            descent.add("inherited", J::boolean(true));
    }
    const auto& source = member(saved, "labels");
    const auto names = orbital_names(options.method == scf::Method::uhf);
    auto labelled = J::object();
    for (std::size_t s = 0; s < names.size(); ++s) {
        const auto& list = member(source, names[s]);
        require_kind(list, JsonKind::array, "labels");
        check_restart(std::ssize(list.elements()) == counts[s], "Wrong number of occupied labels");
        for (const auto& item : list.elements()) {
            const auto t = species_index(adapted.blocks, item, "method.guess");
            labels[s].push_back({t, read_integer(member(item, "copy"), "copy"),
                                 read_integer(member(item, "row"), "row")});
        }
        labelled.add(names[s], label_record(adapted.blocks, labels[s]));
    }
    auto expected = report(labels);
    if (view.fixed)
        check_restart(same_json(member(expected, "occupations"), member(controls, "occupations")),
                      "Restart violates fixed counts");
    expected.add("controls", controls);
    expected.add("distance_override", override_t);
    expected.add(distance_key, member(parts.thresholds, distance_key));
    expected.add("constants_set", member(parts.provenance, "constants_set"));
    expected.add("cutoff", io::real_value(options.overlap_eigenvalue));
    expected.add("retained_count", J::integer(rank));
    expected.add("labels", std::move(labelled));
    check_restart(matches(expected, saved), "Restart symmetry context, catalogue or counts differ");
    if (!descent.is_null() && !descent.find("inherited"))
        descent.add("inherited", J::boolean(true));
}
