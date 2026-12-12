#pragma once
// Standalone output in catalogue order. Group metadata are always inline.
template <RealScalar R>
J complex_quantity(const std::vector<Entry<R>>& data, const Indices& shape) {
    J q = J::object();
    q.add("unit", J::string("dimensionless"));
    q.add("shape", integers(shape));
    q.add("complex", J::boolean(true));
    auto& values = q.add("values", J::array());
    for (const auto& z : data) {
        auto& pair = values.append(J::array());
        pair.append(io::real_value(z.real));
        pair.append(io::real_value(z.imag));
    }
    return q;
}
template <RealScalar R> J catalogue_record(const SpeciesSet<R>& set, Index order) {
    if (!set.rule.empty()) {
        J item = J::object();
        item.add("rule", J::string(set.rule));
        return item;
    }
    J list = J::array();
    for (const auto& s : set.species) {
        auto& item = list.append(J::object());
        item.add("species", J::string(s.label));
        item.add("dimension", J::integer(s.dimension));
        auto& members = item.add("members", J::array());
        for (const auto& r : s.members) {
            auto& m = members.append(J::object());
            m.add("label", J::string(r.label));
            m.add("degree", J::integer(r.degree));
            m.add("characters", complex_quantity(r.characters, {std::ssize(r.characters)}));
            m.add("matrices", complex_quantity(r.matrices, {r.degree, r.degree, order}));
        }
    }
    return list;
}
J replace_field(const J& object, std::string_view key, const J& value) {
    J result = J::object();
    for (const auto& item : object.members())
        result.add(item.key, item.key == key ? value : item.value);
    if (!object.find(key))
        result.add(key, value);
    return result;
}

template <RealScalar R, class Input>
void basis_job(const Input& input, const mahoqc::system::Molecule<R>& molecule,
               const PointGroup<R>& g, const SpeciesSet<R>& set, io::OutputParts& parts, J& results,
               J& out) {
    constexpr std::string_view field = "overlap_eigenvalue";
    const R cutoff = io::read_threshold(input.settings.numerics, field,
                                        scf::default_options<R>().overlap_eigenvalue);
    parts.thresholds.add(field, io::scalar_value(cutoff));
    const J& echo = *parts.input.find("numerics");
    const J& limits = *echo.find("thresholds");
    if (!limits.find(field))
        parts.input =
            replace_field(parts.input, "numerics",
                          replace_field(echo, "thresholds",
                                        replace_field(limits, field, io::scalar_value(cutoff))));
    auto spec = input.basis;
    if (!spec.find("functions"))
        spec.add("functions", J::string("spherical"));
    parts.input = replace_field(parts.input, "basis", spec);
    auto request = basis::read_basis_input(spec);
    if (request.functions == basis::FunctionKind::both)
        io::throw_invalid_input("basis.functions", "Expected a single function kind");
    basis::DataUse use;
    auto record = [&]() {
        parts.data_files = data_files_record(use);
        parts.run.data_directory = data_directory_record(use);
    };
    auto b = [&]() {
        try {
            return basis::make_basis_set(molecule, request, data_location(), use);
        } catch (...) {
            record();
            throw;
        }
    }();
    record();
    auto s = integrals::overlap(molecule, b);
    auto ortho = scf::reduce_overlap<R>(s, cutoff);
    Index k = s.rows(), rank = ortho.x.columns();
    auto a = [&]() {
        try {
            return adapt(g, set, b, s, ortho.x);
        } catch (const Error& e) {
            if (e.kind() != ErrorKind::invalid_input)
                throw;
            throw Error(e.kind(),
                        std::string(e.what()) + "; cutoff=" + format_decimal(cutoff) +
                            " rank=" + std::to_string(rank),
                        e.location());
        }
    }();
    auto& blocks = out.add("blocks", J::array());
    for (const auto& block : a.blocks) {
        auto& item = blocks.append(J::object());
        item.add("species", J::string(block.species));
        item.add("dimension", J::integer(block.dimension));
        item.add("copies", J::integer(block.copies));
        item.add("offset", J::integer(block.offset));
    }
    constexpr std::string_view name = "adapted_coefficients";
    try {
        out.add(name,
                io::array_quantity<R>({a.coefficients.data(), static_cast<std::size_t>(k * rank)},
                                      std::array<Index, 2>{k, rank}, "dimensionless", name,
                                      input.settings.output));
    } catch (const Error& e) {
        if (e.kind() != ErrorKind::io_failure || !e.location().empty())
            throw;
        throw Error(e.kind(), e.what(), "output.directory");
    }
    results.add("basis", basis_record(request, b, request.name ? &use.files.back() : nullptr));
    auto& info = results.add("orthogonalization", J::object());
    info.add("ao_count", J::integer(k));
    info.add("retained_count", J::integer(rank));
    info.add("dropped_count", J::integer(k - rank));
    auto& spectrum = info.add("overlap_eigenvalues", J::array());
    for (Index i = 0; i < k; ++i)
        spectrum.append(io::scalar_value(ortho.spectrum(i)));
    info.add("cutoff", io::scalar_value(cutoff));
    if (k > rank)
        parts.warnings.push_back("Dropped " + std::to_string(k - rank) + " overlap modes");
}
