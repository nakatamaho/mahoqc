// Output of mahoqc-nddo (docs/design/nddo.md). Included in the application namespace.
template <RealScalar Real> JsonValue hartree(const Real& value) { return io::quantity(value, "hartree"); }

std::string_view shown_start(nddo::Start start) {
    return start == nddo::Start::given ? "restart" : nddo::start_name(start);
}

template <RealScalar Real>
JsonValue inferred_rules(const system::Molecule<Real>& molecule, const nddo::ParameterSet& set) {
    bool hydrogen = false, nitrogen = false, oxygen = false, chlorine = false;
    bool accepted_heats = false, gaussian_terms = false;
    for (const auto& atom : molecule.nuclei()) {
        const auto symbol = system::element_symbol(atom.atomic_number);
        hydrogen |= symbol == "H";
        nitrogen |= symbol == "N";
        oxygen |= symbol == "O";
        chlorine |= symbol == "Cl";
        const auto* element = set.find(atom.atomic_number); // checked by calculate
        accepted_heats |= element->atomic_heat.has_value() &&
            (symbol == "Al" || symbol == "Si" || symbol == "P" || symbol == "S" ||
             symbol == "Cl" || symbol == "Br" || symbol == "I");
        gaussian_terms |= !element->gaussians.empty();
    }
    auto rules = JsonValue::array();
    const auto add = [&](std::string_view id, std::string_view kind, std::string_view message) {
        auto& rule = rules.append(JsonValue::object());
        rule.add("id", JsonValue::string(id));
        rule.add("kind", JsonValue::string(kind));
        rule.add("message", JsonValue::string(message));
    };
    using nddo::Method;
    const auto method = set.method;
    if (method == Method::pm3 && chlorine) {
        add("U-01", "inferred", "PM3 uses a lower limit of 0.1 eV for chlorine's quadrupole condition.");
    }
    if (method == Method::mndo && oxygen) {
        add("U-02", "inferred", "The inferred MNDO oxygen s one-electron parameter is -99.644309 eV.");
    }
    if (method == Method::am1 && hydrogen && (nitrogen || oxygen)) {
        add("U-03", "inferred", "AM1 retains the MNDO core-repulsion rule for N-H and O-H pairs.");
    }
    if (method == Method::pm3 && accepted_heats) {
        add("U-05", "choice", "PM3 uses accepted atomic heats: one decimal for Al and Si, two for P, S, Cl, Br and I.");
    }
    if (method == Method::am1) {
        add("U-13", "inferred", "AM1 uses the MNDO1977 conversion factors in its integrals.");
    } else if (method == Method::pm3) {
        add("U-13", "choice", "PM3 uses the MNDO1977 length conversion in its integrals.");
    }
    if (method != Method::mndo && gaussian_terms && molecule.nuclei().size() > 1) {
        add("U-23", "inferred", "The Gaussian core terms use the product of the core charges divided by distance in angstrom, in eV.");
    }
    return rules;
}

template <RealScalar Real>
JsonValue matrix_file(const linalg::Matrix<Real>& matrix, const std::string& name, const io::OutputOptions& output) {
    const std::array<Index, 2> shape{matrix.rows(), matrix.columns()};
    return io::side_car_array<Real>({matrix.data(), static_cast<std::size_t>(shape[0] * shape[1])},
                                    shape, "dimensionless", name, output);
}

template <RealScalar Real>
JsonValue report(const nddo::Result<Real>& result, const system::Molecule<Real>& molecule,
                 const nddo::ParameterSet& set, JsonValue parameters, const io::OutputOptions& output,
                 bool uhf, Index cap) {
    auto value = JsonValue::object();
    auto& energy = value.add("energy", JsonValue::object());
    energy.add("total", hartree(result.total));
    energy.add("electronic", hartree(result.electronic));
    energy.add("core_repulsion", hartree(result.core_repulsion));
    energy.add("total_electronvolt", io::quantity(result.total_electronvolt, "electronvolt"));
    value.add("heat_of_formation", result.heat_of_formation ? hartree(*result.heat_of_formation) : JsonValue());
    value.add("heat_of_formation_kilocalorie_per_mole", result.heat_of_formation_kilocalorie_per_mole
        ? io::quantity(*result.heat_of_formation_kilocalorie_per_mole, "kilocalorie_per_mole") : JsonValue());
    if (!result.elements_without_heat.empty()) {
        std::string note = "No verified atomic heat of formation for:";
        for (const auto& symbol : result.elements_without_heat) { note += " " + symbol; }
        value.add("heat_of_formation_note", JsonValue::string(note));
    }
    value.add("inferred_rules", inferred_rules(molecule, set));
    auto& starts = value.add("starts", JsonValue::array());
    for (const auto& start : result.starts) {
        auto& item = starts.append(JsonValue::object());
        item.add("name", JsonValue::string(shown_start(start.start)));
        item.add("converged", JsonValue::boolean(start.converged));
        item.add("selected", JsonValue::boolean(start.start == result.selected));
        item.add("total_energy", start.total_energy ? hartree(*start.total_energy) : JsonValue());
        item.add("iterations", JsonValue::integer(start.converged ? start.iterations : cap));
        item.add("shifted_steps", JsonValue::integer(start.shifted_steps));
        item.add("ambiguous", JsonValue::boolean(start.ambiguous));
        if (!start.converged) { item.add("message", JsonValue::string(failed_start_message(start.message))); }
    }
    auto orbitals = JsonValue::object();
    auto densities = JsonValue::object();
    densities.add("total", matrix_file(result.density, "density_total", output));
    const Index counts[] = {result.electrons.alpha, result.electrons.beta};
    for (std::size_t spin = 0; spin < result.coefficients.size(); ++spin) {
        const auto name = orbital_name(uhf, spin);
        const auto& coefficients = result.coefficients[spin];
        const auto& levels = result.orbital_energies[spin];
        auto& block = orbitals.add(name, JsonValue::object());
        const std::array<Index, 1> shape{levels.size()};
        block.add("energies", io::inline_array<Real>({levels.data(), static_cast<std::size_t>(levels.size())},
                                                   shape, "hartree"));
        auto& occupations = block.add("occupations", JsonValue::array());
        for (Index j = 0; j < levels.size(); ++j) {
            occupations.append(JsonValue::integer(j < counts[spin] ? (uhf ? 1 : 2) : 0));
        }
        block.add("labels", JsonValue());
        block.add("coefficients", matrix_file(coefficients, "coefficients_" + std::string(name), output));
        if (uhf) {
            // Unit occupation for each spin (NDO-EQ-002).
            const linalg::ConstMatrixView<Real> occupied(coefficients.data(), coefficients.rows(),
                                                          counts[spin], coefficients.rows());
            linalg::Matrix<Real> density(coefficients.rows(), coefficients.rows());
            linalg::multiply(linalg::Transpose::none, linalg::Transpose::transpose, Real(1),
                             occupied, occupied, Real(0), density.view());
            densities.add(name, matrix_file(density, "density_" + std::string(name), output));
        }
    }
    value.add("orbitals", std::move(orbitals));
    value.add("densities", std::move(densities));
    auto& electrons = value.add("electron_counts", JsonValue::object());
    electrons.add("n_alpha", JsonValue::integer(counts[0]));
    electrons.add("n_beta", JsonValue::integer(counts[1]));
    if (result.spin_squared) { value.add("spin_squared", io::quantity(*result.spin_squared, "dimensionless")); }

    // Convert the solver's iteration quantities by the same ratio as the final energy.
    const Real conversion = parse_decimal<Real>(nddo::mndo1977.hartree_in_electronvolt) /
                            constants::UnitConversion<Real>::hartree_to_electron_volt();
    auto& iterations = value.add("iterations", JsonValue::array());
    for (const auto& row : result.history) {
        auto& item = iterations.append(JsonValue::object());
        item.add("iteration", JsonValue::integer(row.iteration));
        item.add("total_energy", hartree(Real(row.total_energy * conversion)));
        item.add("energy_change", row.energy_change ? hartree(Real(*row.energy_change * conversion)) : JsonValue());
        item.add("max_residual", hartree(Real(row.max_residual * conversion)));
        item.add("diis_vectors", JsonValue::integer(row.diis_vectors));
        item.add("diis_evicted", JsonValue::integer(row.diis_evicted));
        item.add("diis_pruned", JsonValue::integer(row.diis_pruned));
    }
    auto& atoms = value.add("atoms", JsonValue::array());
    for (std::size_t i = 0; i < molecule.nuclei().size(); ++i) {
        const auto* element = set.find(molecule.nuclei()[i].atomic_number);
        auto& atom = atoms.append(JsonValue::object());
        atom.add("core_charge", JsonValue::integer(element->core_charge));
        atom.add("population", io::scalar_value(result.populations[i]));
        atom.add("net_charge", io::scalar_value(result.net_charges[i]));
    }
    value.add("parameter_set", std::move(parameters));
    return value;
}
