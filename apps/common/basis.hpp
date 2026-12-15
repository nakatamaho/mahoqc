#pragma once
// Shared application helpers, included in the local namespace.
// The inputs of the rule of docs/design/basis.md, "Finding the data
// directory": the value of MAHOQC_BASIS_DATA_DIR, if set; the path of this
// executable as the kernel gives it in /proc/self/exe, if it can be read
// (basis decides whether it is usable); and the configured relative data path.
mahoqc::basis::DataLocation data_location() {
    mahoqc::basis::DataLocation location;
    const std::string variable(mahoqc::basis::data_directory_variable);
    if (const char* value = std::getenv(variable.c_str()); value != nullptr) {
        location.environment_value = std::string(value);
    }
    std::string buffer(256, '\0');
    while (true) {
        const ssize_t length = ::readlink("/proc/self/exe", buffer.data(), buffer.size());
        if (length < 0) {
            break;
        }
        if (static_cast<std::size_t>(length) < buffer.size()) {
            buffer.resize(static_cast<std::size_t>(length));
            location.executable_path = buffer;
            break;
        }
        // The path may have been truncated; read it again with more room.
        buffer.resize(buffer.size() * 2);
    }
    location.relative_data_path = MAHOQC_RELATIVE_DATA_PATH;
    return location;
}

// Text for the output: control characters made visible and invalid UTF-8
// replaced (docs/design/basis.md, "Output record").
mahoqc::io::JsonValue visible_string(std::string_view text) {
    return mahoqc::io::JsonValue::string(mahoqc::io::to_valid_utf8(mahoqc::io::visible_text(text)));
}

// provenance.data_files from the data-use record.
mahoqc::io::JsonValue data_files_record(const mahoqc::basis::DataUse& use,
                                         const mahoqc::io::JsonValue& additional = mahoqc::io::JsonValue::array()) {
    using mahoqc::io::JsonValue;
    JsonValue files = JsonValue::array();
    for (const mahoqc::basis::DataFileUse& file : use.files) {
        JsonValue entry = JsonValue::object();
        entry.add("kind", visible_string(file.kind));
        entry.add("name", visible_string(file.name));
        entry.add("file", visible_string(file.file));
        entry.add("sha256", visible_string(file.sha256));
        entry.add("bse_name", visible_string(file.bse_name));
        entry.add("bse_version", visible_string(file.bse_version));
        files.append(std::move(entry));
    }
    for (const auto& entry : additional.elements()) { files.append(entry); }
    return files;
}

// run.data_directory from the data-use record.
mahoqc::io::JsonValue data_directory_record(const mahoqc::basis::DataUse& use) {
    using mahoqc::io::JsonValue;
    if (!use.directory.has_value()) {
        return JsonValue();
    }
    JsonValue record = JsonValue::object();
    record.add("path", visible_string(use.directory->path));
    record.add("source", JsonValue::string(mahoqc::basis::source_name(use.directory->source)));
    return record;
}

mahoqc::io::JsonValue string_or_null(const std::optional<std::string>& text) {
    return text.has_value() ? mahoqc::io::JsonValue::string(*text) : mahoqc::io::JsonValue();
}

// results.basis (docs/design/integrals.md, "Output document").
// `data` is the entry of the data-use record of the file the basis was read
// from, null for inline shells (docs/design/basis.md, "Output record").
template <mahoqc::RealScalar Real>
mahoqc::io::JsonValue basis_record(const mahoqc::basis::BasisInput& input,
                                   const mahoqc::basis::BasisSet<Real>& basis,
                                   const mahoqc::basis::DataFileUse* data_file) {
    using mahoqc::basis::FunctionKind;
    using mahoqc::io::JsonValue;
    JsonValue record = JsonValue::object();
    record.add("name", string_or_null(input.name));
    if (data_file == nullptr) {
        record.add("data", JsonValue());
    } else {
        JsonValue data = JsonValue::object();
        data.add("bse_name", visible_string(data_file->bse_name));
        data.add("bse_version", visible_string(data_file->bse_version));
        data.add("sha256", visible_string(data_file->sha256));
        record.add("data", std::move(data));
    }
    JsonValue kinds = JsonValue::array();
    if (basis.requested() != FunctionKind::spherical) {
        kinds.append(JsonValue::string("cartesian"));
    }
    if (basis.requested() != FunctionKind::cartesian) {
        kinds.append(JsonValue::string("spherical"));
    }
    record.add("function_kinds", std::move(kinds));
    record.add("cartesian_function_count",
               JsonValue::integer(basis.function_count(FunctionKind::cartesian)));
    record.add("spherical_function_count",
               JsonValue::integer(basis.function_count(FunctionKind::spherical)));
    JsonValue shells = JsonValue::array();
    for (std::size_t s = 0; s < basis.shells().size(); ++s) {
        const mahoqc::basis::Shell<Real>& shell = basis.shells()[s];
        const mahoqc::Index index = static_cast<mahoqc::Index>(s);
        JsonValue entry = JsonValue::object();
        entry.add("atom", JsonValue::integer(shell.atom_index));
        entry.add("angular_momentum", JsonValue::integer(shell.angular_momentum));
        entry.add("primitive_count",
                  JsonValue::integer(static_cast<std::int64_t>(shell.exponents.size())));
        entry.add("function_type", string_or_null(shell.function_type));
        entry.add("first_cartesian_function",
                  JsonValue::integer(basis.first_function(index, FunctionKind::cartesian)));
        entry.add("first_spherical_function",
                  JsonValue::integer(basis.first_function(index, FunctionKind::spherical)));
        shells.append(std::move(entry));
    }
    record.add("shells", std::move(shells));
    return record;
}

