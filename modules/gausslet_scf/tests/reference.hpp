#pragma once
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <exception>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Common frame of the programs that compute the reference energies of G3 (part C): arguments and
// output only. docs/verification/gausslet-rhf.md, "References for the physical problem". The two
// routes share no numerical code. tools/symbolic/reference_gausslet.py gives every argument and
// owns every expected value.

namespace mahoqc::gausslet_scf::reference {

// Usage: PROGRAM COMMAND NAME=VALUE... Every argument is needed, and none may be left over.
class Arguments {
  public:
    Arguments(int count, char** values) {
        if (count < 2)
            fail("no command");
        command_ = values[1];
        for (int i = 2; i < count; ++i) {
            const std::string text = values[i];
            const auto cut = text.find('=');
            if (cut == std::string::npos || !values_.emplace(text.substr(0, cut), text).second)
                fail("argument " + text);
        }
    }

    const std::string& command() const { return command_; }

    std::string text(const std::string& name) {
        const auto found = values_.find(name);
        if (found == values_.end())
            fail("missing argument " + name);
        const std::string result = found->second.substr(name.size() + 1);
        values_.erase(found);
        return result;
    }

    Index integer(const std::string& name, Index least = 0) {
        const std::string value = text(name);
        std::size_t used = 0;
        const Index result = std::stoll(value, &used);
        if (used != value.size() || result < least)
            fail("argument " + name + '=' + value);
        return result;
    }

    template <RealScalar Real> Real real(const std::string& name) {
        return parse_decimal<Real>(text(name));
    }

    void finish() const {
        if (!values_.empty())
            fail("unknown argument " + values_.begin()->second);
    }

    [[noreturn]] static void fail(const std::string& message) {
        throw Error(ErrorKind::invalid_input, "reference: " + message);
    }

  private:
    std::string command_;
    std::map<std::string, std::string> values_;
};

// One field in each line: its name and its numbers. format_decimal refuses what is not finite.
template <RealScalar Real> void put(std::string_view name, const std::vector<Real>& values) {
    std::cout << name;
    for (const Real& x : values)
        std::cout << ' ' << format_decimal(x);
    std::cout << '\n';
}

template <RealScalar Real> void put(std::string_view name, const Real& value) {
    put(name, std::vector<Real>{value});
}

inline void put_count(std::string_view name, Index value) {
    std::cout << name << ' ' << value << '\n';
}

template <RealScalar Real> void put(std::string_view name, const linalg::Matrix<Real>& matrix) {
    put(name, std::vector<Real>(matrix.data(), matrix.data() + matrix.rows() * matrix.columns()));
}

// The bits of the type that computes.
template <RealScalar Real> void put_precision() {
    put_count("precision", static_cast<Index>(scalar_traits<Real>::precision()));
}

// Calls run<Real>(arguments) for the argument `precision`. The last line of a complete output is
// `end`; every failure ends with status 1 and without it.
template <class Run> int reference_main(int count, char** values, const Run& run) {
    try {
        std::ios::sync_with_stdio(false);
        establish_numerical_context();
        Arguments arguments(count, values);
        const Index bits = arguments.integer("precision");
        if (bits == 53)
            run.template operator()<Binary64>(arguments);
#if defined(MAHOQC_ENABLE_BINARY128)
        else if (bits == 113)
            run.template operator()<Binary128>(arguments);
#endif
        else
            Arguments::fail("precision is not in this build");
        std::cout << "end\n";
        return std::cout.flush() ? 0 : 1;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << e.what() << '\n';
        return 1;
    }
}

} // namespace mahoqc::gausslet_scf::reference
