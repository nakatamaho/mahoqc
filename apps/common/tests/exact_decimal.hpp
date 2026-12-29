#ifndef MAHOQC_APPS_COMMON_TESTS_EXACT_DECIMAL_HPP
#define MAHOQC_APPS_COMMON_TESTS_EXACT_DECIMAL_HPP

// Decimals of any length with exact sums and products, so that a number that is formed from the
// texts of a fixture is rounded once, when the text of the result is read.

#include "mahoqc/core/index.hpp"

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace mahoqc::app::test {

class ExactDecimal {
  public:
    ExactDecimal() = default;
    // [-]digits[.digits][e[-]digits], as the fixtures write a decimal; no fraction p/q.
    explicit ExactDecimal(const std::string& text) {
        const std::size_t e = text.find('e');
        std::string digits = text.substr(0, e);
        if (digits.starts_with('-')) {
            negative_ = true;
            digits.erase(0, 1);
        }
        long exponent = e == std::string::npos ? 0 : std::stol(text.substr(e + 1));
        if (const std::size_t point = digits.find('.'); point != std::string::npos) {
            exponent -= static_cast<long>(digits.size() - point - 1);
            digits.erase(point, 1);
        }
        if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos)
            throw std::runtime_error("no decimal: " + text);
        while (exponent > 0 || exponent % 9 != 0) {
            digits += '0';
            --exponent;
        }
        places_ = static_cast<std::size_t>(-exponent / 9);
        for (std::size_t end = digits.size(); end > 0;) {
            const std::size_t begin = end > 9 ? end - 9 : 0;
            limbs_.push_back(std::stoull(digits.substr(begin, end - begin)));
            end = begin;
        }
    }

    friend ExactDecimal operator*(const ExactDecimal& a, const ExactDecimal& b) {
        ExactDecimal out;
        out.negative_ = a.negative_ != b.negative_;
        out.places_ = a.places_ + b.places_;
        out.limbs_.assign(a.limbs_.size() + b.limbs_.size(), 0);
        for (std::size_t i = 0; i < a.limbs_.size(); ++i) {
            std::uint64_t carry = 0;
            for (std::size_t j = 0; j < b.limbs_.size(); ++j) {
                const std::uint64_t x = a.limbs_[i] * b.limbs_[j] + out.limbs_[i + j] + carry;
                out.limbs_[i + j] = x % base;
                carry = x / base;
            }
            out.limbs_[i + b.limbs_.size()] = carry;
        }
        return out;
    }
    ExactDecimal& operator+=(ExactDecimal b) {
        // The same number of limbs before and behind the point, and one for the carry.
        const std::size_t places = std::max(places_, b.places_);
        for (ExactDecimal* x : {this, &b}) {
            x->limbs_.insert(x->limbs_.begin(), places - x->places_, 0);
            x->places_ = places;
        }
        const std::size_t size = std::max(limbs_.size(), b.limbs_.size()) + 1;
        limbs_.resize(size, 0);
        b.limbs_.resize(size, 0);
        if (negative_ == b.negative_) {
            std::uint64_t carry = 0;
            for (std::size_t i = 0; i < size; ++i) {
                const std::uint64_t x = limbs_[i] + b.limbs_[i] + carry;
                limbs_[i] = x % base;
                carry = x / base;
            }
            return *this;
        }
        if (std::lexicographical_compare(limbs_.rbegin(), limbs_.rend(), b.limbs_.rbegin(),
                                         b.limbs_.rend())) {
            std::swap(limbs_, b.limbs_);
            negative_ = b.negative_;
        }
        std::uint64_t borrow = 0;
        for (std::size_t i = 0; i < size; ++i) {
            const std::uint64_t take = b.limbs_[i] + borrow;
            borrow = limbs_[i] < take ? 1 : 0;
            limbs_[i] = limbs_[i] + borrow * base - take;
        }
        return *this;
    }
    // All digits, for parse_decimal.
    std::string text() const {
        std::string digits;
        for (std::size_t i = limbs_.size(); i-- > 0;) {
            const std::string part = std::to_string(limbs_[i]);
            digits += std::string(9 - part.size(), '0') + part;
        }
        const std::size_t first = digits.find_first_not_of('0');
        if (first == std::string::npos)
            return "0";
        return (negative_ ? "-" : "") + digits.substr(first) + "e-" + std::to_string(9 * places_);
    }

  private:
    static constexpr std::uint64_t base = 1'000'000'000;
    bool negative_ = false;
    std::vector<std::uint64_t> limbs_; // the lowest first
    std::size_t places_ = 0;           // limbs behind the point
};

} // namespace mahoqc::app::test

#endif
