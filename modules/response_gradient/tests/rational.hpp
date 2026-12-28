#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_RATIONAL_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_RATIONAL_HPP

// A fraction of long integers as one decimal, by long division, so that it is rounded once when
// the decimal is read. A quotient of two rounded numbers would be rounded three times.

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace mahoqc::response_gradient::test {

// A natural number in digits of base 10^9, the lowest first, without zeros in front.
class Natural {
  public:
    explicit Natural(const std::string& digits) {
        for (std::size_t end = digits.size(); end > 0;) {
            const std::size_t begin = end > 9 ? end - 9 : 0;
            limbs_.push_back(std::stoull(digits.substr(begin, end - begin)));
            end = begin;
        }
        trim();
    }
    bool zero() const { return limbs_.empty(); }
    std::size_t size() const { return limbs_.size(); }
    std::uint64_t top() const { return limbs_.back(); }
    void scale(std::uint64_t factor) {
        std::uint64_t carry = 0;
        for (std::uint64_t& x : limbs_) {
            const std::uint64_t y = x * factor + carry;
            x = y % base;
            carry = y / base;
        }
        if (carry > 0)
            limbs_.push_back(carry);
    }
    void shift() { // times the base
        if (!zero())
            limbs_.insert(limbs_.begin(), 0);
    }
    // The quotient by d, which is below the base, and the remainder in place. The highest digit of
    // d is at least half of the base, so that the estimate is too large by two at most.
    std::uint64_t divide(const Natural& d) {
        const std::size_t n = d.size();
        if (size() < n)
            return 0;
        limbs_.resize(n + 1);
        const std::uint64_t head = limbs_[n] * base + limbs_[n - 1];
        std::uint64_t q = std::min(head / d.top(), base - 1);
        while (!subtract(d, q))
            --q;
        trim();
        return q;
    }

    static constexpr std::uint64_t base = 1'000'000'000;

  private:
    void trim() {
        while (!limbs_.empty() && limbs_.back() == 0)
            limbs_.pop_back();
    }
    bool subtract(const Natural& d, std::uint64_t q) {
        std::vector<std::uint64_t> out(limbs_.size());
        std::uint64_t carry = 0, borrow = 0;
        for (std::size_t i = 0; i < limbs_.size(); ++i) {
            const std::uint64_t y = (i < d.size() ? d.limbs_[i] * q : 0) + carry;
            carry = y / base;
            const std::uint64_t take = y % base + borrow;
            borrow = limbs_[i] < take ? 1 : 0;
            out[i] = limbs_[i] + borrow * base - take;
        }
        if (carry > 0 || borrow > 0)
            return false;
        limbs_ = std::move(out);
        return true;
    }

    std::vector<std::uint64_t> limbs_;
};

// p/q with at least 180 digits, more than any type of the tests has, and one digit more if
// something is left, so that no value looks like the middle between two numbers of a type.
inline std::string long_division(const std::string& text) {
    const std::size_t bar = text.find('/'), from = text.starts_with('-') ? 1 : 0;
    Natural p(text.substr(from, bar - from)), q(text.substr(bar + 1));
    if (q.zero())
        throw std::runtime_error("a fraction with the denominator zero");
    if (p.zero())
        return "0";
    const std::uint64_t normal = Natural::base / (q.top() + 1);
    p.scale(normal);
    q.scale(normal);
    // 0 < p/q < 1 after division by a power of the base that is put back as an exponent.
    long exponent = 0;
    for (; q.size() <= p.size(); exponent += 9)
        q.shift();
    std::string digits;
    for (int left = 21; left > 0 && !p.zero();) {
        p.shift();
        const std::string part = std::to_string(p.divide(q));
        digits += std::string(9 - part.size(), '0') + part;
        left -= left < 21 || part != "0" ? 1 : 0; // zeros in front do not count
    }
    if (!p.zero())
        digits += '1';
    return std::string(from ? "-0." : "0.") + digits + "e" + std::to_string(exponent);
}

// The same; a test reads a model many times.
inline const std::string& decimal_of_fraction(const std::string& text) {
    static std::unordered_map<std::string, std::string> known;
    const auto found = known.find(text);
    return found != known.end() ? found->second
                                : known.emplace(text, long_division(text)).first->second;
}

} // namespace mahoqc::response_gradient::test

#endif
