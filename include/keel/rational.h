#pragma once

#include "keel/bigint.h"
#include "keel/core.h"
#include "keel/error.h"
#include "keel/result.h"
#include "keel/string.h"

namespace keel::bignum {

// ============================================================================
// Rational — exact rational number in canonical form.
//
// Representation: m_num / m_den with BigInt parts.
// Invariants: m_den > 0, gcd(|m_num|, m_den) == 1, zero is 0/1.
// All arithmetic funnels through the (p, q) constructor, which enforces the
// invariants, so every Rational is canonical.
// ============================================================================
class Rational {
public:
    Rational() noexcept = default;

    template <typename A>
        requires IsSame<RemoveCv<A>, Allocator>
    explicit Rational(A* alloc) noexcept : m_num(alloc), m_den(i64{1}, alloc) {}

    Rational(i64 v, Allocator* alloc = nullptr) noexcept;
    Rational(u64 v, Allocator* alloc = nullptr) noexcept;

    template <typename T>
        requires(IsIntegral<T> && !IsSame<RemoveCv<T>, bool> && IsSigned<T> &&
                 !IsSame<RemoveCv<T>, i64>)
    Rational(T v, Allocator* alloc = nullptr) noexcept : Rational(as<i64>(v), alloc) {}

    template <typename T>
        requires(IsIntegral<T> && !IsSame<RemoveCv<T>, bool> && IsUnsigned<T> &&
                 !IsSame<RemoveCv<T>, u64>)
    Rational(T v, Allocator* alloc = nullptr) noexcept : Rational(as<u64>(v), alloc) {}

    // q must be non-zero (KEEL_ASSERT in debug). Moves sign to numerator and reduces by gcd.
    Rational(BigInt p, BigInt q);

    // Fallible constructor returning ErrorCode::Singular if q == 0.
    [[nodiscard]] static Result<Rational> make(BigInt p, BigInt q);

    [[nodiscard]] Allocator* allocator() const noexcept { return m_num.allocator(); }
    [[nodiscard]] Rational clone(Allocator* alloc = nullptr) const;
    [[nodiscard]] Rational clone_to(Allocator* exact_alloc) const;

    // Strict parse: "<bigint>" or "<signed bigint>/<unsigned bigint>".
    // Denominator zero or malformed input returns InvalidArgument / Singular.
    [[nodiscard]] static Result<Rational> parse(StringRef s, Allocator* alloc = nullptr);

    // Exact decimal / scientific notation parse (e.g. "0.1", "-3.14", ".5", "1.25e-6", "42").
    // Rejects whitespace or malformed strings.
    [[nodiscard]] static Result<Rational> parse_decimal(StringRef s, Allocator* alloc = nullptr);

    // Exact lossless rational value of a finite IEEE-754 double (m * 2^e).
    // Returns InvalidArgument if `v` is NaN or +/-Infinity.
    [[nodiscard]] static Result<Rational> from_f64_bits(f64 v, Allocator* alloc = nullptr);

    // Correctly rounded IEEE-754 double (single rounding for normals and subnormals;
    // scale-invariant for arbitrary bit lengths).
    [[nodiscard]] f64 to_f64() const;

    [[nodiscard]] bool is_zero() const noexcept { return m_num.is_zero(); }
    [[nodiscard]] bool is_integer() const noexcept { return m_den == BigInt(i64{1}); }
    [[nodiscard]] i32 signum() const noexcept { return m_num.signum(); }
    [[nodiscard]] const BigInt& num() const noexcept KEEL_LIFETIMEBOUND { return m_num; }
    [[nodiscard]] const BigInt& den() const noexcept KEEL_LIFETIMEBOUND { return m_den; }

    [[nodiscard]] BigInt floor() const;
    [[nodiscard]] BigInt ceil() const;
    [[nodiscard]] BigInt trunc() const;

    // Reciprocal 1 / (*this). Returns ErrorCode::Singular when zero.
    [[nodiscard]] Result<Rational> inv() const;

    [[nodiscard]] bool fits_i64() const noexcept; // denominator 1, numerator fits
    [[nodiscard]] Result<i64> to_i64() const noexcept;

    // Content hash mixing numerator and denominator.
    [[nodiscard]] u64 hash_bits() const noexcept;

    [[nodiscard]] static Rational pow_u64(const Rational& base, u64 exp,
                                          Allocator* alloc = nullptr);
    [[nodiscard]] static Result<Rational> pow_i64(const Rational& base, i64 exp,
                                                  Allocator* alloc = nullptr);

    [[nodiscard]] String to_string(Allocator* alloc = nullptr) const; // "p" if den == 1, else "p/q"

    [[nodiscard]] Rational operator-() const;
    [[nodiscard]] Rational abs() const;

    friend Rational operator+(const Rational& a, const Rational& b);
    friend Rational operator-(const Rational& a, const Rational& b);
    friend Rational operator*(const Rational& a, const Rational& b);
    friend Rational operator/(const Rational& a, const Rational& b); // b != 0

    Rational& operator+=(const Rational& o) { return *this = *this + o; }
    Rational& operator-=(const Rational& o) { return *this = *this - o; }
    Rational& operator*=(const Rational& o) { return *this = *this * o; }
    Rational& operator/=(const Rational& o) { return *this = *this / o; }

    friend bool operator==(const Rational& a, const Rational& b) noexcept;
    friend bool operator!=(const Rational& a, const Rational& b) noexcept;
    friend bool operator<(const Rational& a, const Rational& b);
    friend bool operator<=(const Rational& a, const Rational& b);
    friend bool operator>(const Rational& a, const Rational& b);
    friend bool operator>=(const Rational& a, const Rational& b);

private:
    void canonicalize();

    BigInt m_num;
    BigInt m_den = BigInt(i64{1});
};

[[nodiscard]] Rational operator+(const Rational& a, const Rational& b);
[[nodiscard]] Rational operator-(const Rational& a, const Rational& b);
[[nodiscard]] Rational operator*(const Rational& a, const Rational& b);
[[nodiscard]] Rational operator/(const Rational& a, const Rational& b);

[[nodiscard]] bool operator==(const Rational& a, const Rational& b) noexcept;
[[nodiscard]] bool operator!=(const Rational& a, const Rational& b) noexcept;
[[nodiscard]] bool operator<(const Rational& a, const Rational& b);
[[nodiscard]] bool operator<=(const Rational& a, const Rational& b);
[[nodiscard]] bool operator>(const Rational& a, const Rational& b);
[[nodiscard]] bool operator>=(const Rational& a, const Rational& b);

} // namespace keel::bignum
