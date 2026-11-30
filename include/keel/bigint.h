#pragma once

#include "keel/array.h"
#include "keel/core.h"
#include "keel/error.h"
#include "keel/memory.h"
#include "keel/ref.h"
#include "keel/result.h"
#include "keel/static_array.h"
#include "keel/string.h"

namespace keel::bignum {

struct PrimeFactor;
struct DivModResult;
struct GcdExtResult;

// ============================================================================
// BigInt — signed arbitrary-precision integer.
//
// Representation: signed magnitude, little-endian base-2^64 limbs with 2-limb
// (128-bit) Small Buffer Optimization (SBO) inline on the stack.
// Invariants: no trailing zero limbs; zero is the empty limb buffer with
// m_negative == false (no negative zero).
//
// Division/modulo follow C truncated semantics:
//   a == (a / b) * b + (a % b), |a % b| < |b|, sign(a % b) == sign(a) or 0.
// Division by zero in operator/ and operator% is a caller contract violation
// (KEEL_ASSERT in debug); use checked_div_mod() for fallible division.
//
// Bitwise operators (~, &, |, ^, >>) follow infinite two's-complement
// semantics matching Python int (e.g., ~x == -(x + 1), -5 >> 1 == -3).
// ============================================================================
class BigInt {
public:
    BigInt() noexcept = default;

    template <typename A>
        requires IsSame<RemoveCv<A>, Allocator>
    explicit BigInt(A* alloc) noexcept : m_limbs(alloc) {}

    BigInt(i64 v, Allocator* alloc = nullptr) noexcept;
    BigInt(u64 v, Allocator* alloc = nullptr) noexcept; // non-negative

    template <typename T>
        requires(IsIntegral<T> && !IsSame<RemoveCv<T>, bool> && IsSigned<T> &&
                 !IsSame<RemoveCv<T>, i64>)
    BigInt(T v, Allocator* alloc = nullptr) noexcept : BigInt(as<i64>(v), alloc) {}

    template <typename T>
        requires(IsIntegral<T> && !IsSame<RemoveCv<T>, bool> && IsUnsigned<T> &&
                 !IsSame<RemoveCv<T>, u64>)
    BigInt(T v, Allocator* alloc = nullptr) noexcept : BigInt(as<u64>(v), alloc) {}

    [[nodiscard]] Allocator* allocator() const noexcept { return m_limbs.allocator(); }
    [[nodiscard]] BigInt clone(Allocator* alloc = nullptr) const;
    [[nodiscard]] BigInt clone_to(Allocator* exact_alloc) const;

    // Strict decimal parse: optional sign, one or more digits, no whitespace.
    [[nodiscard]] static Result<BigInt> parse(StringRef s, Allocator* alloc = nullptr);

    // Strict base-N parse for base in [2, 36]: optional sign, one or more digits
    // (0-9, a-z/A-Z), no prefix, no whitespace.
    [[nodiscard]] static Result<BigInt> parse_radix(StringRef s, i32 base, Allocator* alloc = nullptr);

    // Strict hexadecimal parse: optional sign, optional "0x"/"0X" prefix, one or more hex digits.
    [[nodiscard]] static Result<BigInt> parse_hex(StringRef s, Allocator* alloc = nullptr);

    // Unsigned binary byte deserialization (returns non-negative BigInt).
    [[nodiscard]] static BigInt from_bytes_be(ByteRef bytes, Allocator* alloc = nullptr);
    [[nodiscard]] static BigInt from_bytes_le(ByteRef bytes, Allocator* alloc = nullptr);

    [[nodiscard]] bool is_zero() const noexcept { return m_limbs.empty(); }
    [[nodiscard]] bool is_inline() const noexcept { return m_limbs.is_inline(); }
    [[nodiscard]] i32 signum() const noexcept;
    [[nodiscard]] bool is_negative() const noexcept { return m_negative; }
    [[nodiscard]] usize bit_length() const noexcept;
    [[nodiscard]] usize byte_length() const noexcept { return (bit_length() + 7) / 8; }

    // Low 64-bit limb of the magnitude (returns 0 when zero).
    [[nodiscard]] u64 low_limb() const noexcept { return m_limbs.empty() ? 0 : m_limbs[0]; }

    // Two's-complement bit inspection and mutation.
    [[nodiscard]] bool test_bit(usize bit_index) const noexcept;
    void set_bit(usize bit_index);
    void clear_bit(usize bit_index);
    void flip_bit(usize bit_index);

    // Count of trailing zero bits in |this| (returns 0 when zero).
    [[nodiscard]] usize trailing_zeros() const noexcept;

    // Count of set bits in the magnitude |this| (matches Python int.bit_count()).
    [[nodiscard]] usize popcount() const noexcept;

    [[nodiscard]] bool fits_i64() const noexcept;
    [[nodiscard]] bool fits_u64() const noexcept;
    [[nodiscard]] Result<i64> to_i64() const noexcept;
    [[nodiscard]] Result<u64> to_u64() const noexcept;

    // Nearest IEEE-754 double (+/-INFINITY on overflow past 2^1024).
    [[nodiscard]] f64 to_f64() const noexcept;

    [[nodiscard]] String to_string(Allocator* alloc = nullptr) const;
    [[nodiscard]] Result<String> to_string_radix(i32 base, bool uppercase = false,
                                                 Allocator* alloc = nullptr) const;
    [[nodiscard]] String to_hex(bool uppercase = false, bool prefix = false,
                                Allocator* alloc = nullptr) const;

    // Encodes the unsigned magnitude |this| in big-endian / little-endian byte order,
    // zero-padded to at least min_len bytes (returns empty array for 0 when min_len == 0).
    [[nodiscard]] Array<u8> to_bytes_be(usize min_len = 0, Allocator* alloc = nullptr) const;
    [[nodiscard]] Array<u8> to_bytes_le(usize min_len = 0, Allocator* alloc = nullptr) const;

    [[nodiscard]] BigInt abs() const;
    [[nodiscard]] BigInt operator-() const;
    [[nodiscard]] BigInt operator~() const; // two's-complement NOT: -(x + 1)

    friend BigInt operator+(const BigInt& a, const BigInt& b);
    friend BigInt operator-(const BigInt& a, const BigInt& b);
    friend BigInt operator*(const BigInt& a, const BigInt& b);
    friend BigInt operator/(const BigInt& a, const BigInt& b);
    friend BigInt operator%(const BigInt& a, const BigInt& b);

    friend BigInt operator&(const BigInt& a, const BigInt& b);
    friend BigInt operator|(const BigInt& a, const BigInt& b);
    friend BigInt operator^(const BigInt& a, const BigInt& b);

    BigInt& operator+=(const BigInt& o) { return *this = *this + o; }
    BigInt& operator-=(const BigInt& o) { return *this = *this - o; }
    BigInt& operator*=(const BigInt& o) { return *this = *this * o; }
    BigInt& operator/=(const BigInt& o) { return *this = *this / o; }
    BigInt& operator%=(const BigInt& o) { return *this = *this % o; }

    BigInt& operator&=(const BigInt& o) { return *this = *this & o; }
    BigInt& operator|=(const BigInt& o) { return *this = *this | o; }
    BigInt& operator^=(const BigInt& o) { return *this = *this ^ o; }
    BigInt& operator<<=(usize bits) { return *this = *this << bits; }
    BigInt& operator>>=(usize bits) { return *this = *this >> bits; }

    friend bool operator==(const BigInt& a, const BigInt& b) noexcept;
    friend bool operator!=(const BigInt& a, const BigInt& b) noexcept;
    friend bool operator<(const BigInt& a, const BigInt& b) noexcept;
    friend bool operator<=(const BigInt& a, const BigInt& b) noexcept;
    friend bool operator>(const BigInt& a, const BigInt& b) noexcept;
    friend bool operator>=(const BigInt& a, const BigInt& b) noexcept;

    [[nodiscard]] BigInt operator<<(usize bits) const;
    [[nodiscard]] BigInt operator>>(usize bits) const; // floor semantics for negatives

    // Fallible truncated division with remainder (returns ErrorCode::Singular if `b == 0`).
    [[nodiscard]] static Result<DivModResult> div_mod(const BigInt& a, const BigInt& b,
                                                      Allocator* alloc = nullptr);

    // Canonical Euclidean modulo in [0, |m| - 1] (m != 0).
    [[nodiscard]] static BigInt mod_euclid(const BigInt& a, const BigInt& m,
                                           Allocator* alloc = nullptr);

    [[nodiscard]] static BigInt gcd(const BigInt& a, const BigInt& b,
                                    Allocator* alloc = nullptr); // non-negative result
    [[nodiscard]] static BigInt lcm(const BigInt& a, const BigInt& b,
                                    Allocator* alloc = nullptr); // non-negative result

    // Extended Euclidean algorithm: returns g = gcd(|a|, |b|) >= 0 with a*x + b*y == g.
    [[nodiscard]] static GcdExtResult gcd_ext(const BigInt& a, const BigInt& b,
                                              Allocator* alloc = nullptr);

    // Modular multiplicative inverse in [0, m - 1].
    // Returns InvalidArgument if m <= 0, or Singular if gcd(a, m) != 1.
    [[nodiscard]] static Result<BigInt> inv_mod(const BigInt& a, const BigInt& m,
                                                Allocator* alloc = nullptr);

    // Modular exponentiation (base^exp mod mod) in [0, mod - 1].
    // Supports negative exp when base is invertible modulo mod.
    [[nodiscard]] static Result<BigInt> pow_mod(const BigInt& base, const BigInt& exp,
                                                const BigInt& mod, Allocator* alloc = nullptr);

    // Jacobi symbol (a / n) in {-1, 0, +1} for odd n > 0 (InvalidArgument otherwise).
    [[nodiscard]] static Result<i32> jacobi(const BigInt& a, const BigInt& n);

    [[nodiscard]] static BigInt pow_u64(const BigInt& base, u64 exp,
                                        Allocator* alloc = nullptr); // 0^0 == 1

    // Miller-Rabin primality test. Deterministic for n < 2^64 (bases {2..37});
    // above 2^64 adds 38 fixed-stream bases (error < 4^-50).
    [[nodiscard]] static bool is_prime(const BigInt& n);

    // Canonical factorization of n >= 1 into ascending (prime, exponent) pairs.
    // Returns InvalidArgument if n < 1.
    [[nodiscard]] static Result<Array<PrimeFactor>> factorize(const BigInt& n,
                                                              Allocator* alloc = nullptr);

    // CSPRNG generators backed by keel::os_random_bytes.
    // random_bits(bits): uniform integer in [0, 2^bits - 1].
    // random_below(upper): unbiased uniform integer in [0, upper - 1] (InvalidArgument if upper <= 0).
    // random_prime(bits): random probable prime with exact bit_length() == bits (InvalidArgument if bits < 2).
    [[nodiscard]] static Result<BigInt> random_bits(usize bits, Allocator* alloc = nullptr);
    [[nodiscard]] static Result<BigInt> random_below(const BigInt& upper,
                                                     Allocator* alloc = nullptr);
    [[nodiscard]] static Result<BigInt> random_prime(usize bits, Allocator* alloc = nullptr);

    // Floor integer square root floor(sqrt(*this)). Returns InvalidArgument for negatives.
    [[nodiscard]] Result<BigInt> isqrt(Allocator* alloc = nullptr) const;

    // Exact integer square root (returns InvalidArgument for negatives and non-squares).
    [[nodiscard]] Result<BigInt> sqrt_exact(Allocator* alloc = nullptr) const;

    // Content hash for hash tables / hash-consing.
    [[nodiscard]] u64 hash_bits() const noexcept;

private:
    // 2-limb (128-bit) Small Buffer Optimization container for base-2^64 limbs.
    class LimbVec {
    public:
        static constexpr usize kInlineCap = 2;

        LimbVec() noexcept = default;
        explicit LimbVec(Allocator* alloc) noexcept : m_alloc(alloc) {}

        ~LimbVec() noexcept {
            if (!is_inline()) {
                alloc_ptr()->free_array(m_heap, as<usize>(m_cap));
            }
        }

        struct ExactAllocTag {};

        LimbVec(const LimbVec& o, Allocator* exact_alloc, ExactAllocTag)
            : m_alloc(exact_alloc), m_size(o.m_size) {
            if (o.m_size <= kInlineCap) {
                m_cap = as<u32>(kInlineCap);
                for (u32 i = 0; i < o.m_size; ++i) m_inline[i] = o.data()[i];
            } else {
                m_cap = o.m_size;
                m_heap = alloc_ptr()->alloc_array<u64>(as<usize>(m_cap));
                for (u32 i = 0; i < o.m_size; ++i) m_heap[i] = o.m_heap[i];
            }
        }

        LimbVec(const LimbVec& o, Allocator* alloc = nullptr)
            : LimbVec(o, alloc ? alloc : o.m_alloc, ExactAllocTag{}) {}

        LimbVec(LimbVec&& o) noexcept
            : m_alloc(o.m_alloc), m_size(o.m_size), m_cap(o.m_cap) {
            if (o.is_inline()) {
                for (u32 i = 0; i < o.m_size; ++i) m_inline[i] = o.m_inline[i];
            } else {
                m_heap = o.m_heap;
                o.m_heap = nullptr;
                o.m_cap = as<u32>(kInlineCap);
            }
            o.m_size = 0;
        }

        LimbVec& operator=(const LimbVec& o) {
            if (this == &o) return *this;
            if (o.m_size <= m_cap) {
                u64* dst = data();
                const u64* src = o.data();
                for (u32 i = 0; i < o.m_size; ++i) dst[i] = src[i];
                m_size = o.m_size;
                return *this;
            }
            u64* fresh = alloc_ptr()->alloc_array<u64>(as<usize>(o.m_size));
            const u64* src = o.data();
            for (u32 i = 0; i < o.m_size; ++i) fresh[i] = src[i];
            if (!is_inline()) {
                alloc_ptr()->free_array(m_heap, as<usize>(m_cap));
            }
            m_heap = fresh;
            m_size = o.m_size;
            m_cap = o.m_size;
            return *this;
        }

        LimbVec& operator=(LimbVec&& o) noexcept {
            if (this == &o) return *this;
            if (!is_inline()) {
                alloc_ptr()->free_array(m_heap, as<usize>(m_cap));
            }
            m_alloc = o.m_alloc;
            m_size = o.m_size;
            m_cap = o.m_cap;
            m_heap = nullptr;
            if (o.is_inline()) {
                for (u32 i = 0; i < o.m_size; ++i) m_inline[i] = o.m_inline[i];
            } else {
                m_heap = o.m_heap;
                o.m_heap = nullptr;
                o.m_cap = as<u32>(kInlineCap);
            }
            o.m_size = 0;
            return *this;
        }

        [[nodiscard]] Allocator* allocator() const noexcept { return m_alloc; }
        [[nodiscard]] bool is_inline() const noexcept { return m_cap <= kInlineCap; }
        [[nodiscard]] bool empty() const noexcept { return m_size == 0; }
        [[nodiscard]] usize size() const noexcept { return m_size; }

        [[nodiscard]] u64* data() noexcept { return is_inline() ? m_inline.data() : m_heap; }
        [[nodiscard]] const u64* data() const noexcept {
            return is_inline() ? m_inline.data() : m_heap;
        }

        [[nodiscard]] u64& operator[](usize i) noexcept {
            KEEL_BOUNDS_ASSERT(i < m_size);
            return data()[i];
        }
        [[nodiscard]] const u64& operator[](usize i) const noexcept {
            KEEL_BOUNDS_ASSERT(i < m_size);
            return data()[i];
        }

        [[nodiscard]] u64& back() noexcept {
            KEEL_BOUNDS_ASSERT(m_size > 0);
            return data()[m_size - 1];
        }
        [[nodiscard]] const u64& back() const noexcept {
            KEEL_BOUNDS_ASSERT(m_size > 0);
            return data()[m_size - 1];
        }

        [[nodiscard]] const u64* begin() const noexcept { return data(); }
        [[nodiscard]] const u64* end() const noexcept { return data() + m_size; }

        void clear() noexcept { m_size = 0; }

        void pop_back() noexcept {
            KEEL_BOUNDS_ASSERT(m_size > 0);
            --m_size;
        }

        void reserve(usize new_cap) {
            if (new_cap <= m_cap) return;
            KEEL_ASSERT(new_cap <= Limits<u32>::kMax);
            const usize doubled = as<usize>(m_cap) * 2;
            const usize chosen = new_cap > doubled ? new_cap : doubled;
            const u32 target =
                as<u32>(chosen > Limits<u32>::kMax ? as<usize>(Limits<u32>::kMax) : chosen);
            u64* fresh = alloc_ptr()->alloc_array<u64>(as<usize>(target));
            const u64* src = data();
            for (u32 i = 0; i < m_size; ++i) fresh[i] = src[i];
            if (!is_inline()) {
                alloc_ptr()->free_array(m_heap, as<usize>(m_cap));
            }
            m_heap = fresh;
            m_cap = target;
        }

        void push_back(u64 v) {
            if (m_size == m_cap) reserve(as<usize>(m_cap) * 2);
            data()[m_size++] = v;
        }

        void assign(usize count, u64 v) {
            if (count > m_cap) reserve(count);
            u64* dst = data();
            for (usize i = 0; i < count; ++i) dst[i] = v;
            m_size = as<u32>(count);
        }

        void resize(usize count, u64 v = 0) {
            if (count > m_cap) reserve(count);
            u64* dst = data();
            for (usize i = m_size; i < count; ++i) dst[i] = v;
            m_size = as<u32>(count);
        }

        [[nodiscard]] bool operator==(const LimbVec& o) const noexcept {
            if (m_size != o.m_size) return false;
            const u64* a = data();
            const u64* b = o.data();
            for (u32 i = 0; i < m_size; ++i) {
                if (a[i] != b[i]) return false;
            }
            return true;
        }

    private:
        [[nodiscard]] Allocator* alloc_ptr() const noexcept {
            return m_alloc ? m_alloc : default_allocator();
        }

        StaticArray<u64, kInlineCap> m_inline{};
        u64* m_heap = nullptr;
        Allocator* m_alloc = nullptr;
        u32 m_size = 0;
        u32 m_cap = as<u32>(kInlineCap);
    };

    void normalize() noexcept;
    [[nodiscard]] i32 compare_magnitude(const BigInt& o) const noexcept;
    [[nodiscard]] static BigInt add_magnitude(const BigInt& a, const BigInt& b, Allocator* alloc);
    [[nodiscard]] static BigInt sub_magnitude(const BigInt& a, const BigInt& b,
                                              Allocator* alloc); // |a| >= |b|
    [[nodiscard]] static BigInt mul_magnitude(const BigInt& a, const BigInt& b, Allocator* alloc);
    [[nodiscard]] static BigInt slice_limbs(const BigInt& a, usize start, usize count,
                                            Allocator* alloc);
    static void div_mod_unchecked(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r);
    [[nodiscard]] static u32 div_mod_u32_mag(const BigInt& a, u32 d, BigInt& q);
    [[nodiscard]] static u32 mod_u32_mag(const BigInt& a, u32 d) noexcept;
    [[nodiscard]] static BigInt bitwise_op(const BigInt& a, const BigInt& b, i32 kind);

    LimbVec m_limbs;
    bool m_negative = false;
};

[[nodiscard]] BigInt operator+(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator-(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator*(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator/(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator%(const BigInt& a, const BigInt& b);

[[nodiscard]] BigInt operator&(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator|(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt operator^(const BigInt& a, const BigInt& b);

[[nodiscard]] bool operator==(const BigInt& a, const BigInt& b) noexcept;
[[nodiscard]] bool operator!=(const BigInt& a, const BigInt& b) noexcept;
[[nodiscard]] bool operator<(const BigInt& a, const BigInt& b) noexcept;
[[nodiscard]] bool operator<=(const BigInt& a, const BigInt& b) noexcept;
[[nodiscard]] bool operator>(const BigInt& a, const BigInt& b) noexcept;
[[nodiscard]] bool operator>=(const BigInt& a, const BigInt& b) noexcept;

struct DivModResult {
    BigInt q;
    BigInt r;
};

struct GcdExtResult {
    BigInt g;
    BigInt x;
    BigInt y;
};

struct PrimeFactor {
    BigInt prime;
    i32 exponent = 0;

    [[nodiscard]] bool operator==(const PrimeFactor& o) const noexcept {
        return prime == o.prime && exponent == o.exponent;
    }
    [[nodiscard]] bool operator!=(const PrimeFactor& o) const noexcept { return !(*this == o); }
};

} // namespace keel::bignum
