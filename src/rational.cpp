#include "keel/rational.h"

#include "keel/arena.h"
#include "keel/core.h"
#include "keel/math.h"

namespace keel::bignum {

namespace {

constexpr i64 kMaxDecimalExponent = 100000;

} // namespace

Result<Rational> Rational::from_f64_bits(f64 v, Allocator* alloc) {
    if (!keel::is_finite(v)) return ErrorCode::InvalidArgument;
    i32 e = 0;
    const f64 f = keel::frexp(v, &e); // v == f * 2^e, f in [0.5, 1)
    const i64 m = as<i64>(f * 9007199254740992.0);
    if (m == 0) return Rational(alloc); // +-0.0
    const i32 shift = e - 53;
    ArenaTemp scratch = get_scratch(alloc);
    Allocator* salloc = scratch.allocator();
    if (shift >= 0) {
        Rational tmp(BigInt(m, salloc) << as<usize>(shift), BigInt(i64{1}, salloc));
        return tmp.clone_to(alloc);
    }
    Rational tmp(BigInt(m, salloc), BigInt(i64{1}, salloc) << as<usize>(-shift));
    return tmp.clone_to(alloc);
}

f64 Rational::to_f64() const {
    if (m_num.is_zero()) return 0.0;
    if (m_den == BigInt(i64{1})) return m_num.to_f64();

    const usize bn = m_num.bit_length();
    const usize bd = m_den.bit_length();
    if (bn <= 53 && bd <= 53) {
        const f64 v = as<f64>(m_num.low_limb()) / as<f64>(m_den.low_limb());
        return m_num.is_negative() ? -v : v;
    }

    if (bn > bd + 1025) {
        return m_num.is_negative() ? -Limits<f64>::infinity() : Limits<f64>::infinity();
    }
    if (bd > bn + 1076) {
        return m_num.is_negative() ? -0.0 : 0.0;
    }

    ArenaTemp scratch = get_scratch(allocator());
    Allocator* salloc = scratch.allocator();

    const BigInt n_abs = m_num.abs().clone(salloc);
    const BigInt& d_val = m_den;

    i32 e = as<i32>(bn) - as<i32>(bd);
    if (e >= 0) {
        if (n_abs < (d_val << as<usize>(e))) --e;
    } else {
        if ((n_abs << as<usize>(-e)) < d_val) --e;
    }

    if (e >= 1024) {
        return m_num.is_negative() ? -Limits<f64>::infinity() : Limits<f64>::infinity();
    }
    if (e < -1075) {
        return m_num.is_negative() ? -0.0 : 0.0;
    }

    const i32 lsb_exp = (e >= -1022) ? (e - 52) : -1074;
    const BigInt ns = (lsb_exp < 0) ? (n_abs << as<usize>(-lsb_exp)) : n_abs;
    const BigInt ds = (lsb_exp > 0) ? (d_val.clone(salloc) << as<usize>(lsb_exp)) : d_val;

    DivModResult dm = BigInt::div_mod(ns, ds, salloc).value();
    u64 mant = dm.q.low_limb();

    const BigInt two_r = dm.r << 1;
    if (two_r > ds || (two_r == ds && (mant & 1ULL) != 0ULL)) {
        ++mant;
    }

    const f64 scaled = keel::ldexp(as<f64>(mant), lsb_exp);
    return m_num.is_negative() ? -scaled : scaled;
}

Rational::Rational(i64 v, Allocator* alloc) noexcept : m_num(v, alloc), m_den(i64{1}, alloc) {}

Rational::Rational(u64 v, Allocator* alloc) noexcept : m_num(v, alloc), m_den(i64{1}, alloc) {}

Rational::Rational(BigInt p, BigInt q) : m_num(keel::move(p)), m_den(keel::move(q)) {
    canonicalize();
}

Result<Rational> Rational::make(BigInt p, BigInt q) {
    if (q.is_zero()) return ErrorCode::Singular;
    return Rational(keel::move(p), keel::move(q));
}

Rational Rational::clone(Allocator* alloc) const {
    return clone_to(alloc ? alloc : allocator());
}

Rational Rational::clone_to(Allocator* exact_alloc) const {
    Rational out(exact_alloc);
    out.m_num = m_num.clone_to(exact_alloc);
    out.m_den = m_den.clone_to(exact_alloc);
    return out;
}

void Rational::canonicalize() {
    KEEL_ASSERT(!m_den.is_zero());
    Allocator* alloc = m_num.allocator() ? m_num.allocator() : m_den.allocator();
    if (m_num.is_zero()) {
        m_den = BigInt(i64{1}, alloc);
        return;
    }
    if (m_den.is_negative()) {
        m_num = -m_num;
        m_den = -m_den;
    }
    const BigInt g = BigInt::gcd(m_num, m_den);
    if (g > BigInt(i64{1})) {
        m_num = m_num / g;
        m_den = m_den / g;
    }
}

BigInt Rational::trunc() const {
    if (is_integer()) return m_num;
    return m_num / m_den;
}

BigInt Rational::floor() const {
    if (is_integer()) return m_num;
    DivModResult dm = BigInt::div_mod(m_num, m_den, allocator()).value();
    if (dm.r.is_negative()) {
        dm.q -= BigInt(i64{1}, allocator());
    }
    return dm.q;
}

BigInt Rational::ceil() const {
    if (is_integer()) return m_num;
    DivModResult dm = BigInt::div_mod(m_num, m_den, allocator()).value();
    if (!dm.r.is_zero() && !dm.r.is_negative()) {
        dm.q += BigInt(i64{1}, allocator());
    }
    return dm.q;
}

Result<Rational> Rational::inv() const {
    if (m_num.is_zero()) return ErrorCode::Singular;
    Rational out(allocator());
    if (m_num.is_negative()) {
        out.m_num = -m_den;
        out.m_den = -m_num;
    } else {
        out.m_num = m_den;
        out.m_den = m_num;
    }
    return out;
}

Rational Rational::operator-() const {
    Rational out(allocator());
    out.m_num = -m_num;
    out.m_den = m_den;
    return out;
}

Rational Rational::abs() const {
    Rational out = *this;
    out.m_num = m_num.abs();
    return out;
}

Rational operator+(const Rational& a, const Rational& b) {
    return Rational(a.num() * b.den() + b.num() * a.den(), a.den() * b.den());
}

Rational operator-(const Rational& a, const Rational& b) {
    return Rational(a.num() * b.den() - b.num() * a.den(), a.den() * b.den());
}

Rational operator*(const Rational& a, const Rational& b) {
    return Rational(a.num() * b.num(), a.den() * b.den());
}

Rational operator/(const Rational& a, const Rational& b) {
    KEEL_ASSERT(!b.is_zero());
    return Rational(a.num() * b.den(), a.den() * b.num());
}

bool operator==(const Rational& a, const Rational& b) noexcept {
    return a.num() == b.num() && a.den() == b.den();
}

bool operator!=(const Rational& a, const Rational& b) noexcept { return !(a == b); }

bool operator<(const Rational& a, const Rational& b) {
    return a.num() * b.den() < b.num() * a.den();
}

bool operator<=(const Rational& a, const Rational& b) { return !(b < a); }

bool operator>(const Rational& a, const Rational& b) { return b < a; }

bool operator>=(const Rational& a, const Rational& b) { return !(a < b); }

Rational Rational::pow_u64(const Rational& base, u64 exp, Allocator* alloc) {
    Allocator* out_alloc = alloc ? alloc : base.allocator();
    if (exp == 0ULL) return Rational(i64{1}, out_alloc);
    if (base.is_zero()) return Rational(out_alloc);
    Rational out(out_alloc);
    out.m_num = BigInt::pow_u64(base.m_num, exp, out_alloc);
    out.m_den = BigInt::pow_u64(base.m_den, exp, out_alloc);
    return out;
}

Result<Rational> Rational::pow_i64(const Rational& base, i64 exp, Allocator* alloc) {
    Allocator* out_alloc = alloc ? alloc : base.allocator();
    if (exp == 0) return Rational(i64{1}, out_alloc);
    if (exp > 0) return pow_u64(base, as<u64>(exp), out_alloc);
    KEEL_TRY_ASSIGN(Rational recip, base.inv());
    const u64 uexp = ~as<u64>(exp) + 1ULL;
    return pow_u64(recip, uexp, out_alloc);
}

u64 Rational::hash_bits() const noexcept {
    return (num().hash_bits() * 0x9E3779B97F4A7C15ULL) ^
           (den().hash_bits() + 0x165667B19E3779F9ULL);
}

bool Rational::fits_i64() const noexcept { return to_i64().is_ok(); }

Result<i64> Rational::to_i64() const noexcept {
    if (!is_integer()) return ErrorCode::InvalidArgument;
    return num().to_i64();
}

String Rational::to_string(Allocator* alloc) const {
    Allocator* out_alloc = alloc ? alloc : allocator();
    if (is_integer()) return num().to_string(out_alloc);
    ArenaTemp scratch = get_scratch(out_alloc);
    String out = num().to_string(out_alloc);
    out.push_back('/');
    out.append(den().to_string(scratch.allocator()));
    return out;
}

Result<Rational> Rational::parse(StringRef s, Allocator* alloc) {
    const usize slash = s.find('/');
    if (slash == kInvalidIndex) {
        KEEL_TRY_ASSIGN(BigInt v, BigInt::parse(s, alloc));
        return Rational(keel::move(v), BigInt(i64{1}, alloc));
    }
    ArenaTemp scratch = get_scratch(alloc);
    Allocator* salloc = scratch.allocator();
    KEEL_TRY_ASSIGN(BigInt p, BigInt::parse(s.substr(0, slash), salloc));
    KEEL_TRY_ASSIGN(BigInt q, BigInt::parse(s.substr(slash + 1), salloc));
    if (q.is_negative()) return ErrorCode::InvalidArgument;
    if (q.is_zero()) return ErrorCode::Singular;
    Rational tmp(keel::move(p), keel::move(q));
    return tmp.clone_to(alloc);
}

Result<Rational> Rational::parse_decimal(StringRef s, Allocator* alloc) {
    if (s.empty()) return ErrorCode::InvalidArgument;

    usize i = 0;
    bool negative = false;
    if (s[i] == '+' || s[i] == '-') {
        negative = (s[i] == '-');
        ++i;
    }
    if (i >= s.size()) return ErrorCode::InvalidArgument;

    ArenaTemp scratch = get_scratch(alloc);
    Allocator* salloc = scratch.allocator();
    String digits(salloc);
    digits.reserve(s.size());
    bool saw_dot = false;
    usize frac_digits = 0;

    while (i < s.size()) {
        const char ch = s[i];
        if (ch >= '0' && ch <= '9') {
            digits.push_back(ch);
            if (saw_dot) ++frac_digits;
            ++i;
        } else if (ch == '.' && !saw_dot) {
            saw_dot = true;
            ++i;
        } else {
            break;
        }
    }
    if (digits.empty()) return ErrorCode::InvalidArgument;

    i64 exp10 = 0;
    if (i < s.size()) {
        if (s[i] != 'e' && s[i] != 'E') return ErrorCode::InvalidArgument;
        ++i;
        bool exp_neg = false;
        if (i < s.size() && (s[i] == '+' || s[i] == '-')) {
            exp_neg = (s[i] == '-');
            ++i;
        }
        if (i >= s.size()) return ErrorCode::InvalidArgument;
        while (i < s.size()) {
            const char ch = s[i];
            if (ch < '0' || ch > '9') return ErrorCode::InvalidArgument;
            exp10 = exp10 * 10 + as<i64>(ch - '0');
            if (exp10 > kMaxDecimalExponent) return ErrorCode::Overflow;
            ++i;
        }
        if (exp_neg) exp10 = -exp10;
    }

    KEEL_TRY_ASSIGN(BigInt mant, BigInt::parse(digits, salloc));
    if (mant.is_zero()) return Rational(alloc);

    if (frac_digits > as<usize>(kMaxDecimalExponent)) return ErrorCode::Overflow;
    const i64 total_exp = exp10 - as<i64>(frac_digits);
    if (total_exp > kMaxDecimalExponent || total_exp < -kMaxDecimalExponent) {
        return ErrorCode::Overflow;
    }

    if (negative) mant = -mant;
    if (total_exp >= 0) {
        Rational tmp(
            mant * BigInt::pow_u64(BigInt(i64{10}, salloc), as<u64>(total_exp), salloc),
            BigInt(i64{1}, salloc));
        return tmp.clone_to(alloc);
    }
    Rational tmp(keel::move(mant),
                 BigInt::pow_u64(BigInt(i64{10}, salloc), as<u64>(-total_exp), salloc));
    return tmp.clone_to(alloc);
}

} // namespace keel::bignum
