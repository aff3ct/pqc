#include "Tools/MLKEM/q_ml_kem.hpp"
#include <cstring>
#include <stdexcept>

namespace QU4SAR {

namespace {

constexpr int32_t MLKEM_QINV = -3327;
constexpr int32_t MLKEM_F = 1441;

constexpr int16_t zetas[128] = {
    -1044, -758, -359, -1517, 1493, 1422, 287, 202,
    -171, 622, 1577, 182, 962, -1202, -1474, 1468,
    573, -1325, 264, 383, -829, 1458, -1602, -130,
    -681, 1017, 732, 608, -1542, 411, -205, -1571,
    1223, 652, -552, 1015, -1293, 1491, -282, -1544,
    516, -8, -320, -666, -1618, -1162, 126, 1469,
    -853, -90, -271, 830, 107, -1421, -247, -951,
    -398, 961, -1508, -725, 448, -1065, 677, -1275,
    -1103, 430, 555, 843, -1251, 871, 1550, 105,
    422, 587, 177, -235, -291, -460, 1574, 1653,
    -246, 778, 1159, -147, -777, 1483, -602, 1119,
    -1590, 644, -872, 349, 418, 329, -156, -75,
    817, 1097, 603, 610, 1322, -1285, -1465, 384,
    -1215, -136, 1218, -1335, -874, 220, -1187, -1659,
    -1185, -1530, -1278, 794, -1510, -854, -870, 478,
    -108, -308, 996, 991, 958, -1460, 1522, 1628
};

constexpr unsigned rho_offset[25] = {
    0, 1, 62, 28, 27,
    36, 44, 6, 55, 20,
    3, 10, 43, 25, 39,
    41, 45, 15, 21, 8,
    18, 2, 61, 56, 14
};

constexpr uint64_t round_constants[24] = {
    0x0000000000000001ULL, 0x0000000000008082ULL,
    0x800000000000808aULL, 0x8000000080008000ULL,
    0x000000000000808bULL, 0x0000000080000001ULL,
    0x8000000080008081ULL, 0x8000000000008009ULL,
    0x000000000000008aULL, 0x0000000000000088ULL,
    0x0000000080008009ULL, 0x000000008000000aULL,
    0x000000008000808bULL, 0x800000000000008bULL,
    0x8000000000008089ULL, 0x8000000000008003ULL,
    0x8000000000008002ULL, 0x8000000000000080ULL,
    0x000000000000800aULL, 0x800000008000000aULL,
    0x8000000080008081ULL, 0x8000000000008080ULL,
    0x0000000080000001ULL, 0x8000000080008008ULL
};

// floor(2^32 / q). For x <= 2^30, this reciprocal gives a quotient
// that is either exact or one too small; one masked correction makes it exact.
constexpr uint32_t Q_RECIPROCAL_32 = 1290167U;
constexpr uint32_t Q_U32 = 3329U;

inline uint32_t quotient_q_u32(uint32_t x) noexcept {
    const uint64_t qhat =
        (static_cast<uint64_t>(x) * Q_RECIPROCAL_32) >> 32;
    const uint32_t remainder =
        x - static_cast<uint32_t>(qhat * Q_U32);
    // remainder is in [0, 2q-1]. The high bit of the unsigned subtraction
    // is set exactly when remainder < q.
    const uint32_t correction = 1U ^ ((remainder - Q_U32) >> 31);
    return static_cast<uint32_t>(qhat) + correction;
}

inline uint32_t reduce_q_u32(uint32_t x) noexcept {
    const uint32_t qhat = quotient_q_u32(x);
    return x - qhat * Q_U32;
}

inline int32_t reduce_q_signed_i64(int64_t x) noexcept {
    // poly_coeff_mul multiplies two int16_t values, hence |x| <= 2^30.
    // Convert to magnitude without a conditional branch.
    const uint64_t ux = static_cast<uint64_t>(x);
    const uint32_t negative = static_cast<uint32_t>(ux >> 63);
    const uint64_t sign_mask = 0ULL - static_cast<uint64_t>(negative);
    const uint32_t magnitude =
        static_cast<uint32_t>((ux ^ sign_mask) + negative);
    const uint32_t remainder = reduce_q_u32(magnitude);
    const int32_t sign = 1 - 2 * static_cast<int32_t>(negative);
    return static_cast<int32_t>(remainder) * sign;
}

inline uint32_t rounded_div_q_u32(uint32_t numerator) noexcept {
    // Input is already numerator + q/2; return floor(input / q).
    return quotient_q_u32(numerator);
}

inline uint64_t rotate_left(uint64_t value, unsigned shift) noexcept {
    // Reduce the count to [0, 63]. For shift == 0 both shifts are by zero,
    // so the expression is defined and does not need a conditional branch.
    shift &= 63U;
    return (value << shift) | (value >> ((64U - shift) & 63U));
}

inline void xor_bytes(uint8_t *state, const uint8_t *data, size_t len) noexcept {
    for (size_t i = 0; i < len; ++i) {
        state[i] ^= data[i];
    }
}

} // namespace

namespace {
int16_t csubq(int16_t x) noexcept;
using Poly = std::vector<int16_t>;
Poly poly_coeff_mul(const Poly& a, const Poly& b);
std::vector<Poly> uniform_matrix(const std::vector<uint8_t>& rho);
std::vector<Poly> poly_vector_uniform(
    const std::vector<uint8_t>& seed, size_t count, uint8_t nonce_start = 0);
Poly poly_from_message(const std::vector<uint8_t>& msg);
std::vector<uint8_t> poly_to_message(const Poly& p);
std::vector<uint8_t> encode_poly(const Poly& p, unsigned bits);
Poly decode_poly(const std::vector<uint8_t>& in, unsigned bits);
Poly cbd2(const std::vector<uint8_t>& prf);
Poly cbd2(const std::vector<uint8_t>& prf, size_t);
std::vector<uint8_t> concat(const std::vector<uint8_t>& a,
                            const std::vector<uint8_t>& b);
bool validate_encapsulation_key_encoding(const std::vector<uint8_t>& ek);
bool constant_time_equal(const std::vector<uint8_t>& a,
                         const std::vector<uint8_t>& b) noexcept;
Poly matrix_vector_product(
    const std::vector<Poly>& matrix,
    const std::vector<Poly>& vec, unsigned row);
Poly dot_product(const std::vector<Poly>& a,
                 const std::vector<Poly>& b);
}

QMLKEM::Polynomial QMLKEM::poly_add(const Polynomial& a, const Polynomial& b) {
    if (a.size() != 256 || b.size() != 256) {
        throw std::invalid_argument("ML-KEM polynomial must contain 256 coefficients");
    }
    Polynomial r(256);
    for (unsigned i = 0; i < 256; ++i) {
        r[i] = csubq(static_cast<int16_t>(a[i] + b[i]));
    }
    return r;
}

QMLKEM::Polynomial QMLKEM::poly_sub(const Polynomial& a, const Polynomial& b) {
    if (a.size() != 256 || b.size() != 256) {
        throw std::invalid_argument("ML-KEM polynomial must contain 256 coefficients");
    }
    Polynomial r(256);
    for (unsigned i = 0; i < 256; ++i) {
        r[i] = csubq(static_cast<int16_t>(a[i] - b[i]));
    }
    return r;
}

QMLKEM::Polynomial QMLKEM::poly_mul(const Polynomial& a, const Polynomial& b) {
    if (a.size() != 256 || b.size() != 256) {
        throw std::invalid_argument("ML-KEM polynomial must contain 256 coefficients");
    }
    return poly_coeff_mul(a, b);
}

QMLKEM::Polynomial QMLKEM::poly_reduce(const Polynomial& a) {
    Polynomial r = a;
    for (unsigned i = 0; i < r.size(); ++i) {
        r[i] = csubq(static_cast<int16_t>(r[i]));
    }
    return r;
}

std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
QMLKEM::indcpa_keygen(const std::vector<uint8_t>& coins) {
    if (coins.size() != 64) {
        throw std::invalid_argument("IND-CPA key generation requires 64 random bytes");
    }
    std::vector<uint8_t> rho(coins.begin(), coins.begin() + 32);
    std::vector<uint8_t> sigma(coins.begin() + 32, coins.end());
    // SampleNTT produces A in the NTT representation prescribed by FIPS 203.
    // The existing QU4SAR schoolbook polynomial multiplier operates in the
    // coefficient domain, so convert each public matrix polynomial before use.
    std::vector<Poly> a = uniform_matrix(rho);
    for (Poly& aij : a) {
        QMLKEM::invntt(aij);
        // invntt() follows the Kyber invntt_tomont convention and returns
        // coefficients multiplied by Montgomery R. Convert back to the
        // ordinary coefficient domain before the schoolbook product.
        for (int16_t& c : aij) {
            c = QMLKEM::montgomery_reduce(static_cast<int32_t>(c));
            c = csubq(c);
        }
    }

    std::vector<Poly> s = poly_vector_uniform(sigma, 3, 0);
    std::vector<Poly> e = poly_vector_uniform(sigma, 3, 3);

    std::vector<Poly> t(3);
    for (unsigned i = 0; i < 3; ++i) {
        t[i] = matrix_vector_product(a, s, i);
        t[i] = poly_add(t[i], e[i]);
    }

    std::vector<uint8_t> pk;
    for (const Poly& p : t) {
        // The serialized encapsulation key contains t_hat, not t in the
        // coefficient domain.
        Poly t_hat = p;
        // The schoolbook path keeps coefficients in [0,q). The forward NTT
        // butterflies use bounded int16_t intermediates, so recenter each
        // coefficient to the equivalent representative in [-(q-1)/2,(q-1)/2]
        // before transforming. This is a pure modular representation change.
        for (int16_t& c : t_hat) {
            const uint16_t x = static_cast<uint16_t>(c);
            const uint16_t mask = static_cast<uint16_t>(
                0U - static_cast<uint32_t>(x > (QMLKEM::MLKEM_Q / 2)));
            c = static_cast<int16_t>(
                static_cast<int32_t>(x) -
                (static_cast<int32_t>(QMLKEM::MLKEM_Q) &
                 -static_cast<int32_t>(mask & 1U)));
        }
        QMLKEM::ntt(t_hat);
        Poly normalized(256);
        for (unsigned j = 0; j < 256; ++j) {
            normalized[j] = csubq(t_hat[j]);
        }
        std::vector<uint8_t> packed = encode_poly(normalized, 12);
        pk.insert(pk.end(), packed.begin(), packed.end());
    }
    pk.insert(pk.end(), rho.begin(), rho.end());

    std::vector<uint8_t> sk;
    for (const Poly& p : s) {
        // FIPS 203 stores the PKE secret vector in NTT representation.
        Poly s_hat = p;
        QMLKEM::ntt(s_hat);
        Poly normalized(256);
        for (unsigned j = 0; j < 256; ++j) {
            normalized[j] = csubq(s_hat[j]);
        }
        std::vector<uint8_t> packed = encode_poly(normalized, 12);
        sk.insert(sk.end(), packed.begin(), packed.end());
    }
    return {pk, sk};
}

std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
QMLKEM::indcpa_encrypt(const std::vector<uint8_t>& public_key,
                       const std::vector<uint8_t>& message,
                       const std::vector<uint8_t>& coins) {
    if (public_key.size() != 1184 || message.size() != 32 || coins.size() != 32) {
        throw std::invalid_argument("Invalid IND-CPA encryption input sizes");
    }
    std::vector<uint8_t> rho(public_key.begin() + 1152, public_key.end());
    std::vector<Poly> a = uniform_matrix(rho);
    // Convert public SampleNTT outputs to coefficient representation for the
    // existing schoolbook ring multiplication.
    for (Poly& aij : a) {
        QMLKEM::invntt(aij);
        // invntt() follows the Kyber invntt_tomont convention and returns
        // coefficients multiplied by Montgomery R. Convert back to the
        // ordinary coefficient domain before the schoolbook product.
        for (int16_t& c : aij) {
            c = QMLKEM::montgomery_reduce(static_cast<int32_t>(c));
            c = csubq(c);
        }
    }

    std::vector<uint8_t> nonce_coins = coins;
    std::vector<Poly> r = poly_vector_uniform(nonce_coins, 3, 0);
    std::vector<Poly> e1 = poly_vector_uniform(nonce_coins, 3, 3);
    std::vector<uint8_t> noise_seed = concat(nonce_coins, std::vector<uint8_t>{6});
    std::vector<uint8_t> stream = shake256(noise_seed, 128);
    Poly e2 = cbd2(stream);

    std::vector<Poly> u(3);
    for (unsigned i = 0; i < 3; ++i) {
        u[i] = dot_product(std::vector<Poly>{
            a[i], a[i + 3], a[i + 6]
        }, r);
        u[i] = poly_add(u[i], e1[i]);
    }

    std::vector<Poly> t(3);
    for (unsigned i = 0; i < 3; ++i) {
        std::vector<uint8_t> bytes(public_key.begin() + 384 * i,
                                   public_key.begin() + 384 * (i + 1));
        t[i] = decode_poly(bytes, 12);
        // The public key stores t_hat. Convert to coefficient representation
        // before using QU4SAR's coefficient-domain polynomial multiplier.
        QMLKEM::invntt(t[i]);
        for (int16_t& c : t[i]) {
            c = QMLKEM::montgomery_reduce(static_cast<int32_t>(c));
            c = csubq(c);
        }
    }
    Poly v = poly_add(dot_product(t, r), e2);
    Poly message_poly = poly_from_message(message);
    v = poly_add(v, message_poly);

    std::vector<uint8_t> ciphertext;
    for (unsigned i = 0; i < 3; ++i) {
        for (int16_t& c : u[i]) {
            const uint32_t numerator =
                (static_cast<uint32_t>(c) << 10) + (Q_U32 / 2U);
            c = static_cast<int16_t>(rounded_div_q_u32(numerator) & 1023U);
        }
        std::vector<uint8_t> packed = encode_poly(u[i], 10);
        ciphertext.insert(ciphertext.end(), packed.begin(), packed.end());
    }
    for (int16_t& c : v) {
        const uint32_t numerator =
            (static_cast<uint32_t>(c) << 4) + (Q_U32 / 2U);
        c = static_cast<int16_t>(rounded_div_q_u32(numerator) & 15U);
    }
    std::vector<uint8_t> vp = encode_poly(v, 4);
    ciphertext.insert(ciphertext.end(), vp.begin(), vp.end());
    return {ciphertext, {}};
}

std::vector<uint8_t>
QMLKEM::indcpa_decrypt(const std::vector<uint8_t>& secret_key,
                       const std::vector<uint8_t>& ciphertext) {
    if (secret_key.size() != 1152 || ciphertext.size() != 1088) {
        throw std::invalid_argument("Invalid IND-CPA decryption input sizes");
    }
    std::vector<Poly> s(3);
    for (unsigned i = 0; i < 3; ++i) {
        std::vector<uint8_t> bytes(secret_key.begin() + 384 * i,
                                   secret_key.begin() + 384 * (i + 1));
        s[i] = decode_poly(bytes, 12);
        // The decapsulation key stores s_hat; decryption below uses the
        // coefficient-domain schoolbook multiplier.
        QMLKEM::invntt(s[i]);
        for (int16_t& c : s[i]) {
            c = QMLKEM::montgomery_reduce(static_cast<int32_t>(c));
            c = csubq(c);
        }
    }
    Poly v = decode_poly(
        std::vector<uint8_t>(ciphertext.begin() + 960, ciphertext.end()), 4);
    for (int16_t& c : v) {
        c = static_cast<int16_t>(
            (static_cast<int32_t>(c) * 3329 + 8) >> 4);
    }
    Poly dot(256);
    for (unsigned i = 0; i < 3; ++i) {
        std::vector<uint8_t> bytes(ciphertext.begin() + 320 * i,
                                   ciphertext.begin() + 320 * (i + 1));
        Poly u = decode_poly(bytes, 10);
        for (int16_t& c : u) {
            c = static_cast<int16_t>(
                (static_cast<int32_t>(c) * 3329 + 512) >> 10);
        }
        Poly m = poly_coeff_mul(s[i], u);
        dot = poly_add(dot, m);
    }
    Poly mp = poly_sub(v, dot);
    return poly_to_message(mp);
}

std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
QMLKEM::keygen(const std::vector<uint8_t>& coins) {
    // FIPS 203 ML-KEM.KeyGen_internal for ML-KEM-768:
    // coins = d || z, with independent 32-byte values.
    if (coins.size() != 64) {
        throw std::invalid_argument("ML-KEM-768 key generation requires d||z (64 bytes)");
    }

    std::vector<uint8_t> d_and_k(coins.begin(), coins.begin() + 32);
    d_and_k.push_back(3); // k = 3 for ML-KEM-768.
    std::vector<uint8_t> g = sha3_512(d_and_k);
    std::vector<uint8_t> rho(g.begin(), g.begin() + 32);
    std::vector<uint8_t> sigma(g.begin() + 32, g.end());
    std::vector<uint8_t> indcpa_coins = concat(rho, sigma);

    auto indcpa = indcpa_keygen(indcpa_coins);
    std::vector<uint8_t> pk = std::move(indcpa.first);
    std::vector<uint8_t> cpa_sk = std::move(indcpa.second);
    std::vector<uint8_t> h = sha3_256(pk);
    std::vector<uint8_t> z(coins.begin() + 32, coins.end());

    std::vector<uint8_t> sk;
    sk.reserve(2400);
    sk.insert(sk.end(), cpa_sk.begin(), cpa_sk.end());
    sk.insert(sk.end(), pk.begin(), pk.end());
    sk.insert(sk.end(), h.begin(), h.end());
    sk.insert(sk.end(), z.begin(), z.end());
    return {pk, sk};
}

std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
QMLKEM::encapsulate(const std::vector<uint8_t>& public_key,
                    const std::vector<uint8_t>& coins) {
    if (public_key.size() != 1184 || coins.size() != 32) {
        throw std::invalid_argument("Invalid ML-KEM encapsulation input sizes");
    }
    if (!validate_encapsulation_key_encoding(public_key)) {
        throw std::invalid_argument("ML-KEM-768 encapsulation key failed FIPS 203 modulus check");
    }
    std::vector<uint8_t> h = sha3_256(public_key);
    std::vector<uint8_t> g_in = concat(coins, h);
    std::vector<uint8_t> kr = sha3_512(g_in);
    std::vector<uint8_t> k(kr.begin(), kr.begin() + 32);
    std::vector<uint8_t> r(kr.begin() + 32, kr.end());
    std::pair<std::vector<uint8_t>, std::vector<uint8_t>> c =
        indcpa_encrypt(public_key, coins, r);
    return {c.first, k};
}

std::vector<uint8_t>
QMLKEM::decapsulate(const std::vector<uint8_t>& secret_key,
                    const std::vector<uint8_t>& ciphertext) {
    if (secret_key.size() != 2400 || ciphertext.size() != 1088) {
        throw std::invalid_argument("Invalid ML-KEM decapsulation input sizes");
    }
    std::vector<uint8_t> cpa_sk(secret_key.begin(), secret_key.begin() + 1152);
    std::vector<uint8_t> pk(secret_key.begin() + 1152,
                            secret_key.begin() + 2336);
    std::vector<uint8_t> h(secret_key.begin() + 2336,
                           secret_key.begin() + 2368);
    std::vector<uint8_t> z(secret_key.begin() + 2368,
                           secret_key.end());

    // FIPS 203 Section 7.3: verify H(ekPKE) against the value embedded in dk.
    const std::vector<uint8_t> computed_h = sha3_256(pk);
    // FIPS 203 Section 7.3: reject a decapsulation key that fails the
    // embedded H(ek) check. This is key-input validation, distinct from the
    // ciphertext-dependent implicit rejection check performed below.
    if (!constant_time_equal(computed_h, h)) {
        throw std::invalid_argument(
            "ML-KEM-768 decapsulation key failed FIPS 203 hash check");
    }

    std::vector<uint8_t> m = indcpa_decrypt(cpa_sk, ciphertext);
    std::vector<uint8_t> kr = sha3_512(concat(m, h));
    std::vector<uint8_t> r(kr.begin() + 32, kr.end());
    std::vector<uint8_t> expected = indcpa_encrypt(pk, m, r).first;

    // FIPS 203 implicit rejection: J(z || c) = SHAKE256(z || c, 32).
    // Ciphertext comparison and key selection are branchless. Do not replace
    // this with an if(diff == 0): the comparison is over attacker-controlled c
    // and a secret-dependent branch can expose the decapsulation result.
    uint8_t diff = 0;
    for (size_t i = 0; i < ciphertext.size(); ++i) {
        diff |= static_cast<uint8_t>(ciphertext[i] ^ expected[i]);
    }

    const uint32_t nonzero = static_cast<uint32_t>(diff);
    uint8_t good_mask = static_cast<uint8_t>(
        0U - static_cast<uint8_t>(((nonzero - 1U) >> 8) & 1U));
    std::vector<uint8_t> fallback = shake256(concat(z, ciphertext), 32);
    std::vector<uint8_t> selected(32);
    for (size_t i = 0; i < selected.size(); ++i) {
        selected[i] = static_cast<uint8_t>(
            (kr[i] & good_mask) | (fallback[i] & static_cast<uint8_t>(~good_mask)));
    }
    return selected;
}

int16_t QMLKEM::montgomery_reduce(int32_t value) noexcept {
    // Montgomery reduction needs only the low 16 bits of value * QINV.
    // Compute those bits in unsigned arithmetic to avoid signed-overflow UB.
    const uint16_t u_low = static_cast<uint16_t>(
        static_cast<uint32_t>(value) * static_cast<uint32_t>(MLKEM_QINV));
    const int32_t u = static_cast<int32_t>(u_low) -
        (static_cast<int32_t>(u_low & 0x8000U) << 1);

    const int32_t numerator =
        value - u * static_cast<int32_t>(QMLKEM::MLKEM_Q);

    // By construction numerator is exactly divisible by 2^16 and the
    // quotient is a signed 16-bit value. Extract the upper half and
    // reconstruct its signed value using arithmetic only (no IDIV).
    const uint32_t upper = static_cast<uint32_t>(numerator) >> 16;
    const int32_t quotient =
        static_cast<int32_t>(upper & 0x7fffU) -
        static_cast<int32_t>(upper & 0x8000U);
    return static_cast<int16_t>(quotient);
}

int16_t QMLKEM::barrett_reduce(int16_t value) noexcept {
    // Match the centered Barrett reduction used by the Kyber/ML-KEM NTT.
    constexpr int32_t v = 20159;
    const int32_t t =
        (v * static_cast<int32_t>(value) + (1 << 25)) >> 26;
    return static_cast<int16_t>(
        static_cast<int32_t>(value) - t * QMLKEM::MLKEM_Q);
}

int16_t QMLKEM::fqmul(int16_t a, int16_t b) noexcept {
    return montgomery_reduce(static_cast<int32_t>(a) * b);
}

void QMLKEM::ntt(int16_t *poly) noexcept {
    unsigned k = 1;
    for (unsigned len = 128; len >= 2; len >>= 1) {
        for (unsigned start = 0; start < MLKEM_N; start = start + len + len) {
            int16_t zeta = zetas[k++];
            for (unsigned j = start; j < start + len; ++j) {
                int16_t t = fqmul(zeta, poly[j + len]);
                poly[j + len] = static_cast<int16_t>(poly[j] - t);
                poly[j] = static_cast<int16_t>(poly[j] + t);
            }
        }
    }
}

void QMLKEM::invntt(int16_t *poly) noexcept {
    unsigned k = 127;
    for (unsigned len = 2; len <= 128; len <<= 1) {
        for (unsigned start = 0; start < MLKEM_N; start = start + len + len) {
            int16_t zeta = zetas[k--];
            for (unsigned j = start; j < start + len; ++j) {
                int16_t t = poly[j];
                poly[j] = barrett_reduce(static_cast<int16_t>(t + poly[j + len]));
                // Inverse NTT butterfly: r[j+len] <- r[j+len] - t.
                poly[j + len] = static_cast<int16_t>(poly[j + len] - t);
                poly[j + len] = fqmul(zeta, poly[j + len]);
            }
        }
    }
    for (unsigned i = 0; i < MLKEM_N; ++i) {
        poly[i] = fqmul(poly[i], MLKEM_F);
    }
}

void QMLKEM::ntt(std::vector<int16_t>& poly) {
    if (poly.size() != MLKEM_N) {
        throw std::invalid_argument("ML-KEM polynomial must contain 256 coefficients");
    }
    ntt(poly.data());
}

void QMLKEM::invntt(std::vector<int16_t>& poly) {
    if (poly.size() != MLKEM_N) {
        throw std::invalid_argument("ML-KEM polynomial must contain 256 coefficients");
    }
    invntt(poly.data());
}

void QMLKEM::basemul(int16_t *r, const int16_t *a, const int16_t *b,
                     int16_t zeta) noexcept {
    int16_t r1 = fqmul(a[1], b[1]);
    r1 = fqmul(r1, zeta);
    r[0] = barrett_reduce(static_cast<int16_t>(fqmul(a[0], b[0]) + r1));

    r1 = fqmul(a[0], b[1]);
    r1 = static_cast<int16_t>(r1 + fqmul(a[1], b[0]));
    r[1] = barrett_reduce(r1);
}

void QMLKEM::keccak_f1600(uint64_t *state) noexcept {
    for (unsigned round = 0; round < 24; ++round) {
        uint64_t C[5];
        for (unsigned x = 0; x < 5; ++x) {
            C[x] = state[x] ^ state[x + 5] ^ state[x + 10]
                 ^ state[x + 15] ^ state[x + 20];
        }

        uint64_t D[5];
        for (unsigned x = 0; x < 5; ++x) {
            D[x] = C[(x + 4) % 5] ^ rotate_left(C[(x + 1) % 5], 1);
        }
        for (unsigned i = 0; i < 25; ++i) {
            state[i] ^= D[i % 5];
        }

        uint64_t B[25] = {};
        for (unsigned x = 0; x < 5; ++x) {
            for (unsigned y = 0; y < 5; ++y) {
                unsigned i = x + 5 * y;
                unsigned j = y + 5 * ((2 * x + 3 * y) % 5);
                B[j] = rotate_left(state[i], rho_offset[i]);
            }
        }

        for (unsigned y = 0; y < 5; ++y) {
            for (unsigned x = 0; x < 5; ++x) {
                unsigned i = x + 5 * y;
                state[i] = B[i]
                         ^ ((~B[((x + 1) % 5) + 5 * y])
                            & B[((x + 2) % 5) + 5 * y]);
            }
        }
        state[0] ^= round_constants[round];
    }
}

void QMLKEM::keccak_absorb(uint8_t *state, const uint8_t *input,
                           size_t input_len) noexcept {
    constexpr size_t rate = 136;
    uint64_t lanes[25] = {};
    std::memcpy(lanes, state, 200);

    size_t offset = 0;
    while (offset + rate <= input_len) {
        xor_bytes(reinterpret_cast<uint8_t *>(lanes), input + offset, rate);
        keccak_f1600(lanes);
        offset += rate;
    }
    if (offset < input_len) {
        xor_bytes(reinterpret_cast<uint8_t *>(lanes),
                  input + offset, input_len - offset);
    }
    std::memcpy(state, lanes, 200);
}

void QMLKEM::keccak_squeeze(uint8_t *state, uint8_t *output,
                            size_t output_len) noexcept {
    constexpr size_t rate = 136;
    uint64_t lanes[25] = {};
    std::memcpy(lanes, state, 200);

    size_t produced = 0;
    while (produced < output_len) {
        size_t block_len = output_len - produced;
        if (block_len > rate) {
            block_len = rate;
        }
        std::memcpy(output + produced,
                    reinterpret_cast<uint8_t *>(lanes), block_len);
        produced += block_len;
        if (produced < output_len) {
            keccak_f1600(lanes);
        }
    }
    std::memcpy(state, lanes, 200);
}

void QMLKEM::sponge(uint8_t *state, size_t rate, uint8_t suffix,
                    const uint8_t *input, size_t input_len,
                    uint8_t *output, size_t output_len) noexcept {
    std::memset(state, 0, 200);
    uint64_t lanes[25] = {};

    size_t padded_len = ((input_len + 1 + rate - 1) / rate) * rate;
    std::vector<uint8_t> padded(padded_len, 0);
    if (input_len > 0) {
        std::memcpy(padded.data(), input, input_len);
    }
    padded[input_len] ^= suffix;
    padded[padded_len - 1] ^= 0x80;

    for (size_t offset = 0; offset < padded_len; offset += rate) {
        xor_bytes(reinterpret_cast<uint8_t *>(lanes),
                  padded.data() + offset, rate);
        keccak_f1600(lanes);
    }

    /*
     * Restore the FIPS 202 padding independently of the input size.
     * A SHAKE/SHA3 suffix and the final 10*1 bit were handled above.
     */

    size_t produced = 0;
    while (produced < output_len) {
        size_t block_len = output_len - produced;
        if (block_len > rate) {
            block_len = rate;
        }
        std::memcpy(output + produced,
                    reinterpret_cast<uint8_t *>(lanes), block_len);
        produced += block_len;
        if (produced < output_len) {
            keccak_f1600(lanes);
        }
    }
    std::memcpy(state, lanes, 200);
}

void QMLKEM::sha3__(const uint8_t *input, size_t input_len,
                    uint8_t *output, size_t output_len) noexcept {
    uint8_t state[200] = {};
    if (output_len == 32) {
        sponge(state, 136, 0x06, input, input_len, output, output_len);
    } else if (output_len == 48) {
        sponge(state, 104, 0x06, input, input_len, output, output_len);
    } else if (output_len == 64) {
        sponge(state, 72, 0x06, input, input_len, output, output_len);
    } else {
        sponge(state, 136, 0x1f, input, input_len, output, output_len);
    }
}

void QMLKEM::sha3_256(const uint8_t *input, size_t input_len,
                      uint8_t *output) noexcept {
    sha3__(input, input_len, output, 32);
}

void QMLKEM::sha3_384(const uint8_t *input, size_t input_len,
                      uint8_t *output) noexcept {
    sha3__(input, input_len, output, 48);
}

void QMLKEM::sha3_512(const uint8_t *input, size_t input_len,
                      uint8_t *output) noexcept {
    sha3__(input, input_len, output, 64);
}

void QMLKEM::shake128(const uint8_t *input, size_t input_len,
                      uint8_t *output, size_t output_len) noexcept {
    uint8_t state[200] = {};
    sponge(state, 168, 0x1f, input, input_len, output, output_len);
}

void QMLKEM::shake256(const uint8_t *input, size_t input_len,
                      uint8_t *output, size_t output_len) noexcept {
    uint8_t state[200] = {};
    sponge(state, 136, 0x1f, input, input_len, output, output_len);
}

std::vector<uint8_t> QMLKEM::sha3_256(const std::vector<uint8_t>& input) {
    std::vector<uint8_t> output(32);
    sha3_256(input.data(), input.size(), output.data());
    return output;
}

std::vector<uint8_t> QMLKEM::sha3_384(const std::vector<uint8_t>& input) {
    std::vector<uint8_t> output(48);
    sha3_384(input.data(), input.size(), output.data());
    return output;
}

std::vector<uint8_t> QMLKEM::sha3_512(const std::vector<uint8_t>& input) {
    std::vector<uint8_t> output(64);
    sha3_512(input.data(), input.size(), output.data());
    return output;
}

std::vector<uint8_t> QMLKEM::shake128(const std::vector<uint8_t>& input,
                                      size_t output_len) {
    std::vector<uint8_t> output(output_len);
    shake128(input.data(), input.size(), output.data(), output_len);
    return output;
}

std::vector<uint8_t> QMLKEM::shake256(const std::vector<uint8_t>& input,
                                      size_t output_len) {
    std::vector<uint8_t> output(output_len);
    shake256(input.data(), input.size(), output.data(), output_len);
    return output;
}

namespace {
using Poly = std::vector<int16_t>;

int16_t csubq(int16_t x) noexcept {
    // Centered Barrett reduction, duplicated here so this free helper does
    // not depend on the access level of QMLKEM::barrett_reduce in the header.
    constexpr int32_t barrett_v = 20159;
    const int32_t t =
        (barrett_v * static_cast<int32_t>(x) + (1 << 25)) >> 26;
    int32_t r = static_cast<int32_t>(x) - t * static_cast<int32_t>(Q_U32);
    // r is centered in [-1664, 1664]; add q iff its sign bit is set.
    const uint32_t negative = static_cast<uint32_t>(r) >> 31;
    r += static_cast<int32_t>(Q_U32 & (0U - negative));
    return static_cast<int16_t>(r);
}

Poly poly_coeff_mul(const Poly& a, const Poly& b) {
    Poly r(256, 0);
    for (unsigned i = 0; i < 256; ++i) {
        for (unsigned j = 0; j < 256; ++j) {
            const int64_t product = static_cast<int64_t>(a[i]) * b[j];
            const int32_t product_mod_q = reduce_q_signed_i64(product);

            // In Z_q[X]/(X^256 + 1), terms with i+j >= 256 wrap
            // and change sign. wrap and index depend only on public loop indices.
            const unsigned sum = i + j;
            const unsigned wrap = sum >> 8;
            const unsigned index = sum & 255U;
            const int32_t sign = 1 - 2 * static_cast<int32_t>(wrap);
            const int32_t term = product_mod_q * sign;
            const int32_t accumulator = static_cast<int32_t>(r[index]) + term;
            r[index] = csubq(static_cast<int16_t>(accumulator));
        }
    }
    return r;
}

Poly cbd2(const uint8_t *buf) noexcept {
    Poly r(256);
    for (unsigned i = 0; i < 32; ++i) {
        uint32_t t = static_cast<uint32_t>(buf[4 * i])
                    | (static_cast<uint32_t>(buf[4 * i + 1]) << 8)
                    | (static_cast<uint32_t>(buf[4 * i + 2]) << 16)
                    | (static_cast<uint32_t>(buf[4 * i + 3]) << 24);
        for (unsigned j = 0; j < 8; ++j) {
            unsigned shift = 4 * j;
            r[8 * i + j] = static_cast<int16_t>(
                ((t >> shift) & 1U) + ((t >> (shift + 1)) & 1U)
                - (((t >> (shift + 2)) & 1U) + ((t >> (shift + 3)) & 1U)));
        }
    }
    return r;
}

Poly cbd2(const std::vector<uint8_t>& prf) {
    return cbd2(prf.data());
}

Poly cbd2(const std::vector<uint8_t>& prf, size_t) {
    return cbd2(prf.data());
}

inline uint64_t shake_rotate_left(uint64_t value, unsigned shift) noexcept {
    shift &= 63U;
    return (value << shift) | (value >> ((64U - shift) & 63U));
}

void shake_keccak_f1600_impl(uint64_t *state) noexcept {
    for (unsigned round = 0; round < 24; ++round) {
        uint64_t C[5];
        for (unsigned x = 0; x < 5; ++x) {
            C[x] = state[x] ^ state[x + 5] ^ state[x + 10]
                 ^ state[x + 15] ^ state[x + 20];
        }
        uint64_t D[5];
        for (unsigned x = 0; x < 5; ++x) {
            D[x] = C[(x + 4) % 5] ^ shake_rotate_left(C[(x + 1) % 5], 1);
        }
        for (unsigned i = 0; i < 25; ++i) {
            state[i] ^= D[i % 5];
        }
        uint64_t B[25] = {};
        for (unsigned x = 0; x < 5; ++x) {
            for (unsigned y = 0; y < 5; ++y) {
                unsigned i = x + 5 * y;
                unsigned j = y + 5 * ((2 * x + 3 * y) % 5);
                B[j] = shake_rotate_left(state[i], rho_offset[i]);
            }
        }
        for (unsigned y = 0; y < 5; ++y) {
            for (unsigned x = 0; x < 5; ++x) {
                unsigned i = x + 5 * y;
                state[i] = B[i]
                         ^ ((~B[((x + 1) % 5) + 5 * y])
                            & B[((x + 2) % 5) + 5 * y]);
            }
        }
        state[0] ^= round_constants[round];
    }
}

std::vector<uint8_t> shake_impl(const std::vector<uint8_t>& input,
                                size_t output_len, size_t rate) {
    uint64_t lanes[25] = {};
    size_t padded_len = ((input.size() + 1 + rate - 1) / rate) * rate;
    std::vector<uint8_t> padded(padded_len, 0);
    std::memcpy(padded.data(), input.data(), input.size());
    padded[input.size()] = 0x1f;
    padded[padded_len - 1] ^= 0x80;
    for (size_t offset = 0; offset < padded_len; offset += rate) {
        for (size_t i = 0; i < rate; ++i) {
            reinterpret_cast<uint8_t *>(lanes)[i] ^= padded[offset + i];
        }
        shake_keccak_f1600_impl(lanes);
    }
    std::vector<uint8_t> output(output_len);
    size_t produced = 0;
    while (produced < output_len) {
        size_t block_len = output_len - produced;
        if (block_len > rate) block_len = rate;
        std::memcpy(output.data() + produced,
                    reinterpret_cast<uint8_t *>(lanes), block_len);
        produced += block_len;
        if (produced < output_len) shake_keccak_f1600_impl(lanes);
    }
    return output;
}

std::vector<Poly> uniform_matrix(const std::vector<uint8_t>& rho) {
    std::vector<Poly> matrix(9);
    for (unsigned i = 0; i < 3; ++i) {
        for (unsigned j = 0; j < 3; ++j) {
            std::vector<uint8_t> seed(rho.begin(), rho.end());
            seed.push_back(static_cast<uint8_t>(j));
            seed.push_back(static_cast<uint8_t>(i));
            // The matrix seed is public (rho is part of ek). Extend the XOF
            // safely if the initial rejection-sampling buffer is insufficient.
            size_t stream_len = 672;
            Poly p(256);
            unsigned coeff = 0;
            while (coeff < 256) {
                std::vector<uint8_t> stream = shake_impl(seed, stream_len, 168);
                coeff = 0;
                size_t pos = 0;
                while (coeff < 256 && pos + 3 <= stream.size()) {
                    uint16_t d1 = static_cast<uint16_t>(
                        stream[pos] | ((stream[pos + 1] & 0x0fU) << 8));
                    uint16_t d2 = static_cast<uint16_t>(
                        (stream[pos + 1] >> 4) | (stream[pos + 2] << 4));
                    pos += 3;
                    if (d1 < 3329) p[coeff++] = static_cast<int16_t>(d1);
                    if (coeff < 256 && d2 < 3329) p[coeff++] = static_cast<int16_t>(d2);
                }
                if (coeff < 256) {
                    if (stream_len > (1U << 20)) {
                        throw std::runtime_error("ML-KEM rejection sampling stream limit exceeded");
                    }
                    stream_len *= 2;
                }
            }
            matrix[i * 3 + j] = std::move(p);
        }
    }
    return matrix;
}

std::vector<Poly> poly_vector_uniform(const std::vector<uint8_t>& seed,
                                      size_t count, uint8_t nonce_start) {
    std::vector<Poly> result;
    result.reserve(count);
    for (size_t i = 0; i < count; ++i) {
        std::vector<uint8_t> prf(seed.begin(), seed.end());
        prf.push_back(static_cast<uint8_t>(nonce_start + i));
        std::vector<uint8_t> stream = shake_impl(prf, 128, 136);
        result.push_back(cbd2(stream, 128));
    }
    return result;
}

std::vector<uint8_t> encode_poly(const Poly& p, unsigned bits) {
    size_t len = 256 * bits / 8;
    std::vector<uint8_t> out(len, 0);
    if (bits == 12) {
        for (unsigned i = 0; i < 128; ++i) {
            uint32_t t = (static_cast<uint16_t>(p[2 * i]) & 0xfffU)
                       | ((static_cast<uint32_t>(p[2 * i + 1]) & 0xfffU) << 12);
            out[3 * i] = static_cast<uint8_t>(t);
            out[3 * i + 1] = static_cast<uint8_t>(t >> 8);
            out[3 * i + 2] = static_cast<uint8_t>(t >> 16);
        }
    } else if (bits == 10) {
        for (unsigned i = 0; i < 256 / 4; ++i) {
            uint64_t t = static_cast<uint16_t>(p[4 * i]) & 1023U;
            t |= (static_cast<uint64_t>(p[4 * i + 1]) & 1023U) << 10;
            t |= (static_cast<uint64_t>(p[4 * i + 2]) & 1023U) << 20;
            t |= (static_cast<uint64_t>(p[4 * i + 3]) & 1023U) << 30;
            for (unsigned k = 0; k < 5; ++k) {
                out[5 * i + k] = static_cast<uint8_t>(t >> (8 * k));
            }
        }
    } else if (bits == 4) {
        for (unsigned i = 0; i < 128; ++i) {
            out[i] = static_cast<uint8_t>(
                (p[2 * i] & 15) | ((p[2 * i + 1] & 15) << 4));
        }
    }
    return out;
}

Poly decode_poly(const std::vector<uint8_t>& in, unsigned bits) {
    Poly p(256);
    if (bits == 12) {
        for (unsigned i = 0; i < 128; ++i) {
            uint32_t t = in[3 * i] | (static_cast<uint32_t>(in[3 * i + 1]) << 8)
                       | (static_cast<uint32_t>(in[3 * i + 2]) << 16);
            p[2 * i] = static_cast<int16_t>(t & 4095U);
            p[2 * i + 1] = static_cast<int16_t>((t >> 12) & 4095U);
        }
    } else if (bits == 4) {
        for (unsigned i = 0; i < 128; ++i) {
            p[2 * i] = static_cast<int16_t>(in[i] & 15);
            p[2 * i + 1] = static_cast<int16_t>(in[i] >> 4);
        }
    } else if (bits == 10) {
        for (unsigned i = 0; i < 256 / 4; ++i) {
            uint64_t t = 0;
            for (unsigned k = 0; k < 5; ++k) {
                t |= static_cast<uint64_t>(in[5 * i + k]) << (8 * k);
            }
            p[4 * i] = static_cast<int16_t>(t & 1023U);
            p[4 * i + 1] = static_cast<int16_t>((t >> 10) & 1023U);
            p[4 * i + 2] = static_cast<int16_t>((t >> 20) & 1023U);
            p[4 * i + 3] = static_cast<int16_t>((t >> 30) & 1023U);
        }
    }
    return p;
}

bool validate_encapsulation_key_encoding(const std::vector<uint8_t>& ek) {
    // FIPS 203 Section 7.2: reject non-canonical 12-bit coefficients.
    if (ek.size() != 1184) {
        return false;
    }
    for (size_t poly_index = 0; poly_index < 3; ++poly_index) {
        const auto first = ek.begin() + static_cast<std::ptrdiff_t>(384 * poly_index);
        const std::vector<uint8_t> encoded(first, first + 384);
        const Poly coefficients = decode_poly(encoded, 12);
        for (const int16_t coefficient : coefficients) {
            if (coefficient >= 3329) {
                return false;
            }
        }
        if (encode_poly(coefficients, 12) != encoded) {
            return false;
        }
    }
    return true;
}

bool constant_time_equal(const std::vector<uint8_t>& a,
                         const std::vector<uint8_t>& b) noexcept {
    if (a.size() != b.size()) {
        return false;
    }
    uint8_t difference = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        difference |= static_cast<uint8_t>(a[i] ^ b[i]);
    }
    return difference == 0;
}

Poly poly_from_message(const std::vector<uint8_t>& msg) {
    Poly p(256);
    for (unsigned i = 0; i < 256; ++i) {
        uint16_t bit = (msg[i >> 3] >> (i & 7)) & 1U;
        p[i] = static_cast<int16_t>(bit * ((3329 + 1) / 2));
    }
    return p;
}

std::vector<uint8_t> poly_to_message(const Poly& p) {
    std::vector<uint8_t> msg(32, 0);
    for (unsigned i = 0; i < 256; ++i) {
        const uint32_t numerator =
            (static_cast<uint32_t>(p[i]) << 1) + (Q_U32 / 2U);
        const uint8_t bit = static_cast<uint8_t>(
            rounded_div_q_u32(numerator) & 1U);
        msg[i >> 3] |= static_cast<uint8_t>(bit << (i & 7));
    }
    return msg;
}

Poly matrix_vector_product(const std::vector<Poly>& matrix,
                           const std::vector<Poly>& vec,
                           unsigned row) {
    Poly r(256);
    for (unsigned i = 0; i < 3; ++i) {
        Poly m = poly_coeff_mul(matrix[row * 3 + i], vec[i]);
        for (unsigned j = 0; j < 256; ++j) {
            r[j] = csubq(static_cast<int16_t>(r[j] + m[j]));
        }
    }
    return r;
}

Poly dot_product(const std::vector<Poly>& a,
                 const std::vector<Poly>& b) {
    Poly r(256);
    for (unsigned i = 0; i < 3; ++i) {
        Poly m = poly_coeff_mul(a[i], b[i]);
        for (unsigned j = 0; j < 256; ++j) {
            r[j] = csubq(static_cast<int16_t>(r[j] + m[j]));
        }
    }
    return r;
}

std::vector<uint8_t> concat(const std::vector<uint8_t>& a,
                            const std::vector<uint8_t>& b) {
    std::vector<uint8_t> r = a;
    r.insert(r.end(), b.begin(), b.end());
    return r;
}

} // namespace

} // namespace QU4SAR
