#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include <Tools/tools.hpp>
#define private public
#include <Tools/MLKEM/q_ml_kem.hpp>
#undef private
#include <fips203_mlkem768_vectors.hpp>

#include <string>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename F>
void require_throws(F&& f, const char* message) {
    try {
        f();
    } catch (const std::exception&) {
        return;
    }
    throw std::runtime_error(message);
}


std::vector<uint8_t> from_hex(const std::string& hex) {
    if ((hex.size() & 1U) != 0) throw std::runtime_error("Invalid odd-length hex");
    std::vector<uint8_t> out;
    out.reserve(hex.size() / 2);
    auto digit = [](char c) -> unsigned {
        if (c >= '0' && c <= '9') return static_cast<unsigned>(c - '0');
        if (c >= 'A' && c <= 'F') return static_cast<unsigned>(c - 'A' + 10);
        if (c >= 'a' && c <= 'f') return static_cast<unsigned>(c - 'a' + 10);
        throw std::runtime_error("Invalid hex digit");
    };
    for (size_t i = 0; i < hex.size(); i += 2) {
        out.push_back(static_cast<uint8_t>((digit(hex[i]) << 4) | digit(hex[i + 1])));
    }
    return out;
}

void test_random_bytes_csprng_contract() {
    std::vector<int> bytes(1024, -1);
    random_bytes(bytes.data(), static_cast<int>(bytes.size()));
    for (int value : bytes) {
        require(value >= 0 && value <= 255,
                "RandomVector random_bytes output is not byte-valued");
    }
    random_bytes(nullptr, 0);
    require_throws([] { random_bytes(nullptr, 1); },
                   "random_bytes accepted a null output pointer");
    require_throws([] { int dummy = 0; random_bytes(&dummy, -1); },
                   "random_bytes accepted a negative output length");
}

void test_fips202_primitives_and_ntt_roundtrip() {
    using QU4SAR::QMLKEM;

    require(
        QMLKEM::sha3_256(std::vector<uint8_t>{}) ==
            from_hex("A7FFC6F8BF1ED76651C14756A061D662F580FF4DE43B49FA82D80A4B80F8434A"),
        "SHA3-256 empty-message KAT mismatch");
    require(
        QMLKEM::sha3_512(std::vector<uint8_t>{}) ==
            from_hex("A69F73CCA23A9AC5C8B567DC185A756E97C982164FE25859E0D1DCC1475C80A615B2123AF1F5F94C11E3E9402C3AC558F500199D95B6D3E301758586281DCD26"),
        "SHA3-512 empty-message KAT mismatch");
    require(
        QMLKEM::shake128(std::vector<uint8_t>{}, 32) ==
            from_hex("7F9C2BA4E88F827D616045507605853ED73B8093F6EFBC88EB1A6EACFA66EF26"),
        "SHAKE128 empty-message KAT mismatch");
    require(
        QMLKEM::shake256(std::vector<uint8_t>{}, 32) ==
            from_hex("46B9DD2B0BA88D13233B3FEB743EEB243FCD52EA62B81B82B50C27646ED5762F"),
        "SHAKE256 empty-message KAT mismatch");

    std::vector<int16_t> p(256);
    for (size_t i = 0; i < p.size(); ++i) {
        p[i] = static_cast<int16_t>((static_cast<int>(i) * 37 % 201) - 100);
    }
    const std::vector<int16_t> original = p;
    QMLKEM::ntt(p);
    QMLKEM::invntt(p);
    for (size_t i = 0; i < p.size(); ++i) {
        const int16_t recovered = QMLKEM::montgomery_reduce(p[i]);
        int32_t delta = static_cast<int32_t>(recovered) -
                        static_cast<int32_t>(original[i]);
        delta %= static_cast<int32_t>(QMLKEM::MLKEM_Q);
        if (delta != 0) {
            std::cerr << "NTT round-trip first mismatch at " << i
                      << ": original=" << original[i]
                      << ", invntt=" << p[i]
                      << ", montgomery=" << recovered
                      << ", delta_mod_q=" << delta << '\n';
            throw std::runtime_error("NTT/invNTT Montgomery round-trip mismatch");
        }
    }
}

void test_fips203_mlkem768_known_answers() {
    using namespace QU4SAR::MLKEM_TEST_VECTORS;

    std::vector<uint8_t> d = from_hex(KG_D);
    const auto z = from_hex(KG_Z);
    d.insert(d.end(), z.begin(), z.end());
    const auto keypair = QU4SAR::QMLKEM::keygen(d);
    require(keypair.first == from_hex(KG_EK),
            "FIPS 203 ML-KEM-768 KeyGen encapsulation key KAT mismatch");
    require(keypair.second == from_hex(KG_DK),
            "FIPS 203 ML-KEM-768 KeyGen decapsulation key KAT mismatch");

    const auto encaps = QU4SAR::QMLKEM::encapsulate(
        from_hex(ENC_EK), from_hex(ENC_M));
    require(encaps.first == from_hex(ENC_C),
            "FIPS 203 ML-KEM-768 Encaps ciphertext KAT mismatch");
    require(encaps.second == from_hex(ENC_K),
            "FIPS 203 ML-KEM-768 Encaps shared-secret KAT mismatch");

    const auto decaps = QU4SAR::QMLKEM::decapsulate(
        from_hex(DEC_DK), from_hex(DEC_C));
    require(decaps == from_hex(DEC_K),
            "FIPS 203 ML-KEM-768 Decaps shared-secret KAT mismatch");
}

} // namespace

int main() {
    try {
        test_random_bytes_csprng_contract();
        std::cout << "OS CSPRNG / RandomVector byte contract: PASS\n";
        test_fips202_primitives_and_ntt_roundtrip();
        std::cout << "FIPS 202 primitives and NTT round-trip: PASS\n";
        test_fips203_mlkem768_known_answers();
        std::cout << "FIPS 203 ML-KEM-768 KeyGen/Encaps/Decaps KATs: PASS\n";

        // Deterministic inputs are for reproducible tests only.
        std::vector<uint8_t> keygen_coins(64);
        std::vector<uint8_t> encaps_coins(32);

        for (size_t i = 0; i < keygen_coins.size(); ++i) {
            keygen_coins[i] = static_cast<uint8_t>(i);
        }
        for (size_t i = 0; i < encaps_coins.size(); ++i) {
            encaps_coins[i] = static_cast<uint8_t>(0xA5U ^ i);
        }

        const auto [ek, dk] = QU4SAR::QMLKEM::keygen(keygen_coins);
        require(ek.size() == 1184, "ML-KEM-768 encapsulation key must be 1184 bytes");
        require(dk.size() == 2400, "ML-KEM-768 decapsulation key must be 2400 bytes");

        const auto [ciphertext, ss_tx] =
            QU4SAR::QMLKEM::encapsulate(ek, encaps_coins);
        require(ciphertext.size() == 1088, "ML-KEM-768 ciphertext must be 1088 bytes");
        require(ss_tx.size() == 32, "ML-KEM shared secret must be 32 bytes");

        // FIPS 203 Section 7.2: reject a public-key coefficient >= q.
        std::vector<uint8_t> noncanonical_ek = ek;
        noncanonical_ek[0] = 0x01;
        noncanonical_ek[1] = static_cast<uint8_t>(
            (noncanonical_ek[1] & 0xF0U) | 0x0DU); // coefficient 0 = 0xD01 = 3329
        require_throws(
            [&] { (void)QU4SAR::QMLKEM::encapsulate(noncanonical_ek, encaps_coins); },
            "Encaps accepted a non-canonical 12-bit public-key coefficient");

        // FIPS 203 Section 7.3: reject a decapsulation key with a bad H(ek).
        std::vector<uint8_t> corrupted_dk = dk;
        corrupted_dk[2336] ^= 0x01U;
        require_throws(
            [&] { (void)QU4SAR::QMLKEM::decapsulate(corrupted_dk, ciphertext); },
            "Decaps accepted a decapsulation key with an inconsistent public-key hash");

        const std::vector<uint8_t> ss_rx =
            QU4SAR::QMLKEM::decapsulate(dk, ciphertext);
        require(ss_rx.size() == 32, "Decapsulation must return a 32-byte secret");
        require(ss_tx == ss_rx, "Encapsulation/decapsulation shared secrets differ");

        // The implementation should be deterministic for fixed test coins.
        const auto [ek_again, dk_again] = QU4SAR::QMLKEM::keygen(keygen_coins);
        require(ek == ek_again && dk == dk_again,
                "Key generation is not deterministic for fixed test coins");

        const auto [ct_again, ss_again] =
            QU4SAR::QMLKEM::encapsulate(ek, encaps_coins);
        require(ciphertext == ct_again && ss_tx == ss_again,
                "Encapsulation is not deterministic for fixed test coins");

        // Implicit rejection should produce a 32-byte fallback secret for a
        // ciphertext with a flipped bit. This is only a smoke test, not a
        // constant-time or FIPS 203 conformance test.
        std::vector<uint8_t> modified = ciphertext;
        modified[0] ^= 0x01U;
        const std::vector<uint8_t> fallback =
            QU4SAR::QMLKEM::decapsulate(dk, modified);
        require(fallback.size() == 32,
                "Implicit-rejection path must return a 32-byte secret");
        require(fallback != ss_tx,
                "Modified ciphertext unexpectedly produced the original secret");

        require_throws(
            [] { (void)QU4SAR::QMLKEM::keygen(std::vector<uint8_t>(63)); },
            "KeyGen accepted an invalid seed length");
        require_throws(
            [] { (void)QU4SAR::QMLKEM::encapsulate(
                    std::vector<uint8_t>(1183), std::vector<uint8_t>(32)); },
            "Encaps accepted an invalid public-key length");
        require_throws(
            [&] { (void)QU4SAR::QMLKEM::decapsulate(
                    dk, std::vector<uint8_t>(1087)); },
            "Decaps accepted an invalid ciphertext length");

        std::cout << "ML-KEM-768 round-trip and API smoke tests: PASS\n";
        std::cout << "NOTE: This test does not establish FIPS 203 conformance or side-channel security.\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "ML-KEM test failure: " << e.what() << '\n';
        return 1;
    }
}
