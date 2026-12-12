#ifndef Q_ML_KEM_HPP
#define Q_ML_KEM_HPP

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace QU4SAR {

class QMLKEM {
public:
    static constexpr uint16_t MLKEM_Q = 3329;
    static constexpr uint16_t MLKEM_N = 256;

    static std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
    keygen(const std::vector<uint8_t>& coins);
    static std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
    encapsulate(const std::vector<uint8_t>& public_key,
                const std::vector<uint8_t>& coins);
    static std::vector<uint8_t>
    decapsulate(const std::vector<uint8_t>& secret_key,
                const std::vector<uint8_t>& ciphertext);

private:
    using Polynomial = std::vector<int16_t>;

    static int16_t montgomery_reduce(int32_t value) noexcept;
    static int16_t barrett_reduce(int16_t value) noexcept;
    static int16_t fqmul(int16_t a, int16_t b) noexcept;
    static void ntt(int16_t *poly) noexcept;
    static void invntt(int16_t *poly) noexcept;
    static void ntt(std::vector<int16_t>& poly);
    static void invntt(std::vector<int16_t>& poly);
    static void basemul(int16_t *r, const int16_t *a, const int16_t *b,
                        int16_t zeta) noexcept;

    static Polynomial poly_add(const Polynomial& a, const Polynomial& b);
    static Polynomial poly_sub(const Polynomial& a, const Polynomial& b);
    static Polynomial poly_mul(const Polynomial& a, const Polynomial& b);
    static Polynomial poly_reduce(const Polynomial& a);

    static std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
    indcpa_keygen(const std::vector<uint8_t>& coins);
    static std::pair<std::vector<uint8_t>, std::vector<uint8_t>>
    indcpa_encrypt(const std::vector<uint8_t>& public_key,
                   const std::vector<uint8_t>& message,
                   const std::vector<uint8_t>& coins);
    static std::vector<uint8_t>
    indcpa_decrypt(const std::vector<uint8_t>& secret_key,
                   const std::vector<uint8_t>& ciphertext);

    static void keccak_f1600(uint64_t *state) noexcept;
    static void keccak_absorb(uint8_t *state, const uint8_t *input,
                              size_t input_len) noexcept;
    static void keccak_squeeze(uint8_t *state, uint8_t *output,
                               size_t output_len) noexcept;
    static void sha3_256(const uint8_t *input, size_t input_len,
                         uint8_t *output) noexcept;
    static void sha3_384(const uint8_t *input, size_t input_len,
                         uint8_t *output) noexcept;
    static void sha3_512(const uint8_t *input, size_t input_len,
                         uint8_t *output) noexcept;
    static void shake128(const uint8_t *input, size_t input_len,
                         uint8_t *output, size_t output_len) noexcept;
    static void shake256(const uint8_t *input, size_t input_len,
                         uint8_t *output, size_t output_len) noexcept;
    static void sha3__(const uint8_t *input, size_t input_len,
                       uint8_t *output, size_t output_len) noexcept;
    static std::vector<uint8_t> sha3_256(const std::vector<uint8_t>& input);
    static std::vector<uint8_t> sha3_384(const std::vector<uint8_t>& input);
    static std::vector<uint8_t> sha3_512(const std::vector<uint8_t>& input);
    static std::vector<uint8_t> shake128(const std::vector<uint8_t>& input,
                                         size_t output_len);
    static std::vector<uint8_t> shake256(const std::vector<uint8_t>& input,
                                         size_t output_len);

    static void sponge(uint8_t *state, size_t rate, uint8_t suffix,
                       const uint8_t *input, size_t input_len,
                       uint8_t *output, size_t output_len) noexcept;
};

} // namespace QU4SAR

#endif // Q_ML_KEM_HPP
