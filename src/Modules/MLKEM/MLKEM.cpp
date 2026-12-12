#include <algorithm>
#include <stdexcept>
#include <vector>

#include "Modules/MLKEM/MLKEM.hpp"
#include "Tools/MLKEM/q_ml_kem.hpp"

using namespace spu;
using namespace spu::module;

MLKEM_KeyGen::MLKEM_KeyGen() : Stateful()
{
    this->set_name("MLKEM_KeyGen");
    this->set_short_name("MLKEM_KG");
    auto& task = create_task("mlkem_keygen");
    auto coins = create_socket_in<int>(task, "coins", 64);
    auto ek = create_socket_out<uint8_t>(task, "encapsulation_key", 1184);
    auto dk = create_socket_out<uint8_t>(task, "decapsulation_key", 2400);
    this->create_codelet(task, [coins, ek, dk](Module& module, runtime::Task& task,
                                               const size_t frame_id) -> int
    {
        static_cast<MLKEM_KeyGen&>(module).keygen(
            static_cast<const int*>(task[coins].get_dataptr()),
            static_cast<uint8_t*>(task[ek].get_dataptr()),
            static_cast<uint8_t*>(task[dk].get_dataptr()), frame_id);
        return 0;
    });
}
MLKEM_KeyGen::~MLKEM_KeyGen() = default;
void MLKEM_KeyGen::keygen(const int* coins, uint8_t* ek, uint8_t* dk,
                          const size_t frame_id)
{
    (void)frame_id;
    std::vector<uint8_t> d_and_z(64);
    for (size_t i = 0; i < d_and_z.size(); ++i)
    {
        if (coins[i] < 0 || coins[i] > 255)
            throw std::invalid_argument("ML-KEM KeyGen randomness is not byte-valued");
        d_and_z[i] = static_cast<uint8_t>(coins[i]);
    }
    const auto keypair = QU4SAR::QMLKEM::keygen(d_and_z);
    std::copy(keypair.first.begin(), keypair.first.end(), ek);
    std::copy(keypair.second.begin(), keypair.second.end(), dk);
}

MLKEM_Encaps::MLKEM_Encaps() : Stateful()
{
    this->set_name("MLKEM_Encaps");
    this->set_short_name("MLKEM_EN");
    auto& task = create_task("mlkem_encaps");
    auto ek = create_socket_in<uint8_t>(task, "encapsulation_key", 1184);
    auto coins = create_socket_in<int>(task, "coins", 32);
    auto ct = create_socket_out<uint8_t>(task, "ciphertext", 1088);
    auto ss = create_socket_out<uint8_t>(task, "shared_secret", 32);
    this->create_codelet(task, [ek, coins, ct, ss](Module& module, runtime::Task& task,
                                                   const size_t frame_id) -> int
    {
        static_cast<MLKEM_Encaps&>(module).encaps(
            static_cast<const uint8_t*>(task[ek].get_dataptr()),
            static_cast<const int*>(task[coins].get_dataptr()),
            static_cast<uint8_t*>(task[ct].get_dataptr()),
            static_cast<uint8_t*>(task[ss].get_dataptr()), frame_id);
        return 0;
    });
}
MLKEM_Encaps::~MLKEM_Encaps() = default;
void MLKEM_Encaps::encaps(const uint8_t* ek, const int* coins, uint8_t* ct,
                          uint8_t* ss, const size_t frame_id)
{
    (void)frame_id;
    const std::vector<uint8_t> public_key(ek, ek + 1184);
    std::vector<uint8_t> message(32);
    for (size_t i = 0; i < message.size(); ++i)
    {
        if (coins[i] < 0 || coins[i] > 255)
            throw std::invalid_argument("ML-KEM Encaps randomness is not byte-valued");
        message[i] = static_cast<uint8_t>(coins[i]);
    }
    const auto result = QU4SAR::QMLKEM::encapsulate(public_key, message);
    std::copy(result.first.begin(), result.first.end(), ct);
    std::copy(result.second.begin(), result.second.end(), ss);
}

MLKEM_Decaps::MLKEM_Decaps() : Stateful()
{
    this->set_name("MLKEM_Decaps");
    this->set_short_name("MLKEM_DE");
    auto& task = create_task("mlkem_decaps");
    auto dk = create_socket_in<uint8_t>(task, "decapsulation_key", 2400);
    auto ct = create_socket_in<uint8_t>(task, "ciphertext", 1088);
    auto ss = create_socket_out<uint8_t>(task, "shared_secret", 32);
    this->create_codelet(task, [dk, ct, ss](Module& module, runtime::Task& task,
                                            const size_t frame_id) -> int
    {
        static_cast<MLKEM_Decaps&>(module).decaps(
            static_cast<const uint8_t*>(task[dk].get_dataptr()),
            static_cast<const uint8_t*>(task[ct].get_dataptr()),
            static_cast<uint8_t*>(task[ss].get_dataptr()), frame_id);
        return 0;
    });
}
MLKEM_Decaps::~MLKEM_Decaps() = default;
void MLKEM_Decaps::decaps(const uint8_t* dk, const uint8_t* ct, uint8_t* ss,
                          const size_t frame_id)
{
    (void)frame_id;
    const std::vector<uint8_t> secret_key(dk, dk + 2400);
    const std::vector<uint8_t> ciphertext(ct, ct + 1088);
    const std::vector<uint8_t> shared_secret =
        QU4SAR::QMLKEM::decapsulate(secret_key, ciphertext);
    std::copy(shared_secret.begin(), shared_secret.end(), ss);
}
