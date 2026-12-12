#ifndef MLKEM_MODULES_HPP
#define MLKEM_MODULES_HPP

#include <cstddef>
#include <cstdint>
#include <streampu.hpp>

namespace spu
{
namespace module
{

class MLKEM_KeyGen : public Stateful
{
public:
    MLKEM_KeyGen();
    virtual ~MLKEM_KeyGen();
protected:
    virtual void keygen(const int* coins, uint8_t* ek, uint8_t* dk, const size_t frame_id);
};

class MLKEM_Encaps : public Stateful
{
public:
    MLKEM_Encaps();
    virtual ~MLKEM_Encaps();
protected:
    virtual void encaps(const uint8_t* ek, const int* coins, uint8_t* ct,
                        uint8_t* ss, const size_t frame_id);
};

class MLKEM_Decaps : public Stateful
{
public:
    MLKEM_Decaps();
    virtual ~MLKEM_Decaps();
protected:
    virtual void decaps(const uint8_t* dk, const uint8_t* ct, uint8_t* ss,
                        const size_t frame_id);
};

} // namespace module
} // namespace spu

#endif // MLKEM_MODULES_HPP
