#ifndef STACK_LAYERS_MEANDER_H
#define STACK_LAYERS_MEANDER_H

// (#2516 new stack, board 11878) One meander wave: the sine-generated curve (direction = omega x sin(2 pi u)), walked in
// integer steps. Its start and end lie on the x axis, so a course keeps its ends; omega 0 is straight, about 1.6 rad is a
// full loop, and it never crosses itself below 2 rad.
#include <array>
#include <cstdint>

namespace stack {

// sin in 1/16384 of an angle of 1024 a turn
inline int64_t Sin1024(int64_t a) {
    static const int32_t Q[17] = { 0, 1606, 3196, 4756, 6270, 7723, 9102, 10394, 11585, 12665, 13623, 14449, 15137, 15679, 16069, 16305, 16384 };
    a &= 1023;
    const bool neg = a >= 512; a &= 511;
    if (a > 256) a = 512 - a;
    const int64_t k = a / 16, v = k < 16 ? Q[k] + (int64_t)(Q[k + 1] - Q[k]) * (a % 16) / 16 : Q[16];
    return neg ? -v : v;
}

struct MeanderWave {
    static constexpr int kSteps = 24;
    std::array<int64_t, kSteps + 1> x{}, y{};
    explicit MeanderWave(int omega) {
        for (int i = 0; i < kSteps; ++i) {
            const int64_t th = omega * Sin1024((2 * i + 1) * 512 / kSteps) / 16384;
            x[i + 1] = x[i] + Sin1024(th + 256); y[i + 1] = y[i] + Sin1024(th);
        }
    }
    // how hard the curve bends at step i, -1024..1024, + to the left
    int64_t turn(int i) const { return Sin1024((int64_t)i * 1024 / kSteps + 256) / 16; }
};

} // namespace stack

#endif // STACK_LAYERS_MEANDER_H
