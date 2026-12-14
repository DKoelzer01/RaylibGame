#include "ipbf.h"
namespace Ipbf {

float KernelW(float r2) {
    // poly6: 315/(64 pi h^9) (h^2 - r^2)^3 for r^2 < h^2, else 0.
    const float h2 = kRadius * kRadius;
    if (r2 >= h2) return 0.f;
    const float kPoly6 = 315.f / (64.f * 3.14159265358979323846f * std::pow(kRadius, 9));
    const float t = h2 - r2;
    return kPoly6 * t * t * t;
}

Vec3 KernelGradW(Vec3 d, float r2) {
    // Spiky gradient -45/(pi h^6) (h - r)^2 d / r. Spiky, not poly6: it stays strong near r = 0
    // (the poly6 gradient vanishes there), which the PBF pressure/impulse terms need (Diaz 2025).
    const float h = kRadius;
    if (r2 <= 0.f || r2 >= h * h) return {0.f, 0.f, 0.f}; // spiky is singular at r = 0: zero
    const float r = std::sqrt(r2);
    const float coeff = -45.f / (3.14159265358979323846f * std::pow(h, 6)) * (h - r) * (h - r) / r;
    return d * coeff;
}

} // namespace Ipbf

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(IpbfKernel, Poly6Values) {
    using namespace Ipbf;
    // W(0) = 315/(64 pi h^9) * h^6 = 315/(64 pi h^3).
    EXPECT_NEAR(KernelW(0.f), 315.f / (64.f * 3.14159265358979323846f * kRadius * kRadius * kRadius), 1e-4f);
    EXPECT_FLOAT_EQ(KernelW(kRadius * kRadius), 0.f); // r^2 == h^2 is at/outside the kernel
    EXPECT_GT(KernelW(0.25f * kRadius * kRadius), 0.f);
    EXPECT_GT(KernelW(0.5f * kRadius * kRadius), 0.f);
}
#endif // RAYLIBGAME_UNIT_TESTS
