//
// Minimal 3D vector for the sphere world.
//

#ifndef DEMO_ENGINE_VEC3_H
#define DEMO_ENGINE_VEC3_H

#include <cmath>

namespace qnt {
    struct Vec3 {
        double x = 0, y = 0, z = 0;

        Vec3 operator+(const Vec3 &o) const { return {x + o.x, y + o.y, z + o.z}; }
        Vec3 operator-(const Vec3 &o) const { return {x - o.x, y - o.y, z - o.z}; }
        Vec3 operator-() const { return {-x, -y, -z}; }
        Vec3 operator*(const double s) const { return {x * s, y * s, z * s}; }
        Vec3 operator/(const double s) const { return {x / s, y / s, z / s}; }
        Vec3 &operator+=(const Vec3 &o) { x += o.x; y += o.y; z += o.z; return *this; }
        Vec3 &operator-=(const Vec3 &o) { x -= o.x; y -= o.y; z -= o.z; return *this; }

        double dot(const Vec3 &o) const { return x * o.x + y * o.y + z * o.z; }
        Vec3 cross(const Vec3 &o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; }
        double len2() const { return dot(*this); }
        double len() const { return std::sqrt(len2()); }
        Vec3 normalized() const { const double l = len(); return l > 0 ? *this / l : Vec3{}; }
    };

    inline Vec3 operator*(const double s, const Vec3 &v) { return v * s; }

    // Component of v tangent to the sphere at unit point u.
    inline Vec3 tangent(const Vec3 &u, const Vec3 &v) { return v - u * u.dot(v); }

    // Move a tangent vector to the tangent plane at u, keeping its length (parallel transport for short hops).
    inline Vec3 transport(const Vec3 &u, const Vec3 &v) {
        const Vec3 t = tangent(u, v);
        const double l = t.len();
        return l > 1e-15 ? t * (v.len() / l) : t;
    }
}

#endif //DEMO_ENGINE_VEC3_H
