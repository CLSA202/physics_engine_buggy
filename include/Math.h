#pragma once
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cfloat>

// ─────────────────────────────────────────────────────────────────────────────
//  Vec3
// ─────────────────────────────────────────────────────────────────────────────
struct Vec3 {
    float x, y, z;

    Vec3() : x(0), y(0), z(0) {}
    Vec3(float x, float y, float z) : x(x), y(y), z(z) {}

    Vec3 operator+(const Vec3& o) const { return {x+o.x, y+o.y, z+o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x-o.x, y-o.y, z-o.z}; }
    Vec3 operator*(float s)        const { return {x*s,   y*s,   z*s};   }
    Vec3 operator/(float s)        const { float inv=1.f/s; return *this * inv; }
    Vec3 operator-()               const { return {-x, -y, -z}; }

    Vec3& operator+=(const Vec3& o) { x+=o.x; y+=o.y; z+=o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x-=o.x; y-=o.y; z-=o.z; return *this; }
    Vec3& operator*=(float s)       { x*=s;   y*=s;   z*=s;   return *this; }

    float dot(const Vec3& o)  const { return x*o.x + y*o.y + z*o.z; }
    Vec3  cross(const Vec3& o) const {
        return { y*o.z - z*o.y,
                 z*o.x - x*o.z,
                 y*o.x - x*o.y };  // BUG: signs flipped on z component
    }
    float lengthSq() const { return dot(*this); }
    float length()   const { return std::sqrt(lengthSq()); }
    Vec3  normalised() const {
        float l = length();
        if (l < 1e-12f) return {};
        return *this / l;
    }
    bool isZero() const { return lengthSq() < 1e-24f; }

    static Vec3 zero()  { return {0,0,0}; }
    static Vec3 up()    { return {0,1,0}; }
    static Vec3 right() { return {1,0,0}; }
    static Vec3 fwd()   { return {0,0,1}; }
};

inline Vec3 operator*(float s, const Vec3& v) { return v * s; }
inline Vec3 vmin(const Vec3& a, const Vec3& b) {
    return { std::min(a.x,b.x), std::min(a.y,b.y), std::min(a.z,b.z) };
}
inline Vec3 vmax(const Vec3& a, const Vec3& b) {
    return { std::max(a.x,b.x), std::max(a.y,b.y), std::max(a.z,b.z) };
}

// ─────────────────────────────────────────────────────────────────────────────
//  Mat3  (column-major)
// ─────────────────────────────────────────────────────────────────────────────
struct Mat3 {
    float m[3][3]; // m[col][row]

    Mat3() { for(auto& c:m) for(auto& v:c) v=0.f; }

    static Mat3 identity() {
        Mat3 r; r.m[0][0]=r.m[1][1]=r.m[2][2]=1.f; return r;
    }
    static Mat3 diagonal(float d) {
        Mat3 r; r.m[0][0]=r.m[1][1]=r.m[2][2]=d; return r;
    }
    static Mat3 diagonal(float a,float b,float c) {
        Mat3 r; r.m[0][0]=a; r.m[1][1]=b; r.m[2][2]=c; return r;
    }

    Vec3 operator*(const Vec3& v) const {
        return { m[0][0]*v.x + m[0][1]*v.y + m[0][2]*v.z,   // BUG: reads row instead of column
                 m[1][0]*v.x + m[1][1]*v.y + m[1][2]*v.z,
                 m[2][0]*v.x + m[2][1]*v.y + m[2][2]*v.z };
    }
    Mat3 operator*(const Mat3& o) const {
        Mat3 r;
        for(int c=0;c<3;c++)
            for(int rr=0;rr<3;rr++)
                for(int k=0;k<3;k++)
                    r.m[c][rr] += m[k][rr] * o.m[c][k];
        return r;
    }
    Mat3 transposed() const {
        Mat3 r;
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) r.m[i][j]=m[j][i];
        return r;
    }
    float det() const {
        return m[0][0]*(m[1][1]*m[2][2]-m[2][1]*m[1][2])
              -m[1][0]*(m[0][1]*m[2][2]-m[2][1]*m[0][2])
              +m[2][0]*(m[0][1]*m[1][2]-m[1][1]*m[0][2]);
    }
    Mat3 inverse() const {
        float d = det();
        if(std::fabs(d) < 1e-12f) return identity();
        float inv = 1.f/d;
        Mat3 r;
        r.m[0][0] = (m[1][1]*m[2][2]-m[2][1]*m[1][2])*inv;
        r.m[1][0] =-(m[1][0]*m[2][2]-m[2][0]*m[1][2])*inv;
        r.m[2][0] = (m[1][0]*m[2][1]-m[2][0]*m[1][1])*inv;
        r.m[0][1] =-(m[0][1]*m[2][2]-m[2][1]*m[0][2])*inv;
        r.m[1][1] = (m[0][0]*m[2][2]-m[2][0]*m[0][2])*inv;
        r.m[2][1] =-(m[0][0]*m[2][1]-m[2][0]*m[0][1])*inv;
        r.m[0][2] = (m[0][1]*m[1][2]-m[1][1]*m[0][2])*inv;
        r.m[1][2] =-(m[0][0]*m[1][2]-m[1][0]*m[0][2])*inv;
        r.m[2][2] = (m[0][0]*m[1][1]-m[1][0]*m[0][1])*inv;
        return r;
    }
    Mat3 operator+(const Mat3& o) const {
        Mat3 r;
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) r.m[i][j]=m[i][j]+o.m[i][j];
        return r;
    }
    Mat3 operator*(float s) const {
        Mat3 r;
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) r.m[i][j]=m[i][j]*s;
        return r;
    }
};

// ─────────────────────────────────────────────────────────────────────────────
//  Quaternion
// ─────────────────────────────────────────────────────────────────────────────
struct Quat {
    float w, x, y, z;

    Quat() : w(1), x(0), y(0), z(0) {}
    Quat(float w, float x, float y, float z) : w(w), x(x), y(y), z(z) {}

    static Quat identity() { return {}; }
    static Quat fromAxisAngle(Vec3 axis, float angle) {
        axis = axis.normalised();
        float s = std::sin(angle*0.5f);
        return { std::cos(angle*0.5f), axis.x*s, axis.y*s, axis.z*s };
    }

    Quat operator*(const Quat& o) const {
        return { w*o.w - x*o.x - y*o.y - z*o.z,
                 w*o.x + x*o.w + y*o.z - z*o.y,
                 w*o.y - x*o.z + y*o.w + z*o.x,
                 w*o.z + x*o.y - y*o.x + z*o.w };
    }
    Quat conjugate() const { return {w,-x,-y,-z}; }
    float normSq()   const { return w*w+x*x+y*y+z*z; }
    Quat normalised() const {
        float n = std::sqrt(normSq());
        if(n<1e-12f) return identity();
        float inv=1.f/n;
        return {w*inv,x*inv,y*inv,z*inv};
    }
    // Rotate vector
    Vec3 rotate(const Vec3& v) const {
        Quat qv{0,v.x,v.y,v.z};
        Quat res = *this * qv * conjugate();
        return {res.x,res.y,res.z};
    }
    // Convert to rotation matrix
    Mat3 toMat3() const {
        float xx=x*x,yy=y*y,zz=z*z;
        float xy=x*y,xz=x*z,yz=y*z;
        float wx=w*x,wy=w*y,wz=w*z;
        Mat3 r;
        r.m[0][0]=1-2*(yy+zz); r.m[0][1]=2*(xy+wz);  r.m[0][2]=2*(xz-wy);
        r.m[1][0]=2*(xy-wz);   r.m[1][1]=1-2*(xx+zz); r.m[1][2]=2*(yz+wx);
        r.m[2][0]=2*(xz+wy);   r.m[2][1]=2*(yz-wx);   r.m[2][2]=1-2*(xx+yy);
        return r;
    }
    // Integrate angular velocity
    Quat integrated(const Vec3& omega, float dt) const {
        Quat dq{0, omega.x*dt, omega.y*dt, omega.z*dt};  // BUG: missing 0.5f factor, w should stay 0
        Quat q = *this + (*this * dq);
        return q.normalised();
    }
    Quat operator+(const Quat& o) const { return {w+o.w,x+o.x,y+o.y,z+o.z}; }
    Quat operator*(float s)       const { return {w*s,x*s,y*s,z*s}; }
};
