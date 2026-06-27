#ifndef AP_FIXED_MOCK_H
#define AP_FIXED_MOCK_H

#include <iostream>
#include <cmath>
#include <stdint.h>

template<int W, int I>
class ap_fixed {
private:
    int64_t V; // Underlying integer representation

    static const int F = W - I;
    
    // Private constructor from raw integer representation
    explicit ap_fixed(int64_t raw, bool) : V(raw) {}

    // Mask for W bits
    static const int64_t MASK = (W >= 64) ? ~0ULL : ((1ULL << W) - 1ULL);
    static const int64_t SIGN_BIT = 1ULL << (W - 1);

    // Convert raw bits to signed value
    static int64_t sign_extend(int64_t val) {
        if (val & SIGN_BIT) {
            return val | ~MASK;
        }
        return val & MASK;
    }

public:
    // Constructors
    ap_fixed() : V(0) {}
    
    ap_fixed(double v) {
        double scaled = v * std::pow(2.0, F);
        // Truncate towards minus infinity (floor)
        int64_t raw = (int64_t)std::floor(scaled);
        V = sign_extend(raw & MASK);
    }
    
    ap_fixed(float v) {
        float scaled = v * std::pow(2.0f, F);
        int64_t raw = (int64_t)std::floor(scaled);
        V = sign_extend(raw & MASK);
    }
    
    ap_fixed(int v) {
        int64_t raw = (int64_t)v << F;
        V = sign_extend(raw & MASK);
    }
    
    ap_fixed(const ap_fixed& other) : V(other.V) {}
    ap_fixed& operator=(const ap_fixed& other) {
        V = other.V;
        return *this;
    }
    
    double to_double() const {
        return (double)V / std::pow(2.0, F);
    }
    float to_float() const {
        return (float)V / std::pow(2.0f, F);
    }
    int to_int() const {
        return V >> F;
    }

    operator double() const { return to_double(); }
    operator float() const { return to_float(); }
    operator int() const { return to_int(); }
    
    ap_fixed operator-() const {
        int64_t neg_raw = -V;
        return ap_fixed(sign_extend(neg_raw & MASK), true);
    }
    
    ap_fixed operator+(const ap_fixed& r) const {
        int64_t sum_raw = V + r.V;
        return ap_fixed(sign_extend(sum_raw & MASK), true);
    }
    
    ap_fixed operator-(const ap_fixed& r) const {
        int64_t diff_raw = V - r.V;
        return ap_fixed(sign_extend(diff_raw & MASK), true);
    }
    
    ap_fixed operator*(const ap_fixed& r) const {
        #ifdef __SIZEOF_INT128__
        typedef __int128_t int128_t;
        #else
        typedef int64_t int128_t; // Fallback
        #endif
        int128_t prod = (int128_t)V * (int128_t)r.V;
        int128_t shifted = prod >> F;
        return ap_fixed(sign_extend((int64_t)shifted & MASK), true);
    }
    
    ap_fixed operator/(const ap_fixed& r) const {
        if (r.V == 0) {
            // Return max positive value for division by zero
            int64_t max_val = (1ULL << (W - 1)) - 1;
            return ap_fixed(max_val, true);
        }
        #ifdef __SIZEOF_INT128__
        typedef __int128_t int128_t;
        #else
        typedef int64_t int128_t;
        #endif
        int128_t num = (int128_t)V << F;
        int128_t quotient = num / r.V;
        return ap_fixed(sign_extend((int64_t)quotient & MASK), true);
    }
    
    ap_fixed& operator+=(const ap_fixed& r) {
        V = sign_extend((V + r.V) & MASK);
        return *this;
    }
    ap_fixed& operator-=(const ap_fixed& r) {
        V = sign_extend((V - r.V) & MASK);
        return *this;
    }
    ap_fixed& operator*=(const ap_fixed& r) {
        #ifdef __SIZEOF_INT128__
        typedef __int128_t int128_t;
        #else
        typedef int64_t int128_t;
        #endif
        int128_t prod = (int128_t)V * (int128_t)r.V;
        V = sign_extend((int64_t)(prod >> F) & MASK);
        return *this;
    }
    ap_fixed& operator/=(const ap_fixed& r) {
        if (r.V == 0) {
            V = (1ULL << (W - 1)) - 1;
        } else {
            #ifdef __SIZEOF_INT128__
            typedef __int128_t int128_t;
            #else
            typedef int64_t int128_t;
            #endif
            int128_t num = (int128_t)V << F;
            V = sign_extend((int64_t)(num / r.V) & MASK);
        }
        return *this;
    }
    
    bool operator==(const ap_fixed& r) const { return V == r.V; }
    bool operator!=(const ap_fixed& r) const { return V != r.V; }
    bool operator<(const ap_fixed& r) const { return V < r.V; }
    bool operator>(const ap_fixed& r) const { return V > r.V; }
    bool operator<=(const ap_fixed& r) const { return V <= r.V; }
    bool operator>=(const ap_fixed& r) const { return V >= r.V; }
    
    friend std::ostream& operator<<(std::ostream& os, const ap_fixed& x) {
        os << x.to_double();
        return os;
    }
};

#endif // AP_FIXED_MOCK_H
