#ifndef NAN_CHECK_H
#define NAN_CHECK_H

#include <cstdint>
#include <cstring>

inline bool is_nan(double x) {
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  
  return (bits & 0x7FF0000000000000ULL) == 0x7FF0000000000000ULL
  && (bits & 0x000FFFFFFFFFFFFFULL) != 0ULL;
}

inline bool is_finite(double x) {
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  
  return (bits & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
}

inline bool is_inf(double x) {
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  
  return (bits & 0x7FFFFFFFFFFFFFFFULL) == 0x7FF0000000000000ULL;
}

inline bool is_pos_inf(double x) {
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  return bits == 0x7FF0000000000000ULL;
}

inline bool is_neg_inf(double x) {
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  return bits == 0xFFF0000000000000ULL;
}

#endif 
