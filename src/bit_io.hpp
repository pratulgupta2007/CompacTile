#pragma once
// CompacTile V2.3 Pilot — Standalone Bit I/O, Hashing, and Packed-Array Primitives
// Zero external dependencies; portable C++20 (<bit>); bounds-checked load().

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace compactile {

using U32 = uint32_t;
using U64 = uint64_t;
using Hit = std::array<U32, 3>; // {seq_id, native_offset, strand}

struct TileHit {
    int64_t diag;
    U32 id;
    U32 strand;
};

static inline int base4_safe(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline U32 mix32(U32 x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

static inline U64 mix64(U64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline U64 rev64(U64 word, U32 len) {
    if (len == 0 || len > 32) return 0ULL;
    U64 x = ~word;
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);
#if defined(__GNUC__) || defined(__clang__)
    x = __builtin_bswap64(x);
#else
    x = ((x & 0x00FF00FF00FF00FFULL) << 8) | ((x >> 8) & 0x00FF00FF00FF00FFULL);
    x = ((x & 0x0000FFFF0000FFFFULL) << 16) | ((x >> 16) & 0x0000FFFF0000FFFFULL);
    x = (x << 32) | (x >> 32);
#endif
    return x >> (64u - 2u * len);
}

static inline U32 bits_for(U64 max_val) {
    if (max_val == 0) return 1u;
    return U32(std::bit_width(max_val));
}

// Checked vote-key packer: (seq_id, signed_diag, strand) -> uint64_t (overflow-safe for arbitrary int64_t diag)
static inline U64 pack_vote_key(U32 h, int64_t diag, U32 strand, int64_t diag_bias = (1LL << 30)) {
    if (diag_bias < 0 || diag_bias > (1LL << 32) ||
        h >= (1u << 31) || diag < -diag_bias || diag >= (1LL << 32) - diag_bias) {
        throw std::runtime_error("vote key out of packable range");
    }
    int64_t biased = diag + diag_bias;
    return (U64(h) << 33) | (U64(U32(biased)) << 1) | U64(strand & 1u);
}

template <typename T>
inline void put_val(std::ofstream& f, const T& v) {
    f.write(reinterpret_cast<const char*>(&v), sizeof(T));
}

template <typename T>
inline void get_val(std::ifstream& f, T& v) {
    f.read(reinterpret_cast<char*>(&v), sizeof(T));
}

template <typename T>
inline void dump_vec(std::ofstream& f, const std::vector<T>& v) {
    U64 n = v.size();
    put_val(f, n);
    if (n > 0) f.write(reinterpret_cast<const char*>(v.data()), std::streamsize(n * sizeof(T)));
}

template <typename T>
inline void take_vec(std::ifstream& f, std::vector<T>& v) {
    U64 n = 0;
    get_val(f, n);
    if (n > (std::numeric_limits<size_t>::max() / sizeof(T))) {
        throw std::runtime_error("corrupt vector length overflow");
    }
    auto cur_pos = f.tellg();
    f.seekg(0, std::ios::end);
    auto end_pos = f.tellg();
    f.seekg(cur_pos, std::ios::beg);
    if (cur_pos < 0 || end_pos < cur_pos || n * sizeof(T) > U64(end_pos - cur_pos)) {
        throw std::runtime_error("truncated vector payload in index file");
    }
    v.resize(size_t(n));
    if (n > 0) f.read(reinterpret_cast<char*>(v.data()), std::streamsize(n * sizeof(T)));
}

template <typename T>
struct FastRawBuf {
    static_assert(std::is_trivially_copyable_v<T>, "FastRawBuf requires trivially copyable T");
    T* data = nullptr;
    size_t len = 0;
    size_t cap = 0;

    FastRawBuf() = default;
    FastRawBuf(const FastRawBuf&) = delete;
    FastRawBuf& operator=(const FastRawBuf&) = delete;
    FastRawBuf(FastRawBuf&& o) noexcept : data(o.data), len(o.len), cap(o.cap) {
        o.data = nullptr; o.len = 0; o.cap = 0;
    }
    FastRawBuf& operator=(FastRawBuf&& o) noexcept {
        if (this != &o) {
            std::free(data);
            data = o.data; len = o.len; cap = o.cap;
            o.data = nullptr; o.len = 0; o.cap = 0;
        }
        return *this;
    }
    ~FastRawBuf() { std::free(data); }

    inline void clear() { len = 0; }

    inline void reserve_extra(size_t add) {
        if (add > std::numeric_limits<size_t>::max() - len) throw std::overflow_error("FastRawBuf size overflow");
        size_t need = len + add;
        if (need > cap) {
            size_t nc = (cap && cap <= std::numeric_limits<size_t>::max() / 2) ? std::max(need, cap * 2) : std::max(need, size_t(65536));
            if (nc > std::numeric_limits<size_t>::max() / sizeof(T)) throw std::overflow_error("FastRawBuf byte overflow");
            auto* p = static_cast<T*>(std::realloc(data, nc * sizeof(T)));
            if (!p) throw std::bad_alloc();
            data = p;
            cap = nc;
        }
    }

    inline T* reserve_append(size_t add) {
        reserve_extra(add);
        T* dst = data + len;
        len += add;
        return dst;
    }

    inline void push_back_unchecked(const T& v) {
        data[len++] = v;
    }

    inline void push_back(const T& v) {
        if (len == cap) reserve_extra(1);
        data[len++] = v;
    }
};

struct PackedWords64 {
    U64 count = 0;
    U32 width = 0;
    U64 val_mask = 0;
    std::vector<U64> words;

    static inline U64 make_mask(U32 w) {
        return (w == 0) ? 0ULL : ((w == 64) ? ~U64(0) : ((U64(1) << w) - 1ULL));
    }

    void clear() {
        count = 0; width = 0; val_mask = 0;
        std::vector<U64>().swap(words);
    }

    void reset_for_append(U32 w, size_t reserve_elems = 0) {
        if (w > 64) throw std::runtime_error("PackedWords64 width > 64");
        count = 0;
        width = w;
        val_mask = make_mask(w);
        words.clear();
        if (w > 0 && reserve_elems > 0) {
            if (U64(reserve_elems) > (std::numeric_limits<U64>::max() - 63ULL) / U64(w)) {
                throw std::overflow_error("PackedWords64 bit length overflow");
            }
            words.reserve(size_t((U64(reserve_elems) * w + 63ULL) / 64ULL) + 2);
        }
    }

    void allocate(size_t n, U32 w) {
        if (w > 64) throw std::runtime_error("PackedWords64 width > 64");
        if (w > 0 && U64(n) > (std::numeric_limits<U64>::max() - 63ULL) / U64(w)) {
            throw std::overflow_error("PackedWords64 bit length overflow");
        }
        count = n;
        width = w;
        val_mask = make_mask(w);
        size_t nw = (w == 0 || n == 0) ? 0 : size_t((U64(n) * w + 63ULL) / 64ULL) + 2;
        words.assign(nw, 0ULL);
    }

    inline void set(size_t idx, U64 val) {
        if (width == 0) return;
        val &= val_mask;
        U64 bit = U64(idx) * width;
        size_t pos = size_t(bit >> 6);
        unsigned sh = unsigned(bit & 63ULL);
        words[pos] |= val << sh;
        if (sh + width > 64) words[pos + 1] |= val >> (64 - sh);
    }
    inline void assign_at(size_t idx, U64 val) {
        if (width == 0) return;
        val &= val_mask;
        U64 bit = U64(idx) * width;
        size_t pos = size_t(bit >> 6);
        unsigned sh = unsigned(bit & 63ULL);
        words[pos] = (words[pos] & ~(val_mask << sh)) | (val << sh);
        if (sh + width > 64) words[pos + 1] = (words[pos + 1] & ~make_mask(sh + width - 64u)) | (val >> (64u - sh));
    }

    inline void push_back(U64 val) {
        size_t idx = size_t(count++);
        if (width == 0) return;
        U64 bit = U64(idx) * width;
        size_t pos = size_t(bit >> 6);
        if (pos + 2 >= words.size()) words.resize(std::max(pos + 3, words.size() + words.size() / 2 + 64), 0ULL);
        set(idx, val);
    }

    void shrink_to_exact() {
        size_t nw = (width == 0 || count == 0) ? 0 : size_t((count * width + 63ULL) / 64ULL) + 2;
        words.resize(nw, 0ULL);
        words.shrink_to_fit();
    }

    size_t byte_size() const {
        return words.size() * sizeof(U64);
    }

    inline const U64* word_ptr(size_t idx) const {
        return words.data() + size_t((U64(idx) * width) >> 6);
    }

    inline U64 at(size_t idx) const {
        if (width == 0) return 0;
        U64 bit = U64(idx) * width;
        size_t pos = size_t(bit >> 6);
        unsigned sh = unsigned(bit & 63ULL);
#if defined(__SIZEOF_INT128__)
        using U128 = unsigned __int128;
        U128 w = (U128(words[pos + 1]) << 64) | words[pos];
        return U64(w >> sh) & val_mask;
#else
        U64 r = words[pos] >> sh;
        if (sh + width > 64) r |= words[pos + 1] << (64 - sh);
        return r & val_mask;
#endif
    }

    void save(std::ofstream& f) const {
        put_val(f, count);
        put_val(f, width);
        dump_vec(f, words);
    }

    void load(std::ifstream& f, size_t expected_count, bool allow_zero_width = false) {
        get_val(f, count);
        get_val(f, width);
        take_vec(f, words);
        if (width > 64) throw std::runtime_error("corrupt PackedWords64 width");
        if (expected_count > 0 && width == 0 && !allow_zero_width) throw std::runtime_error("corrupt PackedWords64 zero width");
        if (count != expected_count) throw std::runtime_error("corrupt PackedWords64 count");
        if (width > 0 && count > (std::numeric_limits<U64>::max() - 63ULL) / U64(width)) {
            throw std::runtime_error("corrupt PackedWords64 bit length overflow");
        }
        size_t min_words = (width == 0 || count == 0) ? 0 : size_t((count * width + 63ULL) / 64ULL) + 2;
        if (words.size() < min_words) throw std::runtime_error("corrupt PackedWords64 buffer");
        val_mask = make_mask(width);
    }
};

struct CladeBitWriter {
    std::vector<U64> words;
    size_t nbits = 0;

    inline void clear() {
        words.clear();
        nbits = 0;
    }

    inline void put_bits(U64 val, U32 w) {
        if (w == 0) return;
        size_t pos = nbits >> 6;
        unsigned sh = unsigned(nbits & 63);
        if (pos + 2 >= words.size()) {
            words.resize(std::max(pos + 3, words.size() + (words.size() >> 1) + 16), 0ULL);
        }
        words[pos] |= val << sh;
        if (sh + w > 64) words[pos + 1] |= val >> (64 - sh);
        nbits += w;
    }

    inline void put_gamma(U64 x) {
        if (x >= (1ULL << 63) - 1ULL) throw std::runtime_error("gamma value overflow");
        U64 v = x + 1ULL;
        U32 z = U32(std::bit_width(v) - 1);
        put_bits(0, z);
        put_bits(1, 1);
        if (z) put_bits(v & ((1ULL << z) - 1ULL), z);
    }

    inline void put_svar(int64_t d) {
        put_gamma((U64(d) << 1) ^ U64(d >> 63));
    }

    void trim_to_exact(size_t pad_words = 2) {
        size_t nw = (nbits == 0) ? 0 : size_t((nbits + 63) / 64) + pad_words;
        words.resize(nw, 0ULL);
        words.shrink_to_fit();
    }
};

struct CladeBitReader {
    const U64* words;
    size_t bit;

    inline U64 peek64() const {
        size_t pos = bit >> 6;
        unsigned sh = unsigned(bit & 63);
#if defined(__SIZEOF_INT128__)
        using U128 = unsigned __int128;
        U128 w = (U128(words[pos + 1]) << 64) | words[pos];
        return U64(w >> sh);
#else
        U64 r = words[pos] >> sh;
        if (sh) r |= words[pos + 1] << (64 - sh);
        return r;
#endif
    }

    inline U64 get_bits(U32 w) {
        if (w == 0) return 0;
        U64 r = peek64();
        bit += w;
        return (w == 64) ? r : (r & ((U64(1) << w) - 1ULL));
    }

    inline U64 get_gamma() {
        U64 w = peek64();
        U32 z = U32(std::countr_zero(w));
        if (z <= 31u) {
            U64 m = (1ULL << z) - 1ULL;
            bit += 2u * z + 1u;
            return ((w >> (z + 1u)) & m) + m;
        }
        bit += z + 1u;
        return ((1ULL << z) | get_bits(z)) - 1ULL;
    }

    inline int64_t get_svar() {
        U64 zz = get_gamma();
        return int64_t((zz >> 1) ^ (~(zz & 1ULL) + 1ULL));
    }
};

// Bounds-checked reader for untrusted load() streams (prevents OOB & countr_zero(0) UB)
struct SafeBitReader {
    const U64* words;
    size_t nwords;
    size_t bit;

    inline U64 get_bits(U32 w) {
        if (w == 0) return 0;
        if (w > 64) throw std::runtime_error("corrupt bit width");
        size_t pos = bit >> 6;
        unsigned sh = unsigned(bit & 63);
        if (pos >= nwords || (sh + w > 64 && pos + 1 >= nwords)) {
            throw std::runtime_error("truncated bitstream in index file");
        }
        U64 r = words[pos] >> sh;
        if (sh + w > 64) r |= words[pos + 1] << (64 - sh);
        bit += w;
        return (w == 64) ? r : (r & ((U64(1) << w) - 1ULL));
    }

    inline U64 get_gamma() {
        size_t pos = bit >> 6;
        unsigned sh = unsigned(bit & 63);
        if (pos >= nwords) throw std::runtime_error("truncated gamma in index file");
        U64 w = words[pos] >> sh;
        if (sh && pos + 1 < nwords) w |= words[pos + 1] << (64 - sh);
        if (w == 0) throw std::runtime_error("corrupt zero-word gamma in index file");
        U32 z = U32(std::countr_zero(w));
        if (z > 62) throw std::runtime_error("corrupt oversized gamma in index file");
        bit += z + 1;
        if (z == 0) return 0;
        return ((1ULL << z) | get_bits(z)) - 1ULL;
    }

    inline int64_t get_svar() {
        U64 zz = get_gamma();
        return int64_t((zz >> 1) ^ (~(zz & 1ULL) + 1ULL));
    }
};

// Fast single-unaligned-load 57-bit bitstream reader for hot Layer-3 decoding (requires >=2 zero pad words)
struct FastBR57 {
    const uint8_t* bytes;
    size_t bit;

    inline U64 peek57() const {
        U64 w;
        std::memcpy(&w, bytes + (bit >> 3), 8);
        return w >> (bit & 7u);
    }

    inline U64 get_bits(U32 w) {
        if (w == 0) return 0;
        if (__builtin_expect(w <= 57u, 1)) {
            U64 r = peek57();
            bit += w;
            return r & ((1ULL << w) - 1ULL);
        }
        U64 lo = get_bits(32u);
        U64 hi = get_bits(w - 32u);
        return lo | (hi << 32);
    }

    inline U64 get_gamma() {
        U64 w = peek57();
        U32 z = U32(std::countr_zero(w));
        if (__builtin_expect(z <= 28u, 1)) {
            U64 m = (1ULL << z) - 1ULL;
            bit += 2u * z + 1u;
            return ((w >> (z + 1u)) & m) + m;
        }
        bit += z + 1u;
        return ((1ULL << z) | get_bits(z)) - 1ULL;
    }

    inline int64_t get_svar() {
        U64 zz = get_gamma();
        return int64_t((zz >> 1) ^ (~(zz & 1ULL) + 1ULL));
    }
};

static inline U64 get_bits_u64(const U64* w, U64 bit, U32 width) {
    if (width == 0) return 0ULL;
    size_t wi = size_t(bit >> 6);
    U32 bo = U32(bit & 63ULL);
    U64 v = w[wi] >> bo;
    if (bo + width > 64u) v |= (w[wi + 1] << (64u - bo));
    return (width == 64u) ? v : (v & ((1ULL << width) - 1ULL));
}

static inline U32 gamma_bits(U64 x) {
    return 2u * bits_for(x + 1ULL) - 1u;
}

static inline U32 choose_opt_occ_bits(const std::vector<U64>& occs, U32 max_b = 32u) {
    if (occs.empty()) return 1u;
    U64 mx = 0;
    for (U64 v : occs) if (v > mx) mx = v;
    U32 hi = std::min<U32>(max_b, bits_for(mx));
    U32 best_b = std::max<U32>(1u, hi);
    U64 best_bits = UINT64_MAX;
    for (U32 b = 1u; b <= hi; ++b) {
        U64 mask = (b == 64u) ? ~U64(0) : ((1ULL << b) - 1ULL);
        U64 ov = 0;
        for (U64 v : occs) if (v >= mask && b < hi) ++ov;
        U64 cost = U64(occs.size()) * b + ov * 128ULL;
        if (cost < best_bits) { best_bits = cost; best_b = b; }
    }
    return best_b;
}

// Streaming 64-bit whole-file integrity checksum (verifies bytes [0, nbytes) in 1 MiB blocks, 0 RAM spike)
static inline U64 compute_file_checksum_u64(const std::string& path, U64 nbytes) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open file for checksum: " + path);
    static constexpr size_t BUF_SZ = 65536u;
    uint8_t buf[BUF_SZ];
    U64 h1 = 0x243f6a8885a308d3ULL ^ mix64(nbytes);
    U64 h2 = 0x13198a2e03707344ULL ^ mix64(nbytes * 0x9e3779b97f4a7c15ULL);
    U64 rem = nbytes;
    while (rem > 0) {
        size_t chunk = size_t(std::min<U64>(rem, BUF_SZ));
        in.read(reinterpret_cast<char*>(buf), std::streamsize(chunk));
        if (size_t(in.gcount()) != chunk) throw std::runtime_error("truncated file during checksum verification");
        size_t i = 0;
        for (; i + 8 <= chunk; i += 8) {
            U64 w;
            std::memcpy(&w, buf + i, 8);
            h1 = mix64(h1 ^ w);
            h2 = (h2 * 1099511628211ULL) ^ (w + 0x9e3779b97f4a7c15ULL);
        }
        if (i < chunk) {
            U64 w = 0;
            for (size_t j = 0; i + j < chunk; ++j) w |= U64(buf[i + j]) << (8u * j);
            h1 = mix64(h1 ^ w);
            h2 = (h2 * 1099511628211ULL) ^ (w + 0x517cc1b727220a95ULL);
        }
        rem -= chunk;
    }
    return mix64(h1 ^ mix64(h2 ^ nbytes));
}

} // namespace compactile
