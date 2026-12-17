// Block 3F: Multi-Core Shared-Index L3-Cache Contention Benchmark (Symmetric Fairness Check 3)
// Times read-only shared-index unsorted Locate across 1, 2, 4, and 8 threads for ALL comparators
// identically (clmt_packed, clmt_decoded, cdc_decoded, pf2_dense, move_rlzsa, move_move).
#include "index.inc"
#include "move_api.hpp"
#include <cstdlib>
#include <thread>

extern "C" {
void dense_close(void*);
void* dense_open(const char*);
void dense_buffer(const void*, const char*, void*, Tuple* (*)(void*, size_t));
}

struct RawTupleBuf {
    Tuple* data = nullptr; size_t len = 0, cap = 0;
    ~RawTupleBuf() { free(data); }
    Tuple* alloc_uninit(size_t n) {
        if (n > cap) {
            size_t nc = max(n, cap ? cap * 2 : size_t(4096));
            auto* p = static_cast<Tuple*>(realloc(data, nc * sizeof(Tuple)));
            if (!p) throw bad_alloc();
            data = p; cap = nc;
        }
        len = n; return data;
    }
};

Tuple* allocate_hits_mt(void* ctx, size_t n) {
    return static_cast<RawTupleBuf*>(ctx)->alloc_uninit(n);
}

static inline V smix64(V x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "usage: bench_multicore <arm> <index> <queries> <threads> <reps>\n";
        return 2;
    }
    string arm = argv[1], file = argv[2], qfile = argv[3];
    int n_threads = stoi(argv[4]);
    int n_reps = stoi(argv[5]);
    auto queries = lines(qfile);

    Index idx;
    unique_ptr<MoveBackend> mv;
    void* pf = nullptr;
    if (arm == "move_rlzsa") mv.reset(open_move("rlz", file));
    else if (arm == "move_move") mv.reset(open_move("move", file));
    else if (arm == "pf2_dense") pf = dense_open(file.c_str());
    else idx.load(file);

    size_t nq = queries.size();
    for (int rep = 0; rep < n_reps; ++rep) {
        vector<V> th_hits(n_threads, 0), th_sum(n_threads, 0), th_xor(n_threads, 0);
        double t0 = now();
        vector<thread> pool;
        pool.reserve(n_threads);
        for (int tid = 0; tid < n_threads; ++tid) {
            size_t b = (nq * tid) / n_threads;
            size_t e = (nq * (tid + 1)) / n_threads;
            pool.emplace_back([&, tid, b, e]() {
                vector<Tuple> vec_hits;
                RawTupleBuf pf_buf;
                V loc_hits = 0, loc_sum = 0, loc_xor = 0;
                for (size_t qi = b; qi < e; ++qi) {
                    const string& q = queries[qi];
                    const Tuple* ptr = nullptr;
                    size_t len = 0;
                    if (pf) {
                        pf_buf.len = 0;
                        dense_buffer(pf, q.data(), &pf_buf, allocate_hits_mt);
                        ptr = pf_buf.data; len = pf_buf.len;
                    } else if (mv) {
                        vec_hits.clear();
                        mv->lookup(q, 0, vec_hits);
                        mv->lookup(rc(q), 1, vec_hits);
                        ptr = vec_hits.data(); len = vec_hits.size();
                    } else {
                        vec_hits.clear();
                        U key = code(q);
                        idx.find(key, 0, vec_hits);
                        idx.find(rev(key), 1, vec_hits);
                        ptr = vec_hits.data(); len = vec_hits.size();
                    }
                    loc_hits += len;
                    V qs = 0, qx = 0;
                    for (size_t i = 0; i < len; ++i) {
                        auto h = ptr[i];
                        V z = smix64((V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2]));
                        qs += z; qx ^= z;
                    }
                    V qtag = smix64(V(qi) ^ qs ^ (V(len) << 17));
                    loc_sum += qtag;
                    loc_xor ^= smix64(qx ^ V(qi));
                }
                th_hits[tid] = loc_hits; th_sum[tid] = loc_sum; th_xor[tid] = loc_xor;
            });
        }
        for (auto& th : pool) th.join();
        double dt = now() - t0;
        V tot_hits = 0, tot_sum = 0, tot_xor = 0;
        for (int tid = 0; tid < n_threads; ++tid) {
            tot_hits += th_hits[tid]; tot_sum += th_sum[tid]; tot_xor ^= th_xor[tid];
        }
        cout << fixed << setprecision(6)
             << "MT arm=" << arm << " threads=" << n_threads << " rep=" << rep
             << " query_s=" << dt << " hits=" << tot_hits << " digest=" << (tot_sum ^ tot_xor) << "\n";
    }
    if (pf) dense_close(pf);
    return 0;
}
