// Multi-core shared-index scaling benchmark (1 / 4 / 8 concurrent query threads)
// Persistent std::barrier-synchronized worker pool pinned to physical cores 0..nt-1,
// pre-allocated thread-local buffers, native 2-bit u64 PF2 FFI, pure cyclic rotation,
// and 1 un-timed warmup pass per (task, threads).
#include "clade_origins.hpp"
#include <atomic>
#include <barrier>
#include <iomanip>
#include <map>
#include <pthread.h>
#include <sched.h>
#include <thread>

using namespace std;
using namespace tessv2;

extern "C" {
    void* dense_open(const char* path);
    void dense_close(void* p);
    size_t dense_count_u64_k(const void* p, uint64_t fw_u64, size_t klen);
    void dense_buffer_u64_k(const void* p, uint64_t fw_u64, size_t klen, void* ctx, Hit* (*alloc)(void*, size_t));
}

static inline V code64_pf2(string_view s) {
    V w = 0;
    for (size_t i = s.size(); i-- > 0;) w = (w << 2) | V(base4(s[i]));
    return w;
}

static Hit* alloc_hits_pf(void* ctx, size_t n) {
    return static_cast<FastRawBuf<Hit>*>(ctx)->alloc_uninit(n);
}

static void order_hits_span(Hit* data, size_t n, FastRawBuf<Hit>& scratch) {
    if (n <= 1) return;
    if (n < 512) { sort(data, data + n); return; }
    Hit* buf = scratch.alloc_uninit(n);
    auto key_of = [](const Hit& h) -> V { return (V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2] & 1u); };
    V all_or = 0, first_k = key_of(data[0]);
    for (size_t i = 1; i < n; ++i) all_or |= (key_of(data[i]) ^ first_k);
    if (!all_or) return;
    Hit *src = data, *dst = buf;
    for (int sh = 0; sh < 64; sh += 10) {
        if (((all_or >> sh) & 1023ULL) == 0) continue;
        size_t cnt[1024] = {};
        for (size_t i = 0; i < n; ++i) ++cnt[(key_of(src[i]) >> sh) & 1023ULL];
        size_t sum = 0;
        for (size_t b = 0; b < 1024; ++b) { size_t c = cnt[b]; cnt[b] = sum; sum += c; }
        for (size_t i = 0; i < n; ++i) dst[cnt[(key_of(src[i]) >> sh) & 1023ULL]++] = src[i];
        swap(src, dst);
    }
    if (src != data) memcpy(data, src, n * sizeof(Hit));
}

static vector<string> read_q(const string& p) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> out; string s;
    while (getline(f, s)) { if (!s.empty() && s.back() == '\r') s.pop_back(); if (!s.empty()) out.push_back(s); }
    return out;
}

static double median_val(vector<double> v) {
    sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static double peak_vmhwm_mib() {
    ifstream f("/proc/self/status");
    string ln;
    while (getline(f, ln)) {
        if (ln.rfind("VmHWM:", 0) == 0) {
            size_t p = ln.find_first_of("0123456789");
            if (p != string::npos) return stod(ln.substr(p)) / 1024.0;
        }
    }
    return -1.0;
}

int main(int argc, char** argv) {
    if (argc >= 6 && string(argv[1]) == "--rss8") {
        // Standalone 8-thread VmHWM RSS measurement for one arm (clade | flat | pf2)
        string arm = argv[2], path = argv[3];
        U klen = U(stoul(argv[4]));
        auto qs = read_q(argv[5]);
        CladeIndexV2 clade; IndexV2 flat; void* pf = nullptr;
        if (arm == "clade") clade.load(path, true);
        else if (arm == "flat") flat.load(path, true);
        else if (arm == "pf2") pf = dense_open(path.c_str());
        else throw runtime_error("bad --rss8 arm: " + arm);
        double load_hwm = peak_vmhwm_mib();
        atomic<size_t> next_idx{0}; atomic<V> grand{0};
        vector<thread> pool;
        for (int t = 0; t < 8; ++t) {
            pool.emplace_back([&, t]() {
                cpu_set_t mask; CPU_ZERO(&mask); CPU_SET(t, &mask);
                pthread_setaffinity_np(pthread_self(), sizeof(mask), &mask);
                FastRawBuf<Hit> hc, pf_buf; vector<Hit> hf;
                hc.alloc_uninit(4096); pf_buf.alloc_uninit(4096); hf.reserve(4096);
                V loc = 0;
                while (true) {
                    size_t s = next_idx.fetch_add(256, memory_order_relaxed);
                    if (s >= qs.size()) break;
                    size_t e = min(qs.size(), s + 256);
                    for (size_t i = s; i < e; ++i) {
                        if (arm == "clade") { hc.clear(); clade.find_both(code64(qs[i]), hc); loc += hc.len; }
                        else if (arm == "flat") { hf.clear(); flat.find_both(code64(qs[i]), hf); loc += hf.size(); }
                        else { pf_buf.len = 0; dense_buffer_u64_k(pf, code64_pf2(qs[i]), klen, &pf_buf, alloc_hits_pf); loc += pf_buf.len; }
                    }
                }
                grand.fetch_add(loc, memory_order_relaxed);
            });
        }
        for (auto& th : pool) th.join();
        double peak_hwm = peak_vmhwm_mib();
        if (pf) dense_close(pf);
        cout << fixed << setprecision(3) << "MC_RSS8 arm=" << arm << " load_hwm_mib=" << load_hwm
             << " peak_hwm_mib=" << peak_hwm << " hits=" << grand.load() << "\n";
        return 0;
    }
    if (argc < 7) {
        cerr << "usage: bench_multicore_clade <clade.tlv4> <flat.idx> <pf2_dir> <k> <queries.txt> <absent.txt> [reps=3]\n";
        return 2;
    }
    string cl_p = argv[1], fl_p = argv[2], pf2_p = argv[3];
    U klen = U(stoul(argv[4]));
    auto qs = read_q(argv[5]);
    auto abs_qs = read_q(argv[6]);
    int reps = (argc >= 8) ? stoi(argv[7]) : 3;

    CladeIndexV2 clade; clade.load(cl_p, true);
    IndexV2 flat; flat.load(fl_p, true);
    void* pf = dense_open(pf2_p.c_str());
    if (!pf) throw runtime_error("dense_open failed");

    // Filter absent queries consistently (drop non-absent so all engines see identical sets)
    {
        vector<string> clean; clean.reserve(abs_qs.size());
        for (const auto& q : abs_qs) {
            V c = clade.count_both(code64(q));
            if (c == 0) clean.push_back(q);
        }
        abs_qs = move(clean);
    }

    const vector<string> arms = {"CLMT_clade", "CLMT_flat", "PF2_dense"};
    const vector<int> thread_counts = {1, 4, 8};
    const vector<string> tasks = {"locate_sorted", "locate_unsorted", "count", "absent"};

    for (int nt : thread_counts) {
        // Persistent pinned worker pool for this thread count (zero spawn/join or buffer malloc inside timing!)
        barrier sync_start(nt + 1);
        barrier sync_end(nt + 1);
        atomic<bool> stop_pool{false};
        atomic<size_t> next_idx{0};
        atomic<V> grand_tot{0};

        int cur_task_id = 0; // 0=locate_sorted, 1=locate_unsorted, 2=count, 3=absent
        int cur_arm_id = 0;  // 0=CLMT_clade, 1=CLMT_flat, 2=PF2_dense
        const vector<string>* cur_work = &qs;
        size_t cur_chunk = 256;

        vector<thread> pool;
        pool.reserve(nt);
        for (int ti = 0; ti < nt; ++ti) {
            pool.emplace_back([&, ti]() {
                cpu_set_t cpuset;
                CPU_ZERO(&cpuset);
                CPU_SET(ti, &cpuset);
                pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &cpuset);

                FastRawBuf<Hit> hc, pf_buf, scratch;
                vector<Hit> hf;
                hf.reserve(4096);
                hc.alloc_uninit(4096); hc.clear();
                pf_buf.alloc_uninit(4096); pf_buf.clear();
                scratch.alloc_uninit(4096); scratch.clear();

                while (true) {
                    sync_start.arrive_and_wait();
                    if (stop_pool.load(memory_order_relaxed)) break;
                    const auto& work = *cur_work;
                    const size_t NQ = work.size();
                    const size_t CHUNK = cur_chunk;
                    const int tid = cur_task_id;
                    const int aid = cur_arm_id;
                    const bool ds = (tid == 0);
                    V loc_tot = 0;

                    while (true) {
                        size_t s = next_idx.fetch_add(CHUNK, memory_order_relaxed);
                        if (s >= NQ) break;
                        size_t e = min(NQ, s + CHUNK);
                        if (tid <= 1) {
                            if (aid == 0) {
                                for (size_t i = s; i < e; ++i) {
                                    hc.clear(); clade.find_both(code64(work[i]), hc);
                                    if (ds) order_hits_span(hc.data, hc.len, scratch);
                                    loc_tot += hc.len;
                                }
                            } else if (aid == 1) {
                                for (size_t i = s; i < e; ++i) {
                                    hf.clear(); flat.find_both(code64(work[i]), hf);
                                    if (ds) order_hits_span(hf.data(), hf.size(), scratch);
                                    loc_tot += hf.size();
                                }
                            } else {
                                for (size_t i = s; i < e; ++i) {
                                    pf_buf.len = 0; dense_buffer_u64_k(pf, code64_pf2(work[i]), klen, &pf_buf, alloc_hits_pf);
                                    if (ds) order_hits_span(pf_buf.data, pf_buf.len, scratch);
                                    loc_tot += pf_buf.len;
                                }
                            }
                        } else {
                            if (aid == 0) {
                                for (size_t i = s; i < e; ++i) loc_tot += clade.count_both(code64(work[i]));
                            } else if (aid == 1) {
                                for (size_t i = s; i < e; ++i) loc_tot += flat.count_both(code64(work[i]));
                            } else {
                                for (size_t i = s; i < e; ++i) loc_tot += dense_count_u64_k(pf, code64_pf2(work[i]), klen);
                            }
                        }
                    }
                    grand_tot.fetch_add(loc_tot, memory_order_relaxed);
                    sync_end.arrive_and_wait();
                }
            });
        }

        auto run_barrier_batch = [&](int tid, int aid, double& dt_out) -> V {
            cur_task_id = tid;
            cur_arm_id = aid;
            cur_work = (tid == 3) ? &abs_qs : &qs;
            cur_chunk = (tid >= 2) ? 4096 : 256;
            next_idx.store(0, memory_order_relaxed);
            grand_tot.store(0, memory_order_relaxed);
            double t0 = now_s();
            sync_start.arrive_and_wait();
            sync_end.arrive_and_wait();
            dt_out = now_s() - t0;
            return grand_tot.load(memory_order_relaxed);
        };

        for (int tid = 0; tid < 4; ++tid) {
            const string& task = tasks[tid];
            // 1 un-timed warmup pass across all arms
            V warm_ref = 0;
            for (int aid = 0; aid < 3; ++aid) {
                double dummy = 0;
                V tot = run_barrier_batch(tid, aid, dummy);
                if (aid == 0) warm_ref = tot;
                else if (tot != warm_ref) throw runtime_error("MULTICORE WARMUP HIT MISMATCH on " + task);
            }
            if (tid == 3 && warm_ref != 0) throw runtime_error("MULTICORE WARMUP ABSENT NONZERO");

            map<string, vector<double>> times;
            map<string, V> totals;
            for (int r = 0; r < reps; ++r) {
                vector<int> order = {0, 1, 2};
                rotate(order.begin(), order.begin() + (r % 3), order.end());
                for (int aid : order) {
                    double dt = 0;
                    V tot = run_barrier_batch(tid, aid, dt);
                    if (tot != warm_ref) throw runtime_error("MULTICORE REP HIT MISMATCH on " + task);
                    times[arms[aid]].push_back(dt);
                    totals[arms[aid]] = tot;
                }
            }
            for (const auto& arm : arms) {
                auto tv = times[arm];
                sort(tv.begin(), tv.end());
                double med = median_val(times[arm]);
                cout << fixed << setprecision(6)
                     << "MC_SUMMARY task=" << task << " threads=" << nt << " arm=" << arm
                     << " median_s=" << med << " min_s=" << tv.front() << " max_s=" << tv.back()
                     << " hits=" << totals[arm] << "\n";
            }
        }

        stop_pool.store(true, memory_order_relaxed);
        sync_start.arrive_and_wait();
        for (auto& th : pool) th.join();
    }
    dense_close(pf);
    return 0;
}
