#include "move_t1k_api.hpp"
#include <move_r/move_r.hpp>
#include <algorithm>
#include <fstream>
#include <stdexcept>
using namespace std;

template <auto support>
struct T1KLocator final : MoveT1KBackend {
    move_r<support> index;
    vector<uint32_t> starts, pages;
    explicit T1KLocator(const string& path) {
        ifstream in(path, ios::binary);
        in.exceptions(ios::badbit | ios::failbit);
        index.load(in);
        ifstream bounds(path + ".bounds", ios::binary | ios::ate);
        bounds.exceptions(ios::badbit | ios::failbit);
        starts.resize(size_t(bounds.tellg()) / 4);
        bounds.seekg(0);
        bounds.read((char*)starts.data(), starts.size() * 4);
        for (uint64_t x = 0; x < starts.back(); x += 256)
            pages.push_back(uint32_t(upper_bound(starts.begin(), starts.end(), x) - starts.begin() - 1));
    }
    uint64_t count(const string& q) const override {
        return index.count(q);
    }
    void locate(const string& q, vector<array<uint32_t, 3>>& out) const override {
        index.locate(q, [&](uint64_t, uint64_t pos) {
            auto r = pages[pos >> 8];
            while (starts[r + 1] <= pos) ++r;
            out.push_back({r, uint32_t(pos - starts[r]), 0});
        });
    }
};

MoveT1KBackend* open_move_t1k(const string& mode, const string& path) {
    if (mode == "rlz") return new T1KLocator<_locate_rlzsa>(path);
    if (mode == "move") return new T1KLocator<_locate_move>(path);
    throw runtime_error("unknown move mode: " + mode);
}

template <auto support>
static void serialize_move(string& text, const string& path) {
    move_r<support> index(text, {.num_threads = 1});
    ofstream out(path, ios::binary);
    out.exceptions(ios::badbit | ios::failbit);
    index.serialize(out);
}

void build_move_t1k(const string& mode, const string& path, const vector<string>& runs) {
    vector<uint32_t> starts;
    string text;
    for (const auto& s : runs) {
        if (text.size() + s.size() + 1 >= UINT32_MAX) throw runtime_error("runs too large");
        starts.push_back(uint32_t(text.size()));
        text += s;
        text += '|';
    }
    starts.push_back(uint32_t(text.size()));
    ofstream out(path + ".bounds", ios::binary);
    out.exceptions(ios::badbit | ios::failbit);
    out.write((const char*)starts.data(), starts.size() * 4);
    out.close();
    if (mode == "rlz") serialize_move<_locate_rlzsa>(text, path);
    else if (mode == "move") serialize_move<_locate_move>(text, path);
    else throw runtime_error("unknown move mode: " + mode);
}
