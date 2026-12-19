#include "clade_origins.hpp"
#include <map>
using namespace std;
using namespace tessv2;
// Inputs: normalized single-line FASTA, one query per line, TLV4 path, odd k.
// One independent rolling scan per batch bounds peak memory. No calls to index
// code in the truth path.
int main(int argc, char **argv) {
  if (argc != 5)
    return 2;
  U k = stoi(argv[4]);
  if (k > 31 || !(k & 1))
    return 2;
  ifstream in(argv[1]), qf(argv[2]);
  vector<string> refs;
  string line;
  while (getline(in, line)) {
    if (line.empty() || line[0] != '>' || !getline(in, line))
      return 3;
    refs.push_back(line);
  }
  map<string, U> mult;
  size_t n = 0;
  while (qf >> line) {
    if (line.size() != k)
      return 4;
    ++mult[line];
    ++n;
  }
  if (!n || refs.empty())
    return 5;
  CladeIndexV2 ix;
  ix.load(argv[3], true);
  FastRawBuf<Hit> buf;
  V total = 0, distincthits = 0, negative = 0, reverse = 0;
  const string dna = "ACGT";
  const V mask = (1ULL << (2 * k)) - 1;
  auto it = mult.begin();
  int passes = 0;
  while (it != mult.end()) {
    unordered_map<V, vector<Hit>> truth;
    vector<pair<string, U>> batch;
    V bound = 0;
    while (it != mult.end() && bound < 7500000) {
      auto [word, copies] = *it++;
      batch.emplace_back(word, copies);
      V q = 0;
      for (char c : word) {
        auto rank = dna.find(c);
        if (rank == string::npos)
          return 6;
        q = q * 4 + rank;
      }
      truth[q];
      bound += ix.count_both(code64(word));
    }
    ++passes;
    for (U h = 0; h < refs.size(); ++h) {
      V f = 0, b = 0;
      U p = 0;
      for (char c : refs[h]) {
        auto rank = dna.find(c);
        if (rank == string::npos)
          return 7;
        f = ((f << 2) + rank) & mask;
        b = (b >> 2) | ((3ULL - rank) << (2 * k - 2));
        ++p;
        if (p < k)
          continue;
        if (auto t = truth.find(f); t != truth.end())
          t->second.push_back({h, p - k, 0});
        if (auto t = truth.find(b); t != truth.end())
          t->second.push_back({h, p - k, 1});
      }
    }
    for (auto &[word, copies] : batch) {
      V q = code64(word);
      auto &want = truth.at(q);
      buf.clear();
      ix.find_both(q, buf);
      if (buf.len != want.size() || ix.count_both(q) != want.size())
        return 8;
      if (buf.len)
        sort(buf.data, buf.data + buf.len);
      if (!equal(want.begin(), want.end(), buf.data))
        return 9;
      total += copies * want.size();
      distincthits += want.size();
      if (!buf.len)
        negative += copies;
      for (const auto &h : want)
        if (h[2])
          reverse += copies;
    }
  }
  cout << "PASS k=" << k << " refs=" << refs.size() << " queries=" << n
       << " distinct=" << mult.size() << " hits=" << total
       << " hits_unique_queries=" << distincthits
       << " zero_hit_queries=" << negative << " reverse_hits=" << reverse
       << " passes=" << passes << endl;
}
