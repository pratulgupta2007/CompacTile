#include <bits/stdc++.h>
#include <zlib.h>
using namespace std;
using u = uint32_t;
struct Seg {
  u start, len, acgt;
  bool minus;
};
struct Seq {
  u size;
  vector<Seg> rows;
};
unordered_map<string, Seq> seq;
vector<pair<Seq *, Seg>> rows;
bool hasRef = false;
void flushblock() {
  if (hasRef)
    for (auto &p : rows)
      p.first->rows.push_back(p.second);
  hasRef = false;
  rows.clear();
}
void parse(char *l) {
  if (*l == 'a') {
    flushblock();
    return;
  }
  if (*l != 's' || !isspace(l[1]))
    return;
  const char *sep = " \t\r\n";
  strtok(l, sep);
  char *name = strtok(nullptr, sep);
  if (!strcmp(name, "GRCh38.chr21"))
    hasRef = true;
  if (!strncmp(name, "GRCh38.", 7) || !strncmp(name, "CHM13.", 7))
    return;
  u start = atoi(strtok(nullptr, sep)), len = atoi(strtok(nullptr, sep));
  bool minus = *strtok(nullptr, sep) == '-';
  u size = atoi(strtok(nullptr, sep));
  char *s = strtok(nullptr, sep);
  u cnt = 0;
  for (; *s; ++s) {
    char c = *s & ~32;
    cnt += c == 'A' || c == 'C' || c == 'G' || c == 'T';
  }
  if (!cnt)
    return;
  auto &v = seq[name];
  v.size = size;
  rows.push_back({&v, {minus ? size - start - len : start, len, cnt, minus}});
}
// Virtual offsets in the v2.1 TAI, first and final GRCh38.chr21 anchors.
int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  constexpr uint64_t a = 1838392368536971ULL, b = 1883096879940426ULL;
  ifstream f(argv[1], ios::binary);
  char buf[65536], raw[65536];
  string ln;
  for (uint64_t i = a >> 16; i <= b >> 16;) {
    f.read(buf, 18);
    if (!f)
      return 2;
    unsigned bytes = 1 + (unsigned char)buf[16] + 256 * (unsigned char)buf[17];
    if (bytes < 18)
      return 3;
    f.read(buf + 18, bytes - 18);
    if (!f)
      return 4;
    z_stream z{};
    inflateInit2(&z, 31);
    z.next_in = (Bytef *)buf;
    z.avail_in = bytes;
    z.next_out = (Bytef *)raw;
    z.avail_out = 65536;
    if (inflate(&z, Z_FINISH) != Z_STREAM_END)
      return 5;
    u beg = i == (a >> 16) ? a & 65535 : 0,
      end = i == (b >> 16) ? b & 65535 : z.total_out;
    inflateEnd(&z);
    for (u j = beg; j < end;) {
      auto e = (char *)memchr(raw + j, '\n', end - j);
      if (!e) {
        ln.append(raw + j, end - j);
        break;
      }
      ln.append(raw + j, e - (raw + j));
      if (!ln.empty())
        parse(ln.data());
      ln.clear();
      j = e - raw + 1;
    }
    i += bytes;
  }
  if (!ln.empty())
    parse(ln.data());
  flushblock();
  for (auto &[name, v] : seq) {
    auto &seg = v.rows;
    uint64_t covered = 0;
    for (auto &s : seg)
      covered += s.acgt;
    if (covered < 25000000)
      continue;
    stable_sort(seg.begin(), seg.end(), [](auto &x, auto &y) {
      return x.start != y.start ? x.start < y.start : x.acgt > y.acgt;
    });
    u last = 0, nb = 0, neg = 0, drop = 0, amb = 0, gaps = 0, skipped = 0,
      first = 0;
    vector<u> joins;
    for (auto &s : seg) {
      if (s.start < last) {
        ++drop;
        continue;
      }
      if (!nb)
        first = s.start;
      if (nb && s.start > last) {
        gaps++;
        skipped += s.start - last;
        joins.push_back(nb);
      }
      last = s.start + s.len;
      nb += s.acgt;
      neg += s.minus ? s.acgt : 0;
      amb += s.len - s.acgt;
    }
    cout << name << " " << covered << " " << v.size << " " << nb << " " << first
         << " " << last << " " << neg << " " << drop << " " << amb << " "
         << gaps << " " << skipped;
    for (auto j : joins)
      cout << " " << j;
    cout << "\n";
  }
}
