// Independent weight-20 exclusion using eight dual logical tests per sector.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using U = __uint128_t;
using Count = std::uint64_t;

void check(bool ok) {
    if (!ok) throw std::runtime_error("failed audit");
}

int wt(U x) {
    return std::popcount(Count(x)) + std::popcount(Count(x >> 64));
}

struct Edge {
    int u, v, a, b, tag;
};

struct Row {
    U syndrome = 0, bits = 0;
    int tag = 0;
    Row operator+(const Row& y) const {
        return {syndrome ^ y.syndrome, bits ^ y.bits, tag ^ y.tag};
    }
};

struct Solver {
    std::array<Row,96> pivot{};
    std::vector<Row> nulls;
    int n = 0;

    // Only unrestricted qubits are numbered in 'bits'.
    void add(U syndrome, int tag) {
        check(n < 128 && !(syndrome >> 96));
        Row x{syndrome,U(1)<<n++,tag};
        for (int k = 95; k >= 0; --k) {
            if (!((x.syndrome >> k) & 1)) continue;
            if (!pivot[k].syndrome) {
                pivot[k] = x;
                return;
            }
            x = x + pivot[k];
        }
        check(x.syndrome == 0);
        nulls.push_back(x);
    }
    Row project(Row x) const {
        for (int k = 95; k >= 0; --k)
            if ((x.syndrome >> k) & 1) x = x + pivot[k];
        return x;
    }
};

struct Stats {
    Count systems = 0, fits = 0, vectors = 0, logical = 0, hits21 = 0;
    int max_nullity = 0;
    void test(const Solver& solver, Row x, int cost) {
        if (x.syndrome) return;
        ++fits;
        check(solver.nulls.size() < 63);
        Count total = Count(1) << solver.nulls.size();
        vectors += total;
        for (Count m = 0; m < total; ++m) {
            Row y = x;
            for (Count k = m; k; k &= k - 1)
                y = y + solver.nulls[std::countr_zero(k)];
            if (y.tag != 0) {
                int weight = cost + wt(y.bits);
                if (weight <= 20) ++logical;
                if (weight == 21) ++hits21;
            }
        }
    }
};

// A short word occupies one complete outside source vertex.
// Its syndrome below only needs the target rows, since the source sum is zero.
struct Short {
    Row value;
    int cost;
};

void extend(const std::vector<Edge>& edges, int pos, int limit, int weight,
            int source, Row partial, std::vector<Short>& words) {
    if (!source && weight) {
        check(weight >= 3);
        words.push_back({partial, weight});
    }
    if (weight == limit) return;
    for (int i = pos; i < int(edges.size()); ++i) {
        const Edge& e = edges[i];
        Row term{U(e.b) << (12*e.v), 0, e.tag};
        extend(edges, i+1, limit, weight+1, source ^ e.a, partial+term, words);
    }
}

void verify_graph(const std::vector<Edge>& edges) {
    for (int u = 0; u < 10; ++u) {
        std::array<bool,4096> left{}, right{};
        int nl = 0, nr = 0;
        for (auto e : edges) {
            check(e.u >= 0 && e.u < 10 && e.v >= 0 && e.v < 10);
            check(e.a > 0 && e.a < 4096 && e.b > 0 && e.b < 4096);
            check(e.tag >= 0 && e.tag < 256);
            if (e.u == u) {
                check(!left[e.a]);
                left[e.a] = true;
                ++nl;
            }
            if (e.v == u) {
                check(!right[e.b]);
                right[e.b] = true;
                ++nr;
            }
        }
        check(nl == 48 && nr == 48);
    }
}

void replay(const std::vector<Edge>& edges, int nt, const char* label) {
    verify_graph(edges);
    const bool six = nt == 6;
    const int nf = 8 - nt;
    Stats stats;
    for (unsigned t = 0; t < 1024; ++t) if (std::popcount(t) == nt) {
        std::array<std::vector<Edge>,10> allowed;
        for (auto e : edges) if (t & (1u << e.v)) {
            e.v = std::popcount(t & ((1u << e.v)-1));
            allowed[e.u].push_back(e);
        }
        std::array<std::vector<Short>,10> data;
        for (int i = 0; i < 10; ++i)
            extend(allowed[i], 0, six ? 3 : 5, 0, 0, {}, data[i]);

        for (unsigned f = 0; f < 1024; ++f) if (std::popcount(f) == nf) {
            ++stats.systems;
            Solver s;
            for (int i = 0; i < 10; ++i) if ((f >> i) & 1) {
                int u = nt + std::popcount(f & ((1u << i)-1));
                for (auto e : allowed[i]) {
                    s.add((U(e.a) << (12*u)) ^ (U(e.b) << (12*e.v)), e.tag);
                }
            }
            stats.max_nullity = std::max(stats.max_nullity, int(s.nulls.size()));
            std::array<std::vector<Short>,10> short_words;
            if (!six) stats.test(s, {}, 0);
            for (int i = 0; i < 10; ++i) if (!((f >> i) & 1)) {
                for (auto w : data[i]) {
                    w.value = s.project(w.value);
                    if (!six) stats.test(s, w.value, w.cost);
                    if (w.cost <= 4) short_words[i].push_back(w);
                }
            }

            // Select two distinct sources in the small case and four in the large.
            for (int j = 1; j < 10; ++j) for (int i = 0; i < j; ++i) {
                for (auto a : short_words[i]) for (auto b : short_words[j]) {
                    Row pair = a.value + b.value;
                    if (!six) {
                        stats.test(s, pair, a.cost + b.cost);
                        continue;
                    }
                    for (int k = j+1; k < 10; ++k) for (int l = k+1; l < 10; ++l)
                        for (auto c : short_words[k]) for (auto d : short_words[l]) {
                            if (pair.syndrome == (c.value.syndrome ^ d.value.syndrome))
                                stats.test(s, pair + c.value + d.value, 12);
                        }
                }
            }
        }
    }
    check(stats.systems == (six ? 9450u : 30240u));
    std::cout << label << " " << stats.systems << " " << stats.max_nullity << " "
              << stats.fits << " " << stats.vectors << " " << stats.logical << " "
              << stats.hits21 << std::endl;
    check(stats.logical == 0 && (six || stats.hits21 > 0));
}
}  // namespace

int main() {
    std::ifstream in("audit.txt");
    std::cout << "case systems max_nullity compatible vectors logical_le_20 hits_at_21\n";
    for (char sector : {'X','Z'}) {
        std::vector<Edge> edges(480);
        for (auto& e : edges) check(bool(in >> e.u >> e.v >> e.a >> e.b >> e.tag));
        std::cout << "sector " << sector << "\n";
        replay(edges, 5, "small");
        replay(edges, 6, "six-left");
        for (auto& e : edges) {
            std::swap(e.u, e.v);
            std::swap(e.a, e.b);
        }
        replay(edges, 6, "six-right");
    }
    in >> std::ws;
    check(in.eof());
    std::cout << "PASS: no logical of weight at most 20 in either sector\n";
}
