// Exhaust the small-support cover of the two PC-90103 logical sectors.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

constexpr int N = 480, R = 240, V = 10, B = 12;
using Bits = bitset<N>;
using Syn = bitset<R>;
using Count = uint64_t;
struct Edge { int u, v, a, b; };
using Graph = array<Edge,N>;

void require(bool ok) {
    if (!ok) throw runtime_error("inconsistent instance or enumeration");
}

template<size_t L>
int first(const bitset<L>& v) {
    int i = 0;
    while (i < int(L) && !v[i]) ++i;
    return i;
}

struct Span {
    array<Bits, N> basis{};
    int rank = 0;

    Bits reduce(Bits v) const {
        for (int i = 0; i < N; ++i)
            if (v[i]) v ^= basis[i];
        return v;
    }
    void insert(Bits v) {
        v = reduce(v);
        if (v.any()) {
            basis[first(v)] = v;
            ++rank;
        }
    }
};

array<Syn,N> columns(const Graph& graph) {
    array<Syn,N> h;
    for (int q = 0; q < N; ++q) {
        auto [u,v,a,b] = graph[q];
        require(0 <= u && u < V && 0 <= v && v < V);
        require(0 < a && a < (1<<B) && 0 < b && b < (1<<B));
        h[q] = (Syn(a) << (u*B)) ^ (Syn(b) << ((v+V)*B));
    }
    return h;
}

Span row_space(const Graph& graph) {
    Span result;
    auto h = columns(graph);
    for (int i = 0; i < R; ++i) {
        Bits v;
        for (int q = 0; q < N; ++q) v[q] = h[q][i];
        require(v.count() == 12);
        result.insert(v);
    }
    require(result.rank == 236);
    return result;
}

// Throughout elimination, H * representative = residual.
struct Entry {
    Syn residual;
    Bits representative;
    Entry operator^(const Entry& x) const {
        return {residual ^ x.residual, representative ^ x.representative};
    }
};

struct Shortening {
    vector<pair<int,Entry>> pivots;
    vector<Bits> kernel;

    Entry reduce(Entry x) const {
        for (const auto& [i,p] : pivots)
            if (x.residual[i]) x = x ^ p;
        return x;
    }
    void insert(Entry x) {
        x = reduce(x);
        if (x.residual.none()) kernel.push_back(x.representative);
        else pivots.emplace_back(first(x.residual), x);
    }
};

struct Word {
    int weight, targets;
    array<int,5> support;
};

void local_words(const Graph& graph, const vector<int>& edges, vector<Word>& list,
                 Word word, int start, int syndrome) {
    if (word.weight && syndrome == 0) {
        require(word.weight >= 3);
        list.push_back(word);
    }
    if (word.weight == 5) return;
    for (int i = start; i < int(edges.size()); ++i) {
        int q = edges[i];
        Word child = word;
        child.support[child.weight++] = q;
        child.targets |= 1 << graph[q].v;
        local_words(graph, edges, list, child, i+1, syndrome ^ graph[q].a);
    }
}

vector<int> masks(int weight) {
    vector<int> out;
    for (unsigned m = 0; m < (1u << V); ++m)
        if (popcount(m) == weight) out.push_back(m);
    return out;
}

struct Results {
    Count rectangles = 0;
    int max_kernel = 0;
    array<Count,4> choices{}, compatible{}, checked{};
    array<Count,22> logical{};
    Bits witness;
    int best = 22;

    void visit(int kind, const Entry& x, const Shortening& s, const Span& stab) {
        ++choices[kind];
        if (x.residual.any()) return;
        ++compatible[kind];
        require(s.kernel.size() < 63);
        const Count length = Count(1) << s.kernel.size();
        checked[kind] += length;
        Bits v = x.representative;
        for (Count i = 0; i < length; ++i) {
            if (i) v ^= s.kernel[countr_zero(i)];
            int w = int(v.count());
            if (w && w <= 21 && stab.reduce(v).any()) {
                ++logical[w];
                if (w < best) {
                    best = w;
                    witness = v;
                }
            }
        }
    }

    void print(char sector) const {
        cout << "sector " << sector << ", rectangles " << rectangles
             << ", largest kernel dimension " << max_kernel << '\n';
        cout << "short vertices / choices / compatible / vectors with multiplicity\n";
        for (int i = 0; i < 4; ++i)
            cout << i << " " << choices[i] << " " << compatible[i] << " " << checked[i] << '\n';
        cout << "logical occurrences by weight 1..21:";
        for (int i = 1; i <= 21; ++i) cout << " " << logical[i];
        cout << '\n';
        if (best <= 21) {
            cout << "first minimum in cover, weight " << best << ":";
            for (int q = 0; q < N; ++q) if (witness[q]) cout << " " << q;
            cout << '\n';
        }
    }
};

void search(char sector, const Graph& graph, const Span& stabilizers) {
    auto h = columns(graph);
    array<vector<Word>,V> words;
    array<int,6> reference{};
    for (int i = 0; i < V; ++i) {
        vector<int> es;
        for (int q = 0; q < N; ++q) if (graph[q].u == i) es.push_back(q);
        require(es.size() == 48);
        local_words(graph, es, words[i], Word{}, 0, 0);
        array<int,6> counts{};
        for (auto w : words[i]) ++counts[w.weight];
        if (i == 0) reference = counts;
        require(counts == reference);
    }
    for (int i = 0; i < V; ++i) {
        bitset<1<<B> seen;
        for (auto e : graph) if (e.v == i) {
            require(!seen[e.b]);
            seen.set(e.b);
        }
        require(seen.count() == 48);
    }
    cout << "sector " << sector << " local counts 1..5:";
    for (int i = 1; i <= 5; ++i) cout << " " << reference[i];
    cout << endl;

    Results res;
    auto unrestricted = masks(3);
    for (int targets : masks(6)) {
        array<vector<Word>,V> allowed;
        for (int i = 0; i < V; ++i)
            for (const Word& w : words[i])
                if ((w.targets & ~targets) == 0) allowed[i].push_back(w);
        for (int sources : unrestricted) {
            ++res.rectangles;
            Shortening s;
            for (int q = 0; q < N; ++q) {
                auto e = graph[q];
                if (((targets >> e.v) & 1) && ((sources >> e.u) & 1))
                    s.insert({h[q], Bits().set(q)});
            }
            res.max_kernel = max(res.max_kernel, int(s.kernel.size()));
            res.visit(0, Entry{}, s, stabilizers);

            array<vector<Entry>,V> upto4, three;
            for (int i = 0; i < V; ++i) if (!((sources >> i) & 1)) {
                for (const Word& w : allowed[i]) {
                    Entry x{};
                    for (int z = 0; z < w.weight; ++z) {
                        int q = w.support[z];
                        x.residual ^= h[q];
                        x.representative.set(q);
                    }
                    x = s.reduce(x);
                    res.visit(1, x, s, stabilizers);
                    if (w.weight <= 4) upto4[i].push_back(x);
                    if (w.weight == 3) three[i].push_back(x);
                }
            }
            for (int i = 0; i < V; ++i) for (int j = 0; j < i; ++j) {
                for (const auto& a : upto4[i]) for (const auto& b : upto4[j])
                    res.visit(2, a ^ b, s, stabilizers);
                for (int k = 0; k < j; ++k)
                    for (const auto& a : three[i]) for (const auto& b : three[j])
                        for (const auto& c : three[k])
                            res.visit(3, a ^ b ^ c, s, stabilizers);
            }
        }
    }
    require(res.rectangles == 25200);
    res.print(sector);
}

int main() {
    ifstream in("checks.txt");
    Graph x, z;
    for (Graph* g : {&x, &z})
        for (auto& e : *g) require(bool(in >> e.u >> e.v >> e.a >> e.b));
    in >> ws;
    require(in.eof());
    search('X', z, row_space(x));
    search('Z', x, row_space(z));
}
