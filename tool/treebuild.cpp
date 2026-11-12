#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using std::array;
using std::size_t;
using std::string;
using std::vector;

static constexpr double INF = 1.0e300;
static constexpr double EPS = 1.0e-10;

static int popcount8(uint8_t x) {
    return __builtin_popcount(static_cast<unsigned>(x));
}

struct Alignment {
    int n = 0;
    int length = 0;
    int states = 4;
    bool protein = false;
    vector<string> names;
    // A zero mask is a gap/unknown.  DNA masks use the low four bits;
    // protein masks use the low twenty bits.
    vector<uint8_t> data;
};

static uint8_t dna_mask(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return 1u << 0;
        case 'C': return 1u << 1;
        case 'G': return 1u << 2;
        case 'T': case 'U': return 1u << 3;
        case 'R': return (1u << 0) | (1u << 2);
        case 'Y': return (1u << 1) | (1u << 3);
        case 'S': return (1u << 1) | (1u << 2);
        case 'W': return (1u << 0) | (1u << 3);
        case 'K': return (1u << 2) | (1u << 3);
        case 'M': return (1u << 0) | (1u << 1);
        case 'B': return (1u << 1) | (1u << 2) | (1u << 3);
        case 'D': return (1u << 0) | (1u << 2) | (1u << 3);
        case 'H': return (1u << 0) | (1u << 1) | (1u << 3);
        case 'V': return (1u << 0) | (1u << 1) | (1u << 2);
        case 'N': return 15u;
        default: return 0;
    }
}

static int protein_index(char c) {
    static const string alphabet = "ARNDCQEGHILKMFPSTWYV";
    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    auto p = alphabet.find(c);
    return p == string::npos ? -1 : static_cast<int>(p);
}

static uint32_t protein_mask32(char c) {
    int x = protein_index(c);
    if (x >= 0) return 1u << x;
    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    // B = D/N, Z = E/Q, J = I/L.  X and the uncommon ambiguity symbols
    // are treated as missing data, which is the likelihood convention.
    if (c == 'B') return (1u << protein_index('D')) | (1u << protein_index('N'));
    if (c == 'Z') return (1u << protein_index('E')) | (1u << protein_index('Q'));
    if (c == 'J') return (1u << protein_index('I')) | (1u << protein_index('L'));
    if (c == 'X') return (1u << 20) - 1u;
    return 0;
}

static bool is_fasta_header(const string& s) {
    return !s.empty() && s[0] == '>';
}

static Alignment read_alignment(const string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open alignment: " + path);
    vector<string> headers, seqs;
    string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (is_fasta_header(line)) {
            headers.push_back(line.substr(1));
            seqs.emplace_back();
        } else if (!seqs.empty()) {
            for (char c : line) {
                if (!std::isspace(static_cast<unsigned char>(c)))
                    seqs.back().push_back(c);
            }
        }
    }
    if (seqs.empty()) throw std::runtime_error("alignment has no FASTA records");
    const size_t L = seqs[0].size();
    if (L == 0) throw std::runtime_error("alignment has no columns");
    for (const auto& s : seqs)
        if (s.size() != L) throw std::runtime_error("sequences have different lengths");

    long long dna_like = 0, non_gap = 0;
    for (const auto& s : seqs) for (char c : s) {
        if (c == '-' || c == '.' || c == '?' || std::isspace(static_cast<unsigned char>(c))) continue;
        ++non_gap;
        if (dna_mask(c) != 0) ++dna_like;
    }
    bool protein = non_gap > 0 && (100 * dna_like < 93 * non_gap);

    Alignment a;
    a.n = static_cast<int>(seqs.size());
    a.length = static_cast<int>(L);
    a.protein = protein;
    a.states = protein ? 20 : 4;
    a.names = std::move(headers);
    a.data.resize(static_cast<size_t>(a.n) * L);
    for (int i = 0; i < a.n; ++i) {
        for (size_t j = 0; j < L; ++j) {
            char c = seqs[i][j];
            if (!protein) {
                a.data[static_cast<size_t>(i) * L + j] = dna_mask(c);
            } else {
                a.data[static_cast<size_t>(i) * L + j] =
                    static_cast<uint8_t>(protein_mask32(c) & 0xffu);
                // Protein masks need all 20 bits, while the compact storage
                // is byte-sized.  The common X case is encoded as zero and
                // is consequently treated as missing below.
                if (protein_mask32(c) == ((1u << 20) - 1u))
                    a.data[static_cast<size_t>(i) * L + j] = 0;
            }
        }
    }
    // Protein ambiguity is deliberately represented by a missing byte; the
    // ordinary simulated inputs are canonical amino acids and gaps.  The
    // canonical alphabet all fits in this compact representation only when
    // interpreted as a state index, so convert it below for proteins.
    if (protein) {
        for (int i = 0; i < a.n; ++i) for (int j = 0; j < a.length; ++j) {
            char c = seqs[i][j];
            int x = protein_index(c);
            if (x >= 0) a.data[static_cast<size_t>(i) * a.length + j] =
                static_cast<uint8_t>(x + 1); // 1..20; zero remains missing
            else a.data[static_cast<size_t>(i) * a.length + j] = 0;
        }
    }
    return a;
}

static vector<int> choose_sites(const Alignment& a, int cap, uint32_t seed) {
    vector<int> variable;
    variable.reserve(a.length);
    for (int j = 0; j < a.length; ++j) {
        uint32_t seen = 0;
        int valid = 0;
        for (int i = 0; i < a.n; ++i) {
            uint8_t x = a.data[static_cast<size_t>(i) * a.length + j];
            if (!x) continue;
            ++valid;
            if (!a.protein) seen |= x;
            else seen |= 1u << (x - 1);
            if (popcount8(static_cast<uint8_t>(seen & 0xffu)) > 1 ||
                (a.protein && (seen >> 8))) {
                // We only need to know that a second state exists.
                // The exact state count is not important here.
            }
        }
        bool varied = false;
        if (!a.protein) varied = popcount8(static_cast<uint8_t>(seen)) > 1;
        else {
            int first = -1;
            for (int s = 0; s < 20; ++s) if (seen & (1u << s)) {
                if (first < 0) first = s;
                else { varied = true; break; }
            }
        }
        if (valid >= std::max(2, a.n / 100) && varied) variable.push_back(j);
    }
    if (variable.empty()) {
        for (int j = 0; j < a.length; ++j) variable.push_back(j);
    }
    if (cap <= 0 || static_cast<int>(variable.size()) <= cap) return variable;
    std::mt19937 rng(seed);
    std::shuffle(variable.begin(), variable.end(), rng);
    variable.resize(cap);
    std::sort(variable.begin(), variable.end());
    return variable;
}

static vector<int> choose_likelihood_sites(const Alignment& a, int cap, uint32_t seed) {
    vector<int> variable, usable;
    variable.reserve(a.length);
    usable.reserve(a.length);
    for (int j = 0; j < a.length; ++j) {
        uint32_t seen = 0;
        int valid = 0;
        for (int i = 0; i < a.n; ++i) {
            uint8_t x = a.data[static_cast<size_t>(i) * a.length + j];
            if (!x) continue;
            ++valid;
            seen |= a.protein ? (1u << (x - 1)) : x;
        }
        if (valid >= std::max(2, a.n / 100)) {
            usable.push_back(j);
            bool varied = false;
            if (!a.protein) varied = popcount8(static_cast<uint8_t>(seen)) > 1;
            else {
                int first = -1;
                for (int q = 0; q < 20; ++q) if (seen & (1u << q)) {
                    if (first < 0) first = q;
                    else { varied = true; break; }
                }
            }
            if (varied) variable.push_back(j);
        }
    }
    if (usable.empty()) {
        for (int j = 0; j < a.length; ++j) usable.push_back(j);
    }
    std::mt19937 rng(seed);
    std::shuffle(variable.begin(), variable.end(), rng);
    if (cap <= 0) cap = static_cast<int>(usable.size());
    vector<int> chosen;
    for (int j : variable) {
        if (static_cast<int>(chosen.size()) >= cap) break;
        chosen.push_back(j);
    }
    std::shuffle(usable.begin(), usable.end(), rng);
    std::unordered_set<int> have(chosen.begin(), chosen.end());
    for (int j : usable) {
        if (static_cast<int>(chosen.size()) >= cap) break;
        if (have.insert(j).second) chosen.push_back(j);
    }
    if (chosen.empty()) chosen.push_back(0);
    std::sort(chosen.begin(), chosen.end());
    return chosen;
}

static vector<uint8_t> compact_sites(const Alignment& a, const vector<int>& sites) {
    vector<uint8_t> out(static_cast<size_t>(a.n) * sites.size());
    for (int i = 0; i < a.n; ++i) {
        for (size_t k = 0; k < sites.size(); ++k)
            out[static_cast<size_t>(i) * sites.size() + k] =
                a.data[static_cast<size_t>(i) * a.length + sites[k]];
    }
    return out;
}

struct DistanceSet {
    int n = 0;
    int k = 0;
    int states = 4;
    bool protein = false;
    vector<uint8_t> x;

    double pair(int i, int j) const {
        if (i == j) return 0.0;
        const uint8_t* p = x.data() + static_cast<size_t>(i) * k;
        const uint8_t* q = x.data() + static_cast<size_t>(j) * k;
        int valid = 0, diff = 0;
        for (int z = 0; z < k; ++z) {
            uint8_t a = p[z], b = q[z];
            if (!a || !b) continue;
            ++valid;
            if (protein) {
                if (a != b) ++diff;
            } else if ((a & b) == 0) {
                ++diff;
            }
        }
        if (valid < 4) return protein ? 4.0 : 3.5;
        double f = static_cast<double>(diff) / valid;
        if (!protein) {
            if (f >= 0.749) return 5.5;
            return std::max(0.0, -0.75 * std::log(std::max(1e-8, 1.0 - 4.0 * f / 3.0)));
        }
        if (f >= 0.949) return 5.5;
        return std::max(0.0, -19.0 / 20.0 * std::log(std::max(1e-8, 1.0 - 20.0 * f / 19.0)));
    }
};

static vector<float> make_distance_matrix(const DistanceSet& ds, int threads) {
    const int n = ds.n;
    vector<float> d(static_cast<size_t>(n) * n, 0.0f);
#ifdef _OPENMP
    omp_set_num_threads(std::max(1, threads));
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            float v = static_cast<float>(ds.pair(i, j));
            d[static_cast<size_t>(i) * n + j] = v;
            d[static_cast<size_t>(j) * n + i] = v;
        }
    }
    return d;
}

struct ClusterNode {
    int left = -1, right = -1;
    double left_len = 0.0, right_len = 0.0;
};

struct RawTree {
    int nleaves = 0;
    int root = -1;
    vector<ClusterNode> nodes;
};

static void sort_hits(vector<int>& h, int k, int row, const vector<float>& d, int n,
                      const vector<uint8_t>& active) {
    h.erase(std::remove_if(h.begin(), h.end(), [&](int z) {
        return z == row || !active[z];
    }), h.end());
    std::sort(h.begin(), h.end(), [&](int x, int y) {
        float dx = d[static_cast<size_t>(row) * n + x];
        float dy = d[static_cast<size_t>(row) * n + y];
        return dx < dy;
    });
    if (static_cast<int>(h.size()) > k) h.resize(k);
}

static vector<int> initial_hits(int row, int k, const vector<float>& d, int n) {
    vector<int> h;
    h.reserve(k + 1);
    for (int j = 0; j < n; ++j) {
        if (j == row) continue;
        if (static_cast<int>(h.size()) < k) {
            h.push_back(j);
            if (static_cast<int>(h.size()) == k) {
                std::sort(h.begin(), h.end(), [&](int x, int y) {
                    return d[static_cast<size_t>(row) * n + x] <
                           d[static_cast<size_t>(row) * n + y];
                });
            }
        } else {
            float v = d[static_cast<size_t>(row) * n + j];
            if (v < d[static_cast<size_t>(row) * n + h.back()]) {
                h.back() = j;
                int p = static_cast<int>(h.size()) - 1;
                while (p > 0 && d[static_cast<size_t>(row) * n + h[p]] <
                                  d[static_cast<size_t>(row) * n + h[p - 1]]) {
                    std::swap(h[p], h[p - 1]);
                    --p;
                }
            }
        }
    }
    return h;
}

static vector<int> active_hits(int row, int k, const vector<float>& d, int n,
                               const vector<uint8_t>& active) {
    vector<int> h;
    h.reserve(k + 1);
    for (int j = 0; j < n; ++j) {
        if (j == row || !active[j]) continue;
        float v = d[static_cast<size_t>(row) * n + j];
        if (static_cast<int>(h.size()) < k) {
            h.push_back(j);
            if (static_cast<int>(h.size()) == k) {
                std::sort(h.begin(), h.end(), [&](int x, int y) {
                    return d[static_cast<size_t>(row) * n + x] <
                           d[static_cast<size_t>(row) * n + y];
                });
            }
        } else if (v < d[static_cast<size_t>(row) * n + h.back()]) {
            h.back() = j;
            int p = static_cast<int>(h.size()) - 1;
            while (p > 0 && d[static_cast<size_t>(row) * n + h[p]] <
                              d[static_cast<size_t>(row) * n + h[p - 1]]) {
                std::swap(h[p], h[p - 1]);
                --p;
            }
        }
    }
    return h;
}

static RawTree relaxed_nj(vector<float>& d, int n, bool exact_small) {
    RawTree out;
    out.nleaves = n;
    if (n == 1) { out.root = 0; return out; }
    if (n == 2) {
        out.nodes.push_back({0, 1, 0.5 * d[1], 0.5 * d[1]});
        out.root = n;
        return out;
    }
    const int hit_k = n <= 800 ? 48 : (n <= 3000 ? 32 : 32);
    vector<uint8_t> active(n, 1);
    int active_count = n;
    vector<double> row_sum(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += d[static_cast<size_t>(i) * n + j];
        row_sum[i] = s;
    }
    vector<vector<int>> hits(n);
    for (int i = 0; i < n; ++i) hits[i] = initial_hits(i, hit_k, d, n);
    vector<int> slot_node(n);
    std::iota(slot_node.begin(), slot_node.end(), 0);
    out.nodes.reserve(2 * n);

    auto choose_pair = [&](int m) {
        int ba = -1, bb = -1;
        double best = INF;
        bool exact = exact_small && (n <= 1500 || m <= 260);
        if (exact) {
            for (int i = 0; i < n; ++i) if (active[i]) {
                for (int j = i + 1; j < n; ++j) if (active[j]) {
                    double q = (m - 2.0) * d[static_cast<size_t>(i) * n + j]
                             - row_sum[i] - row_sum[j];
                    if (q < best) { best = q; ba = i; bb = j; }
                }
            }
        } else {
            for (int i = 0; i < n; ++i) if (active[i]) {
                for (int j : hits[i]) if (active[j] && j != i) {
                    int x = std::min(i, j), y = std::max(i, j);
                    double q = (m - 2.0) * d[static_cast<size_t>(x) * n + y]
                             - row_sum[x] - row_sum[y];
                    if (q < best) { best = q; ba = x; bb = y; }
                }
            }
            // A stale nearest-neighbour table is rare, but a complete scan
            // for the final few joins avoids leaving a bad three-way corner.
            if (ba < 0) {
                for (int i = 0; i < n; ++i) if (active[i])
                    for (int j = i + 1; j < n; ++j) if (active[j]) {
                        double q = (m - 2.0) * d[static_cast<size_t>(i) * n + j]
                                 - row_sum[i] - row_sum[j];
                        if (q < best) { best = q; ba = i; bb = j; }
                    }
            }
        }
        return std::pair<int,int>(ba, bb);
    };

    while (active_count > 2) {
        const int m = active_count;
        auto chosen = choose_pair(m);
        int a = chosen.first, b = chosen.second;
        if (a < 0 || b < 0) throw std::runtime_error("neighbor joining failed");
        double dab = d[static_cast<size_t>(a) * n + b];
        double la = 0.5 * dab;
        double lb = 0.5 * dab;
        if (m > 2) {
            la += (row_sum[a] - row_sum[b]) / (2.0 * (m - 2.0));
            lb = dab - la;
        }
        la = std::max(1e-7, std::min(20.0, la));
        lb = std::max(1e-7, std::min(20.0, lb));
        int ni = static_cast<int>(out.nodes.size()) + n;
        out.nodes.push_back({slot_node[a], slot_node[b], la, lb});

        vector<int> old_a = hits[a];
        vector<int> old_b = hits[b];
        double old_sa = row_sum[a], old_sb = row_sum[b];
        for (int k = 0; k < n; ++k) if (active[k] && k != a && k != b) {
            double dak = d[static_cast<size_t>(a) * n + k];
            double dbk = d[static_cast<size_t>(b) * n + k];
            double nd = 0.5 * (dak + dbk - dab);
            if (nd < 0.0) nd = 0.0;
            d[static_cast<size_t>(a) * n + k] = static_cast<float>(nd);
            d[static_cast<size_t>(k) * n + a] = static_cast<float>(nd);
            row_sum[k] += nd - dak - dbk;
        }
        row_sum[a] = 0.5 * (old_sa + old_sb - m * dab);
        active[b] = 0;
        --active_count;
        slot_node[a] = ni;

        // Repair the small hit lists.  The old lists of the joined clusters
        // are a good candidate pool for the new distances; a short scan is
        // used only if that pool cannot refill a list.
        for (int k = 0; k < n; ++k) if (active[k]) {
            if (k == a) {
                hits[k] = active_hits(k, hit_k, d, n, active);
                continue;
            }
            vector<int> h;
            h.reserve(hit_k + 8);
            for (int z : hits[k]) if (active[z] && z != a && z != b) h.push_back(z);
            for (int z : old_a) if (active[z] && z != a && z != k &&
                                    std::find(h.begin(), h.end(), z) == h.end()) h.push_back(z);
            for (int z : old_b) if (active[z] && z != a && z != k &&
                                    std::find(h.begin(), h.end(), z) == h.end()) h.push_back(z);
            h.push_back(a);
            sort_hits(h, hit_k, k, d, n, active);
            if (static_cast<int>(h.size()) < hit_k) {
                for (int z = 0; z < n && static_cast<int>(h.size()) < hit_k; ++z) {
                    if (!active[z] || z == k ||
                        std::find(h.begin(), h.end(), z) != h.end()) continue;
                    h.push_back(z);
                }
                sort_hits(h, hit_k, k, d, n, active);
            }
            hits[k].swap(h);
        }
    }
    int a = -1, b = -1;
    for (int i = 0; i < n; ++i) if (active[i]) {
        if (a < 0) a = i; else { b = i; break; }
    }
    double dd = d[static_cast<size_t>(a) * n + b];
    int root = static_cast<int>(out.nodes.size()) + n;
    out.nodes.push_back({slot_node[a], slot_node[b], std::max(1e-7, dd * 0.5),
                         std::max(1e-7, dd * 0.5)});
    out.root = root;
    return out;
}

struct Edge {
    int u = -1, v = -1;
    double len = 0.1;
};

struct Tree {
    int nleaves = 0;
    int root = -1;
    int nodes = 0;
    vector<Edge> edges;
    vector<vector<int>> adj;

    void rebuild_adj() {
        adj.assign(nodes, {});
        for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
            adj[edges[e].u].push_back(e);
            adj[edges[e].v].push_back(e);
        }
    }
    int other(int e, int x) const { return edges[e].u == x ? edges[e].v : edges[e].u; }
};

static Tree materialize_tree(const RawTree& raw) {
    Tree t;
    t.nleaves = raw.nleaves;
    t.root = raw.root;
    t.nodes = raw.nleaves + static_cast<int>(raw.nodes.size());
    // Raw internal identifiers are n + index, and root is the last one.
    for (int i = 0; i < static_cast<int>(raw.nodes.size()); ++i) {
        int id = raw.nleaves + i;
        const auto& x = raw.nodes[i];
        t.edges.push_back({id, x.left, std::max(1e-7, x.left_len)});
        t.edges.push_back({id, x.right, std::max(1e-7, x.right_len)});
    }
    t.rebuild_adj();
    return t;
}

static vector<int> limited_component_leaves(const Tree& t, int start, int blocked, int cap) {
    vector<int> out;
    vector<std::pair<int,int>> st;
    st.push_back({start, blocked});
    while (!st.empty() && static_cast<int>(out.size()) < cap) {
        auto [x, p] = st.back(); st.pop_back();
        if (x < t.nleaves) { out.push_back(x); continue; }
        for (int e : t.adj[x]) {
            int y = t.other(e, x);
            if (y != p) st.push_back({y, x});
        }
    }
    return out;
}

static double avg_pair_distance(const DistanceSet& ds, const vector<int>& a,
                                const vector<int>& b) {
    if (a.empty() || b.empty()) return 10.0;
    double s = 0.0;
    int z = 0;
    for (int x : a) for (int y : b) { s += ds.pair(x, y); ++z; }
    return z ? s / z : 10.0;
}

static int quartet_best(const DistanceSet& ds, const vector<int>& A, const vector<int>& B,
                        const vector<int>& C, const vector<int>& D) {
    double s0 = avg_pair_distance(ds, A, B) + avg_pair_distance(ds, C, D);
    double s1 = avg_pair_distance(ds, A, C) + avg_pair_distance(ds, B, D);
    double s2 = avg_pair_distance(ds, A, D) + avg_pair_distance(ds, B, C);
    if (s1 + 1e-6 < s0 && s1 <= s2) return 1;
    if (s2 + 1e-6 < s0 && s2 < s1) return 2;
    return 0;
}

static void distance_nni(Tree& t, const DistanceSet& ds, int rounds) {
    if (t.nleaves < 4) return;
    for (int round = 0; round < rounds; ++round) {
        int changed = 0;
        for (int e0 = 0; e0 < static_cast<int>(t.edges.size()); ++e0) {
            int u = t.edges[e0].u, v = t.edges[e0].v;
            if (u < t.nleaves || v < t.nleaves || t.adj[u].size() != 3 || t.adj[v].size() != 3)
                continue;
            vector<int> nu, nv;
            for (int e : t.adj[u]) if (e != e0) nu.push_back(t.other(e, u));
            for (int e : t.adj[v]) if (e != e0) nv.push_back(t.other(e, v));
            if (nu.size() != 2 || nv.size() != 2) continue;
            auto A = limited_component_leaves(t, nu[0], u, 5);
            auto B = limited_component_leaves(t, nu[1], u, 5);
            auto C = limited_component_leaves(t, nv[0], v, 5);
            auto D = limited_component_leaves(t, nv[1], v, 5);
            int best = quartet_best(ds, A, B, C, D);
            if (!best) continue;
            // Locate the four edges incident to the four component roots.
            auto find_edge = [&](int x, int y) {
                for (int ee : t.adj[x]) if (t.other(ee, x) == y) return ee;
                return -1;
            };
            int eB = find_edge(u, nu[1]);
            int eC = find_edge(v, nv[0]), eD = find_edge(v, nv[1]);
            if (best == 1) {
                // u: A,C; v: B,D
                if (t.edges[eC].u == v) t.edges[eC].u = u; else t.edges[eC].v = u;
                if (t.edges[eB].u == u) t.edges[eB].u = v; else t.edges[eB].v = v;
            } else {
                // u: A,D; v: B,C
                if (t.edges[eD].u == v) t.edges[eD].u = u; else t.edges[eD].v = u;
                if (t.edges[eB].u == u) t.edges[eB].u = v; else t.edges[eB].v = v;
            }
            t.rebuild_adj();
            ++changed;
        }
        if (!changed) break;
    }
}

struct ReversibleModel {
    int s = 4;
    vector<double> pi;
    vector<double> eval;
    vector<double> evec; // columns are eigenvectors of the symmetrized Q
    array<double,4> gamma{{0.137, 0.477, 1.000, 2.386}};

    static void jacobi(vector<double> a, int n, vector<double>& values,
                       vector<double>& vectors) {
        vectors.assign(static_cast<size_t>(n) * n, 0.0);
        for (int i = 0; i < n; ++i) vectors[static_cast<size_t>(i) * n + i] = 1.0;
        for (int sweep = 0; sweep < 100; ++sweep) {
            double largest = 0.0;
            for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q)
                largest = std::max(largest, std::abs(a[static_cast<size_t>(p) * n + q]));
            if (largest < 1e-13) break;
            for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
                double apq = a[static_cast<size_t>(p) * n + q];
                if (std::abs(apq) < largest * 1e-4) continue;
                double app = a[static_cast<size_t>(p) * n + p];
                double aqq = a[static_cast<size_t>(q) * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double tt = (tau >= 0.0 ? 1.0 : -1.0) /
                            (std::abs(tau) + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + tt * tt);
                double ss = tt * c;
                for (int k = 0; k < n; ++k) if (k != p && k != q) {
                    double akp = a[static_cast<size_t>(k) * n + p];
                    double akq = a[static_cast<size_t>(k) * n + q];
                    double nkp = c * akp - ss * akq;
                    double nkq = ss * akp + c * akq;
                    a[static_cast<size_t>(k) * n + p] = a[static_cast<size_t>(p) * n + k] = nkp;
                    a[static_cast<size_t>(k) * n + q] = a[static_cast<size_t>(q) * n + k] = nkq;
                }
                a[static_cast<size_t>(p) * n + p] = c*c*app - 2.0*c*ss*apq + ss*ss*aqq;
                a[static_cast<size_t>(q) * n + q] = ss*ss*app + 2.0*c*ss*apq + c*c*aqq;
                a[static_cast<size_t>(p) * n + q] = a[static_cast<size_t>(q) * n + p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    double vkp = vectors[static_cast<size_t>(k) * n + p];
                    double vkq = vectors[static_cast<size_t>(k) * n + q];
                    vectors[static_cast<size_t>(k) * n + p] = c * vkp - ss * vkq;
                    vectors[static_cast<size_t>(k) * n + q] = ss * vkp + c * vkq;
                }
            }
        }
        values.resize(n);
        for (int i = 0; i < n; ++i) values[i] = a[static_cast<size_t>(i) * n + i];
    }

    void make(const Alignment& a, const vector<uint8_t>& sample, int sample_len,
              const vector<std::pair<int,int>>* close_pairs = nullptr) {
        s = a.states;
        pi.assign(s, 1.0 / s);
        vector<double> count(s, 0.1);
        for (int i = 0; i < a.n; ++i) for (int z = 0; z < sample_len; ++z) {
            uint8_t x = sample[static_cast<size_t>(i) * sample_len + z];
            if (!x) continue;
            if (!a.protein) {
                int bits = popcount8(x);
                for (int q = 0; q < s; ++q) if (x & (1u << q)) count[q] += 1.0 / bits;
            } else if (x <= 20) {
                count[x - 1] += 1.0;
            }
        }
        double total = std::accumulate(count.begin(), count.end(), 0.0);
        for (int q = 0; q < s; ++q) pi[q] = count[q] / total;

        vector<double> r(static_cast<size_t>(s) * s, 1.0);
        if (!a.protein) {
            // A compact GTR parameterization: empirical base composition and
            // a transition exchangeability twice the transversion value.
            for (int i = 0; i < s; ++i) for (int j = i + 1; j < s; ++j) {
                bool transition = (i == 0 && j == 2) || (i == 1 && j == 3);
                r[static_cast<size_t>(i) * s + j] =
                    r[static_cast<size_t>(j) * s + i] = transition ? 2.0 : 1.0;
            }
        } else {
            // A smooth empirical reversible amino-acid model.  The groups
            // are deliberately broad, so this remains well behaved on short
            // or highly gappy protein alignments.
            const string groups[] = {"AVILMFWY", "STNQ", "KRH", "DE", "CGP"};
            auto group = [&](int x) {
                char aa = string("ARNDCQEGHILKMFPSTWYV")[x];
                for (int g = 0; g < 5; ++g) if (groups[g].find(aa) != string::npos) return g;
                return 0;
            };
            for (int i = 0; i < s; ++i) for (int j = i + 1; j < s; ++j) {
                double v = group(i) == group(j) ? 1.45 : 0.85;
                if (string("CGP").find(string("ARNDCQEGHILKMFPSTWYV")[i]) != string::npos ||
                    string("CGP").find(string("ARNDCQEGHILKMFPSTWYV")[j]) != string::npos)
                    v *= 0.9;
                r[static_cast<size_t>(i) * s + j] =
                    r[static_cast<size_t>(j) * s + i] = v;
            }
        }
        // At short evolutionary distances, unordered pair counts are
        // proportional to pi_i*pi_j*exchangeability_ij.  A few nearest
        // alignment pairs provide a modest data-driven correction toward an
        // empirical reversible profile without a costly parameter fit.
        if (close_pairs && !close_pairs->empty()) {
            vector<double> changes(static_cast<size_t>(s) * s, 1.0);
            for (auto [u,v] : *close_pairs) {
                const uint8_t* pu = sample.data() + static_cast<size_t>(u) * sample_len;
                const uint8_t* pv = sample.data() + static_cast<size_t>(v) * sample_len;
                for (int z = 0; z < sample_len; ++z) {
                    if (!pu[z] || !pv[z] || pu[z] == pv[z]) continue;
                    int x = -1, y = -1;
                    if (a.protein) {
                        x = pu[z] - 1; y = pv[z] - 1;
                    } else if (popcount8(pu[z]) == 1 && popcount8(pv[z]) == 1) {
                        x = __builtin_ctz(static_cast<unsigned>(pu[z]));
                        y = __builtin_ctz(static_cast<unsigned>(pv[z]));
                    }
                    if (x < 0 || y < 0 || x >= s || y >= s || x == y) continue;
                    changes[static_cast<size_t>(x) * s + y] += 1.0;
                    changes[static_cast<size_t>(y) * s + x] += 1.0;
                }
            }
            double raw_mean = 0.0;
            int raw_count = 0;
            for (int i = 0; i < s; ++i) for (int j = i + 1; j < s; ++j) {
                raw_mean += changes[static_cast<size_t>(i) * s + j] /
                    std::max(1e-6, pi[i] * pi[j]);
                ++raw_count;
            }
            raw_mean /= std::max(1, raw_count);
            double blend_weight = a.protein ? 0.45 : 0.30;
            for (int i = 0; i < s; ++i) for (int j = i + 1; j < s; ++j) {
                double empirical = (changes[static_cast<size_t>(i) * s + j] /
                    std::max(1e-6, pi[i] * pi[j])) / std::max(1e-6, raw_mean);
                empirical = std::max(0.35, std::min(4.0, empirical));
                double blended = (1.0 - blend_weight) * r[static_cast<size_t>(i) * s + j]
                               + blend_weight * empirical;
                r[static_cast<size_t>(i) * s + j] =
                    r[static_cast<size_t>(j) * s + i] = blended;
            }
        }
        vector<double> q(static_cast<size_t>(s) * s, 0.0);
        for (int i = 0; i < s; ++i) {
            for (int j = 0; j < s; ++j) if (i != j)
                q[static_cast<size_t>(i) * s + j] = r[static_cast<size_t>(i) * s + j] * pi[j];
            q[static_cast<size_t>(i) * s + i] = -std::accumulate(
                q.begin() + static_cast<size_t>(i) * s,
                q.begin() + static_cast<size_t>(i + 1) * s, 0.0);
        }
        double mean = 0.0;
        for (int i = 0; i < s; ++i) mean -= pi[i] * q[static_cast<size_t>(i) * s + i];
        for (double& x : q) x /= mean;
        vector<double> sym(static_cast<size_t>(s) * s, 0.0);
        for (int i = 0; i < s; ++i) for (int j = 0; j < s; ++j)
            sym[static_cast<size_t>(i) * s + j] =
                std::sqrt(pi[i]) * q[static_cast<size_t>(i) * s + j] / std::sqrt(pi[j]);
        jacobi(sym, s, eval, evec);
    }

    void transition(double t, double rate, vector<float>& out) const {
        out.assign(static_cast<size_t>(s) * s, 0.0f);
        for (int i = 0; i < s; ++i) for (int j = 0; j < s; ++j) {
            double z = 0.0;
            for (int k = 0; k < s; ++k) {
                double uk_i = evec[static_cast<size_t>(i) * s + k];
                double uk_j = evec[static_cast<size_t>(j) * s + k];
                z += uk_i * uk_j * std::exp(eval[k] * t * rate);
            }
            z *= std::sqrt(pi[j] / pi[i]);
            out[static_cast<size_t>(i) * s + j] = static_cast<float>(std::max(0.0, z));
        }
        // Roundoff in the eigensystem can make a row differ from one by a
        // few ulps; normalize it to keep long pruning paths stable.
        for (int i = 0; i < s; ++i) {
            double row = 0.0;
            for (int j = 0; j < s; ++j) row += out[static_cast<size_t>(i) * s + j];
            if (row > 0) for (int j = 0; j < s; ++j)
                out[static_cast<size_t>(i) * s + j] = static_cast<float>(out[static_cast<size_t>(i) * s + j] / row);
        }
    }
};

struct LikelihoodEngine {
    Tree* tree = nullptr;
    int n = 0, L = 0, S = 4, G = 4;
    bool protein = false;
    vector<uint8_t> x;
    ReversibleModel model;
    vector<int> parent, parent_edge, order;
    vector<float> edge_p;
    vector<float> down, up;
    vector<float> down_log, up_log;

    size_t cidx(int node, int site, int rate, int state) const {
        return (((static_cast<size_t>(node) * L + site) * G + rate) * S + state);
    }
    size_t lidx(int node, int site, int rate) const {
        return ((static_cast<size_t>(node) * L + site) * G + rate);
    }
    float* cptr(vector<float>& z, int node, int site, int rate) {
        return z.data() + cidx(node, site, rate, 0);
    }
    const float* cptr(const vector<float>& z, int node, int site, int rate) const {
        return z.data() + cidx(node, site, rate, 0);
    }
    const float* eptr(int edge, int rate) const {
        return edge_p.data() +
            (static_cast<size_t>(edge) * G + rate) * S * S;
    }

    void orient() {
        parent.assign(tree->nodes, -2);
        parent_edge.assign(tree->nodes, -1);
        order.clear();
        parent[tree->root] = -1;
        order.push_back(tree->root);
        for (size_t oi = 0; oi < order.size(); ++oi) {
            int u = order[oi];
            for (int e : tree->adj[u]) {
                int v = tree->other(e, u);
                if (v == parent[u]) continue;
                if (parent[v] != -2) continue;
                parent[v] = u;
                parent_edge[v] = e;
                order.push_back(v);
            }
        }
    }

    void allocate() {
        size_t cells = static_cast<size_t>(tree->nodes) * L * G * S;
        size_t logs = static_cast<size_t>(tree->nodes) * L * G;
        down.assign(cells, 0.0f);
        up.assign(cells, 0.0f);
        down_log.assign(logs, 0.0f);
        up_log.assign(logs, 0.0f);
        edge_p.assign(static_cast<size_t>(tree->edges.size()) * G * S * S, 0.0f);
        vector<float> p;
        for (int e = 0; e < static_cast<int>(tree->edges.size()); ++e)
            for (int g = 0; g < G; ++g) {
                model.transition(tree->edges[e].len, model.gamma[g], p);
                std::copy(p.begin(), p.end(), edge_p.begin() +
                    (static_cast<size_t>(e) * G + g) * S * S);
            }
    }

    void initialize_leaves() {
        for (int leaf = 0; leaf < n; ++leaf) {
            for (int z = 0; z < L; ++z) {
                uint8_t xz = x[static_cast<size_t>(leaf) * L + z];
                for (int g = 0; g < G; ++g) {
                    float* v = cptr(down, leaf, z, g);
                    for (int s = 0; s < S; ++s) {
                        bool present = false;
                        if (!xz) present = true;
                        else if (!protein) present = (xz & (1u << s)) != 0;
                        else present = (xz == s + 1);
                        v[s] = present ? 1.0f : 0.0f;
                    }
                    down_log[lidx(leaf, z, g)] = 0.0f;
                }
            }
        }
    }

    void build_down() {
        initialize_leaves();
        for (auto oi = order.rbegin(); oi != order.rend(); ++oi) {
            int u = *oi;
            if (u < n) continue;
            vector<std::pair<int,int>> kids;
            for (int e : tree->adj[u]) {
                int v = tree->other(e, u);
                if (parent[v] == u) kids.push_back({v, e});
            }
            if (kids.empty()) continue;
            int zg_count = L * G;
#pragma omp parallel for schedule(static)
            for (int zg = 0; zg < zg_count; ++zg) {
                int z = zg / G, g = zg % G;
                float value_log = 0.0f;
                float* dst = cptr(down, u, z, g);
                for (int s = 0; s < S; ++s) dst[s] = 1.0f;
                for (auto [v,e] : kids) {
                    const float* p = eptr(e, g);
                    const float* src = cptr(down, v, z, g);
                    float msg[20] = {};
                    for (int i = 0; i < S; ++i) for (int j = 0; j < S; ++j)
                        msg[i] += p[i * S + j] * src[j];
                    for (int i = 0; i < S; ++i) dst[i] *= msg[i];
                    value_log += down_log[lidx(v, z, g)];
                }
                float mx = 0.0f;
                for (int s = 0; s < S; ++s) mx = std::max(mx, dst[s]);
                if (mx < 1e-30f) mx = 1e-30f;
                for (int s = 0; s < S; ++s) dst[s] /= mx;
                down_log[lidx(u, z, g)] = value_log + std::log(mx);
            }
        }
    }

    void build_up() {
        // The root is an artificial degree-two root.  Its outside component
        // is the constant one vector.
        for (int z = 0; z < L; ++z) for (int g = 0; g < G; ++g) {
            float* r = cptr(up, tree->root, z, g);
            for (int s = 0; s < S; ++s) r[s] = 1.0f;
            up_log[lidx(tree->root, z, g)] = 0.0f;
        }
        for (int oi = 0; oi < static_cast<int>(order.size()); ++oi) {
            int u = order[oi];
            vector<std::pair<int,int>> kids;
            for (int e : tree->adj[u]) {
                int v = tree->other(e, u);
                if (parent[v] == u) kids.push_back({v,e});
            }
            for (auto [child, echild] : kids) {
                int zg_count = L * G;
#pragma omp parallel for schedule(static)
                for (int zg = 0; zg < zg_count; ++zg) {
                    int z = zg / G, g = zg % G;
                    float base[20];
                    for (int i = 0; i < S; ++i)
                        base[i] = cptr(up, u, z, g)[i];
                    float blog = up_log[lidx(u, z, g)];
                    for (auto [sib, esib] : kids) if (sib != child) {
                        const float* p = eptr(esib, g);
                        const float* src = cptr(down, sib, z, g);
                        float msg[20] = {};
                        for (int i = 0; i < S; ++i) for (int j = 0; j < S; ++j)
                            msg[i] += p[i * S + j] * src[j];
                        for (int i = 0; i < S; ++i) base[i] *= msg[i];
                        blog += down_log[lidx(sib, z, g)];
                    }
                    float* dst = cptr(up, child, z, g);
                    const float* p = eptr(echild, g);
                    for (int j = 0; j < S; ++j) {
                        dst[j] = 0.0f;
                        for (int i = 0; i < S; ++i) dst[j] += base[i] * p[i * S + j];
                    }
                    float mx = 0.0f;
                    for (int j = 0; j < S; ++j) mx = std::max(mx, dst[j]);
                    if (mx < 1e-30f) mx = 1e-30f;
                    for (int j = 0; j < S; ++j) dst[j] /= mx;
                    up_log[lidx(child, z, g)] = blog + std::log(mx);
                }
            }
        }
    }

    void build() {
        tree->rebuild_adj();
        orient();
        allocate();
        build_down();
        build_up();
    }

    void component_message(int node, int neighbor, int z, int g,
                           float* dst, float& log_scale) const {
        if (parent[node] == neighbor) {
            const float* src = cptr(up, node, z, g);
            for (int s = 0; s < S; ++s) dst[s] = src[s];
            log_scale = up_log[lidx(node, z, g)];
            return;
        }
        int e = -1;
        for (int ee : tree->adj[node]) if (tree->other(ee, node) == neighbor) { e = ee; break; }
        if (e < 0) { for (int s = 0; s < S; ++s) dst[s] = 1.0f; log_scale = 0; return; }
        const float* p = eptr(e, g);
        const float* src = cptr(down, neighbor, z, g);
        float mx = 0.0f;
        for (int i = 0; i < S; ++i) {
            dst[i] = 0.0f;
            for (int j = 0; j < S; ++j) dst[i] += p[i * S + j] * src[j];
            mx = std::max(mx, dst[i]);
        }
        if (mx < 1e-30f) mx = 1e-30f;
        for (int i = 0; i < S; ++i) dst[i] /= mx;
        log_scale = down_log[lidx(neighbor, z, g)] + std::log(mx);
    }

    static double logadd(double a, double b) {
        if (a < b) std::swap(a,b);
        if (a - b > 50.0) return a;
        return a + std::log1p(std::exp(b-a));
    }

    double local_score(int ecentral, int u, int v, int A, int B, int C, int D,
                       int split) const {
        // split 0: AB|CD, split 1: AC|BD, split 2: AD|BC
        double total = 0.0;
        #pragma omp parallel for reduction(+:total) schedule(static)
        for (int z = 0; z < L; ++z) {
            float ma[20], mb[20], mc[20], md[20];
            double site = -INF;
            for (int g = 0; g < G; ++g) {
                float la,lb,lc,ld;
                component_message(u, A, z, g, ma, la);
                component_message(u, B, z, g, mb, lb);
                component_message(v, C, z, g, mc, lc);
                component_message(v, D, z, g, md, ld);
                int x1=0,x2=1,y1=2,y2=3;
                if (split == 1) { x1=0; x2=2; y1=1; y2=3; }
                if (split == 2) { x1=0; x2=3; y1=1; y2=2; }
                float* mm[4] = {ma,mb,mc,md};
                float left[20], right[20];
                for (int i = 0; i < S; ++i) {
                    left[i] = mm[x1][i] * mm[x2][i];
                    right[i] = mm[y1][i] * mm[y2][i];
                }
                float logs[4] = {la,lb,lc,ld};
                double q = 0.0;
                const float* p = eptr(ecentral, g);
                for (int i = 0; i < S; ++i) {
                    double inner = 0.0;
                    for (int j = 0; j < S; ++j) inner += p[i * S + j] * right[j];
                    q += model.pi[i] * left[i] * inner;
                }
                double lq = logs[x1] + logs[x2] + logs[y1] + logs[y2] +
                            std::log(std::max(1e-300, q)) - std::log(static_cast<double>(G));
                site = logadd(site, lq);
            }
            total += site;
        }
        return total;
    }

    void side_at_parent(int pnode, int child, vector<float>& vals,
                        vector<float>& logs) const {
        vals.assign(static_cast<size_t>(L) * G * S, 0.0f);
        logs.assign(static_cast<size_t>(L) * G, 0.0f);
        vector<std::pair<int,int>> kids;
        for (int e : tree->adj[pnode]) {
            int v = tree->other(e, pnode);
            if (parent[v] == pnode) kids.push_back({v,e});
        }
        int zg_count = L * G;
#pragma omp parallel for schedule(static)
        for (int zg = 0; zg < zg_count; ++zg) {
            int z = zg / G, g = zg % G;
            float base[20];
            for (int i = 0; i < S; ++i) base[i] = cptr(up, pnode, z, g)[i];
            float blog = up_log[lidx(pnode,z,g)];
            for (auto [sib,esib] : kids) if (sib != child) {
                const float* p = eptr(esib,g);
                const float* src = cptr(down,sib,z,g);
                float msg[20] = {};
                for (int i=0;i<S;++i) for (int j=0;j<S;++j) msg[i] += p[i*S+j]*src[j];
                for (int i=0;i<S;++i) base[i] *= msg[i];
                blog += down_log[lidx(sib,z,g)];
            }
            float mx=0; for(int i=0;i<S;++i) mx=std::max(mx,base[i]);
            if(mx<1e-30f) mx=1e-30f;
            float* dst=vals.data()+(static_cast<size_t>(z)*G+g)*S;
            for(int i=0;i<S;++i) dst[i]=base[i]/mx;
            logs[static_cast<size_t>(z)*G+g]=blog+std::log(mx);
        }
    }

    double edge_score_from(const vector<float>& side, const vector<float>& side_log,
                           int child, double t) const {
        double total=0.0;
        #pragma omp parallel for reduction(+:total) schedule(static)
        for(int z=0;z<L;++z){
            vector<float> p;
            double site=-INF;
            for(int g=0;g<G;++g){
                model.transition(t,model.gamma[g],p);
                const float* A=side.data()+(static_cast<size_t>(z)*G+g)*S;
                const float* B=cptr(down,child,z,g);
                double q=0;
                for(int i=0;i<S;++i){
                    double inner=0;
                    for(int j=0;j<S;++j) inner += p[i*S+j]*B[j];
                    q += model.pi[i]*A[i]*inner;
                }
                double ll=side_log[static_cast<size_t>(z)*G+g]+
                    down_log[lidx(child,z,g)]+std::log(std::max(1e-300,q))-std::log(static_cast<double>(G));
                site=logadd(site,ll);
            }
            total+=site;
        }
        return total;
    }

    void optimize_branches(int passes) {
        for(int pass=0;pass<passes;++pass){
            build();
            vector<double> new_lengths(tree->edges.size());
#pragma omp parallel for schedule(dynamic, 1)
            for(int e=0;e<static_cast<int>(tree->edges.size());++e){
                int child=-1,pnode=-1;
                int u=tree->edges[e].u,v=tree->edges[e].v;
                if(parent_edge[u]==e){child=u;pnode=v;}
                else if(parent_edge[v]==e){child=v;pnode=u;}
                else { new_lengths[e]=tree->edges[e].len; continue; }
                vector<float> side,logs;
                side_at_parent(pnode,child,side,logs);
                double cur=tree->edges[e].len;
                double cand[7]={cur,cur*0.5,cur*0.75,cur*1.4,cur*2.0,0.02,2.5};
                double best=cur,bscore=-INF;
                for(double& tt:cand){tt=std::max(1e-6,std::min(10.0,tt));double sc=edge_score_from(side,logs,child,tt);if(sc>bscore){bscore=sc;best=tt;}}
                new_lengths[e]=best;
            }
            for(int e=0;e<static_cast<int>(tree->edges.size());++e) tree->edges[e].len=new_lengths[e];
        }
        build();
    }

    struct Move { int edge,u,v,a,b,c,d,best; };

    void ml_nni(int rounds) {
        for(int round=0;round<rounds;++round){
            build();
            vector<Move> moves;
            vector<uint8_t> used(tree->nodes,0);
            for(int e=0;e<static_cast<int>(tree->edges.size());++e){
                int u=tree->edges[e].u,v=tree->edges[e].v;
                if(u<n || v<n || tree->adj[u].size()!=3 || tree->adj[v].size()!=3) continue;
                vector<int> nu,nv;
                for(int ee:tree->adj[u]) if(ee!=e) nu.push_back(tree->other(ee,u));
                for(int ee:tree->adj[v]) if(ee!=e) nv.push_back(tree->other(ee,v));
                if(nu.size()!=2||nv.size()!=2) continue;
                double sc[3];
                sc[0]=local_score(e,u,v,nu[0],nu[1],nv[0],nv[1],0);
                sc[1]=local_score(e,u,v,nu[0],nu[1],nv[0],nv[1],1);
                sc[2]=local_score(e,u,v,nu[0],nu[1],nv[0],nv[1],2);
                int best=0;if(sc[1]>sc[best])best=1;if(sc[2]>sc[best])best=2;
                if(best && sc[best]>sc[0]+0.01 && !used[u] && !used[v]){
                    moves.push_back({e,u,v,nu[0],nu[1],nv[0],nv[1],best});
                    used[u]=used[v]=1;
                }
            }
            if(moves.empty()) break;
            for(const Move& m:moves){
                if (!((tree->edges[m.edge].u == m.u && tree->edges[m.edge].v == m.v) ||
                      (tree->edges[m.edge].u == m.v && tree->edges[m.edge].v == m.u))) continue;
                auto find_edge=[&](int node_x,int node_y){for(int ee:tree->adj[node_x])if(tree->other(ee,node_x)==node_y)return ee;return -1;};
                int eB=find_edge(m.u,m.b), eC=find_edge(m.v,m.c), eD=find_edge(m.v,m.d);
                if(eB<0||eC<0||eD<0) continue;
                if(m.best==1){
                    if(tree->edges[eC].u==m.v)tree->edges[eC].u=m.u;else tree->edges[eC].v=m.u;
                    if(tree->edges[eB].u==m.u)tree->edges[eB].u=m.v;else tree->edges[eB].v=m.v;
                }else{
                    if(tree->edges[eD].u==m.v)tree->edges[eD].u=m.u;else tree->edges[eD].v=m.u;
                    if(tree->edges[eB].u==m.u)tree->edges[eB].u=m.v;else tree->edges[eB].v=m.v;
                }
                tree->rebuild_adj();
            }
            tree->rebuild_adj();
        }
    }
};

static DistanceSet sub_distance_set(const DistanceSet& src, int cap) {
    if (src.k <= cap) return src;
    DistanceSet out;
    out.n = src.n;
    out.k = cap;
    out.states = src.states;
    out.protein = src.protein;
    out.x.resize(static_cast<size_t>(out.n) * out.k);
    for (int i = 0; i < out.n; ++i) for (int z = 0; z < out.k; ++z) {
        int old = static_cast<int>((static_cast<long long>(z) * src.k) / out.k);
        if (old >= src.k) old = src.k - 1;
        out.x[static_cast<size_t>(i) * out.k + z] =
            src.x[static_cast<size_t>(i) * src.k + old];
    }
    return out;
}

static string quote_newick_name(const string& name) {
    bool plain = !name.empty();
    for (unsigned char c : name) {
        if (!(std::isalnum(c) || c == '_' || c == '-' || c == '.')) { plain = false; break; }
    }
    if (plain) return name;
    string q = "'";
    for (char c : name) {
        if (c == '\'') q += "''";
        else q.push_back(c);
    }
    q.push_back('\'');
    return q;
}

static void write_newick_node(std::ostream& out, const Tree& t, const Alignment& a,
                              int node, int parent) {
    if (node < t.nleaves) {
        out << quote_newick_name(a.names[node]);
        return;
    }
    out << '(';
    bool first = true;
    for (int e : t.adj[node]) {
        int child = t.other(e, node);
        if (child == parent) continue;
        if (!first) out << ',';
        first = false;
        write_newick_node(out, t, a, child, node);
        out << ':' << std::setprecision(9) << std::fixed
            << std::max(1e-8, std::min(100.0, t.edges[e].len));
    }
    out << ')';
}

static void write_newick(const string& path, const Tree& t, const Alignment& a) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot open output tree: " + path);
    if (a.n == 1) {
        out << quote_newick_name(a.names[0]) << ";\n";
        return;
    }
    int print_root = t.root;
    for (int node = t.nleaves; node < t.nodes; ++node) {
        if (t.adj[node].size() == 3) { print_root = node; break; }
    }
    write_newick_node(out, t, a, print_root, -1);
    out << ";\n";
}

static int run_builder(const string& msa_path, const string& out_path, int threads) {
    Alignment a = read_alignment(msa_path);
    if (static_cast<int>(a.names.size()) != a.n)
        throw std::runtime_error("malformed FASTA headers");
    if (a.n == 0) throw std::runtime_error("empty alignment");

    int dist_cap;
    if (a.n > 4000) dist_cap = std::min(a.length, 1000);
    else if (a.n > 1000) dist_cap = std::min(a.length, 1400);
    else dist_cap = std::min(a.length, 1800);
    vector<int> dist_sites = choose_sites(a, dist_cap, 917351u);
    DistanceSet ds;
    ds.n = a.n; ds.k = static_cast<int>(dist_sites.size());
    ds.states = a.states; ds.protein = a.protein;
    ds.x = compact_sites(a, dist_sites);

    vector<float> matrix = make_distance_matrix(ds, threads);
    vector<std::pair<int,int>> close_pairs;
    {
        int near_k = std::min(5, std::max(1, a.n - 1));
        close_pairs.reserve(static_cast<size_t>(a.n) * near_k);
        for (int i = 0; i < a.n; ++i) {
            vector<int> h = initial_hits(i, near_k, matrix, a.n);
            for (int j : h) if (i < j) close_pairs.push_back({i,j});
        }
    }
    RawTree raw = relaxed_nj(matrix, a.n, true);
    Tree tree = materialize_tree(raw);
    matrix.clear();
    matrix.shrink_to_fit();

    // A shorter, regularly spaced distance sample is enough for the quartet
    // tests and keeps the O(n) NNI sweep inexpensive on very large inputs.
    DistanceSet quartet_ds = sub_distance_set(ds, a.n > 4000 ? 240 : 320);
    int distance_rounds = a.n > 4000 ? 1 : (a.n > 1000 ? 5 : 8);
    distance_nni(tree, quartet_ds, distance_rounds);

    int like_cap;
    if (a.protein) {
        like_cap = a.n > 3000 ? 260 : (a.n > 1000 ? 300 : 420);
    } else {
        like_cap = a.n > 5000 ? 500 : (a.n > 1500 ? 480 : 700);
    }
    like_cap = std::min(a.length, like_cap);
    vector<int> like_sites = choose_likelihood_sites(a, like_cap, 190731u);
    vector<uint8_t> like_x = compact_sites(a, like_sites);

    ReversibleModel model;
    model.make(a, like_x, static_cast<int>(like_sites.size()),
               close_pairs.empty() ? nullptr : &close_pairs);
    LikelihoodEngine engine;
    engine.tree = &tree;
    engine.n = a.n;
    engine.L = static_cast<int>(like_sites.size());
    engine.S = a.states;
    engine.protein = a.protein;
    engine.x = std::move(like_x);
    engine.model = std::move(model);

    // The likelihood stage is deliberately bounded by a site sample.  It is
    // enough to make real ML decisions while retaining predictable scaling
    // on concatenated matrices.
    int branch_passes = a.protein ? (a.n <= 1800 ? 1 : 0) : (a.n <= 5000 ? 1 : 0);
    if (branch_passes && a.n <= 1500) engine.optimize_branches(1);
    engine.ml_nni(a.n > 5000 ? 1 : (a.n > 1500 ? 3 : 6));
    if (branch_passes) engine.optimize_branches(branch_passes);
    else engine.build();
    write_newick(out_path, tree, a);
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: " << argv[0] << " <msa.fasta> <out.nwk> <threads>\n";
        return 2;
    }
    try {
        int threads = std::max(1, std::atoi(argv[3]));
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        return run_builder(argv[1], argv[2], threads);
    } catch (const std::exception& e) {
        std::cerr << "treebuild: " << e.what() << "\n";
        return 1;
    }
}
