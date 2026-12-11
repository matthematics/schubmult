// kernel_classical.h: signed Bruhat-chain and Chevalley kernels for stable types B/C/D.
#pragma once

#include "schub_common.h"

#include <limits>
#include <unordered_map>

typedef std::vector<int> ClassicalPerm;
typedef long long ClassicalCoef;

struct ClassicalPermHash {
    size_t operator()(const ClassicalPerm& w) const {
        uint64_t h = 0x9E3779B97F4A7C15ULL;
        for (int x : w) {
            h ^= (uint64_t)(uint32_t)x;
            h *= 0xFF51AFD7ED558CCDULL;
            h ^= h >> 33;
        }
        return (size_t)h;
    }
};

typedef std::unordered_map<ClassicalPerm, ClassicalCoef, ClassicalPermHash> ClassicalAction;

struct ClassicalKey {
    ClassicalPerm w;
    int a, b;
    bool operator==(const ClassicalKey& o) const { return w == o.w && a == o.a && b == o.b; }
};

struct ClassicalKeyHash {
    size_t operator()(const ClassicalKey& x) const {
        size_t h = ClassicalPermHash{}(x.w);
        h ^= (size_t)(uint32_t)x.a + 0x9E3779B9U + (h << 6) + (h >> 2);
        h ^= (size_t)(uint32_t)x.b + 0x9E3779B9U + (h << 6) + (h >> 2);
        return h;
    }
};

static ClassicalPerm classical_trim(ClassicalPerm w) {
    while (!w.empty() && w.back() == (int)w.size()) w.pop_back();
    return w;
}

static ClassicalPerm classical_pad(const ClassicalPerm& w, int n) {
    if (n > MAXN) die("classical signed product exceeds MAXN; rebuild with a larger -DMAXN");
    ClassicalPerm out = w;
    for (int i = (int)out.size(); i < n; ++i) out.push_back(i + 1);
    return out;
}

static int classical_length_bc(const ClassicalPerm& w) {
    int length = 0;
    for (size_t i = 0; i < w.size(); ++i) {
        if (w[i] < 0) length -= w[i];
        for (size_t j = i + 1; j < w.size(); ++j) length += w[i] > w[j];
    }
    return length;
}

static ClassicalCoef classical_add_checked(ClassicalCoef a, ClassicalCoef b) {
    if ((b > 0 && a > std::numeric_limits<ClassicalCoef>::max() - b) ||
        (b < 0 && a < std::numeric_limits<ClassicalCoef>::min() - b))
        die("classical coefficient exceeds the native integer range");
    return a + b;
}

static ClassicalCoef classical_mul_checked(ClassicalCoef a, ClassicalCoef b) {
    if (!a || !b) return 0;
    if (a == -1 && b == std::numeric_limits<ClassicalCoef>::min()) die("classical coefficient exceeds the native integer range");
    if (b == -1 && a == std::numeric_limits<ClassicalCoef>::min()) die("classical coefficient exceeds the native integer range");
    if (a > 0) {
        if (b > 0 && a > std::numeric_limits<ClassicalCoef>::max() / b) die("classical coefficient exceeds the native integer range");
        if (b < 0 && b < std::numeric_limits<ClassicalCoef>::min() / a) die("classical coefficient exceeds the native integer range");
    } else {
        if (b > 0 && a < std::numeric_limits<ClassicalCoef>::min() / b) die("classical coefficient exceeds the native integer range");
        if (b < 0 && a < std::numeric_limits<ClassicalCoef>::max() / b) die("classical coefficient exceeds the native integer range");
    }
    return a * b;
}

static void classical_add(ClassicalAction& out, const ClassicalPerm& w, ClassicalCoef c) {
    if (!c) return;
    auto it = out.find(w);
    if (it == out.end()) {
        out.emplace(w, c);
        return;
    }
    it->second = classical_add_checked(it->second, c);
    if (!it->second) out.erase(it);
}

struct ClassicalCover {
    ClassicalPerm w;
    std::vector<int> letters;
};

static std::vector<ClassicalCover> classical_suffix_covers(const ClassicalPerm& v, int k) {
    int n = std::max((int)v.size(), k) + 1;
    ClassicalPerm full = classical_pad(v, n);
    int target = classical_length_bc(full) + 1;
    std::vector<ClassicalCover> out;
    for (int i = 0; i < n; ++i) {
        int vi = full[i];
        if (i >= k) {
            ClassicalPerm w = full;
            w[i] = -vi;
            if (classical_length_bc(w) == target) out.push_back({classical_trim(std::move(w)), {vi}});
        }
        for (int j = i + 1; j < n; ++j) {
            if (j < k) continue;
            int vj = full[j];
            if (i < k) {
                ClassicalPerm w = full;
                w[i] = vj;
                w[j] = vi;
                if (classical_length_bc(w) == target) out.push_back({classical_trim(std::move(w)), {-vi}});
            }
            ClassicalPerm w = full;
            w[i] = -vj;
            w[j] = -vi;
            if (classical_length_bc(w) == target) {
                out.push_back({classical_trim(std::move(w)), i >= k ? std::vector<int>{vi, vj} : std::vector<int>{vi}});
            }
        }
    }
    return out;
}

struct ClassicalChainState {
    ClassicalPerm w;
    int last;
    bool operator==(const ClassicalChainState& o) const { return w == o.w && last == o.last; }
};

struct ClassicalChainStateHash {
    size_t operator()(const ClassicalChainState& x) const {
        size_t h = ClassicalPermHash{}(x.w);
        h ^= (size_t)(uint32_t)x.last + 0x9E3779B9U + (h << 6) + (h >> 2);
        return h;
    }
};

typedef std::unordered_map<ClassicalChainState, ClassicalCoef, ClassicalChainStateHash> ClassicalChainLevel;
typedef std::unordered_map<ClassicalKey, std::vector<ClassicalChainLevel>, ClassicalKeyHash> ClassicalChainCache;

static ClassicalChainCache& classical_chain_cache() {
    static auto* cache = new ClassicalChainCache();
    return *cache;
}

static size_t& classical_chain_state_count() {
    static size_t count = 0;
    return count;
}

static std::unordered_map<ClassicalKey, ClassicalAction, ClassicalKeyHash>& classical_theta_cache() {
    static auto* cache = new std::unordered_map<ClassicalKey, ClassicalAction, ClassicalKeyHash>();
    return *cache;
}

static size_t& classical_theta_term_count() {
    static size_t count = 0;
    return count;
}

static ClassicalAction classical_theta(const ClassicalPerm& v, int k, int p) {
    if (p < 0 || k < 0) return {};
    ClassicalKey result_key{v, k, p};
    auto& result_cache = classical_theta_cache();
    size_t& result_terms = classical_theta_term_count();
    if (result_cache.size() > 8192 || result_terms > 250000) {
        result_cache.clear();
        result_terms = 0;
    }
    auto result_it = result_cache.find(result_key);
    if (result_it != result_cache.end()) return result_it->second;
    ClassicalKey base{v, k, 0};
    ClassicalChainCache& cache = classical_chain_cache();
    size_t& chain_states = classical_chain_state_count();
    if (cache.size() > 8192 || chain_states > 250000) {
        cache.clear();
        chain_states = 0;
    }
    auto& levels = cache[base];
    if (levels.empty()) {
        levels.push_back({{{v, std::numeric_limits<int>::min()}, 1}});
        ++chain_states;
    }
    while ((int)levels.size() <= p && !levels.back().empty()) {
        ClassicalChainLevel next;
        for (const auto& state : levels.back()) {
            for (const ClassicalCover& cover : classical_suffix_covers(state.first.w, k)) {
                for (int letter : cover.letters) {
                    if (letter > state.first.last) {
                        ClassicalChainState key{cover.w, letter};
                        auto it = next.find(key);
                        if (it == next.end()) next.emplace(std::move(key), state.second);
                        else it->second = classical_add_checked(it->second, state.second);
                    }
                }
            }
        }
        chain_states += next.size();
        levels.push_back(std::move(next));
    }
    ClassicalAction out;
    if (p < (int)levels.size()) {
        for (const auto& state : levels[p]) classical_add(out, state.first.w, state.second);
    }
    if (out.size() <= 32768) {
        if (result_terms + out.size() > 250000) {
            result_cache.clear();
            result_terms = 0;
        }
        result_cache.emplace(std::move(result_key), out);
        result_terms += out.size();
    }
    if (chain_states > 250000) {
        cache.clear();
        chain_states = 0;
    }
    return out;
}

static ClassicalAction classical_d_chevalley_uncached(const ClassicalPerm& v, int a) {
    int n = std::max((int)v.size(), a + 1) + 1;
    ClassicalPerm full = classical_pad(v, n);
    ClassicalAction out;
    for (int other = 0; other < n; ++other) {
        if (other == a) continue;
        int i = std::min(a, other), j = std::max(a, other);
        int p = full[i], q = full[j];
        bool between = false;
        for (int k = i + 1; k < j; ++k) between |= p < full[k] && full[k] < q;
        if (p < q && !between) {
            ClassicalPerm w = full;
            std::swap(w[i], w[j]);
            classical_add(out, classical_trim(std::move(w)), a == i ? 1 : -1);
        }
        if (p + q > 0) {
            int low = std::max({0, -p, -q}), high = std::max(p, q);
            bool between_signed = false, earlier_abs = false;
            for (int k = i + 1; k < j; ++k) between_signed |= -p < full[k] && full[k] < q;
            for (int k = 0; k < i; ++k) earlier_abs |= low < std::abs(full[k]) && std::abs(full[k]) < high;
            if (!between_signed && !earlier_abs) {
                ClassicalPerm w = full;
                w[i] = -q;
                w[j] = -p;
                classical_add(out, classical_trim(std::move(w)), -1);
            }
        }
    }
    return out;
}

static ClassicalAction classical_d_chevalley(const ClassicalPerm& v, int a) {
    static auto* cache = new std::unordered_map<ClassicalKey, ClassicalAction, ClassicalKeyHash>();
    static size_t term_count = 0;
    ClassicalKey key{v, a, 0};
    if (cache->size() > 4096 || term_count > 250000) {
        cache->clear();
        term_count = 0;
    }
    auto it = cache->find(key);
    if (it != cache->end()) return it->second;
    ClassicalAction out = classical_d_chevalley_uncached(v, a);
    if (out.size() <= 4096) {
        if (term_count + out.size() > 250000) {
            cache->clear();
            term_count = 0;
        }
        cache->emplace(std::move(key), out);
        term_count += out.size();
    }
    return out;
}

static ClassicalAction classical_d_elem_impl(const ClassicalPerm& v, int k, int p,
                                              std::unordered_map<ClassicalKey, ClassicalAction, ClassicalKeyHash>& memo) {
    ClassicalKey key{v, k, p};
    auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    ClassicalAction out;
    if (p == 0) {
        out.emplace(v, 1);
    } else if (p <= k) {
        out = classical_d_elem_impl(v, k - 1, p, memo);
        for (const auto& term : classical_d_elem_impl(v, k - 1, p - 1, memo)) {
            for (const auto& cover : classical_d_chevalley(term.first, k - 1)) {
                classical_add(out, cover.first, classical_mul_checked(term.second, cover.second));
            }
        }
    }
    memo.emplace(std::move(key), out);
    return out;
}

static ClassicalAction classical_d_elem(const ClassicalPerm& v, int k, int p) {
    std::unordered_map<ClassicalKey, ClassicalAction, ClassicalKeyHash> memo;
    return classical_d_elem_impl(v, k, p, memo);
}

static ClassicalAction classical_d_qrow(const ClassicalPerm& v, int p) {
    if (p < 0) return {};
    int m = std::max((int)v.size(), 1) + p;
    if (m + 1 > MAXN) die("classical type D row exceeds MAXN; rebuild with a larger -DMAXN");
    std::vector<ClassicalAction> levels((size_t)p + 1);
    levels[0].emplace(v, 1);
    for (int a = 0; a < m; ++a) {
        int first = std::min(a + 1, p);
        int stop = std::max(0, p - m + a);
        for (int d = first; d > stop; --d) {
            ClassicalAction& current = levels[d];
            for (const auto& term : levels[d - 1]) {
                for (const auto& cover : classical_d_chevalley(term.first, a)) {
                    if ((int)cover.first.size() <= m) {
                        classical_add(current, cover.first, classical_mul_checked(term.second, cover.second));
                    }
                }
            }
        }
    }
    if (p % 2 == 0) return levels[p];
    ClassicalAction out;
    for (const auto& term : levels[p]) classical_add(out, term.first, classical_mul_checked(-1, term.second));
    return out;
}

static ClassicalAction classical_elem_pieri(const ClassicalPerm& v, int k, int p, bool type_d) {
    if (type_d) return classical_d_elem(v, k, p);
    if (p < 0 || p > k) return {};
    ClassicalAction out;
    for (int j = 0; j <= p; ++j) {
        ClassicalAction first = classical_theta(v, 0, j);
        for (const auto& y : first) {
            for (const auto& w : classical_theta(y.first, k, p - j)) {
                ClassicalCoef c = classical_mul_checked(y.second, w.second);
                if (j % 2) c = -c;
                classical_add(out, w.first, c);
            }
        }
    }
    return out;
}

static ClassicalAction classical_row_pieri(const ClassicalAction& state, int p, bool type_d) {
    if (!p) return state;
    ClassicalAction out;
    for (const auto& term : state) {
        ClassicalAction row = type_d ? classical_d_qrow(term.first, p) : classical_theta(term.first, 0, p);
        for (const auto& w : row) classical_add(out, w.first, classical_mul_checked(term.second, w.second));
    }
    return out;
}

