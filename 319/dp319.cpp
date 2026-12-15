// Configuration DP + branch and bound for Erdos #319, on the layer graph
// exported by dp319_export.py.  Same algorithm as dp319v2.py (see there for the
// correctness argument), reimplemented in C++ over state indices.
// Usage: dp319 graph.txt LB   -> prints "F <f>" and "A n:sign ..." for a witness
//        of size f > LB if one exists (searches T = LB+1, LB+2, ...), else "F <LB> none".
#include <bits/stdc++.h>
using namespace std;

int N, E, W;
vector<int> elems;
vector<int> nsz, idx0;
vector<vector<int>> UB;
vector<vector<array<int, 3>>> TR;
unordered_map<string, int> failmemo;
#ifdef DOM
struct Ent { vector<uint64_t> bits; int need; };
vector<vector<vector<Ent>>> dmemo;  // [i][s] -> entries
size_t dcount = 0;
#endif
long long calls = 0;

static inline void put(string &k, uint32_t x) {
    for (int b = 0; b < W; b++) k.push_back((char)((x >> (8 * b)) & 255));
}

vector<pair<int, int>> path;

int RELAX_FROM = 1 << 30;  // layers >= this use the R-dropping relaxation
unordered_map<long long, int> okneed;  // (i,s) -> largest need known feasible with R = {}
bool feas(int i, int s, const vector<int> &R, int need);
static bool relax_ok(int i, int s, int need) {
    long long k = ((long long)i << 32) | (unsigned)s;
    auto it = okneed.find(k);
    if (it != okneed.end() && need <= it->second) return true;
    size_t ps = path.size();
    bool r = feas(i, s, vector<int>(), need);
    path.resize(ps);
    if (r) { if (it == okneed.end()) okneed.emplace(k, need); else it->second = max(it->second, need); }
    return r;
}
bool feas(int i, int s, const vector<int> &R, int need) {
    calls++;
    if (UB[i][s] < need) return false;
    if (i == E) return true;
    // relaxation: the future part must itself be zero-sum-free (drop R)
    if (i >= RELAX_FROM && !R.empty() && !relax_ok(i, s, need)) return false;
#ifdef DOM
    int nw = (nsz[i] + 63) / 64;
    vector<uint64_t> rb(nw, 0);
    for (int x : R) rb[x >> 6] |= 1ULL << (x & 63);
    {
        auto &bucket = dmemo[i][s];
        for (auto &en : bucket) {
            if (en.need > need) continue;
            bool sub = true;
            for (int w = 0; w < nw; w++) if (en.bits[w] & ~rb[w]) { sub = false; break; }
            if (sub) return false;
        }
    }
#else
    string key;
    key.reserve(2 + W * (1 + R.size()));
    put(key, (uint32_t)i);
    put(key, (uint32_t)s);
    for (int x : R) put(key, (uint32_t)x);
    auto it = failmemo.find(key);
    if (it != failmemo.end() && need >= it->second) return false;
#endif
    const auto &tr = TR[i];
    int z1 = idx0[i + 1];
    for (int c = 1; c <= 2; c++) {
        int t = tr[s][c];
        if (t < 0) continue;
        // new R: {x (skip) : x in R, in G1} u {x+d} u {d}; reject if 0 created
        vector<int> nR;
        nR.reserve(2 * R.size() + 1);
        bool bad = false;
        for (int x : R) {
            int y = tr[x][c];
            if (y >= 0) {
                if (y == z1) { bad = true; break; }
                nR.push_back(y);
            }
            int y0 = tr[x][0];
            if (y0 >= 0) nR.push_back(y0);
        }
        if (bad) continue;
        int dd = tr[idx0[i]][c];  // the singleton {d}
        if (dd >= 0) nR.push_back(dd);
        sort(nR.begin(), nR.end());
        nR.erase(unique(nR.begin(), nR.end()), nR.end());
        // 0 in nR can only come from x+d == 0 (checked) -- x itself in R is never 0
        if (feas(i + 1, t, nR, need - 1)) {
            path.push_back({i, c == 1 ? 1 : -1});
            return true;
        }
    }
    {
        int t = tr[s][0];
        if (t >= 0) {
            vector<int> nR;
            nR.reserve(R.size());
            for (int x : R) {
                int y0 = tr[x][0];
                if (y0 >= 0) nR.push_back(y0);
            }
            // skip map is injective (same value), order preserved
            if (feas(i + 1, t, nR, need)) return true;
        }
    }
#ifdef DOM
    {
        auto &bucket = dmemo[i][s];
        // drop entries dominated by the new one (superset R and need >= )
        size_t k = 0;
        for (size_t j = 0; j < bucket.size(); j++) {
            auto &en = bucket[j];
            bool dominated = en.need >= need;
            if (dominated) for (int w = 0; w < nw; w++) if (rb[w] & ~en.bits[w]) { dominated = false; break; }
            if (!dominated) { if (k != j) bucket[k] = std::move(bucket[j]); k++; }
        }
        dcount -= bucket.size() - k;
        bucket.resize(k);
        bucket.push_back({rb, need});
        dcount++;
    }
#else
    if (it == failmemo.end()) failmemo.emplace(std::move(key), need);
    else if (need < it->second) it->second = need;
#endif
    return false;
}

// best2(i,s,R2): max |B|, B subset of elems[i:], s + sum(B) = 0, B has no nonempty
// zero-sum subset (R2 = filtered nonempty subset sums of the part of B chosen so far).
// Used as a tighter upper bound UB2[i][s] = best2(i,s,{}) for the main search:
// the future part B of a minimal A never contains a nonempty zero-sum subset.
unordered_map<string, int> memo2;
int best2(int i, int s, const vector<int> &R) {
    if (UB[i][s] < 0) return -1;
    if (i == E) return 0;
    string key;
    key.reserve(W * (2 + R.size()));
    put(key, (uint32_t)i); put(key, (uint32_t)s);
    for (int x : R) put(key, (uint32_t)x);
    auto it = memo2.find(key);
    if (it != memo2.end()) return it->second;
    const auto &tr = TR[i];
    int z1 = idx0[i + 1];
    int res = -1;
    int t0 = tr[s][0];
    if (t0 >= 0) {
        vector<int> nR;
        for (int x : R) { int y0 = tr[x][0]; if (y0 >= 0) nR.push_back(y0); }
        res = best2(i + 1, t0, nR);
    }
    for (int c = 1; c <= 2; c++) {
        int t = tr[s][c];
        if (t < 0) continue;
        if (UB[i + 1][t] + 1 <= res) continue;  // cannot improve
        vector<int> nR;
        bool bad = false;
        for (int x : R) {
            int y = tr[x][c];
            if (y >= 0) { if (y == z1) { bad = true; break; } nR.push_back(y); }
            int y0 = tr[x][0];
            if (y0 >= 0) nR.push_back(y0);
        }
        if (bad) continue;
        int dd = tr[idx0[i]][c];
        if (dd >= 0) nR.push_back(dd);
        sort(nR.begin(), nR.end());
        nR.erase(unique(nR.begin(), nR.end()), nR.end());
        int sub = best2(i + 1, t, nR);
        if (sub >= 0) res = max(res, sub + 1);
    }
    memo2.emplace(std::move(key), res);
    return res;
}

int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r");
    int LB = atoi(argv[2]);
    if (fscanf(f, "%d %d", &N, &E) != 2) return 1;
    elems.resize(E);
    for (auto &x : elems) if (fscanf(f, "%d", &x) != 1) return 1;
    nsz.resize(E + 1); idx0.resize(E + 1); UB.resize(E + 1); TR.resize(E + 1);
    int maxn = 0;
    for (int i = 0; i <= E; i++) {
        if (fscanf(f, "%d %d", &nsz[i], &idx0[i]) != 2) return 1;
        maxn = max(maxn, nsz[i]);
        UB[i].resize(nsz[i]);
        if (i < E) TR[i].resize(nsz[i]);
        for (int k = 0; k < nsz[i]; k++) {
            if (fscanf(f, "%d", &UB[i][k]) != 1) return 1;
            if (i < E) for (int c = 0; c < 3; c++) if (fscanf(f, "%d", &TR[i][k][c]) != 1) return 1;
        }
    }
    fclose(f);
#ifdef DOM
    dmemo.resize(E + 1);
    for (int i = 0; i <= E; i++) dmemo[i].resize(nsz[i]);
#endif
    W = maxn < 256 ? 1 : maxn < 65536 ? 2 : 3;
    if (maxn >= (1 << 24)) W = 4;
    fprintf(stderr, "N=%d E=%d maxlayer=%d W=%d\n", N, E, maxn, W);
    if (getenv("E319_RELAX")) {
        int P0 = atoi(getenv("E319_RELAX"));
        auto lpf = [](int n) { int b = 1, m = n; for (int d = 2; d * d <= m; d++) while (m % d == 0) { b = d; m /= d; } return m > 1 ? max(b, m) : b; };
        int b = E;
        while (b > 0 && lpf(elems[b - 1]) <= P0) b--;
        RELAX_FROM = b;
        fprintf(stderr, "relaxation from layer %d (P0=%d)\n", b, P0);
    }
    if (getenv("E319_P0")) {
        int P0 = atoi(getenv("E319_P0"));
        auto lpf = [](int n) { int b = 1, m = n; for (int d = 2; d * d <= m; d++) while (m % d == 0) { b = d; m /= d; } return m > 1 ? max(b, m) : b; };
        int b = E;
        while (b > 0 && lpf(elems[b - 1]) <= P0) b--;
        long long tightened = 0;
        for (int i = E; i >= b; i--) {
            for (int k = 0; k < nsz[i]; k++) {
                if (UB[i][k] < 0) continue;
                int u2 = best2(i, k, vector<int>());
                if (u2 < UB[i][k]) { tightened++; UB[i][k] = u2; }
            }
        }
        fprintf(stderr, "UB2 from layer %d (P0=%d): tightened %lld, memo2 %zu\n", b, P0, tightened, memo2.size());
        memo2.clear(); memo2.rehash(0);
    }
    int best = LB;
    vector<pair<int, int>> bestpath;
    int T = LB + 1;
    while (true) {
        bool found = false;
        for (int j = 0; j < E && !found; j++) {
            if (idx0[j] < 0) continue;
            int s = TR[j][idx0[j]][1];
            if (s < 0) continue;
            path.clear();
            if (feas(j + 1, s, vector<int>(), T - 1)) {
                path.push_back({j, 1});
                found = true;
            }
        }
        if (!found) break;
        best = (int)path.size();
        bestpath = path;
        fprintf(stderr, "  found %d (memo %zu, calls %lld)\n", best, failmemo.size(), calls);
        T = best + 1;
    }
    printf("F %d\n", best);
    if (bestpath.empty()) printf("A none\n");
    else {
        printf("A");
        for (auto &p : bestpath) printf(" %d:%d", elems[p.first], p.second);
        printf("\n");
    }
#ifdef DOM
    printf("MEMO %zu CALLS %lld\n", dcount, calls);
#else
    printf("MEMO %zu CALLS %lld\n", failmemo.size(), calls);
#endif
    if (getenv("E319_STATS")) {
        vector<long long> cnt(E + 1), rs(E + 1);
        for (auto &kv : failmemo) {
            const string &k = kv.first;
            uint32_t i = 0;
            for (int b = 0; b < W; b++) i |= (uint32_t)(unsigned char)k[b] << (8 * b);
            cnt[i]++;
            rs[i] += (long long)(k.size() / W) - 2;
        }
        for (int i = 0; i <= E; i++)
            if (cnt[i]) fprintf(stderr, "layer %d elem %d lpf-group  memo %lld  avg|R| %.1f  layer_states %d\n", i, i < E ? elems[i] : 0, cnt[i], (double)rs[i] / cnt[i], nsz[i]);
    }
    return 0;
}
