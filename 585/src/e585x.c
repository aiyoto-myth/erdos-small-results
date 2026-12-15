/*
 * e585x.c -- Erdos #585 small cases.
 * A graph is "good" if no vertex set S spans two edge-disjoint cycles
 * (equivalently, two edge-disjoint Hamiltonian cycles of G[S], |S|>=5).
 *
 * Modes (graphs as graph6 on stdin, n <= 16):
 *   check            print "<g6> good|bad" for every input graph (global check)
 *   extend T [-c F]  input: graphs on n-1 vertices. For each, add a vertex v
 *                    whose degree is minimum in the new graph, in all ways such
 *                    that the new graph has >= T edges; keep the new graphs that
 *                    stay good (only sets containing v are tested, sound because
 *                    the parent is good). Prints canonical graph6 of kept graphs.
 *                    With -c F, writes a certificate "g6 C1 C2" for every rejected
 *                    candidate to file F (C1,C2 = vertex sequences).
 *   pair NB EB D [-c F]  input: good graphs on NB vertices with EB edges; adds two
 *                    adjacent vertices of degree D so that the result has minimum
 *                    degree >= D; prints every good result (see mode_pair).
 * Stats go to stderr.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "gtools.h"

typedef unsigned __int128 u128;

static int N;
static uint32_t adj[16];
static int eid[16][16];

/* ---------- graph6 ---------- */
static int read_g6(const char *s, int *n, uint32_t *a) {
    int nn = s[0] - 63;
    if (nn < 0 || nn > 16) return 0;
    *n = nn;
    for (int i = 0; i < nn; i++) a[i] = 0;
    int k = 0, p = 1, bit = 0, x = 0;
    for (int j = 1; j < nn; j++)
        for (int i = 0; i < j; i++) {
            if (bit == 0) { x = s[p++] - 63; bit = 6; }
            bit--;
            if ((x >> bit) & 1) { a[i] |= 1u << j; a[j] |= 1u << i; }
            k++;
        }
    return 1;
}
static void write_g6(char *out, int n, const uint32_t *a) {
    int p = 0, bit = 6, x = 0;
    out[p++] = 63 + n;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++) {
            bit--;
            if ((a[i] >> j) & 1) x |= 1 << bit;
            if (bit == 0) { out[p++] = 63 + x; x = 0; bit = 6; }
        }
    if (bit != 6) out[p++] = 63 + x;
    out[p] = 0;
}

static void setup_eid(int n) {
    int k = 0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) { eid[i][j] = eid[j][i] = k++; }
}

/* ---------- cycle-pair search ---------- */
typedef struct { u128 e; uint64_t seq; int len; int next; } Cyc;
static Cyc *pool; static int npool, cappool;
static int bhead[1 << 16];
static int touched[1 << 16], ntouched;
static int path[17];
static int X;              /* start vertex */
static uint32_t ALLOW;     /* vertices allowed on cycles */
static int found;
static Cyc w1, w2;         /* witness */

static inline u128 ebit(int a, int b) { return (u128)1 << eid[a][b]; }

static void store_or_test(uint32_t S, u128 E, int len) {
    /* every vertex of S needs >= 4 neighbours inside S */
    for (uint32_t t = S; t; t &= t - 1) {
        int v = __builtin_ctz(t);
        if (__builtin_popcount(adj[v] & S) < 4) return;
    }
    if (bhead[S] == -2) { bhead[S] = -1; touched[ntouched++] = S; }
    for (int c = bhead[S]; c >= 0; c = pool[c].next)
        if ((pool[c].e & E) == 0) {
            found = 1;
            w1 = pool[c];
            w2.e = E; w2.len = len; w2.seq = 0;
            for (int i = 0; i < len; i++) w2.seq |= (uint64_t)path[i] << (4 * i);
            return;
        }
    if (npool == cappool) {
        cappool = cappool ? 2 * cappool : 1 << 16;
        pool = realloc(pool, sizeof(Cyc) * cappool);
    }
    Cyc *c = &pool[npool];
    c->e = E; c->len = len; c->seq = 0;
    for (int i = 0; i < len; i++) c->seq |= (uint64_t)path[i] << (4 * i);
    c->next = bhead[S]; bhead[S] = npool; npool++;
}

static int LEN;            /* only cycles of exactly this length */
static void dfs(int u, int depth, uint32_t V, u128 E) {
    /* path[0..depth-1], u = path[depth-1] */
    uint32_t nb = adj[u] & ALLOW;
    if (depth == LEN) {
        if ((nb >> X & 1) && path[1] < u) store_or_test(V, E | ebit(u, X), depth);
        return;
    }
    nb &= ~V;
    /* look-ahead: after adding y, rem-1 more vertices are added, then the cycle closes at X */
    int rem = LEN - depth;
    uint32_t ax = adj[X] & ALLOW & ~V;
    if (rem == 1) nb &= ax;                      /* y must be adjacent to X */
    while (nb) {
        int y = __builtin_ctz(nb); nb &= nb - 1;
        if (rem == 2 && !(adj[y] & ax & ~(1u << y))) continue;  /* y needs a common unvisited neighbour with X */
        path[depth] = y;
        dfs(y, depth + 1, V | (1u << y), E | ebit(u, y));
        if (found) return;
    }
}

static void reset_buckets(void) {
    for (int i = 0; i < ntouched; i++) bhead[touched[i]] = -2;
    ntouched = 0; npool = 0;
}

/* 4-core of the graph restricted to mask */
static uint32_t core4(uint32_t m) {
    int ch = 1;
    while (ch) {
        ch = 0;
        for (uint32_t t = m; t; t &= t - 1) {
            int v = __builtin_ctz(t);
            if (__builtin_popcount(adj[v] & m) < 4) { m &= ~(1u << v); ch = 1; }
        }
    }
    return m;
}

/* search pairs whose vertex set contains x and lies in allow.
   Both cycles of a pair pass through x, so enumerating cycles through x suffices. */
/* ---- method S: enumerate vertex sets S first ----
   S must contain x, lie in allow, and G[S] must have minimum degree >= 4.
   For each such S, enumerate the Hamiltonian cycles of G[S] through x and look
   for two edge-disjoint ones. */
static uint32_t SS;        /* current vertex set */
static int hlen;
/* cont[e] = bitset of stored cycles (of the current S) that use edge e */
static uint64_t *cont[120]; static int capw;
static void ham_dfs(int u, int depth, uint32_t V, u128 E) {
    uint32_t nb = adj[u] & SS;
    if (depth == hlen) {
        if ((nb >> X & 1) && path[1] < u) {
            u128 EE = E | ebit(u, X);
            int ids[16], k = 0;
            for (u128 t = EE; t; t &= t - 1) {
                uint64_t lo = (uint64_t)t;
                ids[k++] = lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(t >> 64));
            }
            int nw = (npool + 63) >> 6;
            for (int w = 0; w < nw; w++) {
                uint64_t m = 0;
                for (int i = 0; i < k; i++) m |= cont[ids[i]][w];
                uint64_t valid = (w < (npool >> 6)) ? ~0ULL : ((1ULL << (npool & 63)) - 1);
                uint64_t free_ = ~m & valid;
                if (free_) {
                    int c = (w << 6) + __builtin_ctzll(free_);
                    found = 1; w1 = pool[c];
                    w2.e = EE; w2.len = hlen; w2.seq = 0;
                    for (int i = 0; i < hlen; i++) w2.seq |= (uint64_t)path[i] << (4 * i);
                    return;
                }
            }
            if (npool == cappool) { cappool = cappool ? 2 * cappool : 1 << 16; pool = realloc(pool, sizeof(Cyc) * cappool); }
            if (((npool >> 6) + 1) > capw) {
                int nc = capw ? 2 * capw : 1024;
                for (int e = 0; e < 120; e++) { cont[e] = realloc(cont[e], sizeof(uint64_t) * nc); memset(cont[e] + capw, 0, sizeof(uint64_t) * (nc - capw)); }
                capw = nc;
            }
            for (int i = 0; i < k; i++) cont[ids[i]][npool >> 6] |= 1ULL << (npool & 63);
            Cyc *c = &pool[npool++];
            c->e = EE; c->len = hlen; c->seq = 0;
            for (int i = 0; i < hlen; i++) c->seq |= (uint64_t)path[i] << (4 * i);
        }
        return;
    }
    uint32_t unv = SS & ~V;
    /* every unvisited vertex needs 2 neighbours among unvisited + {u, X} (u = current end) */
    uint32_t okset = unv | (1u << u) | (1u << X);
    for (uint32_t t = unv; t; t &= t - 1) {
        int z = __builtin_ctz(t);
        if (__builtin_popcount(adj[z] & okset & ~(1u << z)) < 2) return;
    }
    nb &= unv;
    int rem = hlen - depth;
    if (rem == 1) nb &= adj[X];
    while (nb) {
        int y = __builtin_ctz(nb); nb &= nb - 1;
        path[depth] = y;
        ham_dfs(y, depth + 1, V | (1u << y), E | ebit(u, y));
        if (found) return;
    }
}
static void process_S(uint32_t S) {
    if (__builtin_popcount(S) < 5) return;
    SS = S; hlen = __builtin_popcount(S); npool = 0;
    path[0] = X;
    ham_dfs(X, 1, 1u << X, 0);
    /* clear the rows of the edges of G[S] */
    int nw = (npool + 63) >> 6;
    if (nw)
        for (uint32_t t = S; t; t &= t - 1) {
            int a = __builtin_ctz(t);
            for (uint32_t r = adj[a] & S & ~((2u << a) - 1); r; r &= r - 1)
                memset(cont[eid[a][__builtin_ctz(r)]], 0, sizeof(uint64_t) * nw);
        }
    npool = 0;
}
static uint32_t *Slist; static int nSlist, capS;
static void enum_S(uint32_t inc, uint32_t und) {
    uint32_t cand = core4(inc | und);
    if ((cand & inc) != inc) return;
    und &= cand;
    if (!und) { if (nSlist == capS) { capS = capS ? 2 * capS : 4096; Slist = realloc(Slist, sizeof(uint32_t) * capS); } Slist[nSlist++] = inc; return; }
    int y = __builtin_ctz(und);
    enum_S(inc | (1u << y), und & ~(1u << y));
    enum_S(inc, und & ~(1u << y));
}
static int METHOD = 1;     /* 1 = sets first (default), 0 = cycles first */
static int search_through_S(int x, uint32_t allow) {
    X = x; found = 0; nSlist = 0;
    enum_S(1u << x, allow & ~(1u << x));
    /* small sets first: cheaper, and most bad graphs have a small witness */
    for (int sz = 5; sz <= 16 && !found; sz++)
        for (int i = 0; i < nSlist && !found; i++)
            if (__builtin_popcount(Slist[i]) == sz) process_S(Slist[i]);
    return found;
}

static int search_through_C(int x, uint32_t allow) {
    allow = core4(allow);
    if (!(allow >> x & 1)) return 0;
    X = x; ALLOW = allow; found = 0;
    int maxlen = __builtin_popcount(allow);
    /* iterative deepening on the common cycle length |S|: two cycles with the
       same vertex set have the same length, so lengths can be searched separately */
    for (LEN = 5; LEN <= maxlen && !found; LEN++) {
        reset_buckets();
        path[0] = x;
        dfs(x, 1, 1u << x, 0);
    }
    reset_buckets();
    return found;
}

static int search_through(int x, uint32_t allow) {
    return METHOD ? search_through_S(x, allow) : search_through_C(x, allow);
}

/* global: bad iff for some x, a pair with min vertex x exists */
static int is_bad_global(void) {
    uint32_t all = (N == 32) ? ~0u : ((1u << N) - 1);
    for (int x = 0; x < N; x++) {
        uint32_t allow = all & ~((1u << x) - 1);
        if (search_through(x, allow)) return 1;
    }
    return 0;
}

static void print_seq(FILE *f, Cyc *c) {
    for (int i = 0; i < c->len; i++) fprintf(f, "%s%d", i ? "-" : "", (int)((c->seq >> (4 * i)) & 15));
}

/* ---------- canonical form via nauty ---------- */
static void canon_g6(int n, const uint32_t *a, char *out) {
    graph g[16], cg[16];
    int lab[16], ptn[16], orb[16];
    static DEFAULTOPTIONS_GRAPH(opt);
    statsblk st;
    opt.getcanon = TRUE;
    int m = 1;
    EMPTYGRAPH(g, m, n);
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (a[i] >> j & 1) ADDONEEDGE(g, i, j, m);
    densenauty(g, lab, ptn, orb, &opt, &st, m, n, cg);
    uint32_t b[16];
    for (int i = 0; i < n; i++) {
        b[i] = 0;
        for (int j = 0; j < n; j++) if (ISELEMENT(GRAPHROW(cg, i, m), j)) b[i] |= 1u << j;
    }
    write_g6(out, n, b);
}

static int ecount(int n, const uint32_t *a) {
    int s = 0; for (int i = 0; i < n; i++) s += __builtin_popcount(a[i]); return s / 2;
}

/* ---------- modes ---------- */
static char line[256];

static int mode_check(void) {
    long ng = 0, nb = 0;
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!read_g6(line, &N, adj)) continue;
        setup_eid(N);
        int bad = is_bad_global();
        ng++; nb += bad;
        printf("%s %s", line, bad ? "bad" : "good");
        if (bad) { printf(" "); print_seq(stdout, &w1); printf(" "); print_seq(stdout, &w2); }
        printf("\n");
    }
    fprintf(stderr, "checked %ld graphs, %ld bad\n", ng, nb);
    return 0;
}

/* optional filters for extend (applied before the goodness test; filtered candidates
   are neither tested nor output):  -x E   keep only candidates with exactly E edges;
   -r D0 B  keep only candidates with min degree >= D0-2 and sum_u max(0, D0-deg u) <= B */
static int FX = -1, FD0 = -1, FB = -1;
static int mode_extend(int T, FILE *cf) {
    long nin = 0, ncand = 0, nbad = 0, ngood = 0, nfilt = 0;
    uint32_t a0[16];
    int n0;
    char buf[64], cbuf[64];
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!read_g6(line, &n0, a0)) continue;
        nin++;
        int n = n0 + 1, v = n0;
        N = n; setup_eid(n);
        int e0 = ecount(n0, a0);
        int deg[16];
        for (int i = 0; i < n0; i++) deg[i] = __builtin_popcount(a0[i]);
        for (int d = (T - e0 > 0 ? T - e0 : 0); d <= n0; d++) {
            uint32_t forced = 0, free_ = 0; int ok = 1;
            for (int i = 0; i < n0; i++) {
                if (deg[i] < d - 1) { ok = 0; break; }
                if (deg[i] == d - 1) forced |= 1u << i; else free_ |= 1u << i;
            }
            if (!ok) continue;
            int nf = __builtin_popcount(forced);
            int r = d - nf;
            int nfree = __builtin_popcount(free_);
            if (r < 0 || r > nfree) continue;
            int fl[16], k = 0;
            for (uint32_t t = free_; t; t &= t - 1) fl[k++] = __builtin_ctz(t);
            /* enumerate r-subsets of fl via bitmask over nfree positions */
            uint32_t comb = (r == 0) ? 0 : ((1u << r) - 1);
            uint32_t limit = 1u << nfree;
            while (1) {
                uint32_t Nb = forced;
                for (uint32_t t = comb; t; t &= t - 1) Nb |= 1u << fl[__builtin_ctz(t)];
                for (int i = 0; i < n0; i++) adj[i] = a0[i] | ((Nb >> i & 1) ? (1u << v) : 0);
                adj[v] = Nb;
                if (FX >= 0 && e0 + d != FX) { nfilt++; goto next_comb; }
                if (FD0 >= 0) {
                    int defi = 0, okd = 1;
                    for (int i = 0; i < n; i++) {
                        int dd = __builtin_popcount(adj[i]);
                        if (dd < FD0 - 2) { okd = 0; break; }
                        if (dd < FD0) defi += FD0 - dd;
                    }
                    if (!okd || defi > FB) { nfilt++; goto next_comb; }
                }
                ncand++;
                if (search_through(v, (1u << n) - 1)) {
                    nbad++;
                    if (cf) {
                        write_g6(cbuf, n, adj);
                        fprintf(cf, "%s ", cbuf); print_seq(cf, &w1); fprintf(cf, " "); print_seq(cf, &w2); fprintf(cf, "\n");
                    }
                } else {
                    ngood++;
                    canon_g6(n, adj, buf);
                    printf("%s\n", buf);
                }
            next_comb:
                if (r == 0) break;
                /* Gosper */
                uint32_t c = comb & -comb, rr = comb + c;
                comb = (((rr ^ comb) >> 2) / c) | rr;
                if (comb >= limit) break;
            }
        }
    }
    fprintf(stderr, "extend T=%d: input %ld, candidates %ld, bad %ld, good %ld, filtered %ld\n", T, nin, ncand, nbad, ngood, nfilt);
    return 0;
}

/* pair NB EB D: input good graphs Q on NB vertices with exactly EB edges.
   Add w (=NB) adjacent to a (D-1)-set A of Q, and v (=NB+1) adjacent to w and to a
   (D-1)-set B of Q, such that every vertex of the result has degree >= D (so v, w
   are adjacent vertices of minimum degree D). Prints canonical graph6 of every good
   result; with a cert file, writes a certificate for every rejected graph.
   caseA of the a(15) argument is: pair 13 38 6. */
static int mode_pair(int NB, int EB, int D, FILE *cf) {
    long nin = 0, nskip = 0, nw = 0, nwgood = 0, nv = 0, nvgood = 0;
    uint32_t q[16]; int nq;
    char buf[64];
    int W = NB, V = NB + 1, k = D - 1;
    uint32_t QM = (1u << NB) - 1;
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!read_g6(line, &nq, q)) continue;
        if (nq != NB || ecount(NB, q) != EB) { fprintf(stderr, "bad input %s\n", line); exit(2); }
        nin++;
        uint32_t L2 = 0, L1 = 0; int ok = 1;   /* deficiency 2 / 1 */
        for (int i = 0; i < NB; i++) {
            int d = __builtin_popcount(q[i]);
            if (d < D - 2) ok = 0;
            if (d == D - 2) L2 |= 1u << i;
            if (d == D - 1) L1 |= 1u << i;
        }
        if (!ok || 2 * __builtin_popcount(L2) + __builtin_popcount(L1) > 2 * k) { nskip++; continue; }
        N = NB + 2; setup_eid(NB + 2);
        for (uint32_t A = 0; A <= QM; A++) {
            if (__builtin_popcount(A) != k || (A & L2) != L2) continue;
            uint32_t need = L2 | (L1 & ~A);   /* must be in B */
            if (__builtin_popcount(need) > k) continue;
            nw++;
            for (int i = 0; i < NB; i++) adj[i] = q[i] | ((A >> i & 1) ? (1u << W) : 0);
            adj[W] = A; adj[V] = 0;
            if (search_through(W, (1u << (NB + 1)) - 1)) {
                if (cf) { write_g6(buf, NB + 1, adj); fprintf(cf, "%s ", buf); print_seq(cf, &w1); fprintf(cf, " "); print_seq(cf, &w2); fprintf(cf, "\n"); }
                continue;
            }
            nwgood++;
            uint32_t qa[16];
            for (int i = 0; i <= NB; i++) qa[i] = adj[i];
            for (uint32_t B = 0; B <= QM; B++) {
                if (__builtin_popcount(B) != k || (B & need) != need) continue;
                nv++;
                for (int i = 0; i <= NB; i++) adj[i] = qa[i] | (((B >> i & 1) || i == W) ? (1u << V) : 0);
                adj[V] = B | (1u << W);
                if (search_through(V, (1u << (NB + 2)) - 1)) {
                    if (cf) { write_g6(buf, NB + 2, adj); fprintf(cf, "%s ", buf); print_seq(cf, &w1); fprintf(cf, " "); print_seq(cf, &w2); fprintf(cf, "\n"); }
                    continue;
                }
                nvgood++;
                canon_g6(NB + 2, adj, buf);
                printf("%s\n", buf);
            }
        }
    }
    fprintf(stderr, "pair NB=%d EB=%d D=%d: input %ld, skipped by degree %ld, w-candidates %ld, w-good %ld, v-candidates %ld, v-good %ld\n",
            NB, EB, D, nin, nskip, nw, nwgood, nv, nvgood);
    return 0;
}

int main(int argc, char **argv) {
    for (int i = 0; i < (1 << 16); i++) bhead[i] = -2;
    if (argc < 2) { fprintf(stderr, "usage\n"); return 1; }
    if (getenv("E585_METHOD")) METHOD = atoi(getenv("E585_METHOD"));
    if (!strcmp(argv[1], "check")) return mode_check();
    if (!strcmp(argv[1], "extend")) {
        int T = atoi(argv[2]); FILE *cf = NULL;
        for (int i = 3; i < argc; i++) {
            if (!strcmp(argv[i], "-c") && i + 1 < argc) cf = fopen(argv[++i], "w");
            else if (!strcmp(argv[i], "-x") && i + 1 < argc) FX = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-r") && i + 2 < argc) { FD0 = atoi(argv[++i]); FB = atoi(argv[++i]); }
            else { fprintf(stderr, "bad option %s\n", argv[i]); return 1; }
        }
        int r = mode_extend(T, cf);
        if (cf) fclose(cf);
        return r;
    }
    if (!strcmp(argv[1], "pair")) {
        FILE *cf = NULL;
        if (argc > 6 && !strcmp(argv[5], "-c")) cf = fopen(argv[6], "w");
        int r = mode_pair(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), cf);
        if (cf) fclose(cf);
        return r;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}
