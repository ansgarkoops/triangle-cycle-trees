/* flip.c version 1.1 (2026-12-19): twins found by sorting (1.0 overflowed a table at the poles of degree n-2): random simple triangulations of the sphere by random edge flips.
   Usage: ./flip n samples burnin_per_n gap_per_n seed  > faces.txt
   The chain picks a uniform half-edge and flips its edge if the result is still simple (no double edge,
   no vertex of degree < 3). The move is symmetric on vertex-labelled triangulations, so the chain converges
   to the uniform distribution on them, which is the uniform distribution on rooted maps.
   Start: a double wheel (two poles over a cycle of n-2). Output per sample: one line "n", then the faces
   "a b c" (counter-clockwise), then a line "end". */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static int n, H;                        /* H = number of half-edges = 6n - 12 */
static int *nxt, *tw, *org, *deg;       /* half-edge h: org[h] -> org[nxt[h]], face cycle h, nxt[h], nxt[nxt[h]] */
static uint64_t s;
static uint64_t rnd(void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }

static int adjacent(int a, int b) {     /* walk the half-edges out of a */
    int h0 = -1;
    for (int h = 0; h < H; h++) if (org[h] == a) { h0 = h; break; }
    int h = h0;
    do { if (org[nxt[h]] == b) return 1; h = nxt[nxt[h]]; h = tw[h]; } while (h != h0);
    return 0;
}
static int *out_he;                     /* one outgoing half-edge per vertex, kept up to date */
static int adjacent_fast(int a, int b) {
    int h0 = out_he[a], h = h0;
    do { if (org[nxt[h]] == b) return 1; h = tw[nxt[nxt[h]]]; } while (h != h0);
    return 0;
}

static void flip(int h) {
    int t = tw[h];
    int h1 = nxt[h], h2 = nxt[h1], t1 = nxt[t], t2 = nxt[t1];
    int u = org[h], v = org[t], a = org[h2], b = org[t2];
    if (deg[u] <= 3 || deg[v] <= 3 || a == b || adjacent_fast(a, b)) return;
    /* new edge b -> a as h, a -> b as t; faces (b, a, u) = t2? build: face1: h(b->a), h2(a->u), t1(u->b); face2: t(a->b), t2(b->v), h1(v->a) */
    org[h] = b; org[t] = a;
    nxt[h] = h2; nxt[h2] = t1; nxt[t1] = h;
    nxt[t] = t2; nxt[t2] = h1; nxt[h1] = t;
    deg[u]--; deg[v]--; deg[a]++; deg[b]++;
    if (out_he[u] == h) out_he[u] = t1;
    if (out_he[v] == t) out_he[v] = h1;
}

static int cmpll(const void *a, const void *b) { long long x = *(const long long *)a, y = *(const long long *)b; return (x > y) - (x < y); }

int main(int argc, char **argv) {
    n = atoi(argv[1]); int samples = atoi(argv[2]); long burn = atol(argv[3]) * (long)n, gap = atol(argv[4]) * (long)n;
    s = 88172645463325252ULL ^ (uint64_t)atoll(argv[5]) * 0x9E3779B97F4A7C15ULL; if (!s) s = 1;
    H = 6 * n - 12;
    nxt = malloc(H * sizeof(int)); tw = malloc(H * sizeof(int)); org = malloc(H * sizeof(int));
    deg = calloc(n, sizeof(int)); out_he = malloc(n * sizeof(int));
    int m = n - 2, faces[2 * n][3], nf = 0;              /* double wheel: poles 0 (top), 1 (bottom); cycle 2..n-1 */
    for (int i = 0; i < m; i++) {
        int x = 2 + i, y = 2 + (i + 1) % m;
        faces[nf][0] = 0; faces[nf][1] = x; faces[nf][2] = y; nf++;
        faces[nf][0] = 1; faces[nf][1] = y; faces[nf][2] = x; nf++;
    }
    /* half-edges from faces; twins by sorting the keys from*n+to */
    long long *key = malloc(H * sizeof(long long));
    for (int f = 0; f < nf; f++) for (int j = 0; j < 3; j++) {
        int h = 3 * f + j; org[h] = faces[f][j]; nxt[h] = 3 * f + (j + 1) % 3;
        deg[org[h]]++; out_he[org[h]] = h;
    }
    for (int h = 0; h < H; h++) key[h] = ((long long)org[h] * n + org[nxt[h]]) * H + h;
    qsort(key, H, sizeof(long long), cmpll);
    for (int h = 0; h < H; h++) {
        long long want = ((long long)org[nxt[h]] * n + org[h]);
        int lo = 0, hi = H - 1;
        while (lo < hi) { int mid = (lo + hi) / 2; if (key[mid] / H < want) lo = mid + 1; else hi = mid; }
        tw[h] = (int)(key[lo] % H);
    }
    for (long i = 0; i < burn; i++) flip(rnd() % H);
    for (int sm = 0; sm < samples; sm++) {
        if (sm) for (long i = 0; i < gap; i++) flip(rnd() % H);
        printf("%d\n", n);
        char *seen = calloc(H, 1);
        for (int h = 0; h < H; h++) if (!seen[h]) {
            seen[h] = seen[nxt[h]] = seen[nxt[nxt[h]]] = 1;
            printf("%d %d %d\n", org[h], org[nxt[h]], org[nxt[nxt[h]]]);
        }
        free(seen); printf("end\n");
    }
    (void)adjacent;
    return 0;
}
