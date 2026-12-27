/* Polynomial arithmetic over Z_q, q = 2^61 - 1, used by mlp_attack.py.
   Build:  cc -O3 -shared -fPIC -o libpoly.so polylib.c */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
#define Q ((1ULL << 61) - 1)
static inline uint64_t red(u128 t) {
    u128 s = (t & Q) + (t >> 61);
    uint64_t r = (uint64_t)(s & Q) + (uint64_t)(s >> 61);
    return r >= Q ? r - Q : r;
}
static inline uint64_t mm(uint64_t a, uint64_t b) { return red((u128)a * b); }
static inline uint64_t add(uint64_t a, uint64_t b) { uint64_t r = a + b; return r >= Q ? r - Q : r; }
static inline uint64_t sub(uint64_t a, uint64_t b) { return a >= b ? a - b : a + Q - b; }
static uint64_t pw(uint64_t a, uint64_t e) { uint64_t r = 1; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }

static void school(const uint64_t *a, const uint64_t *b, int n, uint64_t *out) {
    for (int k = 0; k < 2 * n - 1; k++) {
        u128 acc = 0;
        int lo = k - n + 1 > 0 ? k - n + 1 : 0, hi = k < n - 1 ? k : n - 1;
        for (int i = lo; i <= hi; i++) acc += (u128)a[i] * b[k - i];
        out[k] = red(acc);
    }
}
static void kara(const uint64_t *a, const uint64_t *b, int n, uint64_t *out) {
    if (n <= 32) { school(a, b, n, out); return; }
    int h = n / 2, m = n - h;
    uint64_t *buf = malloc(sizeof(uint64_t) * (2 * m + (2 * h - 1) + 2 * (2 * m - 1)));
    uint64_t *sa = buf, *sb = sa + m, *z0 = sb + m, *z2 = z0 + (2 * h - 1), *z1 = z2 + (2 * m - 1);
    for (int i = 0; i < m; i++) {
        sa[i] = i < h ? add(a[h + i], a[i]) : a[h + i];
        sb[i] = i < h ? add(b[h + i], b[i]) : b[h + i];
    }
    kara(a, b, h, z0); kara(a + h, b + h, m, z2); kara(sa, sb, m, z1);
    memset(out, 0, sizeof(uint64_t) * (2 * n - 1));
    for (int i = 0; i < 2 * h - 1; i++) { out[i] = add(out[i], z0[i]); out[i + h] = sub(out[i + h], z0[i]); }
    for (int i = 0; i < 2 * m - 1; i++) {
        out[i + 2 * h] = add(out[i + 2 * h], z2[i]);
        out[i + h] = add(sub(out[i + h], z2[i]), z1[i]);
    }
    free(buf);
}
void poly_mul(const uint64_t *a, int na, const uint64_t *b, int nb, uint64_t *out) {
    int n = na > nb ? na : nb;
    uint64_t *pa = calloc(n, 8), *pb = calloc(n, 8), *po = malloc(8 * (2 * n - 1));
    memcpy(pa, a, 8 * na); memcpy(pb, b, 8 * nb);
    kara(pa, pb, n, po);
    memcpy(out, po, 8 * (na + nb - 1));
    free(pa); free(pb); free(po);
}
void poly_addmul(uint64_t *dst, const uint64_t *src, int n, uint64_t s) {
    for (int i = 0; i < n; i++) dst[i] = add(dst[i], mm(src[i], s));
}
void poly_scale(uint64_t *dst, int n, uint64_t s) { for (int i = 0; i < n; i++) dst[i] = mm(dst[i], s); }
uint64_t poly_eval(const uint64_t *a, int n, uint64_t x) {
    uint64_t r = 0; for (int i = n - 1; i >= 0; i--) r = add(mm(r, x), a[i]); return r;
}
/* Euclid; a and b are overwritten. Returns deg gcd, writes the monic gcd to out. */
int poly_gcd(uint64_t *a, int la, uint64_t *b, int lb, uint64_t *out) {
    while (la > 0 && a[la - 1] == 0) la--;
    while (lb > 0 && b[lb - 1] == 0) lb--;
    while (lb > 0) {
        uint64_t inv = pw(b[lb - 1], Q - 2);
        while (la >= lb) {
            uint64_t nf = Q - mm(a[la - 1], inv);
            int off = la - lb;
            for (int j = 0; j < lb; j++) a[off + j] = add(a[off + j], mm(nf, b[j]));
            a[la - 1] = 0;
            while (la > 0 && a[la - 1] == 0) la--;
        }
        uint64_t *t = a; a = b; b = t; int tl = la; la = lb; lb = tl;
    }
    if (la == 0) return -1;
    uint64_t inv = pw(a[la - 1], Q - 2);
    for (int i = 0; i < la; i++) out[i] = mm(a[i], inv);
    return la - 1;
}
