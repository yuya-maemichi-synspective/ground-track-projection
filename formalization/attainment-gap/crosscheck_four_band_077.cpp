// Cover of the four band phases at one anchor of s, for crosscheck_four_band_077.py.
//
// Input: the tables of the anchor as binary64 numbers, each within 2^-45 of its exact value.
//
// A vertex is four nodes of the phase.  At a vertex, with l_1 = 0,
//     P(l2, l3, l4) = z + sum over the six pairs of L_jl(l_j - l_l),
//     L_jl(x) = sum_{n<=4} G^n_jl cos(n x) / (4 n^2),
//     z = Var f_4 - V_s(A_M) + sum_n sum_j G^n_jj / (8 n^2).
//
// minimum(v) is a lower bound of P over all longitudes: on a cell of side h of a mesh of the
// three longitudes, P >= (smallest value at the eight corners) - C h^2/8, with C a bound of the
// sum of the three second derivatives.
//
// A box of phases is accepted when the bound at each of its 16 corners exceeds
//     limit = 1/256 + (CPHASE * sum of squared sides + CS * (slab width)^2) / 8 + 1e-9,
// CPHASE and CS being the bounds of the second derivatives in a phase and in s that the driver
// passes.
//
// Rounding.  The 1e-9 covers the errors of the fewer than 100 table entries and the rounding of
// the fewer than 200 binary64 operations behind one bound, for table entries of modulus below 4,
// which main checks: together below 10^-11.  PI_UP is above pi.  Compile without fast-math and
// without contraction.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
static const int J = 256, N1 = J + 1, MESH = 192;
static const double TARGET = 1.0 / 256, EPS = 1e-9, PI_UP = 3.141592653589794;
static double CPHASE, CS;
static double Eg, Eg2, v_mercator;
static std::vector<double> Eq, Egq, Eqq, G, COSINE;
static inline double eqq(int i, int j) {
    return Eqq[(size_t)i * N1 + j];
}
static inline double gram(int n, int i, int j) {
    return G[((size_t)n * N1 + i) * N1 + j];
}

// base: the part of P without the longitudes.  g: the Gram entries of the six pairs.
// table: L_jl on the mesh, filled at multiples of STEP0 until full is set.
// loss1: C (2 pi/MESH)^2 / 8, the loss of a cell of one mesh step.
struct Vertex {
    double base, loss1, g[6][4], table[6][MESH];
    bool full;
};
static const int STEP0 = 16, M0 = MESH / STEP0;
static inline double entry(const Vertex &w, int p, int k) {
    double s = 0;
    for (int n = 0; n < 4; n++)
        s += w.g[p][n] / (4.0 * (n + 1) * (n + 1)) * COSINE[((n + 1) * k) % MESH];
    return s;
}
static void prepare(const int v[4], Vertex &w) {
    double ef = Eg, ef2 = Eg2;
    for (int a = 0; a < 4; a++) {
        ef += Eq[v[a]] / 4;
        ef2 += Egq[v[a]] / 2;
        for (int b = 0; b < 4; b++)
            ef2 += eqq(v[a], v[b]) / 16;
    }
    w.base = ef2 - ef * ef - v_mercator;
    for (int n = 0; n < 4; n++)
        for (int a = 0; a < 4; a++)
            w.base += gram(n, v[a], v[a]) / (8.0 * (n + 1) * (n + 1));
    double curvature = 0;
    int p = 0;
    for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++, p++) {
            double c = 0;
            for (int n = 0; n < 4; n++) {
                w.g[p][n] = gram(n, v[a], v[b]);
                c += std::fabs(w.g[p][n]) / 4;
            }
            // a pair of two free longitudes enters the second derivatives of both
            curvature += (a == 0 ? 1 : 2) * c;
            for (int k = 0; k < MESH; k += STEP0)
                w.table[p][k] = entry(w, p, k);
        }
    double h = 2 * PI_UP / MESH;
    w.loss1 = curvature * h * h / 8;
    w.full = false;
}
static inline int wrap(int k) {
    k %= MESH;
    return k < 0 ? k + MESH : k;
}
// The pairs are in the order 12 13 14 23 24 34.
static inline double value(const Vertex &w, int k2, int k3, int k4) {
    return w.base + w.table[0][wrap(k2)] + w.table[1][wrap(k3)] + w.table[2][wrap(k4)] +
           w.table[3][wrap(k2 - k3)] + w.table[4][wrap(k2 - k4)] + w.table[5][wrap(k3 - k4)];
}
// A lower bound of P over all longitudes.  A cell is settled with the bound
// (smallest corner value) - C h^2/8 when that bound is within TOL of the smallest mesh value
// seen so far, or when its step is LAST; otherwise it is split into eight.
static const double TOL = 1.0 / 4096;
static const int LAST = 2;
static double best, lower;
static void cell(const Vertex &w, int k2, int k3, int k4, int step) {
    double least = 1e300;
    for (int c = 0; c < 8; c++)
        least = std::min(least, value(w, k2 + (c & 1) * step, k3 + ((c >> 1) & 1) * step,
                                      k4 + ((c >> 2) & 1) * step));
    best = std::min(best, least);
    const double bound = least - w.loss1 * step * step;
    if (bound >= lower) return; // it cannot lower the result
    if (bound >= best - TOL || step == LAST) {
        lower = bound;
        return;
    }
    int h = step / 2;
    for (int c = 0; c < 8; c++)
        cell(w, k2 + (c & 1) * h, k3 + ((c >> 1) & 1) * h, k4 + ((c >> 2) & 1) * h, h);
}
static double minimum(const int v[4]) {
    static Vertex w;
    static double grid[M0 / 2 + 1][M0][M0];
    prepare(v, w);
    best = 1e300;
    lower = 1e300;
    // P(-l) = P(l): the cells with k2 from 0 to MESH/2 suffice
    for (int a = 0; a <= M0 / 2; a++)
        for (int b = 0; b < M0; b++)
            for (int c = 0; c < M0; c++)
                best = std::min(best, grid[a][b][c] = value(w, a * STEP0, b * STEP0, c * STEP0));
    const double coarse = w.loss1 * STEP0 * STEP0;
    for (int a = 0; a < M0 / 2; a++)
        for (int b = 0; b < M0; b++)
            for (int c = 0; c < M0; c++) {
                double least = 1e300;
                for (int e = 0; e < 8; e++)
                    least = std::min(
                        least,
                        grid[a + (e & 1)][(b + ((e >> 1) & 1)) % M0][(c + ((e >> 2) & 1)) % M0]);
                const double bound = least - coarse;
                if (bound >= lower) continue;
                if (bound >= best - TOL) {
                    lower = bound;
                    continue;
                }
                if (!w.full) {
                    for (int p = 0; p < 6; p++)
                        for (int k = 0; k < MESH; k++)
                            w.table[p][k] = entry(w, p, k);
                    w.full = true;
                }
                for (int e = 0; e < 8; e++)
                    cell(w, a * STEP0 + (e & 1) * 8, b * STEP0 + ((e >> 1) & 1) * 8,
                         c * STEP0 + ((e >> 2) & 1) * 8, 8);
            }
    return lower;
}
// Memory of the vertices: for each, a binary32 number not above its lower bound.
struct Slot {
    uint64_t key;
    float bound;
};
static std::vector<Slot> slots;
static uint64_t used = 0;
static double vertex(int a, int b, int c, int d) {
    int v[4] = {a, b, c, d};
    std::sort(v, v + 4);
    uint64_t key = ((uint64_t)v[0] << 27) | ((uint64_t)v[1] << 18) | ((uint64_t)v[2] << 9) | v[3],
             m = slots.size() - 1, i = (key * 0x9E3779B97F4A7C15ull) >> 20 & m;
    while (slots[i].key != ~0ull && slots[i].key != key)
        i = (i + 1) & m;
    if (slots[i].key == ~0ull) {
        if (++used * 10 > slots.size() * 7) {
            std::puts("memory of vertices full");
            std::exit(2);
        }
        slots[i] = {key, std::nextafterf((float)minimum(v), -1e30f)};
    }
    return slots[i].bound;
}
int main(int argc, char **argv) {
    if (argc != 6) return 2;
    CPHASE = std::atof(argv[4]);
    CS = std::atof(argv[5]);
    if (!(CPHASE > 0 && CS > 0)) return 2;

    // The tables, in the order in which the driver writes them.
    size_t count = 3 + 2 * N1 + (size_t)N1 * N1 + 4 * (size_t)N1 * N1 + MESH;
    std::vector<double> all(count);
    FILE *f = std::fopen(argv[1], "rb");
    if (!f || std::fread(all.data(), 8, count, f) != count) return 2;
    std::fclose(f);
    for (double x : all)
        if (!(std::fabs(x) < 4)) return 2; // the premise of EPS
    const double *p = all.data();
    Eg = p[0];
    Eg2 = p[1];
    v_mercator = p[2];
    p += 3;
    Eq.assign(p, p + N1);
    p += N1;
    Egq.assign(p, p + N1);
    p += N1;
    Eqq.assign(p, p + (size_t)N1 * N1);
    p += (size_t)N1 * N1;
    G.assign(p, p + 4 * (size_t)N1 * N1);
    p += 4 * (size_t)N1 * N1;
    COSINE.assign(p, p + MESH);

    // The cover: bisection of the cube of the four node indices in its widest side.
    const double slab = std::atof(argv[3]) / 1000, delta = PI_UP / J;
    slots.assign((size_t)1 << 25, Slot{~0ull, 0});
    struct Box {
        int lo[4], hi[4];
    };
    std::vector<Box> stack{{{0, 0, 0, 0}, {J, J, J, J}}};
    uint64_t accepted = 0, unresolved = 0, visited = 0;
    double smallest = 1e300;
    int finest = J;
    while (!stack.empty()) {
        Box b = stack.back();
        stack.pop_back();
        // A box is dropped if its mirror image in the equator is covered (the sum of the four
        // phases is negative throughout) or if it has no point with U_1 <= ... <= U_4.
        bool outside = b.hi[0] + b.hi[1] + b.hi[2] + b.hi[3] < 2 * J;
        for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++)
                outside = outside || b.lo[i] > b.hi[j];
        if (outside) continue;
        visited++;
        int wide = 0, w2 = 0;
        for (int i = 0; i < 4; i++) {
            int w = b.hi[i] - b.lo[i];
            w2 += w * w;
            if (w > b.hi[wide] - b.lo[wide]) wide = i;
        }
        int width = b.hi[wide] - b.lo[wide];

        // Acceptance: the bound at each of the 16 corners against the threshold with the losses.
        bool ok = width <= 32;
        const double allowance = (CPHASE * delta * delta * w2 + CS * slab * slab) / 8,
                     limit = TARGET + allowance + EPS;
        double least = 1e300;
        for (int c = 0; ok && c < 16; c++) {
            least = std::min(least, vertex(c & 1 ? b.hi[0] : b.lo[0], c & 2 ? b.hi[1] : b.lo[1],
                                           c & 4 ? b.hi[2] : b.lo[2], c & 8 ? b.hi[3] : b.lo[3]));
            ok = least > limit;
        }
        if (ok) {
            accepted++;
            finest = std::min(finest, width);
            smallest = std::min(smallest, least - allowance - EPS);
            continue;
        }
        if (width == 1) {
            unresolved++;
            continue;
        }

        int mid = (b.lo[wide] + b.hi[wide]) / 2;
        Box l = b, r = b;
        l.hi[wide] = mid;
        r.lo[wide] = mid;
        stack.push_back(l);
        stack.push_back(r);
    }
    std::printf("s=%s/1000 slab=%s/1000 constants=%s,%s boxes=%llu accepted=%llu unresolved=%llu "
                "vertices=%llu narrowest_side=%d/%d smallest_value_after_losses=%.6f ",
                argv[2], argv[3], argv[4], argv[5], (unsigned long long)visited,
                (unsigned long long)accepted, (unsigned long long)unresolved,
                (unsigned long long)used, finest, J, smallest);
    return unresolved ? 1 : 0;
}
