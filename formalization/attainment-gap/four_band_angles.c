/* Integer minimum of the sum of the pair kernels of four points on a longitude grid.
   The first point has longitude zero. Each row holds a sampled pair kernel.
   The last coordinate is periodic, so duplicate the rows for contiguous scans. */
#include <stdint.h>
#include <stddef.h>
#include <limits.h>

void grid_minima(int L, int M, int count, const int32_t *indices,
                 const int64_t *kernels, const int64_t *pair_min,
                 const int64_t *cutoff, int64_t *result)
{
    for (int h = 0; h < count; ++h) {
        const int32_t *v = indices + 4*(size_t)h;
        size_t ab = (size_t)v[0]*L+v[1], ac = (size_t)v[0]*L+v[2];
        size_t ad = (size_t)v[0]*L+v[3], bc = (size_t)v[1]*L+v[2];
        size_t bd = (size_t)v[1]*L+v[3], cd = (size_t)v[2]*L+v[3];
        const int64_t *p = kernels+2*M*ab, *q = kernels+2*M*ac;
        const int64_t *r = kernels+2*M*ad, *u = kernels+2*M*bc;
        const int64_t *w = kernels+2*M*bd, *t = kernels+2*M*cd;
        int64_t best = INT64_MAX;
        const int64_t last_lower = pair_min[ad]+pair_min[bd]+pair_min[cd];
        /* Real pair kernels are even. Simultaneous longitude reversal takes
           x to M-x. The full y and z ranges include both orientations. */
        for (int x = 0; x <= M/2 && best >= cutoff[h]; ++x) {
            for (int y = 0; y < M && best >= cutoff[h]; ++y) {
                int64_t first = p[x]+q[y]+u[M+y-x];
                if (first+last_lower >= best) continue;
                int64_t tail = INT64_MAX;
                for (int z = 0; z < M; ++z) {
                    int64_t a = r[z]+w[M+z-x]+t[M+z-y];
                    if (a < tail) tail = a;
                }
                if (first+tail < best) best = first+tail;
            }
        }
        /* A stopped search is used only to request subdivision. Every
           accepted result is the minimum over the full grid. */
        result[h] = best;
    }
}
