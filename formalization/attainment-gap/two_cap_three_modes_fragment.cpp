// A fragment for two_cap_077_cover.cpp, inserted before `struct Vertex` by check_two_cap_three_modes.py and
// check_two_cap_gram.py; it uses the constants M, CS, PI_UP and the table `cosine` of that file.
// mercator-limit.md, section 4, and mercator-limit-validation.md, section 3.
//
// Lower bound of the smallest value over the closed unit disk of sum_{n<=3} q_n |w^n - c_n(lam_bc)|^2, for all lam_bc of
// a cell [pi k/M, pi k/M + pi/cells], where c_n(lam_bc) = l_n + r_n e^{i n lam_bc}.  With c_n at the reference angle
// pi k/M and |c_n(lam_bc) - c_n| <= eps_n, |w^n - c_n(lam_bc)|^2 >= d_n^2 - 2 eps_n d_n with d_n = |w^n - c_n|, so the
// sum is at least h(w) = g(w) - 2 sum q_n eps_n d_n(w), g(w) = sum q_n d_n(w)^2.  On a square with centre w0 and
// half-diagonal eta, with m >= |w| on the square: g >= g(w0) - |grad g(w0)| eta - K eta^2 / 2, where
// grad g = 2 sum q_n (w^n - c_n) conj(n w^(n-1)) and K = sum q_n (2 n^2 m^(2n-2) + 2 n (n-1) m^(n-2) (m^n + |c_n|))
// bounds the second derivatives of g, and d_n <= d_n(w0) + n m^(n-1) eta.  Squares are bisected until the bound of
// each is within TOL3 of the smallest h found at a centre in the disk, or DEPTH3 is reached.  Arithmetic is binary64
// to nearest; SAFE3 exceeds the rounding of the fewer than 200 operations behind a bound when 0 <= q_n <= 1/32,
// |c_n| <= 8 and 0 <= eps_n <= 1, which bound() requires.
constexpr double TOL3 = 1.0 / (1 << 20), SAFE3 = 1e-11,
                 LEVEL3 = 0.002; // LEVEL3: below it a cell of lam_bc gets this bound
constexpr int DEPTH3 = 14;
struct Three {
    array<double, 3> q{}, l{}, r{}, rad{}, rho{}; // rho_n <= kappa_n / q_n, see two_caps
    mutable array<double, 3> sr{}, si{};          // a shift of the targets c_n, set by two_caps
    mutable array<double, 3> cr{}, ci{}, eps{}, size{};
    mutable double best = 0, floor_ = 0, bx = 0, by = 0;
    // h at the centre if eta = 0; otherwise the lower bound of h on the square
    double value(double x, double y, double eta, double m) const {
        double x2 = x * x - y * y, y2 = 2 * x * y, x3 = x2 * x - y2 * y, y3 = x2 * y + y2 * x;
        double e1r = x - cr[0], e1i = y - ci[0], e2r = x2 - cr[1], e2i = y2 - ci[1],
               e3r = x3 - cr[2], e3i = y3 - ci[2];
        double d1 = std::hypot(e1r, e1i), d2 = std::hypot(e2r, e2i), d3 = std::hypot(e3r, e3i);
        double g = q[0] * d1 * d1 + q[1] * d2 * d2 + q[2] * d3 * d3;
        if (eta == 0) return g - 2 * (q[0] * eps[0] * d1 + q[1] * eps[1] * d2 + q[2] * eps[2] * d3);
        // conj(n w^(n-1)) = 1, 2 (x - i y), 3 (x2 - i y2)
        double gr = q[0] * e1r + 2 * q[1] * (e2r * x + e2i * y) + 3 * q[2] * (e3r * x2 + e3i * y2);
        double gi = q[0] * e1i + 2 * q[1] * (e2i * x - e2r * y) + 3 * q[2] * (e3i * x2 - e3r * y2);
        double m2 = m * m, m3 = m2 * m, m4 = m2 * m2;
        double K = q[0] * 2 + q[1] * (8 * m2 + 4 * (m2 + size[1])) +
                   q[2] * (18 * m4 + 12 * m * (m3 + size[2]));
        double far = q[0] * eps[0] * (d1 + eta) + q[1] * eps[1] * (d2 + 2 * m * eta) +
                     q[2] * eps[2] * (d3 + 3 * m2 * eta);
        return g - 2 * std::hypot(gr, gi) * eta - K * eta * eta / 2 - 2 * far;
    }
    void search(double x, double y, double half, int depth) const {
        double eta = half * 1.4142135623730952, modulus = std::hypot(x, y);
        if (modulus - eta > 1) return; // the square misses the disk
        if (modulus <= 1) {
            double v = value(x, y, 0, 0);
            if (v < best) {
                best = v;
                bx = x;
                by = y;
            }
        }
        double lower = value(x, y, eta, modulus + eta);
        if (lower >= best - TOL3) return;
        if (depth == DEPTH3) {
            floor_ = std::min(floor_, lower);
            return;
        }
        double h = half / 2;
        search(x - h, y - h, h, depth + 1);
        search(x + h, y - h, h, depth + 1);
        search(x - h, y + h, h, depth + 1);
        search(x + h, y + h, h, depth + 1);
    }
    double bound(int k, int cells) const {
        for (int n = 1; n <= 3; n++) {
            double c = (double(cosine[(n * k) % (2 * M)]) + 1) / CS,
                   s = (double(cosine[((n * k - M / 2) % (2 * M) + 2 * M) % (2 * M)]) + 1) / CS;
            cr[n - 1] = l[n - 1] + r[n - 1] * c + sr[n - 1];
            ci[n - 1] = r[n - 1] * s + si[n - 1];
            size[n - 1] = std::hypot(cr[n - 1], ci[n - 1]);
            eps[n - 1] = rad[n - 1] + std::abs(r[n - 1]) * (1.5 / CS + n * PI_UP / cells) + 1e-12;
            require(q[n - 1] >= 0 && q[n - 1] <= 1.0 / 32 && size[n - 1] <= 8 && eps[n - 1] >= 0 && eps[n - 1] <= 1);
        }
        // start from the last minimizer, from c_1 and from the origin
        best = value(0, 0, 0, 0);
        double sx = 0, sy = 0;
        for (auto [x, y] :
             {std::pair<double, double>{bx, by},
              {cr[0] / std::max(1.000001, size[0]), ci[0] / std::max(1.000001, size[0])}}) {
            double v = value(x, y, 0, 0);
            if (v < best) {
                best = v;
                sx = x;
                sy = y;
            }
        }
        bx = sx;
        by = sy;
        floor_ = std::numeric_limits<double>::infinity();
        search(0, 0, 1, 0);
        return std::max(0., std::min(best - TOL3, floor_) - SAFE3);
    }
};
// The two caps together.  For the mode n the two cap functions have the Gram matrix ((g, o), (o, g)), so with
// d_N, d_S the differences w^n - Z_n of the two caps the term of the mode is q (|d_N|^2 + |d_S|^2) + kappa |d_N + d_S|^2
// with q = (g - o) / (8 n^2) and kappa = o / (8 n^2).  For any complex mu, |x|^2 >= 2 Re(conj(mu) x) - |mu|^2, and
// q |d|^2 + 2 q rho Re(conj(mu) d) = q |d + rho mu|^2 - q rho^2 |mu|^2; with q rho <= kappa the sum over the modes
// is at least the two separate minima with the targets shifted by -rho_n mu_n, less sum (2 q rho^2 + q rho) |mu_n|^2.
// With rounds = 0 the result is the sum of the two separate minima, the bound with q_n alone.  In each further
// round mu_n is the sum of the two differences at the minimizers found in the round before; every round gives a
// lower bound, and the largest is returned.
double two_caps(const Three &north, const Three &south, int k, int cells, int rounds) {
    for (int n = 0; n < 3; n++) {
        north.sr[n] = north.si[n] = south.sr[n] = south.si[n] = 0;
    }
    double result = north.bound(k, cells) + south.bound(k, cells);
    array<double, 3> mr{}, mi{};
    for (int round = 0; round < rounds; round++) {
        for (int n = 0; n < 3; n++) {
            double dr = 0, di = 0;
            for (const Three *cap : {&north, &south}) {
                double x = cap->bx, y = cap->by, pr = x, pi = y;
                for (int j = 0; j < n; j++) {
                    double a = pr * x - pi * y, b = pr * y + pi * x;
                    pr = a;
                    pi = b;
                }
                dr += pr - (cap->cr[n] - cap->sr[n]);
                di += pi - (cap->ci[n] - cap->si[n]); // the target without its shift
            }
            mr[n] = dr;
            mi[n] = di;
        }
        double constant = 0;
        for (int n = 0; n < 3; n++) {
            double rho = std::min(north.rho[n], south.rho[n]),
                   qmax = std::max(north.q[n], south.q[n]);
            north.sr[n] = south.sr[n] = -rho * mr[n];
            north.si[n] = south.si[n] = -rho * mi[n];
            constant += (2 * qmax * rho * rho + qmax * rho) * (mr[n] * mr[n] + mi[n] * mi[n]);
        }
        result = std::max(result, north.bound(k, cells) + south.bound(k, cells) -
                                      constant * (1 + 1e-12) - SAFE3);
    }
    return result;
}
