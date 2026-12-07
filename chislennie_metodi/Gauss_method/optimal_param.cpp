#include "../Headers/optimal_param.h"
#include <cmath>
#include <vector>
using namespace std;

static double power_method(const double *a, int n, double shift, double sign)
{
    vector<double> v(n), w(n);
    double lambda = 0;

    for (int i = 0; i < n; i++) v[i] = 1 + 0.5 * sin(i + 1.);

    for (int it = 0; it < 1000; it++) {
        double vw = 0, vv = 0, ww = 0;
        for (int i = 0; i < n; i++) {
            w[i] = shift * v[i];
            for (int j = 0; j < n; j++) w[i] += sign * a[i * n + j] * v[j];
            vw += v[i] * w[i];
            vv += v[i] * v[i];
            ww += w[i] * w[i];
        }
        if (ww == 0) return 0;

        double prev = lambda;
        lambda = vw / vv;
        for (int i = 0; i < n; i++) v[i] = w[i] / sqrt(ww);
        if (abs(lambda - prev) < 1e-8 * abs(lambda)) break;
    }
    return lambda;
}

int eigen_bounds(const double *a, int n, double &l_min, double &l_max)
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            if (abs(a[i * n + j] - a[j * n + i]) > 1e-12 * (abs(a[i * n + j]) + abs(a[j * n + i])))
                return -1;

    l_max = power_method(a, n, 0, 1);
    l_min = l_max - power_method(a, n, l_max, -1);
    if (l_max <= 0 || l_min <= 1e-14 * l_max) return -2;
    return 0;
}

int simple_iteration(const double *a, const double *b, double *x, int n, double tau, double eps, int max_iter,
                     int &iters)
{
    vector<double> r(n);
    double b_norm = 0;

    for (int i = 0; i < n; i++) {
        x[i] = 0;
        b_norm += b[i] * b[i];
    }

    for (iters = 0; iters < max_iter; iters++) {
        double r_norm = 0;
        for (int i = 0; i < n; i++) {
            r[i] = -b[i];
            for (int j = 0; j < n; j++) r[i] += a[i * n + j] * x[j];
            r_norm += r[i] * r[i];
        }
        if (r_norm <= eps * eps * b_norm) return 0;
        if (!(r_norm <= 1e30 * b_norm)) return 2;  // расходится (или получилось inf/nan)
        for (int i = 0; i < n; i++) x[i] -= tau * r[i];
    }
    return 1;
}

int optimal_param(const double *a, const double *b, double *x, int n, double eps, int max_iter,
                  double &l_min, double &l_max, int &iters)
{
    int res = eigen_bounds(a, n, l_min, l_max);
    if (res) return res;
    return simple_iteration(a, b, x, n, 2 / (l_min + l_max), eps, max_iter, iters);
}
