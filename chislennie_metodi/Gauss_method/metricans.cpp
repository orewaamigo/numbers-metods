#include "../Headers/metricans.h"
#include <algorithm>
#include <cmath>
using namespace std;

void calc_ax_b(const double *a, const double *x, const double *b, double *ax_b, int n)
{
    for (int i = 0; i < n; i++) {
        ax_b[i] = -b[i];
        for (int j = 0; j < n; j++) ax_b[i] += a[i * n + j] * x[j];
    }
}

double euclid_norm(const double *v, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

double manhattan_norm(const double *v, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += abs(v[i]);
    return s;
}

double chebyshev_norm(const double *v, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m = max(m, abs(v[i]));
    return m;
}

double mean_error_norm(const double *v, int n)
{
    return manhattan_norm(v, n) / n;
}
