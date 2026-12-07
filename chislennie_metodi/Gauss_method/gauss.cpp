#include "../Headers/gauss.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
using namespace std;

static int solve(double *a, double *b, double *x, int n, bool by_row, bool by_col)
{
    vector<int> perm(n);
    vector<double> y(n);
    double max_a = 0;

    for (int i = 0; i < n * n; i++) max_a = max(max_a, abs(a[i]));
    iota(perm.begin(), perm.end(), 0);

    for (int k = 0; k < n; k++) {
        int p = k, q = k, i_end = by_col ? n : k + 1, j_end = by_row ? n : k + 1;
        double max_el = abs(a[k * n + k]);
        for (int i = k; i < i_end; i++)
            for (int j = k; j < j_end; j++)
                if (abs(a[i * n + j]) > max_el) { max_el = abs(a[i * n + j]); p = i; q = j; }

        if (max_el <= EPS * max_a) return k + 1;

        swap_ranges(a + k * n, a + k * n + n, a + p * n);
        swap(b[k], b[p]);
        for (int i = 0; i < n; i++) swap(a[i * n + k], a[i * n + q]);
        swap(perm[k], perm[q]);

        for (int i = k + 1; i < n; i++) {
            double f = a[i * n + k] / a[k * n + k];
            for (int j = k + 1; j < n; j++) a[i * n + j] -= f * a[k * n + j];
            a[i * n + k] = 0;
            b[i] -= f * b[k];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        y[i] = b[i];
        for (int j = i + 1; j < n; j++) y[i] -= a[i * n + j] * y[j];
        y[i] /= a[i * n + i];
    }
    for (int i = 0; i < n; i++) x[perm[i]] = y[i];
    return 0;
}

int gauss(double *a, double *b, double *x, int n)              { return solve(a, b, x, n, false, false); }
int max_row_el(double *a, double *b, double *x, int n)         { return solve(a, b, x, n, true, false); }
int max_col_el(double *a, double *b, double *x, int n)         { return solve(a, b, x, n, false, true); }
int max_full_matrix_el(double *a, double *b, double *x, int n) { return solve(a, b, x, n, true, true); }

int max_full_matrix_el_2d(vector<vector<double>> &a, double *b, double *x, int n)
{
    vector<int> perm(n);
    vector<double> y(n);
    double max_a = 0;

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) max_a = max(max_a, abs(a[i][j]));
    iota(perm.begin(), perm.end(), 0);

    for (int k = 0; k < n; k++) {
        int p = k, q = k;
        double max_el = abs(a[k][k]);
        for (int i = k; i < n; i++)
            for (int j = k; j < n; j++)
                if (abs(a[i][j]) > max_el) { max_el = abs(a[i][j]); p = i; q = j; }

        if (max_el <= EPS * max_a) return k + 1;

        swap(a[k], a[p]);  // строки — отдельные массивы, меняются только указатели
        swap(b[k], b[p]);
        for (int i = 0; i < n; i++) swap(a[i][k], a[i][q]);
        swap(perm[k], perm[q]);

        for (int i = k + 1; i < n; i++) {
            double f = a[i][k] / a[k][k];
            for (int j = k + 1; j < n; j++) a[i][j] -= f * a[k][j];
            a[i][k] = 0;
            b[i] -= f * b[k];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        y[i] = b[i];
        for (int j = i + 1; j < n; j++) y[i] -= a[i][j] * y[j];
        y[i] /= a[i][i];
    }
    for (int i = 0; i < n; i++) x[perm[i]] = y[i];
    return 0;
}
