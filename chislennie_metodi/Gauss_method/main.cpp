#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <new>
#include <string>
#include <vector>
#include "../Headers/fill_matrix.h"
#include "../Headers/gauss.h"
#include "../Headers/metricans.h"
#include "../Headers/optimal_param.h"

using namespace std;

void print_row(const double *row, double b_i, int n, int size);
void print_matrix(const double *a, const double *b, int n, int size);
void print_vector(const double *v, int n, int size);
double run_method(int method, double *a, double *b, double *x, int n, double eps, int max_iter);
void print_result(const double *a, const double *b, const double *x, double *r, int n, int size, bool exact, double t);
void compare_storage(const double *a_saved, const double *b_saved, double *a, double *b, double *x, double *r, int n);
void research_tau(const double *a, const double *b, double *x, double *r, int n, bool exact, double eps, int max_iter);

int main()
{
    int res, n, size, method, max_iter = 10000;
    double eps = 1e-12;
    string fname;
    vector<double> mem;

    cout << "Input matrix init type:\n"
         << "0 - keyboard\n"
         << "1 - file\n"
         << "2 - random\n"
         << "3 - func\n"
         << "4 - random symmetric\n\n"
         << "Your choice: ";
    if (!(cin >> res) || res < 0 || res > 4) {
        cout << "Wrong input\n";
        return -1;
    }

    if (res == 1) {
        cout << "Input file name: ";
        cin >> fname;
        ifstream fin(fname);
        if (!fin) {
            cout << "Can't open file with data\n";
            return -2;
        }
        if (!(fin >> n)) n = 0;
    } else {
        cout << "\nInput matrix size N, for matrix N x N: ";
        if (!(cin >> n)) n = 0;
    }
    if (n <= 0 || n > 20000) {
        cout << "Wrong matrix size\n";
        return -3;
    }

    try {
        mem.resize(2 * n * n + 4 * n);
    } catch (const bad_alloc &) {
        cout << "Not enough memory!\n";
        return -4;
    }
    double *a = mem.data();
    double *b = a + n * n;
    double *a_saved = b + n;
    double *b_saved = a_saved + n * n;
    double *x = b_saved + n;
    double *r = x + n;

    bool exact = res >= 2;
    switch (res) {
    case 0: res = fill_up_keyboard(a, b, n); break;
    case 1: res = fill_up_file(a, b, n, fname); break;
    case 2: res = fill_up_random(a, b, n); break;
    case 3: res = fill_up_func(a, b, n); break;
    case 4: res = fill_up_spd(a, b, n); break;
    }
    if (res) {
        cout << "Error during fill up\n";
        return -5;
    }
    copy(a, a + n * n + n, a_saved);

    cout << "\nEnter the size of matrix display: ";
    if (!(cin >> size) || size < 1) {
        cout << "Wrong input\n";
        return -6;
    }
    print_matrix(a, b, n, size);

    cout << "\n\nSelect the type of matrix solution:\n"
         << "0 - only Gauss\n"
         << "1 - Max Row of Gauss\n"
         << "2 - Max Column of Gauss\n"
         << "3 - The max value of Gaussian matrix\n"
         << "4 - Simple iteration with optimal parameter\n"
         << "5 - Compare all methods\n"
         << "6 - Compare storage: 1D array a[i*n+j] vs 2D array a[i][j]\n"
         << "7 - Research: simple iteration with different tau\n"
         << "Your choice: ";
    if (!(cin >> method) || method < 0 || method > 7) {
        cout << "Wrong input\n";
        return -7;
    }
    if (method == 6) {
        compare_storage(a_saved, b_saved, a, b, x, r, n);
        return 0;
    }
    if (method == 4 || method == 5 || method == 7) {
        cout << "Input eps and max number of iterations: ";
        if (!(cin >> eps >> max_iter) || eps <= 0 || max_iter < 1) {
            cout << "Wrong input\n";
            return -8;
        }
    }
    if (method == 7) {
        research_tau(a_saved, b_saved, x, r, n, exact, eps, max_iter);
        return 0;
    }

    for (int m = (method == 5 ? 0 : method); m <= (method == 5 ? 4 : method); m++) {
        copy(a_saved, a_saved + n * n + n, a);
        double t = run_method(m, a, b, x, n, eps, max_iter);
        if (t < 0) continue;
        if (method < 4) {
            cout << "\nMatrix after Selected Gauss Method:\n";
            print_matrix(a, b, n, size);
        }
        print_result(a_saved, b_saved, x, r, n, size, exact, t);
    }
    return 0;
}

void print_row(const double *row, double b_i, int n, int size)
{
    cout << fixed << setprecision(2);
    for (int j = 0; j < n && j < size; j++) cout << setw(9) << row[j];
    if (size < n) cout << "      ..." << setw(9) << row[n - 1];
    cout << " | " << setprecision(4) << setw(10) << b_i << '\n';
}

void print_matrix(const double *a, const double *b, int n, int size)
{
    for (int i = 0; i < n && i < size; i++) print_row(a + i * n, b[i], n, size);
    if (size < n) {
        cout << "      ...\n";
        print_row(a + (n - 1) * n, b[n - 1], n, size);
    }
}

void print_vector(const double *v, int n, int size)
{
    cout << scientific << setprecision(10);
    for (int i = 0; i < n && i < size; i++) cout << v[i] << '\n';
    if (size < n) cout << "...\n" << v[n - 1] << '\n';
}

double run_method(int method, double *a, double *b, double *x, int n, double eps, int max_iter)
{
    using gauss_func = int (*)(double *, double *, double *, int);
    const string names[] = {"Gauss", "Max Row of Gauss", "Max Column of Gauss",
                            "The max value of Gaussian matrix", "Simple iteration with optimal parameter"};
    const gauss_func gauss_methods[] = {gauss, max_row_el, max_col_el, max_full_matrix_el};
    double l_min = 0, l_max = 0;
    int res, iters = 0;

    cout << "\n========== " << names[method] << " ==========\n";
    clock_t t = clock();
    if (method < 4) res = gauss_methods[method](a, b, x, n);
    else res = optimal_param(a, b, x, n, eps, max_iter, l_min, l_max, iters);
    t = clock() - t;

    if (method < 4 && res) {
        cout << "Pivot is zero or too small on step " << res << ": method can't solve this system\n";
        return -1;
    }
    if (method == 4) {
        if (res == -1) cout << "Matrix is not symmetric: method is not applicable\n";
        if (res == -2) cout << "Matrix is not positive definite: method is not applicable\n";
        if (res < 0) return -1;
        cout << scientific << setprecision(7)
             << "lambda_min = " << l_min << ", lambda_max = " << l_max << '\n'
             << "tau_opt = 2 / (lambda_min + lambda_max) = " << 2 / (l_min + l_max) << '\n'
             << fixed << "q = (lambda_max - lambda_min) / (lambda_max + lambda_min) = "
             << (l_max - l_min) / (l_max + l_min) << '\n'
             << "Iterations: " << iters << (res == 1 ? " (eps not reached!)" : res == 2 ? " (diverges!)" : "")
             << '\n';
    }
    return double(t) / CLOCKS_PER_SEC;
}

void print_result(const double *a, const double *b, const double *x, double *r, int n, int size, bool exact, double t)
{
    cout << "\nAnswer:\n";
    print_vector(x, n, size);

    calc_ax_b(a, x, b, r, n);
    cout << "\nAx-b vector:\n";
    print_vector(r, n, size);

    cout << scientific << setprecision(7)
         << "\nEvklid_metric: " << euclid_norm(r, n) << '\n'
         << "Manhattan_metric: " << manhattan_norm(r, n) << '\n'
         << "Metric_of_Chebyshev: " << chebyshev_norm(r, n) << '\n'
         << "Mean_error_metric: " << mean_error_norm(r, n) << '\n';

    if (exact) {
        for (int i = 0; i < n; i++) r[i] = (i % 2 ? -1. : 1.) - x[i];
        cout << "\nError vector e = x_exact - x:\n";
        print_vector(r, n, size);
        cout << scientific << setprecision(7)
             << "\nError Evklid_metric: " << euclid_norm(r, n) << '\n'
             << "Error Manhattan_metric: " << manhattan_norm(r, n) << '\n'
             << "Max error |x_exact - x|: " << chebyshev_norm(r, n) << '\n'
             << "Error Mean_error_metric: " << mean_error_norm(r, n) << '\n';
    }
    cout << fixed << setprecision(6) << "\nElapsed time: " << t << " seconds\n";
}

void compare_storage(const double *a_saved, const double *b_saved, double *a, double *b, double *x, double *r, int n)
{
    cout << "\n========== Max value of Gaussian matrix: 1D vs 2D storage ==========\n";

    copy(a_saved, a_saved + n * n + n, a);
    clock_t t = clock();
    int res_1d = max_full_matrix_el(a, b, x, n);
    double t_1d = double(clock() - t) / CLOCKS_PER_SEC;
    double r_1d = 0;
    if (!res_1d) {
        calc_ax_b(a_saved, x, b_saved, r, n);
        r_1d = euclid_norm(r, n);
    }

    vector<vector<double>> a2(n, vector<double>(n));
    for (int i = 0; i < n; i++) copy(a_saved + i * n, a_saved + i * n + n, a2[i].begin());
    copy(b_saved, b_saved + n, b);
    t = clock();
    int res_2d = max_full_matrix_el_2d(a2, b, x, n);
    double t_2d = double(clock() - t) / CLOCKS_PER_SEC;
    double r_2d = 0;
    if (!res_2d) {
        calc_ax_b(a_saved, x, b_saved, r, n);
        r_2d = euclid_norm(r, n);
    }

    if (res_1d || res_2d) {
        cout << "Pivot is zero or too small: method can't solve this system\n";
        return;
    }
    cout << left << setw(22) << "Storage" << setw(18) << "||Ax-b||" << "Time, s\n" << right
         << left << setw(22) << "1D  a[i*n+j]" << scientific << setprecision(4) << setw(18) << r_1d
         << fixed << setprecision(6) << t_1d << '\n'
         << setw(22) << "2D  a[i][j]" << scientific << setprecision(4) << setw(18) << r_2d
         << fixed << setprecision(6) << t_2d << '\n' << right;
    if (t_1d > 0) cout << "2D / 1D time ratio: " << setprecision(2) << t_2d / t_1d << '\n';
}

void research_tau(const double *a, const double *b, double *x, double *r, int n, bool exact, double eps, int max_iter)
{
    double l_min, l_max;
    int res = eigen_bounds(a, n, l_min, l_max);
    if (res == -1) cout << "Matrix is not symmetric: method is not applicable\n";
    if (res == -2) cout << "Matrix is not positive definite: method is not applicable\n";
    if (res) return;

    const double tau_opt = 2 / (l_min + l_max);
    const double factors[] = {0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0};

    cout << "\n========== Simple iteration: iterations vs tau ==========\n"
         << scientific << setprecision(7)
         << "lambda_min = " << l_min << ", lambda_max = " << l_max << '\n'
         << "tau_opt = 2 / (lambda_min + lambda_max) = " << tau_opt << '\n'
         << "convergence only for 0 < tau < 2 / lambda_max = " << 2 / l_max
         << "  (tau / tau_opt < " << fixed << setprecision(4) << (l_min + l_max) / l_max << ")\n"
         << "q(tau) = max(|1 - tau*lambda_min|, |1 - tau*lambda_max|),"
         << " theory: iterations <= ln(eps) / ln(q)\n\n";

    cout << setw(10) << "tau/opt" << setw(14) << "tau" << setw(10) << "q" << setw(10) << "theory"
         << setw(10) << "iters" << setw(14) << "||Ax-b||" << setw(14) << (exact ? "max error" : "") << setw(11)
         << "time, s" << '\n';
    for (double f : factors) {
        double tau = f * tau_opt;
        double q = max(abs(1 - tau * l_min), abs(1 - tau * l_max));
        int iters = 0;

        clock_t t = clock();
        res = simple_iteration(a, b, x, n, tau, eps, max_iter, iters);
        double time = double(clock() - t) / CLOCKS_PER_SEC;

        cout << fixed << setprecision(2) << setw(10) << f << scientific << setprecision(4) << setw(14) << tau
             << fixed << setprecision(5) << setw(10) << q;
        if (q < 1) cout << setw(10) << (int)ceil(log(eps) / log(q));
        else cout << setw(10) << "inf";

        if (res == 2) {
            cout << setw(10) << iters << "   diverges\n";
            continue;
        }
        calc_ax_b(a, x, b, r, n);
        cout << setw(10) << iters << (res == 1 ? "!" : " ") << scientific << setprecision(4) << setw(13)
             << euclid_norm(r, n);
        if (exact) {
            for (int i = 0; i < n; i++) r[i] = (i % 2 ? -1. : 1.) - x[i];
            cout << setw(14) << chebyshev_norm(r, n);
        } else {
            cout << setw(14) << "";
        }
        cout << fixed << setprecision(4) << setw(11) << time << '\n';
    }
    cout << "\n! - eps not reached in max_iter iterations\n";
}
