#include "../Headers/fill_matrix.h"
#include <fstream>
#include <iostream>
#include <random>
using namespace std;

static mt19937 gen(random_device{}());

static void calc_b(const double *a, double *b, int n)
{
    for (int i = 0; i < n; i++) {
        b[i] = 0;
        for (int j = 0; j < n; j++)
            b[i] += (j % 2 ? -1. : 1.) * a[i * n + j];
    }
}

int fill_up_keyboard(double *a, double *b, int n)
{
    cout << "input matrix A, size n*n:\n";
    for (int i = 0; i < n * n; i++)
        if (!(cin >> a[i])) return -1;

    cout << "input vector b, size n:\n";
    for (int i = 0; i < n; i++)
        if (!(cin >> b[i])) return -1;
    return 0;
}

int fill_up_file(double *a, double *b, int n, const string &fname)
{
    ifstream fin(fname);
    int dummy;
    if (!(fin >> dummy)) return -1;

    for (int i = 0; i < n * n; i++)
        if (!(fin >> a[i])) return -1;
    for (int i = 0; i < n; i++)
        if (!(fin >> b[i])) return -1;
    return 0;
}

int fill_up_random(double *a, double *b, int n)
{
    uniform_int_distribution<int> sign(0, 1), num(0, 999);
    for (int i = 0; i < n * n; i++)
        a[i] = (sign(gen) ? 1. : -1.) * num(gen) / (1. + num(gen));
    calc_b(a, b, n);
    return 0;
}

int fill_up_func(double *a, double *b, int n)
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            a[i * n + j] = 1. / (1 + i + j);
    calc_b(a, b, n);
    return 0;
}

int fill_up_spd(double *a, double *b, int n)
{
    uniform_real_distribution<double> num(-1., 1.);
    for (int i = 0; i < n; i++) {
        a[i * n + i] = n + 1.;
        for (int j = 0; j < i; j++)
            a[i * n + j] = a[j * n + i] = num(gen);
    }
    calc_b(a, b, n);
    return 0;
}
