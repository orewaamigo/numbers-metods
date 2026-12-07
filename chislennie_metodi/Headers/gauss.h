#ifndef GAUSS_H_INCLUDED
#define GAUSS_H_INCLUDED
#include <vector>

constexpr double EPS = 1e-15;

int gauss(double *a, double *b, double *x, int n);
int max_row_el(double *a, double *b, double *x, int n);
int max_col_el(double *a, double *b, double *x, int n);
int max_full_matrix_el(double *a, double *b, double *x, int n);

// Тот же выбор по всей матрице, но матрица хранится двумерным массивом a[i][j]
// (каждая строка — отдельный блок памяти). Нужен для сравнения способов хранения.
int max_full_matrix_el_2d(std::vector<std::vector<double>> &a, double *b, double *x, int n);

#endif // GAUSS_H_INCLUDED
