#ifndef GAUSS_H_INCLUDED
#define GAUSS_H_INCLUDED

constexpr double EPS = 1e-15;

int gauss(double *a, double *b, double *x, int n);
int max_row_el(double *a, double *b, double *x, int n);
int max_col_el(double *a, double *b, double *x, int n);
int max_full_matrix_el(double *a, double *b, double *x, int n);

#endif // GAUSS_H_INCLUDED
