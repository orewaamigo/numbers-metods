#ifndef OPTIMAL_PARAM_H_INCLUDED
#define OPTIMAL_PARAM_H_INCLUDED

// Границы спектра симметричной матрицы степенным методом.
// 0 - успех, -1 - матрица не симметрична, -2 - не положительно определена.
int eigen_bounds(const double *a, int n, double &l_min, double &l_max);

// x^{k+1} = x^k - tau (A x^k - b), x^0 = 0, остановка ||Ax - b|| / ||b|| < eps.
// 0 - сошлось, 1 - eps не достигнут за max_iter, 2 - расходится.
int simple_iteration(const double *a, const double *b, double *x, int n, double tau, double eps, int max_iter,
                     int &iters);

// Простая итерация с tau_opt = 2 / (lambda_min + lambda_max). Коды возврата как выше.
int optimal_param(const double *a, const double *b, double *x, int n, double eps, int max_iter,
                  double &l_min, double &l_max, int &iters);

#endif // OPTIMAL_PARAM_H_INCLUDED
