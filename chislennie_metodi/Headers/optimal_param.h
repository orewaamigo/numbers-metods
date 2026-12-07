#ifndef OPTIMAL_PARAM_H_INCLUDED
#define OPTIMAL_PARAM_H_INCLUDED

int optimal_param(const double *a, const double *b, double *x, int n, double eps, int max_iter,
                  double &l_min, double &l_max, int &iters);

#endif // OPTIMAL_PARAM_H_INCLUDED
