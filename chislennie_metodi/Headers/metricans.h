#ifndef METRICANS_H_INCLUDED
#define METRICANS_H_INCLUDED

void calc_ax_b(const double *a, const double *x, const double *b, double *ax_b, int n);
double euclid_norm(const double *v, int n);
double manhattan_norm(const double *v, int n);
double chebyshev_norm(const double *v, int n);
double mean_error_norm(const double *v, int n);

#endif // METRICANS_H_INCLUDED
