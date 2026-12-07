#ifndef FILL_MATRIX_H_INCLUDED
#define FILL_MATRIX_H_INCLUDED
#include <string>

int fill_up_keyboard(double *a, double *b, int n);
int fill_up_file(double *a, double *b, int n, const std::string &fname);
int fill_up_random(double *a, double *b, int n);
int fill_up_func(double *a, double *b, int n);
int fill_up_spd(double *a, double *b, int n);

#endif // FILL_MATRIX_H_INCLUDED
