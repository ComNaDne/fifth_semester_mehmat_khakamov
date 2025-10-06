#include <stdio.h>
#include <stdlib.h>
#include <time.h> 
#include <string.h>
#include <math.h>

#define LEN (1234)

#define EPS (1e-16)

int read_matrix(double*, int n, int m, const char* name);
void print_matrix(double* a, int n, int m, int p);
int init_matrix(double* a, int n, int m, int k);
double f(int k, int n, int m, int i, int j);
int isequal(double a, double b);
void init_b (double *a, double* b, int n);
void init_e (double* a, int n);

int main01 (int argc, char** argv);

double r_1(const double *a, const double *obr, int n);
double r_2(const double *a, const double *obr, int n);

double norm(const double* a, int n);

int solve(int n, double *a, double* obr);


enum error_codes
{
	SUCCESS=0,
	ERROR_OPEN,
	ERROR_READ,
	ERROR_MEM,
	ERROR_INPUT,
	ERROR_INIT,
	ERROR_ZERO
};
