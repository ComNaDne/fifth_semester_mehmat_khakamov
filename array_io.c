#include "array_io.h"

int read_matrix(double*a, int n, int m, const char* name)
{
	FILE* fp;
	int i,j;
	if(!(fp=fopen(name, "r"))) return ERROR_OPEN;
	for(i=0; i<n; i++)
	{
		for(j=0; j<m; j++)
		{
			if(fscanf(fp, "%lf", a+i*m+j)!=1)
			{
				fclose(fp);
				return ERROR_READ;
			}
		}
	}
	fclose(fp);
	return SUCCESS;
}

void print_matrix(double*a, int n, int m, int p)
{
	int np=(n>p?p:n);
	int mp=(m>p?p:m);
	int i,j;
	for(i=0; i<np; i++)
	{
		for(j=0; j<mp; j++)
		{
			printf(" %10.3e", a[i*m+j]);
		}
		printf("\n");
	}
}

int init_matrix(double* a, int n, int m, int k)
{
	int i,j;
	if(k<=0 || k>=5) return ERROR_INIT;
	for(i=0; i<n; i++)
	{
		for(j=0; j<m; j++)
		{
			a[i*m+j]=f(k, n, m, i+1, j+1);
		}
	}
	return SUCCESS;
}

void init_b (double *a, double* b, int n)
{
	int i=0,k=0, bound=(n-1)/2;
	double temp;
	for(i=0; i<n; i++)
	{
		temp=0;
		for(k=0; k<=bound; k++)
		{
			temp+=a[i*n+2*k];
		}
		b[i]=temp;
	}
}

void init_e (double* a, int n)
{
	int i,j;
	for(i=0; i<n; i++)
	{
		for(j=0; j<n; j++)
		{
			if(i==j) a[i*n+j]=1;
			else a[i*n+j]=0;
		}
	}
}

double f(int k, int n, int m, int i, int j)
{
	switch(k)
	{
		case 1:
			return (n>m?n:m)-(i>j?i:j)+1;
		case 2:
			return (i>j?i:j);
		case 3:
			return (i>j?i-j:j-i);
		case 4:
			return 1/((double)i + j - 1);
		default:
			return 1e300;
	}
	return 1e300;
}

int isequal(double a, double b)
{
	if(fabs(a-b)<= EPS*(fabs(a)+fabs(b))) return 1;
	return 0;
}

