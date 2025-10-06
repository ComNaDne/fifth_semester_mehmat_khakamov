#include "array_io.h"

int main01 (int argc, char** argv)
{
	int n, p, k, res, task=12;
	char *name=0;
	double *a, *obr, r1, r2, t;
	if (!((argc==4 || argc==5) && sscanf(argv[1], "%d", &n) && sscanf(argv[2], "%d", &p) && sscanf(argv[3], "%d", &k)))
	{
		printf("Usage %s: n, p, k, name(if k==0)\n", argv[0]);
		return 1;
	}
	if (argc==5) name=argv[4];
	a=(double*)malloc(n*n*sizeof(double));
	if (!a)
	{
		printf("Not enough memory for a\n");
		return 2;
	}
	if (name) res=read_matrix(a, n, n, name);
	else res=init_matrix(a, n, n, k);
	if (res!=SUCCESS)
	{
		switch (res)
		{
			case ERROR_INIT:
				printf("Cant init matrix with formula %d\n", k);
				break;
			case ERROR_OPEN:
				printf("Cant open file %s\n", name);
				break;
			case ERROR_READ:
				printf("Cant read in file %s\n", name);
				break;
			default:
				printf("Unknown error %d in %s%s\n", res, name?"file ":"init", name?name:"");
		}
		free(a);
		return 3;
	}
	obr=(double*)malloc(n*n*sizeof(double));
	if (!obr)
	{
		printf("Not enough memory for obr\n");
		free(a);
		return 2;
	}
	init_e(obr, n);
	t=clock();
	res=solve(n, a, obr);
	t=(clock()-t)/CLOCKS_PER_SEC;
	if(res!=SUCCESS)
	{
		switch (res)
		{
			case ERROR_ZERO:
				printf("No way this method can be applied here\n");
				break;
			default:
				printf("Unknown error %d in %s%s\n", res, name?"file ":"init", name?name:"");
		}
		free(a);
		free(obr);
		return 3;

	}
	if (name) res=read_matrix(a, n, n, name);
	else res=init_matrix(a, n, n, k);
	if (res!=SUCCESS)
	{
		switch (res)
		{
			case ERROR_INIT:
				printf("Cant init matrix with formula %d\n", k);
				break;
			case ERROR_OPEN:
				printf("Cant open file %s\n", name);
				break;
			case ERROR_READ:
				printf("Cant read in file %s\n", name);
				break;
			default:
				printf("Unknown error %d in %s%s\n", res, name?"file ":"init", name?name:"");
		}
		free(a);
		free(obr);
		return 3;
	}
	printf("Initial matrix:\n");
	print_matrix(a, n, n, p);
	r1=r_1(a, obr, n);
	r2=r_2(a, obr, n);
	printf("Inverse matrix:\n");
	print_matrix(obr, n, n, p);
	printf("%s : Task = %d Res1 = %e Res2 = %e Elapsed = %.2f K = %d N = %d\n", argv[0], task, r1, r2, t, k, n);
	free(a);
	free(obr);
	return 0;

}

double r_1(const double *a, const double *obr, int n)
{
	double ans=-1, temp, t1;
	int i, j, k;
	if (n>4000) return 0;
	for (j=0; j<n; j++)
	{
		temp=0;
		for (i=0; i<n; i++)
		{
			t1=0;
			for (k=0; k<n; k++) t1+=a[i*n+k]*obr[k*n+j];
			if (i==j) t1-=1;
			temp+=fabs(t1);
		}
		if (temp>ans) ans=temp;;
	}
	return ans;
}

double r_2(const double *a, const double *obr, int n)
{
	double ans=-1, temp, t1;
	int i, j, k;
	if (n>4000) return 0;
	for (j=0; j<n; j++)
	{
		temp=0;
		for (i=0; i<n; i++)
		{
			t1=0;
			for (k=0; k<n; k++) t1+=obr[i*n+k]*a[k*n+j];
			if (i==j) t1-=1;
			temp+=fabs(t1);
		}
		if (temp>ans) ans=temp;
	}
	return ans;
}

double norm(const double* a, int n)
{
	double ans=-1, temp;
	int i, j;
	for (j=0; j<n; j++)
	{
		temp=0;
		for (i=0; i<n; i++) temp+=fabs(a[i*n+j]);
		if (temp>ans) ans=temp;
	}
	return ans;
}

int solve(int n, double *a, double* obr)
{
	int i,j, curmaxpos, k;
	double norma=norm(a, n), curmax, temp, t1, t2, *lin1, *lin2;
	for (i=0; i<n; i++)
	{
		curmax=a[i*n+i];
		curmaxpos=i;
		for (j=i+1; j<n; j++)
		{
			temp=a[j*n+i];
			if (fabs(temp)>fabs(curmax)) curmax=temp, curmaxpos=j;
		}
		if (fabs(curmax)<EPS*norma) return ERROR_ZERO;
		a[curmaxpos*n+i]=a[i*n+i];

		lin1=a+curmaxpos*n;
		lin2=a+i*n;

		for (j=i+1; j<n; j++)
		{
			t1=lin1[j];
			lin1[j]=lin2[j];
			lin2[j]=t1/curmax; // swap curmaxpos and i lines with dividing on curmax (in a)
		}

		lin1=obr+curmaxpos*n;
		lin2=obr+i*n;

		for (j=0; j<n; j++)
		{
			t2=lin1[j];
			lin1[j]=lin2[j];
			lin2[j]=t2/curmax; // swap curmaxpos and i lines with dividing on curmax (in obr)
		}
		// now i line has 1 on i*n+i. Next step is to subtract i line from all below
		lin1=a+i*n;
		for(k=i+1; k<n; k++) // k is line
		{
			temp=a[k*n+i]; 
			lin2=a+k*n;
			for(j=i+1; j<n; j++) // j is a column
			{
				lin2[j]-=temp*lin1[j];
			}
		} // now in a everything is subtracted
		lin1=obr+i*n;
		for(k=i+1; k<n; k++) // k is line
		{
			temp=a[k*n+i];
			lin2=obr+k*n;
			for(j=0; j<n; j++) // j is a column
			{
				lin2[j]-=temp*lin1[j];
			}
		} // now everything allright
	}
	//reverse gauss now a is right triangle with 1 on diag. obr is a mess
	for(i=n-1; i>=0; i--) // i is a column
	{
		// a is automaticly goes to e we're doing obr only
		lin1=obr+i*n;
		for(j=i-1; j>=0; j--) // j is a line in obr
		{
			temp=a[j*n+i];
			lin2=obr+j*n;
			for(k=0; k<n; k++)
			{
				lin2[k]-=temp*lin1[k];
			}
		}
	}
	return SUCCESS;
}






