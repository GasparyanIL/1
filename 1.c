#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define eps 1.e-12

int read_file(int* n, double** a);
int write_file(int n, double* a);
int gauss(double* a, int n);
void reversePass(double* a, int n);

int gauss(double* a, int n) {
    int i = 0; int j = 0;
    while (i < n && j < n) { 

        double maxelem = fabs(a[i * (n + 1) + j]);
        int k = i;
        for (int l = i + 1; l < n; ++l) {
            if (fabs(a[l * (n + 1) + j]) > maxelem) {
                maxelem = fabs(a[l * (n + 1) + j]);
                k = l;
            }
        }

        if (maxelem <= eps) {
            ++j;
            continue;
        }

        if (k != i) {
            for (int s = j; s <= n; ++s) {
                double tmp = a[i * (n + 1) + s];
                a[i * (n + 1) + s] = a[k * (n + 1) + s];
                a[k * (n + 1) + s] = tmp; 
            }
        }

        double r = a[i * (n + 1) + j];
        for (int l = i + 1; l < n; ++l) {
            double c = a[l * (n + 1) + j] / r;

            a[l * (n + 1) + j] = 0.;
            for (int s = j + 1; s <= n; ++s) {
                a[l * (n + 1) + s] -= a[i * (n + 1) + s] * c;
            }
        }

        ++i; ++j;
    }
    return i;
}

void reversePass(double* a, int n) {
    int i = n - 1;
    while (i >= 0) {
        int j = 0;
        
        while (j < n && fabs(a[i * (n + 1) + j]) <= eps) ++j;

        if (j >= n) {  
            --i;
            continue;
        }

        int j0 = j;
        double r = a[i * (n + 1) + j0];

        if (fabs(r) <= eps) {  
            --i;
            continue;
        }

        
        for (j = j0; j <= n; ++j) {
            a[i * (n + 1) + j] /= r;
        }

        
        for (int k = 0; k < i; ++k) {
            r = a[k * (n + 1) + j0];
            if (fabs(r) <= eps) continue;

            a[k * (n + 1) + j0] = 0.;
            for (j = j0 + 1; j <= n; ++j) {
                a[k * (n + 1) + j] -= a[i * (n + 1) + j] * r;
            }
        }
        --i;
    }
}

int read_file(int* n, double** a) {

    FILE* f = fopen("input.txt", "r");
    if (f == NULL) return 0;
    if (fscanf(f, "%d", n) != 1) return 0;
    if ((*n) <= 0) return 0;

    (*a) = (double*)malloc(sizeof(double) * (*n) * ((*n) + 1));
    
    for (int i = 0; i < (*n) * ((*n) + 1); ++i)
        if (fscanf(f, "%lf", (*a) + i) != 1) return 0;

    return 1;
}

int write_file(int n, double* a) {

    FILE* f = fopen("output.txt", "w");
    if (f == NULL) return 0;

    for (int i = 0; i < n; ++i)
        fprintf(f, "%lf ", a[i * (n + 1) + n]);

    return 1;
}

int main(void) {

    int n, rank;
    double* a;
    if (!read_file(&n, &a)) {
        printf("FILE READING ERROR!!!\n");
        return -1;
    }

    rank = gauss(a, n);
    if (rank != n) {
        printf("rank != %d\n", n);
        free(a);
        return -1;
    }

    reversePass(a, n);

    if (!write_file(n, a)) {
        printf("FILE WRITING ERROR!!!\n");
        free(a);
        return -1;
    }

    free(a);
    return 0;
}
