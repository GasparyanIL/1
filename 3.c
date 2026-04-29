#include <stdio.h>
#include <math.h>

double f(double x);
double trapezoidal(double a, double b, int N);
double integrate_with_precision(double a, double b, double eps, int* N_final);


double f(double x) {
    //  enter your function
    return x * x;
}

double trapezoidal(double a, double b, int N) {
    double h = (b - a) / N;
    double sum = 0.0;

    for (int i = 1; i < N; i++) {
        double x = a + i * h;
        sum += f(x);
    }

    double result = h * ((f(a) + f(b)) / 2.0 + sum);
    return result;
}


double integrate_with_precision(double a, double b, double eps, int* N_final) {
    int N = 1;          
    double I_prev, I_curr;  

    I_curr = trapezoidal(a, b, N);

    do {
        N *= 2; 
        I_prev = I_curr;
        I_curr = trapezoidal(a, b, N);

       
        double error = fabs(I_curr - I_prev) / 3.0;

        if (error < eps) {
            break;
        }
    } while (N < 1000000); 

    if (N_final != NULL) {
        *N_final = N;
    }

    return I_curr;
}

int main(void) {
    double a, b, eps;
    int N;
    scanf("%lf%lf%lf", &a, &b, &eps);
    double result = integrate_with_precision(a, b, eps, &N);

    printf("%.10lf\n", result);

    return 0;
}