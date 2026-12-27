/* Points and weights for Gauss-Legendre quadrature.
 *
 * The points are the zeros of the Legendre polynomial of degree n and are found with Newton's
 * method.  See Abramowitz and Stegun, "Handbook of Mathematical Functions", sections 22.7
 * (recurrence relation), 22.8 (derivative), and 25.4.30 (weights).
 *
 *   x1, x2       limits of the integral
 *   x, w         output: points in increasing order and weights, x[1..n] and w[1..n]
 *   n            number of points
 */

#include <math.h>
#include "util_gaulg.h"

#define MAX_STEPS 100
#define ACCURACY  1.0e-15

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Legendre polynomial of degree n and its derivative, for -1 < z < 1 */
static void legendre(int n, double z, double *value, double *derivative)
{
    double previous = 1, current = z;
    int k;

    for (k = 2; k <= n; k++) {
        double next = z * current + (z * current - previous) * (k - 1) / k;
        previous = current;
        current = next;
    }
    *value = current;
    *derivative = n * (previous - z * current) / (1 - z * z);
}

void gauleg(double x1, double x2, double x[], double w[], int n)
{
    double center = 0.5 * (x1 + x2);
    double half_width = 0.5 * (x2 - x1);
    int i, j;

    /* the points are symmetric, start with the largest */
    for (i = 1; 2 * i <= n + 1; i++) {
        double value, derivative;
        double z = cos(M_PI * (4 * i - 1) / (4 * n + 2));

        if (2 * i == n + 1)
            z = 0;

        for (j = 0; j < MAX_STEPS; j++) {
            double step;
            legendre(n, z, &value, &derivative);
            step = value / derivative;
            z -= step;
            if (fabs(step) < ACCURACY)
                break;
        }
        legendre(n, z, &value, &derivative);

        x[n + 1 - i] = center + half_width * z;
        x[i] = center - half_width * z;
        w[i] = w[n + 1 - i] = 2 * half_width / ((1 - z * z) * derivative * derivative);
    }
}
