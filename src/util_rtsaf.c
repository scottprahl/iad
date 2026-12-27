/* Find where a function of one variable is zero using its derivative.
 *
 * This is Newton's method, but it never leaves the interval in which the function changes
 * sign.  It uses the middle of that interval whenever Newton's method would leave it, or
 * is converging slowly.
 *
 *   funcd        gives the value and the derivative of the function
 *   x1, x2       the function must have opposite signs here
 *   xacc         accuracy of the result
 */

#include <math.h>
#include "util_rtsaf.h"
#include "util_alloc.h"

#define MAX_STEPS 200

double rtsafe(void (*funcd)(double, double *, double *), double x1, double x2, double xacc)
{
    double x, f, f1, f2, slope, last_step;
    int i;

    (*funcd) (x1, &f1, &slope);
    (*funcd) (x2, &f2, &slope);
    if (f1 == 0)
        return x1;
    if (f2 == 0)
        return x2;
    if ((f1 > 0) == (f2 > 0))
        nrerror("The function does not change sign in rtsafe");

    last_step = fabs(x2 - x1);
    x = 0.5 * (x1 + x2);

    for (i = 0; i < MAX_STEPS; i++) {
        double next, step;

        (*funcd) (x, &f, &slope);
        if (f == 0)
            return x;

        /* the zero is now between x and the end where the function has the other sign */
        if ((f > 0) == (f1 > 0))
            x1 = x;
        else
            x2 = x;

        next = (slope != 0) ? x - f / slope : x1;
        if ((next - x1) * (next - x2) >= 0 || fabs(next - x) > 0.5 * last_step)
            next = 0.5 * (x1 + x2);

        step = fabs(next - x);
        x = next;
        if (step < xacc)
            return x;
        last_step = step;
    }

    nrerror("Too many iterations in rtsafe");
    return x;
}
