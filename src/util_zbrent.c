/* Find where a function of one variable is zero.
 *
 * This keeps an interval in which the function changes sign.  A straight line through its ends
 * gives the next point, but if the interval is not at least cut in half, then the
 * next point is the middle.  (This is a safe form of the secant method, see chapter 4 of
 * R. P. Brent, "Algorithms for Minimization Without Derivatives", Prentice-Hall, 1973.)
 *
 *   func         function
 *   x1, x2       the function must have opposite signs here
 *   tol          accuracy of the result
 */

#include <math.h>
#include <stdio.h>
#include "util_zbrent.h"

#define MAX_STEPS 200

double zbrent(double (*func)(double), double x1, double x2, double tol)
{
    double f1 =(*func)(x1);
    double f2 = (*func) (x2);
    int i, use_middle = 0;

    if (f1 == 0)
        return x1;
    if (f2 == 0)
        return x2;
    if ((f1 > 0) == (f2 > 0)) {
        fprintf(stderr, "The function does not change sign in zbrent\n");
        return (fabs(f1) < fabs(f2)) ? x1 : x2;
    }

    for (i = 0; i < MAX_STEPS && fabs(x2 - x1) > tol; i++) {
        double width = fabs(x2 - x1);
        double x = 0.5 * (x1 + x2);
        double f;

        if (!use_middle) {
            /* stay away from the ends so that both of them move */
            double fraction = f1 / (f1 - f2);
            double margin = 0.5 * tol / width;
            if (fraction < margin)
                fraction = margin;
            if (fraction > 1 - margin)
                fraction = 1 - margin;
            x = x1 + fraction * (x2 - x1);
        }

        f = (*func) (x);
        if (f == 0)
            return x;
        if ((f > 0) == (f1 > 0)) {
            x1 = x;
            f1 = f;
        }
        else {
            x2 = x;
            f2 = f;
        }
        use_middle = (fabs(x2 - x1) > 0.5 * width);
    }

    return (fabs(f1) < fabs(f2)) ? x1 : x2;
}
