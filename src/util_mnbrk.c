/* Find an interval that contains a minimum.
 *
 * Walk downhill from two starting points, taking longer and longer steps until the function
 * goes up again.  The last three points then surround a minimum.
 *
 *   ax, bx       starting points, replaced by an end and the middle of the interval
 *   cx           output: the other end of the interval
 *   fa, fb, fc   output: values of the function at these points
 *   func         function to minimize
 *   iterations   output: number of function evaluations
 *
 * The function might never go up again because it becomes constant.  That also ends the walk.
 */

#include "util_mnbrk.h"

#define GROWTH    1.618033988749895
#define MAX_STEPS 200

void
mnbrak(double *ax, double *bx, double *cx, double *fa, double *fb, double *fc, double (*func)(double), int *iterations)
{
    int i;

    *fa = (*func) (*ax);
    *fb = (*func) (*bx);

    /* go from a to b, which must be downhill */
    if (*fb > *fa) {
        double x = *ax, f = *fa;
        *ax = *bx;
        *fa = *fb;
        *bx = x;
        *fb = f;
    }

    *cx = *bx + GROWTH * (*bx - *ax);
    *fc = (*func) (*cx);
    *iterations = 3;

    for (i = 0; i < MAX_STEPS && *fc < *fb; i++) {
        *ax = *bx;
        *fa = *fb;
        *bx = *cx;
        *fb = *fc;
        *cx = *bx + GROWTH * (*bx - *ax);
        *fc = (*func) (*cx);
        (*iterations)++;
    }
}
