/* Find the minimum of a function of one variable without using derivatives.
 *
 * This is the method in chapter 5 of R. P. Brent, "Algorithms for Minimization
 * Without Derivatives", Prentice-Hall, 1973.  A parabola through the three lowest
 * points gives the next one to try.  When that does not help, divide the longer
 * side of the interval by the golden ratio instead.
 *
 *   ax, bx, cx   the minimum is between ax and cx, and bx is the first guess
 *   f            function to minimize
 *   tol          relative accuracy of the location of the minimum
 *   xmin         output: location of the minimum
 *   iterations   output: number of function evaluations, including three for ax, bx, and cx
 *
 * The lowest value of the function is returned.
 */

#include <math.h>
#include "util_brent.h"

#define MAX_STEPS     100
#define SMALLEST_STEP 1.0e-10
#define GOLDEN        0.38196601125010515       /* (3-sqrt(5))/2 */

typedef struct {
    double x, f;
} point_type;

/* Distance from the best point to the bottom of the parabola through three points.
 * Returns zero if there is no such parabola. */
static double parabolic_step(point_type best, point_type second, point_type third)
{
    double dx2 = second.x - best.x;
    double dx3 = third.x - best.x;
    double slope2, slope3, curvature;

    if (dx2 == 0 || dx3 == 0 || dx2 == dx3)
        return 0;

    slope2 = (second.f - best.f) / dx2;
    slope3 = (third.f - best.f) / dx3;
    curvature = (slope3 - slope2) / (dx3 - dx2);
    if (!(curvature > 0))
        return 0;

    return 0.5 * (dx2 - slope2 / curvature);
}

double brent(double ax, double bx, double cx, double (*f)(double), double tol, double *xmin, int *iterations)
{
    double left =(ax < cx) ? ax : cx;
    double right = (ax < cx) ? cx : ax;
    double step = 0, step_before = 0;
    point_type best, second, third, trial;
    int i;

    best.x = bx;
    best.f = (*f) (bx);
    second = third = best;
    *iterations = 4;

    for (i = 0; i < MAX_STEPS; i++) {
        double middle = 0.5 * (left + right);
        double least = tol * fabs(best.x) + SMALLEST_STEP;
        double limit = 0.5 * fabs(step_before);
        double toward_middle = (best.x < middle) ? least : -least;
        double parabolic = 0;

        if (fabs(best.x - middle) + 0.5 * (right - left) <= 2 * least)
            break;

        /* the steps must keep shrinking, otherwise the parabola is not helping */
        if (fabs(step_before) > least)
            parabolic = parabolic_step(best, second, third);

        if (parabolic != 0 && fabs(parabolic) < limit && best.x + parabolic > left && best.x + parabolic < right) {
            step_before = step;
            step = parabolic;
            if (best.x + step - left < 2 * least || right - best.x - step < 2 * least)
                step = toward_middle;
        }
        else {
            step_before = (best.x < middle) ? right - best.x : left - best.x;
            step = GOLDEN * step_before;
        }

        /* closer points cannot be distinguished */
        if (fabs(step) < least)
            step = (step > 0) ? least : -least;

        trial.x = best.x + step;
        trial.f = (*f) (trial.x);
        (*iterations)++;

        if (trial.f <= best.f) {
            if (trial.x < best.x)
                right = best.x;
            else
                left = best.x;
            third = second;
            second = best;
            best = trial;
        }
        else {
            if (trial.x < best.x)
                left = trial.x;
            else
                right = trial.x;
            if (trial.f <= second.f || second.x == best.x) {
                third = second;
                second = trial;
            }
            else if (trial.f <= third.f || third.x == best.x || third.x == second.x)
                third = trial;
        }
    }

    *xmin = best.x;
    return best.f;
}
