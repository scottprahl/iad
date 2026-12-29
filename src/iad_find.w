@** IAD Find.
@(iad_find.c@>=
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "ad_globl.h"
#include "util_alloc.h"
#include "util_brent.h"
#include "util_amoeb.h"
#include "util_zbrent.h"
#include "iad_type.h"
#include "iad_util.h"
#include "iad_calc.h"
#include "iad_agrid.h"
#include "iad_find.h"

#define NUMBER_OF_GUESSES 10
#define NUMBER_OF_RESTARTS 3
#define CLOSE_MATCH 1e-8

guess_type guess[NUMBER_OF_GUESSES];

static double scipy_bounded_initial_vertex(double value, double lower, double upper)
{
    if (value > upper)
        value = 2.0 * upper - value;
    if (value < lower)
        value = lower;
    if (value > upper)
        value = upper;
    return value;
}

int compare_guesses (const void *p1, const void *p2)
{
    guess_type *g1 = (guess_type *) p1;
    guess_type *g2 = (guess_type *) p2;

    if (g1->distance < g2->distance)
        return -1;
    else if (g1->distance == g2->distance)
        return 0;
    else
        return 1;
}

    @<Definition for |search_with_restarts|@>@;
    @<Definition for |search_everywhere|@>@;
    @<Definition for |best_optical_depth|@>@;
    @<Definition for |match_along_g|@>@;
    @<Definition for |U_Find_Ba|@>@;
    @<Definition for |U_Find_Bs|@>@;
    @<Definition for |U_Find_A|@>@;
    @<Definition for |U_Find_B|@>@;
    @<Definition for |U_Find_G|@>@;
    @<Definition for |U_Find_AG|@>@;
    @<Definition for |U_Find_AB|@>@;
    @<Definition for |U_Find_BG|@>@;
    @<Definition for |U_Find_BaG|@>@;
    @<Definition for |U_Find_BsG|@>@;
    @<Definition for |U_Find_Nothing|@>@;

@ All the information that needs to be written to
the header file \.{iad\_find.h}.
This eliminates the need to maintain a set of header files as
well.

@(iad_find.h@>=
    @<Prototype for |U_Find_Ba|@>;
    @<Prototype for |U_Find_Bs|@>;
    @<Prototype for |U_Find_A|@>;
    @<Prototype for |U_Find_B|@>;
    @<Prototype for |U_Find_G|@>;
    @<Prototype for |U_Find_AG|@>;
    @<Prototype for |U_Find_AB|@>;
    @<Prototype for |U_Find_BG|@>;
    @<Prototype for |U_Find_BaG|@>;
    @<Prototype for |U_Find_BsG|@>;
    @<Prototype for |U_Find_Nothing|@>;

@ The simplex can get stuck on a boundary.  Its first step in the albedo is five
percent, which is enormous for a sample with little absorption, and any step
that passes |a=1| is moved back to exactly |a=1|.  Once all three nodes have
|a=1| every later step is a combination of points on that line, and the search
can never leave it.  The result is a sample with no absorption that does not
match the measurements, even when a small absorption would match them exactly.
The same thing can happen at |b=0| and at the largest anisotropy.

The cure is to try again whenever the search stops without a match.  This time a step
that passes a boundary is reflected back inside by |fold| instead of being stopped there, and
therefore the nodes cannot all end up on the boundary.  The simplex starts at the best
point found so far and is smaller each time so that very small absorptions can be resolved.
The tolerance shrinks too, because the search stops when the nodes are closer
together than that.

Being stuck does not always look like a failure.  The distance is a squared
quantity, so a fit on the boundary that misses |M_R| by almost 0.01 can still be within the
tolerance, and it would be reported as a success with no absorption at all.
Therefore an answer on a boundary is accepted only when it is a close match, as it is for a
sample that really has no absorption.  A search that succeeds away from the
boundaries is not affected.

Each search has its own limit on the number of iterations, and the
number returned is for the last one.  Measurements that really are out of
reach therefore still stop early, and are not reported as having too many iterations.

@<Definition for |search_with_restarts|@>=
static double (*Folded_fn)(double[]);
static double *Folded_lo, *Folded_hi;

static double fold(double x, double lo, double hi)
{
    if (x > hi)
        x = 2 * hi - x;
    if (x < lo)
        x = 2 * lo - x;
    return (x > hi) ? hi : x;
}

static double evaluate_folded(double x[])
{
    double xx[3];

    xx[1] = fold(x[1], Folded_lo[1], Folded_hi[1]);
    xx[2] = fold(x[2], Folded_lo[2], Folded_hi[2]);
    return (*Folded_fn) (xx);
}

static int best_node(double *y)
{
    int i, best = 1;

    for (i = 2; i <= 3; i++)
        if (y[i] < y[best])
            best = i;
    return best;
}

static void search_with_restarts(double **p, double *y, double tolerance,
    double (*fn)(double[]), int *iterations, double *lo, double *hi)
{
    int i, j, k, best, on_boundary;
    double x_best[3], y_best;
    double scale = 1.0;

    amoeba(p, y, 2, tolerance, fn, iterations, lo, hi);

    Folded_fn = fn;
    Folded_lo = lo;
    Folded_hi = hi;

    for (k = 0; k < NUMBER_OF_RESTARTS; k++) {
        best = best_node(y);
        y_best = y[best];
        on_boundary = 0;
        for (j = 1; j <= 2; j++) {
            x_best[j] = p[best][j];
            if (x_best[j] <= lo[j] || x_best[j] >= hi[j])
                on_boundary = 1;
        }
        if (y_best < (on_boundary ? CLOSE_MATCH : tolerance))
            return;

        for (i = 1; i <= 3; i++) {
            for (j = 1; j <= 2; j++)
                p[i][j] = x_best[j];
            if (i > 1)
                p[i][i-1] += 0.01 * scale * ((x_best[i-1] > 1) ? x_best[i-1] : 1);
            y[i] = evaluate_folded(p[i]);
        }

        amoeba(p, y, 2, tolerance * scale, evaluate_folded, iterations, NULL, NULL);

        for (i = 1; i <= 3; i++)
            for (j = 1; j <= 2; j++)
                p[i][j] = fold(p[i][j], lo[j], hi[j]);

        scale /= 10;
    }
}

@*1 Fixed Anisotropy.

This is the most common case.

@<Prototype for |U_Find_AB|@>=
    void U_Find_AB(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_AB|@>=
@<Prototype for |U_Find_AB|@>
{
    @<Allocate local simplex variables@>@;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_AB()");
        fprintf(stderr," mu=%4.2f, g=",r->slab.cos_angle);
        if (r->default_g != UNINITIALIZED)
            fprintf(stderr,"  %7.3f (constrained g)", r->default_g);
        else
            fprintf(stderr,"  %7.3f (default)", 0.0);
        fprintf(stderr,"\n");
    }

    r->slab.g = (r->default_g == UNINITIALIZED) ? 0 : r->default_g;
    Set_Calc_State(m, *r);

    @<Get the AGrid initial |a|, |b|, and |g|@>@;
    @<Initialize the nodes of the |a| and |b| simplex@>@;
    @<Evaluate the |a| and |b| simplex at the nodes@>@;
    {
    double lo[3], hi[3];
    lo[1] = 0.0;  hi[1] = 1.0;
    lo[2] = 0.0;  hi[2] = 1e10;
    search_with_restarts(p, y, r->tolerance, Find_AB_fn, &r->AD_iterations, lo, hi);
    }
    @<Choose the best node of the |a| and |b| simplex@>@;

    @<Free simplex data structures@>@;
    @<Put final values in result@>@;
}

@ To use the simplex algorithm, we need to vectors and a matrix.
@<Allocate local simplex variables@>=
    int i;
    double *x, *y, **p;

    x=dvector(1,2);
    y=dvector(1,3);
    p=dmatrix(1,3,1,2);

@ @<Initialize the nodes of the |a| and |b| simplex@>=
    {
    int k,kk;
    double a0 = scipy_bounded_initial_vertex(guess[0].a, 0.0, 1.0);
    double b0 = scipy_bounded_initial_vertex((guess[0].b < 1e8) ? guess[0].b : 1.0, 0.0, 1e10);

    p[1][1] = scipy_bounded_initial_vertex(a0, 0.0, 1.0);
    p[1][2] = scipy_bounded_initial_vertex(b0, 0.0, 1e10);

    {
    double a_step = (r->mc_simplex_a_step > 0.0) ? r->mc_simplex_a_step
                                                  : (a0 != 0.0 ? 0.05 * a0 : 0.00025);
    double b_step = (r->mc_simplex_b_step > 0.0) ? r->mc_simplex_b_step
                                                  : (b0 != 0.0 ? 0.05 * b0 : 0.00025);
    p[2][1] = scipy_bounded_initial_vertex(a0 + a_step, 0.0, 1.0);
    p[2][2] = scipy_bounded_initial_vertex(b0, 0.0, 1e10);
    p[3][1] = scipy_bounded_initial_vertex(a0, 0.0, 1.0);
    p[3][2] = scipy_bounded_initial_vertex(b0 + b_step, 0.0, 1e10);
    }

    for (k=1;k<7;k++) {
        if (guess[0].a != guess[k].a)
            break;
    }
    for (kk=1;kk<7;kk++) {
        if (k == kk)
            continue;
        if (guess[0].b != guess[kk].b || guess[k].b != guess[kk].b)
            break;
    }

    if (Debug(DEBUG_BEST_GUESS)) {
        fprintf(stderr, "-----------------------------------------------------\n");
        fprintf(stderr, "BEST: <1> ");
        fprintf(stderr, "%10.5f ", guess[0].a);
        fprintf(stderr, "%10.5f ", guess[0].b);
        fprintf(stderr, "%10.5f ", guess[0].g);
        fprintf(stderr, "%10.5f\n", guess[0].distance);
        fprintf(stderr, "BEST: <2> (physical simplex, a+step)\n");
        fprintf(stderr, "BEST: <3> (physical simplex, b+step)\n");
        fprintf(stderr, "\n");
    }
    if (Debug(DEBUG_MC)) {
        m.lost_r.direct = guess[kk].lost_r.direct;
        m.lost_t.direct = guess[kk].lost_t.direct;
        m.lost_r.diffuse = guess[kk].lost_r.diffuse;
        m.lost_t.diffuse = guess[kk].lost_t.diffuse;
        m.utu_lost = guess[kk].utu_lost;
    }
}

@ @<Evaluate the |a| and |b| simplex at the nodes@>=

    for (i = 1; i <= 3; i++) {
        x[1] = p[i][1];
        x[2] = p[i][2];
        y[i] = Find_AB_fn(x);
    }

@ @<Choose the best node of the |a| and |b| simplex@>=
    r->final_distance=10;
    for(i=1;i<=3;i++) {
        if (y[i] < r->final_distance) {
            r->slab.a = p[i][1];
            r->slab.b = p[i][2];
            r->final_distance = y[i];
        }
    }

@ @<Put final values in result@>=
    r->a = r->slab.a;
    r->b = r->slab.b;
    r->g = r->slab.g;
    r->found = (r->tolerance > r->final_distance);
    Set_Calc_State(m, *r);

@ Since we allocated these puppies, we got to get rid of them.
@<Free simplex data structures@>=
    free_dvector(x,1,2);
    free_dvector(y,1,3);
    free_dmatrix(p,1,3,1,2);

@*1 Searching for one value.
All the searches for one value work the same way.  The error is calculated for values over
the whole range, and then |brent| looks on both sides of each value that is lower than its neighbors.

Two things go wrong without this.  Once a sample is thick, the calculated values hardly change and so
the error does not either.  A search that takes longer and longer steps jumps over the answer, lands there, and never
comes back.  And there can be more than one low point, because $M_R$ or $M_T$ can fall and then rise again.  The lowest value tried
is not always next to the answer, and so if one does not lead to a match then the others must be tried too.

Start with the lowest value, or with the last one when |from_end| is true.  Stop at the first match.

A low point may be narrower than the distance between the values.  When nothing matches, put another value halfway
between each pair and repeat the search once.

@<Definition for |search_everywhere|@>=
#define MAX_TRIES 100

static double search_everywhere(double (*f)(double), double x_first[], int n, int from_end,
                                struct invert_type *r)
{
    double x_try[MAX_TRIES], tried[MAX_TRIES], x, distance, best_x;
    int done[MAX_TRIES];
    int i, round, evals, most = 0;

    for (i = 0; i < n; i++) {
        x_try[i] = x_first[i];
        tried[i] = (*f)(x_try[i]);
    }

    best_x = x_try[0];
    r->final_distance = HUGE_VAL;
    for (round = 0; round < 2 && r->final_distance > r->tolerance; round++) {
        if (round > 0)
            @<Add a value halfway between each pair@>@;
        for (i = 0; i < n; i++)
            done[i] = FALSE;
        @<Look near each low value until one matches@>@;
    }

    r->AD_iterations = n + most;
    return best_x;
}

@ Work backwards so that no value is overwritten before it is moved.

@<Add a value halfway between each pair@>=
{
    for (i = n - 1; i > 0; i--) {
        x_try[2 * i] = x_try[i];
        tried[2 * i] = tried[i];
    }
    n = 2 * n - 1;
    for (i = 1; i < n; i += 2) {
        x_try[i] = 0.5 * (x_try[i - 1] + x_try[i + 1]);
        tried[i] = (*f)(x_try[i]);
    }
}

@ @<Look near each low value until one matches@>=
while (r->final_distance > r->tolerance) {
    int k = -1;

    for (i = 0; i < n; i++) {
        if (done[i] || (i > 0 && tried[i] >= tried[i - 1]) || (i < n - 1 && tried[i] > tried[i + 1]))
            continue;
        if (k < 0 || from_end || tried[i] < tried[k])
            k = i;
    }
    if (k < 0)
        break;
    done[k] = TRUE;

    distance = brent(x_try[(k > 0) ? k - 1 : k], x_try[k], x_try[(k < n - 1) ? k + 1 : k], f,
                     r->tolerance, &x, &evals);
    if (evals > most)
        most = evals;
    if (distance < r->final_distance) {
        r->final_distance = distance;
        best_x = x;
    }
}

@ |U_Find_Ba|, |U_Find_Bs|, and |U_Find_B| each vary one optical depth.
Try every factor of two between $2^{-20}$ and $2^{20}$.  The result is
the transformed optical depth; use |bcalc2b| to recover the real one.

@<Definition for |best_optical_depth|@>=
static double best_optical_depth(double (*f)(double), struct invert_type *r)
{
    double x_try[41];
    int i;

    for (i = 0; i <= 40; i++)
        x_try[i] = b2bcalc(pow(2.0, i - 20));

    return search_everywhere(f, x_try, 41, FALSE, r);
}

@*1 Searching along the anisotropy.
Four searches vary the anisotropy together with one other value: |a|, |b|, $\mu_a d$, or $\mu_s d$.
The simplex usually finds the answer, but there are two problems.  It can get stuck
where $g$ is close to $\pm1$.  And often two samples match the measurements exactly, one that scatters forward
and one that scatters backward.  Samples that scatter backward are rare, and yet the simplex finds whichever is closer
to its first guess.

There is a slower way that does not have these problems.  Choose an anisotropy and then find the other value from $M_T$ alone.
This is easy because the transmission always increases with |a|, and always decreases with the others.  Now only one
question is left: for which anisotropy does this sample also have the right $M_R$?  Start with strong forward scattering and work
towards backward scattering until the error in $M_R$ changes sign.  When one of the anisotropies that is tried happens to
be the answer, the sign of the error is only rounding.  So stop there without waiting for the sign to change.

This is done only when the simplex did not find a match, or found one that scatters backward.  In the second case stop at the
anisotropy that was found, and keep that answer if nothing else matches.

|other| is $\ln[a/(1-a)]$ when the albedo is unknown, and otherwise the logarithm of the unknown optical depth.

@<Definition for |match_along_g|@>=
static struct measure_type Along_m;
static struct invert_type Along_r;
static double Along_other, Along_mr, Along_mt, Along_distance;
static double Along_ends[2], Along_errors[2];

@<Calculate a sample along the anisotropy@>@;

static void match_along_g(struct measure_type m, struct invert_type *r)
{
    static double g_try[] = {0.99, 0.97, 0.93, 0.88, 0.8, 0.7, 0.6, 0.45, 0.3, 0.15, 0,
                             -0.15, -0.3, -0.45, -0.6, -0.75, -0.9, -0.97};
    double tried[18], error[18], others[18];
    struct invert_type best;
    int i, evals, matched, n = 18, lowest = 0;

    if (!(Measurements_Given(m) & GIVEN_M_R) || !(Measurements_Given(m) & GIVEN_M_T))
        return;
    matched = r->final_distance < r->tolerance;
    if (matched) {
        if (r->slab.g >= 0)
            return;
        while (g_try[n - 1] <= r->slab.g)
            n--;
    }

    best = *r;
    Along_m = m;
    Along_r = *r;
    Along_other = 0;
    for (i = 0; i < n; i++) {
        error[i] = error_in_mr(g_try[i]);
        tried[i] = Along_distance;
        others[i] = Along_other;
        if (tried[i] < tried[lowest])
            lowest = i;
        if (tried[i] < 1e-6 * r->tolerance) {
            @<Save this sample if it is better@>@;
            break;
        }
        if (i > 0 && error[i] != HUGE_VAL && error[i - 1] != HUGE_VAL
                  && (error[i] > 0) != (error[i - 1] > 0)) {
            Along_ends[0] = g_try[i - 1];
            Along_ends[1] = g_try[i];
            Along_errors[0] = error[i - 1];
            Along_errors[1] = error[i];
            distance_along_g(zbrent(known_error_in_mr, g_try[i - 1], g_try[i], 1e-7));
            @<Save this sample if it is better@>@;
            if (Along_distance < r->tolerance)
                break;
            distance_along_g(g_try[i]);
        }
    }

    if (i == n && !matched) {
        @<Look near the lowest error along the anisotropy@>@;
    }
    r->slab = best.slab;
    r->final_distance = best.final_distance;
    r->AD_iterations = best.AD_iterations;
}

@ An answer that matches is replaced only with another match.

@<Save this sample if it is better@>=
if (Along_distance < r->tolerance || Along_distance < best.final_distance) {
    best.slab = Along_r.slab;
    best.final_distance = Along_distance;
    best.AD_iterations = i + 1;
}

@ The error in $M_R$ may touch zero without changing sign.  It may also change sign where $M_T$ is barely
possible.  In a sphere $M_T$ can even rise a little as the scattering of a clear sample increases, because then the sphere collects more
light.  So start a new simplex at the best sample along the anisotropy.

@<Look near the lowest error along the anisotropy@>=
{
    double *x = dvector(1, 2);
    double *y = dvector(1, 3);
    double **p = dmatrix(1, 3, 1, 2);

    for (i = 1; i <= 3; i++) {
        p[i][1] = others[lowest] + ((i == 2) ? 0.1 : 0);
        p[i][2] = g2gcalc(g_try[lowest]) + ((i == 3) ? 0.1 : 0);
        x[1] = p[i][1];
        x[2] = p[i][2];
        y[i] = distance_near_g(x);
    }
    amoeba(p, y, 2, r->tolerance, distance_near_g, &evals, NULL, NULL);
    distance_near_g(p[best_node(y)]);
    i = n;
    @<Save this sample if it is better@>@;
    @<Free simplex data structures@>@;
}

@ The unknown value for the previous anisotropy is close to the one for this anisotropy.  Therefore look near it, and
double the width until $M_T$ is on both sides of the measured value.  If this never happens, then
the end that is closer is as good as it gets.

@<Calculate a sample along the anisotropy@>=
#define LARGEST_OTHER_A 30
#define LARGEST_OTHER_B 13.86

static double error_in_mt(double other)
{
    double optical_depth = bcalc2b(other);

    switch (Along_r.search) {
    case FIND_AG:
        Along_r.slab.a = (other < -25) ? 0 : (other > 25) ? 1 : acalc2a(other);
        break;
    case FIND_BG:
        Along_r.slab.b = optical_depth;
        break;
    case FIND_BaG:
        Along_r.slab.b = Scattering_Depth(Along_r, Along_r.slab.g);
        Along_r.slab.a = Along_r.slab.b / (optical_depth + Along_r.slab.b);
        Along_r.slab.b += optical_depth;
        break;
    default:
        Along_r.slab.b = optical_depth + Along_r.default_ba;
        Along_r.slab.a = optical_depth / Along_r.slab.b;
        break;
    }
    Along_other = other;
    Set_Calc_State(Along_m, Along_r);
    Calculate_Distance(&Along_mr, &Along_mt, &Along_distance);
    return Along_mt - Along_m.m_t;
}

static double distance_along_g(double g)
{
    double limit = (Along_r.search == FIND_AG) ? LARGEST_OTHER_A : LARGEST_OTHER_B;
    double width = 0.5;
    double middle = Along_other, lo, hi, f_lo, f_hi;

    Along_r.slab.g = g;
    while (1) {
        lo = (middle - width > -limit) ? middle - width : -limit;
        hi = (middle + width < limit) ? middle + width : limit;
        f_lo = error_in_mt(lo);
        f_hi = error_in_mt(hi);
        if ((f_lo > 0) != (f_hi > 0)) {
            error_in_mt(zbrent(error_in_mt, lo, hi, 1e-9));
            break;
        }
        if (lo == -limit && hi == limit) {
            if (fabs(f_lo) < fabs(f_hi))
                error_in_mt(lo);
            break;
        }
        width *= 4;
    }
    return Along_distance;
}

static double distance_near_g(double x[])
{
    double limit = (Along_r.search == FIND_AG) ? LARGEST_OTHER_A : LARGEST_OTHER_B;

    Along_r.slab.g = gcalc2g(x[2]);
    error_in_mt((x[1] > limit) ? limit : (x[1] < -limit) ? -limit : x[1]);
    return Along_distance;
}

static double error_in_mr(double g)
{
    distance_along_g(g);
    if (fabs(Along_mt - Along_m.m_t) > sqrt(Along_r.tolerance) * Along_m.m_t)
        return HUGE_VAL;
    return Along_mr - Along_m.m_r;
}

@ Rounding can change the sign of a tiny error when it is calculated again.  Therefore |zbrent| gets the errors at the ends
of the interval that were calculated before.

@<Calculate a sample along the anisotropy@>=
static double known_error_in_mr(double g)
{
    if (g == Along_ends[0])
        return Along_errors[0];
    if (g == Along_ends[1])
        return Along_errors[1];
    return error_in_mr(g);
}

@*1 Fixed Absorption and Anisotropy.
Typically, this routine is called when the absorption coefficient is
known, the anisotropy is known, and the physical thickness of the sample
is known.  This routine calculates the varies the scattering coefficient
until the measurements are matched.

This was written for Ted Moffitt to analyze some intralipid data.  We
wanted to know what the scattering coefficient of the Intralipid was and
made total transmission measurements through a sample with a fixed physical
thickness.  We did not make reflection measurements because the light source
diverged too much, and we could not make reflection measurements easily.

In retrospect, we could have made URU measurements by illuminating the wall
of the integrating sphere.  However, these diffuse type of measurements are
very difficult to make accurately.

This is tricky only because the value in |slab.b| is used to hold the
value of |ba| or $d \cdot \mu_a$ when the |Find_Bs_fn| is used.

@<Prototype for |U_Find_Bs|@>=
    void U_Find_Bs(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_Bs|@>=
@<Prototype for |U_Find_Bs|@>
{
    double bs;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_Bs()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_ba != UNINITIALIZED)
            fprintf(stderr,"  default_ba = %8.5f", r->default_ba);
        if (r->default_g != UNINITIALIZED)
            fprintf(stderr,"  default_g = %8.5f", r->default_g);
        fprintf(stderr,"\n");
    }

    if (m.m_t == 0 && (Measurements_Given(m) & GIVEN_M_T)) {
        r->slab.b = HUGE_VAL;
        U_Find_A(m, r);
        return;
    }

    r->slab.a = 0;
    r->slab.g = (r->default_g  == UNINITIALIZED) ? 0        : r->default_g;
    r->slab.b = (r->default_ba == UNINITIALIZED) ? HUGE_VAL : r->default_ba;

    Set_Calc_State(m,*r);

    bs = best_optical_depth(Find_Bs_fn, r);

    r->slab.a = bcalc2b(bs)/(bcalc2b(bs)+r->slab.b);
    r->slab.b = bcalc2b(bs) + r->slab.b;

    @<Put final values in result@>@;
}

@*1 Fixed Absorption and Scattering.
Typically, this routine is called when the scattering coefficient is
known, the anisotropy is known, and the physical thickness of the sample
is known.  This routine calculates the varies the absorption coefficient
until the measurements are matched.

This is tricky only because the value in |slab.b| is used to hold the
value of |bs| or $d \cdot \mu_s$ when the |Find_Ba_fn| is used.

@<Prototype for |U_Find_Ba|@>=
    void U_Find_Ba(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_Ba|@>=
@<Prototype for |U_Find_Ba|@>
{
    double ba;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_Bs()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_bs != UNINITIALIZED)
            fprintf(stderr,"  default_bs = %8.5f", r->default_bs);
        if (r->default_g != UNINITIALIZED)
            fprintf(stderr,"  default_g = %8.5f", r->default_g);
        fprintf(stderr,"\n");
    }

    r->slab.a = 0;
    r->slab.g = (r->default_g  == UNINITIALIZED) ? 0        : r->default_g;
    r->slab.b = (r->default_bs == UNINITIALIZED) ? HUGE_VAL : r->default_bs;

    if (m.m_t == 0 && (Measurements_Given(m) & GIVEN_M_T)) {
        r->slab.b = HUGE_VAL;
        U_Find_A(m, r);
        return;
    }

    Set_Calc_State(m,*r);

    ba = best_optical_depth(Find_Ba_fn, r);

    r->slab.a = (r->slab.b)/(bcalc2b(ba)+r->slab.b);
    r->slab.b = bcalc2b(ba) + r->slab.b;

    @<Put final values in result@>@;
}

@*1 Fixed Optical Depth and Anisotropy.
Typically, this routine is called when the optical thickness is assumed
infinite.  However, it may also be called when the optical thickness is
assumed to be fixed at a particular value.  Typically the only reasonable
situation for this to occur is when the diffuse transmission is non-zero
but the collimated transmission is zero.  If this is the case then there is
no information in the collimated transmission measurement and there
is no sense even using it because the slab is not infinitely thick.

Light that crosses a thick sample depends on how close the albedo is to one, and not on the albedo itself.  When $b=1000$ the values
that matter are $1-a<10^{-5}$.  This is why the values to try are evenly spaced
in $\ln[a/(1-a)]$, which is what |a2acalc| calculates.  The ends of the range are close enough to zero
and one to be rounded.

@<Prototype for |U_Find_A|@>=
    void U_Find_A(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_A|@>=
@<Prototype for |U_Find_A|@> {
    double x_try[] = {-30, -10, -5, -3, -1.5, 0, 1.5, 3, 5, 7, 9, 12, 15, 20, 30};
    double Rt, Tt, Rd, Ru, Td, Tu, x;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_A()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_b != UNINITIALIZED)
            fprintf(stderr,"  default_b = %8.5f", r->default_b);
        if (r->default_g != UNINITIALIZED)
            fprintf(stderr,"  default_g = %8.5f", r->default_g);
        fprintf(stderr,"\n");
    }

    Estimate_RT(m, *r, &Rt, &Tt, &Rd, &Ru, &Td, &Tu);

    r->slab.g = (r->default_g == UNINITIALIZED) ? 0        : r->default_g;
    r->slab.b = (r->default_b == UNINITIALIZED) ? HUGE_VAL : r->default_b;
    r->slab.a = 0.0;
    r->final_distance = 0.0;
    Set_Calc_State(m,*r);

    x = search_everywhere(Find_A_fn, x_try, sizeof(x_try) / sizeof(x_try[0]), FALSE, r);
    if (x < -25)
        r->slab.a = 0;
    else if (x > 25)
        r->slab.a = 1;
    else
        r->slab.a = acalc2a(x);

    @<Put final values in result@>@;
}

@*1 Fixed Optical Depth and Albedo.
There can be two answers because strong backscattering can transmit as much as forward scattering does.  Samples
that mostly scatter backwards are rare, so start with the largest anisotropy and stop at the first match.

@<Prototype for |U_Find_G|@>=
    void U_Find_G(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_G|@>=
@<Prototype for |U_Find_G|@> {
    double Rt, Tt, Rd, Ru, Td, Tu;
    double g_try[] = {-MAX_ABS_G, -0.99, -0.97, -0.93, -0.9, -0.8, -0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1,
                      0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.93, 0.97, 0.99, MAX_ABS_G};
    int i, holding, n = sizeof(g_try) / sizeof(g_try[0]);

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_G()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_a != UNINITIALIZED)
            fprintf(stderr,"  default_a = %8.5f", r->default_a);
        if (r->default_b != UNINITIALIZED)
            fprintf(stderr,"  default_b = %8.5f", r->default_b);
        fprintf(stderr,"\n");
    }

    Estimate_RT(m, *r, &Rt, &Tt, &Rd, &Ru, &Td, &Tu);

    r->slab.a = (r->default_a == UNINITIALIZED) ? 0.5      : r->default_a;
    if (r->default_b != UNINITIALIZED)
        r->slab.b = r->default_b;
    else if (m.m_u > 0)
        r->slab.b = What_Is_B(r->slab, m.m_u);
    else
        r->slab.b = HUGE_VAL;
        
    r->slab.g = 0.0;
    r->final_distance = 0.0;
    holding = Hold_Musp(r, r->slab.g);
    @<Limit |g| when |b| and the reduced scattering are known@>@;
    Set_Calc_State(m,*r);

    for (i = 0; i < n; i++)
        g_try[i] = g2gcalc(g_try[i]);

    r->slab.g = gcalc2g(search_everywhere(Find_G_fn, g_try, n, TRUE, r));
    if (holding)
        Hold_Musp(r, r->slab.g);
    Set_Calc_State(m,*r);

    @<Put final values in result@>@;
}

@ When only $\mu_s'$ and |b| are known, there cannot be more scattering than |b|.  Therefore $\mu_s'd/(1-g)\le b$ and
this gives the largest possible anisotropy.

@<Limit |g| when |b| and the reduced scattering are known@>=
    if (holding && r->default_b != UNINITIALIZED) {
        double g_max = (r->default_b > 0) ? 1 - r->default_bsp / r->default_b : 0;

        if (g_max > MAX_ABS_G)
            g_max = MAX_ABS_G;
        if (g_max < -0.99)
            g_max = -0.99;
        while (n > 2 && g_try[n - 2] >= g_max)
            n--;
        g_try[n - 1] = g_max;
    }


@*1 Fixed Anisotropy and Albedo.
This routine can be called in three different situations: (1) the albedo is
zero, (2) the albedo is one, or (3) the albedo is fixed at a default value.
I calculate the individual reflections and transmissions to establish
which of these cases we happen to have.

@<Prototype for |U_Find_B|@>=
    void U_Find_B(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_B|@>=
@<Prototype for |U_Find_B|@> {
    double Rt, Tt, Rd, Ru, Td, Tu;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_B()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_a != UNINITIALIZED)
            fprintf(stderr,"  default_a = %8.5f", r->default_a);
        if (r->default_g != UNINITIALIZED)
            fprintf(stderr,"  default_g = %8.5f", r->default_g);
        fprintf(stderr,"\n");
    }

    Estimate_RT(m, *r, &Rt, &Tt, &Rd, &Ru, &Td, &Tu);

    r->slab.g = (r->default_g == UNINITIALIZED) ? 0 : r->default_g;
    r->slab.a = (r->default_a == UNINITIALIZED) ? 0 : r->default_a;
    r->slab.b = 0.5;
    r->final_distance = 0.0;
    Set_Calc_State(m,*r);

    @<Iteratively solve for |b|@>@;

    @<Put final values in result@>@;
}

@ @<Iteratively solve for |b|@>=
{
    r->slab.b = bcalc2b(best_optical_depth(Find_B_fn, r));
    Set_Calc_State(m,*r);
}


@*1 Nothing to find.
The constraints and the unscattered transmission can determine |a|, |b|, and |g|
completely.  Then the only question is how well they match the other measurements.

@<Prototype for |U_Find_Nothing|@>=
    void U_Find_Nothing(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_Nothing|@>=
@<Prototype for |U_Find_Nothing|@>
{
    double m_r, m_t;

    if (Debug(DEBUG_SEARCH))
        fprintf(stderr,"SEARCH: Using U_Find_Nothing(), a = %8.5f b = %8.5f g = %8.5f\n",
                r->default_a, r->default_b, r->default_g);

    r->slab.a = r->default_a;
    r->slab.b = r->default_b;
    r->slab.g = r->default_g;
    Set_Calc_State(m, *r);
    Calculate_Distance(&m_r, &m_t, &(r->final_distance));
    r->AD_iterations = 1;

    @<Put final values in result@>@;
}

@*1 Fixed Optical Depth.

We can get here a couple of different ways.

First there can be three real measurements, i.e., $t_c$ is not zero,
in this case we want to fix $b$ based on the $t_c$ measurement.

Second, we can get here if a default value for $b$ has been set.

Otherwise, we really should not be here.  Just set $b=1$ and calculate
away.


@<Prototype for |U_Find_AG|@>=
    void U_Find_AG(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_AG|@>=
@<Prototype for |U_Find_AG|@>
{
    @<Allocate local simplex variables@>@;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_AG()");
        fprintf(stderr," mu=%4.2f, ",r->slab.cos_angle);
        if (r->default_b != UNINITIALIZED)
            fprintf(stderr," b = %6.3f (known)", r->default_b);
        else if (m.m_u > 0)
            fprintf(stderr," b= %6.3f  (M_U)", What_Is_B(r->slab, m.m_u));
        else
            fprintf(stderr," b = %6.3f (default)", 1.0);
        fprintf(stderr,"\n");
    }

    if (r->default_b != UNINITIALIZED)
        r->slab.b = r->default_b;
    else if (m.m_u > 0)
        r->slab.b = What_Is_B(r->slab, m.m_u);
    else
        r->slab.b = 1;

    Set_Calc_State(m, *r);
    @<Get the AGrid initial |a|, |b|, and |g|@>@;
    @<Initialize the nodes of the |a| and |g| simplex@>@;
    @<Evaluate the |a| and |g| simplex at the nodes@>@;
    {
    double lo[3], hi[3];
    lo[1] = 0.0;   hi[1] = 1.0;
    lo[2] = -MAX_ABS_G; hi[2] = MAX_ABS_G;
    search_with_restarts(p, y, r->tolerance, Find_AG_fn, &r->AD_iterations, lo, hi);
    }
    @<Choose the best node of the |a| and |g| simplex@>@;
    match_along_g(m, r);
    @<Free simplex data structures@>@;

    @<Put final values in result@>@;
}

@ @<Initialize the nodes of the |a| and |g| simplex@>=
    {
    int k,kk;
    double a0 = scipy_bounded_initial_vertex(guess[0].a, 0.0, 1.0);
    double g0 = scipy_bounded_initial_vertex(guess[0].g, -MAX_ABS_G, MAX_ABS_G);

    p[1][1] = scipy_bounded_initial_vertex(a0, 0.0, 1.0);
    p[1][2] = scipy_bounded_initial_vertex(g0, -MAX_ABS_G, MAX_ABS_G);

    {
    double a_step = (r->mc_simplex_a_step > 0.0) ? r->mc_simplex_a_step
                                                  : (a0 != 0.0 ? 0.05 * a0 : 0.00025);
    double g_step = (r->mc_simplex_g_step > 0.0) ? r->mc_simplex_g_step
                                                  : (g0 != 0.0 ? 0.05 * g0 : 0.00025);
    p[2][1] = scipy_bounded_initial_vertex(a0 + a_step, 0.0, 1.0);
    p[2][2] = scipy_bounded_initial_vertex(g0, -MAX_ABS_G, MAX_ABS_G);
    p[3][1] = scipy_bounded_initial_vertex(a0, 0.0, 1.0);
    p[3][2] = scipy_bounded_initial_vertex(g0 + g_step, -MAX_ABS_G, MAX_ABS_G);
    }

    for (k=1;k<7;k++) {
        if (guess[0].a != guess[k].a)
            break;
    }
    for (kk=1;kk<7;kk++) {
        if (kk == k)
            continue;
        if (guess[0].g != guess[kk].g || guess[k].g != guess[kk].g)
            break;
    }

    if (Debug(DEBUG_BEST_GUESS)) {
        fprintf(stderr, "-----------------------------------------------------\n");
        fprintf(stderr, "BEST: <1> ");
        fprintf(stderr, "%10.5f ", guess[0].a);
        fprintf(stderr, "%10.5f ", guess[0].b);
        fprintf(stderr, "%10.5f ", guess[0].g);
        fprintf(stderr, "%10.5f\n", guess[0].distance);
        fprintf(stderr, "BEST: <2> (physical simplex, a+step)\n");
        fprintf(stderr, "BEST: <3> (physical simplex, g+step)\n");
        fprintf(stderr, "\n");
    }
}

@ @<Evaluate the |a| and |g| simplex at the nodes@>=

  for (i = 1; i <= 3; i++) {
      x[1] = p[i][1];
      x[2] = p[i][2];
      y[i] = Find_AG_fn(x);
  }


@ Here we find the node of the simplex that gave the best
result and save that one.  At the same time we save the whole
simplex for later use if needed.

@<Choose the best node of the |a| and |g| simplex@>=
    r->final_distance=10;
    for(i=1;i<=3;i++) {
        if (y[i] < r->final_distance) {
            r->slab.a = p[i][1];
            r->slab.g = p[i][2];
            r->final_distance = y[i];
        }
    }


@*1 Fixed Albedo.
Here the optical depth and the anisotropy are varied (for a fixed
albedo).

@<Prototype for |U_Find_BG|@>=
    void U_Find_BG(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_BG|@>=
@<Prototype for |U_Find_BG|@>
{
    @<Allocate local simplex variables@>@;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_BG()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_a != UNINITIALIZED)
            fprintf(stderr,"  default_a = %8.5f", r->default_a);
        fprintf(stderr,"\n");
    }

    r->slab.a = (r->default_a == UNINITIALIZED) ? 0 : r->default_a;
    Set_Calc_State(m, *r);

    @<Get the AGrid initial |a|, |b|, and |g|@>@;
    @<Initialize the nodes of the |b| and |g| simplex@>@;
    @<Evaluate the \\{bg} simplex at the nodes@>@;
    {
    double lo[3], hi[3];
    lo[1] = 0.0;    hi[1] = 1e10;
    lo[2] = -MAX_ABS_G; hi[2] = MAX_ABS_G;
    search_with_restarts(p, y, r->tolerance, Find_BG_fn, &r->AD_iterations, lo, hi);
    }
    @<Choose the best node of the |b| and |g| simplex@>@;
    match_along_g(m, r);

    @<Free simplex data structures@>@;
    @<Put final values in result@>@;
}

@ A very simple start for variation of |b| and |g|.  This should
work fine for the cases in which the absorption or scattering
are fixed.

@ @<Initialize the nodes of the |b| and |g| simplex@>=
    {
    int k,kk;
    double b0 = scipy_bounded_initial_vertex((guess[0].b < 1e8) ? guess[0].b : 1.0, 0.0, 1e10);
    double g0 = scipy_bounded_initial_vertex(guess[0].g, -MAX_ABS_G, MAX_ABS_G);

    p[1][1] = scipy_bounded_initial_vertex(b0, 0.0, 1e10);
    p[1][2] = scipy_bounded_initial_vertex(g0, -MAX_ABS_G, MAX_ABS_G);

    {
    double b_step = (r->mc_simplex_b_step > 0.0) ? r->mc_simplex_b_step
                                                  : (b0 != 0.0 ? 0.05 * b0 : 0.00025);
    double g_step = (r->mc_simplex_g_step > 0.0) ? r->mc_simplex_g_step
                                                  : (g0 != 0.0 ? 0.05 * g0 : 0.00025);
    p[2][1] = scipy_bounded_initial_vertex(b0 + b_step, 0.0, 1e10);
    p[2][2] = scipy_bounded_initial_vertex(g0, -MAX_ABS_G, MAX_ABS_G);
    p[3][1] = scipy_bounded_initial_vertex(b0, 0.0, 1e10);
    p[3][2] = scipy_bounded_initial_vertex(g0 + g_step, -MAX_ABS_G, MAX_ABS_G);
    }

    for (k=1;k<7;k++) {
        if (guess[0].b != guess[k].b)
            break;
    }
    for (kk=1;kk<7;kk++) {
        if (kk == k)
            continue;
        if (guess[0].g != guess[kk].g || guess[k].g != guess[kk].g)
            break;
    }

    if (Debug(DEBUG_BEST_GUESS)) {
        fprintf(stderr, "-----------------------------------------------------\n");
        fprintf(stderr, "BEST: <1> ");
        fprintf(stderr, "%10.5f ", guess[0].a);
        fprintf(stderr, "%10.5f ", guess[0].b);
        fprintf(stderr, "%10.5f ", guess[0].g);
        fprintf(stderr, "%10.5f\n", guess[0].distance);
        fprintf(stderr, "BEST: <2> (physical simplex, b+step)\n");
        fprintf(stderr, "BEST: <3> (physical simplex, g+step)\n");
        fprintf(stderr, "\n");
    }
}

@ @<Evaluate the \\{bg} simplex at the nodes@>=

  for (i = 1; i <= 3; i++) {
      x[1] = p[i][1];
      x[2] = p[i][2];
      y[i] = Find_BG_fn(x);
  }

@ Here we find the node of the simplex that gave the best
result and save that one.  At the same time we save the whole
simplex for later use if needed.

@<Choose the best node of the |b| and |g| simplex@>=
    r->final_distance=10;
    for(i=1;i<=3;i++) {
        if (y[i] < r->final_distance) {
            r->slab.b = p[i][1];
            r->slab.g = p[i][2];
            r->final_distance = y[i];
        }
    }

@*1 Fixed Scattering.
Here I assume that a constant $b_s$,
$$
b_s = \mu_s d
$$
where $d$ is the physical thickness of the sample and $\mu_s$ is
of course the absorption coefficient.  This is just like
|U_Find_BG| except that $b_a=\mu_a d$ is varied instead of
$b$.

@<Prototype for |U_Find_BaG|@>=
    void U_Find_BaG(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_BaG|@>=
@<Prototype for |U_Find_BaG|@>
{
    @<Allocate local simplex variables@>@;

    if (r->default_bs == UNINITIALIZED && r->default_bsp != UNINITIALIZED) {
        @<Find |ba| and |g| when only the reduced scattering is known@>@;
        match_along_g(m, r);
        @<Free simplex data structures@>@;
        @<Put final values in result@>@;
        return;
    }

    Set_Calc_State(m, *r);
    @<Get the AGrid initial |a|, |b|, and |g|@>@;
    @<Initialize the nodes of the |ba| and |g| simplex@>@;
    @<Evaluate the \\{BaG} simplex at the nodes@>@;
    amoeba(p, y, 2, r->tolerance, Find_BaG_fn, &r->AD_iterations, NULL, NULL);
    @<Choose the best node of the |ba| and |g| simplex@>@;
    match_along_g(m, r);

    @<Free simplex data structures@>@;
    @<Put final values in result@>@;
}

@ When $\mu_s'$ is held constant, reflection and transmission depend only weakly on the
anisotropy and often two samples match the measurements exactly, one that scatters forward and one that
scatters backward.  Samples that scatter backward are rare, so look first for one that scatters
forward.

@<Find |ba| and |g| when only the reduced scattering is known@>=
{
    static double ba_try[] = {0.001, 0.01, 0.1, 0.3, 1, 3, 10, 30, 100};
    static double g_try[2][4] = {{0, 0.3, 0.6, 0.9}, {-0.3, -0.6, -0.9, -0.97}};
    double best_distance = HUGE_VAL, best_a = 0, best_b = 0, best_g = 0;
    int pass, j, k, most = 0;

    Set_Calc_State(m, *r);
    for (pass = 0; pass < 2 && best_distance > r->tolerance; pass++) {
        double start_ba = 1, start_g = 0, start_distance = HUGE_VAL;

        for (j = 0; j < 9; j++) {
            for (k = 0; k < 4; k++) {
                double distance;
                x[1] = b2bcalc(ba_try[j]);
                x[2] = g2gcalc(g_try[pass][k]);
                distance = Find_BaG_fn(x);
                if (distance < start_distance) {
                    start_distance = distance;
                    start_ba = ba_try[j];
                    start_g = g_try[pass][k];
                }
            }
        }

        p[1][1] = b2bcalc(start_ba);
        p[2][1] = b2bcalc(1.5 * start_ba);
        p[3][1] = p[1][1];
        p[1][2] = g2gcalc(start_g);
        p[2][2] = p[1][2];
        p[3][2] = g2gcalc(0.9 * start_g + 0.05);
        @<Evaluate the \\{BaG} simplex at the nodes@>@;
        amoeba(p, y, 2, r->tolerance, Find_BaG_fn, &r->AD_iterations, NULL, NULL);
        @<Choose the best node of the |ba| and |g| simplex@>@;

        if (r->AD_iterations > most)
            most = r->AD_iterations;
        if (r->final_distance < best_distance) {
            best_distance = r->final_distance;
            best_a = r->slab.a;
            best_b = r->slab.b;
            best_g = r->slab.g;
        }
    }
    r->AD_iterations = most;
    r->final_distance = best_distance;
    r->slab.a = best_a;
    r->slab.b = best_b;
    r->slab.g = best_g;
}

@ @<Initialize the nodes of the |ba| and |g| simplex@>=

    {
    double bs = Scattering_Depth(*r, guess[0].g);

    if (guess[0].b > bs) {
        p[1][1] = b2bcalc(guess[0].b - bs);
        p[2][1] = b2bcalc(2 * (guess[0].b - bs));
        p[3][1] = p[1][1];
    } else {
        p[1][1] = b2bcalc(0.0001);
        p[2][1] = b2bcalc(0.001);
        p[3][1] = p[1][1];
    }
    }

    p[1][2] = g2gcalc(guess[0].g);
    p[2][2] = p[1][2];
    p[3][2] = g2gcalc(0.9*guess[0].g+0.05);

@ @<Evaluate the \\{BaG} simplex at the nodes@>=

  for (i = 1; i <= 3; i++) {
      x[1] = p[i][1];
      x[2] = p[i][2];
      y[i] = Find_BaG_fn(x);
  }

@ Here we find the node of the simplex that gave the best
result and save that one.  At the same time we save the whole
simplex for later use if needed.

@<Choose the best node of the |ba| and |g| simplex@>=
    r->final_distance=10;
    for(i=1;i<=3;i++) {
        if (y[i] < r->final_distance) {
            double bs;

            r->slab.g = gcalc2g(p[i][2]);
            bs = Scattering_Depth(*r, r->slab.g);
            r->slab.b = bcalc2b(p[i][1]) + bs;
            r->slab.a = bs/r->slab.b;
            r->final_distance = y[i];
        }
    }

@*1 Fixed Absorption.
Here I assume that we have a constant $b_a$,
$$
b_a = \mu_a d
$$
where $d$ is the physical thickness of the sample and $\mu_a$ is
of course the absorption coefficient.  This is just like
|U_Find_BG| except that $b_s=\mu_s d$ is varied instead of
$b$.

@<Prototype for |U_Find_BsG|@>=
    void U_Find_BsG(struct measure_type m, struct invert_type *r)

@ @<Definition for |U_Find_BsG|@>=
@<Prototype for |U_Find_BsG|@>
{
    @<Allocate local simplex variables@>@;

    if (Debug(DEBUG_SEARCH)) {
        fprintf(stderr,"SEARCH: Using U_Find_BsG()");
        fprintf(stderr," (mu=%6.4f)",r->slab.cos_angle);
        if (r->default_ba != UNINITIALIZED)
            fprintf(stderr,"  default_ba = %8.5f", r->default_ba);
        fprintf(stderr,"\n");
    }

    Set_Calc_State(m, *r);
    @<Get the AGrid initial |a|, |b|, and |g|@>@;
    @<Initialize the nodes of the |bs| and |g| simplex@>@;
    @<Evaluate the \\{BsG} simplex at the nodes@>@;
    amoeba(p, y, 2, r->tolerance, Find_BsG_fn, &r->AD_iterations, NULL, NULL);
    @<Choose the best node of the |bs| and |g| simplex@>@;
    match_along_g(m, r);

    @<Free simplex data structures@>@;
    @<Put final values in result@>@;
}

@ @<Initialize the nodes of the |bs| and |g| simplex@>=

    if (guess[0].b > r->default_ba) {
        p[1][1] = b2bcalc(guess[0].b - r->default_ba);
        p[2][1] = b2bcalc(2 * (guess[0].b - r->default_ba));
        p[3][1] = p[1][1];
    } else {
        p[1][1] = b2bcalc(0.0001);
        p[2][1] = b2bcalc(0.001);
        p[3][1] = p[1][1];
    }

    p[1][2] = g2gcalc(guess[0].g);
    p[2][2] = p[1][2];
    p[3][2] = g2gcalc(0.9*guess[0].g+0.05);


@ @<Evaluate the \\{BsG} simplex at the nodes@>=

  for (i = 1; i <= 3; i++) {
      x[1] = p[i][1];
      x[2] = p[i][2];
      y[i] = Find_BsG_fn(x);
  }

@ @<Choose the best node of the |bs| and |g| simplex@>=
    r->final_distance=10;
    for(i=1;i<=3;i++) {
        if (y[i] < r->final_distance) {
            r->slab.b = bcalc2b(p[i][1]) + r->default_ba;
            r->slab.a = 1-r->default_ba/r->slab.b;
            r->slab.g = gcalc2g(p[i][2]);
            r->final_distance = y[i];
        }
    }

@*1 AGrid initial guess.

Use the adaptive quadtree grid warm-start for |FIND_AB|, |FIND_AG|,
|FIND_BG|, |FIND_BaG|, and |FIND_BsG|.
The previous result |guess[0]| is always kept as a candidate; the AGrid
contributes up to |NUMBER_OF_GUESSES-1| additional sorted entries.

@<Get the AGrid initial |a|, |b|, and |g|@>=
{
    int n_agrid;
    int k;
    size_t count;

    abg_distance(r->slab.a, r->slab.b, r->slab.g, &(guess[0]));

    if (r->MC_iterations > 0) {
        for (k = 1; k < NUMBER_OF_GUESSES; k++)
            guess[k] = guess[0];
        count = 1;
    } else {
        if (!AGrid_Valid(m, *r)) AGrid_Build(m, *r);

        n_agrid = AGrid_Fill_Guesses(m.m_r, m.m_t,
                                     guess + 1, NUMBER_OF_GUESSES - 1);
        count = (size_t)(1 + n_agrid);
        qsort((void *) guess, count, sizeof(guess_type), compare_guesses);
    }

    if (Debug(DEBUG_BEST_GUESS)) {
        fprintf(stderr, "BEST: AGRID + PREV GUESSES\n");
        fprintf(stderr, "BEST:  k      albedo          b          g   distance\n");
        for (k = 0; k < (int)count && k < 7; k++) {
            fprintf(stderr, "BEST:%3d  ", k);
            fprintf(stderr, "%10.5f ", guess[k].a);
            fprintf(stderr, "%10.5f ", guess[k].b);
            fprintf(stderr, "%10.5f ", guess[k].g);
            fprintf(stderr, "%10.5f\n", guess[k].distance);
        }
    }
}
