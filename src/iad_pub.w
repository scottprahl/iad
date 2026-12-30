@** IAD Public.

This contains the routine |Inverse_RT| that should generally be
the basic entry point into this whole mess.  Call this routine with
the proper values and true happiness is bound to be yours.

Altered accuracy of the
standard method of root finding from 0.001 to 0.00001.
Note, it really doesn't help to change the method from
|ABSOLUTE| to |RELATIVE|, but I did anyway.  (3/3/95)

@(iad_pub.c@>=
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "util_alloc.h"
#include "ad_globl.h"
#include "ad_frsnl.h"
#include "iad_type.h"
#include "iad_util.h"
#include "iad_calc.h"
#include "iad_find.h"
#include "iad_pub.h"
#include "iad_io.h"
#include "stdlib.h"
#include "mc_lost.h"

    @<Sizes of the structures@>@;
    @<Definition for |determine_search|@>@;
    @<Definition for |everything_matches|@>@;
    @<Definition for |find_properties|@>@;
    @<Definition for |Inverse_RT|@>@;
    @<Definition for |Correct_For_Lost_Light|@>@;
    @<Definition for |Estimate_Errors|@>@;
    @<Definition for |exceeds|@>@;
    @<Definition for |measure_OK|@>@;
    @<Definition for |Initialize_Result|@>@;
    @<Definition for |Initialize_Measure|@>@;
    @<Definition for |ez_Inverse_RT|@>@;
    @<Definition for |Calculate_MR_MT|@>@;
    @<Definition for |Calculate_Minimum_MR|@>@;


@ All the information that needs to be written to
the header file \.{iad\_pub.h}.  This eliminates the need to maintain a set of
header files as well.

@(iad_pub.h@>=
    @<Prototype for |Inverse_RT|@>;
    @<Prototype for |Correct_For_Lost_Light|@>;
    @<Prototype for |Estimate_Errors|@>;
    @<Prototype for |measure_OK|@>;
    @<Prototype for |determine_search|@>;
    @<Prototype for |Initialize_Result|@>;
    @<Prototype for |ez_Inverse_RT|@>;
    @<Prototype for |Initialize_Measure|@>;
    @<Prototype for |Calculate_MR_MT|@>;
    @<Prototype for |Calculate_Minimum_MR|@>;


@ A program in another language that uses \.{libiad} needs its own copy of these structures.  If the
two do not match then the results are wrong, and nothing says so.  These sizes let such
a program check.

@<Sizes of the structures@>=
    int Struct_Sizes[4] = {
        sizeof(struct AD_slab_type),
        sizeof(struct AD_method_type),
        sizeof(struct measure_type),
        sizeof(struct invert_type)
    };

@ Here is the header file needed to access one interesting routine in the
\.{libiad.so} library.

@(lib_iad.h@>=
    @<Prototype for |ez_Inverse_RT|@>;

@*1 Inverse RT.
|Inverse_RT| is the main function in this whole package.
You pass the variable |m| containing
your experimentally measured values to the function
|Inverse_RT|.  It hopefully returns the optical properties in |r|
that are appropriate for your experiment.

@<Prototype for |Inverse_RT|@>=
    void Inverse_RT(struct measure_type m, struct invert_type *r)

@ The search is chosen here unless the caller asked for a particular one.  The constraints are
combined to choose the search, and then the original ones are put back
so that this can be called again, as it is when correcting for lost light.

@<Definition for |Inverse_RT|@>=
    @<Prototype for |Inverse_RT|@>
{
    struct invert_type asked = *r;
    int request_error = IAD_NO_ERROR;

    if (r->search == FIND_AUTO || r->auto_search) {
        r->auto_search = TRUE;
        request_error = determine_search(m, r);
    }

    if (r->search == FIND_B_WITH_NO_ABSORPTION) {
        r->default_a = 1;
        r->search = FIND_B;
    }

    if (r->search == FIND_B_WITH_NO_SCATTERING) {
        r->default_a = 0;
        r->search = FIND_B;
    }

    if (request_error == IAD_NO_ERROR)
        find_properties(m, r);
    else {
        r->found = FALSE;
        r->error = measure_OK(m, *r);
        if (r->error == IAD_NO_ERROR)
            r->error = request_error;
    }

    r->default_a = asked.default_a;
    r->default_b = asked.default_b;
    r->default_g = asked.default_g;
    r->default_ba = asked.default_ba;
    r->default_bs = asked.default_bs;

    if (r->auto_search && r->found && !everything_matches(m, *r, asked))
        r->found = FALSE;
}

@ @<Definition for |find_properties|@>=
static void find_properties(struct measure_type m, struct invert_type *r)
{
    @<Exit with bad input data@>@;

    @<Find the optical properties@>@;

    if (r->error != IAD_TOO_MANY_ITERATIONS)
        r->error = IAD_NO_ERROR;

    @<Print basic sphere and MC effects@>@;
}

@ The measurements were checked before the search, so |r->error| is |IAD_NO_ERROR| or, if the search
hit the iteration limit, |IAD_TOO_MANY_ITERATIONS|.
A search that stops early without a match is labeled |IAD_SEARCH_STALLED|
by the caller, since only the caller knows whether the Monte Carlo
lost-light loop was involved.

@ There is no sense going to all the trouble to try a multivariable
minimization if the input data is bogus.  So I wrote a
single routine |measure_OK| to do just this.

@<Exit with bad input data@>=
    r->error=measure_OK(m, *r);

    if (r->method.quad_pts<4)
        r->error = IAD_QUAD_PTS_NOT_VALID;

    if (r->error != IAD_NO_ERROR)
        return;

@ Now I fob the real work off to the unconstrained minimization
routines.  Ultimately, I would like to replace all these by constrained
minimization routines.  Actually, the first five already are constrained.
The real work will be improving the last five because these are 2-D
minimization routines.

@<Find the optical properties@>=

if (Debug(DEBUG_ITERATIONS)) {
    fprintf(stderr, "---------------- Beginning New Search -----------------\n");
    fprintf(stderr, "          ");
    fprintf(stderr, "      a         b          g   |");
    fprintf(stderr, "     M_R        calc   |");
    fprintf(stderr, "     M_T        calc   |");
    if (r->metric == L2_SCALED)
        fprintf(stderr, " scaled L2 distance\n");
    else if (r->metric == RELATIVE)
        fprintf(stderr, " relative distance\n");
    else
        fprintf(stderr, " absolute distance\n");
}

switch (r->search){
    case FIND_A:  U_Find_A(m,r);
                  break;
    case FIND_B:  U_Find_B(m,r);
                  break;
    case FIND_G:  U_Find_G(m,r);
                  break;
    case FIND_Ba: U_Find_Ba(m,r);
                  break;
    case FIND_Bs: U_Find_Bs(m,r);
                  break;

    case FIND_AB: U_Find_AB(m,r);
                  break;
    case FIND_AG: U_Find_AG(m,r);
                  break;
    case FIND_BG: U_Find_BG(m,r);
                  break;
    case FIND_BsG: U_Find_BsG(m,r);
                  break;
    case FIND_BaG: U_Find_BaG(m,r);
                  break;
    case FIND_NOTHING: U_Find_Nothing(m,r);
                  break;
}

if (Debug(DEBUG_ITERATIONS))
    fprintf(stderr, "Final amoeba/brent result after %d iterations\n", r->AD_iterations);

if (r->AD_iterations>=IAD_MAX_ITERATIONS) {
    r->error=IAD_TOO_MANY_ITERATIONS;
    r->found=FALSE;
}

if (!r->found && r->final_distance < r->tolerance) {
    r->error = IAD_NO_ERROR;
    r->found = TRUE;
}

@ The boundary clamp, for example |a=1| pure scattering, may have set a
valid |final_distance| even after the amoeba hit its iteration limit.

@ This is to support \.{-x 1}.

@<Print basic sphere and MC effects@>=
if (Debug(DEBUG_A_LITTLE)) {
    double M_R, M_T, mua, mus, musp;
    Calculate_Mua_Musp(m, *r, &mus, &musp, &mua);

    fprintf(stderr, "AD iterations= %3d   MC iterations=%3d", r->AD_iterations, r->MC_iterations);
    fprintf(stderr, "            a=%6.4f, b=%.4f, g=%.4f,", r->slab.a, r->slab.b, r->slab.g);
    fprintf(stderr, " mu_a=%6.4f, mu_s=%6.4f, mus'=%6.4f\n", mua, mus, musp);

    fprintf(stderr, "    M_R loss           %8.5f  M_T loss           %8.5f", m.lost_r.direct, m.lost_t.direct);
    if (r->MC_iterations == 0)
        fprintf(stderr, " (none yet)\n");
    else
        fprintf(stderr, "\n");

    Calculate_MR_MT(m, *r, MC_NONE, FALSE, &M_R, &M_T);
    fprintf(stderr, "    M_R no corrections %8.5f  M_T no corrections %8.5f\n", M_R, M_T);

    Calculate_MR_MT(m, *r, MC_NONE, TRUE, &M_R, &M_T);
    fprintf(stderr, "    M_R + sphere       %8.5f  M_T + sphere       %8.5f\n", M_R, M_T);

    Calculate_MR_MT(m, *r, MC_USE_EXISTING, FALSE, &M_R, &M_T);
    fprintf(stderr, "    M_R + mc           %8.5f  M_T + mc           %8.5f\n", M_R, M_T);

    Calculate_MR_MT(m, *r, MC_USE_EXISTING, TRUE, &M_R, &M_T);
    fprintf(stderr, "    M_R + sphere + mc  %8.5f  M_T + sphere + mc  %8.5f\n", M_R, M_T);

    fprintf(stderr, "    M_R measured       %8.5f  M_T measured       %8.5f", m.m_r, m.m_t);
    fprintf(stderr, "\n");

    fprintf(stderr, "Final distance %8.5f\n\n", r->final_distance);
}


@*1 Monte Carlo light loss.
Use Monte Carlo to figure out how much light leaks out.  We use
the sphere corrected values as the starting values and only try
Monte Carlo when spheres are used and the first inverse calculation
converged without error.  The sphere parameters must be known because
otherwise the beam size and the port size are unknown.

The first Monte Carlo re-inversion uses small fixed hot-start simplex steps:
|a| changes by $10^{-3}$, |b| changes by one percent of the current value
(but at least $10^{-2}$), and |g| changes by $10^{-3}$.  Later iterations
adapt those steps from the last physical change, clamped between a small
floor and the same fixed defaults.

If a Monte Carlo re-inversion fails, preserve its specific error code when
one exists.  Fall back to |IAD_MC_DID_NOT_CONVERGE| only when the inverse
routine did not leave a more informative reason.

|MC_Update_Lost| moves the losses and returns how far they were from what the
simulation gives.  The loop ends when that is less than |MC_LOST_TOLERANCE| and the
coefficients no longer change.  Few photons are used while the losses are far
off and more as they settle, but never fewer than in the pass before.

A large step may overshoot so that nothing fits the measurements.  When that
happens go back to the last fit that worked, and continue with small steps.  Only a
failure with small steps counts.

When more is known than needed the values often disagree until the lost light
is included.  In that case the first fit does not have to work, and neither do the later ones.  Only the
last one matters.

|Inverse_RT| must be called first.  |progress| is called before the first pass and after each one, unless it is |NULL|.
Nothing is done if there are no spheres, or if the first search failed.  The result is |TRUE| if the lost light was
still changing when |max_iterations| was reached.

@<Prototype for |Correct_For_Lost_Light|@>=
    int Correct_For_Lost_Light(struct measure_type *measure, struct invert_type *result, long n_photons,
                               int max_iterations, void (*progress)(struct measure_type, struct invert_type))

@ @<Definition for |Correct_For_Lost_Light|@>=
    @<Definition for |bright_mr_mt|@>@;
    @<Definition for |current_coefficients|@>@;

    @<Prototype for |Correct_For_Lost_Light|@>
{
    struct measure_type m = *measure;
    struct invert_type r = *result;
    double mu_a, mu_sp;
    int mc_failed = 0;
    int mc_unreachable = 0;
    int settled = 0;
    int pinned = 0;
    int unsettled = FALSE;
    struct measure_type good_m = m;
    struct invert_type good_r = r;
    double mc_prev_a = r.slab.a;
    double mc_prev_b = r.slab.b;
    double mc_prev_g = r.slab.g;
    struct lost_history_type history;
    double lost_change = 1.0;
    long n_photons_this = 0;

    if (m.num_spheres <= 0 || r.error != IAD_NO_ERROR || !(r.found || r.extra > 0))
        return FALSE;

    if (progress != NULL)
        progress(m, r);

    {
        double b0 = (r.slab.b < 1e8) ? r.slab.b : 1.0;
        r.mc_simplex_a_step = 1e-3;
        r.mc_simplex_b_step = 1e-2 * (b0 > 1.0 ? b0 : 1.0);
        r.mc_simplex_g_step = 1e-3;
    }

    memset(&history, 0, sizeof(history));

    while (r.MC_iterations < max_iterations) {
        double last_mu_sp, last_mu_a;
        double lost_tol = (n_photons < 0) ? 10 * MC_LOST_TOLERANCE : MC_LOST_TOLERANCE;
        int too_much_lost;
        double tol = r.MC_tolerance;

        current_coefficients(m, r, &mu_a, &mu_sp);
        last_mu_sp = mu_sp;
        last_mu_a  = mu_a;

        if (Debug(DEBUG_ITERATIONS) || Debug(DEBUG_A_LITTLE)) {
            fprintf(stderr, "\n------------- Monte Carlo Iteration %d -----------------\n", r.MC_iterations+1);
        }
        if (n_photons < 0)
            n_photons_this = n_photons;
        else {
            long wanted;
            if (lost_change > 0.01)
                wanted = (n_photons / 10 > 10000) ? n_photons / 10 : 10000;
            else if (lost_change > 0.001)
                wanted = n_photons;
            else
                wanted = (n_photons * 5 < 10000000) ? n_photons * 5 : 10000000;
            if (wanted > n_photons_this)
                n_photons_this = wanted;
        }

        lost_change = MC_Update_Lost(&m, r, n_photons_this, &history);
        too_much_lost = (lost_change > lost_tol);

        r.MC_iterations++;

        Inverse_RT (m, &r);

        {
            double new_a = r.slab.a, new_b = r.slab.b, new_g = r.slab.g;
            double da = fabs(new_a - mc_prev_a);
            double db = fabs(new_b - mc_prev_b);
            double dg = fabs(new_g - mc_prev_g);
            double b_safe = (new_b < 1e8) ? new_b : 1.0;
            double a_fixed = 1e-3;
            double b_fixed = 1e-2 * (b_safe > 1.0 ? b_safe : 1.0);
            double g_fixed = 1e-3;
            r.mc_simplex_a_step = (da < 1e-5) ? 1e-5 : (da > a_fixed ? a_fixed : da);
            r.mc_simplex_b_step = (db < 1e-4) ? 1e-4 : (db > b_fixed ? b_fixed : db);
            r.mc_simplex_g_step = (dg < 1e-5) ? 1e-5 : (dg > g_fixed ? g_fixed : dg);
            mc_prev_a = new_a;
            mc_prev_b = new_b;
            mc_prev_g = new_g;
        }

        current_coefficients(m, r, &mu_a, &mu_sp);

        if ((r.found || r.extra > 0) && r.error == IAD_NO_ERROR) {
            good_m = m;
            good_r = r;
        }

        if (progress != NULL)
            progress(m, r);

        @<Give up early once the absorption is spent@>@;

        if (r.found || (r.extra > 0 && r.error == IAD_NO_ERROR)) {
            if (fabs(last_mu_a-mu_a)>tol) {
                if (Debug(DEBUG_ITERATIONS))
                    fprintf(stderr, "Repeat MC because mua is still changing\n");
                continue;
            }

            if (fabs(last_mu_sp-mu_sp)>tol) {
                if (Debug(DEBUG_ITERATIONS))
                    fprintf(stderr, "Repeat MC because musp is still changing\n");
                continue;
            }

            if (too_much_lost){
                if (Debug(DEBUG_ITERATIONS))
                    fprintf(stderr, "Repeat MC because the lost light is still changing\n");
                continue;
            }

            if (Debug(DEBUG_ITERATIONS))
                fprintf(stderr, "found!\n");
            settled = 1;
            break;

        } else {
            @<Go back and take smaller steps if that has not been tried@>@;
            if (Debug(DEBUG_ITERATIONS))
                fprintf(stderr, "AD did not converge, stopping MC loop\n");
            mc_failed = 1;
            break;
        }
    }

    if (mc_unreachable) {
        r.found = 0;
        r.error = IAD_UNREACHABLE_WITH_LOST_LIGHT;
        @<Fall back on the last fit that worked@>@;
    } else if (mc_failed) {
        r.found = 0;
        @<Report when the data lies beyond the corrected model@>@;
        if (r.error == IAD_NO_ERROR)
            r.error = IAD_MC_DID_NOT_CONVERGE;
        @<Fall back on the last fit that worked@>@;
    } else if (!settled && r.MC_iterations > 0)
        unsettled = TRUE;

    *measure = m;
    *result = r;
    return unsettled;
}

@ The coefficients are zero when the measurements were rejected.

@<Definition for |current_coefficients|@>=
static void current_coefficients(struct measure_type m, struct invert_type r, double *mu_a, double *mu_sp)
{
    double mu_s;

    *mu_a = 0;
    *mu_sp = 0;
    if (r.error == IAD_NO_ERROR || r.error == IAD_TOO_MANY_ITERATIONS ||
        r.error == IAD_SEARCH_STALLED || r.error == IAD_MC_DID_NOT_CONVERGE ||
        r.error == IAD_UNREACHABLE_WITH_LOST_LIGHT)
        Calculate_Mua_Musp(m, r, &mu_s, mu_sp, mu_a);
}

@ A row that fails still has something worth printing.  The lost-light loop
walks somewhere over several passes, and until it wandered out of reach it was
producing fits that matched the measurements exactly.  Reporting the state it
died in --- or worse, reporting zeros --- throws that away and tells the reader
nothing except that something went wrong.

So the last state in which the inverse actually converged is kept as the loop
runs, starting from the fit made before any lost light was applied, and its
optical properties are what get reported when the loop gives up.

The lost light is {\it not\/} taken back with them.  Each of those earlier fits
matched the measurements exactly, but only against the lost light of its own
pass, which was still growing.  Printing them with that estimate shows a
measured and fitted |M_R| and |M_T| that agree to every digit beside a status
letter saying the row failed.  The newest estimate is the one to keep: it is
the one the failed inversion and the reachability test were given, and it came
from a Monte Carlo run on (nearly) these very properties.  Paired with it, the
fitted columns show what these properties predict once the light they lose is
accounted for --- and the gap between that and the measurements is the
failure, in numbers.

The error code is not restored either.  The row still says why the loop
failed --- the status letter is unchanged --- so the numbers are labeled as
the last good estimate rather than passed off as a converged answer.

@<Fall back on the last fit that worked@>=
{
    int why = r.error;
    struct lost_type lost_r = m.lost_r;
    struct lost_type lost_t = m.lost_t;
    double utu_lost = m.utu_lost;
    struct wall_effect_type effect = m.effect;

    m = good_m;
    m.effect = effect;
    m.lost_r = lost_r;
    m.lost_t = lost_t;
    m.utu_lost = utu_lost;
    r = good_r;
    r.error = why;
    r.found = 0;
}

@ Absorption is the only thing the search can spend to absorb a growing
lost-light estimate.  Once |mu_a| has been driven to zero it has nothing left,
and if the estimate is still moving then every further pass asks for light the
sample cannot supply.  Iterating on is pointless: the answer will not improve
and the loop merely runs out its budget before reporting that it did not
settle.

One pinned iteration is not enough to act on, since the estimate may still be
finding its level and may yet come back.  Two in a row with the losses still
moving is the signal.  At that point the reachability test is run --- the only
place it costs anything, and it costs nothing at all on a measurement that
converges --- and the loop stops if the data really is out of reach.  If it is
not, the pin was incidental and the loop carries on as before.

@<Give up early once the absorption is spent@>=

    if (mu_a <= 0.0 && too_much_lost && (r.found || r.extra == 0))
        pinned++;
    else
        pinned = 0;

    if (pinned >= 2) {
        @<Report when the data lies beyond the corrected model@>@;
        if (r.error == IAD_UNREACHABLE_WITH_LOST_LIGHT) {
            @<Go back and take smaller steps if that has not been tried@>@;
            mc_unreachable = 1;
            if (Debug(DEBUG_ITERATIONS))
                fprintf(stderr, "absorption is spent and the data is out of reach — stopping\n");
            break;
        }
    }

@ The passes already used still count.  The state is the one that last
worked, so the search starts from a good place.

@<Go back and take smaller steps if that has not been tried@>=
    if (!history.cautious) {
        int passes = r.MC_iterations;
        if (Debug(DEBUG_ITERATIONS))
            fprintf(stderr, "going back to take smaller steps\n");
        m = good_m;
        r = good_r;
        r.MC_iterations = passes;
        history.cautious = 1;
        pinned = 0;
        continue;
    }

@ When the loop gives up it is worth asking whether it was ever possible to
succeed.  Set the albedo to one, so the sample absorbs nothing and is as bright
as a sample can be, and ask what optical thickness would then reproduce the
measured |M_T|.  At that thickness, does the sample also give at least the
measured |M_R|?  If it falls short, more reflectance would have to come from a
thicker sample, and a thicker sample transmits less than was measured.  Nothing
is left to give: the albedo is already at its limit.

Only |M_T| is inverted, and that is deliberate.  |M_T| falls with thickness
without exception, so one bisection finds the thickness and there is no
ambiguity.  |M_R| does {\it not\/} climb without exception --- for a thin
sample it dips first, running 0.0426, 0.0426, 0.0423, 0.0411 before turning
and climbing to 0.19 --- because the specular reflection that dominates a
nearly clear sample fades faster than scattering replaces it.  Bisecting on
|M_R| would land anywhere in that dip.  So the thickness comes from |M_T|
alone and |M_R| is merely evaluated there, with neighbors either side checked
to confirm |M_R| really is climbing at that thickness before any conclusion is
drawn from it.

The lost light is held at the estimate the loop finished with rather than
recomputed at each trial thickness.  That is the point: the question is whether
the data can be reconciled with {\it that\/} correction, not whether some other
correction would fit.

The test only ever runs on a measurement that has already failed, so it can
relabel a failure but never create one.  Failing it does not say which side is
at fault --- it says the two are inconsistent and prints by how much, which is
the number worth collecting across many files.

@<Report when the data lies beyond the corrected model@>=
{
    double b_thin = 1e-6;
    double b_t, mr_at, mt_at, mr_thin, mt_thin, mr_dn, mt_dn, mr_up, mt_up;
    int unreachable = 0;

    bright_mr_mt(m, r, b_thin, &mr_thin, &mt_thin);

    if (m.m_t > mt_thin) {
        @<Even a vanishing sample transmits too little@>@;
    } else {
        b_t = solve_for_b_from_mt(m, r, m.m_t);
        bright_mr_mt(m, r, b_t, &mr_at, &mt_at);
        bright_mr_mt(m, r, b_t * 0.9, &mr_dn, &mt_dn);
        bright_mr_mt(m, r, b_t * 1.1, &mr_up, &mt_up);

        if (m.m_r > mr_at && mr_up > mr_at && mr_at > mr_dn)
            unreachable = 1;
    }

    if (unreachable) {
        r.error = IAD_UNREACHABLE_WITH_LOST_LIGHT;
        if (Debug(DEBUG_LOST_LIGHT) || Debug(DEBUG_A_LITTLE) || Debug(DEBUG_ITERATIONS)) {
            fprintf(stderr, "The lost light puts the measurements out of reach.\n");
            fprintf(stderr, "    with no absorption at b = %.4f the model gives\n", b_t);
            fprintf(stderr, "    M_R %8.5f  measured %8.5f  short by %8.5f\n",
                mr_at, m.m_r, m.m_r - mr_at);
            fprintf(stderr, "    M_T %8.5f  measured %8.5f\n", mt_at, m.m_t);
        }
    }
}

@ A sample of no thickness at all is the most transmitting one there is, so a
measurement above that is beyond reach whatever else is true.  The reported
thickness is the vanishing one, which is where the shortfall was found.

@<Even a vanishing sample transmits too little@>=
{
    unreachable = 1;
    b_t = b_thin;
    mr_at = mr_thin;
    mt_at = mt_thin;
}

@ |bright_mr_mt| evaluates the corrected measurements for a sample of the given
optical thickness that absorbs nothing, keeping the lost light already
estimated.  |solve_for_b_from_mt| inverts it by bisection on the geometric
mean, which suits a bracket spanning decades; forty halvings leave an interval
far narrower than anything that matters here.

@<Definition for |bright_mr_mt|@>=

static void bright_mr_mt(struct measure_type m, struct invert_type r,
                         double b, double *m_r, double *m_t)
{
    r.slab.a = 1.0;
    r.slab.b = b;
    r.a = 1.0;
    r.b = b;
    Calculate_MR_MT(m, r, MC_USE_EXISTING, TRUE, m_r, m_t);
}

static double solve_for_b_from_mt(struct measure_type m, struct invert_type r,
                                  double target)
{
    double lo = 1e-6, hi = 1e4, mid, m_r, m_t;
    int i;

    for (i = 0; i < 40; i++) {
        mid = sqrt(lo * hi);
        bright_mr_mt(m, r, mid, &m_r, &m_t);
        if (m_t > target)
            lo = mid;
        else
            hi = mid;
    }
    return sqrt(lo * hi);
}

@*1 Errors in the optical properties.
|Estimate_Errors| finds how far the optical properties move when |M_R| and |M_T| are each wrong by
|size|.  The two errors are assumed to be independent and so they are added in quadrature.

Nothing is searched again.  Each unknown is moved a little from the answer to find how $M_R$, $M_T$,
$\mu_a$, $\mu_s'$, and $g$ respond.  If $J$ holds the changes in the measurements
and $Q$ those in the properties, then $Q J^{-1}$ tells how the properties follow the measurements.
Values that were given, or assumed, do not move and therefore have no error.

The light that is lost depends on the sample.  If |n_photons| is not zero then the lost light
is found again for each of the samples, because half of the error can come from this.  The
Monte Carlo program always starts with the same random numbers, and therefore most of the noise cancels in the differences.

This only works for small errors.  The result is |FALSE|, and the errors should be ignored, when the
measurements were not matched or when a measurement is smaller than its error.  For example,
$M_T=0.005\pm0.01$ is what an infinitely thick sample might give.

The error in |M_U| is ignored.

@<Prototype for |Estimate_Errors|@>=
    int Estimate_Errors(struct measure_type m, struct invert_type r, double size, long n_photons,
                        double *mu_a_error, double *mu_sp_error, double *g_error)

@ With one unknown and two measurements the search minimizes the sum of
$(\Delta M/M)^2$, and the same weights are used here.  |follows[k][i]| is the change in unknown |k|
for a change in measurement |i|.

@<Definition for |Estimate_Errors|@>=
    @<Unknowns that can be moved@>@;
    @<Definition for |unknowns_in_search|@>@;
    @<Definition for |move_unknown|@>@;
    @<Definition for |sample_response|@>@;

    @<Prototype for |Estimate_Errors|@>
{
    int unknown[2];
    double here[5], there[5], slope[2][5], follows[2][2], error[3];
    double measured[2];
    int used[2];
    int given = Measurements_Given(m);
    int n = unknowns_in_search(r, unknown);
    int i, j, k;

    *mu_a_error = 0;
    *mu_sp_error = 0;
    *g_error = 0;

    if (!r.found || r.error != IAD_NO_ERROR)
        return FALSE;

    if (n == 0)
        return TRUE;

    @<Decide which measurements matter@>@;

    sample_response(m, r, n_photons, here);
    for (k = 0; k < n; k++) {
        struct invert_type moved = r;
        double step = move_unknown(&moved, unknown[k], n_photons != 0);
        sample_response(m, moved, n_photons, there);
        for (j = 0; j < 5; j++)
            slope[k][j] = (there[j] - here[j]) / step;
    }

    @<Find how the unknowns follow the measurements@>@;

    for (j = 0; j < 3; j++) {
        double sum = 0;
        for (i = 0; i < 2; i++) {
            double change = 0;
            for (k = 0; k < n; k++)
                change += slope[k][2 + j] * follows[k][i];
            sum += change * change;
        }
        error[j] = size * sqrt(sum);
        if (!isfinite(error[j]))
            return FALSE;
    }

    *mu_a_error = error[0];
    *mu_sp_error = error[1];
    *g_error = error[2];
    return TRUE;
}

@ Transmission says nothing about a sample that is infinitely thick.  Such a sample that
absorbs almost nothing has the same problem as one that transmits almost nothing.

@<Decide which measurements matter@>=
    measured[0] = m.m_r;
    measured[1] = m.m_t;
    used[0] = (given & GIVEN_M_R) != 0;
    used[1] = (given & GIVEN_M_T) != 0 && !isinf(r.b);

    if (used[0] + used[1] < n)
        return FALSE;

    for (i = 0; i < 2; i++)
        if (used[i] && measured[i] < size)
            return FALSE;

    if (isinf(r.b) && (1 - m.m_r < size || (unknown[0] != MOVE_A && unknown[0] != MOVE_G)))
        return FALSE;

@ @<Find how the unknowns follow the measurements@>=
    if (n == 2) {
        double det = slope[0][0] * slope[1][1] - slope[0][1] * slope[1][0];
        follows[0][0] = slope[1][1] / det;
        follows[0][1] = -slope[1][0] / det;
        follows[1][0] = -slope[0][1] / det;
        follows[1][1] = slope[0][0] / det;
    } else {
        double sum = 0;
        for (i = 0; i < 2; i++) {
            double scale = (measured[i] < 0.01) ? 0.01 : measured[i];
            follows[0][i] = used[i] ? slope[0][i] / (scale * scale) : 0;
            sum += follows[0][i] * slope[0][i];
        }
        for (i = 0; i < 2; i++)
            follows[0][i] /= sum;
    }

@ The product $\mu_a d$ is |MOVE_BA| and $\mu_s d$ is |MOVE_BS|.

@<Unknowns that can be moved@>=
enum { MOVE_A, MOVE_B, MOVE_G, MOVE_BA, MOVE_BS };

@ These are the unknowns of each search.  The number of them is returned.

@<Definition for |unknowns_in_search|@>=
static int unknowns_in_search(struct invert_type r, int *unknown)
{
    unknown[0] = MOVE_A;
    unknown[1] = MOVE_G;

    switch (r.search) {
    case FIND_A:
        return 1;
    case FIND_B:
        unknown[0] = MOVE_B;
        return 1;
    case FIND_G:
        unknown[0] = MOVE_G;
        return 1;
    case FIND_Ba:
        unknown[0] = MOVE_BA;
        return 1;
    case FIND_Bs:
        unknown[0] = MOVE_BS;
        return 1;
    case FIND_AB:
        unknown[0] = MOVE_BA;
        unknown[1] = MOVE_BS;
        return 2;
    case FIND_AG:
        return 2;
    case FIND_BG:
        unknown[0] = MOVE_B;
        return 2;
    case FIND_BaG:
        unknown[0] = MOVE_BA;
        return 2;
    case FIND_BsG:
        unknown[0] = MOVE_BS;
        return 2;
    }
    return 0;
}

@ The step cannot be tiny because the calculated values jump by about $10^{-5}$ wherever the
number of doublings changes.  It is larger with lost light because of the noise.  The albedo and the anisotropy move away from
their limits.  When only $\mu_s'$ is known the other properties follow the
anisotropy, as they did in the search.  The size of the step is returned.

@<Definition for |move_unknown|@>=
static double move_unknown(struct invert_type *r, int which, int noisy)
{
    double fraction = noisy ? 0.05 : 0.01;
    double smallest = noisy ? 2e-3 : 3e-4;
    double ba = (1 - r->a) * r->b;
    double bs = r->a * r->b;
    double step, size;

    if (which == MOVE_A)
        size = (r->a > 0.5) ? 1 - r->a : r->a;
    else if (which == MOVE_B)
        size = r->b;
    else if (which == MOVE_G)
        size = 1 - fabs(r->g);
    else if (which == MOVE_BA)
        size = 2 * ba;
    else
        size = bs;

    step = (fraction * size > smallest) ? fraction * size : smallest;
    if ((which == MOVE_A && r->a > 0.5) || (which == MOVE_G && r->g > 0))
        step = -step;

    if (which == MOVE_A)
        r->a += step;
    else if (which == MOVE_B)
        r->b += step;
    else if (which == MOVE_G) {
        r->g += step;
        @<Let the scattering follow the anisotropy@>@;
    } else {
        if (which == MOVE_BA)
            ba += step;
        else
            bs += step;
        r->b = ba + bs;
        r->a = bs / r->b;
    }

    r->slab.a = r->a;
    r->slab.b = r->b;
    r->slab.g = r->g;
    return step;
}

@ |Hold_Musp| needs to know what else is fixed.  If neither the albedo nor the absorption was given then
it is the optical thickness, perhaps found from |M_U|.

@<Let the scattering follow the anisotropy@>=
    if (r->default_bs == UNINITIALIZED && r->default_bsp != UNINITIALIZED) {
        if (r->search == FIND_BaG) {
            bs = r->default_bsp / (1 - r->g);
            r->b = ba + bs;
            r->a = bs / r->b;
        } else if (r->search == FIND_G) {
            struct invert_type held = *r;
            if (held.default_a == UNINITIALIZED && held.default_ba == UNINITIALIZED)
                held.default_b = r->b;
            if (Hold_Musp(&held, r->g)) {
                r->a = held.slab.a;
                r->b = held.slab.b;
            }
        }
    }

@ This finds |M_R|, |M_T|, $\mu_a$, $\mu_s'$, and |g| for one sample.

@<Definition for |sample_response|@>=
static void sample_response(struct measure_type m, struct invert_type r, long n_photons, double *response)
{
    double mu_s;

    if (n_photons != 0) {
        double ur1, ut1, uru, utu;
        MC_Lost(m, r, n_photons, &ur1, &ut1, &uru, &utu, &m.lost_r, &m.lost_t, &m.utu_lost);
    }
    Calculate_MR_MT(m, r, MC_USE_EXISTING, TRUE, &response[0], &response[1]);
    Calculate_Mua_Musp(m, r, &mu_s, &response[3], &response[2]);
    response[4] = r.g;
}

@*1 Validation.

@ Now the question is --- just what is bad data?  Here's the prototype.

@<Prototype for |measure_OK|@>=
int measure_OK(struct measure_type m, struct invert_type r)

@ It would just be nice to stop computing with bad data.  This does not
work in practice because it turns out that there is often bogus data in a full wavelength
scan.  Often the reflectance is too low for short wavelengths and at
long wavelengths the detector (photomultiplier tube) does not work worth
a damn.

The measurements are checked in the same order here and in \.{iadp}, so a row with several mistakes
gets the same mark from both.  Each value is checked by itself first.  The smallest |M_R| depends on |M_U|,
so |M_U| is checked before that.

With spheres the sum of the measurements may exceed one, because each is relative to a standard.

The \.{-c} and \.{-C} command-line flags control how much unscattered
reflection and transmission are included in the measured \.{M\_R} and
\.{M\_T}.  Consequently, the input checks must compare against the
largest measurements that could be produced with the same collected
unscattered fractions, rather than against the raw unscattered reflection
or transmission alone.

@s error x

@<Definition for |measure_OK|@>=
@<Prototype for |measure_OK|@>
{
    double ru, tu, mr_limit, mt_limit, mt_scattered, distance;
    double ru_white, tu_white, unused;
    struct measure_type old_mm;
    struct invert_type old_rr;
    int given = Measurements_Given(m);

    @<Check that the measurements are numbers@>@;
    @<Ignore the lost light@>@;
    @<Find the light through a clear sample@>@;
    @<Check \.{MT}@>@;
    @<Check \.{MR}@>@;
    @<Check \.{MU}@>@;
    @<Check the smallest \.{MR}@>@;
    @<Check the total light for no spheres@>@;

    if (m.num_spheres != 0) {
        @<Check sphere parameters@>@;
    }
    return IAD_NO_ERROR;
}

@ Measurements are rounded, and those of a clear or a white sample are exactly at a limit.  Do not reject a value that the search
would call a match.  As in the search, values below 0.01 are compared with 0.01.

@<Definition for |exceeds|@>=
static int exceeds(double x, double limit, double tolerance)
{
    double scale = (limit < 0.01) ? 0.01 : limit;
    return x > limit + scale * sqrt(tolerance);
}

@ Every comparison with \.{nan} is false, so it would pass all the other tests.

@<Check that the measurements are numbers@>=
    if (isnan(m.m_r) || isnan(m.m_t) || isnan(m.m_u))
        return IAD_NOT_A_NUMBER;

@ The limits are for a sample that does not lose any light.  Losing light only makes a sample dimmer, and the estimate
of the lost light must not change whether a measurement is accepted.

@<Ignore the lost light@>=
    m.lost_r.direct = 0;
    m.lost_r.diffuse = 0;
    m.lost_t.direct = 0;
    m.lost_t.diffuse = 0;
    m.utu_lost = 0;
    m.effect.known = FALSE;

@ The most light that can get through the sample is found by assuming an
infinitely thin slab, which eliminates any scattering or absorption effects.
This is |tu|, and it is also the largest possible |M_U|.

@<Find the light through a clear sample@>=
    Sp_mu_RT_Flip(m.flip_sample, r.slab.n_top_slide, r.slab.n_slab, r.slab.n_bottom_slide,
             r.slab.b_top_slide, 0, r.slab.b_bottom_slide, r.slab.cos_angle, &ru, &tu);

@ The minimum transmittance is zero, but the maximum measured
transmittance cannot exceed the light that would be collected when nothing is
absorbed.

How much of that light is measured depends on whether it was scattered.  Only the
fraction given by \.{-C} of the unscattered light is collected, but all of the
scattered light is.  The measurement is a weighted sum of the two, so its
largest value is found at one of the extremes: all the transmitted light is
unscattered, or all of it is scattered.  Both are calculated and the larger is
the limit.  Using the unscattered light alone is wrong because a strongly
forward-scattering sample transmits nearly as much as a clear one, yet hardly any
of it is unscattered.  With \.{-C 0} that limit was zero and every measurement
was rejected.

The gain of a sphere increases with the diffuse reflectance of the sample, which
is not known here.  It cannot be larger than one, so one is used.  This matters
only when there is a sphere, and then the limit may exceed one.  The simple
test that \.{M\_T} is not larger than one still applies.

With two spheres the light that each sends to the other changes both measurements, so these
are not the limiting cases and only the simple tests are used.

@<Check \.{MT}@>=
    if (m.m_t < 0)
        return IAD_MT_TOO_SMALL;

    if (exceeds(m.m_t, 1, r.tolerance))
        return IAD_MT_TOO_BIG;

    if (m.num_spheres != 2) {
        Get_Calc_State(&old_mm, &old_rr);
        Set_Calc_State(m, r);
        Calculate_Distance_With_Corrections(ru, tu, ru, tu, 1, 0,
                 &mr_limit, &mt_limit, &distance);
        Calculate_Distance_With_Corrections(0, tu, 0, 0, 1, 0,
                 &mr_limit, &mt_scattered, &distance);
        Set_Calc_State(old_mm, old_rr);

        if (mt_scattered > mt_limit)
            mt_limit = mt_scattered;

        if (exceeds(m.m_t, mt_limit, r.tolerance))
            return IAD_MT_TOO_BIG;
    }

@ The brightest sample reflects all of the light and transmits none.  Without spheres its |M_R|
is one.  A sphere is brighter with this sample than with a standard that is not perfectly white,
and then |M_R| is larger than one.  For example, it is about 1.05 when the standard reflects 80\%.
The limit is never less than one, so all other values are left to the search.

@<Check \.{MR}@>=
    if (m.m_r < 0)
        return IAD_MR_TOO_SMALL;

    mr_limit = 1;
    if (m.num_spheres > 0 && m.m_r > 1) {
        Sp_mu_RT_Flip(m.flip_sample, r.slab.n_top_slide, r.slab.n_slab, r.slab.n_bottom_slide,
                 r.slab.b_top_slide, HUGE_VAL, r.slab.b_bottom_slide, r.slab.cos_angle, &ru_white, &tu_white);
        Get_Calc_State(&old_mm, &old_rr);
        Set_Calc_State(m, r);
        Calculate_Distance_With_Corrections(1, 0, ru_white, 0, 1, 0,
                 &mr_limit, &unused, &distance);
        Set_Calc_State(old_mm, old_rr);
        if (mr_limit < 1)
            mr_limit = 1;
    }

    if (Has_Port_Walls(m) && exceeds(m.m_r, mr_limit, r.tolerance)) {
        @<Raise the limit for a sample behind a port wall@>@;
    }

    if (exceeds(m.m_r, mr_limit, r.tolerance))
        return IAD_MR_TOO_BIG;

@ The wall of the sample port sends some light back to the sample.  A white sample reflects it again, but a
darker standard absorbs part of it.  This makes the white sample even brighter relative to
the standard.  For a standard that reflects 80\% and a white wall that is 5\,mm long, the limit
increased from 1.057 to 1.075.

The white sample looks like a perfect standard behind the same wall, except that light reflected by its surface
leaves without hitting the wall.  A dark wall can make the limit smaller, but then the
limit without a wall is kept.  Finding these reflectances takes a second or two, so it is only done for an |M_R| that
would be refused without it.

@<Raise the limit for a sample behind a port wall@>=
    struct measure_type white = m;
    double wall_limit;

    white.rstd_r = 1;
    MC_Wall_Effect(&white);
    MC_Wall_Effect(&m);
    Get_Calc_State(&old_mm, &old_rr);
    Set_Calc_State(m, r);
    Calculate_Distance_With_Corrections(ru_white + (1 - ru_white) * white.effect.standard_direct, 0,
             ru_white, 0, white.effect.standard_diffuse, 0, &wall_limit, &unused, &distance);
    Set_Calc_State(old_mm, old_rr);
    m.effect.known = FALSE;
    if (wall_limit > mr_limit)
        mr_limit = wall_limit;

@ The unscattered transmission cannot exceed what gets through a clear sample.
Only the fraction of it specified by \.{-C} is
included in the total transmittance measurement.  Therefore the collected
unscattered contribution must fall between zero and |M_T|.  They are equal for a sample that does not scatter.
With a sphere |M_T| is relative to a standard and can be smaller.

@<Check \.{MU}@>=
    if (m.m_u < 0)
        return IAD_MU_TOO_SMALL;

    if (exceeds(m.m_u, tu, r.tolerance))
        return IAD_MU_TOO_BIG;

    if (m.num_spheres == 0 && (given & GIVEN_M_T) &&
        exceeds(m.fraction_of_tu_in_mt * m.m_u, m.m_t, r.tolerance))
        return IAD_MU_TOO_BIG;

@ The specular (unscattered) reflectance from the
boundaries imposes a minimum for the reflectance. Obviously, the reflected light
cannot be less than the portion of unscattered reflection that is collected in
\.{M\_R}.  This might be calculated by assuming an infinite layer thickness.  But
we can do better when the optical thickness is known or can be found from |M_U|.
A sample that does not scatter has the smallest reflectance.

A reflectance that was not measured cannot be too small.

@<Check the smallest \.{MR}@>=
    if (given & GIVEN_M_R) {
        double mr, mt;
        Calculate_Minimum_MR(m, r, &mr, &mt);
        if (exceeds(mr, m.m_r, r.tolerance))
            return IAD_MR_TOO_SMALL;
    }

@ When no spheres are used, \.{M\_R} and \.{M\_T} are the total reflectance
and total transmittance of the sample.  Energy conservation then puts a hard
bound on their sum: a passive sample cannot send back more light than fell on
it, so |m_r+m_t| can never exceed one.  A sum larger than one means the
measurements are inconsistent, and no combination of |a|, |b|, and |g| can
reproduce them.  Without this test the search happily returns whatever
best fit it can manage --- for example \.{iad -r 0.4 -t 0.7} used to report
a reduced scattering coefficient for a fit of 0.375 and 0.625 --- which looks
like a successful inversion but is not.

If |M_T| was not measured then at least the unscattered light was transmitted.

The bound does not hold once a sphere is involved.  Then the
measurements are readings relative to a calibration standard, and multiple
reflections between the sample and the sphere wall routinely push
|m_r+m_t| above one; several of the fixtures in \.{tests/rxt/1\_sphere} do
exactly that.  Those readings only become reflectance and transmittance
after the sphere corrections are applied, so the test is restricted to the
no-sphere case.

@<Check the total light for no spheres@>=
    if (m.num_spheres == 0 &&
        exceeds(m.m_r + ((given & GIVEN_M_T) ? m.m_t : m.m_u), 1, r.tolerance))
        return IAD_TOO_MUCH_LIGHT;

@ Make sure that reflection sphere parameters are reasonable

@<Check sphere parameters@>=

    if (m.as_r < 0 || m.as_r >= 0.2)
        return IAD_AS_NOT_VALID;

    if (m.ad_r < 0 || m.ad_r >= 0.2)
        return IAD_AD_NOT_VALID;

    if (m.at_r < 0 || m.at_r >= 0.2)
        return IAD_AE_NOT_VALID;

    if (m.rw_r < 0 || m.rw_r > 1.0)
        return IAD_RW_NOT_VALID;

    if (m.rd_r < 0 || m.rd_r > 1.0)
        return IAD_RD_NOT_VALID;

    if (m.rstd_r < 0 || m.rstd_r > 1.0)
        return IAD_RSTD_NOT_VALID;

    if (m.rstd_t < 0 || m.rstd_t > 1.0)
        return IAD_TSTD_NOT_VALID;

    if (m.f_r < 0 || m.f_r > 1)
        return IAD_F_NOT_VALID;

@ Make sure that transmission sphere parameters are reasonable

@<Check sphere parameters@>=

    if (m.as_t < 0 || m.as_t >= 0.2)
        return IAD_AS_NOT_VALID;

    if (m.ad_t < 0 || m.ad_t >= 0.2)
        return IAD_AD_NOT_VALID;

    if (m.at_t < 0 || m.at_t >= 0.2)
        return IAD_AE_NOT_VALID;

    if (m.rw_t < 0 || m.rw_t > 1.0)
        return IAD_RW_NOT_VALID;

    if (m.rd_t < 0 || m.rd_t > 1.0)
        return IAD_RD_NOT_VALID;

    if (m.rstd_t < 0 || m.rstd_t > 1.0)
        return IAD_TSTD_NOT_VALID;

@ The beam has to fit through the ports it passes through.  The port areas are
stored as fractions of the sphere area, so a diameter comes back out as
$2 D\sqrt{a}$.

That round trip loses a little.  A beam that exactly fills its entrance port
is a perfectly ordinary arrangement --- \.{combo\_0} and its siblings are
written that way, 6.5\thinspace mm through 6.5\thinspace mm --- but squaring
and taking the root again returns a diameter an ulp under the original, so a
bare comparison declares the beam too wide.  Where equality is allowed the
comparison therefore carries a slop of a part in $10^9$, far below any real
port tolerance and far above the rounding.  The sample ports are a different
matter: there the beam must be strictly smaller, so no slop is wanted.

A beam has to have a width, and the sample has to be wider than the beam or
part of it misses the sample altogether.  Both sample ports are therefore
required to be strictly larger than the beam --- not merely no smaller --- and
whichever sphere made a measurement, its own sample port is the one that
counts.  Requiring this of both ports also disposes of a sample port of zero,
which cannot mean anything and used to sail through the range test below
because zero is neither negative nor larger than 0.2.

Zero was for years the value |Initialize_Measure| left in |d_beam|, so a
command line that never mentioned \.{-B} compared every port against nothing
and no geometry was checked at all.  The default is now 1\thinspace mm.

A port of zero area meaning ``covered over'' is a convention of the
transmission sphere alone, where the derivation keys off |at_t==0| to decide
what the third port was during calibration.  It says nothing about the
reflection sphere, whose entrance port is where the beam gets in: if that is
zero while a beam exists, the geometry is impossible and is reported like any
other beam that does not fit.

The transmission sphere's exit port is where that convention does apply.  Any
size is allowed, zero included: closed over, the direct beam simply lands on
the sphere wall.  When the port holds the standard and is narrower than the beam, the
part of the beam that misses the port hits the wall around it.  The calculation goes ahead
using $r_{\rm std}$ for the entire beam, and the main program warns about it.  What cannot be
right is an open port (\.{-C 0}) that is narrower than the beam, since then some of the
unscattered light that is supposed to leave stays in the sphere.

@<Check sphere parameters@>=

    if (m.d_beam <= 0)
        return IAD_BEAM_NOT_VALID;

    if (Port_Diameter(m.as_r, m.d_sphere_r) <= m.d_beam)
        return IAD_BEAM_TOO_BIG_FOR_SAMPLE_PORT;

    if (Port_Diameter(m.as_t, m.d_sphere_t) <= m.d_beam)
        return IAD_BEAM_TOO_BIG_FOR_SAMPLE_PORT;

    if (m.d_beam > Port_Diameter(m.at_r, m.d_sphere_r) * (1 + 1e-9))
        return IAD_BEAM_TOO_BIG_FOR_ENTRANCE_PORT;

    if (m.at_t > 0 && m.fraction_of_tu_in_mt == 0 &&
        m.d_beam > Port_Diameter(m.at_t, m.d_sphere_t) * (1 + 1e-9))
        return IAD_BEAM_TOO_BIG_FOR_EXIT_PORT;

    @<Check that both spheres see the same sample port@>@;

    if (Beam_Hits_Port_Wall(m))
        return IAD_BEAM_HITS_PORT_WALL;

@ A sample between two spheres presents one hole to each of them.  The port
areas are stored as fractions of their own sphere, so the two fractions differ
whenever the spheres do; it is the diameters that must agree.

Getting this wrong is unlikely but perfectly possible, and nothing downstream
would notice.  Halving the transmission sphere's sample port in a copy of
\.{double.rxt} left the inversion reporting success while the transmitted
lost-light estimate rose elevenfold, from 0.0010 to 0.0115, because the
Monte Carlo dutifully used a different aperture for each side.  The comparison
is relative so that it does not depend on the units or the size of the port.

@<Check that both spheres see the same sample port@>=

    if (m.num_spheres == 2) {
        double d_sample_r = Port_Diameter(m.as_r, m.d_sphere_r);
        double d_sample_t = Port_Diameter(m.as_t, m.d_sphere_t);
        double widest = (d_sample_r > d_sample_t) ? d_sample_r : d_sample_t;

        if (fabs(d_sample_r - d_sample_t) > 1e-6 * widest)
            return IAD_SAMPLE_PORTS_DIFFER;
    }

@*1 Searching Method.

A sample has three unknowns: |a|, |b|, and |g|.  Every measurement and every constraint
removes one of them.  There are 48 combinations of constraints and seven of measurements, but
what matters is only which of the unknowns are fixed.  This is done in three steps.

\item{1.} Combine the constraints.  For example, any two of |a|, |b|, $\mu_a$, and
$\mu_s$ give both |a| and |b|.

\item{2.} The unscattered transmission gives |b|, and so does a sample that transmits nothing.

\item{3.} Count what is left.  If there are too many unknowns then assume that the
scattering is isotropic, and after that, that the sample is infinitely thick.

The file \.{docs/search\_cases.md} has a table with every case.

@<Prototype for |determine_search|@>=
int determine_search(struct measure_type m, struct invert_type *r)

@ Constraints are typed by people and are rounded, so two that differ by less than one percent agree.

@<Definition for |determine_search|@>=
static int known(double x)
{
    return x != UNINITIALIZED;
}

static int same(double x, double y)
{
    double size = (fabs(x) > fabs(y)) ? fabs(x) : fabs(y);

    if (x == y)
        return TRUE;
    if (isinf(x) || isinf(y))
        return FALSE;
    return fabs(x - y) <= 0.01 * size + 1e-9;
}

static double limit(double x, double lo, double hi)
{
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

@ |combine_constraints| works out everything that follows from the constraints and puts it in
the |default_| fields.  It returns false when they contradict each other.

Two values are used to find |a| and |b|, and all the others are then checks.
The absorption and scattering coefficients say nothing about an infinitely thick sample.

@<Definition for |determine_search|@>=
static int combine_constraints(struct invert_type *r)
{
    double a = r->default_a, b = r->default_b, g = r->default_g;
    double ba = r->default_ba, bs = r->default_bs, bsp = r->default_bsp;
    int ok = TRUE;

    if (known(b) && isinf(b))
        return TRUE;

    if (known(bsp) && known(g) && !known(bs))
        bs = bsp / (1 - g);

    if (known(ba) && known(bs)) {
        if (!known(b))
            b = ba + bs;
        if (!known(a))
            a = (ba + bs > 0) ? bs / (ba + bs) : 0;
    } else if (known(a) && known(ba) && !known(b)) {
        if (a < 1)
            b = ba / (1 - a);
        else
            ok = (ba == 0);
    } else if (known(a) && known(bs) && !known(b)) {
        if (a > 0)
            b = bs / a;
        else
            ok = (bs == 0);
    } else if (known(b) && known(ba) && !known(a)) {
        ok = (ba <= b || same(ba, b));
        a = (b > 0) ? limit(1 - ba / b, 0, 1) : 0;
    } else if (known(b) && known(bs) && !known(a)) {
        ok = (bs <= b || same(bs, b));
        a = (b > 0) ? limit(bs / b, 0, 1) : 0;
    }

    if (known(a) && known(b)) {
        ok = ok && (!known(ba) || same(ba, (1 - a) * b));
        ok = ok && (!known(bs) || same(bs, a * b));
        ba = (1 - a) * b;
        bs = a * b;
    }

    if (known(bsp) && known(b) && !known(bs))
        ok = ok && bsp <= 2.02 * b;

    if (known(bsp) && known(bs)) {
        if (known(g))
            ok = ok && same(bsp, bs * (1 - g));
        else if (bs > 0) {
            g = 1 - bsp / bs;
            ok = ok && (g >= -1.01);
            g = limit(g, -MAX_ABS_G, MAX_ABS_G);
        } else
            ok = ok && (bsp == 0);
    }

    r->default_a = a;
    r->default_b = b;
    r->default_g = g;
    r->default_ba = ba;
    r->default_bs = bs;
    return ok;
}

@ When |g| is assumed to be zero then $\mu_s$ and $\mu_s'$ are the same.

@<Definition for |determine_search|@>=
static void assume_isotropic(struct invert_type *r)
{
    r->default_g = 0;
    combine_constraints(r);
}

@ This chooses the search and fills the |default_| fields of |r| with all that is known or
assumed.  The caller must put back the original constraints.

A search needs measurements that say something about scattering.
A reflectance that is just the specular reflection does not, nor does a transmittance that
contains only unscattered light.  Such a measurement still has to be matched, but it is not counted
when deciding how many unknowns can be found.

@<Definition for |determine_search|@>=
@<Prototype for |determine_search|@>
{
    double rt, tt, rd, td, tc, rc;
    int given = Measurements_Given(m);
    int has_r = (given & GIVEN_M_R) != 0;
    int has_t = (given & GIVEN_M_T) != 0;
    int has_u = (given & GIVEN_M_U) != 0;
    int measurements, unknowns, thick, fixes_b, constraints;
    int no_scattering = FALSE;
    int only_musp;
    struct invert_type asked = *r;

    r->extra = 0;
    r->search = FIND_A;

    if (!combine_constraints(r))
        return IAD_CONSTRAINTS_DISAGREE;

    @<Use the measurements that give the optical thickness@>@;
    @<Count the measurements that say something about scattering@>@;
    @<Count the unknowns and make assumptions if there are too many@>@;
    @<Pick the search@>@;

    if (Debug(DEBUG_SEARCH)) {
        @<Print the reasons for the search@>@;
    }

    return IAD_NO_ERROR;
}

@ When |b| is already known these are only checks.  A contradiction here is not an error in
the constraints, but a measurement that does not fit.

@<Use the measurements that give the optical thickness@>=
    thick = has_r && has_t && m.m_t == 0;
    fixes_b = !known(r->default_b) && (has_u || thick);
    if (fixes_b) {
        r->default_b = has_u ? What_Is_B(r->slab, m.m_u) : HUGE_VAL;
        combine_constraints(r);
    }

@ When nothing is known about the albedo and the reflectance is only
specular, then the sample does not scatter at all.

@<Count the measurements that say something about scattering@>=
    Estimate_RT(m, *r, &rt, &tt, &rd, &rc, &td, &tc);

    measurements = 0;
    if (has_r && !(rd == 0 && (has_t || has_u)))
        measurements++;
    if (has_t && m.m_t > 0 && !(td == 0 && (has_r || has_u)))
        measurements++;

    if (has_r && rd == 0 && ((has_t && !thick) || has_u) && !known(r->default_a) &&
        !known(r->default_ba) && !known(r->default_bs) && !known(r->default_bsp) &&
        (!known(r->default_b) || has_u || measurements == 0)) {
        r->default_a = 0;
        no_scattering = TRUE;
        if (measurements == 0 && has_t && !known(r->default_b))
            measurements = 1;
    }

@ When $\mu_s'$ is known but not $\mu_s$, the scattering coefficient depends on |g|.  If |g| can be found, then
the search changes both of them together.  If |g| is assumed to be zero, then $\mu_s=\mu_s'$.

If nothing but the reflectance is known then the sample is assumed to be infinitely thick.

@<Count the unknowns and make assumptions if there are too many@>=
    only_musp = known(r->default_bsp) && !known(r->default_g) && !known(r->default_bs) &&
                !(known(r->default_b) && isinf(r->default_b));

    if (!known(r->default_g) && known(r->default_a) && r->default_a == 0)
        assume_isotropic(r);

    if (known(r->default_a) && known(r->default_b))
        unknowns = 0;
    else if (known(r->default_a) || known(r->default_b) ||
             known(r->default_ba) || known(r->default_bs))
        unknowns = only_musp ? 0 : 1;
    else if (only_musp)
        unknowns = 1;
    else
        unknowns = 2;

    if (!known(r->default_g)) {
        if (unknowns + 1 > measurements)
            assume_isotropic(r);
        else
            unknowns++;
    }

    if (unknowns > measurements) {
        if (measurements == 0 || !has_r || unknowns != 2)
            return IAD_NOT_ENOUGH_KNOWN;
        r->default_b = HUGE_VAL;
        unknowns = 1;
    }

    if (!has_r && !has_t && !has_u)
        return IAD_NOT_ENOUGH_KNOWN;

    r->extra = has_r + has_t + has_u - unknowns - fixes_b - no_scattering;

@ @<Pick the search@>=
    if (known(r->default_g)) {
        if (known(r->default_a) && known(r->default_b))
            r->search = FIND_NOTHING;
        else if (known(r->default_b))
            r->search = FIND_A;
        else if (known(r->default_a))
            r->search = FIND_B;
        else if (known(r->default_ba))
            r->search = FIND_Bs;
        else if (known(r->default_bs))
            r->search = FIND_Ba;
        else
            r->search = FIND_AB;
    } else {
        if (known(r->default_a) && known(r->default_b))
            r->search = FIND_G;
        else if (only_musp)
            r->search = (unknowns == 1) ? FIND_G : FIND_BaG;
        else if (known(r->default_b))
            r->search = FIND_AG;
        else if (known(r->default_a))
            r->search = FIND_BG;
        else if (known(r->default_ba))
            r->search = FIND_BsG;
        else
            r->search = FIND_BaG;
    }

@ @<Print the reasons for the search@>=
    constraints = known(asked.default_a) + known(asked.default_b) + known(asked.default_g) +
                  known(asked.default_ba) + known(asked.default_bs) + known(asked.default_bsp);
    fprintf(stderr, "SEARCH: starting with %d measurement(s)\n", has_r + has_t + has_u);
    fprintf(stderr, "SEARCH:      and with %d constraint(s)\n", constraints);
    if (known(asked.default_a))   fprintf(stderr, "            albedo constrained\n");
    if (known(asked.default_b))   fprintf(stderr, "            optical thickness constrained\n");
    if (known(asked.default_g))   fprintf(stderr, "            anisotropy constrained\n");
    if (known(asked.default_ba))  fprintf(stderr, "            mua constrained\n");
    if (known(asked.default_bs))  fprintf(stderr, "            mus constrained\n");
    if (known(asked.default_bsp)) fprintf(stderr, "            musp constrained\n");
    fprintf(stderr, "SEARCH: m_r = %8.5f ",m.m_r);
    fprintf(stderr, "m_t = %8.5f ",m.m_t);
    fprintf(stderr, "m_u = %8.5f\n",m.m_u);
    fprintf(stderr, "SEARCH:  rt = %8.5f ",rt);
    fprintf(stderr, " rd = %8.5f ",rd);
    fprintf(stderr, " ru = %8.5f\n",rc);
    fprintf(stderr, "SEARCH:  tt = %8.5f ",tt);
    fprintf(stderr, " td = %8.5f ",td);
    fprintf(stderr, " tu = %8.5f\n",tc);
    if (known(r->default_a)) fprintf(stderr, "SEARCH: using a = %8.5f\n", r->default_a);
    if (known(r->default_b)) fprintf(stderr, "SEARCH: using b = %8.5f\n", r->default_b);
    if (known(r->default_g)) fprintf(stderr, "SEARCH: using g = %8.5f\n", r->default_g);
    if (r->extra > 0) fprintf(stderr, "SEARCH: %d more value(s) than needed\n", r->extra);
    fprintf(stderr, "SEARCH: final choice for search = ");
    if (r->search==FIND_A)       fprintf(stderr,"FIND_A\n");
    if (r->search==FIND_B)       fprintf(stderr,"FIND_B\n");
    if (r->search==FIND_G)       fprintf(stderr,"FIND_G\n");
    if (r->search==FIND_AB)      fprintf(stderr,"FIND_AB\n");
    if (r->search==FIND_AG)      fprintf(stderr,"FIND_AG\n");
    if (r->search==FIND_BG)      fprintf(stderr,"FIND_BG\n");
    if (r->search==FIND_BaG)     fprintf(stderr,"FIND_BaG\n");
    if (r->search==FIND_BsG)     fprintf(stderr,"FIND_BsG\n");
    if (r->search==FIND_Ba)      fprintf(stderr,"FIND_Ba\n");
    if (r->search==FIND_Bs)      fprintf(stderr,"FIND_Bs\n");
    if (r->search==FIND_NOTHING) fprintf(stderr,"FIND_NOTHING\n");

@ The search looks only at |M_R| and |M_T|.  This checks the rest: the unscattered
transmission and all the constraints in |asked|.

@<Definition for |everything_matches|@>=
static int everything_matches(struct measure_type m, struct invert_type r, struct invert_type asked)
{
    double bs = r.a * r.b;
    double ba = (1 - r.a) * r.b;

    if (Measurements_Given(m) & GIVEN_M_U) {
        double ru, tu, scale, miss;

        Sp_mu_RT(r.slab.n_top_slide, r.slab.n_slab, r.slab.n_bottom_slide,
                 r.slab.b_top_slide, r.b, r.slab.b_bottom_slide, r.slab.cos_angle, &ru, &tu);
        scale = (m.m_u < 0.01) ? 0.01 : m.m_u;
        miss = (tu - m.m_u) / scale;
        if (miss * miss > r.tolerance)
            return FALSE;
    }

    if (known(asked.default_a) && !same(asked.default_a, r.a))
        return FALSE;
    if (known(asked.default_b) && !same(asked.default_b, r.b))
        return FALSE;
    if (known(asked.default_g) && !same(asked.default_g, r.g))
        return FALSE;

    if (isinf(r.b))
        return TRUE;

    if (known(asked.default_ba) && !same(asked.default_ba, ba))
        return FALSE;
    if (known(asked.default_bs) && !same(asked.default_bs, bs))
        return FALSE;
    if (known(asked.default_bsp) && !same(asked.default_bsp, bs * (1 - r.g)))
        return FALSE;
    return TRUE;
}

@ This little routine just stuffs reasonable values into the
structure we use to return the solution.  This does not replace
the values for |r.default_g| nor for |r.method.quad_pts|.  Presumably
these have been set correctly elsewhere.

@<Prototype for |Initialize_Result|@>=
void Initialize_Result(struct measure_type m, struct invert_type *r, int overwrite_defaults)

@ @<Definition for |Initialize_Result|@>=
    @<Prototype for |Initialize_Result|@>
{
@<Fill |r| with reasonable values@>@;
}

@ Start with the optical properties.
@<Fill |r| with reasonable values@>=
    r->a = 0.0;
    r->b = 0.0;
    r->g = 0.0;

@ Continue with other useful stuff.
@<Fill |r| with reasonable values@>=
    r->found = FALSE;
    r->tolerance = 1e-6;
    r->MC_tolerance = 0.01;
    r->search = FIND_AUTO;
    r->auto_search = FALSE;
    r->extra = 0;
    r->metric = L2_SCALED;
    r->final_distance = 10;
    r->AD_iterations =4;
    r->MC_iterations =0;
    r->error = IAD_NO_ERROR;
    r->mc_simplex_a_step = 0.0;
    r->mc_simplex_b_step = 0.0;
    r->mc_simplex_g_step = 0.0;

@ The defaults might be handy.

@<Fill |r| with reasonable values@>=
    if (overwrite_defaults) {
        r->default_a=UNINITIALIZED;
        r->default_b=UNINITIALIZED;
        r->default_g=UNINITIALIZED;
        r->default_ba=UNINITIALIZED;
        r->default_bs=UNINITIALIZED;
        r->default_mua=UNINITIALIZED;
        r->default_mus=UNINITIALIZED;
        r->default_bsp=UNINITIALIZED;
        r->default_musp=UNINITIALIZED;
    }


@ It is necessary to set up the slab correctly, so I stuff reasonable
values into this record as well.

A slide of zero thickness is no slide at all, whatever index it was given, so
its boundary is dropped here rather than left in the calculation as a glass
surface of no depth.  This is the one place the slab handed to the
adding-doubling code is built, so a zero from the header, from \.{-D 0}, or
from a \.{D} column is treated the same way.  The index in |m| is left alone:
|m| carries over from one data line to the next, and a later line with a
non-zero thickness must still find the index it was given.  The default
thickness is 1\thinspace mm, so a slide index set without any thickness ---
\.{-N} alone, or |ez_Inverse_RT| --- still describes a real slide.

@<Fill |r| with reasonable values@>=

    r->slab.a = 0.5;
    r->slab.b = 1.0;
    r->slab.g = 0;
    r->slab.phase_function = HENYEY_GREENSTEIN;
    r->slab.n_slab = m.slab_index;
    r->slab.n_top_slide = (m.slab_top_slide_thickness == 0) ?
        1.0 : m.slab_top_slide_index;
    r->slab.n_bottom_slide = (m.slab_bottom_slide_thickness == 0) ?
        1.0 : m.slab_bottom_slide_index;
    r->slab.b_top_slide = m.slab_top_slide_b;
    r->slab.b_bottom_slide = m.slab_bottom_slide_b;
    r->slab.cos_angle = m.slab_cos_angle;

    r->method.a_calc=0.5;
    r->method.b_calc=1;
    r->method.g_calc=0.5;
    r->method.quad_pts=8;
    r->method.b_thinnest = 1.0/32.0;

@*1 EZ Inverse RT.
|ez_Inverse_RT| is a simple interface to the main function |Inverse_RT|
in this package.  It eliminates the need for complicated data structures
so that the command line interface (as well as those to Perl and Mathematica)
will be simpler.  This function assumes
that the reflection and transmission include specular reflection and that
the transmission also include unscattered transmission.

Other assumptions are that the top and bottom slides have the same
index of refraction and that the illumination is collimated.  Of course
no sphere parameters are included.

@<Prototype for |ez_Inverse_RT|@>=
    void ez_Inverse_RT(double n, double nslide, double UR1, double UT1, double Tu,
                       double *a, double *b, double *g, int *error)

@ @<Definition for |ez_Inverse_RT|@>=
    @<Prototype for |ez_Inverse_RT|@>
{
  struct measure_type m;
  struct invert_type r;
  *a = 0;
  *b = HUGE_VAL;
  *g = 0;

  Initialize_Measure(&m);

  m.slab_index = n;
  m.slab_top_slide_index=nslide;
  m.slab_bottom_slide_index=nslide;
  m.slab_cos_angle=1.0;

  m.num_measures=3;
  if (UT1 == 0) m.num_measures--;
  if (Tu  == 0) m.num_measures--;

  m.m_r = UR1;
  m.m_t = UT1;
  m.m_u = Tu;

  Initialize_Result(m,&r,TRUE);
  r.method.quad_pts=8;

  Inverse_RT (m, &r);

  *error = (r.found || r.error != IAD_NO_ERROR) ? r.error : IAD_SEARCH_STALLED;
  if (*error == IAD_NO_ERROR) {
    *a = r.a;
    *b = r.b;
    *g = r.g;
  }
}

@ @<Prototype for |Initialize_Measure|@>=
void Initialize_Measure(struct measure_type *m)

@ @<Definition for |Initialize_Measure|@>=
    @<Prototype for |Initialize_Measure|@>
{
    double default_sphere_d   = 8.0 * 25.4;
    double default_sample_d   = 0.0 * 25.4;
    double default_detector_d = 0.1 * 25.4;
    double default_entrance_d = 0.5 * 25.4;

    m->slab_index=1.0;
    m->slab_top_slide_index=1.0;
    m->slab_top_slide_b=0.0;
    m->slab_top_slide_thickness=1.0;
    m->slab_bottom_slide_index=1.0;
    m->slab_bottom_slide_b=0.0;
    m->slab_bottom_slide_thickness=1.0;
    m->slab_thickness=1.0;
    m->slab_cos_angle=1.0;

    m->num_spheres=0;
    m->num_measures=1;
    m->method = UNKNOWN;

    m->fraction_of_ru_in_mr=1.0;
    m->fraction_of_tu_in_mt=1.0;

    m->baffle_r=1;
    m->baffle_t=1;

    m->flip_sample = 0;

    m->m_r=0.0;
    m->m_t=0.0;
    m->m_u=0.0;
    m->given=0;

    m->d_sphere_r = default_sphere_d;
    m->as_r = Port_Fraction(default_sample_d, default_sphere_d);
    m->ad_r = Port_Fraction(default_detector_d, default_sphere_d);
    m->at_r = Port_Fraction(default_entrance_d, default_sphere_d);
    m->aw_r = 1.0 - m->as_r - m->ad_r -m->at_r;
    m->rd_r = 0.0;
    m->rw_r = 1.0;
    m->rstd_r = 1.0;
    m->f_r = 0.0;

    m->d_sphere_t = default_sphere_d;
    m->as_t = m->as_r;
    m->ad_t = m->ad_r;
    m->at_t = 0;
    m->aw_t = 1.0 - m->as_t - m->ad_t -m->at_t;
    m->rd_t = 0.0;
    m->rw_t = 1.0;
    m->rstd_t = 1.0;

    m->lambda = 0.0;
    m->d_beam = 1.0;
    m->lost_r.direct = 0;
    m->lost_r.diffuse = 0;
    m->lost_t.diffuse = 0;
    m->lost_t.direct = 0;
    m->utu_lost = 0;
    m->wall_r.length = 0;
    m->wall_r.reflectance = UNINITIALIZED;
    m->wall_t = m->wall_r;
    memset(&m->effect, 0, sizeof(m->effect));
}

@ I needed a routine that would calculate the values of |M_R|
and |M_T| without doing the whole inversion process.  It
seems odd that this does not exist yet.

The values for the lost light |m.lost_r.diffuse|, etc., should be
calculated before calling this routine.

@<Prototype for |Calculate_MR_MT|@>=
void Calculate_MR_MT(struct measure_type m,
                     struct invert_type r,
                     int include_MC,
                     int include_spheres,
                     double *M_R,
                     double *M_T)

@ @<Definition for |Calculate_MR_MT|@>=
    @<Prototype for |Calculate_MR_MT|@>
{
    double distance;
    struct measure_type old_mm;
    struct invert_type old_rr;

    if (include_MC == MC_NONE) {
        m.lost_r.direct = 0;
        m.lost_t.direct = 0;
        m.lost_r.diffuse = 0;
        m.lost_t.diffuse = 0;
        m.utu_lost = 0;
        m.effect.known = FALSE;
    }

    if (include_MC == MC_REDO){
        double ur1, ut1, uru, utu;
        long n_photons = 100000;
        MC_Lost(m, r, n_photons, &ur1, &ut1, &uru, &utu,
                &m.lost_r, &m.lost_t, &m.utu_lost);
        MC_Wall_Effect(&m);
    }

    if (!include_spheres) {
        m.num_spheres = 0;
    }

    Get_Calc_State(&old_mm, &old_rr);
    Set_Calc_State(m, r);
    Calculate_Distance(M_R, M_T, &distance);
    Set_Calc_State(old_mm, old_rr);
}

@ So, it turns out that the minimum measured |M_R| can
be less than four percent for black glass!  This is because
the sphere efficiency is much worse for the glass than for
the white standard.

If a |default_b| is specified then that determines the collimated
transmission even when an |m_u| measurement is available.

@<Prototype for |Calculate_Minimum_MR|@>=
void Calculate_Minimum_MR(struct measure_type m,
                     struct invert_type r, double *mr, double *mt)

@ @<Definition for |Calculate_Minimum_MR|@>=
    @<Prototype for |Calculate_Minimum_MR|@>
{
    if (r.default_b != UNINITIALIZED)
        r.slab.b = r.default_b;
    else if (m.m_u > 0)
        r.slab.b = What_Is_B(r.slab, m.m_u);
    else
        r.slab.b = HUGE_VAL;

    r.slab.a = 0;

    if (r.default_g == UNINITIALIZED)
        r.slab.g = 0.0;
    else
        r.slab.g = r.default_g;

    r.a = r.slab.a;
    r.b = r.slab.b;
    r.g = r.slab.g;

    Calculate_MR_MT(m, r, FALSE, TRUE, mr, mt);
}

