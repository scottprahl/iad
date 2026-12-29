/* Regression tests for the library entry points.

   The command-line program refuses to enter the Monte Carlo loop unless a
   sphere was described, but the library lets a caller ask for lost-light
   runs directly.  Nothing exercised that path, and for a long time it
   answered by deriving the sample ports from sphere parameters that
   measure_OK had never validated.  With no sphere those come out zero wide,
   a port of zero diameter catches nothing, every photon is scored as lost,
   and the caller is handed coefficients built on that fiction.

   These tests link against the objects in this directory rather than an
   installed libiad, so they always describe the tree they were built from.

   Run with no arguments; a nonzero exit status means something regressed. */

#include <stdio.h>
#include <math.h>

#include "ad_globl.h"
#include "ad_radau.h"
#include "iad_type.h"
#include "iad_pub.h"
#include "mc_lost.h"

/* Spheres_Inverse_RT is declared in lib_iad.h, which ctangle produces as a
   side effect of building iad_pub.c.  Depending on that header here would
   make this test re-run ctangle on iad_pub.w, overwriting the tidied
   iad_pub.c and iad_pub.h with raw output every time the suite ran.  The
   prototype is repeated instead; it is the array-based interface meant for
   callers who cannot see the C structures, so it does not change. */

void Spheres_Inverse_RT(double *setup,
    double *analysis, double *sphere_r, double *sphere_t, double *measurements, double *results);

#define TEST_PHOTONS 50000

static int failures = 0;

static void complain(const char *what)
{
    printf("FAIL: %s\n", what);
    failures++;
}

/* Port areas are stored as a fraction of their own sphere, so a diameter has
   to be turned into one before it can be handed to measure_type. */

static double port_fraction(double d_port, double d_sphere)
{
    double ratio = d_port / d_sphere;
    return (1.0 - sqrt(1.0 - ratio * ratio)) / 2.0;
}

/* A thick, strongly scattering slab spreads light far enough sideways that a
   port of ordinary size loses a measurable amount of it. */

static void build_sample(struct measure_type *m, struct invert_type *r)
{
    Initialize_Measure(m);

    m->slab_index = 1.4;
    m->slab_thickness = 5.0;
    m->slab_top_slide_index = 1.0;
    m->slab_top_slide_thickness = 0.0;
    m->slab_bottom_slide_index = 1.0;
    m->slab_bottom_slide_thickness = 0.0;
    m->slab_cos_angle = 1.0;
    m->d_beam = 2.0;
    m->method = SUBSTITUTION;

    m->d_sphere_r = 200.0;
    m->d_sphere_t = 200.0;
    m->as_r = port_fraction(8.0, m->d_sphere_r);
    m->as_t = port_fraction(8.0, m->d_sphere_t);

    Initialize_Result(*m, r, TRUE);
    r->a = 0.995;
    r->b = 30.0;
    r->g = 0.0;
}

/* Without a sphere there is no port, so there is nothing for a photon to
   miss.  Every output must come back untouched at zero -- not merely small,
   exactly zero -- because no simulation was run to produce anything else. */

static void no_sphere_means_no_monte_carlo(void)
{
    struct measure_type m;
    struct invert_type r;
    double ur1 = -1, ut1 = -1, uru = -1, utu = -1;
    struct lost_type lost_r, lost_t;
    double utu_lost = -1;

    build_sample(&m, &r);
    m.num_spheres = 0;

    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_r.direct != 0.0 || lost_t.direct != 0.0 || lost_r.diffuse != 0.0 || utu_lost != 0.0
        || lost_t.diffuse != 0.0)
        complain("no spheres: MC_Lost reported lost light with no port to lose it through");

    if (ur1 != 0.0 || ut1 != 0.0 || uru != 0.0 || utu != 0.0)
        complain("no spheres: MC_Lost left the reflectances holding stale values");

    printf("  no spheres          : losses %.4f %.4f %.4f %.4f\n", lost_r.direct, lost_t.direct, lost_r.diffuse,
        utu_lost);
}

/* The guard must not fire when a sphere really was described, or the lost
   light correction would quietly vanish for every measurement. */

static void one_sphere_still_runs(void)
{
    struct measure_type m;
    struct invert_type r;
    double ur1, ut1, uru, utu;
    struct lost_type lost_r, lost_t;
    double utu_lost;

    build_sample(&m, &r);
    m.num_spheres = 1;

    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_r.direct <= 0.0 || lost_t.direct <= 0.0)
        complain("one sphere: collimated lost light came back zero");

    if (lost_r.diffuse <= 0.0 || utu_lost <= 0.0)
        complain("one sphere: diffuse lost light came back zero");

    printf("  one sphere          : UR1=%.4f UT1=%.4f URU=%.4f UTU=%.4f\n", lost_r.direct, lost_t.direct,
        lost_r.diffuse, utu_lost);
}

/* One sphere means one sphere at a time, so the reflectance may be measured
   on a different sphere from the transmittance.  Each measurement is scored
   against its own sample port: as_r with d_sphere_r for reflection, as_t
   with d_sphere_t for transmission.  Narrowing one port must move that
   measurement and leave the other alone.  Comparing as_r to as_t directly
   would be a bug, since the fractions belong to different spheres. */

static void each_side_uses_its_own_port(void)
{
    struct measure_type m;
    struct invert_type r;
    double wide_ur1, wide_ut1, wide_uru, wide_utu;
    struct lost_type wide_lost_r, wide_lost_t;
    double wide_utu_lost;
    double ur1, ut1, uru, utu;
    struct lost_type lost_r, lost_t;
    double utu_lost;

    build_sample(&m, &r);
    m.num_spheres = 1;
    MC_Lost(m, r, TEST_PHOTONS, &wide_ur1, &wide_ut1, &wide_uru, &wide_utu, &wide_lost_r, &wide_lost_t, &wide_utu_lost);

    /* shrink only the transmission sample port */
    build_sample(&m, &r);
    m.num_spheres = 1;
    m.as_t = port_fraction(4.0, m.d_sphere_t);
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_t.direct <= wide_lost_t.direct)
        complain("halving the transmission sample port did not increase UT1 loss");
    if (lost_r.direct != wide_lost_r.direct)
        complain("the transmission sample port changed the reflection loss");

    printf("  T port  8 -> 4 mm   : UT1 %.4f -> %.4f, UR1 held at %.4f\n", wide_lost_t.direct, lost_t.direct,
        lost_r.direct);

    /* shrink only the reflection sample port */
    build_sample(&m, &r);
    m.num_spheres = 1;
    m.as_r = port_fraction(4.0, m.d_sphere_r);
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_r.direct <= wide_lost_r.direct)
        complain("halving the reflection sample port did not increase UR1 loss");
    if (lost_t.direct != wide_lost_t.direct)
        complain("the reflection sample port changed the transmission loss");

    printf("  R port  8 -> 4 mm   : UR1 %.4f -> %.4f, UT1 held at %.4f\n", wide_lost_r.direct, lost_r.direct,
        lost_t.direct);
}

/* The two spheres may differ in size while describing the same physical
   port.  Because the stored fraction is relative to its own sphere, the same
   8 mm port is a different number in each block, and a routine that
   compared the fractions instead of the diameters would see a mismatch that
   is not there.  Halving the sphere and keeping the port must not move the
   answer. */

static void port_size_follows_the_diameter(void)
{
    struct measure_type m;
    struct invert_type r;
    double big_ur1, big_ut1, big_uru, big_utu;
    struct lost_type big_lost_r, big_lost_t;
    double big_utu_lost;
    double ur1, ut1, uru, utu;
    struct lost_type lost_r, lost_t;
    double utu_lost;

    build_sample(&m, &r);
    m.num_spheres = 1;
    MC_Lost(m, r, TEST_PHOTONS, &big_ur1, &big_ut1, &big_uru, &big_utu, &big_lost_r, &big_lost_t, &big_utu_lost);

    build_sample(&m, &r);
    m.num_spheres = 1;
    m.d_sphere_t = 100.0;
    m.as_t = port_fraction(8.0, m.d_sphere_t);
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_t.direct != big_lost_t.direct)
        complain("the same port in a smaller sphere changed the transmission loss");

    printf("  T sphere 200->100 mm: same  8 mm port, UT1 held at %.4f\n", lost_t.direct);
}

/* Both spheres bounce diffuse light off the sample, and each loses some of it
   past the rim of its own sample port.  The transmission sphere uses its
   figure in the gain of M_T, so narrowing only that port has to raise only
   that loss and leave the reflection figure untouched.  Equal ports must give
   bit-identical answers, since then the second Monte Carlo run is skipped and
   the reflection value is simply copied.

   Handing the transmission sphere the reflection loss was the old behaviour,
   and it under-corrected by the full ratio below whenever the ports differed. */

static void each_sphere_loses_through_its_own_port(void)
{
    static const double t_ports[3] = { 8.0, 4.0, 2.0 };
    double ur1, ut1, uru, utu;
    struct lost_type lost_r, lost_t;
    double utu_lost;
    double base_r_diffuse = 0, prev = 0;
    struct measure_type m;
    struct invert_type r;
    int i;

    build_sample(&m, &r);
    m.num_spheres = 1;
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_t.diffuse != lost_r.diffuse)
        complain("equal ports: the transmission loss is not a copy of the reflection loss");
    base_r_diffuse = lost_r.diffuse;
    prev = lost_t.diffuse;
    printf("  T port 8 mm (equal)  : R sphere=%.4f  T sphere=%.4f\n", lost_r.diffuse, lost_t.diffuse);

    for (i = 0; i < 3; i++) {
        build_sample(&m, &r);
        m.num_spheres = 1;
        m.as_t = port_fraction(t_ports[i], m.d_sphere_t);
        MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

        if (lost_r.diffuse != base_r_diffuse)
            complain("narrowing the transmission port moved the reflection loss");
        if (i > 0 && lost_t.diffuse <= prev)
            complain("narrowing the transmission port did not raise its own loss");

        printf("  T port %4.1f mm       : R sphere=%.4f  T sphere=%.4f  ratio %.2f\n",
            t_ports[i], lost_r.diffuse, lost_t.diffuse, (lost_r.diffuse > 0) ? lost_t.diffuse / lost_r.diffuse : 0.0);
        prev = lost_t.diffuse;
    }
}

/* The beam enters the top of the sample and the transmission sphere collects
   what leaves the bottom, so the diffuse light rattling around inside that
   sphere strikes the sample from below.  Its loss is therefore the loss for
   light entering the bottom face, not the top.

   With matching slides the two faces are interchangeable and the two losses
   must be identical.  Put a slide on one face only and they must swap when
   the sample is turned over: whatever the reflection sphere saw with the
   slide on top, the transmission sphere must see with the slide on the
   bottom.  That mirror is the strongest statement available here, since it
   holds whatever the actual numbers are. */

static void transmission_sphere_sees_the_bottom_face(void)
{
    struct measure_type m;
    struct invert_type r;
    double ur1, ut1, uru, utu;
    struct lost_type lost_r, lost_t;
    double utu_lost;
    double top_r, top_t, bot_r, bot_t;

    build_sample(&m, &r);
    m.num_spheres = 1;
    m.slab_top_slide_index = 1.5;
    m.slab_top_slide_thickness = 1.0;
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);
    top_r = lost_r.diffuse;
    top_t = lost_t.diffuse;

    if (top_t >= top_r)
        complain("slide on top: the bottom face did not lose less than the top");

    build_sample(&m, &r);
    m.num_spheres = 1;
    m.slab_bottom_slide_index = 1.5;
    m.slab_bottom_slide_thickness = 1.0;
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);
    bot_r = lost_r.diffuse;
    bot_t = lost_t.diffuse;

    if (bot_r != top_t || bot_t != top_r)
        complain("turning the sample over did not swap the two diffuse losses");

    printf("  slide on top         : R sphere=%.4f  T sphere=%.4f\n", top_r, top_t);
    printf("  slide on bottom      : R sphere=%.4f  T sphere=%.4f (mirrored)\n", bot_r, bot_t);

    build_sample(&m, &r);
    m.num_spheres = 1;
    m.slab_top_slide_index = 1.5;
    m.slab_top_slide_thickness = 1.0;
    m.slab_bottom_slide_index = 1.5;
    m.slab_bottom_slide_thickness = 1.0;
    MC_Lost(m, r, TEST_PHOTONS, &ur1, &ut1, &uru, &utu, &lost_r, &lost_t, &utu_lost);

    if (lost_t.diffuse != lost_r.diffuse)
        complain("matching slides: the two faces gave different diffuse losses");

    printf("  matching slides      : R sphere=%.4f  T sphere=%.4f (identical)\n", lost_r.diffuse, lost_t.diffuse);
}

/* Spheres_Inverse_RT takes the number of Monte Carlo runs straight from the
   caller.  With no sphere described that request has to be dropped, so the
   recovered coefficients must not depend on how many runs were asked for.

   The library keeps the adaptive grid in module globals, so repeating an
   identical inversion in one process drifts by around a part in a million.
   The failure this guards against was a factor of five, so the comparison
   is made with a tolerance well below the one and well above the other. */

static void library_ignores_runs_without_a_sphere(void)
{
    double setup[19], analysis[2], sphere_r[8], sphere_t[8], measurements[3];
    double none[4], five[4];
    int i;

    for (i = 0; i < 19; i++)
        setup[i] = 0.0;
    for (i = 0; i < 8; i++) {
        sphere_r[i] = 0.0;
        sphere_t[i] = 0.0;
    }

    setup[0] = 1.4;             /* sample index                       */
    setup[1] = 1.0;             /* top slide index                    */
    setup[2] = 1.0;             /* sample thickness                   */
    setup[4] = 5.0;             /* beam diameter                      */
    setup[5] = 1.0;             /* reflectance standard               */
    setup[6] = 0.0;             /* no spheres                         */
    setup[7] = 200.0;           /* the sphere diameters divide the    */
    setup[12] = 200.0;          /* port fractions and cannot be zero  */
    setup[11] = 0.97;
    setup[16] = 0.97;
    setup[18] = 100000;         /* photons                            */

    analysis[0] = 8;            /* quadrature points                  */
    measurements[0] = 0.4;
    measurements[1] = 0.18;
    measurements[2] = 0.0;

    analysis[1] = 0;
    Spheres_Inverse_RT(setup, analysis, sphere_r, sphere_t, measurements, none);

    analysis[1] = 5;
    Spheres_Inverse_RT(setup, analysis, sphere_r, sphere_t, measurements, five);

    if (none[3] != 0 || five[3] != 0)
        complain("no spheres: the inversion reported an error");

    if (fabs(none[0] - five[0]) > 1e-4 || fabs(none[1] - five[1]) > 1e-4)
        complain("no spheres: asking for Monte Carlo runs changed the coefficients");

    printf("  0 vs 5 MC runs      : mu_a %.6f/%.6f  mu_s' %.6f/%.6f\n", none[0], five[0], none[1], five[1]);
}

/* Radau quadrature with n points is exact for polynomials up to degree 2n-2.
   Every size that MAX_QUAD_PTS allows must work, because the command line
   accepts them all.  The search for the roots used to miss some of them, and
   exit, when there were more than 60 points. */

static void radau_works_for_every_size(void)
{
    double x[MAX_QUAD_PTS + 1], w[MAX_QUAD_PTS + 1];
    double worst = 0;
    int i, k, n;

    for (n = 2; n <= MAX_QUAD_PTS; n++) {
        int ordered = TRUE;
        double size_worst = 0;

        Radau(0.0, 1.0, x, w, n);

        for (i = 1; i <= n; i++)
            if (x[i] <= ((i > 1) ? x[i - 1] : 0.0) || w[i] <= 0.0)
                ordered = FALSE;
        if (!ordered || x[n] != 1.0)
            complain("Radau: points are not increasing from 0 to 1 with positive weights");

        for (k = 0; k <= 2 * n - 2; k++) {
            double sum = 0;
            for (i = 1; i <= n; i++)
                sum += w[i] * pow(x[i], k);
            size_worst = fmax(size_worst, fabs(sum - 1.0 / (k + 1)));
        }
        if (!(size_worst < 1e-12)) {
            printf("  Radau with %d points is off by %g\n", n, size_worst);
            complain("Radau: a polynomial was not integrated exactly");
        }
        worst = fmax(worst, size_worst);
    }

    printf("  Radau 2 to %d points: worst error %.1e\n", MAX_QUAD_PTS, worst);
}

static int progress_calls = 0;

static void count_progress(struct measure_type m, struct invert_type r)
{
    (void) m;
    if (r.MC_iterations != progress_calls)
        complain("lost light: progress was not reported once for each pass");
    progress_calls++;
}

/* The program and the library share one correction for lost light.  It must do
   nothing without a sphere, say when the limit stopped it, and otherwise find
   a sample that matches and absorbs less than the one found without it. */

static void library_corrects_for_lost_light(void)
{
    struct measure_type m;
    struct invert_type r, before;

    build_sample(&m, &r);
    m.rw_r = m.rw_t = m.rstd_r = m.rstd_t = 0.98;
    m.aw_r = 1 - m.as_r - m.at_r - m.ad_r;
    m.aw_t = 1 - m.as_t - m.at_t - m.ad_t;
    m.m_r = 0.3;
    m.m_t = 0.1;
    m.num_measures = 2;
    m.num_spheres = 0;
    r.method.quad_pts = 8;
    Inverse_RT(m, &r);
    if (Correct_For_Lost_Light(&m, &r, TEST_PHOTONS, 19, count_progress) || r.MC_iterations != 0 || progress_calls != 0)
        complain("lost light: something was done without a sphere");

    m.num_spheres = 1;
    Initialize_Result(m, &r, TRUE);
    r.method.quad_pts = 8;
    Inverse_RT(m, &r);
    before = r;
    if (!Correct_For_Lost_Light(&m, &r, TEST_PHOTONS, 1, NULL) || r.MC_iterations != 1)
        complain("lost light: the limit was not reported");

    m.lost_r.direct = m.lost_r.diffuse = m.lost_t.direct = m.lost_t.diffuse = m.utu_lost = 0;
    r = before;
    if (Correct_For_Lost_Light(&m, &r, TEST_PHOTONS, 19, count_progress) || !r.found || r.error != IAD_NO_ERROR)
        complain("lost light: the correction did not settle");
    if (progress_calls != r.MC_iterations + 1)
        complain("lost light: progress was not reported for every pass");
    if (m.lost_r.direct <= 0 || r.a <= before.a)
        complain("lost light: the sample should absorb less after the correction");

    printf("  lost light          : a=%.4f before and %.4f after %d passes\n", before.a, r.a, r.MC_iterations);
}

int main(void)
{
    printf("== library entry points, quadrature, and lost-light ports\n");

    radau_works_for_every_size();
    no_sphere_means_no_monte_carlo();
    one_sphere_still_runs();
    each_side_uses_its_own_port();
    port_size_follows_the_diameter();
    each_sphere_loses_through_its_own_port();
    transmission_sphere_sees_the_bottom_face();
    library_ignores_runs_without_a_sphere();
    library_corrects_for_lost_light();

    if (failures) {
        printf("%d check(s) failed\n", failures);
        return 1;
    }

    printf("  all checks passed\n");
    return 0;
}
