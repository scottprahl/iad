@** IAD Calculation.

\def\rdirect{r_s^{\hbox{\sevenrm{} direct}}}
\def\tdirect{t_s^{\hbox{\sevenrm{} direct}}}
\def\rdiffuse{r_s^{\hbox{\sevenrm{}}}}
\def\tdiffuse{t_s^{\hbox{\sevenrm{}}}}
\def\std{{\hbox{\sevenrm{}std}}}
\def\cal{{\hbox{\sevenrm{}cal}}}
\def\third{{\hbox{\sevenrm{}third}}}
\def\first{{\hbox{\sevenrm{}first}}}
\def\wall{{\hbox{\sevenrm{}wall}}}
\def\lost{{\hbox{\sevenrm{}lost}}}
\def\scat{{\hbox{\sevenrm{}scat}}}
\def\unscat{{\hbox{\sevenrm{}unscat}}}
\def\miss{{\hbox{\sevenrm{}miss}}}


@(iad_calc.c@>=

#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "util_zbrent.h"
#include "ad_globl.h"
#include "ad_frsnl.h"
#include "ad_prime.h"
#include "iad_type.h"
#include "iad_util.h"
#include "iad_calc.h"

#define ABIT 1e-6

#define REFLECTION_SPHERE 1
#define TRANSMISSION_SPHERE 0

#define SWAP(a,b) {double swap=(a);(a)=(b);(b)=swap;}

static int CALCULATING_GRID = 0;
static int SKIP_DISTANCE_CLAMP = 0;
static struct measure_type MM;
static struct invert_type RR;

static double scaled_l2_component(double calculated, double measured)
{
    double residual = calculated - measured;
    double scale = fabs(measured);
    if (scale < 0.01) scale = 0.01;
    return (residual / scale) * (residual / scale);
}

    @<Definition for |measurement_deviation|@>@;
    @<Definition for |Set_Calc_State|@>@;
    @<Definition for |Get_Calc_State|@>@;

    @<Definition for |RT_Flip|@>@;
    @<Definition for |Leaves_Flat_Port|@>@;
    @<Definition for |Gain|@>@;
    @<Definition for |First_Bounce|@>@;
    @<Definition for |Spread_To_Sample|@>@;
    @<Definition for |Sample_To_Sample|@>@;
    @<Definition for |Third_Port|@>@;
    @<Definition for |Wall_Effect|@>@;
    @<Definition for |Gain_11|@>@;
    @<Definition for |Gain_22|@>@;
    @<Definition for |Two_Sphere_R|@>@;
    @<Definition for |Two_Sphere_T|@>@;

    @<Definition for |Calculate_Distance_With_Corrections|@>@;
    @<Definition for |Calculate_Distance|@>@;
    @<Definition for |abg_distance|@>@;
    @<Definition for |abg_eval|@>@;
    @<Definition for |abg_stored_distance|@>@;
    @<Definition for |abg_sphere_mr_mt|@>@;

    @<Definition for |Find_AG_fn|@>@;
    @<Definition for |Find_AB_fn|@>@;
    @<Definition for |Find_Ba_fn|@>@;
    @<Definition for |Find_Bs_fn|@>@;
    @<Definition for |Find_A_fn|@>@;
    @<Definition for |Find_B_fn|@>@;
    @<Definition for |Scattering_Depth|@>@;
    @<Definition for |Hold_Musp|@>@;
    @<Definition for |Find_G_fn|@>@;
    @<Definition for |Find_BG_fn|@>@;
    @<Definition for |Find_BaG_fn|@>@;
    @<Definition for |Find_BsG_fn|@>@;
    @<Definition for |maxloss|@>@;
    @<Definition for |Max_Light_Loss|@>@;

@

@(iad_calc.h@>=
    @<Prototype for |Gain|@>;
    @<Prototype for |Gain_11|@>;
    @<Prototype for |Gain_22|@>;
    @<Prototype for |Two_Sphere_R|@>;
    @<Prototype for |Two_Sphere_T|@>;
    @<Prototype for |Set_Calc_State|@>;
    @<Prototype for |Get_Calc_State|@>;
    @<Prototype for |Find_AG_fn|@>;
    @<Prototype for |Find_AB_fn|@>;
    @<Prototype for |Find_Ba_fn|@>;
    @<Prototype for |Find_Bs_fn|@>;
    @<Prototype for |Find_A_fn|@>;
    @<Prototype for |Find_B_fn|@>;
    @<Prototype for |Scattering_Depth|@>;
    @<Prototype for |Hold_Musp|@>;
    @<Prototype for |Find_G_fn|@>;
    @<Prototype for |Find_BG_fn|@>;
    @<Prototype for |Find_BsG_fn|@>;
    @<Prototype for |Find_BaG_fn|@>;
    @<Prototype for |Calculate_Distance_With_Corrections|@>;
    @<Prototype for |Calculate_Distance|@>;
    @<Prototype for |abg_distance|@>;
    @<Prototype for |abg_eval|@>;
    @<Prototype for |abg_stored_distance|@>;
    @<Prototype for |abg_sphere_mr_mt|@>;
    @<Prototype for |maxloss|@>;
    @<Prototype for |Max_Light_Loss|@>;
    @<Prototype for |RT_Flip|@>;


@*1 Initialization.

The functions in this file assume that the local variables |MM| and |RR|
have been initialized appropriately.  The variable |MM| contains all the
information about how a particular experiment was done.  The structure
|RR| contains the data structure that is passed to the adding-doubling routines
as well as the number of quadrature points.

@*1 Gain.

Assume that a sphere is illuminated with diffuse light having a power
$P$. This light will undergo multiple reflections in the sphere walls that
will increase the power falling on the detector.
The gain on the detector due to integrating sphere effects varies with
the presence of a baffle between the sample and the detector.

The sample and the detector are flat, so light leaving one of them cannot return
directly to it.  Without a baffle this light is spread over the rest of the sphere,
and adding up all the reflections for a port with area $a$ and reflectance $r$
increases the light from it by
$$
s(a,r) = {1\over 1-a(1-r)}
$$
The gain without a baffle is then
$$
G_{\rm no\ baffle}(\rdiffuse, r_t) = {(1-a_d) s(a_d,r_d) \over
1 - a_w r_w - a_d r_d s(a_d,r_d) - a_s \rdiffuse s(a_s,\rdiffuse) - a_t r_t}
$$
The numerator is the light on the detector that did not just leave the detector.
Before version 4, $s$ was assumed to be 1.  With a baffle neither the sample nor the
detector can illuminate itself or the other, and the gain is
$$
G_{\rm baffle}(\rdiffuse, r_t) = {1 \over 1- a_w \hat r_w - \hat r_w (1-a_t) (a_d r_d + a_s \rdiffuse)}
$$
where
$$
\hat r_w = r_w + (a_t/a_w) r_t
$$
When nothing in the sphere reflects light the gain is one.  With a baffle, $\hat r_w=0$ is enough
to make $G(\rdiffuse) = 1$ because light from the sample must be reflected by the wall
before it can reach the detector.

The wall reflectance can be found from this gain.  Aim the beam at the wall so that it never
hits the sample port directly, and let $P_{\rm std}$ and $P_0$ be the detected light with the standard in the
sample port and with the port empty.  Everything except the gain cancels in
$P_0/P_{\rm std}=G(0,0)/G(r_{\rm std},0)$.  If $\gamma=P_{\rm std}/(P_{\rm std}-P_0)$, then with a baffle
$$
{1\over r_w} = a_w + (1-a_t)(a_d r_d + a_s r_{\rm std}\gamma)
$$
and without one
$$
r_w = {1 - a_d r_d s(a_d,r_d) - a_s r_{\rm std} s(a_s,r_{\rm std})\gamma \over a_w}
$$
These are not used by the program, which must be told $r_w$.

The value |uru_sample| is the total reflectance from the sample for diffuse incident light
and |uru_third| is the total reflectance from the third port for diffuse incident light.
For a reflection sphere, the third port is the entrance port and |uru_third=0|.

@ @<Prototype for |Gain|@>=
double Gain(int sphere, struct measure_type m, double uru_sample, double uru_third)

@ @<Definition for |Gain|@>=
    @<Prototype for |Gain|@>
{
double inv_gain, s_d;

if (sphere == REFLECTION_SPHERE) {
    if (m.baffle_r) {
        inv_gain = m.rw_r + (m.at_r / m.aw_r) * uru_third;
        inv_gain *= m.aw_r + (1 - m.at_r) * (m.ad_r * m.rd_r + m.as_r * uru_sample);
        inv_gain = 1.0 - inv_gain;
    } else {
        s_d = Leaves_Flat_Port(m.ad_r, m.rd_r);
        inv_gain = 1.0 - m.aw_r * m.rw_r - m.ad_r * m.rd_r * s_d - m.at_r * uru_third;
        inv_gain -= m.as_r * uru_sample * Leaves_Flat_Port(m.as_r, uru_sample);
        inv_gain /= (1 - m.ad_r) * s_d;
    }
} else
    if (m.baffle_t) {
        inv_gain = m.rw_t + (m.at_t / m.aw_t) * uru_third;
        inv_gain *= m.aw_t + (1 - m.at_t) * (m.ad_t * m.rd_t + m.as_t * uru_sample);
        inv_gain = 1.0 - inv_gain;
    } else {
        s_d = Leaves_Flat_Port(m.ad_t, m.rd_t);
        inv_gain = 1.0 - m.aw_t * m.rw_t - m.ad_t * m.rd_t * s_d - m.at_t * uru_third;
        inv_gain -= m.as_t * uru_sample * Leaves_Flat_Port(m.as_t, uru_sample);
        inv_gain /= (1 - m.ad_t) * s_d;
    }
return 1.0 / inv_gain;
}

@ This is $s(a,r)$ above.

@<Definition for |Leaves_Flat_Port|@>=
static double Leaves_Flat_Port(double area, double uru)
{
    return 1.0 / (1.0 - area * (1.0 - uru));
}

@ Light leaving the sample must bounce once before it can reach the detector or
return to the sample when there is a baffle between them.  Some of it reaches the
third port instead of the wall, so the fraction that starts the multiple reflections is
$$
r_\first = (1-a_t) r_w + a_t r_t
$$
where $r_t=0$ when the third port is open.
Without a baffle no bounce is needed, but none of the light lands on the sample
that it came from, so
$$
r_\first = s(a_s, \rdiffuse)
$$
Every use of |Gain| for light that comes from the sample must be multiplied by this
factor.

Light that misses the sample and is reflected by the wall beside it is slightly
different.  This happens only in the reflection sphere, where the third port is always
open.  A baffle hides that part of the wall from the detector, so the factor
$r_\wall$ is also $(1-a_t)r_w$.  Without a baffle the light reaches everything in the
sphere, and $r_\wall=1$.

@<Definition for |First_Bounce|@>=
static double First_Bounce_From_Wall(int sphere, struct measure_type m)
{
    if (sphere == REFLECTION_SPHERE)
        return m.baffle_r ? (1 - m.at_r) * m.rw_r : 1.0;
    return m.baffle_t ? (1 - m.at_t) * m.rw_t : 1.0;
}

static double First_Bounce(int sphere, struct measure_type m, double uru_sample,
                           double uru_third)
{
    if (sphere == REFLECTION_SPHERE) {
        if (m.baffle_r) return (1 - m.at_r) * m.rw_r + m.at_r * uru_third;
        return Leaves_Flat_Port(m.as_r, uru_sample);
    }
    if (m.baffle_t) return (1 - m.at_t) * m.rw_t + m.at_t * uru_third;
    return Leaves_Flat_Port(m.as_t, uru_sample);
}

@ With two spheres we also need the light that reaches the sample.  Let $Y$ be the
light on the sample for each unit that is reflected by a place that both the sample and
the detector can see, such as the wall across from the sample.  With a baffle the
sample and detector are equivalent and
$$
Y = a_s G(\rdiffuse,r_t)
$$
Without one, the factor for the detector in the gain is replaced by the one for the
sample
$$
Y = a_s (1-a_s) s(a_s,\rdiffuse) {G(\rdiffuse,r_t)\over (1-a_d) s(a_d,r_d)}
$$
Light reflected by the wall beside the sample is hidden from the detector by a baffle,
and the light on the sample for each unit reflected there is
$$
H = r_\wall Y
$$

@<Definition for |Spread_To_Sample|@>=
static double Spread_To_Sample(int sphere, struct measure_type m, double uru_sample,
                               double uru_third)
{
    int refl = (sphere == REFLECTION_SPHERE);
    double a_s = refl ? m.as_r : m.as_t;
    double a_d = refl ? m.ad_r : m.ad_t;
    double r_d = refl ? m.rd_r : m.rd_t;
    double G = Gain(sphere, m, uru_sample, uru_third);

    if (refl ? m.baffle_r : m.baffle_t)
        return a_s * G;

    return a_s * (1 - a_s) * Leaves_Flat_Port(a_s, uru_sample)
               * G / ((1 - a_d) * Leaves_Flat_Port(a_d, r_d));
}

@ Let $K$ be the light that comes back to the sample for each unit that leaves it.
With a baffle $K=r_\first Y$.  Without one, the light that would have gone straight back to
the sample must be removed
$$
K = s(a_s,\rdiffuse) (Y - a_s)
$$

@<Definition for |Sample_To_Sample|@>=
static double Sample_To_Sample(int sphere, struct measure_type m, double uru_sample,
                               double uru_third)
{
    double a_s = (sphere == REFLECTION_SPHERE) ? m.as_r : m.as_t;
    int baffle = (sphere == REFLECTION_SPHERE) ? m.baffle_r : m.baffle_t;
    double Y = Spread_To_Sample(sphere, m, uru_sample, uru_third);

    if (!baffle) Y -= a_s;
    return First_Bounce(sphere, m, uru_sample, uru_third) * Y;
}

@ The sample port has a wall, and the sample or the standard is behind it.  From inside the sphere, the wall and
whatever is behind it look like one flat surface with the area of the port.  Therefore all the equations
keep their form and only the reflectances change.  For the sample this is part of the lost
light.  The other reflectances are

\item{$s_{\rm direct}$} the standard illuminated by the beam (|standard_direct|), instead of $r_\std$

\item{$s_{\rm diffuse}$} the standard illuminated by diffuse light (|standard_diffuse|), instead of $r_\std$

\item{$e$, $e'$} the empty sample port of each sphere (|empty_r|, |empty_t|), instead of 0

\item{$c$, $c'$} two empty ports facing each other as seen from each sphere (|joined_r|, |joined_t|), instead of 0

\item{$t_c$} diffuse light that passes through these two ports (|joined_through|), instead of 1

\noindent
Light leaving the port is assumed to be spread evenly over all directions, although the wall makes
it point slightly more forward.

@<Definition for |Wall_Effect|@>=
static struct wall_effect_type Wall_Effect(struct measure_type m)
{
    struct wall_effect_type e = m.effect;

    if (!e.known) {
        e.standard_direct = m.rstd_r;
        e.standard_diffuse = m.rstd_r;
        e.empty_r = 0;
        e.empty_t = 0;
        e.joined_r = 0;
        e.joined_t = 0;
        e.joined_through = 1;
    }
    return e;
}

@ Unscattered light that crosses the transmission sphere is reflected by whatever is
in the third port.  The reflectance is $r_t$ when the sample is measured and $r_\cal$
when nothing is in the sample port.  This is used for both one and two spheres.
There are three configurations

1) The third port is covered with something that matches the sphere wall during both
the sample measurement and the 100\% measurement.  This can be identified when the third port
has zero area |m.at_t==0|.  Here $r_t=r_\cal=r_w$.

2) The third port is covered with a reference standard for both the sample measurement
and the 100\% measurement.  This is identified when the third port has a non-zero area
|m.at_t>0| and the fraction of unscattered light greater than zero |m.fraction_of_tu_in_mt>0|.
Here $r_t=r_\cal=r_\std$.

3) The third port is open to let unscattered light through for the sample measurement
but covered with the standard for the 100\% measurement. This case is identified when
|m.fraction_of_tu_in_mt==0|. Here $r_t=0$ and $r_\cal=r_\std$.

@<Definition for |Third_Port|@>=
static void Third_Port(struct measure_type m, double *r_third, double *r_cal)
{
    if (m.at_t == 0) {
        *r_cal = m.rw_t;
        *r_third = m.rw_t;
    } else {
        *r_cal = m.rstd_t;
        *r_third = (m.fraction_of_tu_in_mt > 0) ? m.rstd_t : 0;
    }
}

@ With two spheres, the first is the reflection sphere and the second is the
transmission sphere.  Primes mark quantities that belong to the second sphere.  The
third port of the first sphere is open.  The third port of the second one reflects
$r_t'$, and all the primed quantities depend on it.

The gain for light on the detector in the first sphere for diffuse light starting
in that same sphere is defined as
$$
G_{1\rightarrow1}(r_s,t_s) \equiv
{P_{1\rightarrow1}(r_s,t_s)/A_d\over P/A}
$$
Light passes through the sample into the second sphere, bounces there, and comes back
through the sample.  Each pass multiplies it by $K t_s$ for the sphere that
it is leaving, so the full expression for the gain is
$$
G_{1\rightarrow1}(r_s,t_s) = {G(r_s) \over 1- K K' t_s^2  }
$$
With baffles in both spheres $K K' = a_s a_s' r_\first r_\first' G(r_s) G'(r_s)$.


@<Prototype for |Gain_11|@>=
double Gain_11(struct measure_type m, double URU, double URU_t, double tdiffuse,
               double r_third)

@ @<Definition for |Gain_11|@>=
    @<Prototype for |Gain_11|@>
{
    double G, G11;

    G   = Gain(REFLECTION_SPHERE, m, URU, 0);

    G11 = G / (1-Sample_To_Sample(REFLECTION_SPHERE, m, URU, 0) * tdiffuse
                * Sample_To_Sample(TRANSMISSION_SPHERE, m, URU_t, r_third) * tdiffuse);

    return G11;
}

@ Similarly, when the light starts in the second sphere, the gain for light
on the detector in the second sphere $G_{2\rightarrow2}$ is found by switching
all primed variables to unprimed.  Thus $G_{2\rightarrow2}(r_s,t_s)$ is
$$
G_{2\rightarrow2}(r_s,t_s) = {G'(r_s) \over 1- K K' t_s^2  }
$$

@<Prototype for |Gain_22|@>=
double Gain_22(struct measure_type m, double URU, double URU_t, double tdiffuse,
               double r_third)

@ @<Definition for |Gain_22|@>=
    @<Prototype for |Gain_22|@>
{
    double GP, G22;

    GP  = Gain(TRANSMISSION_SPHERE, m, URU_t, r_third);

    G22 = GP / (1-Sample_To_Sample(REFLECTION_SPHERE, m, URU, 0) * tdiffuse
                * Sample_To_Sample(TRANSMISSION_SPHERE, m, URU_t, r_third) * tdiffuse);

    return G22;
}

@ The reflected power for two spheres makes use of the formulas for
|Gain_11| above.

The light leaving the sample is separated into scattered and unscattered light, just as
it is for one sphere.  Let $\rdirect$ and $\tdirect$ be only the light scattered by the sample, and
let $R_u$ and $T_u$ be the unscattered light that is collected.  Collected
specular light is reflected by the wall of the first sphere and unscattered transmitted light
is reflected by whatever is in the third port of the second.  Both can be seen by the detector and by the
sample.  Together with the fraction $f$ that hits the wall beside the sample first, the
light that starts in each sphere is
$$
\eqalign{
S &= (1-f)\rdirect P, \qquad U = (1-f) r_w R_u P, \qquad W = f r_w P \cr
S' &= (1-f)\tdirect P, \qquad U' = (1-f) r_t' T_u P \cr
}
$$
If there were no transmission through the sample, the light on each side of it would be
$$
I = K S + H W + Y U
\qquad\hbox{\it and}\qquad
I' = K' S' + Y' U'
$$
and the power on the detector in the first sphere is
$$
\eqalign{
R &= a_d r_\first G_{1\rightarrow1}(\rdiffuse,\tdiffuse)
 \big[S + \tdiffuse\{I' + K'\tdiffuse (H W + Y U)\}\big] \cr
  &+ a_d G(\rdiffuse) (r_\wall W + U)\cr
}
$$
When both spheres have baffles and no light is unscattered or hits the wall first, this becomes
$$
R = a_d r_\first P \cdot G_{1\rightarrow1}(\rdiffuse,\tdiffuse)
\big[\rdirect + K'\tdirect\tdiffuse \big]
$$

@<Prototype for |Two_Sphere_R|@>=
double Two_Sphere_R(struct measure_type m,
                    double UR1, double URU, double URU_t, double UT1, double UTU,
                    double Ru, double Tu, double r_third)

@ The sample is seen by both spheres at once here, but not in the same way:
the reflection sphere looks at the top face and the transmission sphere at the
bottom.  |URU| is the diffuse reflectance the first sees and |URU_t| the
second, each already reduced by the light that wandered out past its own port.
With two spheres the ports must match, so the two differ only when the faces
do --- a slide on one side and not the other --- and for a symmetric sample
they are the same number and nothing below changes.

At present only the lost light is different for the two faces.  Both numbers
start from the reflectance of the top face, because that is all the
adding-doubling calculation returns.  With a slide on just one side the bottom
face differs slightly, and this typically changes $M_R$ and $M_T$ by 0.002 or less.

The detector area cancels when these are turned into |M_R| and |M_T|.  When the
detector is too small to matter, and has been given no area, the power for a unit
area is returned so that the ratios still work.

Every gain is therefore given the reflectance belonging to its own sphere.
|Gain| for the reflection sphere takes |URU|, |Gain| for the transmission
sphere takes |URU_t|, and |Gain_11| and |Gain_22| take both because each of
them contains one of each.

@ @<Definition for |Two_Sphere_R|@>=
    @<Prototype for |Two_Sphere_R|@>
{
    double x, wall, unscat, unscat_t, other;
    double Y = Spread_To_Sample(REFLECTION_SPHERE, m, URU, 0);

    wall     = m.f_r * m.rw_r;
    unscat   = (1-m.f_r) * Ru * m.rw_r;
    unscat_t = (1-m.f_r) * Tu * r_third;

    other  = (1-m.f_r) * UT1 + UTU * Y * (First_Bounce_From_Wall(REFLECTION_SPHERE, m) * wall + unscat);
    other *= Sample_To_Sample(TRANSMISSION_SPHERE, m, URU_t, r_third);
    other += Spread_To_Sample(TRANSMISSION_SPHERE, m, URU_t, r_third) * unscat_t;

    x  = (1-m.f_r) * UR1 + UTU * other;
    x *= First_Bounce(REFLECTION_SPHERE, m, URU, 0) * Gain_11(m,URU,URU_t,UTU,r_third);
    x += Gain(REFLECTION_SPHERE, m, URU, 0) * (First_Bounce_From_Wall(REFLECTION_SPHERE, m) * wall + unscat);
    return ((m.ad_r > 0) ? m.ad_r : 1.0) * x;
}

@ The power on the detector in the transmission (second) sphere has the
same sources.  Here $r_\first'$ depends on |URU_t| when there is no baffle.
$$
T = a_d' r_\first' G_{2\rightarrow2}(\rdiffuse,\tdiffuse)
 \big[S' + \tdiffuse \{I + K\tdiffuse Y' U'\} \big] + a_d' G'(\rdiffuse) U'
$$

@<Prototype for |Two_Sphere_T|@>=
double Two_Sphere_T(struct measure_type m,
                    double UR1, double URU, double URU_t, double UT1, double UTU,
                    double Ru, double Tu, double r_third)

@ @<Definition for |Two_Sphere_T|@>=
    @<Prototype for |Two_Sphere_T|@>
{
    double x, wall, unscat, unscat_t;

    wall     = m.f_r * m.rw_r;
    unscat   = (1-m.f_r) * Ru * m.rw_r;
    unscat_t = (1-m.f_r) * Tu * r_third;

    x  = (1-m.f_r) * UR1 + UTU * Spread_To_Sample(TRANSMISSION_SPHERE, m, URU_t, r_third) * unscat_t;
    x *= Sample_To_Sample(REFLECTION_SPHERE, m, URU, 0);
    x += Spread_To_Sample(REFLECTION_SPHERE, m, URU, 0)
         * (First_Bounce_From_Wall(REFLECTION_SPHERE, m) * wall + unscat);

    x  = (1-m.f_r) * UT1 + UTU * x;
    x *= First_Bounce(TRANSMISSION_SPHERE, m, URU_t, r_third) * Gain_22(m,URU,URU_t,UTU,r_third);
    x += Gain(TRANSMISSION_SPHERE, m, URU_t, r_third) * unscat_t;
    return ((m.ad_t > 0) ? m.ad_t : 1.0) * x;
}

@*1 Grid Routines.
There is a long story associated with these routines.  I spent a lot of time
trying to find an empirical function to allow a guess at a starting value for
the inversion routine.  Basically nothing worked very well.  There were
too many special cases and what not.  So I decided to calculate a whole bunch
of reflection and transmission values and keep their associated optical
properties linked nearby.

I did the very simplest thing.  I just allocate a matrix that is five columns wide.
Then I fill every row with a calculated set of optical properties and observables.
The distribution of values that I use could certainly use some work, but
they currently work.

SO... how does this thing work anyway?   There are two possible grids one for
calculations requiring the program to find the albedo and the optical depth ($a$
and $b$) and one to find the albedo and anisotropy ($a$ and $g$).  These grids
must be allocated and initialized before use.

@  This is a pretty important routine that should have some explanation.  The
reason that it exists, is that we need some `out-of-band' information during
the minimization process.  Since the light transport calculation depends on
all sorts of stuff (e.g., the sphere parameters) and the minimization routines
just vary one or two parameters this information needs to be put somewhere.

I chose the global variables |MM| and |RR| to save things in.

The bottom line is that you cannot do a light transport calculation without
calling this routine first.

@<Prototype for |Set_Calc_State|@>=
void Set_Calc_State(struct measure_type m, struct invert_type r)

@ @<Definition for |Set_Calc_State|@>=
    @<Prototype for |Set_Calc_State|@>
{
    memcpy(&MM, &m, sizeof(struct measure_type));
    memcpy(&RR, &r, sizeof(struct invert_type));
}

@ The inverse of the previous routine.  Note that you must have space for
the parameters |m| and |r| already allocated.

@<Prototype for |Get_Calc_State|@>=
void Get_Calc_State(struct measure_type *m, struct invert_type *r)

@ @<Definition for |Get_Calc_State|@>=
    @<Prototype for |Get_Calc_State|@>
{
    memcpy(m, &MM, sizeof(struct measure_type));
    memcpy(r, &RR, sizeof(struct invert_type));
}

@ Routine to just figure out the distance to a particular a, b, g point

@<Prototype for |abg_distance|@>=
void abg_distance(double a, double b, double g, guess_type *guess)

@ @<Definition for |abg_distance|@>=
    @<Prototype for |abg_distance|@>
{
    double m_r, m_t, distance;
    struct measure_type old_mm;
    struct invert_type old_rr;

    Get_Calc_State(&old_mm, &old_rr);

    RR.slab.a = a;
    RR.slab.b = b;
    RR.slab.g = g;

    Calculate_Distance(&m_r,&m_t,&distance);

    Set_Calc_State(old_mm, old_rr);

    guess->a = a;
    guess->b = b;
    guess->g = g;
    guess->distance = distance;
}

@ |abg_eval| evaluates the adding-doubling forward model at $(a,b,g)$
without disturbing the global |MM|/|RR| state.  It is used by the
adaptive grid (\.{iad\_agrid.c}) to populate the RT cache.

@<Prototype for |abg_eval|@>=
void abg_eval(double a, double b, double g,
              double *ur1, double *ut1, double *uru, double *utu)

@ @<Definition for |abg_eval|@>=
    @<Prototype for |abg_eval|@>
{
    struct measure_type old_mm;
    struct invert_type old_rr;

    Get_Calc_State(&old_mm, &old_rr);

    RR.slab.a = a;
    RR.slab.b = (b < 1e-6) ? 1e-6 : b;
    RR.slab.g = g;

    RT_Flip(MM.flip_sample, RR.method.quad_pts, &RR.slab, ur1, ut1, uru, utu);

    Set_Calc_State(old_mm, old_rr);
}

@ |abg_stored_distance| computes the sphere-corrected measurement-space
distance for a pre-computed $(ur1,ut1,uru,utu)$ tuple.  Sphere-parameter
changes between Monte Carlo iterations are reflected automatically because
|Sp_mu_RT_Flip| is called fresh each time.

@<Prototype for |abg_stored_distance|@>=
double abg_stored_distance(double a, double b, double g,
                           double ur1, double ut1, double uru, double utu)

@ @<Definition for |abg_stored_distance|@>=
    @<Prototype for |abg_stored_distance|@>
{
    double mr, mt;
    double dev;
    struct measure_type old_mm;
    struct invert_type old_rr;

    abg_sphere_mr_mt(a, b, g, ur1, ut1, uru, utu, &mr, &mt);

    Get_Calc_State(&old_mm, &old_rr);
    RR.slab.a = a;
    RR.slab.b = (b < 1e-6) ? 1e-6 : b;
    RR.slab.g = g;

    dev = measurement_deviation(mr, mt);

    Set_Calc_State(old_mm, old_rr);

    return dev;
}

@ |abg_sphere_mr_mt| computes the sphere-corrected forward-model predicted
values $(M_R, M_T)$ for pre-computed raw RT values without lost-light
corrections.  Lost light is excluded (set to zero) so that the result
depends only on sphere geometry and optical parameters, not on Monte Carlo
estimates.  The adaptive-grid subdivision uses this lost-light-free
prediction.

@<Prototype for |abg_sphere_mr_mt|@>=
void abg_sphere_mr_mt(double a, double b, double g,
                      double ur1, double ut1, double uru, double utu,
                      double *mr, double *mt)

@ @<Definition for |abg_sphere_mr_mt|@>=
    @<Prototype for |abg_sphere_mr_mt|@>
{
    double Ru, Tu, dev;
    struct measure_type old_mm;
    struct invert_type old_rr;

    Get_Calc_State(&old_mm, &old_rr);

    RR.slab.a = a;
    RR.slab.b = (b < 1e-6) ? 1e-6 : b;
    RR.slab.g = g;

    MM.lost_r.direct = 0.0;
    MM.lost_t.direct = 0.0;
    MM.lost_r.diffuse = 0.0;
    MM.utu_lost = 0.0;
    MM.lost_t.diffuse = 0.0;

    Sp_mu_RT_Flip(MM.flip_sample,
             RR.slab.n_top_slide, RR.slab.n_slab, RR.slab.n_bottom_slide,
             RR.slab.b_top_slide, RR.slab.b,      RR.slab.b_bottom_slide,
             RR.slab.cos_angle, &Ru, &Tu);

    CALCULATING_GRID = 1;
    Calculate_Distance_With_Corrections(ur1, ut1, Ru, Tu, uru, utu, mr, mt, &dev);
    CALCULATING_GRID = 0;

    Set_Calc_State(old_mm, old_rr);
}

@ Routine to incorporate flipping of sample if needed.  This is pretty
simple.  The assumption is that flipping is handled relative to the
reflection side of the sphere.  Thus even when flipping is needed,
the usual call to |RT()| will result in the correct values for the
reflectances.  The transmission values can then be calculated by
swapping the top and bottom slides.

Technically, the value of slab should be |const| but it is not so that
we don't pay a copying overhead whenever |flip| is false (the usual case).

@<Prototype for |RT_Flip|@>=
void RT_Flip(int flip, int n, struct AD_slab_type * slab, double *UR1, double *UT1,
             double *URU, double *UTU)

@ @<Definition for |RT_Flip|@>=
    @<Prototype for |RT_Flip|@>
{
    double correct_UR1, correct_URU;
    RT(n, slab, UR1, UT1, URU, UTU);
    if (flip) {
        correct_UR1 = *UR1;
        correct_URU = *URU;
        SWAP(slab->n_top_slide, slab->n_bottom_slide)
        SWAP(slab->b_top_slide, slab->b_bottom_slide)
        RT(n, slab, UR1, UT1, URU, UTU);
        SWAP(slab->n_top_slide, slab->n_bottom_slide)
        SWAP(slab->b_top_slide, slab->b_bottom_slide)
        *UR1 = correct_UR1;
        *URU = correct_URU;
    }
}

@*1 Calculating R and T.


|Calculate_Distance| returns the distance between the measured
values in |MM| and the calculated values for the current
guess at the optical properties.  It
assumes that the everything in the local variables |MM| and |RR| have
been set appropriately.

@<Prototype for |Calculate_Distance|@>=
void Calculate_Distance(double *M_R, double *M_T, double *deviation)

@ @<Definition for |Calculate_Distance|@>=
    @<Prototype for |Calculate_Distance|@>
{
    double Ru, Tu, ur1, ut1, uru, utu;

    if (RR.slab.b <= 1e-6 )
        RR.slab.b = 1e-6;

    RT_Flip(MM.flip_sample, RR.method.quad_pts, &RR.slab, &ur1, &ut1, &uru, &utu);

    Sp_mu_RT_Flip(MM.flip_sample,
             RR.slab.n_top_slide, RR.slab.n_slab, RR.slab.n_bottom_slide,
             RR.slab.b_top_slide, RR.slab.b,      RR.slab.b_bottom_slide,
             RR.slab.cos_angle, &Ru, &Tu);

    if ((!CALCULATING_GRID && Debug(DEBUG_ITERATIONS)) ||
        ( CALCULATING_GRID && Debug(DEBUG_GRID_CALC)))
            fprintf(stderr, "        ");

    Calculate_Distance_With_Corrections(ur1,ut1,Ru,Tu,uru,utu,M_R,M_T,deviation);
}

@ This is the routine that actually finds the distance.  I have factored
this part out so that it can be used by both the simplex objective functions
and the adaptive-grid ranking helpers.

|Ru| and |Tu| refer to the unscattered (collimated) reflection and transmission.

The only tricky part is to remember that the we are trying to match the
measured values.  The measured values are affected by sphere parameters
and light loss.  Since the values |UR1| and |UT1| are for an infinite slab
sample with no light loss, the light loss out the edges must be subtracted.
It is these values that are used with the sphere formulas to convert the
modified |UR1| and |UT1| to values for |*M_R| and |*M_T|.

@<Prototype for |Calculate_Distance_With_Corrections|@>=
void Calculate_Distance_With_Corrections(
                double UR1, double UT1,
                double Ru,  double Tu,
                double URU, double UTU,
                double *M_R, double *M_T, double *dev)

@ @<Definition for |Calculate_Distance_With_Corrections|@>=
    @<Prototype for |Calculate_Distance_With_Corrections|@>
{
    @<Determine calculated light to be used@>@;

    switch (MM.num_spheres) {
        case 0:
            @<Calc |M_R| and |M_T| for no spheres@>@;
            break;

        case 1:
            if (MM.method == COMPARISON) {
                @<Calc |M_R| and |M_T| for dual beam sphere@>@;
            } else {
                @<Calc |M_R| for single beam sphere@>@;
                @<Calc |M_T| for single beam sphere@>@;
            }break;

        case 2:
            @<Calc |M_R| and |M_T| for two spheres@>@;
            break;

        default:
            fprintf(stderr, "Bad number of spheres = %d\n", MM.num_spheres);
            exit(EXIT_FAILURE);
    }

    @<Calculate the deviation@>@;
    @<Print diagnostics@>@;
}

@ The calculated values for |M_R| and |M_T| must be adapted to match the measurements.
The diffuse light |URU| and |UTU| are used to determine the gain from the sphere.
They're only modified by the lost light calculation.
All values can become slightly negative because the Monte Carlo is noisy.
Negative values are set to zero.

@<Determine calculated light to be used@>=
    double UR1_calc, UT1_calc, URU_calc, UTU_calc, URU_t_calc;

    URU_calc = URU - MM.lost_r.diffuse;
    if (!SKIP_DISTANCE_CLAMP && URU_calc < 0) URU_calc = 0;

    UTU_calc = UTU - MM.utu_lost;
    if (!SKIP_DISTANCE_CLAMP && UTU_calc < 0) UTU_calc = 0;

@ The transmission sphere bounces light off the sample too, and its gain needs
the diffuse reflectance that survives its own sample port rather than the
reflection sphere port.  The two agree whenever the ports do, so this changes
nothing for the many one-sphere files that describe the same port twice.  With
two spheres the ports always agree, but the lost light still differs when there
is a slide on only one side of the sample.

@<Determine calculated light to be used@>=
    URU_t_calc = URU - MM.lost_t.diffuse;
    if (!SKIP_DISTANCE_CLAMP && URU_t_calc < 0) URU_t_calc = 0;

@ The measurements for |UR1| and |UT1| need to be modified to accommodate light that
misses the detector either because it is intentionally not collected
(unscattered light) or it leaks out (lost light).  Since none of the light
that leaks out could be unscattered light, these two are independent
of one another.

@<Determine calculated light to be used@>=
    UR1_calc = UR1 - (1.0 - MM.fraction_of_ru_in_mr) * Ru - MM.lost_r.direct;
    if (!SKIP_DISTANCE_CLAMP && UR1_calc < 0) UR1_calc = 0;

    UT1_calc = UT1 - (1.0 - MM.fraction_of_tu_in_mt) * Tu - MM.lost_t.direct;
    if (!SKIP_DISTANCE_CLAMP && UT1_calc < 0) UT1_calc = 0;

@ When no spheres are used, then no corrections can or need to
be made.  The lost light estimates in |MM.lost_r.direct| and |MM.lost_t.direct|
should be zero and so the values for |UR1_calc| and |UT1_calc|
properly account for the presence or absence of unscattered light.

@<Calc |M_R| and |M_T| for no spheres@>=
{
    *M_R = UR1_calc;
    *M_T = UT1_calc;
}

@*2 Reflectance measurement for one sphere.

The total reflection from a slab may be broken down into light that has and has
not been scattered.  The total reflectance for normal incidence on an infinite slab is
denoted by van de Hulst by {\tt UR1}.  To track integrating sphere corrections, this
is separated into scattered and  unscattered parts.
$$
{\tt UR1} = R_\unscat + R_\scat
$$
{\tt UR1} is calculated from the current guess of optical properties, but we can also
calculate $R_\unscat$ by setting $\mu_s=0$ which means that the albedo is zero. Assuming
the incident power is $P_i$ then the scattered light in the sphere $P_{ss}$ and the
unscattered light in the sphere $P_{su}$ start as
$$
P_{ss} = ({\tt UR1} - R_\unscat) P_i
    \qquad\hbox{\it and}\qquad
P_{su} =  R_\unscat P_i
$$

@ Light that is lost.

In an experiment, the scattered light in the sphere will be reduced by any light that
leaks out.  This is determined by doing a Monte Carlo simulation to determine ${\tt UR1}_\lost$
or how much light is scattered within the sample and escapes outside the sphere. Since
the only way that light may be lost is through scattering, this does not affect the
unscattered fraction.

The fraction of unscattered light collected by the sphere $f_\unscat$ is
determined by the experimentalist. The unscattered reflected light can aligned so that
it bounces off the sample and exits completely through the entrance port so that
$f_\unscat=0$.  Alternatively, the beam may be incident on the sample at an
angle so that the unscattered light will bounce and remain completely within
the sphere so that $f_\unscat=1$.
$$
P_{ss} = ({\tt UR1} - {\tt UR1}_\unscat-R_\lost) P_i
    \qquad\hbox{\it and}\qquad
P_{su} =  f_\unscat R_\unscat P_i
$$

@ Incident light that misses the sample.

In an experiment, a fraction $f_\miss$ of the incident beam might miss the sample
and hit the sphere wall instead.  In this case, both $R_{ss}$ and $R_{su}$ are affected.
Typically the beam is much smaller than the sample and $f_\miss=0$, however sometimes
the beam diverges too much and some of the beam hits the wall. After hitting the sphere
wall then $f_\miss r_w$ will be added to the scattered light in the sphere. However,
now only $(1-f_\miss)$ hits the sample directly, both the scattered and
unscattered light in the sphere must be adjusted accordingly.  So in the
unusual case of non-zero $f_\miss$, we have
$$
R_{ss} = (1-f_\miss) ({\tt UR1} - R_\unscat - {\tt UR1}_\lost)P_i + f_\miss r_w P_i
    \qquad\hbox{\it and}\qquad
R_{su} = (1-f_\miss) f_\unscat R_\unscat P_i
$$

@ Reflectance with baffle.

When a baffle blocks light from passing directly between the sample to the detector then
the light reflected by the sample must bounce once.  Some of the light will be
reflected by the sphere walls, but some may be reflected by the third port. The
weighted reflectance of the first bounce is
$$
r_\first=(1-a_t) r_w + a_t r_t
$$
We can safely assume that the fraction of light generated by $f_\miss$ will
originate close enough to the sample that a baffle, if present, will prevent light
from directly reaching the detector.  The scattered light in the sphere after
the first bounce will be
$$
P_{ss} = r_\first \left[(1-f_\miss) ({\tt UR1} - R_\unscat - R_\lost) + f_\miss r_w\right] P_i
$$
All unscattered reflectance that is collected must hit the sphere wall (otherwise it
would exit through the entrance port and not be collected!).  This means
that the correction in $r_\first$ for the entrance port is not needed and the
unreflected light can just be multiplied by $r_w$
$$
P_{su} =  r_w (1-f_\miss) f_\unscat R_\unscat P_i
$$
The last step is to account for the sphere gain. The sample is held in the sample port
and the entrance port is empty.  The total reflection for diffuse illumination of the
sample is {\tt URU}.  This quantity must also be corrected for light that is not
collected by the sphere ${\tt UR1}_\lost$.  The gain for such a sphere is
$G({\tt URU}-{\tt URU}_\lost,0)$.  Finally,
$$
P_s = [a_d (1-r_d)] \cdot G({\tt URU}-{\tt URU}_\lost,0)\left[P_{ss}+P_{su}\right]
$$

@ The reflection standard.

We let ${\tt UR1}=s_{\rm direct}$, ${\tt URU}=s_{\rm diffuse}$, $R_\unscat=0$, $R_\lost=0$ to get
$$
P_\std = [a_d (1-r_d)] \cdot r_\first \left[(1-f_\miss) s_{\rm direct} + f_\miss r_w\right] G(s_{\rm diffuse},0) P_i
$$
Both are $r_\std$ unless the port has a wall.

@ The open port.

We let ${\tt UR1}=0$, ${\tt URU}=e$, $R_\unscat=0$, $R_\lost=0$ to get
$$
P_0 = [a_d (1-r_d)] \cdot r_\first f_\miss r_w G(e,0) P_i
$$
The beam never touches the wall of the port, and so nothing is reflected by an empty port.

@ The single reflectance sphere.

For a sphere without a baffle, light from the sample can reach the detector
directly.  The first bounce is not needed, and $r_\first=s(a_s,\rdiffuse)$ for whatever is
in the sample port.  Light that hits the wall first reaches everything in the sphere,
so $r_\first$ is replaced by $r_\wall=1$ for $f_\miss r_w$ in all three equations above.
We, of course, assume that the gain is calculated assuming that no baffle is present.

The incident power $P_i$ and the quantities in square brackets are identical for
$P_s$, $P_\std$, and $P_0$ and cancel in the normalized reflection fraction
$$
M_R = r_\std\cdot{P_s-P_0 \over P_\std - P_0}
$$
In addition, the entrance port is empty and therefore $r_t=0$ and can be omitted
from the $r_\first$ calculation.  This leads to the following code for |M_R|

@<Calc |M_R| for single beam sphere@>=
    double P_std, P, P_0, G, G_0, G_std, P_w, P_ss, P_su;
    struct wall_effect_type port = Wall_Effect(MM);

    UR1_calc = UR1 - Ru - MM.lost_r.direct;
    if (!SKIP_DISTANCE_CLAMP && UR1_calc < 0) UR1_calc = 0;

    G_0      = Gain(REFLECTION_SPHERE, MM, port.empty_r, 0.0);
    G        = Gain(REFLECTION_SPHERE, MM, URU_calc, 0.0);
    G_std    = Gain(REFLECTION_SPHERE, MM, port.standard_diffuse, 0.0);

    P_w      = First_Bounce_From_Wall(REFLECTION_SPHERE, MM) * MM.f_r * MM.rw_r;
    P_std    = First_Bounce(REFLECTION_SPHERE, MM, port.standard_diffuse, 0);
    P_std   *= port.standard_direct * (1-MM.f_r);
    P_std    = G_std * (P_std + P_w);
    P_0      = G_0 * P_w;
    P_ss = First_Bounce(REFLECTION_SPHERE, MM, URU_calc, 0) * UR1_calc * (1-MM.f_r) + P_w;
    P_su = MM.rw_r * (1-MM.f_r) * MM.fraction_of_ru_in_mr * Ru;
    P = G * (P_ss + P_su);

    *M_R     = MM.rstd_r * (P - P_0)/(P_std - P_0);

    if (Debug(DEBUG_SPHERE_GAIN) && !CALCULATING_GRID) {
        double G_none, P_none, M_none;
        G_none = Gain(REFLECTION_SPHERE, MM, URU, 0.0);
        P_none = G_none * (P_ss + P_su);
        M_none = MM.rstd_r * (P_none - P_0)/(P_std - P_0);
        fprintf(stderr, "SPHERE: REFLECTION\n");
        fprintf(stderr, "SPHERE:       baffle = %d\n", MM.baffle_r);
        fprintf(stderr, "SPHERE:       R_u collected = %5.1f%%\n", MM.fraction_of_ru_in_mr*100);
        fprintf(stderr, "SPHERE:       hits sphere wall first = %5.1f%%\n", MM.f_r*100);
        fprintf(stderr, "SPHERE:       UR1 = %7.3f   UR1_calc = %7.3f\n", UR1, UR1_calc);
        fprintf(stderr, "SPHERE:       URU = %7.3f   URU_calc = %7.3f\n", URU, URU_calc);
        fprintf(stderr, "SPHERE:       R_u = %7.3f\n", Ru);
        fprintf(stderr, "SPHERE:       G_0 = %7.3f        P_0 = %7.3f\n", G_0, P_0);
        fprintf(stderr, "SPHERE:         G = %7.3f          P = %7.3f\n", G, P);
        if (MM.lost_r.diffuse>0)
            fprintf(stderr, "SPHERE: G_no_lost = %7.3f  P_no_lost = %7.3f\n", G_none, P_none);
        fprintf(stderr, "SPHERE:     G_cal = %7.3f      P_cal = %7.3f\n", G_std, P_std);
        if (MM.lost_r.diffuse>0)
            fprintf(stderr, "SPHERE: M_no_lost = %7.3f\n", M_none);
        fprintf(stderr, "SPHERE:       M_R = %7.3f\n", *M_R);
    }

@*2 Transmittance measurement for one sphere.

Like in the reflection case, the total transmission can be split into unscattered transmission and
scattered transmission,
$$
UT1=T_u + T_s
$$
We define $P_{ss}$ as the scattered light in the sphere and $P_{su}$ as the unscattered
light in the sphere for an incident power $P_i$
$$
P_{ss} = ({\tt UT1} - T_u)P_i
    \qquad\hbox{\it and}\qquad
P_{su} = f_\unscat T_u P_i
$$

The unscattered light collection is affected by the configuration of the sphere.
When transmission measurements are made, the third port (opposite the sample port
in the sphere) is typically filled with a known standard. However, the third port
might also be left open so that all the unscattered light exits and only scattered
light is collected.  If the port is closed $f_\unscat=1$ and if it is open $f_\unscat=0$.

The scattered light will be reduced by {\tt UT1}$_\lost$, including this lost light gives
$$
P_{ss} = ({\tt UT1} - T_u - T_\lost)P_i
    \qquad\hbox{\it and}\qquad
P_{su} = f_\unscat T_u P_i
$$

@ The baffling case of transmission.

If there is no baffle then we set $r_\first=s(a_s,\rdiffuse)$ and calculate the gain assuming no baffle.

When a baffle is present, then scattered light from the sample cannot reach
the detector without a bounce.  This weighted reflection is given by
$$
r_\first= (1-a_t) r_w + a_t r_t
$$
The unscattered light can only be reflected by the third port, so
$$
P_{ss} = r_\first ({\tt UT1} - T_u - T_\lost) P_i
    \qquad\hbox{\it and}\qquad
P_{su} = r_t f_\unscat T_u P_i
$$
The last step is to account for the sphere gain. The sample is held in the sample port
and the third port reflects $r_t$.  The total reflection for diffuse illumination of the
sample is {\tt URU}.  This quantity must also be corrected for light that is not
collected by the sphere ${\tt UR1}_\lost$.  The gain for such a sphere is
$G({\tt URU}-{\tt URU}_\lost,r_t)$.  Finally,
$$
P_s = G({\tt URU} - {\tt URU}_\lost, r_t) (P_{ss}+P_{su})
$$

@ The 100\% transmission measurement.

The measured transmittance is the signal with the sample divided by the signal when
nothing is in the sample port
$$
M_T = {P_s - P_0 \over P_\cal - P_0}
$$
where $P_0$ is the dark signal, which is zero for calculation purposes.  Therefore an
empty sample port has $M_T=1$, just as it does with two spheres.

With an empty sample port the beam crosses the sphere and is reflected by whatever is in
the third port.  If its reflectance is $r_\cal$ then
$$
P_\cal = r_\cal G(e', r_\cal) P_i
$$
where $e'$ is zero unless the sample port has a wall.
The values of $r_t$ and $r_\cal$ come from |Third_Port|.

@ Collecting everything together.

$$
M_T = {P_s \over P_\cal} = {G({\tt URU} - {\tt URU}_\lost, r_t) \over r_\cal G(e', r_\cal)}{P_{ss}+P_{su} \over P_i}
$$
or
$$
M_T = {r_\first ({\tt UT1} - T_u - T_\lost) + r_t f_\unscat T_u \over r_\cal}\cdot
{G({\tt URU} - {\tt URU}_\lost, r_t) \over G(e', r_\cal)}
$$

@<Calc |M_T| for single beam sphere@>=
{
    double r_cal, r_third, r_first, P_su, P_ss, P_cal;

    Third_Port(MM, &r_third, &r_cal);
    r_first = First_Bounce(TRANSMISSION_SPHERE, MM, URU_t_calc, r_third);

    UT1_calc = UT1 - Tu - MM.lost_t.direct;
    if (!SKIP_DISTANCE_CLAMP && UT1_calc < 0) UT1_calc = 0;

    G = Gain(TRANSMISSION_SPHERE, MM, URU_t_calc, r_third);
    G_std = Gain(TRANSMISSION_SPHERE, MM, Wall_Effect(MM).empty_t, r_cal);

    P_su = r_third * Tu * MM.fraction_of_tu_in_mt;
    P_ss = r_first * UT1_calc;
    
    P_cal = r_cal * G_std;
    *M_T  = (P_su + P_ss) * G/P_cal;

    if (Debug(DEBUG_SPHERE_GAIN) && !CALCULATING_GRID) {
        double G_none, P_none, M_none;
        G_none = Gain(TRANSMISSION_SPHERE, MM, URU, 0.0);
        P_none = (P_ss + P_su);
        M_none = (P_su + P_ss) * G_none/P_cal;
        fprintf(stderr, "SPHERE: TRANSMISSION\n");
        fprintf(stderr, "SPHERE:       baffle = %d\n", MM.baffle_t);
        fprintf(stderr, "SPHERE:       T_u collected = %5.1f%%\n", MM.fraction_of_tu_in_mt*100);
        fprintf(stderr, "SPHERE:       UR1 = %7.3f   UR1_calc = %7.3f\n", UR1, UR1_calc);
        fprintf(stderr, "SPHERE:       URU = %7.3f URU_t_calc = %7.3f\n", URU, URU_t_calc);
        fprintf(stderr, "SPHERE:       UT1 = %7.3f   UT1_calc = %7.3f\n", UT1, UT1_calc);
        fprintf(stderr, "SPHERE:       T_u = %7.3f\n", Tu);
        fprintf(stderr, "SPHERE:         G = %7.3f          P = %7.3f\n", G, P_su+P_ss);
        if (MM.lost_r.diffuse>0)
            fprintf(stderr, "SPHERE: G_no_lost = %7.3f  P_no_lost = %7.3f\n", G_none, P_none);
        fprintf(stderr, "SPHERE:     G_cal = %7.3f      P_cal = %7.3f\n", G_std, P_cal);
        fprintf(stderr, "SPHERE:   r_third = %7.3f      r_cal = %7.3f\n", r_third, r_cal);
        fprintf(stderr, "SPHERE:   r_first = %7.3f\n", r_first);
        fprintf(stderr, "SPHERE:       Psu = %7.3f        Pss = %7.3f\n", P_su, P_ss);
        if (MM.lost_r.diffuse>0)
            fprintf(stderr, "SPHERE: M_no_lost = %7.3f\n", M_none);
        fprintf(stderr, "SPHERE:       M_T = %7.3f\n", *M_T);
        fprintf(stderr, "\n");
    }
}

@*2 Dual beam case for one sphere.

@ The dual beam case is different because the sphere efficiency
is equivalent for measurement of light hitting the sample first or
hitting the reference standard first.  The dual beam measurement
should report the ratio of these two reflectance measurements, thereby
eliminating the need to calculate the sphere gain.

The only correction that needs to be made have already been made, namely
subtracting the |UR1| or |UT1| lost light and also accounting for whether
or not unscattered light is collected.

Originally, I had a bunch of calculations trying to account for light
that hits the sphere wall first.  Since the exact details of how a
dual beam spectrometer reports its measurements is unknown, it makes
no sense to try and account for it.

If the ports have walls, then the beam that hits the standard loses some light too.  This assumes that the
sample and the standard are in ports with the same wall.

@<Calc |M_R| and |M_T| for dual beam sphere@>=
{
    *M_R     = UR1_calc;
    if (MM.effect.known && MM.effect.standard_direct > 0)
        *M_R *= MM.rstd_r / MM.effect.standard_direct;
    *M_T     = UT1_calc;
}

@*2 Double integrating spheres.

@ When two integrating spheres are present then the
double integrating sphere formulas are slightly more complicated.

The normalized sphere measurements for two spheres are

$$
M_R = r_\std {R(\rdirect,\rdiffuse,\tdirect,\tdiffuse) - R(0,e,0,0)
\over R(s_{\rm direct},s_{\rm diffuse},0,0) - R(0,e,0,0)}
$$
and
$$
M_T = {T(\rdirect,\rdiffuse,\tdirect,\tdiffuse) - T(0,0,0,0)
                   \over T(0,c,1,t_c) - T(0,e,0,0)}
$$
Without walls $s_{\rm direct}=s_{\rm diffuse}=r_\std$, $e=c=0$, and $t_c=1$.

|T_0| is always zero because no light passes through a sample with |UT1=UTU=0|, and
|R_0| is zero unless one has explicitly set the fraction |m.f_r| to be non-zero.

Unscattered light is treated exactly as it is for one sphere.  When the sample port is empty
all the light is unscattered, and it is reflected by $r_\cal$ in the third port
of the second sphere.  Therefore the 100\% measurement is
$$
T(0,c,1,t_c) = \hbox{\it signal for } \rdirect=\tdirect=0,\quad R_u=0,\quad T_u=1,
\quad \rdiffuse=c,\quad \tdiffuse=t_c,\quad r_t'=r_\cal
$$
If the third port is open while the sample is measured, then the unscattered light is lost
and $r_t'=0$.  Before version 4 all the light was treated as if it were scattered and
the third port of the second sphere was always open.

The spheres are assumed to be pushed together when the sample is removed, so that no light escapes between them.

@<Calc |M_R| and |M_T| for two spheres@>=
{
double R_0, R_std, T_100, r_third, r_cal, Ru_calc, Tu_calc;
struct wall_effect_type port = Wall_Effect(MM);

Third_Port(MM, &r_third, &r_cal);

UR1_calc = UR1 - Ru - MM.lost_r.direct;
if (!SKIP_DISTANCE_CLAMP && UR1_calc < 0) UR1_calc = 0;

UT1_calc = UT1 - Tu - MM.lost_t.direct;
if (!SKIP_DISTANCE_CLAMP && UT1_calc < 0) UT1_calc = 0;

Ru_calc = MM.fraction_of_ru_in_mr * Ru;
Tu_calc = MM.fraction_of_tu_in_mt * Tu;

R_0   = Two_Sphere_R(MM, 0, port.empty_r, port.empty_t, 0, 0, 0, 0, 0);
R_std = Two_Sphere_R(MM, port.standard_direct, port.standard_diffuse, port.empty_t, 0, 0, 0, 0, 0);
T_100 = Two_Sphere_T(MM, 0, port.joined_r, port.joined_t, 0, port.joined_through, 0, 1, r_cal);

*M_R = MM.rstd_r * (Two_Sphere_R(MM, UR1_calc, URU_calc, URU_t_calc, UT1_calc, UTU_calc,
                                 Ru_calc, Tu_calc, r_third) - R_0) / (R_std - R_0);
*M_T = Two_Sphere_T(MM, UR1_calc, URU_calc, URU_t_calc, UT1_calc, UTU_calc,
                    Ru_calc, Tu_calc, r_third) / T_100;
}

@ Every measurement that was given counts.  When there are more measurements than unknowns the
search finds the best compromise, and the size of the deviation tells whether
the measurements are consistent.  The unscattered transmission is not included because it
depends only on the optical thickness; |Inverse_RT| checks it afterwards.

@<Calculate the deviation@>=
    *dev = measurement_deviation(*M_R, *M_T);

@ The adaptive grid uses this too.

@<Definition for |measurement_deviation|@>=
static double one_deviation(double calculated, double measured)
{
    if (RR.metric == L2_SCALED)
        return scaled_l2_component(calculated, measured);
    if (RR.metric == RELATIVE)
        return fabs(measured - calculated) / (measured + ABIT);
    return fabs(measured - calculated);
}

static double measurement_deviation(double M_R, double M_T)
{
    int given = Measurements_Given(MM);
    double dev = 0;

    if (given & GIVEN_M_R)
        dev += one_deviation(M_R, MM.m_r);
    if (given & GIVEN_M_T)
        dev += one_deviation(M_T, MM.m_t);
    return dev;
}

@ This is here so that I can figure out why the program is not converging.
  This is a little convoluted so that the global constants at the top of
  this file interact properly.

@<Print diagnostics@>=
if ((Debug(DEBUG_ITERATIONS) && !CALCULATING_GRID) || @|
    (Debug(DEBUG_GRID_CALC)  &&  CALCULATING_GRID)) {
    fprintf(stderr, "%10.5f %10.4f %10.5f |", RR.slab.a, RR.slab.b, RR.slab.g);
    fprintf(stderr, " %10.5f %10.5f |", MM.m_r, *M_R);
    fprintf(stderr, " %10.5f %10.5f |", MM.m_t, *M_T);
    fprintf(stderr, "%10.3f\n", *dev);
}

@ @<Prototype for |Find_AG_fn|@>=
double Find_AG_fn(double x[])

@ @<Definition for |Find_AG_fn|@>=
    @<Prototype for |Find_AG_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.a = x[1];
    RR.slab.g = x[2];
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ @<Prototype for |Find_AB_fn|@>=
double Find_AB_fn(double x[])

@ @<Definition for |Find_AB_fn|@>=
    @<Prototype for |Find_AB_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.a = x[1];
    RR.slab.b = x[2];
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ @<Prototype for |Find_Ba_fn|@>=
double Find_Ba_fn(double x)

@ This is tricky only because the value in |RR.slab.b| is used to hold the
value of |bs| or $d \cdot \mu_s$.  It must be switched to the correct value
for the optical thickness and then switched back at the end of the routine.

@<Definition for |Find_Ba_fn|@>=
    @<Prototype for |Find_Ba_fn|@>
{
    double m_r,m_t,deviation,ba,bs;

    bs        = RR.slab.b;
    ba        = bcalc2b(x);
    RR.slab.b = ba+bs;
    RR.slab.a = bs/(ba+bs);

    Calculate_Distance(&m_r,&m_t,&deviation);

    RR.slab.b = bs;
    return deviation;
}

@ See the comments for the |Find_Ba_fn| routine above.  Play the same trick
but use |ba|.

@<Prototype for |Find_Bs_fn|@>=
double Find_Bs_fn(double x)

@ @<Definition for |Find_Bs_fn|@>=
    @<Prototype for |Find_Bs_fn|@>
{
    double m_r,m_t,deviation,ba,bs;

    ba        = RR.slab.b;
    bs        = bcalc2b(x);
    RR.slab.b = ba+bs;
    RR.slab.a = bs/(ba+bs);

    Calculate_Distance(&m_r,&m_t,&deviation);

    RR.slab.b = ba;
    return deviation;
}

@ @<Prototype for |Find_A_fn|@>=
double Find_A_fn(double x)

@ @<Definition for |Find_A_fn|@>=
    @<Prototype for |Find_A_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.a = acalc2a(x);
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ @<Prototype for |Find_B_fn|@>=
double Find_B_fn(double x)

@ @<Definition for |Find_B_fn|@>=
    @<Prototype for |Find_B_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.b = bcalc2b(x);
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ The scattering coefficient is either known, or it follows from a known
reduced scattering coefficient and the anisotropy, $\mu_s=\mu_s'/(1-g)$.

@<Prototype for |Scattering_Depth|@>=
double Scattering_Depth(struct invert_type r, double g)

@ @<Definition for |Scattering_Depth|@>=
    @<Prototype for |Scattering_Depth|@>
{
    if (r.default_bs != UNINITIALIZED)
        return r.default_bs;
    if (r.default_bsp != UNINITIALIZED)
        return r.default_bsp / (1 - g);
    return 0;
}

@ When the reduced scattering coefficient and one of |a|, |b|, or $\mu_a$ are known, then the
anisotropy determines everything else.  This sets the albedo and optical thickness for a particular
anisotropy.  It does nothing and returns false when the scattering coefficient does not depend on |g|.

@<Prototype for |Hold_Musp|@>=
int Hold_Musp(struct invert_type *r, double g)

@ @<Definition for |Hold_Musp|@>=
    @<Prototype for |Hold_Musp|@>
{
    double bs;

    if (r->default_bs != UNINITIALIZED || r->default_bsp == UNINITIALIZED)
        return FALSE;

    bs = Scattering_Depth(*r, g);
    if (r->default_a != UNINITIALIZED && r->default_b == UNINITIALIZED) {
        r->slab.a = r->default_a;
        r->slab.b = (r->default_a > 0) ? bs / r->default_a : HUGE_VAL;
    } else if (r->default_b != UNINITIALIZED && r->default_a == UNINITIALIZED && !isinf(r->default_b)) {
        r->slab.b = r->default_b;
        r->slab.a = (bs < r->default_b) ? bs / r->default_b : 1;
    } else if (r->default_ba != UNINITIALIZED && r->default_a == UNINITIALIZED && r->default_b == UNINITIALIZED) {
        r->slab.b = r->default_ba + bs;
        r->slab.a = (r->slab.b > 0) ? bs / r->slab.b : 0;
    } else
        return FALSE;
    return TRUE;
}

@ @<Prototype for |Find_G_fn|@>=
double Find_G_fn(double x)

@ @<Definition for |Find_G_fn|@>=
    @<Prototype for |Find_G_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.g = gcalc2g(x);
    Hold_Musp(&RR, RR.slab.g);
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ @<Prototype for |Find_BG_fn|@>=
double Find_BG_fn(double x[])

@ @<Definition for |Find_BG_fn|@>=
    @<Prototype for |Find_BG_fn|@>
{
    double m_r,m_t,deviation;
    RR.slab.b = x[1];
    RR.slab.g = x[2];
    RR.slab.a = RR.default_a;
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ For this function the first term |x[1]| will contain the value of
$\mu_s d$, the second term will contain the anisotropy.  Of course the
first term is in the bizarre calculation space and needs to be
translated back into normal terms before use.  We just at the scattering
back on and voil{\'a} we have a useable value for the optical depth.

@<Prototype for |Find_BaG_fn|@>=
double Find_BaG_fn(double x[])

@ @<Definition for |Find_BaG_fn|@>=
    @<Prototype for |Find_BaG_fn|@>
{
    double m_r,m_t,deviation,bs;

    RR.slab.g = gcalc2g(x[2]);
    bs = Scattering_Depth(RR, RR.slab.g);

    RR.slab.b = bcalc2b(x[1])+bs;
    if (RR.slab.b<=0 )
        RR.slab.a = 0;
    else
        RR.slab.a = bs/RR.slab.b;

    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ @<Prototype for |Find_BsG_fn|@>=
double Find_BsG_fn(double x[])

@ @<Definition for |Find_BsG_fn|@>=
    @<Prototype for |Find_BsG_fn|@>
{
    double m_r,m_t,deviation;

    RR.slab.b = bcalc2b(x[1])+RR.default_ba;
    if (RR.slab.b<=0 )
        RR.slab.a = 0;
    else
        RR.slab.a = 1.0 - RR.default_ba/RR.slab.b;

    RR.slab.g = gcalc2g(x[2]);
    Calculate_Distance(&m_r,&m_t,&deviation);
    return deviation;
}

@ Routine to figure out if the light loss exceeds what is
physically possible.  Returns the descrepancy betweent the
current values and the maximum possible values for the the
measurements |m_r| and |m_t|.

@<Prototype for |maxloss|@>=
double maxloss(double f)

@ @<Definition for |maxloss|@>=
    @<Prototype for |maxloss|@>
{
    struct measure_type m_old;
    struct invert_type r_old;
    double m_r, m_t, deviation;

    Get_Calc_State(&m_old, &r_old);

    RR.slab.a = 1.0;
    MM.lost_r.direct *= f;
    MM.lost_t.direct *= f;

    Calculate_Distance(&m_r,&m_t,&deviation);

    Set_Calc_State(m_old, r_old);
    deviation = ( (MM.m_r + MM.m_t) - ( m_r + m_t ) );

    return deviation;
}

@ This checks the two light loss values |ur1_loss| and |ut1_loss|
to see if they exceed what is physically possible.  If they do, then
these values are replaced by a couple that are the maximum possible
for the current values in |m| and |r|.

@<Prototype for |Max_Light_Loss|@>=
void Max_Light_Loss(struct measure_type m, struct invert_type r,
                    double *ur1_loss, double *ut1_loss)

@ @<Definition for |Max_Light_Loss|@>=
    @<Prototype for |Max_Light_Loss|@>
{
    struct measure_type m_old;
    struct invert_type r_old;

    *ur1_loss = m.lost_r.direct;
    *ut1_loss = m.lost_t.direct;

    if (Debug(DEBUG_LOST_LIGHT))
        fprintf(stderr, "\nlost before ur1=%7.5f, ut1=%7.5f\n", *ur1_loss, *ut1_loss);

    Get_Calc_State(&m_old, &r_old);

    Set_Calc_State(m, r);

    if (maxloss(1.0) * maxloss(0.0) < 0) {
        double frac;
        frac = zbrent(maxloss,0.00,1.0,0.001);

        *ur1_loss = m.lost_r.direct * frac;
        *ut1_loss = m.lost_t.direct * frac;
    }

    Set_Calc_State(m_old, r_old);
    if (Debug(DEBUG_LOST_LIGHT))
        fprintf(stderr, "lost after  ur1=%7.5f, ut1=%7.5f\n", *ur1_loss, *ut1_loss);
}
