@** IAD Types.
This file has no routines.  It is responsible for creating
the header file \.{iad\_type.h} and nothing else.

@(iad_type.h@>=

@h

@<Structs to export from IAD Types@>@;

@
@d FIND_A 0
@d FIND_B 1
@d FIND_AB 2
@d FIND_AG 3
@d FIND_AUTO 4
@d FIND_BG 5
@d FIND_BaG 6
@d FIND_BsG 7
@d FIND_Ba 8
@d FIND_Bs 9
@d FIND_G 10
@d FIND_B_WITH_NO_ABSORPTION 11
@d FIND_B_WITH_NO_SCATTERING 12
@d FIND_NOTHING 13

@d RELATIVE 0
@d ABSOLUTE 1
@d L2_SCALED 2

@d COLLIMATED 1.0
@d DIFFUSE 0.0

@d FALSE 0
@d TRUE 1

@d IAD_MAX_ITERATIONS            200
@d BIG_A_CALC_VALUE              999999.0
@d SMALL_A_CALC_VALUE            0.00001
@d MAX_ABS_G                     0.999999

@ We need error codes for this silly program.

@d IAD_NO_ERROR                  0

@d IAD_TOO_MANY_ITERATIONS       1

@d IAD_AS_NOT_VALID              16
@d IAD_AE_NOT_VALID              17
@d IAD_AD_NOT_VALID              18
@d IAD_RW_NOT_VALID              19
@d IAD_RD_NOT_VALID              20
@d IAD_RSTD_NOT_VALID            21

@d IAD_GAMMA_NOT_VALID           22
@d IAD_F_NOT_VALID               23
@d IAD_BAD_PHASE_FUNCTION        24

@d IAD_QUAD_PTS_NOT_VALID        25
@d IAD_BAD_G_VALUE               26
@d IAD_TOO_MANY_LAYERS           27

@d IAD_MEMORY_ERROR              28
@d IAD_FILE_ERROR                29

@d IAD_EXCESSIVE_LIGHT_LOSS      30
@d IAD_RT_LT_MINIMUM             31

@d IAD_MR_TOO_SMALL              32
@d IAD_MR_TOO_BIG                33
@d IAD_MT_TOO_SMALL              34
@d IAD_MT_TOO_BIG                35
@d IAD_MU_TOO_SMALL              36
@d IAD_MU_TOO_BIG                37
@d IAD_TOO_MUCH_LIGHT            38
@d IAD_TSTD_NOT_VALID            39

@ |IAD_TOO_MANY_ITERATIONS| means exactly what it says: the search ran into
|IAD_MAX_ITERATIONS|.  It used to be the catch-all for every failure, so a
search that gave up after forty iterations still claimed it had run too
many.  The two codes below cover the searches that stop early.

@d IAD_SEARCH_STALLED            40
@d IAD_MC_DID_NOT_CONVERGE       41

@ A beam wider than the port it has to pass through describes an experiment
that cannot have happened.  If the sample port is the narrower one then part
of the beam missed the sample altogether and the measurement means nothing;
if the entrance port is, then the beam was clipped on its way into the sphere.

@d IAD_BEAM_TOO_BIG_FOR_SAMPLE_PORT    42
@d IAD_BEAM_TOO_BIG_FOR_ENTRANCE_PORT  43

@ With two spheres the sample is sandwiched between them and one hole in the
holder faces each.  It is a single physical aperture, so the two sample port
diameters have to agree even though the sphere diameters need not.

@d IAD_SAMPLE_PORTS_DIFFER             44

@ The transmission sphere's exit port may be any size at all, including none.
Closed over, the whole direct beam lands on the sphere wall, which is one of
the configurations the transmittance derivation is built around.  Open (\.{-C 0}) but
narrower than the beam is the case that cannot work: some of the direct
beam would stay in the sphere.  If the port holds the standard then a wide beam is
allowed, and the standard is assumed to reflect all of it.

@d IAD_BEAM_TOO_BIG_FOR_EXIT_PORT      45

@ A beam has to have a width.  Zero was quietly accepted for years because it
is the value |Initialize_Measure| leaves behind, so every comparison against a
port passed trivially and no geometry was checked at all.

@d IAD_BEAM_NOT_VALID                  46

@ A sample cannot be brighter than one that absorbs nothing.  Subtracting the
lost light asks the sample to have been brighter still, and past a point no
albedo and no optical thickness can oblige: the measurements then lie outside
anything the corrected model can produce.  The search cannot say so --- it
runs to the |a=1| edge, stops there, and reports only that it did not settle
--- so the condition is tested for separately and named.

@d IAD_UNREACHABLE_WITH_LOST_LIGHT     47

@ These describe the request and not the sample.  Two constraints can contradict each other,
for example \.{-a 0.5 -A 1 -F 2}.  Or so little is known that
different samples would match equally well.

@d IAD_CONSTRAINTS_DISAGREE            48
@d IAD_NOT_ENOUGH_KNOWN                49

@ A measurement in a data file can be \.{nan}.

@d IAD_NOT_A_NUMBER                    50

@ A tilted beam moves sideways as it crosses the cylinder made by the wall of a sample port.  If it
hits this wall then some of the light is scattered before it gets to the sample or after it leaves.

@d IAD_BEAM_HITS_PORT_WALL             51

@ A measurement that is missing differs from one that is zero.  A total transmission of
zero means that the sample is opaque, but a missing one says nothing.  The field |given|
in |measure_type| is a sum of these values.

@d GIVEN_M_R                      1
@d GIVEN_M_T                      2
@d GIVEN_M_U                      4

@d UNINITIALIZED                -99

@d DEBUG_A_LITTLE                 1
@d DEBUG_GRID                     2
@d DEBUG_ITERATIONS               4
@d DEBUG_LOST_LIGHT               8
@d DEBUG_BEST_GUESS              16
@d DEBUG_SEARCH                  32
@d DEBUG_GRID_CALC               64
@d DEBUG_SPHERE_GAIN            128
@d DEBUG_EVERY_CALC             256
@d DEBUG_MC                     512
@d DEBUG_ANGLES                1024
@d DEBUG_ANY                      0xFFFFFFFF

@d UNKNOWN                        0
@d COMPARISON                     1
@d SUBSTITUTION                   2

@d MC_NONE                        0
@d MC_USE_EXISTING                1
@d MC_REDO                        2


@ Lost light belongs to a measurement, not to a sample.  The reflectance and
the transmittance are two different experiments: the sample sits on a
different sphere, looks out through a different port, and presents a different
face to it.  Light that misses one sphere has nothing to do with light that
misses the other, so each measurement carries its own pair.

|direct| is the collimated beam that never reaches the sphere; |diffuse| is
the light the sphere threw at the sample and did not get back.  For |M_R| the
beam strikes the top and the reflection sphere floods the top; for |M_T| the
beam still strikes the top --- it always does --- but the transmission sphere
is on the far side and floods the {\it bottom}.  So the two are not one
another mirrored: only the diffuse half turns over.

@s lost_type int

@<Structs to export from IAD Types@>=
typedef struct lost_type {
    double direct;
    double diffuse;
} IAD_lost_type;

@ Each sample port is a short cylinder through the wall of its sphere.  The length is in mm, and zero means
that the wall is too thin to matter.  When the reflectance is |UNINITIALIZED| it is the same as the
reflectance of the sphere wall.

The calibration measurements are affected by these walls too, and |wall_effect_type| says how.  It holds what
the standard and an empty port reflect when they are seen from inside a sphere, and what happens when nothing is
between two spheres.  |MC_Wall_Effect| finds these and |Wall_Effect| explains
where they are used.  They mean nothing when |known| is false.

@s port_wall_type int
@s wall_effect_type int

@<Structs to export from IAD Types@>=
typedef struct port_wall_type {
    double length;
    double reflectance;
} IAD_port_wall_type;

typedef struct wall_effect_type {
    int known;
    double standard_direct, standard_diffuse;
    double empty_r, empty_t;
    double joined_r, joined_t, joined_through;
} IAD_wall_effect_type;

@ Finding the lost light takes several passes.  This is what |MC_Update_Lost|
needs to know about the previous one.  Set everything to zero before the first.

@s lost_history_type int

@<Structs to export from IAD Types@>=
typedef struct lost_history_type {
    int passes;
    int cautious;
    long n_photons;
    double factor;
    double lost[5];
    double change[5];
} IAD_lost_history_type;

@ The idea of the structure |measure_type| is to collect
all the information regarding a single measurement together
in one spot.  No information regarding how the inversion
procedure is supposed to be done is contained in this
structure, unlike in previous incarnations of this program.

|utu_lost| stands apart from the two pairs.  It is diffuse light that crossed
the sample instead of coming back from it, and with one sphere that light is
simply gone --- there is nothing on the far side to return it.  It earns its
keep only when a second sphere is there to catch it and send it back, which is
the $t_s^2$ term in |Gain_11|.

|given| tells which of |m_r|, |m_t|, and |m_u| were measured.  If it is zero then
|Measurements_Given| works it out from the values.

@s measure_type int

@<Structs to export from IAD Types@>=
typedef struct measure_type {
    double slab_index;
    double slab_thickness;

    double slab_top_slide_index;
    double slab_top_slide_b;
    double slab_top_slide_thickness;

    double slab_bottom_slide_index;
    double slab_bottom_slide_b;
    double slab_bottom_slide_thickness;
    double slab_cos_angle;

    int num_spheres;
    int num_measures;
    int method;
    int flip_sample;
    int baffle_r, baffle_t;

    double d_beam;
    double fraction_of_ru_in_mr;
    double fraction_of_tu_in_mt;

    double m_r, m_t, m_u;

    double lambda;
    double as_r, ad_r, at_r, aw_r, rd_r, rw_r, rstd_r, f_r;
    double as_t, ad_t, at_t, aw_t, rd_t, rw_t, rstd_t;
    struct lost_type lost_r;
    struct lost_type lost_t;
    double utu_lost;
    double d_sphere_r, d_sphere_t;
    int given;
    struct port_wall_type wall_r, wall_t;
    struct wall_effect_type effect;
} IAD_measure_type;

@ This describes how the inversion process should proceed
and also contains the results of that inversion process.
The public |a|, |b|, and |g| fields hold the calculated albedo, optical
depth, and anisotropy.  The |mc_simplex_*_step| fields are physical
Monte Carlo re-inversion steps; a zero value asks the search code to use
the cold-start default.

The constraints are in the |default_| fields and are never changed by the search.  The reduced
scattering coefficient has its own field because it does not fix the
scattering coefficient until the anisotropy is known.
|auto_search| is true when the program chose the search, and |extra| is the number of
measurements and constraints beyond those needed to find |a|, |b|, and |g|.

@s invert_type int

@<Structs to export from IAD Types@>=
typedef struct invert_type {
    double a;
    double b;
    double g;

    int found;
    int search;
    int metric;
    double tolerance;
    double MC_tolerance;
    double final_distance;
    int error;

    struct AD_slab_type slab;
    struct AD_method_type method;

    int AD_iterations;
    int MC_iterations;

    double default_a;
    double default_b;
    double default_g;
    double default_ba;
    double default_bs;
    double default_mua;
    double default_mus;

    double mc_simplex_a_step;
    double mc_simplex_b_step;
    double mc_simplex_g_step;

    double default_bsp;
    double default_musp;
    int auto_search;
    int extra;

    } IAD_invert_type;

@ A few types that used to be enums are now ints.

@<Structs to export from IAD Types@>=

typedef int search_type;

typedef int boolean_type;

typedef int illumination_type;

typedef struct guess_t {
    double distance;
    double a;
    double b;
    double g;
    struct lost_type lost_r;
    struct lost_type lost_t;
    double utu_lost;
} guess_type;

extern double FRACTION;
