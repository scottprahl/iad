#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <string.h>

#include "ad_globl.h"
#include "ad_prime.h"
#include "ad_cone.h"
#include "iad_type.h"
#include "iad_util.h"
#include "mc_lost.h"

static void print_usage(int status)
{
    fprintf(stderr, "lost \n\n");
    fprintf(stderr, "lost finds the lost R and T from optical properties and port sizes\n\n");
    fprintf(stderr, "Usage:  lost [options] input\n\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  -a #   albedo (0-1)\n");
    fprintf(stderr, "  -b #   optical thickness (>0)\n");
    fprintf(stderr, "  -B #   beam diameter\n");
    fprintf(stderr, "  -c     only print the calibration that iad would use with port walls\n");
    fprintf(stderr, "           standard in beam, standard in diffuse light,\n");
    fprintf(stderr, "           empty port of reflection sphere, empty port of transmission sphere,\n");
    fprintf(stderr, "           and for -S 2 the empty ports facing each other: light returned to\n");
    fprintf(stderr, "           each sphere, and light getting through\n");
    fprintf(stderr, "  -C     do collimated beam test\n");
    fprintf(stderr, "  -D     do diffuse beam test\n");
    fprintf(stderr, "  -E #   optical depth of top slide (only with -L)\n");
    fprintf(stderr, "  -f     sample is flipped for the transmission measurement (only with -L)\n");
    fprintf(stderr, "  -F #   optical depth of bottom slide (default: same as -E, only with -L)\n");
    fprintf(stderr, "  -g #   scattering anisotropy (-1 to 1)\n");
    fprintf(stderr, "  -h     display help\n");
    fprintf(stderr, "  -i #   light is incident at this angle in degrees\n");
    fprintf(stderr, "  -j #   index of refraction of bottom slide (default: same as -N)\n");
    fprintf(stderr, "  -k #   thickness of bottom slide (default: same as -T)\n");
    fprintf(stderr, "  -K #   reflectance of the port walls (default: 1), see -W\n");
    fprintf(stderr, "  -L     only print the lost light that iad would use\n");
    fprintf(stderr, "           UR1 UT1 URU UTU URU(seen by transmission sphere)\n");
    fprintf(stderr, "           photons are divided between direct and diffuse light\n");
    fprintf(stderr, "  -m     machine output only\n");
    fprintf(stderr, "  -n #   specify index of refraction of slab\n");
    fprintf(stderr, "  -N #   specify index of refraction of slide\n");
    fprintf(stderr, "  -p #   number of photons (negative for time in milliseconds)\n");
    fprintf(stderr, "  -P #   sample port diameter\n");
    fprintf(stderr, "  -Q #   sample port diameter of transmission sphere (default: same as -P)\n");
    fprintf(stderr, "  -R #   reflectance of the standard behind a port wall (default: 1)\n");
    fprintf(stderr, "  -s #   random seed (0 = seed from time, default 12345678)\n");
    fprintf(stderr, "  -S #   spheres used at the same time, 1 or 2, only matters for port walls (default: 1)\n");
    fprintf(stderr, "  -t #   thickness of sample\n");
    fprintf(stderr, "  -T #   thickness of glass slide\n");
    fprintf(stderr, "  -W #   reflectance of the port wall of the transmission sphere (default: same as -K)\n");
    fprintf(stderr, "  -X     comparison method, so no diffuse lost light (only with -L)\n");
    fprintf(stderr, "  -y #   length of the port wall of the reflection sphere (default: 0)\n");
    fprintf(stderr, "  -Y #   length of the port wall of the transmission sphere (default: 0)\n");
    fprintf(stderr, "  -v     display help\n");
    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -g 0.8 -n 1.4 -N 1.5 -p 1000000\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -t 2 -B 10 -P 11 &2 > rt.out\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -t 2 -B 10 -P 11 -m\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -P 12.7 -y 2 -K 0.98    (2 mm white port wall)\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -N 1.5 -T 1 -j 1 -k 0   (slide on top only)\n");
    exit(status);
}

/* stop if the port walls make no sense */
static void check_walls(struct port_wall_type wall_r, struct port_wall_type wall_t, double r_std, int num_spheres,
    double dr_port, double dt_port)
{
    const char *problem = NULL;

    if (!(wall_r.length >= 0 && wall_t.length >= 0))
        problem = "The length of a port wall (-y or -Y) must not be negative";
    else if (!(wall_r.reflectance >= 0 && wall_r.reflectance <= 1))
        problem = "The reflectance of the port walls (-K) must be between 0 and 1";
    else if (!(wall_t.reflectance >= 0 && wall_t.reflectance <= 1))
        problem = "The reflectance of a port wall (-W) must be between 0 and 1";
    else if (!(r_std >= 0 && r_std <= 1))
        problem = "The reflectance of the standard (-R) must be between 0 and 1";
    else if (num_spheres != 1 && num_spheres != 2)
        problem = "The number of spheres (-S) must be 1 or 2";
    else if ((wall_r.length > 0 && dr_port <= 0) || (wall_t.length > 0 && dt_port <= 0))
        problem = "A port with a wall must have a diameter greater than zero";
    else if (num_spheres == 2 && (wall_r.length > 0 || wall_t.length > 0) && dr_port != dt_port)
        problem = "Two spheres used at the same time must have equal sample ports";

    if (problem != NULL) {
        fprintf(stderr, "%s\n", problem);
        exit(EXIT_FAILURE);
    }
}

int main(int argc, char **argv)
{
    char c;
    double URx, UTx, URU, UTU, x;
    double mc_ur1_lost, mc_ut1_lost, mc_uru_lost, mc_utu_lost;
    double mc_ur1, mc_ut1, mc_uru, mc_utu;
    double t_sample = 1.0;
    double dr_port = 10.0;
    double dt_port = UNINITIALIZED;
    double d_beam = 5.0;
    double t_slide = 1.0;
    double a = 0.99;
    double b = 1;
    double g = 0.0;
    double n_sample = 1.0;
    double n_slide = 1.0;
    double mu0 = 1;
    double b_slide = 0;
    double b_top_loss = 0;      /* slide absorption is only for -L */
    double b_bottom_loss = UNINITIALIZED;
    int iad_losses = FALSE;
    int calibration = FALSE;
    int flip_sample = FALSE;
    int method = SUBSTITUTION;
    int num_spheres = 1;
    int has_walls;
    struct measure_type m;
    struct invert_type r;
    double r_std = 1;
    struct port_wall_type wall_r = { 0, 1 };
    struct port_wall_type wall_t = { 0, UNINITIALIZED };

    /* bottom slide defaults to a copy of the top one; -j and -k override */
    double t_bottom_slide = UNINITIALIZED;
    double n_bottom_slide = UNINITIALIZED;
    long n_photons = 1024 * 1024;
    unsigned long seed = 12345678;
    int machine_output = FALSE;
    int collimated_rofr_test = FALSE;
    int diffuse_rofr_test = FALSE;

    while ((c = getopt(argc, argv, "hva:b:B:cCDE:fF:g:i:j:k:K:Ln:mN:p:P:Q:R:s:S:t:T:W:Xy:Y:")) != -1) {
        switch (c) {

        case 'a':
            a = strtod(optarg, NULL);
            break;

        case 'j':
            n_bottom_slide = strtod(optarg, NULL);
            break;

        case 'k':
            t_bottom_slide = strtod(optarg, NULL);
            break;

        case 'b':
            b = strtod(optarg, NULL);
            break;

        case 'B':
            d_beam = strtod(optarg, NULL);
            break;

        case 'C':
            collimated_rofr_test = TRUE;
            break;

        case 'D':
            diffuse_rofr_test = TRUE;
            break;

        case 'g':
            g = strtod(optarg, NULL);
            break;

        case 'i':
            x = strtod(optarg, NULL);
            if (x < 0 || x >= 90) {
                fprintf(stderr, "Incident angle must be at least 0 and less than 90 degrees\n");
                exit(EXIT_FAILURE);
            }
            else
                mu0 = cos(x * M_PI / 180.0);
            break;

        case 'n':
            n_sample = strtod(optarg, NULL);
            break;

        case 'm':
            machine_output = TRUE;
            break;

        case 'N':
            n_slide = strtod(optarg, NULL);
            break;

        case 'p':
            n_photons = (long) strtod(optarg, NULL);
            break;

        case 'P':
            dr_port = strtod(optarg, NULL);
            break;

        case 'Q':
            dt_port = strtod(optarg, NULL);
            break;

        case 'E':
            b_top_loss = strtod(optarg, NULL);
            break;

        case 'F':
            b_bottom_loss = strtod(optarg, NULL);
            break;

        case 'L':
            iad_losses = TRUE;
            break;

        case 'f':
            flip_sample = TRUE;
            break;

        case 'X':
            method = COMPARISON;
            break;

        case 's':
            seed = (unsigned long) strtoul(optarg, NULL, 10);
            break;

        case 't':
            t_sample = strtod(optarg, NULL);
            break;

        case 'T':
            t_slide = strtod(optarg, NULL);
            break;

        case 'K':
            wall_r.reflectance = strtod(optarg, NULL);
            break;

        case 'W':
            wall_t.reflectance = strtod(optarg, NULL);
            break;

        case 'c':
            calibration = TRUE;
            break;

        case 'R':
            r_std = strtod(optarg, NULL);
            break;

        case 'S':
            num_spheres = (int) strtol(optarg, NULL, 10);
            break;

        case 'y':
            wall_r.length = strtod(optarg, NULL);
            break;

        case 'Y':
            wall_t.length = strtod(optarg, NULL);
            break;

        case 'h':
        case 'v':
            print_usage(EXIT_SUCCESS);
            break;

        default:               /* unknown option or missing value */
            print_usage(EXIT_FAILURE);
            break;
        }
    }

    if (n_bottom_slide == UNINITIALIZED)
        n_bottom_slide = n_slide;
    if (t_bottom_slide == UNINITIALIZED)
        t_bottom_slide = t_slide;
    if (b_bottom_loss == UNINITIALIZED)
        b_bottom_loss = b_top_loss;
    if (dt_port == UNINITIALIZED)
        dt_port = dr_port;
    if (wall_t.reflectance == UNINITIALIZED)
        wall_t.reflectance = wall_r.reflectance;

    has_walls = (wall_r.length > 0 || wall_t.length > 0);
    check_walls(wall_r, wall_t, r_std, num_spheres, dr_port, dt_port);
    if (calibration && !has_walls) {
        fprintf(stderr, "-c needs a port wall (-y or -Y)\n");
        exit(EXIT_FAILURE);
    }

    memset(&m, 0, sizeof(m));
    memset(&r, 0, sizeof(r));

    if (iad_losses || has_walls) {
        double utu_lost;

        if (!iad_losses && (collimated_rofr_test || diffuse_rofr_test)) {
            fprintf(stderr, "-C and -D do not work with a port wall\n");
            exit(EXIT_FAILURE);
        }

        if (!iad_losses && (b_top_loss != 0 || b_bottom_loss != 0 || flip_sample || method == COMPARISON)) {
            fprintf(stderr, "-E, -F, -f, and -X need -L\n");
            exit(EXIT_FAILURE);
        }

        r.a = a;
        r.b = b;
        r.g = g;
        m.slab_index = n_sample;
        m.slab_thickness = t_sample;
        m.slab_top_slide_index = n_slide;
        m.slab_top_slide_thickness = t_slide;
        m.slab_top_slide_b = b_top_loss;
        m.slab_bottom_slide_index = n_bottom_slide;
        m.slab_bottom_slide_thickness = t_bottom_slide;
        m.slab_bottom_slide_b = b_bottom_loss;
        m.slab_cos_angle = mu0;
        m.d_beam = d_beam;
        m.method = method;
        m.flip_sample = flip_sample;
        m.num_spheres = num_spheres;
        /* only the port diameters matter, so any larger spheres will do */
        m.d_sphere_r = 2 * dr_port;
        m.d_sphere_t = 2 * dt_port;
        m.as_r = Port_Fraction(dr_port, m.d_sphere_r);
        m.as_t = Port_Fraction(dt_port, m.d_sphere_t);

        m.wall_r = wall_r;
        m.wall_t = wall_t;
        m.rstd_r = r_std;
        if (Beam_Hits_Port_Wall(m) || (wall_r.length > 0 && d_beam > dr_port)) {
            fprintf(stderr, "The beam hits the wall of a sample port\n");
            exit(EXIT_FAILURE);
        }

        MC_Set_Seed(seed);
        if (calibration || !iad_losses)
            MC_Wall_Effect(&m);
        if (calibration) {
            printf("%.9f %.9f %.9f %.9f %.9f %.9f %.9f\n", m.effect.standard_direct, m.effect.standard_diffuse,
                m.effect.empty_r, m.effect.empty_t, m.effect.joined_r, m.effect.joined_t, m.effect.joined_through);
            exit(EXIT_SUCCESS);
        }

        /* each kind of light gets n_photons, as it does without walls */
        MC_Lost(m, r, (iad_losses || n_photons < 0) ? n_photons : 2 * n_photons, &mc_ur1, &mc_ut1, &mc_uru, &mc_utu,
            &m.lost_r, &m.lost_t, &utu_lost);

        if (iad_losses) {
            printf("%.9f %.9f %.9f %.9f %.9f", m.lost_r.direct, m.lost_t.direct, m.lost_r.diffuse, utu_lost,
                m.lost_t.diffuse);
            printf("\n");
            exit(EXIT_SUCCESS);
        }

        mc_ur1_lost = m.lost_r.direct;
        mc_ut1_lost = m.lost_t.direct;
        mc_uru_lost = m.lost_r.diffuse;
        mc_utu_lost = utu_lost;
    }

    if (b_top_loss != 0 || b_bottom_loss != 0) {
        fprintf(stderr, "-E and -F need -L, because the adding-doubling values assume clear slides\n");
        exit(EXIT_FAILURE);
    }

    if (machine_output == FALSE) {
        printf("# MC Lost ----- Photons = %ld\n", n_photons);
        printf("# Albedo                  %10.5f\n", a);
        printf("# Optical Depth           %10.5f\n", b);
        printf("# Anisotropy              %10.5f\n", g);
        printf("# Indices of Refraction\n");
        printf("#                   slab  %10.5f\n", n_sample);
        printf("#          slab thickness %10.5f mm\n", t_sample);
        printf("#              top slide  %10.5f\n", n_slide);
        printf("#           bottom slide  %10.5f\n", n_bottom_slide);
        printf("#     top slide thickness %10.5f mm\n", t_slide);
        printf("#  bottom slide thickness %10.5f mm\n", t_bottom_slide);
        printf("# Port and Beam Diameter\n");
        printf("#        reflection port  %10.5f mm\n", dr_port);
        printf("#      transmission port  %10.5f mm\n", dt_port);
        printf("#                   beam  %10.5f mm\n", d_beam);
        if (has_walls) {
            printf("# Port walls\n");
            printf("#     reflection length   %10.5f mm\n", wall_r.length);
            printf("#   transmission length   %10.5f mm\n", wall_t.length);
            printf("# reflection reflectance  %10.5f\n", wall_r.reflectance);
            printf("# transmission reflectance%10.5f\n", wall_t.reflectance);
            printf("#       spheres at once   %10d\n", num_spheres);
        }
        printf("# Incidence angle         %10.5f\n", acos(mu0) * 180.0 / M_PI);
        printf("# Cos of incidence angle  %10.5f\n", mu0);
        printf("# \n");
    }

    MC_Set_Seed(seed);

    if (has_walls) {
        /* already done */
    }

    else if (collimated_rofr_test) {
        MC_Print_RT_Arrays(TRUE);
        MC_Radial(n_photons, a, b, g, n_sample, n_slide, n_bottom_slide, COLLIMATED, mu0,
            t_sample, t_slide, t_bottom_slide, b_slide, b_slide, dr_port, dt_port, d_beam, &mc_ur1, &mc_ut1,
            &mc_ur1_lost, &mc_ut1_lost);
    }

    else if (diffuse_rofr_test) {
        MC_Print_RT_Arrays(TRUE);
        MC_Radial(n_photons, a, b, g, n_sample, n_slide, n_bottom_slide, DIFFUSE, mu0,
            t_sample, t_slide, t_bottom_slide, b_slide, b_slide, dr_port, dt_port, d_beam, &mc_uru, &mc_utu,
            &mc_uru_lost, &mc_utu_lost);
    }

    else {
        MC_Radial(n_photons, a, b, g, n_sample, n_slide, n_bottom_slide, COLLIMATED, mu0,
            t_sample, t_slide, t_bottom_slide, b_slide, b_slide, dr_port, dt_port, d_beam, &mc_ur1, &mc_ut1,
            &mc_ur1_lost, &mc_ut1_lost);

        MC_Radial(n_photons, a, b, g, n_sample, n_slide, n_bottom_slide, DIFFUSE, mu0,
            t_sample, t_slide, t_bottom_slide, b_slide, b_slide, dr_port, dt_port, d_beam, &mc_uru, &mc_utu,
            &mc_uru_lost, &mc_utu_lost);
    }

    ez_RT_Oblique(12, n_sample, n_slide, n_bottom_slide, a, b, g, mu0, &URx, &UTx, &URU, &UTU);

    if (machine_output == FALSE) {
        printf("#   URx    \t   UTx    \t   URU    \t   UTU\n");
        printf("%9.5f \t%9.5f \t%9.5f \t%9.5f \tMC Calc\n", mc_ur1, mc_ut1, mc_uru, mc_utu);
        printf("%9.5f \t%9.5f \t%9.5f \t%9.5f \tAD Calc\n", URx, UTx, URU, UTU);
        printf("%9.5f \t%9.5f \t%9.5f \t%9.5f \tMC Loss\n\n", mc_ur1_lost, mc_ut1_lost, mc_uru_lost, mc_utu_lost);
        if (has_walls) {
            printf("# Calibration with port walls\n");
            printf("#            standard in beam %9.5f\n", m.effect.standard_direct);
            printf("#   standard in diffuse light %9.5f\n", m.effect.standard_diffuse);
            printf("#      empty reflection port  %9.5f\n", m.effect.empty_r);
            printf("#    empty transmission port  %9.5f\n", m.effect.empty_t);
            if (num_spheres == 2) {
                printf("# Empty ports facing each other\n");
                printf("#   back to reflection sphere %9.5f\n", m.effect.joined_r);
                printf("# back to transmission sphere %9.5f\n", m.effect.joined_t);
                printf("#     through to other sphere %9.5f\n", m.effect.joined_through);
            }
        }
    }
    else {
        printf("%9.5f %9.5f %9.5f %9.5f ", mc_ur1, mc_ut1, mc_uru, mc_utu);
        printf("%9.5f %9.5f %9.5f %9.5f ", URx, UTx, URU, UTU);
        printf("%9.5f %9.5f %9.5f %9.5f\n", mc_ur1_lost, mc_ut1_lost, mc_uru_lost, mc_utu_lost);
    }

    exit(EXIT_SUCCESS);
}
