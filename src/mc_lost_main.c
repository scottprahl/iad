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
    fprintf(stderr, "  -L     only print the lost light that iad would use\n");
    fprintf(stderr, "           UR1 UT1 URU UTU URU(seen by transmission sphere)\n");
    fprintf(stderr, "           photons are divided between direct and diffuse light\n");
    fprintf(stderr, "  -m     machine output only\n");
    fprintf(stderr, "  -n #   specify index of refraction of slab\n");
    fprintf(stderr, "  -N #   specify index of refraction of slide\n");
    fprintf(stderr, "  -p #   number of photons (negative for time in milliseconds)\n");
    fprintf(stderr, "  -P #   sample port diameter\n");
    fprintf(stderr, "  -Q #   sample port diameter of transmission sphere (default: same as -P)\n");
    fprintf(stderr, "  -s #   random seed (0 = seed from time, default 12345678)\n");
    fprintf(stderr, "  -t #   thickness of sample\n");
    fprintf(stderr, "  -T #   thickness of glass slide\n");
    fprintf(stderr, "  -X     comparison method, so no diffuse lost light (only with -L)\n");
    fprintf(stderr, "  -v     display help\n");
    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -g 0.8 -n 1.4 -N 1.5 -p 1000000\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -t 2 -B 10 -P 11 &2 > rt.out\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -t 2 -B 10 -P 11 -m\n");
    fprintf(stderr, "  mc_lost -a 0.3 -b 2.0 -N 1.5 -T 1 -j 1 -k 0   (slide on top only)\n");
    exit(status);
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
    int flip_sample = FALSE;
    int method = SUBSTITUTION;

    /* bottom slide defaults to a copy of the top one; -j and -k override */
    double t_bottom_slide = UNINITIALIZED;
    double n_bottom_slide = UNINITIALIZED;
    long n_photons = 1024 * 1024;
    unsigned long seed = 12345678;
    int machine_output = FALSE;
    int collimated_rofr_test = FALSE;
    int diffuse_rofr_test = FALSE;

    while ((c = getopt(argc, argv, "hva:b:B:CDE:fF:g:i:j:k:Ln:mN:p:P:Q:s:t:T:X")) != -1) {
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
            if (x < 0 || x > 90) {
                fprintf(stderr, "Incident angle must be between 0 and 90 degrees\n");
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

    if (iad_losses) {
        struct measure_type m;
        struct invert_type r;
        double utu_lost;

        memset(&m, 0, sizeof(m));
        memset(&r, 0, sizeof(r));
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
        m.num_spheres = 1;
        /* only the port diameters matter, so any larger spheres will do */
        m.d_sphere_r = 2 * dr_port;
        m.d_sphere_t = 2 * dt_port;
        m.as_r = Port_Fraction(dr_port, m.d_sphere_r);
        m.as_t = Port_Fraction(dt_port, m.d_sphere_t);

        MC_Set_Seed(seed);
        MC_Lost(m, r, n_photons, &mc_ur1, &mc_ut1, &mc_uru, &mc_utu, &m.lost_r, &m.lost_t, &utu_lost);
        printf("%.9f %.9f %.9f %.9f %.9f\n", m.lost_r.direct, m.lost_t.direct, m.lost_r.diffuse, utu_lost,
            m.lost_t.diffuse);
        exit(EXIT_SUCCESS);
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
        printf("# Incidence angle         %10.5f\n", acos(mu0) * 180.0 / M_PI);
        printf("# Cos of incidence angle  %10.5f\n", mu0);
        printf("# \n");
    }

    MC_Set_Seed(seed);

    if (collimated_rofr_test) {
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
    }
    else {
        printf("%9.5f %9.5f %9.5f %9.5f ", mc_ur1, mc_ut1, mc_uru, mc_utu);
        printf("%9.5f %9.5f %9.5f %9.5f ", URx, UTx, URU, UTU);
        printf("%9.5f %9.5f %9.5f %9.5f\n", mc_ur1_lost, mc_ut1_lost, mc_uru_lost, mc_utu_lost);
    }

    exit(EXIT_SUCCESS);
}
