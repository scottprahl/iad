@** iad command-line program.

Here is a relatively robust command-line utility that shows how
the iad and ad subroutines might be called.  It suffers because
it is written in \.{CWEB} and I used the macro expansion feature
instead of creating separate functions.  Oh well.

@ All the actual output for this web file goes into \.{iad\_main.c}

@(iad_main.c@>=

@<Include files for |main|@>@;

@<print version function@>@;
@<print usage function@>@;
@<stringdup together function@>@;
@<mystrtod function@>@;
@<seconds elapsed function@>@;
@<print error legend function@>@;
@<what\_char function@>@;
@<print long error function@>@;
@<print dot function@>@;
@<calculate coefficients function@>@;
@<parse string into array function@>@;
@<rxt filename test function@>@;
@<print results header function@>@;
@<Print results function@>@;

int main (int argc, char **argv)
{
    @<Declare variables for |main|@>@;

    @<Save the command line for use later@>@;
    @<Handle options@>@;

    Initialize_Measure(&m);
    @<Command-line changes to |m|@>@;

    Initialize_Result(m, &r, TRUE);

    if (cl_forward_calc != UNINITIALIZED) {
        @<Command-line changes to |r|@>@;
        @<Calculate and Print the Forward Calculation@>@;
        exit(EXIT_SUCCESS);
    }

    @<prepare file for reading@>@;

    if (process_command_line) {
        @<Insist that the spheres be described@>@;
        @<Count command-line measurements@>@;
        @<Calculate and write optical properties@>@;
        @<Say when the lost light was still changing@>@;
        @<Explain the single command-line error@>@;
        exit(EXIT_SUCCESS);
    }

    file_count = argc > 1 ? argc : 1;
    file_index = 0;
read_next_file:
    if (argc > 1) {
        @<Prepare named input file for reading@>@;
    }
    @<Read measurements and calculate optical properties@>@;
    file_index++;
    if (file_index < file_count)
        goto read_next_file;

    @<Generate and write grid@>@;

    @<Explain any errors that were flagged@>@;
    exit(EXIT_SUCCESS);
}

@ A flagged row ends with a single status character, which tells the user
nothing on its own.  Both ways of running \.{iad} must therefore explain
themselves.  Measurements given directly on the command line used to exit
before reaching the legend, so \.{iad -r 0.4 -t 0.7} printed a bare \.{!}
and left the user to guess what it meant.

An input file produces a whole column of status characters, possibly several
different ones, so the only sensible thing to print is the full legend.

@<Explain any errors that were flagged@>=
    if (cl_verbosity>0) fprintf(stderr,"\n\n");
    if (any_error && cl_verbosity>1) print_error_legend();

@ Measurements supplied with \.{-r}, \.{-t}, and \.{-u} yield exactly one
row, so exactly one status character can be flagged.  Naming that one
failure is far more use than a legend of eight codes, seven of which are
irrelevant.  |last_error| is therefore the only error there was.

@<Explain the single command-line error@>=
    if (cl_verbosity>0) fprintf(stderr,"\n\n");
    if (any_error && cl_verbosity>1) print_long_error(last_error);

@ The first two defines are to stop Visual C++ from silly complaints
@<Include files for |main|@>=
#define _CRT_SECURE_NO_WARNINGS
#define _CRT_NONSTDC_NO_WARNINGS

#define NO_SLIDES                 0
#define ONE_SLIDE_ON_TOP          1
#define TWO_IDENTICAL_SLIDES      2
#define ONE_SLIDE_ON_BOTTOM       3
#define ONE_SLIDE_NEAR_SPHERE     4
#define ONE_SLIDE_NOT_NEAR_SPHERE 5

#define MR_IS_ONLY_RD        1
#define MT_IS_ONLY_TD        2
#define NO_UNSCATTERED_LIGHT 3

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <time.h>
#include <math.h>
#include <ctype.h>
#include <errno.h>

#include "ad_globl.h"
#include "ad_prime.h"
#include "iad_type.h"
#include "iad_pub.h"
#include "iad_io.h"
#include "iad_calc.h"
#include "iad_util.h"
#include "version.h"
#include "mc_lost.h"
#include "ad_frsnl.h"

@ @<Declare variables for |main|@>=
    struct measure_type m;
    struct invert_type r;
    char *g_out_name = NULL;
    char *g_grid_name = NULL;
    int c;

    long n_photons = 100000;
    int MAX_MC_iterations = 19;
    int cl_max_mc = UNINITIALIZED;
    double file_rw_t = 0;
    int any_error = 0;
    int last_error = IAD_NO_ERROR;
    int process_command_line = 0;
    int params = 0;
    int rt_total = 0;
    int warned_exit_port = 0;
    int read_status = 0;
    int warned_extra = 0;
    int warned_wall = 0;
    int mc_unsettled = 0;
    int mc_total = 0;
    int file_index = 0;
    int file_count = 1;

    int cl_quadrature_points = UNINITIALIZED;
    int cl_verbosity = 2;

    double cl_forward_calc= UNINITIALIZED;
    double cl_grid_calc   = UNINITIALIZED;
    double cl_default_a   = UNINITIALIZED;
    double cl_default_g   = UNINITIALIZED;
    double cl_default_b   = UNINITIALIZED;
    double cl_default_mua = UNINITIALIZED;
    double cl_default_mus = UNINITIALIZED;
    double cl_default_musp= UNINITIALIZED;
    double cl_tolerance   = UNINITIALIZED;
    double cl_slide_OD    = UNINITIALIZED;

    double cl_cos_angle   = UNINITIALIZED;
    double cl_beam_d      = UNINITIALIZED;
    double cl_sample_d    = UNINITIALIZED;
    double cl_sample_n    = UNINITIALIZED;
    double cl_slide_d     = UNINITIALIZED;
    double cl_slide_n     = UNINITIALIZED;
    double cl_slides      = UNINITIALIZED;
    double cl_default_fr  = UNINITIALIZED;
    double cl_rstd_t      = UNINITIALIZED;
    double cl_rstd_r      = UNINITIALIZED;
    double cl_baffle_r    = UNINITIALIZED;
    double cl_baffle_t    = UNINITIALIZED;
    double cl_ru_fraction = UNINITIALIZED;
    double cl_tu_fraction = UNINITIALIZED;
    double cl_lambda      = UNINITIALIZED;
    double cl_rwall_r     = UNINITIALIZED;
    double cl_rwall_t     = UNINITIALIZED;
    double cl_wall_length_r = UNINITIALIZED;
    double cl_wall_length_t = UNINITIALIZED;
    double cl_wall_reflectance = UNINITIALIZED;

    double cl_search      = UNINITIALIZED;
    double cl_mus0        = UNINITIALIZED;
    double cl_mus0_pwr    = UNINITIALIZED;
    double cl_mus0_lambda = UNINITIALIZED;

    double cl_UR1         = UNINITIALIZED;
    double cl_UT1         = UNINITIALIZED;
    double cl_Tc          = UNINITIALIZED;

    double cl_method      = UNINITIALIZED;
    int    cl_num_spheres = UNINITIALIZED;
    double cl_sphere_one[5] = {UNINITIALIZED, UNINITIALIZED, UNINITIALIZED,
                             UNINITIALIZED, UNINITIALIZED };
    double cl_sphere_two[5] = {UNINITIALIZED, UNINITIALIZED, UNINITIALIZED,
                             UNINITIALIZED, UNINITIALIZED };
    double cl_wave_limit[2] = {UNINITIALIZED, UNINITIALIZED};

    clock_t start_time=clock();
    char command_line_options[] =
             "1:2:a:A:b:B:c:C:d:D:e:E:f:F:g:G:hH:i:j:JK:l:L:M:n:N:o:p:q:r:R:s:S:t:T:u:vV:w:W:x:Xy:Y:z";
    char *command_line = NULL;

@ I want to include the command line to the output file.  To do this, we need to save
the entire thing before the options get processed.  The extra |+1| in the total length
calculation is for the space character between options. Finally, we need to reset
|optind| to 1 to start |getopt()| processing from the beginning.  It should be noted
that this strips any quotes from the command line.

@<Save the command line for use later@>=
{
    size_t command_line_length = 0;
    for (int i = 0; i < argc; ++i) {
        command_line_length += strlen(argv[i]) + 3;
    }

    command_line = (char *)malloc(command_line_length);
    if (command_line == NULL) {
        fprintf(stderr, "Memory allocation failed\n");
        return 1;
    }

    strcpy(command_line, "");
    for (int i = 0; i < argc; ++i) {
        if (strchr(argv[i], ' ') != NULL) {
            strcat(command_line, "'");
            strcat(command_line, argv[i]);
            strcat(command_line, "' ");
        } else {
            strcat(command_line, argv[i]);
            strcat(command_line, " ");
        }
    }

    optind = 1;
}

@*1 Handling the command-line options.

@<Handle options@>=
    while ((c = getopt(argc, argv, command_line_options)) != EOF) {
        int n;
        char cc;
        char *tmp_str = NULL;

        switch (c) {

            case '1':
                tmp_str = strdup(optarg);
                parse_string_into_array(optarg, cl_sphere_one, 5);
                if (cl_sphere_one[4] == UNINITIALIZED) {
                    fprintf(stderr, "Error in the command-line argument for -1\n");
                    fprintf(stderr, "    the current argument is '%s' but it must have 5 terms: ", tmp_str);
                    fprintf(stderr, "'d_sphere d_sample d_entrance d_detector r_wall'\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case '2':
                tmp_str = strdup(optarg);
                parse_string_into_array(optarg, cl_sphere_two, 5);
                if (cl_sphere_two[4] == UNINITIALIZED) {
                    fprintf(stderr, "Error in the command-line argument for -2\n");
                    fprintf(stderr, "    the current argument is '%s' but it must have 5 terms: ", tmp_str);
                    fprintf(stderr, "'d_sphere d_sample d_third d_detector r_wall'\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'a':
                cl_default_a = my_strtod(optarg);
                if (cl_default_a<0 || cl_default_a>1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    albedo '-a %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'A':
                cl_default_mua = my_strtod(optarg);
                if (cl_default_mua < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    absorption '-A %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'b':
                cl_default_b = my_strtod(optarg);
                if (cl_default_b < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    optical thickness '-b %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'B':
                cl_beam_d = my_strtod(optarg);
                if (cl_beam_d < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    beam diameter '-B %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'c':
                cl_ru_fraction = my_strtod(optarg);
                if (cl_ru_fraction<0.0 || cl_ru_fraction>1.0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    unscattered refl fraction '-c %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'C':
                cl_tu_fraction = my_strtod(optarg);
                if (cl_tu_fraction < 0.0 || cl_tu_fraction > 1.0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    unscattered trans fraction '-C %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'd':
                cl_sample_d = my_strtod(optarg);
                if (cl_sample_d < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    sample thickness '-d %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'D':
                cl_slide_d = my_strtod(optarg);
                if (cl_slide_d < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    slide thickness '-D %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'e':
                cl_tolerance = my_strtod(optarg);
                if (cl_tolerance < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    error tolerance '-e %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'E':
                cl_slide_OD = my_strtod(optarg);
                if (cl_slide_OD < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    slide optical depth '-E %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'f':
                cl_default_fr = my_strtod(optarg);
                if (cl_default_fr < 0.0 || cl_default_fr > 1.0) {
                    fprintf(stderr, "Error in the command-line argument: ");
                    fprintf(stderr, "'-f %s' The argument must be between 0 and 1.\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'F':
                if (isdigit(optarg[0])) {
                    cl_default_mus = my_strtod(optarg);
                    if (cl_default_mus < 0) {
                        fprintf(stderr, "Error in the command line\n");
                        fprintf(stderr, "    mus '-F %s'\n", optarg);
                        exit(EXIT_FAILURE);
                    }
                    break;
                }

                n=sscanf(optarg, "%c %lf %lf %lf",&cc, &cl_mus0_lambda, &cl_mus0, &cl_mus0_pwr);

                if (n != 4 || (cc != 'P' && cc != 'p')) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    bad -F option. '-F %s'\n", optarg);
                    fprintf(stderr, "    -F 1.0              for mus =1.0\n");
                    fprintf(stderr, "    -F 'P 500 1.0 -1.3' for mus =1.0*(lambda/500)^(-1.3)\n");
                    exit(EXIT_FAILURE);
                }

                break;

            case 'g':
                cl_default_g = my_strtod(optarg);
                if (cl_default_g < -1 || cl_default_g > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    anisotropy '-g %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                if (cl_default_g == -1) cl_default_g=-MAX_ABS_G;
                if (cl_default_g == 1) cl_default_g= MAX_ABS_G;
                break;

            case 'G':
                if (optarg[0]=='0')
                    cl_slides = NO_SLIDES;
                else if (optarg[0]=='2')
                    cl_slides = TWO_IDENTICAL_SLIDES;
                else if (optarg[0]=='t' || optarg[0]=='T')
                    cl_slides = ONE_SLIDE_ON_TOP;
                else if (optarg[0]=='b' || optarg[0]=='B')
                    cl_slides = ONE_SLIDE_ON_BOTTOM;
                else if (optarg[0]=='n' || optarg[0]=='N')
                    cl_slides = ONE_SLIDE_NEAR_SPHERE;
                else if (optarg[0]=='f' || optarg[0]=='F')
                    cl_slides = ONE_SLIDE_NOT_NEAR_SPHERE;
                else {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    Argument for '-G %s' must be \n", optarg);
                    fprintf(stderr, "    't' --- light always hits the slide first\n");
                    fprintf(stderr, "    'b' --- light always hits the sample first, then the slide\n");
                    fprintf(stderr, "    'n' --- slide always closest to sphere\n");
                    fprintf(stderr, "    'f' --- slide always farthest from sphere\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'H':
                if (optarg[0]=='0') {
                    cl_baffle_r = 0;
                    cl_baffle_t = 0;
                } else if (optarg[0]=='1') {
                    cl_baffle_r = 1;
                    cl_baffle_t = 0;
                } else if (optarg[0]=='2') {
                    cl_baffle_r = 0;
                    cl_baffle_t = 1;
                } else if (optarg[0]=='3') {
                    cl_baffle_r = 1;
                    cl_baffle_t = 1;
                } else {
                    fprintf(stderr, "Error in the command-line -H argument\n");
                    fprintf(stderr, "    argument is '%s', but ", optarg);
                    fprintf(stderr, "must be 0, 1, 2, or 3\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'i':
                cl_cos_angle = my_strtod(optarg);
                if (cl_cos_angle<0 || cl_cos_angle>90) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    incident angle '-i %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 90 degrees\n");
                    exit(EXIT_FAILURE);
                }
                cl_cos_angle = cos(cl_cos_angle*M_PI/180.0);
                break;

            case 'j':
                cl_default_musp = my_strtod(optarg);
                if (cl_default_musp < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    musp '-j %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'J':
                cl_grid_calc = 1;
                break;

            case 'l':
                tmp_str = strdup(optarg);
                parse_string_into_array(optarg, cl_wave_limit, 2);
                break;

            case 'L':
                cl_lambda = my_strtod(optarg);
                break;

            case 'M':
                cl_max_mc = (int) my_strtod(optarg);
                if (cl_max_mc < 0 || cl_max_mc > 50) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    MC iterations '-M %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'n':
                cl_sample_n = my_strtod(optarg);
                if (cl_sample_n < 0.1 || cl_sample_n > 10) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    slab index '-n %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'N':
                cl_slide_n = my_strtod(optarg);
                if (cl_slide_n < 0.1 || cl_slide_n > 10) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    slide index '-N %s'\n", optarg);
                    exit(EXIT_FAILURE);
                }
                break;

            case 'o':
                g_out_name = strdup(optarg);
                break;

            case 'p':
                n_photons = (long) my_strtod(optarg);
                break;

            case 'q':
                cl_quadrature_points = (int) my_strtod(optarg);
                if (cl_quadrature_points % 4 != 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    '-q %s'\n", optarg);
                    fprintf(stderr, "    Quadrature points must be a multiple of 4\n");
                    exit(EXIT_FAILURE);
                }
                if ((cl_cos_angle != UNINITIALIZED) && (cl_quadrature_points % 12 != 0)) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    '-q %s'\n", optarg);
                    fprintf(stderr, "    Quadrature points must be multiple of 12 for oblique incidence\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'r':
                cl_UR1 = my_strtod(optarg);
                process_command_line = 1;
                if (cl_UR1 < 0) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    UR1 value '-r %s'\n", optarg);
                    fprintf(stderr, "    must not be negative\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'R':
                cl_rstd_r = my_strtod(optarg);
                if (cl_rstd_r < 0 || cl_rstd_r > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    Rstd value '-R %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 's':
                cl_search = (int) my_strtod(optarg);
                break;

            case 'S':
                cl_num_spheres = (int) my_strtod(optarg);
                if (cl_num_spheres != 0 && cl_num_spheres != 1 && cl_num_spheres !=2) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    sphere number '-S %s'\n", optarg);
                    fprintf(stderr, "    must be 0, 1, or 2\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 't':
                cl_UT1 = my_strtod(optarg);
                if (cl_UT1 < 0 || cl_UT1 > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    UT1 value '-t %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                process_command_line=1;
                break;

            case 'T':
                cl_rstd_t = my_strtod(optarg);
                if (cl_rstd_t < 0 || cl_rstd_t > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    transmission standard '-T %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'u':
                cl_Tc = my_strtod(optarg);
                if (cl_Tc < 0 || cl_Tc > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    unscattered transmission '-u %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                process_command_line=1;
                break;

            case 'v':
                print_version(cl_verbosity);
                exit(EXIT_SUCCESS);
                break;

            case 'V':
                cl_verbosity = my_strtod(optarg);
                break;

            case 'w':
                cl_rwall_r = my_strtod(optarg);
                if (cl_rwall_r < 0 || cl_rwall_r > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    refl sphere wall '-w %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'W':
                cl_rwall_t = my_strtod(optarg);
                if (cl_rwall_t < 0 || cl_rwall_t > 1) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    trans sphere wall '-W %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'x':
                Set_Debugging( (int) my_strtod(optarg));
                break;

            case 'X':
                cl_method=COMPARISON;
                break;

            case 'y':
                cl_wall_length_r = my_strtod(optarg);
                if (!(cl_wall_length_r >= 0)) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    refl port wall length '-y %s'\n", optarg);
                    fprintf(stderr, "    must not be negative\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'Y':
                cl_wall_length_t = my_strtod(optarg);
                if (!(cl_wall_length_t >= 0)) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    trans port wall length '-Y %s'\n", optarg);
                    fprintf(stderr, "    must not be negative\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'K':
                cl_wall_reflectance = my_strtod(optarg);
                if (!(cl_wall_reflectance >= 0 && cl_wall_reflectance <= 1)) {
                    fprintf(stderr, "Error in the command line\n");
                    fprintf(stderr, "    port wall reflectance '-K %s'\n", optarg);
                    fprintf(stderr, "    must be between 0 and 1\n");
                    exit(EXIT_FAILURE);
                }
                break;

            case 'z':
                cl_forward_calc = 1;
                process_command_line=1;
                break;

            default:
                fprintf(stderr, "unknown option '%c'\n", c);
                print_usage();
                exit(EXIT_FAILURE);

            case 'h':
                print_usage();
                exit(EXIT_SUCCESS);
        }
    }

    argc -= optind;
    argv += optind;

@*1 The forward calculation.

We are doing a forward calculation.  This takes care of setting up the
sample scattering and absorption coefficients when they are specified on
the command line.  It also deals with the case when the reduced scattering
coefficient is specified.  We carefully set up the default values (scattering
is 1/mm, absorption is 0/mm, and anisotropy is 0.0).

@<Calculate and Print the Forward Calculation@>=
    double temp_mus = 1;
    double temp_mua = 0;
    r.g = 0;

    if (cl_default_mus != UNINITIALIZED)
        temp_mus = cl_default_mus;

    if (cl_default_mua != UNINITIALIZED)
        temp_mua = cl_default_mua;

    if (cl_default_g!= UNINITIALIZED)
        r.g = cl_default_g;

    if (cl_default_musp != UNINITIALIZED)
        temp_mus = cl_default_musp / (1 - r.g);

@ We still need to set the albedo and optical depth appropriately.
Obviously when the |-a| switch is used then the albedo must be set
to equal to |cl_default_a|.  It is also important to adjust the scattering
and absorption coefficients in this case so that they match the albedo.

This is easy when both the optical thickness and the physical thickness of
the sample are both given.  If this not the case, then we just assume the
scattering coefficient is correct and adjust the absorption coefficient to
be whatever it needs to be.  However in the case of |a=0| then we set the
scattering coefficient to zero and the absorption coefficient to 1/mm.

@<Calculate and Print the Forward Calculation@>=
    if (cl_default_a != UNINITIALIZED) {
        r.a = cl_default_a;

        if (cl_default_b != UNINITIALIZED && cl_sample_d != UNINITIALIZED) {
            temp_mus = cl_default_a * cl_default_b / cl_sample_d;
            temp_mua = cl_default_b / cl_sample_d - temp_mus;
        } else {
            if (cl_default_a == 0) {
                temp_mus = 0;
                temp_mua = 1;
            } else
                temp_mua = temp_mus / cl_default_a - temp_mus;
        }
    } else
        r.a = temp_mus/(temp_mus+temp_mua);

@ By this point the scattering coefficient and scattering coefficient are
set correctly.  These values will be used unless |-b| has been used to set
the optical thickness --- |cl_default_b|.  If the sample thickness is not
specified, then the thickness is assumed infinite.

@<Calculate and Print the Forward Calculation@>=
    if (cl_default_b != UNINITIALIZED) {
        r.b = cl_default_b;
    } else {
        if (cl_sample_d == UNINITIALIZED)
            r.b = HUGE_VAL;
        else
            r.b = (temp_mus+temp_mua)*cl_sample_d;
    }

@ @<Calculate and Print the Forward Calculation@>=
    r.slab.a = r.a;
    r.slab.b = r.b;
    r.slab.g = r.g;

    @<Warn if the exit port does not suit the unscattered light@>@;
    @<Warn if the port walls are ignored@>@;
    if (Beam_Hits_Port_Wall(m) && MAX_MC_iterations != 0) {
        print_long_error(IAD_BEAM_HITS_PORT_WALL);
        exit(EXIT_FAILURE);
    }

    {
        double mu_s, mu_sp, mu_a, m_r, m_t;
        double ur1, ut1, uru, utu, ru, tu;
        double cos_critical, theta_inc, theta_crit;
        double thickness, denom;
        if (MAX_MC_iterations==0 || m.num_spheres==0) {
            Calculate_MR_MT(m, r, MC_NONE, TRUE, &m_r, &m_t);
        } else {
            Calculate_MR_MT(m, r, MC_REDO, TRUE, &m_r, &m_t);
        }

        Calculate_Mua_Musp(m, r, &mu_s, &mu_sp, &mu_a);

        RT_Flip(m.flip_sample, r.method.quad_pts, &r.slab, &ur1, &ut1, &uru, &utu);
        @<Find the unscattered reflection and transmission@>@;

        thickness = (m.slab_thickness > 0) ? m.slab_thickness : 1.0;
        cos_critical = Cos_Critical_Angle(r.slab.n_slab, 1.0);
        theta_inc  = acos(r.slab.cos_angle) * 180.0 / M_PI;
        theta_crit = acos(cos_critical) * 180.0 / M_PI;

        if (cl_verbosity > 0) {
            printf("Intrinsic Properties\n");
            printf("   albedo              = %.3f\n", r.slab.a);
            if (r.slab.b == HUGE_VAL)
                printf("   optical thickness   = inf\n");
            else
                printf("   optical thickness   = %.3f\n", r.slab.b);
            printf("   anisotropy          = %.3f\n", r.slab.g);
            printf("   thickness           = %.3f mm\n", m.slab_thickness);
            printf("   sample index        = %.3f\n", r.slab.n_slab);
            printf("   top slide index     = %.3f\n", r.slab.n_top_slide);
            printf("   bottom slide index  = %.3f\n", r.slab.n_bottom_slide);
            printf("   cos(theta incident) = %.3f\n", r.slab.cos_angle);
            printf("   quadrature points   = %d\n", r.method.quad_pts);
            printf("\n");
            printf("Derived quantities\n");
            denom = (r.slab.b == HUGE_VAL) ? 1.0 : thickness;
            printf("   mu_a                = %.4f 1/mm\n",
                   (r.slab.b == HUGE_VAL) ? ((r.slab.a > 0) ? (1.0 - r.slab.a)/r.slab.a : 1.0)
                                          : (1.0 - r.slab.a) * r.slab.b / denom);
            printf("   mu_s                = %.4f 1/mm\n",
                   (r.slab.b == HUGE_VAL) ? 1.0 : r.slab.a * r.slab.b / denom);
            printf("   mu_s*(1-g)          = %.4f 1/mm\n",
                   (r.slab.b == HUGE_VAL) ? (1.0 - r.slab.g)
                                          : (1.0 - r.slab.g) * r.slab.a * r.slab.b / denom);
            printf("       theta incident  = %.1f\xc2\xb0\n", theta_inc);
            printf("   cos(theta critical) = %.4f\n", cos_critical);
            printf("       theta critical  = %.1f\xc2\xb0\n", theta_crit);

            if (m.num_spheres > 0) {
                printf("\n");
                printf("\nSphere properties (%d sphere%s)\n",
                       m.num_spheres, (m.num_spheres == 1) ? "" : "s");
                @<Print one forward sphere block (reflection)@>@;
                if (m.num_spheres == 2) {
                    @<Print one forward sphere block (transmission)@>@;
                }
            }

            printf("Calculated quantities\n");
            printf("   R total         = %.4f\n", ur1);
            printf("   R scattered     = %.4f\n", ur1 - ru);
            printf("   R unscattered   = %.4f\n", ru);
            printf("   T total         = %.4f\n", ut1);
            printf("   T scattered     = %.4f\n", ut1 - tu);
            printf("   T unscattered   = %.4f\n", tu);
            if (m.num_spheres > 0) {
                printf("   M_R (sphere)    = %.4f\n", m_r);
                printf("   M_T (sphere)    = %.4f\n", m_t);
            }
        }
        (void) mu_s; (void) mu_sp; (void) mu_a;
    }

@ |ez_RT_unscattered| cannot be used here.  It builds its own slab and sets
both slide optical depths to zero, and its argument list has no room to say
otherwise, so the unscattered values it returns ignore absorbing slides
entirely.  The forward calculation then reported the same \.{T unscattered}
whether the slides absorbed or not, while |R total| and |T total| did account
for it --- which also made \.{T scattered}, their difference, wrong.

Worse for anyone comparing the two halves of the program, the inverse
routines have always used |Sp_mu_RT_Flip|, which does take both slide optical
depths.  Feeding the forward output back through the inverse could not
recover the original properties once the slides absorbed.  Using the same
routine here makes the two agree by construction.

The old call also overwrote |uru| and |utu|, which |RT| had just computed.

@<Find the unscattered reflection and transmission@>=

    Sp_mu_RT_Flip(m.flip_sample,
                  r.slab.n_top_slide, r.slab.n_slab, r.slab.n_bottom_slide,
                  r.slab.b_top_slide, r.slab.b, r.slab.b_bottom_slide,
                  r.slab.cos_angle, &ru, &tu);

@ @<Print one forward sphere block (reflection)@>=
{
    const char *baffle_text = m.baffle_r ? "has a baffle" : "has no baffle";
    printf("   Reflection sphere %s between sample and detector\n", baffle_text);
    printf("                      sphere diameter = %7.1f mm\n", m.d_sphere_r);
    printf("                 sample port diameter = %7.1f mm\n",
           Port_Diameter(m.as_r, m.d_sphere_r));
    printf("               entrance port diameter = %7.1f mm\n",
           Port_Diameter(m.at_r, m.d_sphere_r));
    printf("               detector port diameter = %7.1f mm\n",
           Port_Diameter(m.ad_r, m.d_sphere_r));
    printf("                 detector reflectance = %7.1f %%\n", m.rd_r * 100);
    printf("                     wall reflectance = %7.1f %%\n", m.rw_r * 100);
    if (Has_Port_Walls(m)) {
        printf("                     port wall length = %7.1f mm\n", m.wall_r.length);
        printf("                port wall reflectance = %7.1f %%\n",
               100 * (m.wall_r.reflectance == UNINITIALIZED ? m.rw_r : m.wall_r.reflectance));
    }
    printf("                 calibration standard = %7.1f %%\n", m.rstd_r * 100);
}

@ @<Print one forward sphere block (transmission)@>=
{
    const char *baffle_text = m.baffle_t ? "has a baffle" : "has no baffle";
    printf("   Transmission sphere %s between sample and detector\n", baffle_text);
    printf("                      sphere diameter = %7.1f mm\n", m.d_sphere_t);
    printf("                 sample port diameter = %7.1f mm\n",
           Port_Diameter(m.as_t, m.d_sphere_t));
    printf("                  third port diameter = %7.1f mm\n",
           Port_Diameter(m.at_t, m.d_sphere_t));
    printf("               detector port diameter = %7.1f mm\n",
           Port_Diameter(m.ad_t, m.d_sphere_t));
    printf("                 detector reflectance = %7.1f %%\n", m.rd_t * 100);
    printf("                     wall reflectance = %7.1f %%\n", m.rw_t * 100);
    if (Has_Port_Walls(m)) {
        printf("                     port wall length = %7.1f mm\n", m.wall_t.length);
        printf("                port wall reflectance = %7.1f %%\n",
               100 * (m.wall_t.reflectance == UNINITIALIZED ? m.rw_t : m.wall_t.reflectance));
    }
    printf("                 calibration standard = %7.1f %%\n", m.rstd_t * 100);
}

@*1 Calculating a grid for graphing.

The grid spans reduced albedo $a'$ and reduced optical thickness $b'$ at the
anisotropy used for the inversion.  Every point records the $M_R$ and $M_T$
that would be measured and also $\rho_{12}$, the correlation that the
Cram\'er--Rao lower bound predicts between the estimated absorption and
reduced scattering coefficients.  Near $\pm1$ the two measurements cannot tell
changes in one coefficient from changes in the other; near zero they are
effectively independent.

The $a'$ and $b'$ lists are finer than the handful of contour lines that
\.{iadplus} draws, so that $\rho_{12}$ can be shown as a density.  The contour
values ($a'=0$, 0.8, 0.9, 0.95, 0.98, 0.99, 1 and $b'=0$, 0.2, 0.5, 1, 3, 10,
100) must remain in these lists.

@<Generate and write grid@>=
if (cl_grid_calc != UNINITIALIZED) {
    double aa[] = {0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85,
                   0.9, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995, 1.0};
    double bb[] = {0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0,
                   3.0, 5.0, 7.0, 10.0, 20.0, 30.0, 50.0, 100.0};
    int na = (int) (sizeof(aa) / sizeof(aa[0]));
    int nb = (int) (sizeof(bb) / sizeof(bb[0]));
    double grid_step = 1e-3;
    int use_mc = (MAX_MC_iterations != 0 && m.num_spheres != 0);
    double g;
    int i, j, k;
    int count=0;

    FILE *grid;

    grid = fopen(g_grid_name, "w");
    if (grid == NULL) {
        fprintf(stderr, "Could not open grid file '%s' for output\n", g_out_name);
        exit(EXIT_FAILURE);
    }

    m.lost_r.direct = 0;
    m.lost_r.diffuse = 0;
    m.lost_t.diffuse = 0;
    m.lost_t.direct = 0;
    m.utu_lost = 0;

    if (r.default_g != UNINITIALIZED) {
        g = r.default_g;
    } else if (r.found) {
        g = r.slab.g;
    } else {
        g = 0;
    }
    fprintf(grid, "# %s (g=%6.4f)\n", command_line, g);
    fprintf(grid, "#    a'          b'          g           M_R         M_T         rho12\n");
    fprintf(stderr, "\ndoing grid calculation\n");
    for (i=0; i<na; i++) {
        for (j=0; j<nb; j++) {
            double ap[3], bp[3], m_r[3], m_t[3];
            @<Choose the grid point and its two neighbours@>@;
            @<Find lost light at this grid point@>@;
            for (k=0; k<3; k++) {
                @<Calculate |M_R| and |M_T| at grid point |k|@>@;
            }
            fprintf(grid, "%10.5f, %10.5f, %10.5f, %10.5f, %10.5f, ", \
                    ap[0], bp[0], g, m_r[0], m_t[0]);
            @<Write CRLB correlation for this grid point@>@;

            count++;
            fprintf(stderr, "*");
            if (count % 10 == 0)
                fprintf(stderr, " ");
            if (count % 50 == 0)
                fprintf(stderr, "\n");
        }
    }
    fclose(grid);
    fprintf(stderr, "\n");
}

@ The derivatives are forward differences in $a'$ and $b'$.  The $a'$ step
turns backwards at $a'=1$ so that the albedo never exceeds one.  The $b'$
step is relative, and at $b'=0$ it is zero, which later marks the correlation
as undefined.

@<Choose the grid point and its two neighbours@>=
ap[0] = aa[i];
bp[0] = bb[j];
ap[1] = (aa[i] + grid_step <= 1) ? aa[i] + grid_step : aa[i] - grid_step;
bp[1] = bb[j];
ap[2] = aa[i];
bp[2] = bb[j] * (1 + grid_step);

@ Light lost out the sides is found once, by Monte Carlo, at the grid point
itself and then held fixed for the two neighbours.  This takes a third of the
time and keeps Monte Carlo noise out of the finite differences.

@<Find lost light at this grid point@>=
if (use_mc) {
    double ur1, ut1, uru, utu;
    r.slab.a = ap[0] / (1 - g + ap[0] * g);
    r.slab.b = bp[0] / (1 - r.slab.a * g);
    r.slab.g = g;
    r.a = r.slab.a;
    r.b = r.slab.b;
    r.g = g;
    MC_Wall_Effect(&m);
    MC_Lost(m, r, 100000, &ur1, &ut1, &uru, &utu,
            &m.lost_r, &m.lost_t, &m.utu_lost);
}

@ Convert the reduced values back to $a$ and $b$ at this $g$ using
$a = a'/(1-g+a'g)$ and $b = b'/(1-ag)$.

@<Calculate |M_R| and |M_T| at grid point |k|@>=
r.slab.a = ap[k] / (1 - g + ap[k] * g);
r.slab.b = bp[k] / (1 - r.slab.a * g);
r.slab.g = g;
r.a = r.slab.a;
r.b = r.slab.b;
r.g = g;
Calculate_MR_MT(m, r, use_mc ? MC_USE_EXISTING : MC_NONE, TRUE,
                &m_r[k], &m_t[k]);

@ The unknowns are the absorption and reduced scattering optical thicknesses
$b_a=(1-a')b'$ and $b_s'=a'b'$.  They are the coefficients times the sample
thickness, and since the thickness scales both equally their correlation is
that of $\mu_a$ and $\mu_s'$.  The chain rule gives
$$
{\partial\over\partial b_a} = {\partial\over\partial b'}-{a'\over b'}{\partial\over\partial a'}
\qquad\hbox{and}\qquad
{\partial\over\partial b_s'} = {\partial\over\partial b'}+{1-a'\over b'}{\partial\over\partial a'}.
$$
Let $u$ and $v$ be the vectors $(\partial M_R, \partial M_T)$ with respect to
$b_a$ and $b_s'$.  With equal, independent noise on $M_R$ and $M_T$ the Fisher
information is $J^TJ$ with $J=[u\;v]$, and the correlation read off its inverse is
$$
\rho_{12} = -{u\cdot v \over |u|\,|v|},
$$
minus the cosine of the angle between the two sensitivity vectors.  It does not
depend on the noise level.  When either vector vanishes, as it does at $b'=0$,
the correlation is written as \.{nan}.

@<Write CRLB correlation for this grid point@>=
{
    double dMR_da, dMT_da, dMR_db, dMT_db, u_r, u_t, v_r, v_t, uu, vv;
    u_r = u_t = v_r = v_t = 0;
    uu = 0;
    vv = 0;
    if (bp[0] > 0) {
        dMR_da = (m_r[1] - m_r[0]) / (ap[1] - ap[0]);
        dMT_da = (m_t[1] - m_t[0]) / (ap[1] - ap[0]);
        dMR_db = (m_r[2] - m_r[0]) / (bp[2] - bp[0]);
        dMT_db = (m_t[2] - m_t[0]) / (bp[2] - bp[0]);
        u_r = dMR_db - ap[0] / bp[0] * dMR_da;
        u_t = dMT_db - ap[0] / bp[0] * dMT_da;
        v_r = dMR_db + (1 - ap[0]) / bp[0] * dMR_da;
        v_t = dMT_db + (1 - ap[0]) / bp[0] * dMT_da;
        uu = u_r * u_r + u_t * u_t;
        vv = v_r * v_r + v_t * v_t;
    }
    if (uu > 1e-20 && vv > 1e-20)
        fprintf(grid, "%10.5f\n", -(u_r * v_r + u_t * v_t) / sqrt(uu * vv));
    else
        fprintf(grid, "%10s\n", "nan");
}

@ Make sure that the file is not named '-' and warn about too many files.
On macOS/BSD, POSIX |getopt| stops at the first non-option argument, so
|-o outfile| placed after the filename is left in the remaining |argv|.
We scan for it explicitly before the "too many files" check.

@<prepare file for reading@>=
{
    int i;
    for (i = 0; i < argc - 1; i++) {
        if (strcmp(argv[i], "-o") == 0 && g_out_name == NULL) {
            g_out_name = strdup(argv[i+1]);
            memmove(argv + i, argv + i + 2, (argc - i - 2) * sizeof(char *));
            argc -= 2;
            i--;
        }
    }
}
    if (argc > 1) {
        int file_arg_index;
        int write_index = 0;
        for (file_arg_index = 0; file_arg_index < argc; file_arg_index++) {
            if (has_rxt_extension(argv[file_arg_index]))
                argv[write_index++] = argv[file_arg_index];
        }
        argc = write_index;
        if (argc == 0)
            exit(EXIT_SUCCESS);
        if (argc > 1 && g_out_name != NULL) {
            fprintf(stderr, "The -o option cannot be used with multiple input files\n");
            exit(EXIT_FAILURE);
        }
    }

    if (argc == 1 && strcmp(argv[0],"-")!=0) {
        int n;
        char *base_name, *rt_name;
        base_name = strdup(argv[0]);
        n = (int) (strlen(base_name) - strlen(".rxt"));

        if (n>0 && strstr(base_name+n,".rxt") != NULL)
            base_name[n]='\0';

        rt_name = strdup_together(base_name,".rxt");

        if (freopen(argv[0],"r",stdin)==NULL &&
            freopen(rt_name,"r",stdin)==NULL) {
            fprintf(stderr, "Could not open either '%s' or '%s'\n",
                            argv[0], rt_name);
            exit(EXIT_FAILURE);
        }

        if (g_out_name==NULL)
            g_out_name=strdup_together(base_name,".txt");

        if (g_grid_name==NULL)
            g_grid_name=strdup_together(base_name,".grid");

        free(rt_name);
        free(base_name);
        process_command_line = 0;
    }

    if (g_out_name!=NULL) {
        if (freopen(g_out_name,"w",stdout)==NULL) {
            fprintf(stderr, "Could not open file '%s' for output\n", g_out_name);
            exit(EXIT_FAILURE);
        }
    }

@ @<Prepare named input file for reading@>=
{
    int n;
    char *base_name, *rt_name, *out_name;

    base_name = strdup(argv[file_index]);
    n = (int) (strlen(base_name) - strlen(".rxt"));
    base_name[n] = '\0';
    rt_name = strdup_together(base_name,".rxt");
    out_name = strdup_together(base_name,".txt");

    if (freopen(rt_name,"r",stdin)==NULL) {
        fprintf(stderr, "Could not open file '%s'\n", rt_name);
        exit(EXIT_FAILURE);
    }

    if (freopen(out_name,"w",stdout)==NULL) {
        fprintf(stderr, "Could not open file '%s' for output\n", out_name);
        exit(EXIT_FAILURE);
    }

    free(out_name);
    free(rt_name);
    free(base_name);
}

@ @<Read measurements and calculate optical properties@>=
    Initialize_Measure(&m);
    @<Command-line changes to |m|@>@;
    Initialize_Result(m, &r, TRUE);

    params = 0;
    rt_total = 0;
    warned_exit_port = 0;
    warned_extra = 0;
    warned_wall = 0;
    mc_unsettled = 0;
    mc_total = 0;
    if (Read_Header (stdin, &m, &params) != 0)
        exit(EXIT_FAILURE);

    file_rw_t = m.rw_t;
    start_time = clock();
    while ((read_status = Read_Data_Line (stdin, &m, &r, params)) == 0) {
        @<Command-line changes to |m|@>@;
        @<Calculate and write optical properties@>@;
        m.rw_t = file_rw_t;
    }
    @<Say when the lost light was still changing@>@;

    if (read_status != 1) {
        fprintf(stderr, "    The rest of the input file was not read\n");
        exit(EXIT_FAILURE);
    }

@ Need to explicitly reset |r.search| each time through the loop,
because it will get altered by the calculation process.  This also allows the
command line to overwrite the reflection or transmission value from the command line
with something like {\tt -r 0} or {\tt -t 0}.

We also want to be able to let different lines have different constraints.  In particular
consider the file \.{newton.tst}.  In that file the first two rows contain
three real measurements and the last two have the collimated transmission
explicitly set to zero --- in other words there are really only two
measurements.

@<Calculate and write optical properties@>=
{
    @<Local Variables for Calculation@>@;

    if (cl_wave_limit[0] != UNINITIALIZED) {
        if (m.lambda != 0) {
            if (m.lambda < cl_wave_limit[0])
                skip = TRUE;
            if (m.lambda > cl_wave_limit[1])
                skip = TRUE;
        }
    }

    if (Debug(DEBUG_ANY) && !skip) {
        fprintf(stderr, "\n-------------------NEXT DATA POINT---------------------\n");
        if (m.lambda != 0)
            fprintf(stderr, "lambda=%6.1f ", m.lambda);
        fprintf(stderr, "MR=%8.5f MT=%8.5f\n\n", m.m_r, m.m_t);
        if (skip)
            fprintf(stderr, "skipping, wavelength out of range.\n");
    }

    if (!skip) {
        rt_total++;
        Initialize_Result(m, &r, FALSE);

        @<Command-line changes to |r|@>@;
        @<Warn and quit for bad options@>@;
        if (m.m_t != 0 || m.num_spheres == 2) {
            @<Warn if the exit port does not suit the unscattered light@>@;
        }
        @<Warn if the port walls are ignored@>@;
        @<Write Header @>@;

        m.effect.known = FALSE;
        m.lost_r.direct = 0;
        m.lost_r.diffuse = 0;
    m.lost_t.diffuse = 0;
        m.lost_t.direct = 0;
        m.utu_lost = 0;

        Inverse_RT (m, &r);
        @<Stop if the options contradict each other@>@;
        @<Say when more is known than needed@>@;

        calculate_coefficients(m,r,&LR,&LT,&mu_sp,&mu_a);
        @<Improve result using Monte Carlo@>@;

        if (!r.found && r.error == IAD_NO_ERROR)
            r.error = IAD_SEARCH_STALLED;

        if (unsettled && r.error == IAD_NO_ERROR)
            mc_unsettled++;

        calculate_coefficients(m,r,&LR,&LT,&mu_sp,&mu_a);
        print_optical_property_result(stdout,m,r,LR,LT,mu_a,mu_sp,rt_total);

        if (r.error != IAD_NO_ERROR) {
            any_error = 1;
            last_error = r.error;
        }

        if (Debug(DEBUG_ANY))
            print_long_error(r.error);
        else
            print_dot(start_time, r.error, mc_total, TRUE, cl_verbosity);
    }
}

@ When the constraints come from the command line every row has the same problem.  When some of them
are columns in the data file, only the rows that contradict are marked.

@<Stop if the options contradict each other@>=
    if (r.error == IAD_CONSTRAINTS_DISAGREE && !Column_Label_Present('a') &&
        !Column_Label_Present('b') && !Column_Label_Present('g') &&
        !Column_Label_Present('A') && !Column_Label_Present('F') &&
        !Column_Label_Present('j') && !Column_Label_Present('d')) {
        fprintf(stderr, "Error in the command line\n");
        fprintf(stderr, "    the values given for a, b, g, mu_a, mu_s, or mu_s' contradict each other\n");
        fprintf(stderr, "    remember that b = (mu_a + mu_s) * d and a = mu_s / (mu_a + mu_s)\n");
        exit(EXIT_FAILURE);
    }

@ @<Say when more is known than needed@>=
    if (r.extra > 0 && !warned_extra && cl_verbosity > 0) {
        warned_extra = 1;
        fprintf(stderr, "More is known than needed to find a, b, and g.  The errors in M_R and M_T are\n");
        fprintf(stderr, "    minimized together, and '*' means that everything given is matched.\n");
    }

@ A row is marked \.{*} when the last fit matches the measurements, even if \.{-M} stopped
the calculation while the lost light was still changing.  The properties may
then be wrong, so say so once for each file.  Nothing is said about \.{-M 0} because then lost
light was ignored on purpose.

@<Say when the lost light was still changing@>=
    if (mc_unsettled > 0 && cl_verbosity > 0) {
        fprintf(stderr, "\nWarning: lost light was still changing in %d of %d rows when the limit on\n",
            mc_unsettled, rt_total);
        fprintf(stderr, "    iterations (-M) was reached.  These rows may be wrong although marked '*'.\n");
    }

@   @<Local Variables for Calculation@>=
    double mu_a=0;
    double mu_sp=0;
    double LR=0;
    double LT=0;
    int skip = FALSE;
    int unsettled = FALSE;

@ @<Command-line changes to |r|@>=

    if (cl_quadrature_points != UNINITIALIZED)
        r.method.quad_pts = cl_quadrature_points;
    else if (Column_Value('q') != UNINITIALIZED)
        r.method.quad_pts = (int) Column_Value('q');
    else
        r.method.quad_pts = 8;

    if (cl_quadrature_points == UNINITIALIZED && m.slab_cos_angle != 1)
        r.method.quad_pts = 12 * ((r.method.quad_pts + 11) / 12);

    if (cl_default_a != UNINITIALIZED)
        r.default_a = cl_default_a;

    if (cl_default_mua != UNINITIALIZED)
        r.default_mua = cl_default_mua;

    if (cl_default_b != UNINITIALIZED)
        r.default_b = cl_default_b;

    if (cl_default_g != UNINITIALIZED)
        r.default_g = cl_default_g;

    if (cl_tolerance != UNINITIALIZED)
        r.tolerance = cl_tolerance;
    else if (Column_Value('e') != UNINITIALIZED)
        r.tolerance = Column_Value('e');

    if (cl_mus0 != UNINITIALIZED) {
        if (m.lambda != 0) {
            cl_default_mus = cl_mus0 * pow(m.lambda/cl_mus0_lambda,cl_mus0_pwr);
        } else {
            fprintf(stderr, "Seems like you want to constrain scattering to a power law.\n");
            fprintf(stderr, "Unfortunately, there is no wavelength so this cannot be done.\n");
        }
    }

    if (cl_default_mus != UNINITIALIZED)
        r.default_mus = cl_default_mus;

    if (cl_default_musp != UNINITIALIZED)
        r.default_musp = cl_default_musp;

@ The coefficients can come from the file and the thickness from the command line, or the other
way around, so the products are found once both are known.

@<Command-line changes to |r|@>=

    if (r.default_mua != UNINITIALIZED)
        r.default_ba = r.default_mua * m.slab_thickness;

    if (r.default_mus != UNINITIALIZED)
        r.default_bs = r.default_mus * m.slab_thickness;

    if (r.default_musp != UNINITIALIZED)
        r.default_bsp = r.default_musp * m.slab_thickness;

    if (cl_search != UNINITIALIZED)
        r.search = cl_search;

@ @<Write Header @>=

if (rt_total==1 && cl_verbosity>0) {
    Write_Header (m, r, params, command_line);
    if (MAX_MC_iterations > 0) {
        if (n_photons>=0)
           fprintf(stdout,"#  Photons used to estimate lost light =   %ld\n",n_photons);
        else
           fprintf(stdout,"#     Time used to estimate lost light =   %ld ms\n",-n_photons);
    } else
        fprintf(stdout,"#  Photons used to estimate lost light =   0\n");

    fprintf(stdout,"#\n");

    print_results_header(stdout);
}

@*1 Monte Carlo light loss.
Use Monte Carlo to figure out how much light leaks out.  We use
the sphere corrected values as the starting values and only do try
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

@<Improve result using Monte Carlo@>=

if (m.num_spheres > 0 && (r.found || r.extra > 0) && r.error == IAD_NO_ERROR) {

    if (Debug(DEBUG_LOST_LIGHT)) {
        print_results_header(stderr);
        print_optical_property_result(stderr,m,r,LR,LT,mu_a,mu_sp,rt_total);
    }

    {
    int mc_failed = 0;
    int mc_unreachable = 0;
    int settled = 0;
    int pinned = 0;
    struct measure_type good_m = m;
    struct invert_type good_r = r;
    double mc_prev_a = r.slab.a;
    double mc_prev_b = r.slab.b;
    double mc_prev_g = r.slab.g;

    {
        double b0 = (r.slab.b < 1e8) ? r.slab.b : 1.0;
        r.mc_simplex_a_step = 1e-3;
        r.mc_simplex_b_step = 1e-2 * (b0 > 1.0 ? b0 : 1.0);
        r.mc_simplex_g_step = 1e-3;
    }

    struct lost_history_type history;
    double lost_change = 1.0;
    long n_photons_this = 0;

    memset(&history, 0, sizeof(history));

    while (r.MC_iterations < MAX_MC_iterations) {
        double last_mu_sp, last_mu_a;
        double lost_tol = (n_photons < 0) ? 10 * MC_LOST_TOLERANCE : MC_LOST_TOLERANCE;
        int too_much_lost;
        double tol = r.MC_tolerance;

        calculate_coefficients(m,r,&LR,&LT,&mu_sp,&mu_a);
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

        mc_total++;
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

        calculate_coefficients(m,r,&LR,&LT,&mu_sp,&mu_a);

        if ((r.found || r.extra > 0) && r.error == IAD_NO_ERROR) {
            good_m = m;
            good_r = r;
        }

        if (Debug(DEBUG_LOST_LIGHT))
            print_optical_property_result(stderr,m,r,LR,LT,mu_a,mu_sp,rt_total);
        else
            print_dot(start_time, r.error, mc_total, FALSE, cl_verbosity);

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
    }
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
failed --- the status letter is unchanged --- so the numbers are labelled as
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
alone and |M_R| is merely evaluated there, with neighbours either side checked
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

@<calculate coefficients function@>=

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

@ Stuff the command-line arguments that should be constant over the entire
inversion process into the measurement record  and
set up the result record to handle the arguments properly so that the optical
properties can be determined.

@<Command-line changes to |m|@>=

    if (cl_cos_angle != UNINITIALIZED) {
        m.slab_cos_angle = cl_cos_angle;
        if (cl_quadrature_points == UNINITIALIZED && !Column_Label_Present('q'))
            cl_quadrature_points = 12;

        if (cl_quadrature_points != UNINITIALIZED && cl_quadrature_points % 12 != 0) {
            fprintf(stderr, "If you use the -i option to specify an oblique incidence angle, then\n");
            fprintf(stderr, "the number of quadrature points must be a multiple of 12\n");
            exit(EXIT_FAILURE);
        }
    }

    if (cl_sample_n != UNINITIALIZED)
        m.slab_index = cl_sample_n;

    if (cl_slide_n != UNINITIALIZED) {
        m.slab_bottom_slide_index = cl_slide_n;
        m.slab_top_slide_index    = cl_slide_n;
        @<Give slides named by \.{-N} a thickness@>@;
    }

    if (cl_slide_OD != UNINITIALIZED) {
        m.slab_bottom_slide_b = cl_slide_OD;
        m.slab_top_slide_b    = cl_slide_OD;
    }

    if (cl_sample_d != UNINITIALIZED)
        m.slab_thickness = cl_sample_d;

    if (cl_beam_d != UNINITIALIZED)
        m.d_beam = cl_beam_d;

    if (cl_slide_d != UNINITIALIZED) {
        m.slab_bottom_slide_thickness = cl_slide_d;
        m.slab_top_slide_thickness    = cl_slide_d;
    }

    if (cl_slides == NO_SLIDES  ) {
        m.slab_bottom_slide_index     = 1.0;
        m.slab_bottom_slide_thickness = 0.0;
        m.slab_top_slide_index        = 1.0;
        m.slab_top_slide_thickness    = 0.0;
    }

    if (cl_slides == ONE_SLIDE_ON_TOP ||
        cl_slides == ONE_SLIDE_NEAR_SPHERE) {
        m.slab_bottom_slide_index     = 1.0;
        m.slab_bottom_slide_thickness = 0.0;
    }

    if (cl_slides == ONE_SLIDE_ON_BOTTOM ||
        cl_slides == ONE_SLIDE_NOT_NEAR_SPHERE) {
        m.slab_top_slide_index        = 1.0;
        m.slab_top_slide_thickness    = 0.0;
    }

    if (cl_slides == ONE_SLIDE_NEAR_SPHERE ||
        cl_slides == ONE_SLIDE_NOT_NEAR_SPHERE)
        m.flip_sample = 1;
    else
        m.flip_sample = 0;

    @<Discard the absorption of slides that are not there@>@;

    if (cl_method != UNINITIALIZED)
        m.method = (int) cl_method;

    if (cl_rstd_r != UNINITIALIZED)
        m.rstd_r = cl_rstd_r;

    if (cl_rstd_t != UNINITIALIZED)
        m.rstd_t = cl_rstd_t;

    @<Refuse a wall reflectance alongside a sphere description@>@;

    if (cl_sphere_one[0] != UNINITIALIZED) {
        double d_sample_r, d_third_r, d_detector_r;

        m.d_sphere_r     = cl_sphere_one[0];
        d_sample_r       = cl_sphere_one[1];
        d_third_r        = cl_sphere_one[2];
        d_detector_r     = cl_sphere_one[3];
        m.rw_r           = cl_sphere_one[4];

        m.as_r = Port_Fraction(d_sample_r, m.d_sphere_r);
        m.at_r = Port_Fraction(d_third_r, m.d_sphere_r);
        m.ad_r = Port_Fraction(d_detector_r, m.d_sphere_r);

        m.aw_r = 1.0 - m.as_r - m.at_r - m.ad_r;

        m.d_sphere_t = m.d_sphere_r;
        m.as_t       = m.as_r;
        m.at_t       = m.at_r;
        m.ad_t       = m.ad_r;
        m.aw_t       = m.aw_r;
        m.rw_t       = m.rw_r;

        if (cl_num_spheres == UNINITIALIZED)
            m.num_spheres = 1;
    }

    if (cl_sphere_two[0] != UNINITIALIZED) {
        double d_sample_t, d_third_t, d_detector_t;

        m.d_sphere_t     = cl_sphere_two[0];
        d_sample_t       = cl_sphere_two[1];
        d_third_t        = cl_sphere_two[2];
        d_detector_t     = cl_sphere_two[3];
        m.rw_t           = cl_sphere_two[4];

        m.as_t = Port_Fraction(d_sample_t, m.d_sphere_t);
        m.at_t = Port_Fraction(d_third_t, m.d_sphere_t);
        m.ad_t = Port_Fraction(d_detector_t, m.d_sphere_t);
        m.aw_t = 1.0 - m.as_t - m.at_t - m.ad_t;

        if (cl_num_spheres == UNINITIALIZED)
            m.num_spheres = 2;
    }

    if (cl_num_spheres != UNINITIALIZED) {
        m.num_spheres = (int) cl_num_spheres;
        if (m.num_spheres > 0 && m.method == UNKNOWN)
            m.method = SUBSTITUTION;
    }

    if (cl_ru_fraction != UNINITIALIZED)
        m.fraction_of_ru_in_mr = cl_ru_fraction;

    if (cl_tu_fraction != UNINITIALIZED)
        m.fraction_of_tu_in_mt = cl_tu_fraction;

    if (cl_UR1 != UNINITIALIZED) {
        if (cl_UR1 > 1 && m.num_spheres == 0) {
            fprintf(stderr, "Error in the command line\n");
            fprintf(stderr, "    UR1 value '-r %g'\n", cl_UR1);
            fprintf(stderr, "    must be between 0 and 1 without spheres\n");
            exit(EXIT_FAILURE);
        }
        m.m_r = cl_UR1;
        m.given |= GIVEN_M_R;
    }

    if (cl_UT1 != UNINITIALIZED) {
        m.m_t = cl_UT1;
        m.given |= GIVEN_M_T;
    }

    if (cl_Tc != UNINITIALIZED) {
        m.m_u = cl_Tc;
        m.given |= GIVEN_M_U;
    }

    if (cl_default_fr != UNINITIALIZED)
        m.f_r = cl_default_fr;

    @<Set the limit on Monte Carlo iterations@>@;

    if (cl_baffle_r != UNINITIALIZED)
        m.baffle_r = cl_baffle_r;

    if (cl_baffle_t != UNINITIALIZED)
        m.baffle_t = cl_baffle_t;

    if (cl_lambda != UNINITIALIZED)
        m.lambda = cl_lambda;

@ A slide that \.{-G} has removed cannot absorb.  Removing a slide set its
index to one and its thickness to zero but left the optical depth from
\.{-E} behind, and the boundary routines dutifully applied that absorption to
a slide made of air.  \.{iad -G 0 -E 0.5} asks for no slides whatsoever and
used to lose more than half its light to them.

Only \.{-G} is allowed to clear the absorption.  An index of one on its own
must not, because an index-matched absorbing slide is a real thing to want:
\.{iad -r 0 -t 0.135335 -E 0.5} describes a slab of optical depth one between
two absorbing films that do not refract, and the regression tests rely on it.

@ A header that describes no slides reads its thickness as zero.  Asking for
slides with \.{-N} on such a file means the slides are there, so they get the
default 1\thinspace mm.  A thickness that was actually given --- \.{-D}, or a
\.{D} column in the data --- is left as it is, zero included: an explicit zero
means no slide, and overrides any index.

@<Give slides named by \.{-N} a thickness@>=
    if (cl_slide_d == UNINITIALIZED && !Column_Label_Present('D')) {
        if (m.slab_top_slide_thickness == 0)
            m.slab_top_slide_thickness = 1.0;
        if (m.slab_bottom_slide_thickness == 0)
            m.slab_bottom_slide_thickness = 1.0;
    }

@ @<Discard the absorption of slides that are not there@>=

    if (cl_slides == NO_SLIDES) {
        m.slab_top_slide_b    = 0.0;
        m.slab_bottom_slide_b = 0.0;
    }

    if (cl_slides == ONE_SLIDE_ON_TOP ||
        cl_slides == ONE_SLIDE_NEAR_SPHERE)
        m.slab_bottom_slide_b = 0.0;

    if (cl_slides == ONE_SLIDE_ON_BOTTOM ||
        cl_slides == ONE_SLIDE_NOT_NEAR_SPHERE)
        m.slab_top_slide_b = 0.0;

@ @<Warn and quit for bad options@>=
    if (cl_method == COMPARISON && m.d_sphere_r != 0 && m.as_r == 0) {
        fprintf(stderr, "A dual-beam measurement is specified, but no port sizes.\n");
        fprintf(stderr, "You might forsake the -X option and use zero spheres (which gives\n");
        fprintf(stderr, "the same result except lost light is not taken into account).\n");
        fprintf(stderr, "Alternatively, bite the bullet and enter your sphere parameters,\n");
        fprintf(stderr, "with the knowledge that only the beam diameter and sample port\n");
        fprintf(stderr, "diameter will be used to estimate lost light from the edges.\n");
        exit(EXIT_FAILURE);
    }

    if (cl_method == COMPARISON && m.num_spheres == 2) {
        fprintf(stderr, "A dual-beam measurement is specified, but a two sphere experiment\n");
        fprintf(stderr, "is specified. Since this seems impossible, I will make it\n");
        fprintf(stderr, "impossible for you unless you specify 0 or 1 sphere.\n");
        exit(EXIT_FAILURE);
    }

    if (cl_method == COMPARISON && m.f_r != 0) {
        fprintf(stderr, "A dual-beam measurement is specified, but a fraction of light\n");
        fprintf(stderr, "is specified to hit the sphere wall first.  This situation\n");
        fprintf(stderr, "is not supported by iad.  Sorry.\n");
        exit(EXIT_FAILURE);
    }

@ With \.{-C 0} all the unscattered light leaves through the exit port of the transmission
sphere.  This cannot happen when the port has no area, because then it is
part of the wall and the light is reflected.  The calculation just discards the light, so
say so.  It also cannot happen when the port is narrower than the beam, because some of
the light hits the wall around the port.  The inverse calculation refuses to
analyze such a measurement, but a forward calculation does not.

If the unscattered light is collected, then the port holds the standard.  When
the beam is wider than the port, some of the light is reflected by the wall ($r_w$)
and not by the standard ($r_{\rm std}$).  How much depends on the shape of the beam, so the
calculation uses $r_{\rm std}$ for the entire beam, and says so.

The fraction and the beam diameter may come from columns in the file, which is why every row is
tested, but once per file is enough.  The sphere is not used for dual beam measurements.

@<Warn if the exit port does not suit the unscattered light@>=
    if (m.num_spheres > 0 && m.method != COMPARISON &&
        !warned_exit_port && cl_verbosity > 0) {
        double d_exit = Port_Diameter(m.at_t, m.d_sphere_t);
        int is_open = (m.fraction_of_tu_in_mt == 0);
        int is_narrow = (m.at_t > 0 && m.d_beam > d_exit * (1 + 1e-9));

        if (is_open && m.at_t == 0) {
            warned_exit_port = 1;
            fprintf(stderr, "Warning: -C 0 means unscattered light leaves through the exit port,\n");
            fprintf(stderr, "    but the exit port of the transmission sphere is closed (0 mm).\n");
            fprintf(stderr, "    This light is discarded.  Use -C 1 if the port was closed, or\n");
            fprintf(stderr, "    give the diameter of the exit port if it was open.\n");
        } else if (is_open && is_narrow) {
            warned_exit_port = 1;
            fprintf(stderr, "Warning: -C 0 means unscattered light leaves through the exit port,\n");
            fprintf(stderr, "    but the beam (%.1f mm) is wider than the exit port (%.1f mm).\n", m.d_beam, d_exit);
            fprintf(stderr, "    Some of this light would stay in the sphere.  Check the diameters\n");
            fprintf(stderr, "    of the beam and the exit port.\n");
        } else if (is_narrow) {
            warned_exit_port = 1;
            fprintf(stderr, "Warning: the beam (%.1f mm) is wider than the exit port (%.1f mm).\n", m.d_beam, d_exit);
            fprintf(stderr, "    All the unscattered light is assumed to be reflected by the standard in\n");
            fprintf(stderr, "    the exit port (r_std), but some of it hits the wall around the port (r_w).\n");
        }
    }

@ The limit on Monte Carlo iterations comes from \.{-M}, or from an \.{M} column, or is left at
its default.

@<Set the limit on Monte Carlo iterations@>=
    if (cl_max_mc != UNINITIALIZED)
        MAX_MC_iterations = cl_max_mc;
    else if (Column_Value('M') != UNINITIALIZED)
        MAX_MC_iterations = (int) Column_Value('M');

@ When one sphere is used at a time, $M_R$ and $M_T$ are often measured with the same sphere, so
\.{-w} is the wall reflectance for both measurements unless \.{-W} gives another value for
$M_T$.  When two spheres are used at once, \.{-w} is only for the reflection sphere.

\.{-w} and \.{-W} are only good for one thing: overriding the wall
reflectance that an \.{.rxt} file already gave.  The file describes the whole
sphere and the command line adjusts one number of it.  Paired with \.{-1} or
\.{-2} they have nothing to override --- those options carry a wall
reflectance of their own as their fifth value --- so the combination says two
different things at once and is refused.

The test for \.{-W} read |cl_sphere_one[1]|, which is the sample port of the
first sphere rather than anything to do with the second sphere at all, so
\.{-2} never conflicted with either shorthand.

@<Refuse a wall reflectance alongside a sphere description@>=

    if (cl_rwall_r != UNINITIALIZED || cl_rwall_t != UNINITIALIZED) {
        if (cl_sphere_one[0] != UNINITIALIZED || cl_sphere_two[0] != UNINITIALIZED) {
            fprintf(stderr, "A wall reflectance cannot accompany a sphere description.\n");
            fprintf(stderr, "    -1 and -2 already carry one as their fifth value\n");
            fprintf(stderr, "    -w and -W are for overriding the wall in an .rxt file\n");
            exit(EXIT_FAILURE);
        }
    }

    if (cl_rwall_r != UNINITIALIZED) {
        m.rw_r = cl_rwall_r;
        if ((cl_num_spheres != UNINITIALIZED ? cl_num_spheres : m.num_spheres) == 1)
            m.rw_t = cl_rwall_r;
    }

    if (cl_rwall_t != UNINITIALIZED)
        m.rw_t = cl_rwall_t;

@ The wall of a sample port can be given with every kind of sphere description.

@<Command-line changes to |m|@>=
    if (cl_wall_length_r != UNINITIALIZED)
        m.wall_r.length = cl_wall_length_r;

    if (cl_wall_length_t != UNINITIALIZED)
        m.wall_t.length = cl_wall_length_t;

    if (cl_wall_reflectance != UNINITIALIZED) {
        m.wall_r.reflectance = cl_wall_reflectance;
        m.wall_t.reflectance = cl_wall_reflectance;
    }

@ The effect of the port walls is part of the lost light, so it is found by Monte Carlo.  Without
spheres there are no ports.

@<Warn if the port walls are ignored@>=
    if (!warned_wall && cl_verbosity > 0 && (m.wall_r.length > 0 || m.wall_t.length > 0) &&
        (m.num_spheres == 0 || MAX_MC_iterations == 0)) {
        warned_wall = 1;
        fprintf(stderr, "Warning: the port walls (-y and -Y) are ignored because %s.\n",
            (m.num_spheres == 0) ? "no spheres are used" : "-M 0 turns off lost light");
    }

@ Saying a sphere was used says nothing about its size.  Without \.{-1} the
sphere keeps whatever |Initialize_Measure| left behind, and its sample port is
zero --- a sphere with no hole for the sample.  Every geometry test then reads
from placeholders instead of from the experiment, so ask for the description
rather than invent one.

This belongs to the command line alone.  An \.{.rxt} file always carries both
sphere blocks, so a file supplies the geometry whether or not \.{-S} appears
alongside it.

@<Insist that the spheres be described@>=

    if (cl_num_spheres >= 1 && cl_sphere_one[0] == UNINITIALIZED) {
        fprintf(stderr, "Sphere measurements need the sphere described.\n");
        fprintf(stderr, "    -S %d was given without -1\n", cl_num_spheres);
        fprintf(stderr, "    -1 'd_sphere d_sample d_entrance d_detector r_wall'\n");
        exit(EXIT_FAILURE);
    }

    if (cl_num_spheres == 2 && cl_sphere_two[0] == UNINITIALIZED) {
        fprintf(stderr, "Two spheres need both spheres described.\n");
        fprintf(stderr, "    -S 2 was given without -2\n");
        fprintf(stderr, "    -2 'd_sphere d_sample d_third d_detector r_wall'\n");
        exit(EXIT_FAILURE);
    }

@ Put the command-line values for reflection and transmission into the measurement record.

@<Count command-line measurements@>=

    m.num_measures=3;
    if (m.m_r == 0) m.num_measures--;
    if (m.m_t == 0) m.num_measures--;
    if (m.m_u == 0) m.num_measures--;
    params = m.num_measures;

@ @<print version function@>=

static void print_version(int verbosity)
{
    if (verbosity == 0) {
        fprintf(stdout, "%s", VersionShort);
    } else {
        fprintf(stdout, "iad %s\n",Version);
        fprintf(stdout, "Copyright 1993-2026 Scott Prahl, scott.prahl@@oit.edu\n");
        fprintf(stdout, "          (see Applied Optics, 32:559-568, 1993)\n\n");
        fprintf(stdout, "This is free software; see the source for copying conditions.\n");
        fprintf(stdout, "There is no warranty; not even for MERCHANTABILITY or FITNESS.\n");
        fprintf(stdout, "FOR A PARTICULAR PURPOSE.\n");
    }
}

@ @<print usage function@>=
static void print_usage(void)
{
fprintf(stdout, "iad %s\n\n",Version);
fprintf(stdout, "iad finds optical properties from measurements\n\n");
fprintf(stdout, "Usage:  iad [options] input\n\n");
fprintf(stdout, "Options:\n");
fprintf(stdout, "  -1 '# # # # #'   reflection sphere parameters \n");
fprintf(stdout, "                   'd_sphere d_sample_port d_entrance_port d_detector_port r_wall'\n");
fprintf(stdout, "  -2 '# # # # #'   transmission sphere parameters \n");
fprintf(stdout, "                   'd_sphere d_sample_port d_third_port d_detector_port r_wall'\n");
fprintf(stdout, "  -a #             use this albedo \n");
fprintf(stdout, "  -A #             use this absorption coefficient \n");
fprintf(stdout, "  -b #             use this optical thickness \n");
fprintf(stdout, "  -B #             beam diameter \n");
fprintf(stdout, "  -c #             fraction of unscattered refl in MR\n");
fprintf(stdout, "  -C #             fraction of unscattered trans in MT\n");
fprintf(stdout, "  -d #             thickness of sample \n");
fprintf(stdout, "  -D #             thickness of slide \n");
fprintf(stdout, "  -e #             largest squared relative error (default 0.000001) \n");
fprintf(stdout, "  -E #             optical depth (=mua*D) for slides\n");
fprintf(stdout, "  -f #             allow a fraction 0.0-1.0 of light to hit sphere wall first\n");
fprintf(stdout, "  -F #             use this scattering coefficient \n");
fprintf(stdout, "                   # = constant: use constant scattering coefficient \n");
fprintf(stdout, "                   # = 'P lambda0 mus0 gamma' then mus=mus0*(lambda/lambda0)^gamma\n");
fprintf(stdout, "  -g #             scattering anisotropy (default 0) \n");
fprintf(stdout, "  -G #             type of boundary '0', '2', 't', 'b', 'n', 'f' \n");
fprintf(stdout, "                   '0' or '2'                --- number of slides\n");
fprintf(stdout, "                   't' (top) or 'b' (bottom) \
--- one slide, light hits the top first\n");
fprintf(stdout, "                   'n' (near) or 'f' (far)   \
--- one slide position relative to sphere\n");
fprintf(stdout, "  -h               display help\n");
fprintf(stdout, "  -H #             # = 0, no baffles for R or T spheres\n");
fprintf(stdout, "                   # = 1, baffle for R but not for T sphere\n");
fprintf(stdout, "                   # = 2, baffle for T but not for R sphere\n");
fprintf(stdout, "                   # = 3, baffle for both R and T spheres (default)\n");
fprintf(stdout, "  -i #             incident angle in degrees\n");
fprintf(stdout, "  -j #             use this reduced scattering coefficient, even if g changes \n");
fprintf(stdout, "  -J               generate grid after inverse calculation\n");
fprintf(stdout, "  -K #             reflectance of the port walls (default: same as the sphere wall)\n");
fprintf(stdout, "  -l #             wavelength limits\n");
fprintf(stdout, "  -L #             specify the wavelength lambda\n");
fprintf(stdout, "  -M #             limit number of Monte Carlo iterations\n");
fprintf(stdout, "  -n #             specify index of refraction of slab\n");
fprintf(stdout, "  -N #             specify index of refraction of slides\n");
fprintf(stdout, "  -o filename      explicitly specify filename for output\n");
fprintf(stdout, "  -p #             # of Monte Carlo photons (default 100000)\n");
fprintf(stdout, "                   a negative number is max MC time in milliseconds\n");
fprintf(stdout, "  -q #             number of quadrature points (default=8)\n");
fprintf(stdout, "  -r #             total reflection measurement\n");
fprintf(stdout, "  -R #             actual reflectance for 100%% measurement (only for M_R)\n");
fprintf(stdout, "  -s #             specify type of search to do\n");
fprintf(stdout, "  -S #             number of spheres used\n");
fprintf(stdout, "  -t #             total transmission measurement\n");
fprintf(stdout, "  -T #             reflectance of the standard in the exit port (only for M_T,\n");
fprintf(stdout, "                       and unused when that port is closed)\n");
fprintf(stdout, "  -u #             unscattered transmission measurement\n");
fprintf(stdout, "  -v               version information\n");
fprintf(stdout, "  -V 0             verbosity low --- print only the results\n");
fprintf(stdout, "  -V 1             verbosity moderate \n");
fprintf(stdout, "  -V 2             verbosity high\n");
fprintf(stdout, "  -w #             wall reflectivity for reflection sphere (both M_R and M_T when\n");
fprintf(stdout, "                       one sphere is used at a time, unless -W is given)\n");
fprintf(stdout, "  -W #             wall reflectivity for transmission sphere\n");
fprintf(stdout, "  -x #             set debugging level\n");
fprintf(stdout, "  -X               dual beam configuration\n");
fprintf(stdout, "  -y #             length of the wall of the sample port in the reflection sphere\n");
fprintf(stdout, "  -Y #             length of the wall of the sample port in the transmission sphere\n");
fprintf(stdout, "  -z               do forward calculation\n");
fprintf(stdout, "Examples:\n");
fprintf(stdout, "  iad file.rxt              Results will be put in file.txt\n");
fprintf(stdout, "  iad file                  Same as above\n");
fprintf(stdout, "  iad -c 0.9 file.rxt       \
Assume M_R includes 90%% of unscattered reflectance\n");
fprintf(stdout, "  iad -C 0.8 file.rxt       \
Assume M_T includes 80%% of unscattered transmittance\n");
fprintf(stdout, "  iad -e 0.0001 file.rxt    Accept a miss of 1%% in R & T values\n");
fprintf(stdout, "  iad -f 1.0 file.rxt       All light hits reflectance sphere wall first\n");
fprintf(stdout, "  iad -l '500 600' file.rxt Only do wavelengths between 500 and 600\n");
fprintf(stdout, "  iad -o out file.rxt       Calculated values in out\n");
fprintf(stdout, "  iad -r 0.3                R_total=0.3, b=inf, find albedo\n");
fprintf(stdout, "  iad -r 0.3 -t 0.4         R_total=0.3, T_total=0.4, find a,b\n");
fprintf(stdout, "  iad -r 0.3 -t 0.4 -u 0.1  also T_unscattered=0.1, find a,b,g\n");
fprintf(stdout, "  iad -r 0.3 -t 0.4 -n 1.5  R_total=0.3, T_total=0.4, n=1.5, find a,b\n");
fprintf(stdout, "  iad -r 0.3 -A 0.6 -d 2    R_total=0.3, mu_a=0.6/mm, 2mm thick, find mu_s\n");
fprintf(stdout, "  iad -r 0.3 -t 0 -A 0.6    Same, but nothing is transmitted\n");
fprintf(stdout, "  iad -p 1000 file.rxt      Only 1000 photons\n");
fprintf(stdout, "  iad -p -100 file.rxt      Allow only 100ms per iteration\n");
fprintf(stdout, "  iad -q 4 file.rxt         Four quadrature points\n");
fprintf(stdout, "  iad -M 0 file.rxt         No MC    (iad)\n");
fprintf(stdout, "  iad -M 1 file.rxt         MC once  (iad -> MC -> iad)\n");
fprintf(stdout, "  iad -M 2 file.rxt         MC twice (iad -> MC -> iad -> MC -> iad)\n");
fprintf(stdout, "  iad -M 0 -q 4 file.rxt    Fast and crude conversion\n");
fprintf(stdout, "  iad -G t file.rxt         One top slide with properties from file.rxt\n");
fprintf(stdout, "  iad -G b -N 1.5 -D 1 file Use 1 bottom slide with n=1.5 and thickness=1\n");
fprintf(stdout, "  iad -x   1 file.rxt       Show sphere and MC effects\n");
fprintf(stdout, "  iad -x   2 file.rxt       Show grid decisions\n");
fprintf(stdout, "  iad -x   4 file.rxt       Show every step of the search\n");
fprintf(stdout, "  iad -x   8 file.rxt       Show lost light effects\n");
fprintf(stdout, "  iad -x  16 file.rxt       Show best grid points\n");
fprintf(stdout, "  iad -x  32 file.rxt       Show decisions for type of search\n");
fprintf(stdout, "  iad -x  64 file.rxt       Show all grid calculations\n");
fprintf(stdout, "  iad -x 128 file.rxt       Show sphere calculations\n");
fprintf(stdout, "  iad -x 1024 -i 45 file    Show quadrature angles for oblique light\n");
fprintf(stdout, "  iad -x 2047 file.rxt      Show all debugging output\n");
fprintf(stdout, "  iad -X -i 8 file.rxt      Dual beam spectrometer with 8 degree incidence\n\n");
fprintf(stdout, "  iad -z -a 0.9 -b 1 -i 45  Forward calc assuming 45 degree incidence\n\n");
fprintf(stdout, "  iad *                     Process all .rxt files in current directory\n");
fprintf(stdout, "  iad x.rxt y.rxt           Process multiple files\n\n");
fprintf(stdout, "Report bugs to <scott.prahl@@oit.edu>\n\n");
}

@ This can only be called immediately after |Inverse_RT|
You have been warned!  Notice that |Calculate_Distance|
does not pass any slab properties.

@<calculate coefficients function@>=
static void calculate_coefficients(struct measure_type m,
                            struct invert_type r,
                            double *LR, double *LT, double *musp, double *mua)
{
    double mus;
    *LR = 0;
    *LT = 0;
    if (r.error == IAD_NO_ERROR || r.error == IAD_TOO_MANY_ITERATIONS ||
        r.error == IAD_SEARCH_STALLED || r.error == IAD_MC_DID_NOT_CONVERGE ||
        r.error == IAD_UNREACHABLE_WITH_LOST_LIGHT) {
        Calculate_MR_MT(m, r, MC_USE_EXISTING, TRUE, LR, LT);
        Calculate_Mua_Musp(m, r, &mus, musp, mua);
    } else {
        *musp=0;
        *mua=0;
    }
}

@ @<print results header function@>=
static void print_results_header(FILE *fp)
{
    if (Debug(DEBUG_LOST_LIGHT)) {
        fprintf(fp,"#      | Meas      M_R  | Meas      M_T  |  calc   calc   calc  |");
        fprintf(fp,"  Lost   Lost   Lost   Lost  | MC    AD  Error\n");

        fprintf(fp,"# wave |  M_R      fit  |  M_T      fit  |  mu_a   mu_s'   g    |  ");
        fprintf(fp," UR1    URU    UT1    UTU  |  #    #   Type\n");

        fprintf(fp,"#  nm  |  ---      ---  |  ---      ---  |  1/mm   1/mm    ---  |");
        fprintf(fp,"   ---    ---    ---    ---  | ---  ---  ---\n");

        fprintf(fp,"#---------------------------------------------------------");
        fprintf(fp,"--------------------------------------------------------\n");
    } else {
        fprintf(fp,"#     \t Meas \t Fit  \t Meas \t Fit  \t      \t      \t      \t");
        fprintf(fp,"\n");

        fprintf(fp,"##wave\t M_R  \t M_R  \t M_T  \t M_T  \t mu_a \t mu_s'\t   g  \t");
        fprintf(fp,"\n");

        fprintf(fp,"# [nm]\t[---] \t[---] \t[---] \t[---] \t[1/mm]\t[1/mm]\t[---] \t");
        fprintf(fp,"\n");
    }
}

@ When debugging lost light, it is handy to see how each iteration changes
the calculated values for the optical properties.  We do that here if we are
debugging, otherwise we just print a number or something to keep the user from
wondering what is going on.

@s line x @q unreserve preprocessor identifier @>

@<Print results function@>=
void print_optical_property_result(FILE *fp,
                           struct measure_type m,
                           struct invert_type r,
                           double LR,
                           double LT,
                           double mu_a,
                           double mu_sp,
                           int line)
{
int display_error = (!r.found && r.error == IAD_NO_ERROR) ? IAD_SEARCH_STALLED : r.error;

if (Debug(DEBUG_LOST_LIGHT)) {
    if (m.lambda != 0)
        fprintf(fp, "%6.1f   ", m.lambda);
    else
        fprintf(fp, "%6d   ", line);

    if (mu_a >= 200) mu_a = 199.9999;
    if (mu_sp >= 1000) mu_sp = 999.9999;

    fprintf(fp, "%6.4f % 6.4f | ", m.m_r, LR);
    fprintf(fp, "%6.4f % 6.4f | ", m.m_t, LT);
    fprintf(fp, "%6.3f ", mu_a);
    fprintf(fp, "%6.3f ", mu_sp);
    fprintf(fp, "%6.3f |", r.g);

    fprintf(fp, " %6.4f %6.4f ", m.lost_r.direct, m.lost_r.diffuse);
    fprintf(fp, "%6.4f %6.4f | ", m.lost_t.direct, m.utu_lost);
    fprintf(fp, "%2d  ", r.MC_iterations);
    fprintf(fp, "%3d", r.AD_iterations);

    fprintf(fp, "    %c \n",what_char(display_error));
} else {
    if (m.lambda != 0)
        fprintf(fp, "%6.1f\t", m.lambda);
    else
        fprintf(fp, "%6d\t", line);

    if (mu_a >= 200) mu_a = 199.9999;
    if (mu_sp >= 1000) mu_sp = 999.9999;

    fprintf(fp, "%6.4f\t%6.4f\t", m.m_r, LR);
    fprintf(fp, "%6.4f\t%6.4f\t", m.m_t, LT);
    fprintf(fp, "%6.4f\t", mu_a);
    fprintf(fp, "%6.4f\t", mu_sp);
    fprintf(fp, "%6.4f\t", r.g);
    fprintf(fp, " %c \n",what_char(display_error));
}
    fflush(fp);
}

@ @<print error legend function@>=
static void print_error_legend(void)
{
    if (Debug(DEBUG_ANY)) return;
    fprintf(stderr, "----------------- Sorry, but ... errors encountered ---------------\n");
    fprintf(stderr, "   *  ==> Success                ");
    fprintf(stderr, "  0-9 ==> Monte Carlo Iteration\n");
    fprintf(stderr, "   R  ==> M_R is too big         ");
    fprintf(stderr, "   r  ==> M_R is too small\n");
    fprintf(stderr, "   T  ==> M_T is too big         ");
    fprintf(stderr, "   t  ==> M_T is too small\n");
    fprintf(stderr, "   U  ==> M_U is too big         ");
    fprintf(stderr, "   u  ==> M_U is too small\n");
    fprintf(stderr, "   !  ==> M_R + M_T > 1          ");
    fprintf(stderr, "   +  ==> Hit iteration limit\n");
    fprintf(stderr, "   C  ==> Constraints disagree   ");
    fprintf(stderr, "   N  ==> Not enough is known\n");
    fprintf(stderr, "   x  ==> No solution found      ");
    fprintf(stderr, "   m  ==> Lost-light correction failed\n");
    fprintf(stderr, "   P  ==> Port geometry is wrong ");
    fprintf(stderr, "   L  ==> Lost light puts data out of reach\n");
    fprintf(stderr, "   ?  ==> Sphere is wrong or M_R, M_T, or M_U is nan\n\n");
}


@ returns a new string consisting of s+t
@<stringdup together function@>=
static char *  strdup_together(char *s, char *t)
{
    char * both;

    if (s==NULL) {
        if (t==NULL) return NULL;
        return strdup(t);
    }

    if (t==NULL)
        return strdup(s);

    both = malloc(strlen(s) + strlen(t) + 1);
    if (both == NULL)
        fprintf(stderr, "Could not allocate memory for both strings.\n");

    strcpy(both, s);
    strcat(both, t);
    return both;
}

@ returns true when a filename has the standard \.{.rxt} extension
@<rxt filename test function@>=
static int has_rxt_extension(char *s)
{
    size_t len;
    char *extension = ".rxt";
    size_t extension_len = strlen(extension);

    if (s == NULL)
        return 0;

    len = strlen(s);
    if (len < extension_len)
        return 0;

    return strcmp(s + len - extension_len, extension) == 0;
}

@ catch parsing errors in strtod
@<mystrtod function@>=

static double my_strtod(const char *str)
{
    char* endptr;
    errno = 0;

    double val = strtod(str, &endptr);

    if (endptr == str) {
        fprintf(stderr, "Error in the command line\n");
        fprintf(stderr, "    No conversion could be performed for `%s`.\n", str);
        exit(EXIT_FAILURE);
    }

    if (*endptr != '\0') {
        fprintf(stderr, "Error in the command line\n");
        fprintf(stderr, "    Partial conversion of string = '%s'\n", str);
        exit(EXIT_FAILURE);
    }

    if (isnan(val)) {
        fprintf(stderr, "Error in the command line\n");
        fprintf(stderr, "    '%s' is not a number\n", str);
        exit(EXIT_FAILURE);
    }

    if (errno == ERANGE) {
        fprintf(stderr, "Error in the command line\n");
        fprintf(stderr, "    The value '%s' is out of range of double.\n", str);
        exit(EXIT_FAILURE);
    }

    return val;
}

@ assume that start time has already been set
@<seconds elapsed function@>=

static double seconds_elapsed(clock_t start_time)
{
    clock_t finish_time = clock();
    return (double)(finish_time-start_time)/CLOCKS_PER_SEC;
}

@ given a string and an array, this fills the array with numbers
from the string.  The numbers should be separated by spaces.

Returns 0 upon successfully filling |n| entries, returns
1 for any error.

@<parse string into array function@>=

static int parse_string_into_array(char *s, double *a, int n)
{
    char *t, *last, *r;
    int i=0;
    t = s;
    last = s + strlen(s);

    while(t<last) {

        r = t;
        while (*r != ' ' && *r != '\0') r++;
        *r = '\0';

        if (sscanf(t, "%lf", &(a[i]) )==0) return 1;
        i++;

        if (i==n) {
            if (i==5) {
                if (a[i-1] <= 0 || a[i-1] > 1) {
                    fprintf(stderr, "Sphere wall reflectivity (r_w=%g) must be a fraction less than one.\n", a[i-1]);
                    exit(EXIT_FAILURE);
                }
            }
            return 0;
        }

        t=r+1;
    }

    return 1;
}

@ @<what\_char function@>=
static char what_char(int err)
{
    if (err == IAD_NO_ERROR)            return '*';
    if (err == IAD_TOO_MANY_ITERATIONS) return '+';
    if (err == IAD_MR_TOO_BIG)          return 'R';
    if (err == IAD_MR_TOO_SMALL)        return 'r';
    if (err == IAD_MT_TOO_BIG)          return 'T';
    if (err == IAD_MT_TOO_SMALL)        return 't';
    if (err == IAD_MU_TOO_BIG)          return 'U';
    if (err == IAD_MU_TOO_SMALL)        return 'u';
    if (err == IAD_TOO_MUCH_LIGHT)      return '!';
    if (err == IAD_SEARCH_STALLED)      return 'x';
    if (err == IAD_MC_DID_NOT_CONVERGE) return 'm';
    if (err == IAD_CONSTRAINTS_DISAGREE) return 'C';
    if (err == IAD_NOT_ENOUGH_KNOWN)    return 'N';
    if (err == IAD_UNREACHABLE_WITH_LOST_LIGHT) return 'L';
    if (err == IAD_BEAM_TOO_BIG_FOR_SAMPLE_PORT)   return 'P';
    if (err == IAD_BEAM_TOO_BIG_FOR_ENTRANCE_PORT) return 'P';
    if (err == IAD_SAMPLE_PORTS_DIFFER)            return 'P';
    if (err == IAD_BEAM_TOO_BIG_FOR_EXIT_PORT)     return 'P';
    if (err == IAD_BEAM_NOT_VALID)                 return 'P';
    if (err == IAD_BEAM_HITS_PORT_WALL)            return 'P';
    return '?';
}

@ This is the only explanation printed when the measurements come from the
command line, so every error that |measure_OK| or |Inverse_RT| can hand back
needs a sentence here.  Anything left over falls through to the |default|
case, which at least reports the number instead of saying nothing at all.

@<print long error function@>=
static void print_long_error(int err)
{
    switch (err) {
    case IAD_NO_ERROR:
        fprintf(stderr, "Successful Search\n"); break;
    case IAD_TOO_MANY_ITERATIONS:
        fprintf(stderr, "Failed Search, hit the limit of %d iterations\n",
                IAD_MAX_ITERATIONS); break;
    case IAD_SEARCH_STALLED:
        fprintf(stderr, "Failed Search, stopped early without matching the measurements\n");
        fprintf(stderr, "    no combination of a, b, and g reproduced M_R and M_T;\n");
        fprintf(stderr, "    compare the measured and fitted values above\n"); break;
    case IAD_CONSTRAINTS_DISAGREE:
        fprintf(stderr, "Failed Search, the constraints contradict each other\n"); break;
    case IAD_NOT_ENOUGH_KNOWN:
        fprintf(stderr, "Failed Search, too little is known\n");
        fprintf(stderr, "    different samples would match equally well.\n");
        fprintf(stderr, "    With only M_T, use -a 0 if nothing scatters or -a 1 if nothing absorbs.\n");
        fprintf(stderr, "    M_U gives only the optical thickness, so the albedo is needed too.\n"); break;
    case IAD_BEAM_TOO_BIG_FOR_SAMPLE_PORT:
        fprintf(stderr, "Failed Search, beam is wider than the sample port\n");
        fprintf(stderr, "    part of the beam missed the sample entirely;\n");
        fprintf(stderr, "    check the beam diameter and the sample port size\n"); break;
    case IAD_BEAM_TOO_BIG_FOR_ENTRANCE_PORT:
        fprintf(stderr, "Failed Search, beam is wider than the entrance port\n");
        fprintf(stderr, "    the beam was clipped entering the sphere;\n");
        fprintf(stderr, "    check the beam diameter and the entrance port size\n"); break;
    case IAD_BEAM_NOT_VALID:
        fprintf(stderr, "Failed Search, the beam has no width\n");
        fprintf(stderr, "    a beam diameter must be positive; the default is 1 mm\n");
        fprintf(stderr, "    and -B sets it explicitly\n"); break;
    case IAD_BEAM_TOO_BIG_FOR_EXIT_PORT:
        fprintf(stderr, "Failed Search, beam is wider than the exit port\n");
        fprintf(stderr, "    with -C 0 all the unscattered light must leave;\n");
        fprintf(stderr, "    check the beam diameter and the exit port size, or\n");
        fprintf(stderr, "    use -C 1 if the port was closed or held the standard\n"); break;
    case IAD_BEAM_HITS_PORT_WALL:
        fprintf(stderr, "Failed Search, the tilted beam hits the wall of a sample port\n");
        fprintf(stderr, "    check the angle (-i), the beam diameter, the sample port,\n");
        fprintf(stderr, "    and the lengths of the port walls (-y and -Y)\n"); break;
    case IAD_SAMPLE_PORTS_DIFFER:
        fprintf(stderr, "Failed Search, the two spheres disagree about the sample port\n");
        fprintf(stderr, "    the sample sits in one hole, so both sphere blocks\n");
        fprintf(stderr, "    must give it the same diameter\n"); break;
    case IAD_MC_DID_NOT_CONVERGE:
        fprintf(stderr, "Failed Search, lost-light correction did not settle\n");
        fprintf(stderr, "    the Monte Carlo re-inversion stopped converging;\n");
        fprintf(stderr, "    try -M 0 to skip the lost-light correction\n"); break;
    case IAD_UNREACHABLE_WITH_LOST_LIGHT:
        fprintf(stderr, "Failed Search, lost light puts the data out of reach\n");
        fprintf(stderr, "    once the estimated lost light is subtracted, no sample\n");
        fprintf(stderr, "    reproduces these measurements: even one that absorbs\n");
        fprintf(stderr, "    nothing is too dim.  Either the measurements or the\n");
        fprintf(stderr, "    sphere and port description do not describe the same\n");
        fprintf(stderr, "    experiment.  Use -x 8 to see the shortfall, or -M 0 to\n");
        fprintf(stderr, "    invert without the lost-light correction\n"); break;
    case IAD_MR_TOO_BIG:
        fprintf(stderr, "Failed Search, M_R is too big\n"); break;
    case IAD_MR_TOO_SMALL:
        fprintf(stderr, "Failed Search, M_R is too small\n"); break;
    case IAD_MT_TOO_BIG:
        fprintf(stderr, "Failed Search, M_T is too big\n"); break;
    case IAD_MT_TOO_SMALL:
        fprintf(stderr, "Failed Search, M_T is too small\n"); break;
    case IAD_MU_TOO_BIG:
        fprintf(stderr, "Failed Search, M_U is too big\n"); break;
    case IAD_MU_TOO_SMALL:
        fprintf(stderr, "Failed Search, M_U is too small\n"); break;
    case IAD_TOO_MUCH_LIGHT:
        fprintf(stderr, "Failed Search, M_R + M_T exceeds 1\n");
        fprintf(stderr, "    M_U is used if M_T was not measured\n"); break;
    case IAD_NOT_A_NUMBER:
        fprintf(stderr, "Failed Search, a measurement is not a number\n"); break;
    case IAD_RT_LT_MINIMUM:
        fprintf(stderr, "Failed Search, M_R + M_T is below the minimum possible\n"); break;
    case IAD_EXCESSIVE_LIGHT_LOSS:
        fprintf(stderr, "Failed Search, too much light lost out the sides\n"); break;
    case IAD_AS_NOT_VALID:
        fprintf(stderr, "Failed Search, sample port is too big for the sphere\n"); break;
    case IAD_AE_NOT_VALID:
        fprintf(stderr, "Failed Search, entrance port is too big for the sphere\n"); break;
    case IAD_AD_NOT_VALID:
        fprintf(stderr, "Failed Search, detector port is too big for the sphere\n"); break;
    case IAD_RW_NOT_VALID:
        fprintf(stderr, "Failed Search, sphere wall reflectance is not between 0 and 1\n"); break;
    case IAD_RD_NOT_VALID:
        fprintf(stderr, "Failed Search, detector reflectance is not between 0 and 1\n"); break;
    case IAD_RSTD_NOT_VALID:
        fprintf(stderr, "Failed Search, reflectance standard is not between 0 and 1\n"); break;
    case IAD_TSTD_NOT_VALID:
        fprintf(stderr, "Failed Search, reflectance of the exit port standard is not between 0 and 1\n"); break;
    case IAD_QUAD_PTS_NOT_VALID:
        fprintf(stderr, "Failed Search, number of quadrature points is not valid\n"); break;
    case IAD_BAD_G_VALUE:
        fprintf(stderr, "Failed Search, anisotropy is not between -1 and 1\n"); break;
    case IAD_BAD_PHASE_FUNCTION:
        fprintf(stderr, "Failed Search, unknown phase function\n"); break;
    case IAD_GAMMA_NOT_VALID:
        fprintf(stderr, "Failed Search, gamma is not valid\n"); break;
    case IAD_F_NOT_VALID:
        fprintf(stderr, "Failed Search, sphere wall fraction is not valid\n"); break;
    case IAD_TOO_MANY_LAYERS:
        fprintf(stderr, "Failed Search, too many layers\n"); break;
    case IAD_MEMORY_ERROR:
        fprintf(stderr, "Failed Search, out of memory\n"); break;
    case IAD_FILE_ERROR:
        fprintf(stderr, "Failed Search, error reading the input file\n"); break;
    default:
        fprintf(stderr, "Failed Search, error %d\n", err); break;
    }
    fprintf(stderr,"\n");
}

@ The idea here is to show some intermediate output while a file is
being processed.

@<print dot function@>=

static void print_dot(clock_t start_time, int err, int points, int final, int verbosity)
{
    static int counter = 0;
    counter++;

    if (verbosity == 0 || Debug(DEBUG_ANY)) return;

    if (final)
        fprintf(stderr, "%c", what_char(err));
    else {
        counter--;
        fprintf(stderr, "%1d\b", points % 10);
    }

    if (final) {
        if (counter % 50 == 0) {
            double rate = (seconds_elapsed(start_time) / counter);
            fprintf(stderr, "  %3d done (%5.2f s/pt)\n", counter, rate);
        } else if (counter % 10 == 0)
            fprintf(stderr," ");
    }

    fflush(stderr);
}
