@** IAD Input Output.

The special define below is to get Visual C to suppress silly warnings.

@(iad_io.c@>=
#define _CRT_SECURE_NO_WARNINGS
#define MAX_COLUMNS 256
#define MAX_WORD 64
char COLUMN_LABELS[MAX_COLUMNS] = "";
int COLUMN_IS_CONSTANT[MAX_COLUMNS] = {0};
double COLUMN_CONSTANT_VALUE[MAX_COLUMNS] = {0};
static int TERSE_ROW = 0;
static double ROW_VALUES[MAX_COLUMNS] = {0};

#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <math.h>
#include "ad_globl.h"
#include "iad_type.h"
#include "iad_io.h"
#include "iad_util.h"
#include "iad_pub.h"

#include "version.h"

@<Definition for |get_current_line_number|@>@;
@<Definition for |start_error|@>@;
@<Definition for |skip_white|@>@;
@<Definition for |read_word|@>@;
@<Definition for |read_number|@>@;
@<Definition for |read_row|@>@;
@<Definition for |wrong_count|@>@;
@<Definition for |check_magic|@>@;

@<Definition for |remove_whitespace|@>@;
@<Definition for |remove_comment|@>@;
@<Definition for |remove_first_char|@>@;
@<Definition for |column_value_from_state|@>@;
@<Definition for |analyze_constant_columns|@>@;
@<Definition for |print_maybe|@>@;
@<Definition for |write_port_wall|@>@;
@<Definition for |Read_Data_Legend|@>@;
@<Definition for |check_column|@>@;
@<Definition for |Read_Data_Line_Per_Labels|@>@;

@<Definition for |Read_Header|@>@;
@<Definition for |Write_Header|@>@;
@<Definition for |Read_Data_Line|@>@;
@<Definition for |Column_Label_Present|@>@;
@<Definition for |Column_Value|@>@;

@ @(iad_io.h@>=
@<Prototype for |Read_Header|@>;
@<Prototype for |Write_Header|@>;
@<Prototype for |Read_Data_Line|@>;
@<Prototype for |Column_Label_Present|@>;
@<Prototype for |Column_Value|@>;

@*1 Reading the file header.

@ @<Prototype for |Read_Header|@>=
int Read_Header(FILE *fp, struct measure_type *m, int *params)

@ Pretty straightforward stuff.  The only thing that needs to be commented
on is that only one slide thickness/index is specified in the file.  This
must be applied to both the top and bottom slides.  Finally, to specify no
slide, then either setting the slide index to 1.0 or the thickness to 0.0
should do the trick.

@<Definition for |Read_Header|@>=
@<Prototype for |Read_Header|@>
{
    double x;
    Initialize_Measure(m);
    if (check_magic(fp))                               return 1;
    if (read_number(fp,&m->slab_index))                return 1;
    if (read_number(fp,&m->slab_top_slide_index))      return 1;
    if (read_number(fp,&m->slab_thickness))            return 1;
    if (read_number(fp,&m->slab_top_slide_thickness))  return 1;
    if (read_number(fp,&m->d_beam))                    return 1;

    if (m->slab_top_slide_thickness == 0.0) m->slab_top_slide_index = 1.0;
    if (m->slab_top_slide_index == 1.0) m->slab_top_slide_thickness = 0.0;
    if (m->slab_top_slide_index == 0.0) {
        m->slab_top_slide_thickness = 0.0;
        m->slab_top_slide_index = 1.0;
    }

    m->slab_bottom_slide_index = m->slab_top_slide_index;
    m->slab_bottom_slide_thickness = m->slab_top_slide_thickness;

    if (read_number(fp,&m->rstd_r))                    return 1;

    if (read_number(fp,&x))                            return 1;
    m->num_spheres = (int) x;

    m->method = SUBSTITUTION;

    @<Read coefficients for reflection sphere@>@;
    @<Read coefficients for transmission sphere@>@;
    @<Read info about measurements@>@;

    return 0;
}

@ So the port areas are normalized by the sphere area.  |Port_Fraction| finds the
area of the spherical cap that the port removes from the sphere.
@<Read coefficients for reflection sphere@>=
{
    double d_sample_r, d_third_r, d_detector_r;
    if (read_number(fp,&m->d_sphere_r))   return 1;
    if (read_number(fp,&d_sample_r))      return 1;
    if (read_number(fp,&d_third_r))    return 1;
    if (read_number(fp,&d_detector_r))    return 1;
    if (read_number(fp,&m->rw_r))         return 1;

    m->as_r = Port_Fraction(d_sample_r, m->d_sphere_r);
    m->at_r = Port_Fraction(d_third_r, m->d_sphere_r);
    m->ad_r = Port_Fraction(d_detector_r, m->d_sphere_r);
    m->aw_r = 1.0 - m->as_r - m->at_r - m->ad_r;
}

@ @<Read coefficients for transmission sphere@>=
{
    double d_sample_t, d_third_t, d_detector_t;
    if (read_number(fp,&m->d_sphere_t))   return 1;
    if (read_number(fp,&d_sample_t))     return 1;
    if (read_number(fp,&d_third_t)) return 1;
    if (read_number(fp,&d_detector_t)) return 1;
    if (read_number(fp,&m->rw_t))         return 1;

    m->as_t = Port_Fraction(d_sample_t, m->d_sphere_t);
    m->at_t = Port_Fraction(d_third_t, m->d_sphere_t);
    m->ad_t = Port_Fraction(d_detector_t, m->d_sphere_t);
    m->aw_t = 1.0 - m->as_t - m->at_t - m->ad_t;
}

@ @<Read info about measurements@>=

    *params = Read_Data_Legend(fp);
    
    if (COLUMN_LABELS[0] != '\0') {
        m->num_measures = 0;
        if ( strchr(COLUMN_LABELS, 'r') ) m->num_measures++;
        if ( strchr(COLUMN_LABELS, 't') ) m->num_measures++;
        if ( strchr(COLUMN_LABELS, 'u') ) m->num_measures++;
        if (m->num_measures == 0) {
            fprintf(stderr, "Column labels must have at least one 'r', 't', or 'u'\n");
            fprintf(stderr, "Column labels = '%s'\n", COLUMN_LABELS);
            exit(EXIT_FAILURE);
        }
    } else 
        m->num_measures = (*params >= 3) ? 3 : *params;

@*1 Reading just one line of a data file.

This reads a line of data based on the value of |params|.

If the first number is greater than one then it
is assumed to be the wavelength and is ignored.
test on the first value of the line.

A non-zero value is returned upon a failure.

@<Prototype for |Read_Data_Line|@>=
int Read_Data_Line(FILE *fp, struct measure_type *m, struct invert_type *r, int params)

@ @<Definition for |Read_Data_Line|@>=
        @<Prototype for |Read_Data_Line|@>
{
    double values[MAX_COLUMNS];
    int status, count, first = 0;

    r->default_a=UNINITIALIZED;
    r->default_b=UNINITIALIZED;
    r->default_g=UNINITIALIZED;
    r->default_ba=UNINITIALIZED;
    r->default_bs=UNINITIALIZED;
    r->default_mua=UNINITIALIZED;
    r->default_mus=UNINITIALIZED;
    r->default_bsp=UNINITIALIZED;
    r->default_musp=UNINITIALIZED;
    m->given = 0;

    if (strlen(COLUMN_LABELS)>0)
        return Read_Data_Line_Per_Labels(fp, m, r, params);

    status = read_row(fp, values, &count, FALSE);
    if (status != 0) return status;

    if (values[0] > 1) {
        m->lambda = values[0];
        first = 1;
    }
    if (count != params + first)
        return wrong_count(fp, count, params + first);

    m->m_r = values[first];
    m->given |= GIVEN_M_R;

    if (params >= 2) {
        m->m_t = values[first+1];
        m->given |= GIVEN_M_T;
    }
    if (params >= 3) {
        m->m_u = values[first+2];
        m->given |= GIVEN_M_U;
    }
    if (params >= 4) {
        m->rw_r = values[first+3];
        m->rw_t = m->rw_r;
    }
    if (params >= 5) m->rw_t   = values[first+4];
    if (params >= 6) m->rstd_r = values[first+5];
    if (params >= 7) m->rstd_t = values[first+6];
    return 0;
}

@ A column sets the same quantity as the command-line option with the same letter, so it has
the same limits.  The measurements and the reflectances of the wall and the standards are not
tested here because a bad one only spoils its own row, and that row is marked in the output.

@<Definition for |check_column|@>=
static int check_column(FILE *fp, char c, double x)
{
    const char *rule = NULL;

    switch (c) {
        case 'a': case 'c': case 'C': case 'f': case 'K':
            if (x < 0 || x > 1) rule = "be between 0 and 1";
            break;
        case 'A': case 'b': case 'B': case 'd': case 'D':
        case 'e': case 'E': case 'F': case 'j': case 'y': case 'Y':
            if (x < 0) rule = "not be negative";
            break;
        case 'g':
            if (x < -1 || x > 1) rule = "be between -1 and 1";
            break;
        case 'H':
            if (x != 0 && x != 1 && x != 2 && x != 3) rule = "be 0, 1, 2, or 3";
            break;
        case 'i':
            if (x < 0 || x >= 90) rule = "be at least 0 and less than 90 degrees";
            break;
        case 'M':
            if (x < 0 || x > 50 || x != floor(x)) rule = "be a whole number from 0 to 50";
            break;
        case 'n': case 'N':
            if (x < 0.1 || x > 10) rule = "be between 0.1 and 10";
            break;
        case 'q':
            if (x < 4 || x != 4 * floor(x / 4)) rule = "be a multiple of 4";
            break;
        case 'S':
            if (x != 0 && x != 1 && x != 2) rule = "be 0, 1, or 2";
            break;
    }

    if (rule == NULL) return 0;

    start_error(fp);
    fprintf(stderr, "column '%c' is %g but must %s\n", c, x, rule);
    return 2;
}

@ The products of a coefficient and the thickness are found after the whole row has been read
because the thickness may be in a later column.

Nothing is stored for \.{e}, \.{M}, and \.{q} because the main program gets them from |Column_Value|.

@<Definition for |Read_Data_Line_Per_Labels|@>=
int Read_Data_Line_Per_Labels(FILE *fp, struct measure_type *m, struct invert_type *r, int params)
{
    double values[MAX_COLUMNS];
    int count, found;
    int W_unread=1;
    int status = read_row(fp, values, &found, FALSE);

    if (status != 0) return status;
    if (found != params) return wrong_count(fp, found, params);

    for (count = 0; count < params; count++) {
        double x = values[count];
        char c = COLUMN_LABELS[count];
        if (FALSE)
            fprintf(stderr, "count = %2d, option = %c, value = %10.5f\n", count, c, x);
        if (check_column(fp, c, x) != 0) return 2;
        ROW_VALUES[(unsigned char) c] = x;
        switch (c) {
            case 'a':
                r->default_a = x;
                break;
            case 'A':
                r->default_mua = x;
                break;
            case 'b':
                r->default_b = x;
                break;
            case 'B':
                m->d_beam = x;
                break;
            case 'c':
                m->fraction_of_ru_in_mr = x;
                break;
            case 'C':
                m->fraction_of_tu_in_mt = x;
                break;
            case 'd':
                m->slab_thickness = x;
                break;
            case 'D':
                m->slab_top_slide_thickness = x;
                m->slab_bottom_slide_thickness = x;
                break;
            case 'E':
                m->slab_bottom_slide_b = x;
                m->slab_top_slide_b = x;
                break;
            case 'f':
                m->f_r = x;
                break;
            case 'F':
                r->default_mus = x;
                break;
            case 'g':
                r->default_g = x;
                if (x == -1) r->default_g = -MAX_ABS_G;
                if (x == 1) r->default_g = MAX_ABS_G;
                break;
            case 'H':
                m->baffle_r = (x == 1 || x == 3);
                m->baffle_t = (x == 2 || x == 3);
                break;
            case 'i':
                m->slab_cos_angle = cos(x*M_PI/180.0);
                break;
            case 'j':
                r->default_musp = x;
                break;
            case 'L':
                m->lambda = x;
                break;
            case 'n':
                m->slab_index = x;
                break;
            case 'N':
                m->slab_top_slide_index = x;
                m->slab_bottom_slide_index = x;
                break;
            case 'e':
            case 'M':
            case 'q':
                break;
            case 'r':
                m->m_r = x;
                m->given |= GIVEN_M_R;
                break;
            case 'R':
                m->rstd_r = x;
                break;
            case 't':
                m->m_t = x;
                m->given |= GIVEN_M_T;
                break;
            case 'S':
                m->num_spheres = (int) x;
                break;
            case 'T':
                m->rstd_t = x;
                break;
            case 'u':
                m->m_u = x;
                m->given |= GIVEN_M_U;
                break;
            case 'w':
                m->rw_r = x;
                if (W_unread)
                    m->rw_t = x;
                break;
            case 'W':
                m->rw_t = x;
                W_unread=0;
                break;
            case 'y':
                m->wall_r.length = x;
                break;
            case 'Y':
                m->wall_t.length = x;
                break;
            case 'K':
                m->wall_r.reflectance = x;
                m->wall_t.reflectance = x;
                break;
            default:
                fprintf(stderr, "legend variable '%c' unimplemented\n", c);
                return 2;
        }
    }

    if (r->default_mua != UNINITIALIZED)
        r->default_ba = r->default_mua * m->slab_thickness;
    if (r->default_mus != UNINITIALIZED)
        r->default_bs = r->default_mus * m->slab_thickness;
    if (r->default_musp != UNINITIALIZED)
        r->default_bsp = r->default_musp * m->slab_thickness;
    return 0;
}

@ Skip over white space and comments.  It is assumed that \# starts all
comments and continues to the end of a line.  This routine should work on
files with nearly any line ending CR, LF, CRLF.

Failure is indicated by a non-zero return value.

@<Prototype for |skip_white|@>=
int skip_white(FILE *fp)

@ @<Definition for |skip_white|@>=
@<Prototype for |skip_white|@>@;
{
    int c=fgetc(fp);

    while (!feof(fp)) {
        if (isspace(c))
            c=fgetc(fp);
        else if (c == '#')
            do c=fgetc(fp); while (!feof(fp) && c!='\n' && c!='\r');
        else
            break;
    }

    if (feof(fp)) 
        return 1;

    ungetc(c,fp);
    return 0;
}

@ Read a single number.  Return 0 if there are no problems, otherwise return 1.
@<Prototype for |read_number|@>=
int read_number(FILE *fp, double *x)

@ @<Definition for |read_number|@>=
@<Prototype for |read_number|@>@;
{
    char word[MAX_WORD];

    if (skip_white(fp)) 
        return 1;

    read_word(fp, word);
    if (is_number(word, x))
        return 0;

    start_error(fp);
    fprintf(stderr, "'%s' is not a number\n", word);
    return 1;
}

@ Numbers end with white space, a comment, or the end of the file.  Long words are
shortened because they are only used to say what is wrong.

@<Definition for |read_word|@>=
static void read_word(FILE *fp, char *word)
{
    int n = 0;
    int c = fgetc(fp);

    while (c != EOF && c != '#' && !isspace(c)) {
        if (n < MAX_WORD - 1)
            word[n++] = (char) c;
        c = fgetc(fp);
    }
    word[n] = '\0';
    if (c != EOF)
        ungetc(c, fp);
}

static int is_number(char *word, double *x)
{
    char *end;
    *x = strtod(word, &end);
    return end != word && *end == '\0';
}

@ Read all the numbers on the next line that has any.  Each row of data must be on a line of its own.
Before this was checked, a missing value was taken from the next line and all
the rows after that were wrong.

The exception is a terse file like \.{terse\_A.rxt}, in which the data follows the number of
measurements on the same line.  Then |TERSE_ROW| is that number and a line can hold
several rows.  Values that are left over are still found because they are not a complete row.

This returns 0 when successful, 1 at the end of the file, and 2 when something is
not a number.  Nothing is printed when |quiet| is true.

@<Definition for |read_row|@>=
static int read_row(FILE *fp, double *values, int *count, int quiet)
{
    char word[MAX_WORD];
    double x;
    int c;

    *count = 0;
    if (skip_white(fp))
        return 1;

    while (TRUE) {
        do c = fgetc(fp); while (c == ' ' || c == '\t');
        if (c != EOF)
            ungetc(c, fp);
        if (c == EOF || c == '#' || isspace(c))
            return 0;

        read_word(fp, word);
        if (!is_number(word, &x)) {
            if (!quiet) {
                start_error(fp);
                fprintf(stderr, "'%s' is not a number\n", word);
            }
            return 2;
        }
        if (*count < MAX_COLUMNS)
            values[(*count)++] = x;
        if (TERSE_ROW > 0 && *count == TERSE_ROW + (values[0] > 1 ? 1 : 0))
            return 0;
    }
}

@ @<Definition for |wrong_count|@>=
static int wrong_count(FILE *fp, int count, int needed)
{
    start_error(fp);
    fprintf(stderr, "there should be %d values, but this has %d\n", needed, count);
    return 2;
}

@ Ensure that the data file is actually in the right form.  Return 0 if
the file has the right starting characters.  Return 1 if on a failure.

@<Prototype for |check_magic|@>=
int check_magic(FILE *fp)

@ @<Definition for |check_magic|@>=
@<Prototype for |check_magic|@>@;
{
    char magic[]="IAD1";
    int i,c;

    for (i=0; i<4; i++) {
        c = fgetc(fp);
        if (feof(fp) || c != magic[i]) {
            fprintf(stderr, "Sorry, but iad input files must begin with IAD1\n");
            fprintf(stderr, "       as the first four characters of the file.\n");
            fprintf(stderr, "       Perhaps you are using an old iad format?\n");
            return 1;
        }
    }

    return 0;
}

@*1 Formatting the header information.

@<Prototype for |Write_Header|@>=
void Write_Header(struct measure_type m, struct invert_type r, int params, char *cmd)

@ @<Definition for |Write_Header|@>=
        @<Prototype for |Write_Header|@>
{
analyze_constant_columns(stdin, m, r, params);
@<Write slab info@>@;
@<Write irradiation info@>@;
@<Write general sphere info@>@;
@<Write first sphere info@>@;
@<Write second sphere info@>@;
@<Write measure and inversion info@>@;
}

@ @<Write slab info@>=
        double xx;
        int has_walls = m.wall_r.length > 0 || m.wall_t.length > 0 ||
            Column_Label_Present('y') || Column_Label_Present('Y');

        printf("# Inverse Adding-Doubling iad %s \n",Version);
        printf("# %s\n", cmd);
        printf("#                        Beam diameter = ");
        print_maybe('B', "%7.1f mm\n", m.d_beam);
        printf("#                     Sample thickness = ");
        print_maybe('d', "%7.3f mm\n", m.slab_thickness);
        printf("#                  Top slide thickness = ");
        print_maybe('D', "%7.3f mm\n", m.slab_top_slide_thickness);
        printf("#               Bottom slide thickness = ");
        print_maybe('D', "%7.3f mm\n", m.slab_bottom_slide_thickness);
        printf("#           Sample index of refraction = ");
        print_maybe('n', "%7.4f mm\n", m.slab_index);
        printf("#        Top slide index of refraction = ");
        print_maybe('N', "%7.4f mm\n", m.slab_top_slide_index);
        printf("#     Bottom slide index of refraction = ");
        print_maybe('N', "%7.4f mm\n", m.slab_bottom_slide_index);

@ @<Write irradiation info@>=
        printf("# \n");

@ @<Write general sphere info@>=

        printf("#  Percentage unscattered refl. in M_R = ");
        print_maybe('c', "%7.1f %%\n", m.fraction_of_ru_in_mr*100);
        printf("# Percentage unscattered trans. in M_T = ");
        print_maybe('C', "%7.1f %%\n", m.fraction_of_tu_in_mt*100);
        printf("# \n");

@ @<Write first sphere info@>=
        printf("# Reflection sphere");
        if (Column_Label_Present('H') && !COLUMN_IS_CONSTANT['H'])
            printf(" may have a baffle (varies with input row)");
        else if (m.baffle_r)
            printf(" has a baffle between sample and detector");
        else
            printf(" has no baffle between sample and detector");
        if (m.num_spheres > 0)
            printf("\n");
        else
            printf(" (ignored since no spheres used)\n");
        printf("#                      sphere diameter = %7.1f mm\n", m.d_sphere_r );
        printf("#                 sample port diameter = %7.1f mm\n",
        Port_Diameter(m.as_r, m.d_sphere_r) );
        printf("#               entrance port diameter = %7.1f mm\n",
        Port_Diameter(m.at_r, m.d_sphere_r) );
        printf("#               detector port diameter = %7.1f mm\n",
        Port_Diameter(m.ad_r, m.d_sphere_r) );
        printf("#                 detector reflectance = %7.1f %%\n", m.rd_r*100 );
        printf("#                     wall reflectance = ");
        print_maybe('w', "%7.1f %%\n", m.rw_r*100);
        write_port_wall('y', m.wall_r, m.rw_r, has_walls);
        printf("#                 calibration standard = ");
        print_maybe('R', "%7.1f %%\n", m.rstd_r*100);
        printf("#\n");

@ @<Write second sphere info@>=
        printf("# Transmission sphere");
        if (Column_Label_Present('H') && !COLUMN_IS_CONSTANT['H'])
            printf(" may have a baffle (varies with input row)");
        else if (m.baffle_t)
            printf(" has a baffle between sample and detector");
        else
            printf(" has no baffle between sample and detector");
        if (m.num_spheres > 0)
            printf("\n");
        else
            printf(" (ignored since no spheres used)\n");
        printf("#                      sphere diameter = %7.1f mm\n",
        m.d_sphere_t );
        printf("#                 sample port diameter = %7.1f mm\n",
        Port_Diameter(m.as_t, m.d_sphere_t) );
        printf("#                  third port diameter = %7.1f mm\n",
        Port_Diameter(m.at_t, m.d_sphere_t) );
        printf("#               detector port diameter = %7.1f mm\n",
        Port_Diameter(m.ad_t, m.d_sphere_t) );
        printf("#                 detector reflectance = %7.1f %%\n", m.rd_t*100 );
        if (m.at_t == 0)
            printf("#    wall reflectance and cal standard = ");
        else
            printf("#                     wall reflectance = ");
        print_maybe('w', "%7.1f %%\n", m.rw_t*100);
        write_port_wall('Y', m.wall_t, m.rw_t, has_walls);
        printf("#                 calibration standard = %7.1f %%", m.rstd_t*100 );
        if (m.at_t == 0)
            printf(" (ignored)");
        printf("\n");

@ @<Write measure and inversion info@>=
        printf("#\n");
        if (COLUMN_LABELS[0]=='\0'){
            switch (params) {
                case -1:
                    printf("# No M_R or M_T -- forward calculation");
                    break;
                case 1:
                    printf("# Just M_R was measured");
                    break;
                case 2:
                    printf("# M_R and M_T were measured");
                    break;
                case 3:
                    printf("# M_R, M_T, and M_U were measured");
                    break;
                case 4:
                    printf("# M_R, M_T, M_U, and r_w were measured");
                    break;
                case 5:
                    printf("# M_R, M_T, M_U, r_w, and t_w were measured");
                    break;
                case 6:
                    printf("# M_R, M_T, M_U, r_w, t_w, and r_std were measured");
                    break;
                case 7:
                    printf("# M_R, M_T, M_U, r_w, t_w, r_std and t_std were measured");
                    break;
                default:
                    printf("# Something went wrong ... measures should be 1 to 7!\n");
                    break;
            }
        } else {
            int i;
            printf("# %d input columns with LABELS:", params);
            for (i=0; i<params; i++) {
                printf(" %c ", COLUMN_LABELS[i]);
            }
        }

        if (m.flip_sample)
            printf(" (sample flipped) ");

        switch (m.method) {
            case UNKNOWN:
                printf(" using an unknown method.\n");
                break;
            case SUBSTITUTION:
                printf(" using the substitution (single-beam) method.\n");
                break;
            case COMPARISON:
                printf(" using the comparison (dual-beam) method.\n");
        }


        switch (m.num_spheres) {
        case 0:
            printf("# No sphere corrections were used");
            break;

        case 1:
            if (m.method == COMPARISON)
                printf("# No sphere corrections were needed");
            else
                printf("# Single sphere corrections were used");
            break;

        case 2:
            printf("# Double sphere corrections were used");
            break;
        }

        printf(" and light was incident at %d degrees from the normal",
                   (int) (acos(m.slab_cos_angle)*57.2958));
        printf(".\n");

        switch (r.search) {
            case FIND_AB:
                 printf("# The inverse routine varied the albedo and optical depth.\n");
                 printf("# \n");
                 xx = (r.default_g != UNINITIALIZED) ? r.default_g : 0;
                 printf("# Default single scattering anisotropy = %7.3f \n", xx);
                 break;
            case FIND_AG:
                 printf("# The inverse routine varied the albedo and anisotropy.\n");
                 printf("# \n");
                 if (r.default_b != UNINITIALIZED)
                    printf("#                     Default (mu_t*d) = %7.3g\n", r.default_b);
                 else
                    printf("# \n");
                 break;
            case FIND_AUTO:
                 printf("# The inverse routine adapted to the input data.\n");
                 printf("# \n");
                 printf("# \n");
                 break;
            case FIND_A:
                 printf("# The inverse routine varied only the albedo.\n");
                 printf("# \n");
                 xx = (r.default_g != UNINITIALIZED) ? r.default_g : 0;
                 printf("# Default single scattering anisotropy is %7.3f ", xx);
                 xx = (r.default_b != UNINITIALIZED) ? r.default_b : HUGE_VAL;
                 printf(" and (mu_t*d) = %7.3g\n", xx);
                 break;
            case FIND_B:
                 printf("# The inverse routine varied only the optical depth.\n");
                 printf("# \n");
                 xx = (r.default_g != UNINITIALIZED) ? r.default_g : 0;
                 printf("# Default single scattering anisotropy is %7.3f ", xx);
                 if (r.default_a != UNINITIALIZED)
                    printf("and default albedo = %7.3g\n", r.default_a);
                 else
                    printf("\n");
                 break;
            case FIND_Ba:
                 printf("# The inverse routine varied only the absorption.\n");
                 printf("# \n");
                 xx = (r.default_bs != UNINITIALIZED) ? r.default_bs : 0;
                 printf("#                     Default (mu_s*d) = %7.3g\n", xx);
                 break;
            case FIND_Bs:
                 printf("# The inverse routine varied only the scattering.\n");
                 printf("# \n");
                 xx = (r.default_ba != UNINITIALIZED) ? r.default_ba : 0;
                 printf("#                     Default (mu_a*d) = %7.3g\n", xx);
                 break;
            default:
                 printf("# \n");
                 printf("# \n");
                 printf("# \n");
                 break;
        }

        printf("#                 AD quadrature points = ");
        print_maybe('q', "%3.0f\n", (double) r.method.quad_pts);
        printf("#             AD tolerance for success = ");
        print_maybe('e', "%9.7f\n", r.tolerance);
        printf("#      MC tolerance for mu_a and mu_s' = %9.5f 1/mm\n", r.MC_tolerance );


@ Get the current line number by counting.

@<Definition for |get_current_line_number|@>=

long get_current_line_number(FILE *file) {
    long line_number = 1;
    long i, current_position = ftell(file);
    int c, previous = 0;

    fseek(file, 0, SEEK_SET);
    for (i = 0; i < current_position; i++) {
        c = fgetc(file);
        if (c == '\r' || (c == '\n' && previous != '\r'))
            line_number++;
        previous = c;
    }
    fseek(file, current_position, SEEK_SET);
    return line_number;
}

@ The line is not known when the data comes from another program through a pipe.

@<Definition for |start_error|@>=

static void start_error(FILE *fp) {
    fprintf(stderr, "\nIAD ERROR: ");
    if (ftell(fp) >= 0)
        fprintf(stderr, "line %ld of the input file: ", get_current_line_number(fp));
}

@ Discard white space and dashes in the legend string

@<Definition for |remove_whitespace|@>=

void remove_whitespace(char *str) {
    int i, j = 0;
    for (i = 0; str[i] != '\0'; i++) {
        if (!isspace(str[i]) && str[i] != '-') {
            str[j++] = str[i];
        }
    }
    str[j] = '\0';
}

@ @<Definition for |remove_comment|@>=

void remove_comment(char *str) {
    int i;
    for (i = 0; str[i] != '\0'; i++) {
        if (str[i] == '#') {
            str[i] = '\0';
            break;
        }
    }
}

@ @<Definition for |remove_first_char|@>=
void remove_first_char(char *str) {
    int len = strlen(str);
    if (len > 0) {
        for (int i = 0; i < len; i++) {
            str[i] = str[i + 1];
        }
    }
}

@ Return the current value associated with a labeled input column.
This is used after the first data row has been read to seed the
constant-column check.

@ @<Definition for |column_value_from_state|@>=
double column_value_from_state(char c, struct measure_type m, struct invert_type r) {
    switch (c) {
        case 'B': return m.d_beam;
        case 'c': return m.fraction_of_ru_in_mr;
        case 'C': return m.fraction_of_tu_in_mt;
        case 'd': return m.slab_thickness;
        case 'D': return m.slab_top_slide_thickness;
        case 'f': return m.f_r;
        case 'n': return m.slab_index;
        case 'N': return m.slab_top_slide_index;
        case 'R': return m.rstd_r;
        case 'w': return m.rw_r;
        case 'W': return m.rw_t;
        case 'y': return m.wall_r.length;
        case 'Y': return m.wall_t.length;
        case 'K': return m.wall_r.reflectance;
        case 'g': return r.default_g;
        case 'H': return (m.baffle_r ? 1.0 : 0.0) + (m.baffle_t ? 2.0 : 0.0);
        case 'e': return r.tolerance;
        case 'q': return (double) r.method.quad_pts;
        case 'S': return (double) m.num_spheres;
        default:  return HUGE_VAL;
    }
}

@ If a column is present in the input labels, then the output header used
to say that value varied with the input row.  This is too pessimistic for
files where a column is present but all its entries are identical.  At the
time the header is written, the first data row has already been read.  This
routine seeds the comparison with that row, scans the remaining rows, and
then restores the input stream so the normal data loop continues unchanged.

@ @<Definition for |analyze_constant_columns|@>=
void analyze_constant_columns(FILE *fp, struct measure_type m, struct invert_type r, int params) {
    long original_position;
    int i;

    for (i = 0; i < MAX_COLUMNS; i++) {
        COLUMN_IS_CONSTANT[i] = FALSE;
        COLUMN_CONSTANT_VALUE[i] = 0;
    }

    if (COLUMN_LABELS[0] == '\0')
        return;

    for (i = 0; i < params; i++) {
        unsigned char label = (unsigned char) COLUMN_LABELS[i];
        double value = column_value_from_state((char) label, m, r);
        if (value != HUGE_VAL) {
            COLUMN_IS_CONSTANT[label] = TRUE;
            COLUMN_CONSTANT_VALUE[label] = value;
        }
    }

    original_position = ftell(fp);
    if (original_position < 0)
        return;

    while (TRUE) {
        double values[MAX_COLUMNS];
        int count, found;

        if (read_row(fp, values, &found, TRUE) != 0 || found != params) {
            fseek(fp, original_position, SEEK_SET);
            return;
        }

        for (count = 0; count < params; count++) {
            unsigned char label = (unsigned char) COLUMN_LABELS[count];
            if (COLUMN_IS_CONSTANT[label] &&
                fabs(values[count] - COLUMN_CONSTANT_VALUE[label]) > 1e-12)
                COLUMN_IS_CONSTANT[label] = FALSE;
        }
    }
}

@ Whether the data section has a column with label |c|.  The command line
uses this to tell a value given on every data line from one that was merely
left at its default.

@<Prototype for |Column_Label_Present|@>=
int Column_Label_Present(char c)

@ @<Definition for |Column_Label_Present|@>=
@<Prototype for |Column_Label_Present|@>
{
    return strchr(COLUMN_LABELS, c) != NULL;
}

@ The value in column |c| of the row that was read last.  This is for quantities that
|Initialize_Result| would overwrite or that only the main program knows about: the tolerance,
the number of quadrature points, and the limit on Monte Carlo iterations.

@<Prototype for |Column_Value|@>=
double Column_Value(char c)

@ @<Definition for |Column_Value|@>=
@<Prototype for |Column_Value|@>
{
    if (c == '\0' || !Column_Label_Present(c))
        return UNINITIALIZED;
    return ROW_VALUES[(unsigned char) c];
}

@ @<Definition for |print_maybe|@>=
void print_maybe(char c, char *format, double x) {
    char *result = strchr(COLUMN_LABELS, c);
    if (result == NULL) 
        printf(format, x);
    else if (COLUMN_IS_CONSTANT[(unsigned char) c])
        printf(format, x);
    else
        printf(" (varies with input row)\n");
}

@ The wall of a sample port is only described when one is used.

@<Definition for |write_port_wall|@>=
static void write_port_wall(char length_label, struct port_wall_type wall, double r_wall, int has_walls)
{
    if (!has_walls)
        return;
    printf("#                     port wall length = ");
    print_maybe(length_label, "%7.1f mm\n", wall.length);
    printf("#                port wall reflectance = ");
    if (wall.reflectance == UNINITIALIZED)
        print_maybe('w', "%7.1f %%\n", r_wall * 100);
    else
        print_maybe('K', "%7.1f %%\n", wall.reflectance * 100);
}

@ The line after the sphere parameters is either a list of column letters or
the number of measurements in each row.  Only the number is read in the second
case because the data may start on the same line.  Anything else that follows
the number on that line is ignored.  The number can also be written as \.{2.00}.

@<Prototype for |Read_Data_Legend|@>=
    int Read_Data_Legend(FILE *fp)

@ @<Definition for |Read_Data_Legend|@>=
    @<Prototype for |Read_Data_Legend|@>
{
    char word[MAX_WORD];
    double x;
    int c;

    skip_white(fp);
    c = fgetc(fp);

    if (isdigit(c)) {
        ungetc(c, fp);
        read_word(fp, word);
        x = strtod(word, NULL);
        if (x != 1 && x != 2 && x != 3 && x != 4 && x != 5 && x != 6 && x != 7) {
            start_error(fp);
            fprintf(stderr, "'%s' should be the number of measurements in each row (1 to 7)\n", word);
            fprintf(stderr, "    or a letter for each column\n");
            exit(EXIT_FAILURE);
        }
        COLUMN_LABELS[0] = '\0';
        TERSE_ROW = 0;

        do c = fgetc(fp); while (c == ' ' || c == '\t');

        if (isdigit(c) || c == '.' || c == '-' || c == '+') {
            ungetc(c, fp);
            TERSE_ROW = (int) x;
        }
        else
            while (c != EOF && c != '\n' && c != '\r') c = fgetc(fp);

        return (int) x;
    }

    ungetc(c, fp);
    if (fgets(COLUMN_LABELS, MAX_COLUMNS, fp) == NULL) {
        fprintf(stderr, "could not read Data Legend String in file\n");
        exit(EXIT_FAILURE);
    }

    remove_whitespace(COLUMN_LABELS);
    remove_comment(COLUMN_LABELS);
    return strlen(COLUMN_LABELS);
}
