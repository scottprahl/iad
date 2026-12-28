/* Ray tracer for checking lost light.

   This follows light through a sample and around the inside of one or two
   integrating spheres until it is absorbed or misses the sample port.  It gives
   M_R and M_T directly.  It shares no code with iad, and it does not use lost
   light, sphere gains, or adding-doubling.  Therefore iad should get the same
   values from its lost light and its sphere equations.

   The spheres have no baffles, and the detectors are too small to matter.  Light
   reaches all of the wall evenly, so all light that hits the wall is added up
   instead of only the light that hits a detector.

   The beam is normal to the sample.  Unscattered reflected light leaves
   through the entrance port (-c 0).  The transmission sphere has no exit port, so
   it collects the unscattered transmitted light (-C 1).

   cc -O2 -o ray_trace ray_trace.c -lm
   ray_trace spheres a b g n t D d_sample d_entrance d_beam r_wall r_std
             n_top t_top b_top n_bottom t_bottom b_bottom photons seed
             [L_r L_t r_port_wall]

   The last three numbers are the lengths of the walls of the sample ports in the
   reflection and transmission spheres, and the reflectance of these walls.  They
   can be left out.  When nothing is between two spheres, the ports touch.

   The output is M_R, its standard error, M_T, and its standard error. */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

enum { ABSORBED = 0, UP = -1, DOWN = 1 };
enum { SAMPLE, STANDARD, EMPTY };
enum { TO_SAMPLE = 2, TO_SPHERE = 3 };

typedef struct {
    double x, y, u, v, w;
} ray;

static int spheres;
static double a, b, g;
static double n_layer[5], t_layer[5], b_layer[5];       /* air, slide, sample, slide, air */
static double R, r_port, r_entrance, r_beam, r_wall, r_std;
static double port_length[2], r_port_wall;
static double hits[2];          /* light on the wall of the reflection and transmission spheres */

static uint64_t state[2];

/* xorshift128+, a different generator from the one that iad uses */
static double uniform(void)
{
    uint64_t s1 = state[0], s0 = state[1], sum = s0 + s1;
    state[0] = s0;
    s1 ^= s1 << 23;
    state[1] = s1 ^ s0 ^ (s1 >> 17) ^ (s0 >> 26);
    return ((sum >> 12) + 0.5) / 4503599627370496.0;
}

static double fresnel(double n1, double n2, double c1)
{
    double s2 = n1 / n2 * sqrt(1 - c1 * c1), c2, rs, rp;
    if (n1 == n2)
        return 0;
    if (s2 >= 1)
        return 1;
    c2 = sqrt(1 - s2 * s2);
    rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2);
    rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2);
    return (rs * rs + rp * rp) / 2;
}

static void lambertian(double *u, double *v, double *w)
{
    double phi = 2 * M_PI * uniform(), c = sqrt(uniform()), s = sqrt(1 - c * c);
    *u = s * cos(phi);
    *v = s * sin(phi);
    *w = c;
}

static void scatter(ray *p)
{
    double q, c, s, phi, u = p->u, v = p->v, w = p->w, size;

    if (g == 0)
        c = 2 * uniform() - 1;
    else {
        q = (1 - g * g) / (1 - g + 2 * g * uniform());
        c = (1 + g * g - q * q) / (2 * g);
    }
    s = sqrt(fmax(0, 1 - c * c));
    phi = 2 * M_PI * uniform();
    q = sqrt(fmax(0, 1 - w * w));
    if (q < 1e-7) {
        p->u = s * cos(phi);
        p->v = s * sin(phi);
        p->w = (w > 0) ? c : -c;
    } else {
        p->u = s * (u * w * cos(phi) - v * sin(phi)) / q + u * c;
        p->v = s * (v * w * cos(phi) + u * sin(phi)) / q + v * c;
        p->w = -s * cos(phi) * q + w * c;
    }
    size = sqrt(p->u * p->u + p->v * p->v + p->w * p->w);
    p->u /= size;
    p->v /= size;
    p->w /= size;
}

/* Cross the sample.  Light starts in the air above the sample if p->w > 0 and
   below it if p->w < 0.  Returns the side where it comes out. */
static int cross_sample(ray *p, int *scattered)
{
    int k = (p->w > 0) ? 0 : 4;
    double depth = 0;           /* distance below the top of this layer */

    *scattered = 0;
    while (1) {
        /* at the edge of layer k and moving towards the next one */
        int step = (p->w > 0) ? 1 : -1, next = k + step;
        double r;

        while (next > 0 && next < 4 && t_layer[next] == 0)
            next += step;

        r = fresnel(n_layer[k], n_layer[next], fabs(p->w));
        if (uniform() < r) {
            p->w = -p->w;
            if (k == 0 || k == 4)
                return (k == 0) ? UP : DOWN;
        } else {
            double c = n_layer[k] / n_layer[next];
            p->u *= c;
            p->v *= c;
            p->w = step * sqrt(fmax(1e-16, 1 - p->u * p->u - p->v * p->v));
            k = next;
            if (k == 0 || k == 4)
                return (k == 0) ? UP : DOWN;
        }
        depth = (p->w > 0) ? 0 : t_layer[k];

        /* move to an edge of this layer */
        while (1) {
            double edge, d;
            /* light more than one port radius beyond the edge of the port is lost.
               Stopping at the edge is too soon because some of it scatters back, and
               M_R and M_T would be 2 to 6% too small. */
            if (fabs(p->w) < 1e-8 || p->x * p->x + p->y * p->y > 4 * r_port * r_port)
                return ABSORBED;
            edge = (p->w > 0) ? (t_layer[k] - depth) / p->w : -depth / p->w;
            d = edge;
            if (k == 2)
                d = -log(uniform()) * t_layer[k] / b_layer[k];
            else if (uniform() > exp(-b_layer[k] / fabs(p->w)))
                return ABSORBED;
            if (d >= edge) {
                p->x += edge * p->u;
                p->y += edge * p->v;
                break;
            }
            p->x += d * p->u;
            p->y += d * p->v;
            depth += d * p->w;
            if (uniform() > a)
                return ABSORBED;
            *scattered = 1;
            scatter(p);
        }
    }
}

static int misses_port(ray *p)
{
    return p->x * p->x + p->y * p->y > r_port * r_port;
}

/* Follow light through the cylinder between the sample and the inside of a sphere.
   The sample is at height 0 and the sphere starts at height port_length[side].  Light
   starts at the sample if p->w > 0, and at the sphere if p->w < 0. */
static int cross_port(ray *p, int side)
{
    double L = port_length[side], h = (p->w > 0) ? 0 : L;

    while (L > 0) {
        double flat = p->u * p->u + p->v * p->v, out = p->x * p->u + p->y * p->v;
        double gap = r_port * r_port - p->x * p->x - p->y * p->y;
        double to_end = (p->w > 0) ? (L - h) / p->w : (p->w < 0) ? -h / p->w : 1e30;
        double to_side = (flat > 0) ? (-out + sqrt(fmax(0, out * out + flat * gap))) / flat : 1e30;
        double c, s, u, v, w;

        if (to_end <= to_side) {
            p->x += to_end * p->u;
            p->y += to_end * p->v;
            break;
        }
        if (uniform() > r_port_wall)
            return ABSORBED;

        p->x += to_side * p->u;
        p->y += to_side * p->v;
        h += to_side * p->w;

        /* leave the wall in a random direction, w is along the inward normal */
        c = -p->x / r_port;
        s = -p->y / r_port;
        lambertian(&u, &v, &w);
        p->u = w * c - u * s;
        p->v = w * s + u * c;
        p->w = v;
        p->x = -c * r_port * (1 - 1e-12);
        p->y = -s * r_port * (1 - 1e-12);
    }
    return (p->w > 0) ? TO_SPHERE : TO_SAMPLE;
}

/* Follow light inside a sphere until it returns to the sample port or is gone.  The port
   is at z=0 and the center of the sphere is above it. */
static int cross_sphere(ray *p, int side, double *weight, int *skip_first)
{
    double z = 0, z_center = sqrt(R * R - r_port * r_port);

    while (1) {
        double zc = z - z_center, half = p->x * p->u + p->y * p->v + zc * p->w;
        double d = -half + sqrt(fmax(0, half * half - p->x * p->x - p->y * p->y - zc * zc + R * R));
        double nx, ny, nz, tx, ty, tz, size, u, v, w;

        p->x += d * p->u;
        p->y += d * p->v;
        z += d * p->w;

        if (z < 0 && p->w < 0) {        /* went through the port */
            p->x -= z / p->w * p->u;
            p->y -= z / p->w * p->v;
            return TO_SAMPLE;
        }

        if (side == 0 && z > z_center && p->x * p->x + p->y * p->y < r_entrance * r_entrance)
            return ABSORBED;

        if (*skip_first < 2)
            hits[side] += *weight;
        else
            *skip_first -= 2;   /* unscattered light only hits one spot */

        *weight *= r_wall;
        if (*weight < 1e-3) {
            if (uniform() > 0.1)
                return ABSORBED;
            *weight *= 10;
        }

        /* leave the wall in a random direction */
        nx = -p->x;
        ny = -p->y;
        nz = -(z - z_center);
        size = sqrt(nx * nx + ny * ny + nz * nz);
        nx /= size;
        ny /= size;
        nz /= size;
        lambertian(&u, &v, &w);
        if (fabs(nx) < 0.9) {
            tx = 0;
            ty = nz;
            tz = -ny;
        } else {
            tx = -nz;
            ty = 0;
            tz = nx;
        }
        size = sqrt(tx * tx + ty * ty + tz * tz);
        tx /= size;
        ty /= size;
        tz /= size;
        p->u = w * nx + u * tx + v * (ny * tz - nz * ty);
        p->v = w * ny + u * ty + v * (nz * tx - nx * tz);
        p->w = w * nz + u * tz + v * (nx * ty - ny * tx);
    }
}

/* Follow light that has just left the sample, or whatever is in its place, on one side. */
static void follow(ray p, int side, int in_port, int skip_first)
{
    double weight = 1;

    p.w = fabs(p.w);
    while (1) {
        int where = cross_port(&p, side);

        while (where == TO_SPHERE) {
            where = cross_sphere(&p, side, &weight, &skip_first);
            if (where == TO_SAMPLE)
                where = cross_port(&p, side);
        }
        if (where == ABSORBED)
            return;

        if (in_port == STANDARD) {
            weight *= r_std;
            lambertian(&p.u, &p.v, &p.w);
        } else {
            if (in_port == SAMPLE) {
                int scattered, out;
                if (side == 0)
                    p.w = -p.w; /* down, into the top of the sample */
                out = cross_sample(&p, &scattered);
                if (out == ABSORBED || misses_port(&p))
                    return;
                side = (out == UP) ? 0 : 1;
            } else
                side = 1 - side;
            if (spheres == 1 && side != skip_first)
                return;
            p.w = fabs(p.w);
        }
    }
}

static ray beam(void)
{
    ray p;
    double r = r_beam * sqrt(uniform()), phi = 2 * M_PI * uniform();
    p.x = r * cos(phi);
    p.y = r * sin(phi);
    p.u = 0;
    p.v = 0;
    p.w = 1;
    return p;
}

int main(int argc, char **argv)
{
    double sum[2] = { 0, 0 }, square[2] = { 0, 0 }, full[2] = { 0, 0 }, full2[2] = { 0, 0 };
    long i, photons, others;
    int k;

    if (argc != 21 && argc != 24) {
        fprintf(stderr, "ray_trace needs 20 or 23 numbers, see the top of ray_trace.c\n");
        return 1;
    }
    spheres = atoi(argv[1]);
    a = atof(argv[2]);
    b = atof(argv[3]);
    g = atof(argv[4]);
    n_layer[2] = atof(argv[5]);
    t_layer[2] = atof(argv[6]);
    b_layer[2] = b;
    R = atof(argv[7]) / 2;
    r_port = atof(argv[8]) / 2;
    r_entrance = atof(argv[9]) / 2;
    r_beam = atof(argv[10]) / 2;
    r_wall = atof(argv[11]);
    r_std = atof(argv[12]);
    n_layer[0] = n_layer[4] = 1;
    n_layer[1] = atof(argv[13]);
    t_layer[1] = atof(argv[14]);
    b_layer[1] = atof(argv[15]);
    n_layer[3] = atof(argv[16]);
    t_layer[3] = atof(argv[17]);
    b_layer[3] = atof(argv[18]);
    photons = atol(argv[19]);
    state[0] = (uint64_t) atol(argv[20]) * 0x9E3779B97F4A7C15ULL;
    state[1] = state[0] ^ 0xD1B54A32D192ED03ULL;
    if (argc == 24) {
        port_length[0] = atof(argv[21]);
        port_length[1] = atof(argv[22]);
        r_port_wall = atof(argv[23]);
    }
    for (i = 0; i < 20; i++)
        uniform();

    for (i = 0; i < photons; i++) {
        ray p = beam();
        int scattered, out = cross_sample(&p, &scattered);
        hits[0] = hits[1] = 0;
        if (out != ABSORBED && !misses_port(&p)) {
            int side = (out == UP) ? 0 : 1;
            follow(p, side, SAMPLE, side + ((side == 1 && !scattered) ? 2 : 0));
        }
        for (k = 0; k < 2; k++) {
            sum[k] += hits[k];
            square[k] += hits[k] * hits[k];
        }
    }

    others = photons / 2;
    for (i = 0; i < others; i++) {
        ray p = beam();
        hits[0] = hits[1] = 0;
        follow(p, 1, EMPTY, 1 + 2);
        full[1] += hits[1];
        full2[1] += hits[1] * hits[1];

        lambertian(&p.u, &p.v, &p.w);
        hits[0] = 0;
        follow(p, 0, STANDARD, 0);
        full[0] += hits[0];
        full2[0] += hits[0] * hits[0];
    }

    /* the standard and r_std cancel in M_R = r_std * sample / (r_std * full) */
    for (k = 0; k < 2; k++) {
        double m = (sum[k] / photons) / (full[k] / others);
        double e1 = (square[k] * photons / sum[k] / sum[k] - 1) / photons;
        double e2 = (full2[k] * others / full[k] / full[k] - 1) / others;
        printf("%.5f %.5f ", m, m * sqrt(e1 + e2));
    }
    printf("\n");
    return 0;
}
