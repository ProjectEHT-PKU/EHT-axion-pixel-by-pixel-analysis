#include "Axion_Radial.h"
#include <assert.h>
#include <float.h>
#include <stdio.h>
#include <string.h>

/* Independent table interpolation oracle: explicit endpoint, then brackets. */
static double reference_frequency(const char *name, double mu) {
    FILE *f = fopen(name, "r");
    assert(f != NULL);
    int rows;
    assert(fscanf(f, "%d", &rows) == 1);
    double x0, y0;
    assert(fscanf(f, "%lf,%lf", &x0, &y0) == 2);
    if (mu == x0) {
        fclose(f);
        return mu * y0;
    }
    for (int n = 1; n < rows; n++) {
        double x1, y1;
        assert(fscanf(f, "%lf,%lf", &x1, &y1) == 2);
        if (x0 <= mu && mu <= x1) {
            fclose(f);
            return mu * (y0 + (y1 - y0) * (mu - x0) / (x1 - x0));
        }
        x0 = x1;
        y0 = y1;
    }
    fclose(f);
    assert(0 && "oracle mass outside table");
    return NAN;
}

static void frequency_case(double spin, double mu) {
    char real[128], imag[128];
    snprintf(real, sizeof(real), "source/a=%g_l1m1_real.txt", spin);
    snprintf(imag, sizeof(imag), "source/a=%g_l1m1_ima.txt", spin);
    double complex actual = get_omega(mu, spin);
    double re = reference_frequency(real, mu);
    double im = reference_frequency(imag, mu);
    assert(isfinite(creal(actual)) && isfinite(cimag(actual)));
    assert(fabs(creal(actual) - re) <= 32 * DBL_EPSILON * fmax(1, fabs(re)));
    assert(fabs(cimag(actual) - im) <= 32 * DBL_EPSILON * fmax(1, fabs(im)));
    printf("PASS frequency a=%g alpha=%.17g omega=(%.17g,%.17g)\n",
           spin, mu, creal(actual), cimag(actual));
}

static void invalid_case(double mu) {
    double complex value = get_omega(mu, .9375);
    assert(isnan(creal(value)) && isnan(cimag(value)));
    printf("PASS reject unsupported/nonfinite alpha=%g\n", mu);
}

static void complex_radial_ode_case(double a, double mu) {
    /* Verify R_full(r) = ((r-rp)/(r-rm))^(-i*sigma) * Function_R_regular(r) satisfies
     * the Kerr radial Klein-Gordon ODE near the horizon and stays smooth at r = r_+. */
    const double dr = 1e-4;
    double complex om = get_omega(mu, a);
    struct Inter_variable iv = get_Intermediate_variables(1.0, a, om, mu);
    double rp = creal(iv.r_plus), rm = creal(iv.r_minus);
    double Xh[4] = {0, rp, 0, 0};
    double complex rh = Function_R_regular(Xh, a, mu);
    assert(isfinite(creal(rh)) && isfinite(cimag(rh)) && cabs(rh) > 0.0);
    assert(fabs(carg(rh)) < 1e-4);

    const double radii[] = {1.5, 2.0, 4.0};
    for (int k = 0; k < 3; k++) {
        double r0 = radii[k];
        double Xm[4] = {0, r0 - dr, 0, 0}, X0[4] = {0, r0, 0, 0}, Xp[4] = {0, r0 + dr, 0, 0};
        double complex Rm = cpow((r0 - dr - rp) / (r0 - dr - rm), -I * iv.sigma) * Function_R_regular(Xm, a, mu);
        double complex R0 = cpow((r0 - rp) / (r0 - rm), -I * iv.sigma) * Function_R_regular(X0, a, mu);
        double complex Rp = cpow((r0 + dr - rp) / (r0 + dr - rm), -I * iv.sigma) * Function_R_regular(Xp, a, mu);
        double dm = (r0 - 0.5 * dr) * (r0 - 0.5 * dr) - 2.0 * (r0 - 0.5 * dr) + a * a;
        double d0 = r0 * r0 - 2.0 * r0 + a * a;
        double dp = (r0 + 0.5 * dr) * (r0 + 0.5 * dr) - 2.0 * (r0 + 0.5 * dr) + a * a;
        double complex t1 = (dp * (Rp - R0) / dr - dm * (R0 - Rm) / dr) / dr;
        double complex K = (r0 * r0 + a * a) * om - a;
        double complex pot = (K * K) / d0 - (2.0 + mu * mu * r0 * r0 + a * a * om * om - 2.0 * a * om);
        double rel = cabs(t1 + pot * R0) / (cabs(t1) + cabs(pot * R0));
        printf("PASS complex KG ODE a=%g alpha=%g r=%.1f relative_residual=%.3e\n", a, mu, r0, rel);
        assert(rel < 1e-5);
    }
}

static void export_complex_table_case(void) {
    const char *tmp = "build/test_export_complex.csv";
    print_cable_complex(0.9375, 0.25, 0.25, tmp);
    FILE *f = fopen(tmp, "r");
    assert(f != NULL);
    double mu, r, amp, phase, max_amp = 0.0, prev_phase = 0.0;
    double rp = 1.0 + sqrt(1.0 - 0.9375 * 0.9375);
    int rows = 0, ext_rows = 0;
    while (fscanf(f, "%lf,%lf,%lf,%lf", &mu, &r, &amp, &phase) == 4) {
        assert(fabs(mu - 0.25) < 1e-12);
        assert(isfinite(amp) && isfinite(phase));
        if (r < rp) {
            assert(amp == 0.0);
        } else {
            if (amp > max_amp) max_amp = amp;
            if (ext_rows > 0) {
                assert(fabs(phase - prev_phase) < 0.2);
            }
            prev_phase = phase;
            ext_rows++;
        }
        rows++;
    }
    fclose(f);
    remove(tmp);
    assert(rows == 2400 && ext_rows > 2300);
    assert(fabs(max_amp - 1.0) < 1e-12);
    printf("PASS 4-col complex export: rows=%d exterior=%d max_amp=%.12f\n", rows, ext_rows, max_amp);
}

int main(void) {
    frequency_case(.9375, .1);
    frequency_case(.9375, .101);
    frequency_case(.9375, .15);
    frequency_case(.9375, .3);
    frequency_case(.9375, .316);
    frequency_case(.99, .074847);
    frequency_case(.99, .4);
    frequency_case(.99, .44);
    invalid_case(.09);
    invalid_case(.317);
    invalid_case(NAN);
    invalid_case(INFINITY);
    invalid_case(-INFINITY);
    complex_radial_ode_case(0.9375, 0.25);
    complex_radial_ode_case(0.99, 0.40);
    export_complex_table_case();
    puts("All radial boundary, ODE, and 4-column export tests passed.");
    return 0;
}
