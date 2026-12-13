/* Test-only adapter; the Rust library does not link to Swiss Ephemeris. */
#include <stdio.h>
#include "swephexp.h"

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    swe_set_ephe_path(argv[1]);
    char models[48] = {0};
    snprintf(models, sizeof(models), "0,%d,%d,%d,0,0,0,%d", SEMOD_PREC_VONDRAK_2011,
             SEMOD_PREC_VONDRAK_2011, SEMOD_NUT_IAU_2000B, SEMOD_SIDT_IERS_CONV_2010);
    swe_set_astro_models(models, 0);
    char version[256] = {0};
    puts(swe_version(version));

    double tt, ut1, reference, offset, lon, lat;
    int option, target;
    char house;
    while (scanf("%lf %lf %lf %lf %d %d %lf %lf %c", &tt, &ut1, &reference, &offset,
                 &option, &target, &lon, &lat, &house) == 9) {
        const int settings[] = {0, SE_SIDBIT_ECL_DATE, SE_SIDBIT_ECL_T0, SE_SIDBIT_SSY_PLANE};
        if (option < 0 || option >= 4) return 2;
        swe_set_sid_mode(SE_SIDM_USER | settings[option], reference, offset);
        swe_set_delta_t_userdef(tt - ut1);

        char error[256] = {0};
        double body[6] = {0}, cusp[37] = {0}, axes[10] = {0};
        double raw[6] = {0};
        const int flags = SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_RADIANS;
        const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
        int status = swe_calc(tt, target, flags | SEFLG_SIDEREAL, body, error);
        if (status < 0 || (status & mask) != SEFLG_SWIEPH || !(status & SEFLG_SPEED)) {
            fprintf(stderr, "Swiss projected position failed at %.17g: %s\n", tt, error);
            return 3;
        }
        status = swe_calc(tt, target, flags | SEFLG_J2000 | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_ICRS, raw, error);
        if (status < 0 || (status & mask) != SEFLG_SWIEPH) return 4;
        status = swe_houses_ex2(ut1, SEFLG_SIDEREAL | SEFLG_RADIANS, lat, lon,
                                house, cusp, axes, NULL, NULL, error);
        printf("%.17g %.17g %.17g %d %.17g %.17g", body[0], body[1], body[3], status, axes[0], axes[1]);
        for (int i = 1; i <= 12; ++i) printf(" %.17g", cusp[i]);
        for (int i = 0; i < 6; ++i) printf(" %.17g", raw[i]);
        puts("");
    }
    return feof(stdin) ? 0 : 5;
}
