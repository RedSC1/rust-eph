// External verification only: link against Taiyin and an independently built ERFA.
#include "erfa.h"
#include "internal/earth_orientation.h"
#include "taiyin/earth_rotation.h"

#include <iomanip>
#include <iostream>

int main() {
    using namespace taiyin;
    using namespace taiyin::dispatch;
    std::cout << std::setprecision(17);
    int64_t d, u;
    double f, v;
    while (std::cin >> d >> f >> u >> v) {
        const double T = static_cast<double>(d), U = static_cast<double>(u);
        const SplitJulianDate tt(d, f), ut(u, v);
        for (const int p : {PRECESSION_VONDRAK2011, PRECESSION_IAU2006, PRECESSION_IAU1976,
                PRECESSION_NEWCOMB1895, PRECESSION_IAU2000}) {
            for (const int n : {NUTATION_IAU2000B, NUTATION_IAU2000A, NUTATION_IAU1980}) {
                const bool std94 = p == PRECESSION_IAU1976 && n == NUTATION_IAU1980;
                const bool std00a = p == PRECESSION_IAU2000 && n == NUTATION_IAU2000A;
                const bool std00b = p == PRECESSION_IAU2000 && n == NUTATION_IAU2000B;
                const bool std06a = p == PRECESSION_IAU2006 && n == NUTATION_IAU2000A;
                const bool standard = std94 || std00a || std00b || std06a;
                internal::EarthOrientation orientation;
                Matrix3x3 cio;
                double gast;
                if (!internal::earth_orientation(p, n, tt, false, &orientation)
                    || !internal::celestial_intermediate_model(p, n, tt, 0.0, 0.0, &cio)
                    || !gast_model_rad(p, n, ut, tt, &gast)) return 2;
                Matrix3x3 npb = orientation.equator;
                const bool single_date = u == d && v == f;
                if (std94) {
                    double dp, de, pm[3][3], nm[3][3];
                    eraPmat76(T, f, pm);
                    eraNut80(T, f, &dp, &de);
                    eraNumat(eraObl80(T, f), dp, de, nm);
                    eraRxr(nm, pm, npb.m);
                    gast = single_date ? eraGst94(T, f)
                        : eraAnp(eraEra00(U, v) + eraGmst82(T, f) - eraEra00(T, f) + eraEqeq94(T, f));
                } else if (std00a) {
                    eraPnm00a(T, f, npb.m);
                    gast = eraGst00a(U, v, T, f);
                } else if (std00b) {
                    double dp, de, eps, rb[3][3], pm[3][3], bp[3][3], nm[3][3];
                    eraNut00b(T, f, &dp, &de);
                    eraPn00(T, f, dp, de, &eps, rb, pm, bp, nm, npb.m);
                    gast = single_date ? eraGst00b(T, f)
                        : eraAnp(eraGmst00(U, v, T, f) + eraEe00b(T, f));
                } else if (std06a) {
                    double x, y, s;
                    eraPnm06a(T, f, npb.m);
                    eraXys06a(T, f, &x, &y, &s);
                    // X,Y alone imply the north hemisphere in C2ixys.
                    // At extreme, nonphysical IAU 2006 extrapolations use
                    // Taiyin's full-matrix CIO instead of dropping the sign of Z.
                    if (npb.m[2][2] > 0.0) eraC2ixys(x, y, s, cio.m);
                    gast = eraGst06a(U, v, T, f);
                }
                std::cout << standard << ' ' << gast;
                for (const auto& row : npb.m) for (const auto value : row) std::cout << ' ' << value;
                for (const auto& row : cio.m) for (const auto value : row) std::cout << ' ' << value;
                std::cout << '\n';
            }
        }
    }
}
