#ifndef FAST_ERFC_H
#define FAST_ERFC_H

#include <cmath>

/* A fast evaluation of the complementary error function, which is where
 * almost all of the time in compute_tau goes.
 *
 * erfc is tabulated together with its derivative, -2/sqrt(pi) exp(-u^2), and
 * interpolated with a cubic Hermite polynomial. The error is below 1e-10
 * absolute, and below 1e-7 relative, so that differences
 * between nearby points are accurate even in the tail.
 *
 * Past ERFC_UMAX erfc is < 3e-17 and we return zero. */

#define ERFC_UMAX 6.0
#define ERFC_NTAB 1024

struct ErfcTable
{
    /*erfc, and minus its derivative multiplied by the spacing of the table*/
    double val[ERFC_NTAB+2];
    double slope[ERFC_NTAB+2];
    ErfcTable()
    {
        const double du = ERFC_UMAX/ERFC_NTAB;
        for(int i = 0; i < ERFC_NTAB+2; ++i) {
            const double u = i*du;
            val[i] = erfc(u);
            slope[i] = M_2_SQRTPI*exp(-u*u)*du;
        }
    }
};

/*Built once, at startup: defined in absorption.cpp.*/
extern const ErfcTable erfc_table;

inline double fast_erfc(const double uu)
{
    const double u = fabs(uu);
    double val = 0;
    if (u < ERFC_UMAX) {
        const double x = u*(ERFC_NTAB/ERFC_UMAX);
        const int i = (int) x;
        const double f = x - i;
        const double g = 1 - f;
        val = g*g*((1+2*f)*erfc_table.val[i] - f*erfc_table.slope[i])
            + f*f*((1+2*g)*erfc_table.val[i+1] + g*erfc_table.slope[i+1]);
    }
    return uu < 0 ? 2 - val : val;
}

#endif
