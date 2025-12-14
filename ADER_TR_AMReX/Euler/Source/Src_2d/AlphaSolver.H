#ifndef ALPHASOLVER_H
#define ALPHASOLVER_H

#include <cmath>
#include <AMReX_ParmParse.H>

#include "GLOBAL.H"
#include "MACROS.H"

using namespace amrex;
using namespace std;

// -----------------------------------------------------------------------------
// ENUM: Different α–selection strategies for FORCE–α family
// -----------------------------------------------------------------------------
enum AlphaStrategy {
    Strategy_A = 0,   // Algorithm C
    Strategy_B,       // Algorithm C+
    Strategy_C,       // Custom (C12 / C_F)
    Strategy_D,       // Algorithm C++
    Strategy_E        // Extended C++
};

// -----------------------------------------------------------------------------
// CLASS: AlphaSolver
// Provides α and c_max for TT–FORCE–α / HEOC–FORCE–α fluxes.
// -----------------------------------------------------------------------------
class AlphaSolver
{
public:

    // Constructor — default a1 = a2 = 1.0
    // These values may be overwritten via inputs:
    //    forcealpha.a1 = ...
    //    forcealpha.a2 = ...
    AlphaSolver(double a1 = 1.0,
                double a2 = 1.0)
        : m_alpha1(a1), m_alpha2(a2)
    {
        ParmParse pp("forcealpha");
        pp.query("a1", m_alpha1);
        pp.query("a2", m_alpha2);
    }

    // Compute local α based on QL, QR, dt, dx, and chosen strategy.
    double AdaptiveAlpha(const VECT_D& QL,
                         const VECT_D& QR,
                         double dt,
                         double h,
                         AlphaStrategy strategy,
                         int dir) const;

    // Compute global c_max limit for FORCE–α schemes.
    double ComputeCmax(double CFLcoe,
                       AlphaStrategy strategy) const;

private:

    // α parameters (possibly set by inputs)
    double m_alpha1;
    double m_alpha2;

    // Critical CFL thresholds
    double CFL_C12()   const;   // 1 / sqrt(a1 * a2)
    double CFL_C2lim() const;   // sqrt(2*a2 - 1) / a2
    double CFL_CF()    const;   // 1 / sqrt(a1)
    double CFL_C1lim() const;   // sqrt(2*a1 - 1) / a1

    // Fallback value when c exceeds threshold
    double ThrowAlphaFallback(double c,
                              double threshold) const;
};

#endif // ALPHASOLVER_H
