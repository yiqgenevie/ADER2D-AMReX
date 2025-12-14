#include "AlphaSolver.H"
// #include "nchoosek.h"

#include <cmath>
#include <iostream>
#include <PARAMETERS.H>

/* ============================================================================
   Helper function: compute local maximum wave speed |u| + beta * c 
   using the ANRS-type formula at an interface (QL, QR).
   This is REQUIRED for adaptive alpha in FORCE–α schemes.
   ============================================================================ */
// static inline double ComputeMaxWaveSpeed_ANRS(const VECT_D& QL,
//                                               const VECT_D& QR,
//                                               int dir) // 0: X, 1: Y
// {
    
//     PARAMETERS_READ *Params = Params->getInstance();
//     // left state
//     VECT_D WL = C2P(QL);  // [rho, u, v, p]
//     double rhoL = WL[0];
//     double uL   = WL[1];
//     double vL   = WL[2];
//     double pL   = WL[3];

//     double unL = (dir == 0) ? uL : vL;                
//     double cL  = std::sqrt(Params->getGamma() * pL / rhoL);

//     // right state
//     VECT_D WR = C2P(QR);
//     double rhoR = WR[0];
//     double uR   = WR[1];
//     double vR   = WR[2];
//     double pR   = WR[3];

//     double unR = (dir == 0) ? uR : vR;
//     double cR  = std::sqrt(Params->getGamma() * pR / rhoR);

//     double sL = std::abs(unL) + 2.0 * cL;  // β=2.0
//     double sR = std::abs(unR) + 2.0 * cR;

//     return std::max(sL, sR);
// }

/* ============================================================================
   Riccardo-style (Davis) maximum wave speed:
   s = max(|u_n| + c)  —— 不再乘 β = 2
   ============================================================================ */
static inline double ComputeMaxWaveSpeed(const VECT_D& QL,
                                             const VECT_D& QR,
                                             int dir) // 0: X, 1: Y
{
    auto* prm   = PARAMETERS_READ::getInstance();
    const double gamma = prm->getGamma();

    const VECT_D WL = C2P(QL);
    const VECT_D WR = C2P(QR);

    const double unL = (dir == 0) ? WL[1] : WL[2];
    const double unR = (dir == 0) ? WR[1] : WR[2];

    const double cL  = std::sqrt(gamma * WL[3] / WL[0]);
    const double cR  = std::sqrt(gamma * WR[3] / WR[0]);

    return std::max(std::abs(unL) + cL,
                    std::abs(unR) + cR);
}

// AlphaSolver::AlphaSolver(double a1, double a2)
//     : m_alpha1(a1), m_alpha2(a2)
// {
// }

/* ============================================================================
   CFL threshold functions
   These depend ONLY on (alpha1, alpha2)
   ============================================================================ */

double AlphaSolver::CFL_C12() const
{
    return 1.0 / std::sqrt(m_alpha1 * m_alpha2);
}

double AlphaSolver::CFL_C2lim() const
{
    return std::sqrt(2.0 * m_alpha2 - 1.0) / m_alpha2;
}

double AlphaSolver::CFL_C1lim() const
{
    return std::sqrt(2.0 * m_alpha1 - 1.0) / m_alpha1;
}

// You define: C_F = 1 / sqrt(alpha1)
double AlphaSolver::CFL_CF() const
{
    return 1.0 / std::sqrt(m_alpha1);
}

/* ============================================================================
   Fallback used when the requested CFL is exceeded
   ============================================================================ */
double AlphaSolver::ThrowAlphaFallback(double c, double threshold) const
{
    std::cerr << "\n[AlphaSolver] CFL violation detected!\n"
              << "  c = " << c << ", threshold = " << threshold << "\n";

    if (std::isnan(c)) {
        std::cerr << "  c is NaN → problem is outside AlphaSolver.\n";
    }

    return m_alpha1;   // fallback: use alpha1
}

/* ============================================================================
   Adaptive alpha selection (FORCE–α)
   ============================================================================ */
double AlphaSolver::AdaptiveAlpha(const VECT_D& QL,
                                  const VECT_D& QR,
                                  double dt,
                                  double h,
                                  AlphaStrategy strategy,
                                  int dir) const
{
    // ---- 1. Compute local wave speed at the interface ----
    double lambda = ComputeMaxWaveSpeed(QL, QR, dir);

    // ---- 2. Compute non-dimensional c = λ Δt / Δx ----
    double c = lambda * dt / h;

    // ---- 3. Select alpha according to chosen strategy ----
    switch (strategy)
    {
        // --------------------------------------------------
        // Strategy A — Algorithm C
        // --------------------------------------------------
        case Strategy_A:
        {
            double c12 = CFL_C12();
            return (c <= c12) ? m_alpha2 : ThrowAlphaFallback(c, c12);
        }

        // --------------------------------------------------
        // Strategy B — Algorithm C+
        // --------------------------------------------------
        case Strategy_B:
        {
            double c12   = CFL_C12();
            double c2lim = CFL_C2lim();

            if (c <= c12)        return m_alpha2;
            else if (c <= c2lim) return m_alpha1;
            else                 return ThrowAlphaFallback(c, c2lim);
        }

        // --------------------------------------------------
        // Strategy C — your custom C12 / C_F variant
        // --------------------------------------------------
        case Strategy_C:
        {
            double c12 = CFL_C12();
            double cF  = CFL_CF();

            if (c <= c12) return m_alpha2;
            else if (c <= cF) return m_alpha1;
            else return ThrowAlphaFallback(c, cF);
        }

        // --------------------------------------------------
        // Strategy D — Algorithm C++
        // --------------------------------------------------
        case Strategy_D:
        {
            double c12   = CFL_C12();
            double c2lim = CFL_C2lim();
            double c1lim = CFL_C1lim();

            if (c <= c12)        return m_alpha2;
            else if (c <= c2lim) return m_alpha1;
            else if (c <= c1lim) return 1.0 / c1lim;
            else                 return ThrowAlphaFallback(c, c1lim);
        }

        // --------------------------------------------------
        // Strategy E — Extended C++
        // --------------------------------------------------
        case Strategy_E:
        {
            double c12   = CFL_C12();
            double c2lim = CFL_C2lim();
            double c1lim = CFL_C1lim();

            if (c <= c12)       return m_alpha2;
            else if (c <= c2lim) return m_alpha1;
            else if (c <= c1lim) return 1.0 / c1lim;
            else                return ThrowAlphaFallback(c, c1lim);
        }

        default:
        {
            std::cerr << "❌ [AlphaSolver] Unknown AlphaStrategy!\n";
            std::exit(EXIT_FAILURE);
        }
    }
}

/* ============================================================================
   Compute global c_max used for restricting dt
   c_max = CFLcoef * CFL_limit
   ============================================================================ */
double AlphaSolver::ComputeCmax(double CFLcoef, AlphaStrategy strategy) const
{
    double CFLMAX = 0.0;

    switch (strategy)
    {
        case Strategy_A: CFLMAX = CFL_C12();   break;
        case Strategy_B: CFLMAX = CFL_C2lim(); break;
        case Strategy_C: CFLMAX = CFL_CF();    break;
        case Strategy_D: CFLMAX = CFL_C1lim(); break;
        case Strategy_E: CFLMAX = CFL_C1lim(); break;

        default:
            std::cerr << "❌ [AlphaSolver] Unknown strategy in ComputeCmax!\n";
            std::exit(EXIT_FAILURE);
    }

    return CFLcoef * CFLMAX;
}
