/* ------------------------------------------------------------------ */
/*                                                                    */
/*                    AMREX C++ NUMERICAL FLUX                        */
/*                                                                    */
/*                                                                    */
/*   This File contains functions to compute the numerical flux.      */
/*   An high-order ADER scheme with the Toro-Titarev GRP solver is    */
/*   implemented.                                                     */
/*                                                                    */
/*                                                                    */
/* ------------------------------------------------------------------ */             

// STD PACKAGES 

#include <iostream>
#include <sstream>
#include <fstream>
#include <string>
#include <cmath>
#include <math.h> 
#include <algorithm> 
#include <vector> 
#include <stdio.h>
#include <iomanip>
#include <tuple>


// MY HEADER & MACROS

#include "SRC2D_HEADER.H"
#include <PARAMETERS.H>
#include "MACROS.H"
#include "NUM_FLUX.H"
#include "GLOBAL.H"
#include "nchoosek.h"


// NAMESPACE

using namespace std ;
using namespace amrex ;

VECT_D NUMERICAL_FLUX::FORCE_ALPHA_Flux(const VECT_D& QL,
                                        const VECT_D& QR)
{
    //
    // AMReX profiling (optional)
    //
    BL_PROFILE_VAR("NUMERICAL_FLUX::FORCE_ALPHA_Flux", FORCE_ALPHA_Flux);

    // 1. Physical fluxes on left and right states
    VECT_D FL = this->FLUX_FUNCTION(QL);
    VECT_D FR = this->FLUX_FUNCTION(QR);

    // 2. Grid spacing h in the normal direction:
    //    X-direction -> dx, Y-direction -> dy.

	PARAMETERS_READ* Params = Params->getInstance();
	Real m_dx = Params->getDx(0);
	Real m_dy = Params->getDx(1);

    amrex::Real h = (m_Dir == "X") ? m_dx : m_dy;

    // 3. Time step dt:
    //    Riccardo’s convention: m_TAU and m_GLT_norm already store
    //    the information to recover dt.
    amrex::Real dt = m_TAU[0] / get<0>(m_GLT_norm[0]);

    // 4. FORCE-α parameter
    if (dt <= 0.0 || !std::isfinite(dt)) {
        amrex::Abort("FORCE_ALPHA_Flux: invalid dt recovered from m_TAU / m_GLT_norm");
    }
    if (h <= 0.0 || !std::isfinite(h)) {
        amrex::Abort("FORCE_ALPHA_Flux: invalid h (dx/dy)");
    }

    // 4. AlphaSolver 计算**局部自适应 α**
    // PARAMETERS_READ* Params = Params->getInstance();

    // 从 PARAMETERS 里拿策略 & (a1,a2)
    AlphaStrategy strategy =
        static_cast<AlphaStrategy>(Params->getAlphaStrategy());

    // AlphaSolver 构造函数会再从 probin 里的 forcealpha.a1/a2 覆盖
    AlphaSolver alphaSolver(Params->getAlpha1(), Params->getAlpha2());

    int dir_int = (m_Dir == "X" ? 0 : 1);

    double alpha = alphaSolver.AdaptiveAlpha(
        QL, QR, dt, h, strategy, dir_int
    );

    if (!(alpha > 0.0) || !std::isfinite(alpha)) {
        amrex::Abort("FORCE_ALPHA_Flux: AdaptiveAlpha returned non-positive / non-finite alpha");
    }
    // 5. Temporary vectors
    VECT_D LF_alpha(m_NVARS);
    VECT_D Q_half(m_NVARS);
    VECT_D LW(m_NVARS);
    VECT_D Flux(m_NVARS);

    // 6. LF–α part and LW intermediate state
    for (int v = 0; v < m_NVARS; ++v)
    {
        // Lax–Friedrichs–α flux
        LF_alpha[v] = 0.5 * (FL[v] + FR[v]) - 0.5 * h / (alpha * dt) * (QR[v] - QL[v]);

        // Lax–Wendroff intermediate state
        Q_half[v] = 0.5 * (QL[v] + QR[v]) - 0.5 * alpha * dt / h * (FR[v] - FL[v]);
    }

    // 7. LW flux evaluated at Q_half
    LW = this->FLUX_FUNCTION(Q_half);

    // 8. Final FORCE–α flux: average of LF–α and LW
    for (int v = 0; v < m_NVARS; ++v)
    {
        Flux[v] = 0.5 * (LF_alpha[v] + LW[v]);
    }

    return Flux;
}



/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                    GRP SOLVER: TORO-TITAREV                        */
/*                                                                    */
/* ------------------------------------------------------------------ */ 
                         

VECT_D NUMERICAL_FLUX::GRP_Solve( int i, int j, int GRP_Solver ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the numerical flux using the Toro-Titarev  */
	/*             solver for the generalised Riemann problem.        */
	/*                                                                */
	/* Input    :  i & j        the indexes identifying the cell      */
	/*                          boundary at which we compute the      */
	/*                          numerical flux ;                      */
	/*             GRP_Solver,  the GRP solver to be used:            */ 
	/*                          0 --> TR0;                            */
	/*                          1 --> TR1;                            */
	/*                          2 --> Toro_Titarev;                   */
    /*                                                                */
    /* Output   :  F_NUM,   the numerical flux using the desired GRP  */
    /*                      solver
	/*                                                                */
    /* -------------------------------------------------------------- */		
	
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::GRP_ToroTitarev()",GRP_ToroTitarev); 
    
    // For TR solvers, Extract History & Set indexes 
    
    // if( m_GRPSolv != TT ) // General one
	// 	this-> SetIndexes(i,j) ;  
    
    // if( GRP_Solver != 2 ) // Current one   
	// 	this-> ExtractHistoryTR() ;       

	if (GRP_Solver == TR0 || GRP_Solver == TR1)
		this->SetIndexes(i, j);

	if (GRP_Solver == TR0 || GRP_Solver == TR1)
	{
		this->ExtractHistoryTR();
	}
    
	for( int ps = 0 ; ps < m_NPS ; ps++ )
	{							
		/* LEADING TERM COMPUTATION */

		if (GRP_Solver == 0 || GRP_Solver == 1 ||
        GRP_Solver == 2 || GRP_Solver == 3)
		{
			this->LeadingTerm(ps);
		}
		
		// this-> LeadingTerm( ps ) ; 										
							
		/* HIGH-ORDER TERMS */
		
		switch( GRP_Solver )
		{
			case 0 : 
			{
				//this-> HighOrderTerms_TR0( ps ) ;
				break ; 
			}
			case 1 : 
			{
				this-> HighOrderTerms_TR1( ps ) ;
				this-> NumericalFluxGLPoints( ps ) ;
				break ; 
			}
			case 2 : 
			{
				this-> HighOrderTerms_TT( ps ) ; 
				this-> NumericalFluxGLPoints( ps ) ;
				break ; 
			}
			//new update by Yuechen
			case 3 : // TT–FORCE-α
			{
				this->HighOrderTerms_TT_FORCEALPHA(ps);
				this-> NumericalFluxGLPoints( ps ) ;
				break;
			}
			case 4 : // HEOC
			{
				// this->HighOrderTerms_HEOC(ps);
				this->NumericalFluxGLPoints_HEOC(ps);
				break;
			}
						
			case 5: // HEOC–FORCE-α
			{
				// this->HighOrderTerms_HEOC_FORCEALPHA(ps);
				this->NumericalFluxGLPoints_FORCEALPHA_HEOC(ps);
				break;
			}
			//new update by Yuechen
			default:
			{
				amrex::Abort("NUM_FLUX::GRP_Solve NOT FOUND. Abort");
				break;
			}			
		}
		
		/* NUMERICAL FLUX - SPACE GL POINT */
		
		// this-> NumericalFluxGLPoints( ps ) ;		
	}
	
	/* NUMERICAL FLUX AT THE CELL BOUNDARY */ 
	
	this-> NumericalFluxCellBoundary() ;
	
	if (m_GRPSolv == TR0 || m_GRPSolv == TR1)
	{
		this->SetGlobalTR_n();
	}

	return m_Flux ;
	
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                    MAIN CLASS MEMBER FUNCTIONS                     */
/*                                                                    */
/* ------------------------------------------------------------------ */ 

	
void NUMERICAL_FLUX::LeadingTerm( int p ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the leading term of the Taylor series      */
	/*             expansion. Also this function saves the leading    */
	/*             if TR0 is the GRP solver used for the simulation.  */
	/*                                                                */
	/* Input    :  p,  index of the space GL integration point ;      */
    /*                                                                */
    /* Output   :  m_QLEAD, class member; the leading term.           */
	/*                                                                */
    /* -------------------------------------------------------------- */	
	
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::LeadingTerm",LeadingTerm); 

	// Set Left & Right States
	
	m_QL = m_QL_WENO[ 0 ][ p ] ; 
	m_QR = m_QR_WENO[ 0 ][ p ] ; 
	
	// Compute Primitive variables & Sound Speed
	
	m_WL = C2P( m_QL ) ; 
	m_WR = C2P( m_QR ) ; 
	
	m_cL = sqrt( m_Gam*m_WL[ 3 ]/m_WL[ 0 ] ) ;
	m_cR = sqrt( m_Gam*m_WR[ 3 ]/m_WR[ 0 ] ) ;
	
	// Compute the Leading Term Using Exact or HLLC
	
	switch( m_RPSOLV )
	{
		case 0 :
		{
			this-> CRP_NL_EXACT() ; 
			break ;
		}
		case 1 :
		{
			this-> CRP_NL_ADAP_NONIT() ; 
			break ;
		}
		case 2 : 
		{
			// Use ADAP_NONIT to evaluate the leading order state
			this-> CRP_NL_ADAP_NONIT() ; 
			this-> HLLC_FLUX() ; 
			break ;
		}
		case 3 : 
		{
			// Use ADAP_NONIT to evaluate the leading order state
			this-> CRP_NL_ADAP_NONIT() ; 
			this-> HLL_FLUX() ; 
			break ;
		}

		//new update by Yuechen /////
		case 4:  // TT–FORCE-α（flux expansion）
        {	
			//use LW state and force alpha to compute leading term
        	this->FORCE_ALPHA_LeadingTerm();  // 封装到一个函数里（下面我给你写）
        	break;
    	}

    	// case 5:  // HEOC–FORCE-α（state expansion）
        // this->CRP_NL_ADAP_NONIT();   // 一样，只要 QLEAD
        // // no m_FluxLEAD
        // break;
		
		//new update by Yuechen /////
		default:
		{
			amrex::Abort("NUM_FLUX::LeadingTerm Riemann solver NOT FOUND. Abort");
			break;
		}			
	}
	
	// Compute the Eigenvalues and Eigenvectors 
	
	this->EIG_LEAD( ) ;
	
	// Copy the leading term
	
	if ( m_USE_FORT == false )
	{
		m_Q_DXY[ 0 ] = m_QLEAD ; 
	}
	else
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			m_Q_DXY_Fort[ v ] = m_QLEAD[ v ] ; 
		}
	}
	
	// TR0 SOLVER STORES THE LEADING TERM
	
	if( m_GRPSolv == TR0 ) 
		m_QTR_n[ p ] = m_QLEAD ; 
				
}

void NUMERICAL_FLUX::FORCE_ALPHA_LeadingTerm()
{
    //
    /* AMReX Profiling */
    //
    BL_PROFILE_VAR("NUMERICAL_FLUX::FORCE_ALPHA_LeadingTerm",
                   FORCE_ALPHA_LeadingTerm);

    // 1. Left and right conservative states at t = 0
    const VECT_D& QL = m_QL;
    const VECT_D& QR = m_QR;

    // 2. F(Q)
    VECT_D FL = this->FLUX_FUNCTION(QL);
    VECT_D FR = this->FLUX_FUNCTION(QR);

    // 3. Mesh spacing h in the current direction
    const amrex::Real h = (m_Dir == "X") ? m_dx : m_dy;   // Make sure you have called setSpace(dx,dy) elsewhere

    // 4. Recover Δt from τ and the normalised GL node
    const amrex::Real dt = m_TAU[0] / get<0>(m_GLT_norm[0]);

    // 5. α
    const amrex::Real alpha = m_alpha;  // You added this member in the class, set it outside with setAlpha(...)

    //////need modify !!! 6. t=0 FORCE-α numerical flux, stored in m_FluxLEAD
    for (int v = 0; v < m_NVARS; ++v)
    {
		m_FluxLEAD[v] = FORCE_ALPHA_Flux(QL, QR)[v];
    }

    // 7. Corresponding Lax–Wendroff-type Godunov state
    for (int v = 0; v < m_NVARS; ++v)
    {
        m_QLEAD[v] = 0.5 * (QL[v] + QR[v]) - 0.5 * alpha * dt / h * (FR[v] - FL[v]);
    }
}


/* ------------------------------------------------------------------ */             


void NUMERICAL_FLUX::HighOrderTerms_TR1( int p ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the High-order terms of the Taylor series  */
	/*             expansion when the GRP solver is TR1. Also this    */
	/*             function saves the first order term.               */
	/*                                                                */
	/* Input    :  p,   index of the GL space integration point ;     */
    /*                                                                */
    /* Output   :  m_Q_DTIME, class member; time derivatives for the  */
    /*                        Taylor series construction.             */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::HighOrderTerms_TR1",
    HighOrderTerms_TR1);
    
    /* FIRST TERM (as usual) */ 
    
    for( int c = 1 ; c <= 2 ; c++ )
	{					
		if( m_USE_FORT == false )
		{
			// Set Left & Right States
			
			m_QL_DXY = m_QL_WENO[ c ][ p ] ; 
			m_QR_DXY = m_QR_WENO[ c ][ p ] ;
			
			// Solve the linearised RP problem 
			
			this-> CRP_LIN( c ) ;
		}
		else
		{
			// Set Left & Right States
			
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_QL_DXY_Fort[ v ] = m_QL_WENO[ c ][ p ][ v ] ; 
				m_QR_DXY_Fort[ v ] = m_QR_WENO[ c ][ p ][ v ] ;
			}
			
			// Solve the linearised RP problem 
			
			if( m_Dir == "X" )
			{
				DERIVSOLVERX( m_L_EIG_Fort, m_R_EIG_Fort, 
				m_LAMBDA_Fort, m_QL_DXY_Fort, m_QR_DXY_Fort, 
				m_Q_DER_Fort ) ;
			}
			else
			{
				DERIVSOLVERY( m_L_EIG_Fort, m_R_EIG_Fort, 
				m_LAMBDA_Fort, m_QL_DXY_Fort, m_QR_DXY_Fort, 
				m_Q_DER_Fort ) ; 
			}
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_Q_DXY_Fort[ c*m_NVARS+v ] = m_Q_DER_Fort[ v ] ;
			
			}				
		}
	}
	
	// CK procedure
	
	this-> CK_TR1( ) ;
	
	// TR1 SOLVER STORES THE FIRST ORDER TERM
	
	if( m_EXPANS == FLUX )
	{
		std::cerr << " TR1 solver doesn't support FLUX EXPANSION" ; 					   
		std::_Exit(EXIT_FAILURE);	
	} 
	
	if( m_GRPSolv == TR1 && m_USE_FORT == false )
		m_QTR_n[ p ] = m_Q_DTIME[ 1 ] ; 
		
	if( m_GRPSolv == TR1 && m_USE_FORT == true ) 
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			m_QTR_n[ p ][ v ] = m_Q_DTIME_Fort[ m_NVARS + v ] ; 
		}
	}
	
	// TIME RECONSTRUCTION TO OBTAIN HIGHER-ORDER TERMS
	
	this-> TimeReconstruction_1(p) ;    
    		
}

/* ------------------------------------------------------------------ */             

void NUMERICAL_FLUX::HighOrderTerms_TT( int p ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the High-order terms of the Taylor series  */
	/*             expansion when the Toro-Titarev GRP is used. This  */
	/*             function also saves the first time drivative to be */
	/*             used when the general GRP solver is TR1.           */
	/*                                                                */
	/* Input    :  p,  index of the GL space integration point ;      */
    /*                                                                */
    /* Output   :  m_Q_DTIME, class member; time derivatives for the  */
    /*                        Taylor series construction.             */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::HighOrderTerms_TT",
    HighOrderTerms_TT); 
	
	int cnt ;
		
	for( int der = 1 ; der < m_M ; der++ )
	{	
		for( int c = 0 ; c <= der ; c++ )
		{			
			cnt = der*(der + 1)/2 + c ;
		    
		    if( m_USE_FORT == false )
		    {
				// Set Left & Right States
				
				m_QL_DXY = m_QL_WENO[ cnt ][ p ] ; 
				m_QR_DXY = m_QR_WENO[ cnt ][ p ] ;
				
				// Solve the linearised RP problem 
				
				this-> CRP_LIN( cnt ) ;
			}
			else
			{
				// Set Left & Right States
				
				for( int v = 0 ; v < m_NVARS ; v++ )
				{
					m_QL_DXY_Fort[ v ] = m_QL_WENO[ cnt ][ p ][ v ] ; 
					m_QR_DXY_Fort[ v ] = m_QR_WENO[ cnt ][ p ][ v ] ;
				}
				
				// Solve the linearised RP problem 
				
				if( m_Dir == "X" )
				{
					DERIVSOLVERX( m_L_EIG_Fort, m_R_EIG_Fort, 
					m_LAMBDA_Fort, m_QL_DXY_Fort, m_QR_DXY_Fort, 
					m_Q_DER_Fort ) ;
				}
				else
				{
					DERIVSOLVERY( m_L_EIG_Fort, m_R_EIG_Fort, 
					m_LAMBDA_Fort, m_QL_DXY_Fort, m_QR_DXY_Fort, 
					m_Q_DER_Fort ) ; 
				}
				for( int v = 0 ; v < m_NVARS ; v++ )
				{
					m_Q_DXY_Fort[ cnt*m_NVARS+v ] = m_Q_DER_Fort[ v ] ;
				
				}				
			}			
		}				
	}
	
	// CK Procedure to obtain the time derivative 
		
	if( m_USE_FORT == false )
	{
		this-> CK( ) ;
	}	
	else if( m_USE_FORT == true )
	{	
		int EXPANS = (int) m_EXPANS ;
		
		if( m_EXPANS == STATE )			
		{	
			CAUCHY_KOWA_FORT(m_Q_DXY_Fort, &m_Gam, &m_M, &EXPANS, 
			&m_Dir_Fort, m_Q_DTIME_Fort) ;
		}	 
		else if ( m_EXPANS == FLUX )	
		{
			CAUCHY_KOWA_FORT(m_Q_DXY_Fort, &m_Gam, &m_M, &EXPANS, 
			&m_Dir_Fort, m_F_DTIME_Fort) ; 
		}
	}	
	
	// TR1 SOLVER STORES THE FIRST ORDER TERM
	
	if( m_GRPSolv == TR1 && m_EXPANS == FLUX )
	{
		std::cerr << " TR1 solver doesn't support FLUX EXPANSION" ; 					   
		std::_Exit(EXIT_FAILURE);	
	} 
	
	if( m_GRPSolv == TR1 && m_USE_FORT == false )
		m_QTR_n[ p ] = m_Q_DTIME[ 1 ] ; 
		
	if( m_GRPSolv == TR1 && m_USE_FORT == true ) 
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			m_QTR_n[ p ][ v ] = m_Q_DTIME_Fort[ m_NVARS + v ] ; 
		}
	}
		
}

//new update by Yuechen/////////////
void NUMERICAL_FLUX::HighOrderTerms_TT_FORCEALPHA( int p )
{
    /* -------------------------------------------------------------- */
    /*                                                                */
    /* Purpose  :  Compute the high-order terms of the Taylor series  */
    /*             expansion when using the TT–FORCE-α variant.       */
    /*             The spatial derivatives are treated exactly as in  */
    /*             the standard Toro–Titarev solver, but here we      */
    /*             enforce a FLUX expansion (F^{(k)}(t)) to be used   */
    /*             later in NumericalFluxGLPoints.                    */
    /*                                                                */
    /* Input    :  p,  index of the GL space integration point ;      */
    /*                                                                */
    /* Output   :  m_F_DTIME (and/or m_F_DTIME_Fort), class members;  */
    /*             time derivatives of the flux for Taylor expansion. */
    /*                                                                */
    /* -------------------------------------------------------------- */

    //
    /* AMReX Profiling */
    //
    BL_PROFILE_VAR("NUMERICAL_FLUX::HighOrderTerms_TT_FORCEALPHA",
                   HighOrderTerms_TT_FORCEALPHA);

    int cnt;

    // 1) Linearised RP for all spatial derivatives d^{der}/dx^a dy^b
    for (int der = 1; der < m_M; der++)
    {
        for (int c = 0; c <= der; c++)
        {
            cnt = der*(der + 1)/2 + c;

            if (m_USE_FORT == false)
            {
                // Set left/right derivative states
                m_QL_DXY = m_QL_WENO[ cnt ][ p ];
                m_QR_DXY = m_QR_WENO[ cnt ][ p ];

                // Solve the linearised RP problem (same as TT)
                this->CRP_LIN( cnt );
            }
            else
            {
                // Fortran version: copy data and call derivative solver
                for (int v = 0; v < m_NVARS; v++)
                {
                    m_QL_DXY_Fort[ v ] = m_QL_WENO[ cnt ][ p ][ v ];
                    m_QR_DXY_Fort[ v ] = m_QR_WENO[ cnt ][ p ][ v ];
                }

                if (m_Dir == "X")
                {
                    DERIVSOLVERX( m_L_EIG_Fort, m_R_EIG_Fort,
                                  m_LAMBDA_Fort, m_QL_DXY_Fort,
                                  m_QR_DXY_Fort, m_Q_DER_Fort );
                }
                else
                {
                    DERIVSOLVERY( m_L_EIG_Fort, m_R_EIG_Fort,
                                  m_LAMBDA_Fort, m_QL_DXY_Fort,
                                  m_QR_DXY_Fort, m_Q_DER_Fort );
                }

                for (int v = 0; v < m_NVARS; v++)
                {
                    m_Q_DXY_Fort[ cnt*m_NVARS + v ] = m_Q_DER_Fort[ v ];
                }
            }
        }
    }

    // 2) CK procedure: here we ENFORCE FLUX expansion, so that
    //    m_F_DTIME (or m_F_DTIME_Fort) stores F^{(k)}(t) at t=0.

    if (m_USE_FORT == false)
    {
        // Save old expansion type in case it is used elsewhere
        auto oldExpans = m_EXPANS;

        m_EXPANS = FLUX;   // force FLUX expansion for TT–FORCE-α
        this->CK();        // this will now fill m_F_DTIME[der]
        m_EXPANS = oldExpans;
    }
    else
    {
        int EXPANS = (int)FLUX;  // 1 if enum {STATE=0, FLUX=1}, etc.

        CAUCHY_KOWA_FORT( m_Q_DXY_Fort, &m_Gam, &m_M, &EXPANS, &m_Dir_Fort, m_F_DTIME_Fort );
    }

    // 3) TR1-related stuff (kept for completeness, but TT–FORCE-α
    //    is not meant to be used with TR1)
    if (m_GRPSolv == TR1 && m_EXPANS == FLUX)
    {
        std::cerr << " TR1 solver doesn't support FLUX EXPANSION";
        std::_Exit(EXIT_FAILURE);
    }

    if (m_GRPSolv == TR1 && m_USE_FORT == false)
    {
        m_QTR_n[ p ] = m_Q_DTIME[ 1 ];
    }

    if (m_GRPSolv == TR1 && m_USE_FORT == true)
    {
        for (int v = 0; v < m_NVARS; v++)
        {
            m_QTR_n[ p ][ v ] = m_Q_DTIME_Fort[ m_NVARS + v ];
        }
    }
}


//new update by Yuechen/////////////

void NUMERICAL_FLUX::AllocateHEOCStorage()
{
    // Avoid reallocating if HEOC buffers have already been set up
    if (m_HEOC_allocated) return;

    m_HEOC_allocated = true;

    // 1) Time-derivative storage (C++ friendly):
    //    der = 0..m_M-1, each entry is a vector of size m_NVARS.
    //    m_Q_DTIME_L[der][v] and m_Q_DTIME_R[der][v] will store
    //    the k-th time derivative of each conserved variable
    //    on the left/right side at the interface.
    m_Q_DTIME_L.resize(m_M);
    m_Q_DTIME_R.resize(m_M);
    for (int der = 0; der < m_M; ++der)
    {
        m_Q_DTIME_L[der].assign(m_NVARS, 0.0);
        m_Q_DTIME_R[der].assign(m_NVARS, 0.0);
    }

    // 2) Fortran CK buffers:
    //    Number of spatial-derivative "slots" is M(M+1)/2,
    //    consistent with the (der, c) -> cnt indexing used in TT.
    int nDersSpace = m_M * (m_M + 1) / 2;

    // m_Q_DXY_Fort_*  : flattened array of spatial derivatives
    //                   (size = nDersSpace * m_NVARS),
    //                   passed as input to CAUCHY_KOWA_FORT.
    // m_Q_DTIME_Fort_*: flattened array of time derivatives
    //                   (size = m_M * m_NVARS),
    //                   returned by CAUCHY_KOWA_FORT and then
    //                   unpacked into m_Q_DTIME_L/R[der][v].
    m_Q_DXY_Fort_L.assign(nDersSpace * m_NVARS, 0.0);
    m_Q_DTIME_Fort_L.assign(m_M      * m_NVARS, 0.0);
    m_Q_DXY_Fort_R.assign(nDersSpace * m_NVARS, 0.0);
    m_Q_DTIME_Fort_R.assign(m_M      * m_NVARS, 0.0);
}

void NUMERICAL_FLUX::ComputeSideTimeDerivatives_HEOC(int ps)
{
    BL_PROFILE_VAR("NUMERICAL_FLUX::ComputeSideTimeDerivatives_HEOC",
                   ComputeSideTimeDerivatives_HEOC);

    AllocateHEOCStorage();

    // ---- 1) Build left-side Q_DXY_Fort_L from m_QL_WENO ----
    int nDersSpace = m_M * (m_M + 1) / 2;

    for (int der = 0; der < m_M; ++der)
    {
        for (int c = 0; c <= der; ++c)
        {
            int cnt = der * (der + 1) / 2 + c;  // same indexing as TT

            for (int v = 0; v < m_NVARS; ++v)
            {
                m_Q_DXY_Fort_L[cnt * m_NVARS + v] = m_QL_WENO[cnt][ps][v];
            }
        }
    }

    int EXPANS = (int)STATE;  // HEOC uses STATE expansion

    CAUCHY_KOWA_FORT(m_Q_DXY_Fort_L.data(),
                     &m_Gam,
                     &m_M,
                     &EXPANS,
                     &m_Dir_Fort,
                     m_Q_DTIME_Fort_L.data());

    // Unpack into m_Q_DTIME_L[der][v]
    for (int der = 0; der < m_M; ++der)
    {
        for (int v = 0; v < m_NVARS; ++v)
        {
            m_Q_DTIME_L[der][v] = m_Q_DTIME_Fort_L[der * m_NVARS + v];
        }
    }

    // ---- 2) Right side: same using m_QR_WENO ----
    for (int der = 0; der < m_M; ++der)
    {
        for (int c = 0; c <= der; ++c)
        {
            int cnt = der * (der + 1) / 2 + c;

            for (int v = 0; v < m_NVARS; ++v)
            {
                m_Q_DXY_Fort_R[cnt * m_NVARS + v] = m_QR_WENO[cnt][ps][v];
            }
        }
    }

    CAUCHY_KOWA_FORT(m_Q_DXY_Fort_R.data(),
                     &m_Gam,
                     &m_M,
                     &EXPANS,
                     &m_Dir_Fort,
                     m_Q_DTIME_Fort_R.data());

    for (int der = 0; der < m_M; ++der)
    {
        for (int v = 0; v < m_NVARS; ++v)
        {
            m_Q_DTIME_R[der][v] = m_Q_DTIME_Fort_R[der * m_NVARS + v];
        }
    }
}

void NUMERICAL_FLUX::NumericalFluxGLPoints_HEOC(int ps)
{
    BL_PROFILE_VAR("NUMERICAL_FLUX::NumericalFluxGLPoints_HEOC",
                   NumericalFluxGLPoints_HEOC);

    // 1) Compute left/right time derivatives Q^{(k)}_L, Q^{(k)}_R at this space GL point
    ComputeSideTimeDerivatives_HEOC(ps);

    // Q_L(0) and Q_R(0): WENO interface values at t = 0
    VECT_D QL0 = m_QL_WENO[0][ps];
    VECT_D QR0 = m_QR_WENO[0][ps];

    // 2) For each Gauss–Legendre time point, do HEOC evolution + nonlinear RP
    for (int pt = 0; pt < m_NPT; ++pt)
    {
        double tau = m_TAU[pt];  // local time (0 <= tau <= dt)

        // 2.1 Taylor expansion of Q_L(tau), Q_R(tau)
        VECT_D QL_tau = QL0;
        VECT_D QR_tau = QR0;

        for (int der = 1; der < m_M; ++der)
        {
            double coeff = std::pow(tau, der) / this->Factorial(der);
			// double coeff = std::pow(tau, der);

            for (int v = 0; v < m_NVARS; ++v)
            {
                QL_tau[v] += coeff * m_Q_DTIME_L[der][v];
                QR_tau[v] += coeff * m_Q_DTIME_R[der][v];
            }
        }

		// === 关键补充：用 tau 时刻的 QL_tau/QR_tau 更新 RP 所需的变量 ===
		m_QL = QL_tau;
		m_QR = QR_tau;

		m_WL = C2P(m_QL);  
		m_WR = C2P(m_QR);

		m_cL = std::sqrt(m_Gam * m_WL[3] / m_WL[0]);  
		m_cR = std::sqrt(m_Gam * m_WR[3] / m_WR[0]);

        // 2.2 At this tau, solve nonlinear RP(QL_tau, QR_tau)
        VECT_D Qstar_tau;

        // Temporarily overwrite m_QL, m_QR to reuse existing CRP_NL_* solvers
        // m_QL = QL_tau;
        // m_QR = QR_tau;

        switch (m_RPSOLV)
        {
        case 0: // EX
        {
            this->CRP_NL_EXACT();      // star state stored in m_QLEAD
            Qstar_tau = m_QLEAD;
            break;
        }
        case 1: // ADAP_NONIT
        {
            this->CRP_NL_ADAP_NONIT();
            Qstar_tau = m_QLEAD;
            break;
        }
        case 2: // HLLC
        {
            this->CRP_NL_ADAP_NONIT();
            this->HLLC_FLUX();         // also fills m_FluxLEAD if needed
            Qstar_tau = m_QLEAD;       // or use m_FluxLEAD directly for flux integration
            break;
        }
        case 3: // HLL
        {
            this->CRP_NL_ADAP_NONIT();
            this->HLL_FLUX();
            Qstar_tau = m_QLEAD;
            break;
        }
        default:
            amrex::Abort("HEOC: Riemann solver not implemented for this case");
        }

        // 2.3 Compute flux at this (space,time) GL point
        m_FLUX_XYT[ps][pt] = this->FLUX_FUNCTION(Qstar_tau);
    }
}

void NUMERICAL_FLUX::NumericalFluxGLPoints_FORCEALPHA_HEOC(int ps)
{	
	BL_PROFILE_VAR("NUMERICAL_FLUX::NumericalFluxGLPoints_HEOC",
                   NumericalFluxGLPoints_HEOC);

    // 1) Compute left/right time derivatives Q^{(k)}_L, Q^{(k)}_R at this space GL point
    ComputeSideTimeDerivatives_HEOC(ps);

    // Q_L(0) and Q_R(0): WENO interface values at t = 0
    VECT_D QL0 = m_QL_WENO[0][ps];
    VECT_D QR0 = m_QR_WENO[0][ps];

    // 2) For each Gauss–Legendre time point, do HEOC evolution + nonlinear RP
    for (int pt = 0; pt < m_NPT; ++pt)
    {
        double tau = m_TAU[pt];  // local time (0 <= tau <= dt)

        // 2.1 Taylor expansion of Q_L(tau), Q_R(tau)
        VECT_D QL_tau = QL0;
        VECT_D QR_tau = QR0;

        for (int der = 1; der < m_M; ++der)
        {
            double coeff = std::pow(tau, der) / this->Factorial(der);
			// double coeff = std::pow(tau, der);

            for (int v = 0; v < m_NVARS; ++v)
            {
                QL_tau[v] += coeff * m_Q_DTIME_L[der][v];
                QR_tau[v] += coeff * m_Q_DTIME_R[der][v];
            }
        }

		VECT_D F_tau = this->FORCE_ALPHA_Flux(QL_tau, QR_tau);

        // 2.3 把这个 (space,time) GL 点上的通量存入 m_FLUX_XYT
        m_FLUX_XYT[ps][pt] = F_tau;
    }
    
}

// // 把某一侧（左 / 右）的 WENO 导数拷到一个平铺的 Q_DXY_Fort 里
// void NUMERICAL_FLUX::Fill_Q_DXY_side(int ps,
//                                      bool left_side,
//                                      amrex::Real* Q_DXY_side)
// {
//     // cnt = der*(der+1)/2 + c，der=0..M-1, c=0..der
//     // der = 0 对应 leading term：QL or QR 本身
//     int idx = 0;
//     for (int der = 0; der < m_M; ++der)
//     {
//         for (int c = 0; c <= der; ++c)
//         {
//             int cnt = der*(der + 1)/2 + c;

//             const VECT_D& Q_dxy =
//                 left_side ? m_QL_WENO[cnt][ps]
//                           : m_QR_WENO[cnt][ps];

//             for (int v = 0; v < m_NVARS; ++v)
//             {
//                 Q_DXY_side[idx*m_NVARS + v] = Q_dxy[v];
//             }
//             ++idx;
//         }
//     }
// }

// void NUMERICAL_FLUX::ComputeSideTimeDerivatives_HEOC (int ps)
// {
//     // 1) 左侧：用 m_QL_WENO[...][ps] → Q_DXY_Fort_L → Q_DTIME_Fort_L
//     Fill_Q_DXY_side(ps, /*left_side=*/true,  m_Q_DXY_Fort_L.data());

//     int EXPANS = (int)STATE; // HEOC 用状态展开
//     CAUCHY_KOWA_FORT(m_Q_DXY_Fort_L.data(), &m_Gam, &m_M,
//                      &EXPANS, &m_Dir_Fort, m_Q_DTIME_Fort_L.data());

//     // 解包 Fortran 格式 → m_Q_DTIME_L[der][v]
//     int idx = 0;
//     for (int der = 0; der < m_M; ++der)
//     {
//         for (int c = 0; c <= der; ++c)
//         {
//             // 注意：der=0 是 Q 本身，der>=1 才是时间导数
//             if (der >= 1)
//             {
//                 for (int v = 0; v < m_NVARS; ++v)
//                 {
//                     m_Q_DTIME_L[der][v] = m_Q_DTIME_Fort_L[idx*m_NVARS + v];
//                 }
//             }
//             ++idx;
//         }
//     }

//     Fill_Q_DXY_side(ps, /*left_side=*/false, m_Q_DXY_Fort_R.data());

//     CAUCHY_KOWA_FORT(m_Q_DXY_Fort_R.data(), &m_Gam, &m_M,
//                      &EXPANS, &m_Dir_Fort, m_Q_DTIME_Fort_R.data());

//     idx = 0;
//     for (int der = 0; der < m_M; ++der)
//     {
//         for (int c = 0; c <= der; ++c)
//         {
//             if (der >= 1)
//             {
//                 for (int v = 0; v < m_NVARS; ++v)
//                 {
//                     m_Q_DTIME_R[der][v] = m_Q_DTIME_Fort_R[idx*m_NVARS + v];
//                 }
//             }
//             ++idx;
//         }
//     }
// }

// void NUMERICAL_FLUX::NumericalFluxGLPoints_HEOC (int ps)
// {
//     BL_PROFILE_VAR("NUMERICAL_FLUX::NumericalFluxGLPoints_HEOC",
//                    NumericalFluxGLPoints_HEOC);

//     // 1) 先算左右时间导数（各做一次 CK）
//     ComputeSideTimeDerivatives_HEOC(ps);

//     // t=0 的左/右守恒量
//     VECT_D QL0 = m_QL_WENO[0][ps];
//     VECT_D QR0 = m_QR_WENO[0][ps];

//     // 2) 对每个时间 Gauss-Legendre 点
//     for (int pt = 0; pt < m_NPT; ++pt)
//     {
//         amrex::Real tau = m_TAU[pt];

//         // 2.1 时间泰勒展开 Q_L(tau), Q_R(tau)
//         VECT_D QL_tau = QL0;
//         VECT_D QR_tau = QR0;

//         for (int der = 1; der < m_M; ++der)
//         {
//             amrex::Real coeff = std::pow(tau, der) /
//                                 this->Factorial(der);

//             for (int v = 0; v < m_NVARS; ++v)
//             {
//                 QL_tau[v] += coeff * m_Q_DTIME_L[der][v];
//                 QR_tau[v] += coeff * m_Q_DTIME_R[der][v];
//             }
//         }

//         // 2.2 在当前 tau，用非线性 Riemann 解 Q*_tau
//         // 这里有两个选择：
//         // A) 写一个显式 CRP_NL_EXACT(QL_tau, QR_tau, Qstar_tau)
//         // B) 偷懒：把 m_QL/m_QR 设成 QL_tau/QR_tau，调用现有 CRP_NL_EXACT()
//         VECT_D Qstar_tau;

//         switch (m_RPSOLV)
//         {
//         case EX:
//         {
//             // 方案 B：复用现有 CRP_NL_EXACT
//             m_QL = QL_tau;
//             m_QR = QR_tau;
//             this->CRP_NL_EXACT();  // Riccardo 版会写入 m_QLEAD or 类似
//             Qstar_tau = m_QLEAD;   // 假设他把 Riemann 星状态存到 m_QLEAD
//             break;
//         }
//         case ADAP_NONIT:
//         {
//             m_QL = QL_tau;
//             m_QR = QR_tau;
//             this->CRP_NL_ADAP_NONIT();
//             Qstar_tau = m_QLEAD;
//             break;
//         }
//         default:
//             amrex::Abort("HEOC: Riemann solver not implemented for this case");
//         }

//         // 2.3 用星状态算通量
//         m_FLUX_XYT[ps][pt] = this->FLUX_FUNCTION(Qstar_tau);
//     }
// }


// //new update by Yuechen/////////////

// void NUMERICAL_FLUX::HighOrderTerms_HEOC (int ps)
// {
//     BL_PROFILE_VAR("NUMERICAL_FLUX::HighOrderTerms_HEOC",
//                    HighOrderTerms_HEOC);

//     // 1) Allocate / resize time-derivative containers if needed
//     if ((int)m_Q_DTIME_L.size() != m_M)
//     {
//         m_Q_DTIME_L.assign(m_M, VECT_D(m_NVARS, 0.0));
//         m_Q_DTIME_R.assign(m_M, VECT_D(m_NVARS, 0.0));
//     }

//     // 2) Allocate / resize Fortran buffers
//     const int nDers = m_M*(m_M + 1)/2;
//     const int bufSize = nDers * m_NVARS;

//     if ((int)m_Q_DXY_Fort_L.size() != bufSize)
//     {
//         m_Q_DXY_Fort_L.assign(bufSize, 0.0);
//         m_Q_DTIME_Fort_L.assign(bufSize, 0.0);
//         m_Q_DXY_Fort_R.assign(bufSize, 0.0);
//         m_Q_DTIME_Fort_R.assign(bufSize, 0.0);
//     }

//     // 3) Compute left/right time derivatives via CK
//     ComputeSideTimeDerivatives_HEOC(ps);
// }



void NUMERICAL_FLUX::HighOrderTerms_HEOC_FORCEALPHA( int p )
{
    /* -------------------------------------------------------------- */
    /*                                                                */
    /* Purpose  :  Compute the high-order terms of the Taylor series  */
    /*             for the HEOC–FORCE-α variant. For the moment we    */
    /*             reuse the same linearised RP + CK procedure as     */
    /*             in the standard Toro–Titarev solver.               */
    /*                                                                */
    /* Input    :  p,  index of the GL space integration point ;      */
    /*                                                                */
    /* Output   :  m_Q_DTIME / m_F_DTIME, class members; time         */
    /*             derivatives for HEOC-type flux construction.       */
    /*                                                                */
    /* -------------------------------------------------------------- */

    BL_PROFILE_VAR("NUMERICAL_FLUX::HighOrderTerms_HEOC_FORCEALPHA",
                   HighOrderTerms_HEOC_FORCEALPHA);

    int cnt;

    // 1. 线性化黎曼解，和 TT 完全一样
    for (int der = 1; der < m_M; der++)
    {
        for (int c = 0; c <= der; c++)
        {
            cnt = der * (der + 1) / 2 + c;

            if (m_USE_FORT == false)
            {
                m_QL_DXY = m_QL_WENO[cnt][p];
                m_QR_DXY = m_QR_WENO[cnt][p];

                this->CRP_LIN(cnt);
            }
            else
            {
                for (int v = 0; v < m_NVARS; v++)
                {
                    m_QL_DXY_Fort[v] = m_QL_WENO[cnt][p][v];
                    m_QR_DXY_Fort[v] = m_QR_WENO[cnt][p][v];
                }

                if (m_Dir == "X")
                {
                    DERIVSOLVERX(m_L_EIG_Fort, m_R_EIG_Fort,
                                 m_LAMBDA_Fort, m_QL_DXY_Fort,
                                 m_QR_DXY_Fort, m_Q_DER_Fort);
                }
                else
                {
                    DERIVSOLVERY(m_L_EIG_Fort, m_R_EIG_Fort,
                                 m_LAMBDA_Fort, m_QL_DXY_Fort,
                                 m_QR_DXY_Fort, m_Q_DER_Fort);
                }

                for (int v = 0; v < m_NVARS; v++)
                {
                    m_Q_DXY_Fort[cnt * m_NVARS + v] = m_Q_DER_Fort[v];
                }
            }
        }
    }

    // 2. CK：这里你可以选择固定成 STATE 展开，用在 HEOC 的 Q(t) 重建上
    if (m_USE_FORT == false)
    {
        this->CK();
    }
    else
    {
        int EXPANS = (int)m_EXPANS;

        if (m_EXPANS == STATE)
        {
            CAUCHY_KOWA_FORT(m_Q_DXY_Fort, &m_Gam, &m_M,
                             &EXPANS, &m_Dir_Fort, m_Q_DTIME_Fort);
        }
        else if (m_EXPANS == FLUX)
        {
            CAUCHY_KOWA_FORT(m_Q_DXY_Fort, &m_Gam, &m_M,
                             &EXPANS, &m_Dir_Fort, m_F_DTIME_Fort);
        }
    }

}

//new update by Yuechen/////////////

/* ------------------------------------------------------------------ */             


void NUMERICAL_FLUX::NumericalFluxGLPoints( int ps ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the numerical flux at each GL space and    */
	/*             time integration point.                            */
	/*                                                                */
	/* Input    :  ps,  index of the GL space integration point.      */
    /*                                                                */
    /* Output   :  m_FLUX_XYT, class member; the numerical flux at    */
    /*             each space and time GL integration point.          */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::NumericalFluxGLPoints",
    NumericalFluxGLPoints); 
	
	double Cff ; 
	
	for( int pt = 0 ; pt < m_NPT ; pt++ )
	{				
		if( m_EXPANS == STATE )
		{
			/* STATE EXPANSION */
			
			// Zero-order term == Leading term	
						
			m_QTaylor = m_QLEAD ; 
		
			// Higher-order terms 
		
			for( int der = 1 ; der < m_M ; der++ )
			{
				Cff = 1.0/(this-> Factorial(der))*pow(m_TAU[ pt ],der);
						
				for( int v = 0 ; v < m_NVARS ; v++ )
				{	
					if( m_USE_FORT == false ) 
					{		
						m_QTaylor[ v ] += Cff*m_Q_DTIME[ der ][ v ] ;
					}
					else
					{
						m_QTaylor[ v ] += Cff*m_Q_DTIME_Fort[der*
						m_NVARS+v];
					}
				}
			}
			
			// Numerical Flux
						
			m_FLUX_XYT[ ps ][ pt ] = this-> FLUX_FUNCTION( m_QTaylor ) ;
		}
		else if( m_EXPANS == FLUX )
		{
			/* FLUX EXPANSION */
			
			// Zero-order term == Flux Leading term
							
			m_FluxTaylor = m_FluxLEAD ; 
		
			// Higher-order terms 
			
			for( int der = 1 ; der < m_M ; der++ )
			{
				Cff = 1.0/(this-> Factorial(der))*pow(m_TAU[ pt ],der);
							
				for( int v = 0 ; v < m_NVARS ; v++ )
				{	
					if( m_USE_FORT == false ) 
					{		
						m_FluxTaylor[ v ] += Cff*m_F_DTIME[ der ][ v ] ;
					}
					else
					{
						m_FluxTaylor[ v ] += Cff*m_F_DTIME_Fort[der*
						m_NVARS+v];
					}
				}
			}
			
			// Numerical Flux
						
			m_FLUX_XYT[ ps ][ pt ] = m_FluxTaylor ;
		}									
	}
	
} 


/* ------------------------------------------------------------------ */             


void NUMERICAL_FLUX::NumericalFluxCellBoundary( void )
{	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the final numerical flux at the given cell */
	/*             boundary.                                          */
	/*                                                                */   
    /* Output   :  m_Flux, class member; the final numerical flux at  */
    /*             the cell boundary.                                 */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
	//
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::NumericalFluxCellBoundary",
    NumericalFluxCellBoundary); 
	
	double TotalWeight ; 
	
    fill(m_Flux.begin(),m_Flux.end(),0) ;
	
	for( int ps = 0 ; ps < m_NPS ; ps++ )
	{
		for( int pt = 0 ; pt < m_NPT ; pt++ )
		{	
			TotalWeight = m_WeightsSpace[ ps ]*m_WeightsTime[ pt ] ; 
			
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_Flux[ v ] += TotalWeight*m_FLUX_XYT[ ps ][ pt ][ v ] ;
			}
		}
	}
	
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                 TIME RECONSTRUCTION  ROUTINES                      */
/*                                                                    */
/* ------------------------------------------------------------------ */ 


void NUMERICAL_FLUX::TimeReconstruction_1( int p )
{	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Perform the TR1 time reconstruction.               */
	/*                                                                */ 
	/* Input    :  ps,  index of the GL space integration point.      */ 
	/*                                                                */  
    /* Output   :  m_Q_DTIME, class member; the time derivatives (    */
    /*             starting from the second one) obtained using the   */
    /*             TR1 startegy.                                      */
	/*                                                                */
    /* -------------------------------------------------------------- */
       
	// RETURN IF ACCURACY IS 2 
			  
	if( m_M == 2 ) return ;
			
	/* PERFORM THE RECONSTRUCTION FOR EACH VARIABLE */
	
	bool useChar = false; // @rd609 should be a input to the class!  
	
	if(useChar)
	{

		amrex::Abort("characteristic decomposition not implemented yet"); // @rd609 impelment characteristic TR  

	}
	else
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{		
			// v-th variable stencil
			
			m_q_TR_Sten.clear() ;
			m_q_TR_Sten = m_QTR_hist[ p ][ v ] ; 

			m_q_TR_Sten.insert(m_q_TR_Sten.begin(),m_QTR_n[ p ][ v ]) ; 
			
			// Compute the TR Polynomial 
			
			this-> PolynomialsTR( ) ; 
			
			for( int i = 2 ; i < m_M ; i++ )
			{			
				/* i-th TIME DERIVATIVE FOR THE v-th VARIABLE */
				
				m_Q_DTIME[ i ][ v ] = m_P_TR[ i-1 ] ;  
			}		
		}
	}
		
}


/* ------------------------------------------------------------------ */             


void NUMERICAL_FLUX::PolynomialsTR( void ) 
{	
	int ind_Pol = ( m_TRW == 1 ) ? 0 : m_MTR ; 
	
	// Compute all the required TR Polynomials
	
	for( int k = ind_Pol ; k < m_MTR+1 ; k++ )
	{
		for( int i = 0 ; i < m_MTR+1 ; i++ )
		{	
			if( i == 0 ) 
			{
				m_Polys_TR[ i ][ k ] = m_q_TR_Sten[ 0 ] ; 
				continue ; 			
			}
			else if( i > k )
			{
				m_Polys_TR[ i ][ k ] = 0.0 ; 
				continue ; 
			}
			else
			{
				m_Polys_TR[ i ][ k ] = 0 ; 
			
				for( int j = 0 ; j < k+1 ; j++ )
				{	
					m_Polys_TR[ i ][ k ] += m_DmkMAT[k-1][i*(k+1)+j]*
											m_q_TR_Sten[ j ] ; 				
				}				
			}			
		}	
	}
	
	// The weighted TR polynomial
	
	if( m_TRW == false )
	{
		for( int i = 0 ; i < m_MTR+1 ; i++ )
		{
			m_P_TR[ i ] = m_Polys_TR[ i ][ m_MTR ] ;
		}
	}
	else
	{
		// Compute Weights 
		
		this-> TR_Alpha() ; 
		
		// Weighted average of all polynomials 
		
		for( int i = 0 ; i < m_MTR+1 ; i++ )
		{
			transform(m_Polys_TR[i].begin(),m_Polys_TR[i].end(),m_ALPHA.
			begin(),m_Polys_TR[i].begin(),[](double &x,double &y){ 
			return x*y;}) ;			
			m_P_TR[i] = accumulate(m_Polys_TR[i].begin(),m_Polys_TR[i].
			end(),0.0) ;
		}		
	}
	
}


/* ------------------------------------------------------------------ */             


void NUMERICAL_FLUX::TR_Alpha( void )
{
	double AlphaSum = 0 ; 
	double eps = 1.0E-6 ; 
	
	this-> TR_Beta() ;
	this-> TR_Gamma() ; 
	
	// Assuming q = 2
	
	transform(m_GAMMA.begin(),m_GAMMA.end(),m_BETA.begin(),m_ALPHA.
	begin(),[eps](double &x,double &y){ return x/((eps+y)*(eps+y));});
	
	AlphaSum = std::accumulate(m_ALPHA.begin(),m_ALPHA.end(),0.0) ;
    
    transform(m_ALPHA.begin(), m_ALPHA.end(), m_ALPHA.begin(), 
    [AlphaSum](double &z){ return z/AlphaSum; });
}


/* ------------------------------------------------------------------ */  

void NUMERICAL_FLUX::TR_Beta( void ) //@rd609 finish this to implement nicely for non constant dt k==4 and choice of Beta0
{
	if(m_ConstDt == true ) 
	{		
		for( int k = 1 ; k < m_MTR + 1 ; k++ )
		{
			switch( k ) 
			{
				case 1 : 
				{
					m_BETA[ k ] = pow(m_q_TR_Sten[0]-m_q_TR_Sten[1],2) ;
					break ; 
				}
				case 2 : 
				{
					m_BETA[ k ] = (61.0*pow(m_q_TR_Sten[0],2)+
					              160.0*pow(m_q_TR_Sten[1],2)+
					               25.0*pow(m_q_TR_Sten[2],2)+
					               74.0*m_q_TR_Sten[0]*m_q_TR_Sten[2] -
					              196.0*m_q_TR_Sten[0]*m_q_TR_Sten[1] -
					              124.0*m_q_TR_Sten[1]*m_q_TR_Sten[2])/
					              12.0 ; 					               
					break ; 
				}
				case 3 : 
				{
					m_BETA[ k ] = (3034.0*m_q_TR_Sten[0]*m_q_TR_Sten[0]  + 
								   16476.0*m_q_TR_Sten[1]*m_q_TR_Sten[1] + 
								   10536.0*m_q_TR_Sten[2]*m_q_TR_Sten[2] + 
								   814.0*m_q_TR_Sten[3]*m_q_TR_Sten[3]   - 
								   13989.0*m_q_TR_Sten[0]*m_q_TR_Sten[1] + 
								   10854.0*m_q_TR_Sten[0]*m_q_TR_Sten[2] - 
								   2933.0*m_q_TR_Sten[0]*m_q_TR_Sten[3]  - 
								   26097.0*m_q_TR_Sten[1]*m_q_TR_Sten[2] + 
								   7134.0*m_q_TR_Sten[1]*m_q_TR_Sten[3]  - 
								   5829.0*m_q_TR_Sten[2]*m_q_TR_Sten[3])/
								   180.0;	               
					break ; 
				}
				case 4 :
				{
					m_BETA[ k ] =     (2123.0/45.0)*m_q_TR_Sten[0]*m_q_TR_Sten[0]
									+ (9571.0/21.0)*m_q_TR_Sten[1]*m_q_TR_Sten[1]
									+ (45411.0/67.0)*m_q_TR_Sten[2]*m_q_TR_Sten[2]
									+ (22109.0/103.0)*m_q_TR_Sten[3]*m_q_TR_Sten[3]
									+ (2525.0/251.0)*m_q_TR_Sten[4]*m_q_TR_Sten[4]
									- (4641.0/16.0)*m_q_TR_Sten[0]*m_q_TR_Sten[1]
									+ (20381.0/59.0)*m_q_TR_Sten[0]*m_q_TR_Sten[2]
									- (4943.0/26.0)*m_q_TR_Sten[0]*m_q_TR_Sten[3]
									+ (3594.0/89.0)*m_q_TR_Sten[0]*m_q_TR_Sten[4]
									- (14354.0/13.0)*m_q_TR_Sten[1]*m_q_TR_Sten[2]
									+ (122184.0/199.0)*m_q_TR_Sten[1]*m_q_TR_Sten[3]
									- (23502.0/179.0)*m_q_TR_Sten[1]*m_q_TR_Sten[4]
									- (35739.0/47.0)*m_q_TR_Sten[2]*m_q_TR_Sten[3]
									+ (16193.0/99.0)*m_q_TR_Sten[2]*m_q_TR_Sten[4]
									- (7700.0/83.0)*m_q_TR_Sten[3]*m_q_TR_Sten[4];
					break;
				}
				default:
				{
					amrex::Abort("TR_Beta! not implemented for k > 4 Aborted!"); 
					break;
				}					
			}			
		}  	
	}
	else
	{
		VECT_D DTV = GLOBAL::dt_Vect; 
		const amrex::Real dt = m_TAU[ 0 ]/ get<0>( m_GLT_norm[ 0 ] ); 

		for( int k = 1 ; k < m_MTR + 1 ; k++ )
		{
			switch( k ) 
			{
				case 1 : 
				{					
					double Dt = DTV[0]; 
					double g = 1.0;

					Eigen::Matrix2d B1 = B1_f(g,Dt,dt);	

					m_BETA[ k ] = B1(0,0)*m_q_TR_Sten[0]*m_q_TR_Sten[0]+
					              B1(1,1)*m_q_TR_Sten[1]*m_q_TR_Sten[1]+
								  2*B1(0,1)*m_q_TR_Sten[0]*m_q_TR_Sten[1]; 
					break ; 
				}
				case 2 : 
				{
					double Dt = std::max(DTV[0],DTV[1]); 

					double g1 = DTV[0]/Dt;
					double g2 = DTV[1]/Dt;

					Eigen::Matrix3d B2 = B2_f(g1,g2,Dt,dt);

					m_BETA[ k ] = (B2(0,0)*pow(m_q_TR_Sten[0],2)+
					               B2(1,1)*pow(m_q_TR_Sten[1],2)+
					               B2(2,2)*pow(m_q_TR_Sten[2],2)+
					               2*B2(0,1)*m_q_TR_Sten[0]*m_q_TR_Sten[1]+
					               2*B2(0,2)*m_q_TR_Sten[0]*m_q_TR_Sten[2]+
					               2*B2(1,2)*m_q_TR_Sten[1]*m_q_TR_Sten[2]);
					break ; 				
				}
				case 3 : 
				{
					double Dt = std::max(DTV[0],std::max(DTV[1],DTV[2])); 

					double g1 = DTV[0]/Dt;
					double g2 = DTV[1]/Dt;
					double g3 = DTV[2]/Dt;

					Eigen::Matrix4d B3 = B3_f(g1,g2,g3,Dt,dt);

					m_BETA[ k ] = (B3(0,0)*pow(m_q_TR_Sten[0],2)+
					               B3(1,1)*pow(m_q_TR_Sten[1],2)+
					               B3(2,2)*pow(m_q_TR_Sten[2],2)+
								   B3(3,3)*pow(m_q_TR_Sten[3],2)+
					               2*B3(0,1)*m_q_TR_Sten[0]*m_q_TR_Sten[1]+
					               2*B3(0,2)*m_q_TR_Sten[0]*m_q_TR_Sten[2]+
								   2*B3(0,3)*m_q_TR_Sten[0]*m_q_TR_Sten[3]+
					               2*B3(1,2)*m_q_TR_Sten[1]*m_q_TR_Sten[2]+
								   2*B3(1,3)*m_q_TR_Sten[1]*m_q_TR_Sten[3]+
								   2*B3(2,3)*m_q_TR_Sten[2]*m_q_TR_Sten[3]);								
					break ; 
				}
				case 4 :
				{
					double Dt = std::max(DTV[0],std::max(DTV[1],std::max(DTV[2],DTV[3]))); 

					double g1 = DTV[0]/Dt;
					double g2 = DTV[1]/Dt;
					double g3 = DTV[2]/Dt;
					double g4 = DTV[3]/Dt;

					Eigen::Matrix<double,5,5> B4 = B4_f(g1,g2,g3,g4,Dt,dt);

					m_BETA[ k ] = (B4(0,0)*pow(m_q_TR_Sten[0],2)+
					               B4(1,1)*pow(m_q_TR_Sten[1],2)+
					               B4(2,2)*pow(m_q_TR_Sten[2],2)+
								   B4(3,3)*pow(m_q_TR_Sten[3],2)+
								   B4(4,4)*pow(m_q_TR_Sten[4],2)+
					               2*B4(0,1)*m_q_TR_Sten[0]*m_q_TR_Sten[1]+
					               2*B4(0,2)*m_q_TR_Sten[0]*m_q_TR_Sten[2]+
								   2*B4(0,3)*m_q_TR_Sten[0]*m_q_TR_Sten[3]+
								   2*B4(0,4)*m_q_TR_Sten[0]*m_q_TR_Sten[4]+
					               2*B4(1,2)*m_q_TR_Sten[1]*m_q_TR_Sten[2]+
								   2*B4(1,3)*m_q_TR_Sten[1]*m_q_TR_Sten[3]+
								   2*B4(1,4)*m_q_TR_Sten[1]*m_q_TR_Sten[4]+
								   2*B4(2,3)*m_q_TR_Sten[2]*m_q_TR_Sten[3]+
								   2*B4(2,4)*m_q_TR_Sten[2]*m_q_TR_Sten[4]+
								   2*B4(3,4)*m_q_TR_Sten[3]*m_q_TR_Sten[4]);								
					break ; 
				}
				default:
				{
					amrex::Abort("TR_Beta! not implemented for k > 2 Aborted!"); 
					break;
				}					
			}			
		}  	
	}

	
	if(m_MTR > 1)
	{
		// Kall Technique 
	
	    double eps = 1.0E-12 ; 
	    m_BETA[ 0 ] = m_BETA[ 1 ]*pow(m_BETA[1]/(eps+m_BETA[ 2 ]),2) ;
	}
	else
	{
		// Shu technique to determine the smoothness ind for const poly
			
		const amrex::Real dt = m_TAU[ 0 ]/ get<0>( m_GLT_norm[ 0 ] ); 

		m_BETA[ 0 ] = pow(dt,2) ;
		//m_BETA[ 0 ] = m_BETA[1];// rd609 mod here pow(dt,2) ;
	}
}


/* ------------------------------------------------------------------ */  


void NUMERICAL_FLUX::TR_Gamma( void )
{	
	const amrex::Real dt = m_TAU[ 0 ]/ get<0>( m_GLT_norm[ 0 ] ); 
	
	for( int k = 0 ; k < m_MTR ; k++ )
	{
		m_GAMMA[ k ] = pow(dt,m_MTR-k) ;   
	}
	
	m_GAMMA[ m_MTR ] = 1.0-std::accumulate(m_GAMMA.begin(),
	                   m_GAMMA.end()-1,0.0) ; 	                   
}

/* ------------------------------------------------------------------ */                        


void NUMERICAL_FLUX::ExtractHistoryTR( void )
{
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Extract the history of the numerical solution to   */
	/*             perform the time reconstruction.                   */
	/*                                                                */ 
    /* Output   :  m_QTR_hist, class member; the required history of  */
    /*             the numerical solution.                            */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
	int ind ;
	
	for( int l = 0 ; l < m_MTR ; l++ )
	{	
		for( int ps = 0 ; ps < m_NPS ; ps++ )
		{
			if( m_Dir == "X" ) 
			{
				ind = m_IndTR+m_NPS*(m_NX+1)*m_NY*l+ps ; 				
				m_QTR_hist[ ps ][ 0 ][ m_MTR-l-1 ] = GLOBAL::
				RH_TR_X[ ind ] ;
				m_QTR_hist[ ps ][ 1 ][ m_MTR-l-1 ] = GLOBAL::
				MX_TR_X[ ind ] ;
				m_QTR_hist[ ps ][ 2 ][ m_MTR-l-1 ] = GLOBAL::
				MY_TR_X[ ind ] ;
				m_QTR_hist[ ps ][ 3 ][ m_MTR-l-1 ] = GLOBAL::
				ET_TR_X[ ind ] ;		
			}
			else if( m_Dir == "Y" )
			{
				ind = m_IndTR+m_NPS*(m_NY+1)*m_NX*l+ps;				
				m_QTR_hist[ ps ][ 0 ][ m_MTR-l-1 ] = GLOBAL::
				RH_TR_Y[ ind ] ;
				m_QTR_hist[ ps ][ 1 ][ m_MTR-l-1 ] = GLOBAL::
				MX_TR_Y[ ind ] ;
				m_QTR_hist[ ps ][ 2 ][ m_MTR-l-1 ] = GLOBAL::
				MY_TR_Y[ ind ] ;
				m_QTR_hist[ ps ][ 3 ][ m_MTR-l-1 ] = GLOBAL::
				ET_TR_Y[ ind ] ;				
			}		        
		}				
	}	
	
}


/* ------------------------------------------------------------------ */


void NUMERICAL_FLUX::Compute_Dmk( void )
{	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Extract the coefficient matrix to speed up the     */
	/*             time reconstruction; it must be computed once per  */
	/*             time step ;                                        */
	/*                                                                */ 
    /* Output   :  m_DmkMAT, class member; the the coefficient matrix */
    /*             for the time reconstruction.                       */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
    double dt2 = GLOBAL::dtConstant*GLOBAL::dtConstant ; 
    
    for( int k = 0 ; k < m_MTR ; k++ )
	{
		if( m_TRW == false && k != m_MTR -1 ) continue ; 
		
		if( m_ConstDt == true )
		{
			switch( k ) 
			{
				case 0 : 
				{
					m_DmkMAT[ 0 ][ 0 ] = 1.0 ; 
					m_DmkMAT[ 0 ][ 1 ] = 0.0 ; 
					
					m_DmkMAT[ 0 ][ 2 ] =  1.0/GLOBAL::dtConstant ;				
					m_DmkMAT[ 0 ][ 3 ] = -1.0/GLOBAL::dtConstant ;	
					break ; 
				}
				case 1 : 
				{
					m_DmkMAT[ 1 ][ 0 ] = 1.0 ;
					m_DmkMAT[ 1 ][ 1 ] = 0.0 ; 
					m_DmkMAT[ 1 ][ 2 ] = 0.0 ;
					
					m_DmkMAT[ 1 ][ 3 ] =  1.5/GLOBAL::dtConstant ; 
					m_DmkMAT[ 1 ][ 4 ] = -2.0/GLOBAL::dtConstant ; 
					m_DmkMAT[ 1 ][ 5 ] =  0.5/GLOBAL::dtConstant ;
					
					m_DmkMAT[ 1 ][ 6 ] =  1.0/dt2 ; 
					m_DmkMAT[ 1 ][ 7 ] = -2.0/dt2 ;
					m_DmkMAT[ 1 ][ 8 ] =  1.0/dt2 ;	
					break ; 				
				}
			}
			if( k > 1 ) 
			{
				std::cerr << " TR1 reconstruction not implemented yet "
				          << " for M = 5 " << endl ;  					   
				std::_Exit(EXIT_FAILURE);		
			}
		}
		else
		{	
			for( int i = 0 ; i < k+2 ; i++ )
			{		
				for( int j = 0 ; j < k+2 ; j++ )
				{
					m_DmkMAT[k][i*(k+2)+j] = this-> D_mk(k+1,i,j) ; 	
				}		
			}
		}		
	}		
}


/* ------------------------------------------------------------------ */             


double NUMERICAL_FLUX::D_mk( int const l, int const m, int const k )
{	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the coefficient of the time-reconstruction */
    /*             in the general case of nonuniform time step sizes. */
	/*                                                                */ 
	/* Input    :  l,   degree of the interpolation polynomial ;      */
	/*             m,   order of the time derivative m = 0,...,l ;    */
	/*             k,   we are referring to the k-th Lagrange polyn.  */
	/*                                                                */ 
    /* Output   :  dmk, the matrix coefficeint.                       */
	/*                                                                */
    /* -------------------------------------------------------------- */
	
	double dmk, dd ; 
	double cc = 0 ; 
	double Beta_k = 1;
	
	VECT_I I(l+1) ;
	VECT_D DTV = GLOBAL::dt_Vect ; 
		
	for( int q = 0 ; q <= l ; q++ )
	{		
		I[ q ] = q ; 
		
		if( q == k ) continue ;		
		else
		{	
			double Sum1 = (q > k ) ? accumulate(DTV.begin()+k, 
			               DTV.begin()+q,0.0) : 0 ; 
			double Sum2 = (q < k ) ? accumulate(DTV.begin()+q,
			               DTV.begin()+k,0.0) : 0 ;			              
			Beta_k /= (Sum1 - Sum2) ; 			
		}		
	}
	
	I.erase(I.begin()+k) ;
	int nrows = this-> Factorial(I.size())/(this-> Factorial(I.size()-
	            l+m)*this->Factorial(l-m)) ;	
	
	MAT2_I COMB = nchoosek<int>(I,l-m) ;
	
	for( int i = 0 ; i < nrows ; i++ )
	{			
		dd = 1 ; 
				
		for( int j = 0 ; j < l-m ; j++ )		
			dd*= accumulate(DTV.begin(),DTV.begin()+COMB[ i ][ j ],0.0);			
			
		cc += dd ;		
	}
	
	dmk = Beta_k*this-> Factorial(m)*cc ; 
	
	return dmk ; 	
				 
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        FLUX FUNCTION                               */
/*                                                                    */
/* ------------------------------------------------------------------ */ 


VECT_D NUMERICAL_FLUX::FLUX_FUNCTION( VECT_D const & Q ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the flux function of the 1D Euler           */
	/*            equations for an ideal gas.                         */
	/*                                                                */
	/* Input    : Q,     the vector of conserved variables.           */
	/*                                                                */
	/* Output   : F, the flux function.                               */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //    
    BL_PROFILE_VAR("NUMERICAL_FLUX::FLUX_FUNCTION",FLUX_FUNCTION); 
    
    VECT_D F ( m_NVARS ) ;
    	
	double P = ( Q[ 3 ] - 0.5*( Q[ 1 ]*Q[ 1 ]/Q[ 0 ] + Q[ 2 ]*Q[ 2 ]/
	             Q[ 0 ] ) )*(m_Gam - 1) ;
	
	if( m_Dir == "X" )
	{     
		F[ 0 ] = Q[ 1 ] ;		
		F[ 1 ] = Q[ 1 ]*Q[ 1 ]/Q[ 0 ] + P ;	
		F[ 2 ] = Q[ 1 ]*Q[ 2 ]/Q[ 0 ] ;	
		F[ 3 ] = Q[ 1 ]/Q[ 0 ]*(Q[ 3 ] + P) ;
	}
	
	if( m_Dir == "Y" ) 
	{     
		F[ 0 ] = Q[ 2 ] ;		
		F[ 1 ] = Q[ 1 ]*Q[ 2 ]/Q[ 0 ] ;	
		F[ 2 ] = Q[ 2 ]*Q[ 2 ]/Q[ 0 ] + P ;	
		F[ 3 ] = Q[ 2 ]/Q[ 0 ]*( Q[ 3 ] + P ) ;
	}		

	return F ;		
	
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*          RIEMANN SOLVER: HLL EXACT OR ADAPTIVE NON-ITERATIVE       */
/*                                                                    */
/* ------------------------------------------------------------------ */ 


void NUMERICAL_FLUX::CRP_NL_ADAP_NONIT( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve the RP for the Euler equations with an IG     */
	/*            using a fast adaptive non-iterative Riemann solver. */
	/*                                                                */
	/* Output   : m_QLEAD, class member; the exact solution of the RP */
	/*                     for the Euler equations evaluated at the   */
	/*                     Godunov state.                             */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::CRP_NL_ADAP_NONIT",
    CRP_NL_ADAP_NONIT); 
    
    // ADJUST THE ORDER OF THE VARIABLES: NORMAL VELOCITY 
		
	if( m_Dir == "Y" )
	{  	
		double Unorm = m_WL[ 2 ] ; 
		m_WL[ 2 ] = m_WL[ 1 ] ; 
		m_WL[ 1 ] = Unorm ; 
		
		Unorm = m_WR[ 2 ] ; 
		m_WR[ 2 ] = m_WR[ 1 ] ; 
		m_WR[ 1 ] = Unorm ; 
	}     
    
    // CHECK THAT VACUUM IS NOT GENERATED     
    
    double DeltaU = m_WR[ 1 ] - m_WL[ 1 ] ; 
    
    bool Vacuum = ( m_G4*m_cL+ m_G4*m_cR ) <= DeltaU ;
    
    if( Vacuum )
    {	
		std::cerr << " The initial data is such that vacuum is\
					   generated. Program stopped. " ; 					   
		std::_Exit(EXIT_FAILURE);		
	}
	
	// ESTIMATE WAVE SPEEDS & STAR REGION 
	
	this-> ESTIME() ;     
	
	// SAMPLE THE SOLUTION 
	
	double csi = 0 ; 		
	
	this-> SAMPLE( csi ) ;
    
    // RE-ADJUST THE ORDER OF THE VARIABLES 	
	
	if( m_Dir == "Y" )
	{  
		double VnormEx = m_WLEAD[ 1 ] ; 
		double VLnormEx = m_WL[ 1 ] ; 
		double VRnormEx = m_WR[ 1 ] ; 
		m_WLEAD[ 1 ] = m_WLEAD[ 2 ] ;
		m_WL[ 1 ] = m_WL[ 2 ] ;
		m_WR[ 1 ] = m_WR[ 2 ] ;
		m_WLEAD[ 2 ] = VnormEx ;
		m_WL[ 2 ] = VLnormEx ;
		m_WR[ 2 ] = VRnormEx ; 			
	}
	
	// EXACT SOLUTION IN CONSERVATIVE VARIABLES
	
    m_QLEAD = P2C( m_WLEAD ) ;
    	
}


/* ------------------------------------------------------------------ */ 


void NUMERICAL_FLUX::CRP_NL_EXACT( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve  exactly the RP for the Euler equations with  */
	/*            an IG.                                              */
	/*                                                                */
	/* Output   : m_QLEAD, class member; the exact solution of the RP */
	/*                     for the Euler equations evaluated at the   */
	/*                     Godunov state.                             */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::CRP_NL_EXACT",CRP_NL_EXACT); 
    
	// ADJUST THE ORDER OF THE VARIABLES: NORMAL VELOCITY 
		
	if( m_Dir == "Y" )
	{  	
		double Unorm = m_WL[ 2 ] ; 
		m_WL[ 2 ] = m_WL[ 1 ] ; 
		m_WL[ 1 ] = Unorm ; 
		
		Unorm = m_WR[ 2 ] ; 
		m_WR[ 2 ] = m_WR[ 1 ] ; 
		m_WR[ 1 ] = Unorm ; 
	}     
    
    // CHECK THAT VACUUM IS NOT GENERATED     
    
    double DeltaU = m_WR[ 1 ] - m_WL[ 1 ] ; 
    
    bool Vacuum = ( m_G4*m_cL+ m_G4*m_cR ) <= DeltaU ;
    
    if( Vacuum )
    {	
		std::cerr << " The initial data is such that vacuum is\
					   generated. Program stopped. " ; 					   
		std::_Exit(EXIT_FAILURE);		
	}	
	   
    // PARAMETRES FOR THE NEWTON-RAPHSON METHOD
     
	double Err  = 1 ;
	int Iter    = 0 ; 	
	
	// NEWTON RAPHSON METHOD 	
	
	double POld ; 
	
	POld = this->GUESSP( ) ;

	while( Err > m_NR_TOL && Iter < m_NR_MaxIter && isnan( POld ) != 1 )
	{ 	
		m_PM = POld-(this->F_NR(POld,"L")+this->F_NR(POld,"R")+(m_WR[1]- 
		       m_WL[1]))/(this->dF_NR(POld,"L")+this->dF_NR(POld,"R")) ;
			    		
		Err = 2*fabs((m_PM-POld)/(m_PM+POld)) ; 		
		
		POld = fmax(m_PM, m_NR_TOL) ; 
		
		Iter += 1 ;		
	}
		
	if( Iter >= m_NR_MaxIter || isnan( POld ) == 1  ) 
	{

		std::cerr << " THE SOLVER CANNOT CONVERGE OR NAN " << std::endl;
		
		std::cerr << " *-------------------------------------------* " << std::endl;
		
		std::cerr << " m_WL = {rhoL,velXL,velYL,preL} ---> {" << m_WL[0] << ", " << m_WL[1] << ", " << m_WL[2] << ", " << m_WL[3] << "}; " << std::endl; 

		std::cerr << " ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ " << std::endl;
		
		std::cerr << " m_WR = {rhoR,velXR,velYR,preR} ---> {" << m_WR[0] << ", " << m_WR[1] << ", " << m_WR[2] << ", " << m_WR[3] << "}; " << std::endl;

		std::cerr << " *-------------------------------------------* " << std::endl;

		std::_Exit(EXIT_FAILURE) ; 					
	}	
		
	m_PM = POld ; 	
	
	m_UM = 0.5*(m_WL[ 1 ] + m_WR[ 1 ]) + 0.5*(this->F_NR(m_PM,"R") - 
	       this->F_NR(m_PM,"L")) ;	        	              
		
	// SAMPLE THE SOLUTION 
	
	double csi = 0 ;
	this-> SAMPLE( csi ) ;
    
    // RE-ADJUST THE ORDER OF THE VARIABLES 	
	
	if( m_Dir == "Y" )
	{  
		double VnormEx = m_WLEAD[ 1 ] ; 
		double VLnormEx = m_WL[ 1 ] ; 
		double VRnormEx = m_WR[ 1 ] ; 
		m_WLEAD[ 1 ] = m_WLEAD[ 2 ] ;
		m_WL[ 1 ] = m_WL[ 2 ] ;
		m_WR[ 1 ] = m_WR[ 2 ] ;
		m_WLEAD[ 2 ] = VnormEx ;
		m_WL[ 2 ] = VLnormEx ;
		m_WR[ 2 ] = VRnormEx ; 			
	}
	
	// EXACT SOLUTION IN CONSERVATIVE VARIABLES
	
    m_QLEAD = P2C( m_WLEAD ) ;
		
}


/* ------------------------------------------------------------------ */


void NUMERICAL_FLUX::HLL_FLUX( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve the RP for the Euler equations with an IG     */
	/*            using the HLL RP solver.                            */
	/*                                                                */
	/* Output   : m_FluxLEAD, class member; the leading term of the   */
	/*                        flux expansion using HLL approximate    */
	/*                        RP solver.                              */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::HLL_FLUX",HLL_FLUX); 
    
    // HLL FLUX     
    
    if( m_SL >= 0 )
	{	
		m_FluxLEAD = this->FLUX_FUNCTION( m_QL ) ;
		return ;
	}
	else if( m_SR < 0 )
	{	
		m_FluxLEAD = this->FLUX_FUNCTION( m_QR ) ;
		return ; 	
	}
	else
	{
		VECT_D FL = this-> FLUX_FUNCTION( m_QL ) ;
		VECT_D FR = this-> FLUX_FUNCTION( m_QR ) ;
		
		for( int i = 0 ; i < m_NVARS ; i++)
		{
			m_FluxLEAD[ i ] = (m_SR*FL[ i ] - m_SL*FR[ i ] + m_SL*m_SR*
			                  (m_QR[ i ] - m_QL[ i ]))/(m_SR - m_SL) ; 		
		}		
	}
			      
}
	

/* ------------------------------------------------------------------ */	


void NUMERICAL_FLUX::HLLC_FLUX( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve the RP for the Euler equations with an IG     */
	/*            using the HLLC RP solver.                           */
	/*                                                                */
	/* Output   : m_FluxLEAD, class member; the leading term of the   */
	/*                        flux expansion using HLLC approximate   */
	/*                        RP solver.                              */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::HLLC_FLUX",HLLC_FLUX); 
    
    VECT_D QLStar ( m_NVARS ) ;
    VECT_D QRStar ( m_NVARS ) ;
    
    double KL, KR ;
    
    // ADJUST THE ORDER OF THE VARIABLES: NORMAL VELOCITY 
    
    double VNormL = ( m_Dir == "X" ) ? m_WL[ 1 ] : m_WL[ 2 ] ; 
    double VNormR = ( m_Dir == "X" ) ? m_WR[ 1 ] : m_WR[ 2 ] ;  
    double VTanL  = ( m_Dir == "X" ) ? m_WL[ 2 ] : m_WL[ 1 ] ;
    double VTanR  = ( m_Dir == "X" ) ? m_WR[ 2 ] : m_WR[ 1 ] ; 		
	
    // HLLC FLUX     
    
    if( m_SL >= 0 )
	{	
		m_FluxLEAD = this->FLUX_FUNCTION( m_QL ) ;
		return ;
	}
	if( m_SR < 0 )
	{	
		m_FluxLEAD = this->FLUX_FUNCTION( m_QR ) ;
		return ; 	
	}		      
    
    KL = m_WL[ 0 ]*(m_SL - VNormL)/(m_SL - m_SM) ;
    KR = m_WR[ 0 ]*(m_SR - VNormR)/(m_SR - m_SM) ;
    
    
    QLStar[ 0 ] = KL ;
    QLStar[ 3 ] = KL*(m_QL[ 3 ]/m_QL[ 0 ] + (m_SM - VNormL)*( 
                  m_SM + m_WL[ 3 ]/( m_QL[ 0 ]*(m_SL - VNormL)))) ;
    
    
    QRStar[ 0 ] = KR ;
    QRStar[ 3 ] = KR*(m_QR[ 3 ]/m_QR[ 0 ] + (m_SM - VNormR)*( 
                  m_SM + m_WR[ 3 ]/(m_QR[ 0 ]*(m_SR - VNormR)))) ;
    
    
    QLStar[ 1 ] = ( m_Dir == "X" ) ? KL*m_SM : KL*VTanL ;
    QRStar[ 1 ] = ( m_Dir == "X" ) ? KR*m_SM : KR*VTanR ;
    
    QLStar[ 2 ] = ( m_Dir == "X" ) ? KL*VTanL : KL*m_SM ;
    QRStar[ 2 ] = ( m_Dir == "X" ) ? KR*VTanR : KR*m_SM ;
	
	if( m_SL < 0 && m_SM >= 0 ) 
	{	
		VECT_D FL = this-> FLUX_FUNCTION( m_QL ) ;
		
		for( int i = 0 ; i < m_NVARS ; i++)
		{
			m_FluxLEAD[ i ] = FL[ i ]+m_SL*(QLStar[ i ]-m_QL[ i ]) ;		
		}	
	}
	
	if( m_SM < 0 && m_SR >= 0 )
	{
		VECT_D FR = this-> FLUX_FUNCTION( m_QR ) ;
		
		for(int i = 0 ; i < m_NVARS ; i++)
		{
			m_FluxLEAD[ i ] = FR[ i ]+m_SR*(QRStar[ i ]-m_QR[ i ]) ;		
		}	
	}
	
}


/* ------------------------------------------------------------------ */	


void NUMERICAL_FLUX::ESTIME( void ){
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::ESTIME",ESTIME); 
    
	double COV, BL, BR, CUP, GEL, GER, PMAX, PMIN, PPV, PQ, PTL, PTR, 
	       QMAX, QUSER, SL, SM, SR ; 	
	
	/* COMPUTE GUESS PRESSURE FROM PVRS RIEMANN SOLVER */
	
	COV = 0.0 ; 
	QUSER = 2.0 ;
	
    CUP  = 0.25*(m_WL[ 0 ]+m_WR[ 0 ])*(m_cL+m_cR) ; 
    PPV  = 0.50*(m_WL[ 3 ]+m_WR[ 3 ])+0.5*(m_WL[ 1 ]-m_WR[ 1 ])*CUP ; 
    PPV  = fmax(0.0, PPV) ;
    PMIN = fmin(m_WL[ 3 ],m_WR[ 3 ]) ;
    PMAX = fmax(m_WL[ 3 ],m_WR[ 3 ]) ;
    QMAX = PMAX/PMIN ; 
  
    if( QMAX <= QUSER && ( PMIN <= PPV && PPV <= PMAX ) )
    {  
		// Select PRVS Riemann solver
 
        m_PM = PPV ;
        m_UM = 0.5*(m_WL[ 1 ]+m_WR[ 1 ])+0.5*(m_WL[ 3 ]-m_WR[ 3 ])/CUP ;   
	}
	else
	{ 
        BL = 1.0 - COV*m_WL[ 0 ] ;
        BR = 1.0 - COV*m_WR[ 0 ] ;
 
        if( PPV < PMIN )
        { 
			// Select Two-Rarefaction Riemann solver
 
            PQ   = pow(m_WL[ 3 ]/m_WR[ 3 ],m_G1) ; 
            m_UM = (PQ*m_WL[ 1 ]/m_cL/BL+m_WR[ 1 ]/m_cR/BR+m_G4*
                   (PQ-1.0)) ; 
            m_UM = m_UM/(PQ/m_cL/BL+1.0/m_cR/BR) ;
            PTL  = 1.0+m_G7*(m_WL[ 1 ] - m_UM)/m_cL/BL ;
            PTR  = 1.0+m_G7*(m_UM - m_WR[ 1 ])/m_cR/BR ;
            m_PM = 0.5*(m_WL[ 3 ]*pow(PTL,m_G3)+m_WR[ 3 ]*
                   pow(PTR,m_G3));
  	    }
  	    else
  	    { 
        	// Use Two-Shock Riemann solver with PVRS as estimate
 
            GEL = sqrt((m_G5*BL/m_WL[ 0 ])/(m_G6*m_WL[ 3 ]+PPV)) ;
            GER = sqrt((m_G5*BR/m_WR[ 0 ])/(m_G6*m_WR[ 3 ]+PPV)) ;
            
            m_PM = (GEL*m_WL[ 3 ]+GER*m_WR[ 3 ]-(m_WR[ 1 ]-m_WL[ 1 ]))/
                   (GEL+GER) ;
            m_UM = 0.5*(m_WL[ 1 ]+m_WR[ 1 ])+0.5*(GER*(m_PM-m_WR[ 3 ])- 
                   GEL*(m_PM - m_WL[ 3 ])) ;	     
        }
    }
   
    /* FIND SPEEDS */
	
	if( m_EXPANS == FLUX )
	{
		if( m_PM < m_WL[ 3 ] )
		{
			m_SL = m_WL[ 1 ] - m_cL ; 
		}
		else
		{
			m_SL = m_WL[ 1 ] - m_cL*sqrt(1.0+m_G2*(m_PM/m_WL[ 3 ]-1.0)); 
		}
		
		m_SM = m_UM ; 
		
		if( m_PM < m_WR[ 3 ] ) 
		{
			m_SR = m_WR[ 1 ] + m_cR ; 
		}
		else
		{
			m_SR = m_WR[ 1 ] + m_cR*sqrt(1.0+m_G2*(m_PM/m_WR[ 3 ]-1.0)); 
		}
	}
	
}


/* ------------------------------------------------------------------ */	


double NUMERICAL_FLUX::GUESSP( void ){  
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Provide a guess value for pressure in the Star      */
	/*            Region. The choice is made according to Adaptive    */
	/*            Riemann solver using the PVRS, TRRS and TSRS        */
	/*            approximate Riemann solvers.                        */
	/*                                                                */                                                     
	/* Output   : GuessP,  the Guess value for pressure to be used    */
	/*                     by the Newton Raphson method.              */
    /*                                                                */
    /* -------------------------------------------------------------- */ 
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::GUESSP",GUESSP); 
    
	double GuessP ;
        
    // COMPUTE GUESS PRESSURE FROM PVRS RIEMANN SOLVER 
    
    int QUSER ;
    double CUP, PPV, PMIN, PMAX, QMAX ; 
    
    CUP = 0.25*(m_WL[ 0 ] + m_WR[ 0 ])*(m_cL + m_cR) ;
    
    PPV = 0.5*(m_WL[ 3 ] + m_WR[ 3 ]) + 
          0.5*(m_WL[ 1 ] - m_WR[ 1 ])*CUP ;    
    PPV = fmax( 0.0, PPV ) ; 
    
    PMIN = fmin( m_WL[ 3 ], m_WR[ 3 ] ) ; 
    PMAX = fmax( m_WL[ 3 ], m_WR[ 3 ] ) ; 
   
    QMAX = PMAX/PMIN ; 
    QUSER = 2 ;
   
    bool FirstCond = ( QMAX <= QUSER ) && ( ( PMIN <= PPV ) && 
                     ( PMAX >= PPV ) ) ;    
    
    if( FirstCond )
    {	
		// SELECT PVRS RIEMANN SOLVER 
		
		GuessP = PPV ; 
		
	}
	else
	{	
		if( PPV < PMIN )
		{	
			// SELECT TWO-RAREFACTION RIEMANN SOLVER 
			
			double PQ, UM, PTL, PTR ; 
			
			PQ = pow( m_WL[ 3 ]/m_WR[ 3 ], m_G1 ) ;
			UM = ( PQ*m_WL[ 1 ]/m_cL + m_WR[ 1 ]/m_cR + 
			     m_G4*(PQ - 1.0))/( PQ/m_cL + 1.0/m_cR ) ; 
			     
			PTL = 1.0 + m_G7*(m_WL[ 1 ] - UM)/m_cL ; 
			PTR = 1.0 + m_G7*(UM - m_WR[ 1 ])/m_cR ; 
			
			GuessP = 0.5*( m_WL[ 3 ]*pow(PTL, m_G3) + 
			               m_WR[ 3 ]*pow(PTR, m_G3)) ;
			
		}
		else
		{	
			// SELECT TWO-SHOCK RIEMANN SOLVER WITH PVRS AS ESTIMATE
			
			double GEL, GER ; 
			
			GEL = sqrt((m_G5/m_WL[ 0 ])/(m_G6*m_WL[ 3 ] + PPV)) ;
			GER = sqrt((m_G5/m_WR[ 0 ])/(m_G6*m_WR[ 3 ] + PPV)) ;
			
			GuessP = (GEL*m_WL[ 3 ] + GER*m_WR[ 3 ] - 
			         (m_WR[ 1 ] - m_WL[ 1 ]))/(GEL + GER) ;			
		}					
	}
       
    
    return GuessP ; 
    	
	
}


/* ------------------------------------------------------------------ */


double NUMERICAL_FLUX::F_NR( double p, string LOR ){  
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : This is a function needed by the Exact Riemann      */
	/*            solver and in particular to compute the velocity    */
	/*            inside the Star region.                             */
	/*                                                                */
	/* Input    : p,    the pressure at which evaluate the function   */
	/*                  used by the Newton Raphson method ;           */
	/*            LOR,  string to identify left or right state.       */
	/*                                                                */
	/* Output   : f,   the value of the function for the pressure     */
	/*                 value p.                                       */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::F_NR",F_NR);
    
	double f ; 	
	
    double c_s = ( LOR == "L" ) ? m_cL : m_cR ; 
	double rlr = ( LOR == "L" ) ? m_WL[ 0 ] : m_WR[ 0 ] ; 
	double plr = ( LOR == "L" ) ? m_WL[ 3 ] : m_WR[ 3 ] ; 
  	
	double A = m_G5/rlr ;
    double B = m_G6*plr ;    
   
    // NEWTON RAPHSON FUNCTION     
  	
	if( p > plr )
	{ 	
		f = (p - plr)*sqrt(A/(p + B));		
	}
	else
	{	
		f = m_G4*c_s*(pow(p/plr, m_G1) - 1.0) ; 	
	}
		
		
	return f ;
	
	
}


/* ------------------------------------------------------------------ */


double NUMERICAL_FLUX::dF_NR( double p, string LOR ){  
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : This is a function needed by the Exact Riemann      */
	/*            solver and in particular by the Newton Raphson      */
	/*            method to find the pressure in the Star Region      */
	/*                                                                */
	/* Input    : p,   the pressure at which evaluate the function    */
	/*                 used by the Newton Raphson method ;            */
	/*            LOR,  string to identify left or right state.       */
	/*                                                                */
	/* Output   : df,  the value of the derivative of the function    */
	/*                 used by the Newton Raphson method at the       */
	/*                 pressure value p.                              */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::dF_NR",dF_NR);
    
    double df ; 
    
    double c_s = ( LOR == "L" ) ? m_cL : m_cR ; 
	double rlr = ( LOR == "L" ) ? m_WL[ 0 ] : m_WR[ 0 ] ; 
	double plr = ( LOR == "L" ) ? m_WL[ 3 ] : m_WR[ 3 ] ; 	
	
    // CALCULATION OF THE CONSTANTS A, B	
	  	
	double A = m_G5/rlr ;
    double B = m_G6*plr ;     
   
    // NEWTON RAPHSON DIFFERENTIAL FUNCTION     	
	
	if( p > plr )
	{ 	
		df = sqrt(A/(B + p))*(1 - 0.5*(p - plr)/(B + p)) ;		
	}
	else
	{	
		df = (1.0/(rlr*c_s))*pow(p/plr, -m_G2) ;	
	}    
	
	return df ; 	
	
}


/* ------------------------------------------------------------------ */


void NUMERICAL_FLUX::SAMPLE( double csi ){
	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Sample the solution throughout the wave pattern.    */
    /*            Pressure and Velocity in the Star Region are known  */
    /*            along with the pattern configuration.               */
	/*                                                                */
	/* Input    : PM,  pressure in the Star region ;                  */
	/*            UM,  velocity in the Star region ;                  */
	/*            csi, the value of the similarity variable csi = x/t */
	/*                 at which the exact solution is computed.       */
	/*                                                                */
	/* Output   : m_WLEAD,  class member; the exact solution of the   */
	/*                      RP expressed in primitive variables for   */
	/*                      the given csi.                            */
    /*                                                                */
    /* -------------------------------------------------------------- */   
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::SAMPLE",SAMPLE);
    
	if( m_UM > csi )
	{
		// choose left to the contact wave 		
		m_WLEAD[ 2 ] = m_WL[ 2 ] ; 
		
		if( m_PM > m_WL[ 3 ] )
		{
			// Left shock 
			double PML = m_PM/m_WL[ 3 ] ; 
			double SL  = m_WL[ 1 ] - m_cL*sqrt(m_G2*PML + m_G1) ; 
			if( csi <= SL )
			{
				// Sampled point is left data state 
				m_WLEAD[ 0 ] = m_WL[ 0 ] ; 
				m_WLEAD[ 1 ] = m_WL[ 1 ] ; 
				m_WLEAD[ 3 ] = m_WL[ 3 ] ; 			
			}
			else
			{
				// Sampled point is Star left state
				m_WLEAD[ 0 ] = m_WL[ 0 ]*(PML + m_G6)/(PML*m_G6 + 1.0) ; 
				m_WLEAD[ 1 ] = m_UM ;  
				m_WLEAD[ 3 ] = m_PM ; 				
			}			
		}
		else
		{
			// Left Rarefaction 
			double SHL = m_WL[ 1 ] - m_cL ; 
			
			if( csi <= SHL )
			{
				// Sampled point is left data state 
				m_WLEAD[ 0 ] = m_WL[ 0 ] ; 
				m_WLEAD[ 1 ] = m_WL[ 1 ] ; 
				m_WLEAD[ 3 ] = m_WL[ 3 ] ; 				
			}
			else
			{
				double CML = m_cL*pow(m_PM/m_WL[ 3 ],m_G1) ; 
                double STL = m_UM - CML ;
                
                if( csi > STL )
                {
					// Sampled point is Star left state
					m_WLEAD[ 0 ] = m_WL[ 0 ]*pow(m_PM/m_WL[ 3 ],
					               1.0/m_Gam) ;  
					m_WLEAD[ 1 ] = m_UM ;  
					m_WLEAD[ 3 ] = m_PM ;
				}
				else
				{
					// Sampled point is inside left fan
					double C = m_G5*(m_cL+m_G7*(m_WL[ 1 ]-csi)) ;
					m_WLEAD[ 0 ] = m_WL[ 0 ]*pow(C/m_cL,m_G4) ;  
					m_WLEAD[ 1 ] = m_G5*(m_cL+m_G7*m_WL[ 1 ]+csi) ; 					
					m_WLEAD[ 3 ] = m_WL[ 3 ]*pow(C/m_cL,m_G3) ; 			
				}			
			}
		}
	}
	else
	{
		// choose right to the contact wave 		
		m_WLEAD[ 2 ] = m_WR[ 2 ] ; 
		
		if( m_PM > m_WR[ 3 ] )
		{
			// Right shock 
			double PMR = m_PM/m_WR[ 3 ] ; 
			double SR  = m_WR[ 1 ] + m_cR*sqrt(m_G2*PMR + m_G1) ; 
			
			if( csi >= SR )
			{
				// Sampled point is right data state 
				m_WLEAD[ 0 ] = m_WR[ 0 ] ; 
				m_WLEAD[ 1 ] = m_WR[ 1 ] ; 
				m_WLEAD[ 3 ] = m_WR[ 3 ] ; 			
			}
			else
			{
				// Sampled point is Star right state
				m_WLEAD[ 0 ] = m_WR[ 0 ]*(PMR + m_G6)/(PMR*m_G6 + 1.0) ; 
				m_WLEAD[ 1 ] = m_UM ;  
				m_WLEAD[ 3 ] = m_PM ; 				
			}			
		}
		else
		{
			// Right Rarefaction 
			double SHR = m_WR[ 1 ] + m_cR ; 
			
			if( csi >= SHR )
			{
				// Sampled point is right data state 
				m_WLEAD[ 0 ] = m_WR[ 0 ] ; 
				m_WLEAD[ 1 ] = m_WR[ 1 ] ; 
				m_WLEAD[ 3 ] = m_WR[ 3 ] ; 				
			}
			else
			{
				double CMR = m_cR*pow(m_PM/m_WR[ 3 ],m_G1) ; 
                double STR = m_UM + CMR ;
                
                if( csi <= STR )
                {
					// Sampled point is Star right state
					m_WLEAD[ 0 ] = m_WR[ 0 ]*pow(m_PM/m_WR[ 3 ],
					               1.0/m_Gam) ;  
					m_WLEAD[ 1 ] = m_UM ;  
					m_WLEAD[ 3 ] = m_PM ;
				}
				else
				{
					// Sampled point is inside righ fan
					double C = m_G5*(m_cR-m_G7*(m_WR[ 1 ]-csi)) ;
					m_WLEAD[ 0 ] = m_WR[ 0 ]*pow(C/m_cR,m_G4) ;  
					m_WLEAD[ 1 ] = m_G5*(-m_cR+m_G7*m_WR[ 1 ]+csi) ; 					
					m_WLEAD[ 3 ] = m_WR[ 3 ]*pow(C/m_cR,m_G3) ; 			
				}			
			}
		}
	}		
	
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                LINEAR SOLVER FOR SPACE DERIVATIVES                 */
/*                                                                    */
/* ------------------------------------------------------------------ */
 

void NUMERICAL_FLUX::EIG_LEAD( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the eigen structure needed to convert to    */
	/*            characteristic variables and then transform back.   */
	/*                                                                */
	/* Input    : Q, the conservative variables ;                     */
	/*            Dir, a string for the direction: "X" or "Y".        */     
	/*                                                                */               
	/* Output   : R,   as input; the matrix of right eigenvectors ;   */            
    /*            L,   as input; the matrix of left eigenvectors.     */       
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::EIG_LEAD",EIG_LEAD);
    
	m_WLEAD = C2P( m_QLEAD ) ; 
	m_cLEAD = sqrt( m_Gam*m_WLEAD[ 3 ]/m_WLEAD[ 0 ] ) ;
		
	// Compute Eigenvalues
	
	double RHOS, US, VS, ES, VTOTS, PS, AS, HS;
	double G1 = m_Gam - 1.0 ;		 
	
	RHOS = m_WLEAD[ 0 ] ;  
	US   = m_WLEAD[ 1 ] ; 
	VS   = m_WLEAD[ 2 ] ; 
	ES   = m_QLEAD[ 3 ] ; 
  
	VTOTS = US*US + VS*VS ; 
	PS = G1*(ES - 0.5*RHOS*VTOTS) ;
	AS = sqrt(m_Gam*PS/RHOS) ;
	HS = 0.5*VTOTS + AS*AS/G1 ;
	
	if( m_USE_FORT == false )
	{		
		if( m_Dir == "X" )
		{		
			m_LAMBDA_LEAD[ 0 ] = m_WLEAD[ 1 ] - m_cLEAD ;
			m_LAMBDA_LEAD[ 1 ] = m_WLEAD[ 1 ] ;
			m_LAMBDA_LEAD[ 2 ] = m_WLEAD[ 1 ] ;
			m_LAMBDA_LEAD[ 3 ] = m_WLEAD[ 1 ] + m_cLEAD ;
			
			m_R_EIG_LEAD[ 0 ]  = 1.0  ;           
			m_R_EIG_LEAD[ 4 ]  = US - AS ;        
			m_R_EIG_LEAD[ 8 ]  = VS ;             
			m_R_EIG_LEAD[ 12 ] = HS - US*AS ;     
			
			m_R_EIG_LEAD[ 1 ]  = 1.0 ;
			m_R_EIG_LEAD[ 5 ]  = US ;
			m_R_EIG_LEAD[ 9 ]  = VS ;
			m_R_EIG_LEAD[ 13 ] = 0.5*VTOTS ;
			
			m_R_EIG_LEAD[ 2 ]  = 0.0 ;           
			m_R_EIG_LEAD[ 6 ]  = 0.0 ;            
			m_R_EIG_LEAD[ 10 ] = 1.0 ;            
			m_R_EIG_LEAD[ 14 ] = VS  ;            
			
			m_R_EIG_LEAD[ 3 ]  = 1.0 ;
			m_R_EIG_LEAD[ 7 ]  = US + AS ;
			m_R_EIG_LEAD[ 11 ] = VS ;
			m_R_EIG_LEAD[ 15 ] = HS + US*AS ;
			
			m_L_EIG_LEAD[ 0 ]  =  HS*G1/(2*AS*AS) + (US - AS)/(2*AS);
			m_L_EIG_LEAD[ 4 ]  = -HS*G1/(AS*AS) + 2.0 ;                                  
			m_L_EIG_LEAD[ 8 ]  = -VS ;                                  
			m_L_EIG_LEAD[ 12 ] =  HS*G1/(2*AS*AS) - (US + AS)/(2*AS);    
			
			m_L_EIG_LEAD[ 1 ]  = -US*G1/(2*AS*AS) - 1.0/(2*AS) ;     
			m_L_EIG_LEAD[ 5 ]  =  US*G1/(AS*AS) ;    
			m_L_EIG_LEAD[ 9 ]  =  0.0 ;    
			m_L_EIG_LEAD[ 13 ] = -US*G1/(2*AS*AS) + 1.0/(2*AS) ; 
			
			m_L_EIG_LEAD[ 2 ]  = -VS*G1/(2*AS*AS) ;     
			m_L_EIG_LEAD[ 6 ]  =  VS*G1/(AS*AS) ;    
			m_L_EIG_LEAD[ 10 ] =  1.0 ;    
			m_L_EIG_LEAD[ 14 ] = -VS*G1/(2*AS*AS) ; 
			
			m_L_EIG_LEAD[ 3 ]  =  G1/(2*AS*AS) ;    
			m_L_EIG_LEAD[ 7 ]  = -G1/(AS*AS) ;     
			m_L_EIG_LEAD[ 11 ] =  0.0 ;    
			m_L_EIG_LEAD[ 15 ] =  G1/(2*AS*AS) ;
		}
		else
		{
			m_LAMBDA_LEAD[ 0 ] = m_WLEAD[ 2 ] - m_cLEAD ;
			m_LAMBDA_LEAD[ 1 ] = m_WLEAD[ 2 ] ;
			m_LAMBDA_LEAD[ 2 ] = m_WLEAD[ 2 ] ;
			m_LAMBDA_LEAD[ 3 ] = m_WLEAD[ 2 ] + m_cLEAD ;
			
			m_R_EIG_LEAD[ 0 ]  = 1.0 ;               
			m_R_EIG_LEAD[ 4 ]  = US ;             
			m_R_EIG_LEAD[ 8 ]  = VS - AS ;        
			m_R_EIG_LEAD[ 12 ] = HS - VS*AS ;     
			
			m_R_EIG_LEAD[ 1 ]  = 0.0 ; 
			m_R_EIG_LEAD[ 5 ]  = 1.0 ;
			m_R_EIG_LEAD[ 9 ]  = 0.0 ;
			m_R_EIG_LEAD[ 13 ] = US ;		
			
			m_R_EIG_LEAD[ 2 ]  = 1.0 ;            
			m_R_EIG_LEAD[ 6 ]  = US ;           
			m_R_EIG_LEAD[ 10 ] = VS ;             
			m_R_EIG_LEAD[ 14 ] = 0.5*VTOTS ;      
			
			m_R_EIG_LEAD[ 3 ]  = 1.0 ; 
			m_R_EIG_LEAD[ 7 ]  = US ;
			m_R_EIG_LEAD[ 11 ] = VS + AS ;
			m_R_EIG_LEAD[ 15 ] = HS + VS*AS ;
			
			m_L_EIG_LEAD[ 0 ]  =  HS*G1/(2*AS*AS) + (VS - AS)/(2*AS) ;
			m_L_EIG_LEAD[ 4 ]  = -US ;                                 
			m_L_EIG_LEAD[ 8 ]  = -HS*G1/(AS*AS) + 2.0 ;                                  
			m_L_EIG_LEAD[ 12 ] =  HS*G1/(2*AS*AS) - (VS + AS)/(2*AS) ;    
			
			m_L_EIG_LEAD[ 1 ]  = -US*G1/(2*AS*AS) ;     
			m_L_EIG_LEAD[ 5 ]  =  1.0 ;    
			m_L_EIG_LEAD[ 9 ]  =  US*G1/(AS*AS) ;    
			m_L_EIG_LEAD[ 13 ] = -US*G1/(2*AS*AS) ; 
			
			m_L_EIG_LEAD[ 2 ]  = -VS*G1/(2*AS*AS) - 1.0/(2*AS) ;     
			m_L_EIG_LEAD[ 6 ]  =  0.0 ;   
			m_L_EIG_LEAD[ 10 ] =  VS*G1/(AS*AS) ;     
			m_L_EIG_LEAD[ 14 ] = -VS*G1/(2*AS*AS) + 1.0/(2*AS) ; 
			
			m_L_EIG_LEAD[ 3 ]  =  G1/(2*AS*AS) ;    
			m_L_EIG_LEAD[ 7 ]  =  0.0 ;     
			m_L_EIG_LEAD[ 11 ] = -G1/(AS*AS) ;  
			m_L_EIG_LEAD[ 15 ] =  G1/(2*AS*AS) ;
		}
	}
	else
	{
		US   = ( m_Dir == "X" ) ? m_WLEAD[ 1 ] : m_WLEAD[ 2 ] ; 
		VS   = ( m_Dir == "X" ) ? m_WLEAD[ 2 ] : m_WLEAD[ 1 ] ;   
					
		m_LAMBDA_Fort[ 0 ] = US - m_cLEAD ;
		m_LAMBDA_Fort[ 1 ] = US ;
		m_LAMBDA_Fort[ 2 ] = US ;
		m_LAMBDA_Fort[ 3 ] = US + m_cLEAD ;				
		
		m_R_EIG_Fort[ 0 ]  = 1.0  ;           
		m_R_EIG_Fort[ 4 ]  = US - AS ;        
		m_R_EIG_Fort[ 8 ]  = VS ;             
		m_R_EIG_Fort[ 12 ] = HS - US*AS ;     
		
		m_R_EIG_Fort[ 1 ]  = 1.0 ;
		m_R_EIG_Fort[ 5 ]  = US ;
		m_R_EIG_Fort[ 9 ]  = VS ;
		m_R_EIG_Fort[ 13 ] = 0.5*VTOTS ;
		
		m_R_EIG_Fort[ 2 ]  = 0.0 ;           
		m_R_EIG_Fort[ 6 ]  = 0.0 ;            
		m_R_EIG_Fort[ 10 ] = 1.0 ;            
		m_R_EIG_Fort[ 14 ] = VS  ;            
		
		m_R_EIG_Fort[ 3 ]  = 1.0 ;
		m_R_EIG_Fort[ 7 ]  = US + AS ;
		m_R_EIG_Fort[ 11 ] = VS ;
		m_R_EIG_Fort[ 15 ] = HS + US*AS ;
		
		m_L_EIG_Fort[ 0 ]  =  HS*G1/(2*AS*AS) + (US - AS)/(2*AS);
		m_L_EIG_Fort[ 4 ]  = -HS*G1/(AS*AS) + 2.0 ;                                  
		m_L_EIG_Fort[ 8 ]  = -VS ;                                  
		m_L_EIG_Fort[ 12 ] =  HS*G1/(2*AS*AS) - (US + AS)/(2*AS);    
		
		m_L_EIG_Fort[ 1 ]  = -US*G1/(2*AS*AS) - 1.0/(2*AS) ;     
		m_L_EIG_Fort[ 5 ]  =  US*G1/(AS*AS) ;    
		m_L_EIG_Fort[ 9 ]  =  0.0 ;    
		m_L_EIG_Fort[ 13 ] = -US*G1/(2*AS*AS) + 1.0/(2*AS) ; 
		
		m_L_EIG_Fort[ 2 ]  = -VS*G1/(2*AS*AS) ;     
		m_L_EIG_Fort[ 6 ]  =  VS*G1/(AS*AS) ;    
		m_L_EIG_Fort[ 10 ] =  1.0 ;    
		m_L_EIG_Fort[ 14 ] = -VS*G1/(2*AS*AS) ; 
		
		m_L_EIG_Fort[ 3 ]  =  G1/(2*AS*AS) ;    
		m_L_EIG_Fort[ 7 ]  = -G1/(AS*AS) ;     
		m_L_EIG_Fort[ 11 ] =  0.0 ;    
		m_L_EIG_Fort[ 15 ] =  G1/(2*AS*AS) ;		
	}
		
}


/* ------------------------------------------------------------------ */


void NUMERICAL_FLUX::CRP_LIN( int cnt ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve the linearised RP for the IG Euler equations. */
	/*                                                                */
	/* Input    : cnt   index of the spatial derivative according to  */
	/*                  the standard ordering used in the code.       */
	/*                                                                */
	/* Output   : m_Q_DXY, class member; solution of the linearised   */
	/*                     RP for the given spatial derivative.       */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::CRP_LIN",CRP_LIN);
    
    
	/* SOLUTION AT x/t = 0 */	
	
	double alpha = 0 ;
	
	if( m_LAMBDA_LEAD[ 0 ] >= 0.0 )
	{
		if( m_USE_FORT == false )
		{
			m_Q_DXY[ cnt ] = m_QL_DXY ;	
		}
		else
		{
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_Q_DXY_Fort[ cnt*m_NVARS+v ] = m_QL_DXY[ v ] ; 
			}
		}	
		return ; 
		 
	}
	if( m_LAMBDA_LEAD[ 3 ] <= 0.0 )
	{
		if( m_USE_FORT == false )
		{
			m_Q_DXY[ cnt ] = m_QR_DXY ;	
		}
		else
		{
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_Q_DXY_Fort[ cnt*m_NVARS+v ] = m_QR_DXY[ v ] ; 
			}
		} 
		return ; 
	}
	
	/* EIG DECOMPOSITION */
     
    std::transform(m_QR_DXY.begin(), m_QR_DXY.end(), m_QL_DXY.begin(), 
    m_DQ.begin(), std::minus<double>()); 
	
	if( m_LAMBDA_LEAD[ 1 ] >= 0.0 )
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			 alpha += m_L_EIG_LEAD[ v ]*m_DQ[ v ] ; 	
		}
		
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			if( m_USE_FORT == false )
			{
				m_Q_DXY[ cnt ][ v ] = m_QL_DXY[ v ] + 
				m_R_EIG_LEAD[ v*m_NVARS ]*alpha ;
			}
			else
			{
				m_Q_DXY_Fort[ cnt*m_NVARS+v ] = m_QL_DXY[ v ] + 
				m_R_EIG_LEAD[ v*m_NVARS ]*alpha ;
			}
		}		
	}
	else
	{
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			 alpha += m_L_EIG_LEAD[ 3*m_NVARS+v ]*m_DQ[ v ] ; 	
		}
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			if( m_USE_FORT == false )
			{
				m_Q_DXY[ cnt ][ v ] = m_QR_DXY[ v ] - 
				m_R_EIG_LEAD[ 3+v*m_NVARS ]*alpha;
			}
			else
			{
				m_Q_DXY_Fort[ cnt*m_NVARS+v ] = m_QR_DXY[ v ] - 
				m_R_EIG_LEAD[ 3+v*m_NVARS ]*alpha;
			}
		}		
	}
			
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                    CAUCHY-KOVALEVSKAYA PROCEDURE                   */
/*                                                                    */
/* ------------------------------------------------------------------ */

void NUMERICAL_FLUX::CK( ){

	bool useOld = false; 

	if(useOld)
	{
		CKOld();
	}
	else
	{
		CKNew2(); 
	}

}


/* ------------------------------------------------------------------ */             

void NUMERICAL_FLUX::CK_TR1( ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the CK procedure to obtain the 1st time  */
	/*             derivative to be used in the TR1 technique.        */
	/*                                                                */
	/* Output   :  m_Q_DTIME[ 1 ].                                    */
	/*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("NUMERICAL_FLUX::CK_TR1",CK_TR1);
    
    
	// RENAME THE VARIABLES OF THE INPUT VECTOR OF SPATIAL DERIVATIVES
	
	double rho, rhou, rhov, Energy ; 
	double rho_x, rhou_x, rhov_x, E_x ;
	double rho_y, rhou_y, rhov_y, E_y ;
	
	VECT_D Q_DT(m_NVARS) ; 
		
	rho    = m_Q_DXY[ 0 ][ 0 ] ; 
	rhou   = m_Q_DXY[ 0 ][ 1 ] ; 
	rhov   = m_Q_DXY[ 0 ][ 2 ] ; 
	Energy = m_Q_DXY[ 0 ][ 3 ] ; 
	
	if( m_M >= 2 )
	{
		rho_x  = m_Q_DXY[ 1 ][ 0 ] ; 
		rhou_x = m_Q_DXY[ 1 ][ 1 ] ; 
		rhov_x = m_Q_DXY[ 1 ][ 2 ] ; 
		E_x    = m_Q_DXY[ 1 ][ 3 ] ;
			
		rho_y  = m_Q_DXY[ 2 ][ 0 ] ; 
		rhou_y = m_Q_DXY[ 2 ][ 1 ] ; 
		rhov_y = m_Q_DXY[ 2 ][ 2 ] ; 
		E_y    = m_Q_DXY[ 2 ][ 3 ] ;
	}
				
	double Gam2 = m_Gam*m_Gam ;
	double rho2 = rho*rho ;
	double rhou2 = rhou*rhou ;
	double rhov2 = rhov*rhov ;
	double Energy2 = Energy*Energy ;
	double rho_m1 = 1.0/rho;
	double rho_m2 = rho_m1/rho;
	
	// First Time derivative 
	
	if( m_M >= 2 )
	{
		m_Q_DTIME[ 1 ][ 0 ] = -rhov_y -rhou_x ;			
		m_Q_DTIME[ 1 ][ 1 ] = (-rho_m1*rhou*rhov_y)-(m_Gam-1)*((-1.E+0*rho_m1*rhov*rhov_x)+5.E-1*rho_m2*rho_x*rhov2-1.E+0*rho_m1*rhou*rhou_x+5.E-1*rho_m2*rho_x*rhou2+E_x)-rho_m1*rhou_y*rhov+rho_m2*rho_y*rhou*rhov-2*rho_m1*rhou*rhou_x+rho_m2*rho_x*rhou2 ;
		m_Q_DTIME[ 1 ][ 2 ] = (-(m_Gam-1)*((-1.E+0*rho_m1*rhov*rhov_y)+5.E-1*rho_m2*rho_y*rhov2-1.E+0*rho_m1*rhou*rhou_y+5.E-1*rho_m2*rho_y*rhou2+E_y))-2*rho_m1*rhov*rhov_y-rho_m1*rhou*rhov_x+rho_m2*rho_y*rhov2-rho_m1*rhou_x*rhov+rho_m2*rho_x*rhou*rhov ;			                
		m_Q_DTIME[ 1 ][ 3 ] = (-rho_m1*rhov*((m_Gam-1)*((-1.E+0*rho_m1*rhov*rhov_y)+5.E-1*rho_m2*rho_y*rhov2-1.E+0*rho_m1*rhou*rhou_y+5.E-1*rho_m2*rho_y*rhou2+E_y)+E_y))-rho_m1*((m_Gam-1)*((-5.E-1*rho_m1*rhov2)-5.E-1*rho_m1*rhou2+Energy)+Energy)*rhov_y-rho_m1*rhou*((m_Gam-1)*((-1.E+0*rho_m1*rhov*rhov_x)+5.E-1*rho_m2*rho_x*rhov2-1.E+0*rho_m1*rhou*rhou_x+5.E-1*rho_m2*rho_x*rhou2+E_x)+E_x)+rho_m2*rho_y*rhov*((m_Gam-1)*((-5.E-1*rho_m1*rhov2)-5.E-1*rho_m1*rhou2+Energy)+Energy)-rho_m1*rhou_x*((m_Gam-1)*((-5.E-1*rho_m1*rhov2)-5.E-1*rho_m1*rhou2+Energy)+Energy)+rho_m2*rho_x*rhou*((m_Gam-1)*((-5.E-1*rho_m1*rhov2)-5.E-1*rho_m1*rhou2+Energy)+Energy) ; 	
	}	
		
}


/* ------------------------------------------------------------------ */             


int NUMERICAL_FLUX::Factorial( int n ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the factorial of the integer n.            */
	/*                                                                */
    /* -------------------------------------------------------------- */
	
  
  return (n == 1 || n == 0) ? 1 : this->Factorial( n - 1 )*n ;

}





/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 



