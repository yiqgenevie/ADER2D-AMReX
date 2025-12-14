/* ------------------------------------------------------------------ */
/*                                                                    */
/*                    AMREX C++ BOUNDARY CONDITIONS                   */
/*                                                                    */
/*                                                                    */
/*   This File contains functions to impose the Boundary Conditions   */ 
/*   within AMReX.                                                    */ 
/*                                                                    */
/*                                                                    */
/* ------------------------------------------------------------------ */             


// STANDARD PACKAGES 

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

// AMReX PACKAGES

#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>

// MY HEADERS & MACROS

#include "ACCESS.H"
#include "PARAMETERS.H"
#include "SRC2D_HEADER.H"
#include "MACROS.H"
 
// NAMESPACE

using namespace std ;
using namespace amrex ;



/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                     IMPOSE BOUNDARY CONDITIONS                     */
/*                                                                    */
/* ------------------------------------------------------------------ */  


void BC_IMPOS(Vector<BCRec> & BCV, int const DIM, int const NumState, 
              std::vector<int> const & BCPAR, AccessVariable & V){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Impose Bounadry Conditions based on the values of   */
	/*            the vector BC_PAR.                                  */
	/*                                                                */
	/* Input    : BCV,   the AMReX vector for recognising the BCs ;   */
	/*            BL_SPACEDIM, integer denoting the space dimensions. */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
    /*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("BC_IMPOS", BC_IMPOS);
	      
    /*
    // IMPLICIT NONE : USED VARS
    */
    
    int lo_bc [ DIM ];
    int hi_bc [ DIM ];    
    
    for( int i = 0; i < NumState; i++)
    {			
		/*
		// Left Boundary
		*/
		
		if( BCPAR[ 0 ] == 2 )
		{					
			lo_bc[ 0 ] = (i == V["MX"]) 
			           ? BCType::reflect_odd
			           : BCType::reflect_even ;		 			
		}
		else if( BCPAR[ 0 ] == 3 )
		{
			lo_bc[ 0 ] = BCType::ext_dir ;
		}
		else 
		{						
			lo_bc[ 0 ] = BCType::foextrap ;				
		}
		
		/*
		// Upper Boundary
		*/
		
		if( BCPAR[ 1 ] == 2 )
		{				
			hi_bc[ 1 ] = (i == V["MY"]) 
			           ? BCType::reflect_odd
                       : BCType::reflect_even ;									 		
		}
		else if( BCPAR[ 1 ] == 3 )
		{
			hi_bc[ 1 ] = BCType::ext_dir ;
		}
		else
		{			
			hi_bc[ 1 ] = BCType::foextrap ;				
		}
		
		/*
		// Right Boundary
		*/
		
		if( BCPAR[ 2 ] == 2 )
		{				
			hi_bc[ 0 ] = (i == V["MX"]) 
			           ? BCType::reflect_odd
                       : BCType::reflect_even ;								
		}
		else if( BCPAR[ 2 ] == 3 )
		{
			hi_bc[ 0 ] = BCType::ext_dir ;
		}
		else 
		{			
			hi_bc[ 0 ] = BCType::foextrap ;				
		}
		
		/*
		// Bottom Boundary
		*/
		
		if( BCPAR[ 3 ] == 2 ){				
			lo_bc[ 1 ] = (i == V["MY"]) 
			           ? BCType::reflect_odd
		               : BCType::reflect_even ;									
		}
		else if( BCPAR[ 3 ] == 3 )
		{
			lo_bc[ 1 ] = BCType::ext_dir ;
		}
		else
		{			
			lo_bc[ 1 ] = BCType::foextrap ;				
		}
		
		/*
		// AMReX Imposition
		*/		
	    		
		BCRec BC(lo_bc, hi_bc) ;		
		BCV[ i ] = BC ;
		
	}	
		
			
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                     ISOBARIC FIX AT REFLECTIVE WALLS               */
/*                                                                    */
/* ------------------------------------------------------------------ */  


void ISOB_FIX( Box const& box, Array4<Real> const & S_old, Real const 
               dx, Real const dy, int const NUMGROW, Real prob_lo_x, 
               Real prob_lo_y, AccessVariable & V ){
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	
	int NVARS = Params->getNVARQ() ;
	double Gam = Params->getGamma() ;  
	double x, y, x_ramp = 1.0/6.0 ;  
	   
    VECT_D Q(NVARS), W(NVARS) ;
    
    // REFERENCE STATE FOR ISOBARIC FIX 
    
    double Pref = 1.0 ; 
    double Rref = 1.4 ; 
    
    /*
    // Domain Limits
    */  
					 
	const auto lo = lbound(box) ;
    const auto hi = ubound(box) ;   
    
    /*
    // Set the ICs
    */
    
    for(int i = lo.x - NUMGROW ; i <= hi.x + NUMGROW ; i++)
	{ 			
		x = prob_lo_x + (i + 0.5)*dx ;		
		        
		for(int j = lo.y - NUMGROW; j <= hi.y + NUMGROW ; j++)
		{ 		
			y = prob_lo_y + (j + 0.5)*dy ;
			
			if( y > 0 || x < x_ramp )
			{ 
				continue ;
			}
			else
			{			
				// Apply isobaric fix at reflective wall for DMach
				
				for(int k = 0; k < NVARS; k++)
				{					
					Q[ k ] = S_old(i,j,k) ;									
				}
				
				W = C2P( Q ) ;
				
				std::cout << "original Density = " << S_old(i,j,0) << " at x = " << x << " y = " << y << " " ; 	
				
				S_old(i,j,V["RHO"]) = Rref*pow(W[ 3 ]/Pref,1.0/Gam) ;	
				
				std::cout << "corrected Density = " << S_old(i,j,0) << endl ; 				
				
			}								
		}		
	}			   
					   
}             




/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 
