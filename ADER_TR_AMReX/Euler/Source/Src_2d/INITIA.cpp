/* ------------------------------------------------------------------ */
/*                                                                    */
/*                  AMREX C++ INITIAL CONDITIONS                      */
/*                                                                    */
/*                                                                    */
/*   This File contains functions to set the initial conditions.      */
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

// AMReX PACKAGES

#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>

// MY HEADER & MACROS

#include "ACCESS.H"
#include "PARAMETERS.H"
#include "SRC2D_HEADER.H"
#include "MACROS.H"

// NAMESPACE

using namespace std ;
using namespace amrex ;


/* ------------------------------------------------------------------ */
/*                                                                    */
/*                   SET THE INITIAL CONDITIONS                       */
/*                                                                    */
/* ------------------------------------------------------------------ */


void INITIA( Box const& box, Array4<Real> const & S_new, Real const dx, 
             Real const dy, Real prob_lo_x, Real prob_lo_y, TUPLE2_D 
             const & GLX, TUPLE2_D const & GLY, int NPS, AccessVariable
             & V){ 
	    
    int NQ ;
    double x, y ;     
    VECT_D Q ; 
    
    /*
    // Domain Limits
    */  
					 
	const auto lo = lbound(box) ;
    const auto hi = ubound(box) ; 
    
    /*
    // # vars, GL int points in X & Y
    */ 
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    NQ = Params->getNVARQ() ; 
            
    /*
    // Set the ICs
    */
    
    for(int i = lo.x; i <= hi.x ; i++)
	{ 			
		x = prob_lo_x + (i + 0.5)*dx ;		
		        
		for(int j = lo.y; j <= hi.y ; j++)
		{ 		
			y = prob_lo_y + (j + 0.5)*dy ;
			
			Q = IC_CELL_INTEGRAL( x, y, dx, dy, GLX, GLY, NPS, 0 ) ;
						
			for(int k = 0; k < NQ; k++)
			{					
				S_new(i,j,0,k) = Q[ k ] ;									
			}						
		}		
	}
	    
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                      SUBROUTINES FOR IC                            */
/*                                                                    */
/* ------------------------------------------------------------------ */ 


VECT_D IC_CELL_INTEGRAL( double Xc, double Yc, double dx, double dy, 
                         TUPLE2_D const & GL_X, TUPLE2_D const & GL_Y, 
                         int np, double time ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Compute the spatial integral average for a cell of */
	/*             the IC function.                                   */
	/*                                                                */
	/* Input    :  Xc,    the coordinates of the cell centre in X ;   */
	/*             Yc,    the coordinates of the cell centre in Y ;   */
	/*             time,  the evaluation time ;                       */
	/*             GL_X,  tuple with coordinates and weights of the   */
	/*                    G_L integration points in x dir ;           */
	/*             GL_Y,  tuple with coordinates and weights of the   */
	/*                    G_L integration points in y dir ;           */
	/*             np,    the # of GL integration points ;            */
	/*             time,  evaluation time.                            */
	/*                                                                */
	/* Output   :  W_INT, the cell averages of the primitive vars.    */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    int NVARS  = Params->getNVARQ() ;
    
    VECT_D Q( NVARS, 0 ) ;
	VECT_D Q_INT( NVARS, 0 ) ;    
    
	double x, y ;
	
	if( Params->getICTYPE() == 1 ) 
	{
		Xc -= time ; Yc -= time ; 
	}
							  
	for( int ll = 0 ; ll < np ; ll++ )
	{
		for( int l = 0 ; l < np ; l++ )
		{	
			x = Xc - dx/2.0 + get<0>( GL_X[ ll ] ) ;	
			y = Yc - dy/2.0 + get<0>( GL_Y[ l ] ) ; 	 
			
			switch( Params->getICTYPE() )
			{
				case 0 :
				{
					Q = SIN1D_FUNC( x, y, time ) ; 
					
					break ; 
				}
				case 1 : 
				{
					Q = SMOOTHVORTEX_FUNC( x, y ) ; 
					
					break ; 
				}
				case 2 : 
				{
					Q = SHOCKVORTEX_FUNC( x, y ) ; 
					
					break ; 
				}	
				case 3 : 
				{
					Q = DOUBLEMACHREFL_FUNC( x, y, time ) ; 
					
					break ; 
				}
				case 4 : 
				{
					Q = RIEMANN2D_FUNC( x, y, time ) ; 
					
					break ; 
				}
				default:
				{
					amrex::Abort("INITIA::Params->getICTYPE()::test case not found. Aborted");
					break;
				}		
			}
						
			Q_INT[ 0 ] += get<1>( GL_Y[ l ] )* get<1>( GL_X[ ll ] )* 
			              Q[ 0 ] ;	
			Q_INT[ 1 ] += get<1>( GL_Y[ l ] )*get<1>( GL_X[ ll ] )*
						  Q[ 1 ] ;
			Q_INT[ 2 ] += get<1>( GL_Y[ l ] )*get<1>( GL_X[ ll ] )*
						  Q[ 2 ] ;
			Q_INT[ 3 ] += get<1>( GL_Y[ l ] )*get<1>( GL_X[ ll ] )*
						  Q[ 3 ] ; 	
		}
	}	
	
			
	return Q_INT ;
	

}


/* ------------------------------------------------------------------ */


VECT_D SIN1D_FUNC( double x, double y, double time ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the vortex evolution problem IC function.*/
	/*                                                                */
	/* Input    :  x,     the x-coord ;                               */
	/*             y,     the y-coord ;                               */
	/*             time,  the evaulation time.                        */
	/*                                                                */
	/* Output   :  Q,  the IC vector evaluated at (x, y) in terms of  */
	/*                 conserved variables.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	PARAMETERS_READ *Params = Params->getInstance() ;
    int NVARS = Params->getNVARQ() ;
    
	VECT_D V(NVARS,0) ;
	VECT_D Q(NVARS,0) ;
	
	double PI = 4.0*atan(1.0) ;
    
    V[ 0 ] = 2.0 + pow(sin(PI*(y-time)),4.0) ;
    V[ 1 ] = 0.0 ;
    V[ 2 ] = 1.0 ;
    V[ 3 ] = 1.0 ;
    
    Q = P2C( V ) ; 
	
	return Q ;	
}


/* ------------------------------------------------------------------ */


VECT_D SMOOTHVORTEX_FUNC( double x, double y ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the vortex evolution problem IC function.*/
	/*                                                                */
	/* Input    :  x,     the x-coord ;                               */
	/*             y,     the y-coord.                                */
	/*                                                                */
	/* Output   :  Q,  the IC vector evaluated at (x, y) in terms of  */
	/*                 conserved variables.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	PARAMETERS_READ *Params = Params->getInstance() ;
    double Gam = Params->getGamma() ; 
    int NVARS  = Params->getNVARQ() ;  
    
	VECT_D V(NVARS,0) ;
	VECT_D Q(NVARS,0) ;
	
	double PI = 4.0*atan(1.0) ;
	double eps = 5.0 ;
	
	int LX,LY,RX,RY,S ; 
	LX = -10 ; LY = -10 ; RX = 10 ; RY = 10 ; //rd609 MOD HERE 
	
	S = RX-LX ;
	
	CORRECT_X: 
	
	if( x < LX )
	{
		x += S ; 
		goto CORRECT_X ; 
	}

	if( x > RX )
	{
		x -= S ; 
		goto CORRECT_X ;
	}
	
	S = RY-LY ;

	CORRECT_Y :
	
	if( y < LY )
	{
		y += S ; 
		goto CORRECT_Y ; 
	}

	if( x > RY )
	{
		y -= S ; 
		goto CORRECT_Y ;
	}
	
	double x0 = (LX+RX)/2.0 ; 
	double y0 = 0.5*(LY+RY)/2.0 ;
	
	double r = sqrt(pow(x-x0,2) + pow(y-y0,2)) ;
	double exp1 = exp(0.5*(1.0-r*r)) ; 
    double u = 1.0 + (0.5*eps/PI)*exp1*(-y + y0) ;
    double v = 1.0 + (0.5*eps/PI)*exp1*(+x - x0) ;
    double exp2 = exp(1.0 - r*r) ; 
    double Temp = 1.0 - (Gam - 1.0)*eps*eps*exp2/(8.0*Gam*PI*PI) ;
    double rho = pow(Temp,(1.0/(Gam - 1.0))) ;
    
    Q[ 0 ] = rho ;
    Q[ 1 ] = rho*u ;
    Q[ 2 ] = rho*v ;
    Q[ 3 ] = 0.5*rho*u*u + 0.5*rho*v*v + rho*Temp/(Gam-1.0) ; 
        
        
	return Q ; 
	
	
}


/* ------------------------------------------------------------------ */


VECT_D SHOCKVORTEX_FUNC( double x, double y ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the shock vortex intraction IC function. */
	/*                                                                */
	/* Input    :  x,     the x-coord ;                               */
	/*             y,     the y-coord.                                */
	/*                                                                */
	/* Output   :  Q,  the IC vector evaluated at (x, y) in terms of  */
	/*                 conserved variables.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	PARAMETERS_READ *Params = Params->getInstance() ;
    double Gam = Params->getGamma() ;
    int NVARS  = Params->getNVARQ() ;  
    
	VECT_D V (NVARS,0) ;
	VECT_D VL(NVARS,0) ;
	VECT_D VR(NVARS,0) ;
	VECT_D Q (NVARS,0) ;
    
    double r, aa, bb, x0, y0, teta, xd ; 	
	double rho0, p0, T0, c0 ;
	double Ms, Mv, vm ; 
	double R, Tb, Ta ; 	
	double rhoL, uL, vL, pL, TL ; 
	double rhoR, uR, vR, pR ; 
	double rho, vteta, u, v, p, T ; 

	// SET THE PARAMETERS
	
	aa = 0.075 ; bb = 0.175 ; x0 = 0.25  ; y0 = 0.50  ; xd = 0.50 ; 
	Ms = 1.50  ; Mv = 0.90  ;
	R = 1.0 ; rho0 = 1.0 ; p0 = 1.0 ; T0 = 1.0 ; c0 = sqrt(Gam) ;
	
	// COMPUTE THE RADIUS 
	
	r = sqrt((x - x0)*(x - x0) + (y - y0)*(y - y0)) ;
	
	// SHOCK STATES 
	
	rhoL = 1 ; vL = 0 ; pL = 1 ; uL = Ms*sqrt(Gam*pL/rhoL) ;	
	rhoR = rhoL*(Gam + 1.0)*Ms*Ms/(2.0 + (Gam - 1.0)*Ms*Ms) ;
	uR = uL*(2.0 + (Gam - 1.0)*Ms*Ms)/((Gam + 1.0)*Ms*Ms) ; 
	vR = 0 ; 
	pR = pL*(1.0 + 2.0*Gam/(Gam + 1.0)*(Ms*Ms - 1.0)) ; 
	
	VL = {rhoL, uL, vL, pL} ; 
	VR = {rhoR, uR, vR, pR} ;	
		
	if( r > bb ){
		
		V = ( x<=xd ) ? VL : VR ; 	
		Q = P2C( V ) ; 
		return Q ; 
		
	}	
	
	// VORTEX 
	
	vm = Mv*c0 ; 
	teta = atan2(y - y0, x - x0) ;
	TL = pL/R/rhoL ; Tb = TL ; 
	
	/* COMPUTE THE TEMPERATURE */
		
	Ta = (Tb - (Gam - 1.0)/(R*Gam)*pow(vm*aa/(aa*aa - bb*bb), 2.0)*
	     (-aa*aa/2.0 + 2.0*bb*bb*log(aa) + bb*bb*bb*bb/(2.0*aa*aa) - 
	     2.0*bb*bb*log(bb))) ;
	      
	T = ( r <= aa ) ? (Ta - (Gam - 1.0)/(R*Gam)*vm*vm/2.0*(1.0 - r*r/
	                  (aa*aa))) 
	                : (Tb - (Gam - 1.0)/(R*Gam)*pow(vm*aa/(aa*aa - 
	                   bb*bb), 2.0)*(-r*r/2.0 + 2.0*bb*bb*log(r) + 
	                   bb*bb*bb*bb/(2.0*r*r) - 2.0*bb*bb*log(bb))) ;
	
	/* COMPUTE THE PRIMITIVE VARIABLES */ 
	
	p = p0*pow(T/T0, Gam/(Gam - 1.0)) ;                 
	rho = rho0*pow(T/T0, 1.0/(Gam - 1.0)) ;
	
	vteta = ( r<=aa ) ? vm*r/aa : vm*aa/(aa*aa - bb*bb)*(r - bb*bb/r) ;
	
	u = uL - vteta*sin(teta) ;
	v = vL + vteta*cos(teta) ;
	
	V = {rho, u, v, p} ; 
	
	Q = P2C( V ) ; 
		
	
	return Q ; 
	
	
} 


/* ------------------------------------------------------------------ */


VECT_D DOUBLEMACHREFL_FUNC( double x, double y, double time ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the double Mach reflection problem IC    */
	/*             function.                                          */
	/*                                                                */
	/* Input    :  x,     the x-coord ;                               */
	/*             y,     the y-coord ;                               */
	/*             time,  the evaulation time.                        */
	/*                                                                */
	/* Output   :  Q,  the IC vector evaluated at (x, y) in terms of  */
	/*                 conserved variables.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS  = Params->getNVARQ() ;  
	
	double x_ramp = 1.0/6.0 ;  
	double PI = 4.0*atan( 1.0 ) ;    
    double ALPH = PI/3.0 ;     
    //double ys = -10*time/sin( ALPH ) + tan( ALPH )*( x - x_ramp ) ;
    
    double xs = 10*time/sin( ALPH ) + y/tan(ALPH) + x_ramp ;      
    
	VECT_D V( NVARS, 0 ) ;
	VECT_D Q( NVARS, 0 ) ;	
	VECT_D VPRE  = {1.4, 0.0, 0.0, 1.0} ; 
	VECT_D VPOST = {8.0, 4.125*sqrt( 3.0 ), -4.125, 116.5} ;     
    
    //V = ( y > ys ) ? VPOST : VPRE ;
    
    V = ( x < xs ) ? VPOST : VPRE ;
	Q = P2C( V ) ; 
	
	return Q ;  	
	
}


/* ------------------------------------------------------------------ */


VECT_D RIEMANN2D_FUNC( double x, double y, double time ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  :  Implement the 2D Riemann problem IC function.      */
	/*                                                                */
	/* Input    :  x,     the x-coord ;                               */
	/*             y,     the y-coord ;                               */
	/*             time,  the evaulation time.                        */
	/*                                                                */
	/* Output   :  Q,  the IC vector evaluated at (x, y) in terms of  */
	/*                 conserved variables.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS  = Params->getNVARQ() ;       
    
	VECT_D V( NVARS, 0 ) ;
	VECT_D Q( NVARS, 0 ) ;	
	
	int Config = 4;	
	double x0 = 0.3 ; 
	double y0 = 0.3 ;
	
	VECT_D VLL,VLR,VRL,VRR ;  
	
	switch( Config ) 
	{
		case 3:
		{
			VLL  = {0.138, 1.206, 1.206, 0.029} ;  // V3
			VLR  = {0.5323, 1.206, 0.0, 0.3} ;     // V2
			VRL  = {0.5323, 0.0, 1.206, 0.3} ;     // V4
			VRR  = {1.5, 0.0, 0.0, 1.5} ;          // V1
			break ; 
		}
		case 4:
		{
			VLL  = {1.1, 0.8939, 0.8939, 1.1} ; 
			VLR  = {0.5065, 0.8939, 0.0, 0.35} ; 
			VRL  = {0.5065, 0.0, 0.8939, 0.35} ; 
			VRR  = {1.1, 0.0, 0.0, 1.1} ; 
			break ; 
		}
		case 5:
		{
			VLL  = {1.0, 0.75, 0.5, 1.0} ;  
			VLR  = {2.0, -0.75, 0.5, 1.0} ; 
			VRL  = {3.0, 0.75, -0.5, 1.0} ;
			VRR  = {1.0, -0.75, -0.5, 1.0} ; 
			break ; 
		}
		case 6:
		{
			VLL = {1.0,-0.75,0.5,1.0};
			VLR = {2.0,0.75,0.5,1.0};
			VRL = {3.0,-0.75,-0.5,1.0};
			VRR = {1.0,0.75,-0.5,1.0};
			break;
		}
		default:
		{
			amrex::Abort("INITIA::RIEMANN2D_FUNC::Config not found. Aborted");
			break;
		}
	}
	
	if( x < x0 ) 
		V = ( y < y0 ) ? VLL : VLR ; 
	else
		V = ( y < y0 ) ? VRL : VRR ; 
	     
	Q = P2C( V ) ; 
	
	return Q ;  	
	
}
    

/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 



