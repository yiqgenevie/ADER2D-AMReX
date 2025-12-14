/* ------------------------------------------------------------------ */
/*                                                                    */
/*                      AMREX C++ C2P & P2C                           */
/*                                                                    */
/*                                                                    */
/*   This File contains functions allowing to transform PRIMITIVE to  */
/*   CONSERVATIVE variables and viceversa.                            */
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

// MY HEADER & MACROS

#include "SRC2D_HEADER.H"
#include "PARAMETERS.H"
#include "MACROS.H"

// NAMESPACE

using namespace std ;
using namespace amrex ;


/* ------------------------------------------------------------------ */
/*                                                                    */
/*              CONSERVATIVE-PRIMITIVE TRANSFORMATIONS                */
/*                                                                    */
/* ------------------------------------------------------------------ */


VECT_D P2C ( VECT_D const & W_IG ) {
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the conservative variables as a function    */
	/*            of the primitive variables for an IG EoS.           */
	/*                                                                */
	/* Input    : W_IG, the vector of primitive variables.            */
	/*                                                                */
	/* Output   : Q_IG, the conservative variables.                   */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    /*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("P2C", P2C);
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
    double Gam = Params->getGamma() ; 
       
	VECT_D Q_IG ( NVARS ) ; 
	
	
	Q_IG[ 0 ] = W_IG[ 0 ] ;	
	Q_IG[ 1 ] = W_IG[ 0 ]*W_IG[ 1 ] ; 	
	Q_IG[ 2 ] = W_IG[ 0 ]*W_IG[ 2 ] ; 		
	Q_IG[ 3 ] = W_IG[ 3 ]/( Gam - 1 ) + 0.5*W_IG[ 0 ]*( pow( 
	            W_IG[ 1 ], 2 ) + pow( W_IG[ 2 ], 2 ) ) ;
	     		
	          
	return Q_IG ; 				
	
}


/* ------------------------------------------------------------------ */


VECT_D C2P( VECT_D const & Q_IG ) {
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the primitive variables as a function of    */
	/*            the conservative variables for an IG EoS.           */
	/*                                                                */
	/* Input    : Q_IG, the vector of conserved variables.            */
	/*                                                                */
	/* Output   : W_IG, the primitive variables.                      */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("C2P", C2P);

	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
    double Gam = Params->getGamma() ; 
    
	VECT_D W_IG ( NVARS ) ; 
		
	W_IG[ 0 ] = Q_IG[ 0 ] ;	
	W_IG[ 1 ] = Q_IG[ 1 ]/Q_IG[ 0 ] ; 	
	W_IG[ 2 ] = Q_IG[ 2 ]/Q_IG[ 0 ] ; 
	W_IG[ 3 ] = ( Q_IG[ 3 ] - 0.5*( Q_IG[ 1 ]*Q_IG[ 1 ]/Q_IG[ 0 ] + 
	              Q_IG[ 2 ]*Q_IG[ 2 ]/Q_IG[ 0 ] ) )*( Gam - 1 ) ;
	  
	          
	return W_IG ; 
		
	
}


/* ------------------------------------------------------------------ */


void CONS2CHAR( VECT_D const & Q, VECT_D const & L,  VECT_D & CH ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the characteristic variables as a function  */
	/*            of the conservative variables.                      */
	/*                                                                */
	/* Input    : Q,  the vector of conservative variables ;          */
	/*            L,  the matrix of left eigenvectors.                */
	/*                                                                */
	/* Output   : CH, the characteristic variables.                   */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("CONS2CHAR", CONS2CHAR);
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
    	
	/*CH[ 0 ] = inner_product(begin(Q), end(Q), begin(L), 0.0);
	CH[ 1 ] = inner_product(begin(Q), end(Q), begin(L)+1*NVARS, 0.0);
	CH[ 2 ] = inner_product(begin(Q), end(Q), begin(L)+2*NVARS, 0.0);
	CH[ 3 ] = inner_product(begin(Q), end(Q), begin(L)+3*NVARS, 0.0); */	 
	
	CH[ 0 ] = L[ 0 ]*Q[ 0 ] + L[ 1 ]*Q[ 1 ] + L[ 2 ]*Q[ 2 ] + 
	          L[ 3 ]*Q[ 3 ] ; 
	CH[ 1 ] = L[ 4 ]*Q[ 0 ] + L[ 5 ]*Q[ 1 ] + L[ 6 ]*Q[ 2 ] + 
	          L[ 7 ]*Q[ 3 ] ; 
	CH[ 2 ] = L[ 8 ]*Q[ 0 ] + L[ 9 ]*Q[ 1 ] + L[ 10 ]*Q[ 2 ] + 
	          L[ 11 ]*Q[ 3 ] ; 
	CH[ 3 ] = L[ 12 ]*Q[ 0 ] + L[ 13 ]*Q[ 1 ] + L[ 14 ]*Q[ 2 ] + 
	          L[ 15 ]*Q[ 3 ] ;
	           	   
	
}


/* ------------------------------------------------------------------ */


void CHAR2CONS( VECT_D const & CH, VECT_D const & R, VECT_D & Q ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the conservative variables as a function    */
	/*            of the characteristic variables.                    */
	/*                                                                */
	/* Input    : CH, the characteristic variables ;                  */
	/*            R,  the matrix of right eigenvectors.               */            
	/*                                                                */
	/* Output   : Q,  passed as input; the conservative variables.    */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    /*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("CHAR2CONS", CHAR2CONS);
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
    	
	/*Q[ 0 ] = inner_product(begin(CH), end(CH), begin(R), 0.0);
	Q[ 1 ] = inner_product(begin(CH), end(CH), begin(R)+1*NVARS, 0.0);
	Q[ 2 ] = inner_product(begin(CH), end(CH), begin(R)+2*NVARS, 0.0);
	Q[ 3 ] = inner_product(begin(CH), end(CH), begin(R)+3*NVARS, 0.0);*/	
	
	Q[ 0 ] = R[ 0 ]*CH[ 0 ] + R[ 1 ]*CH[ 1 ] + R[ 2 ]*CH[ 2 ] + 
	         R[ 3 ]*CH[ 3 ] ; 
	Q[ 1 ] = R[ 4 ]*CH[ 0 ] + R[ 5 ]*CH[ 1 ] + R[ 6 ]*CH[ 2 ] + 
	         R[ 7 ]*CH[ 3 ] ; 
	Q[ 2 ] = R[ 8 ]*CH[ 0 ] + R[ 9 ]*CH[ 1 ] + R[ 10 ]*CH[ 2 ] + 
	         R[ 11 ]*CH[ 3 ] ; 
	Q[ 3 ] = R[ 12 ]*CH[ 0 ] + R[ 13 ]*CH[ 1 ] + R[ 14 ]*CH[ 2 ] + 
	         R[ 15 ]*CH[ 3 ] ;		  		
		
	
}


/* ------------------------------------------------------------------ */


VECT_D Q2LOG( VECT_D const & Q ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Change of variables to ensure poisitivity in the    */
	/*            WENO reconstruction.                                */
	/*                                                                */
	/* Input    : Q,  the conservative variables.                     */
	/*                                                                */
	/* Output   : LOG, the log variables passed to th WENO            */
	/*            reconstruction.                                     */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    /*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("Q2LOG_EXP", Q2LOG_EXP) ;
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
	
	VECT_D LOG( NVARS ) ;
	
	LOG[ 0 ] = log( Q[ 0 ] ) ; 
	LOG[ 1 ] = Q[ 1 ]/Q[ 0 ] ;
	LOG[ 2 ] = Q[ 2 ]/Q[ 0 ] ;
	LOG[ 3 ] = log( Q[ 3 ] - 0.5*Q[ 1 ]*Q[ 1 ]/Q[ 0 ] - 0.5*
	                Q[ 2 ]*Q[ 2 ]/Q[ 0 ] ) ; // log of specific energy
	                   
	
	return LOG ; 
					
	
}


/* ------------------------------------------------------------------ */


void EIGEN_LR( VECT_D const & QL, VECT_D const & QR, VECT_D & R, VECT_D 
               & L, string Dir ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the eigen structure needed to convert to    */
	/*            characteristic variables and then transform back.   */
	/*                                                                */
	/* Input    : QL, the conservative variables of the left state ;  */
	/*            QR, the conservative variables of the right state.  */ 
	/*                                                                */               
	/* Output   : R,   the matrix of right eigenvectors ;             */            
    /*            L,   the matrix of left eigenvectors ;              */       
    /*            Dir, a string for the direction: "X" or "Y".        */     
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("EIGENLR", EIGENLR);
	
	PARAMETERS_READ *Params = Params->getInstance() ;
    double Gam = Params->getGamma() ; 
    
	VECT_D WL = C2P( QL ) ; 
	VECT_D WR = C2P( QR ) ; 
	
	// DEFINE THE AVERAGED STATE
	
	double RHOS, US, VS, ES, VTOTS, PS, AS, HS, G8 ; 

    RHOS = 0.5*(WL[ 0 ] + WR[ 0 ]) ; 
    US   = 0.5*(WL[ 1 ] + WR[ 1 ]) ; 
    VS   = 0.5*(WL[ 2 ] + WR[ 2 ]) ;
    ES   = 0.5*(QL[ 3 ] + QR[ 3 ]) ;
    G8   = Gam - 1.0 ; 
    
    VTOTS = US*US + VS*VS ; 
    PS = G8*(ES - 0.5*RHOS*VTOTS) ;
	AS = sqrt(Gam*PS/RHOS) ;
    HS = 0.5*VTOTS + AS*AS/G8 ; 
    
    if( Dir == "X" )
    {		
		R[ 0 ]  = 1.0  ;           
		R[ 1 ]  = 1.0 ;
		R[ 2 ]  = 0.0 ;            
		R[ 3 ]  = 1.0 ;
		R[ 4 ]  = US - AS ;        
		R[ 5 ]  = US ;
		R[ 6 ]  = 0.0 ;            
		R[ 7 ]  = US + AS ;
	    R[ 8 ]  = VS ;             
	    R[ 9 ]  = VS ;
	    R[ 10 ] = 1.0 ;            
	    R[ 11 ] = VS ;
	    R[ 12 ] = HS - US*AS ;     
	    R[ 13 ] = 0.5*VTOTS ;
	    R[ 14 ] = VS  ;            
	    R[ 15 ] = HS + US*AS ;
	    
	    L[ 0 ]  =  HS*G8/(2*AS*AS) + (US - AS)/(2*AS) ;
		L[ 1 ]  = -US*G8/(2*AS*AS) - 1.0/(2*AS) ; 
		L[ 2 ]  = -VS*G8/(2*AS*AS) ;
		L[ 3 ]  =  1.0*G8/(2*AS*AS) ; 
		L[ 4 ]  = -HS*G8/(AS*AS) + 2.0 ;                                  
	    L[ 5 ]  =  US*G8/(AS*AS) ; 
	    L[ 6 ]  =  VS*G8/(AS*AS) ;
	    L[ 7 ]  = -2.0*G8/(2*AS*AS) ;  
	    L[ 8 ]  = -VS ;                                  
	    L[ 9 ]  =  0.0 ; 
	    L[ 10 ] =  1.0 ;   
	    L[ 11 ] =  0.0 ;  
	    L[ 12 ] =  HS*G8/(2*AS*AS) - (US + AS)/(2*AS) ;    
	    L[ 13 ] = -US*G8/(2*AS*AS) + 1.0/(2*AS) ;      
	    L[ 14 ] = -VS*G8/(2*AS*AS) ;       
	    L[ 15 ] =  1.0*G8/(2*AS*AS) ;    
    }
    
    if( Dir == "Y" )
    {	
		R[ 0 ]  = 1.0 ;            
		R[ 1 ]  = 0.0 ;
		R[ 2 ]  = 1.0 ;
		R[ 3 ]  = 1.0 ;     
		R[ 4 ]  = US ; 
		R[ 5 ]  = 1.0 ;
		R[ 6 ]  = US ;
		R[ 7 ]  = US ;
		R[ 8 ]  = VS - AS ;        
		R[ 9 ]  = 0.0 ;
		R[ 10 ] = VS ; 
		R[ 11 ] = VS + AS ;
		R[ 12 ] = HS - VS*AS ;     
		R[ 13 ] = US ;	            
		R[ 14 ] = 0.5*VTOTS ;      
		R[ 15 ] = HS + VS*AS ;
		
		
		L[ 0 ]  =  HS*G8/(2*AS*AS) + (VS - AS)/(2*AS) ;
		L[ 1 ]  = -US*G8/(2*AS*AS) ;  
		L[ 2 ]  = -VS*G8/(2*AS*AS) - 1.0/(2*AS) ;   
		L[ 3 ]  =  1.0*G8/(2*AS*AS) ; 
		L[ 4 ]  = -US ;                                 
	    L[ 5 ]  =  1.0 ;  
	    L[ 6 ]  =  0.0 ;   
	    L[ 7 ]  =  0.0 ;   
	    L[ 8 ]  = -HS*G8/(AS*AS) + 2.0 ;                                  
	    L[ 9 ]  =  US*G8/(AS*AS) ;    
	    L[ 10 ] =  VS*G8/(AS*AS) ; 
	    L[ 11 ] = -2.0*G8/(2*AS*AS) ;
	    L[ 12 ] =  HS*G8/(2*AS*AS) - (VS + AS)/(2*AS) ;    
	    L[ 13 ] = -US*G8/(2*AS*AS) ;         
	    L[ 14 ] = -VS*G8/(2*AS*AS) + 1.0/(2*AS) ;   
	    L[ 15 ] =  1.0*G8/(2*AS*AS) ;		
	}
					
	
}


/* ------------------------------------------------------------------ */


VECT_D LOG2Q( MAT2_D const & LOG, int m ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Recover the m-th derivative in terms of the         */
	/*            conserved variables after using log variables in    */
	/*            the WENO reconstruction.                            */
	/*                                                                */
	/* Input    : LOG,  spatial derivatives in terms of the log       */
	/*                  variables; in output from WENO ;              */
	/*            m,    the m-th spatial derivative using the classic */
	/*                  ordering used in WENO.                        */
	/*                                                                */
	/* Output   : Q,    the m-th spatial derivative in terms of the   */
	/*                  conserved variables.                          */
    /*                                                                */
    /* -------------------------------------------------------------- */
    
    /*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("LOG2Q", LOG2Q) ;
	
	PARAMETERS_READ *Params = Params->getInstance() ;
	int NVARS = Params->getNVARQ() ;
	
	VECT_D Q( NVARS ) ;
	
	if( m > 14 ){ //9 for 4th order method
		
		std::cerr << "THE LO2Q HAS BEEN IMPLEMENTED FOR M <=5" ; 							   
        std::_Exit(EXIT_FAILURE) ;
		
	}
		
	// RENAME THE VARIABLES OF THE INPUT VECTOR OF SPATIAL DERIVATIVES
	
	double logrho, u, v, loge ; 
	double logrho_x, u_x, v_x, loge_x ;
	double logrho_y, u_y, v_y, loge_y ;
	
	logrho = LOG[ 0 ][ 0 ] ; 
	u      = LOG[ 0 ][ 1 ] ; 
	v      = LOG[ 0 ][ 2 ] ; 
	loge   = LOG[ 0 ][ 3 ] ;
	
	if( m >= 1 ){
			
		logrho_x = LOG[ 1 ][ 0 ] ; 
		u_x      = LOG[ 1 ][ 1 ] ; 
		v_x      = LOG[ 1 ][ 2 ] ; 
		loge_x   = LOG[ 1 ][ 3 ] ;
		
		logrho_y = LOG[ 2 ][ 0 ] ; 
		u_y      = LOG[ 2 ][ 1 ] ; 
		v_y      = LOG[ 2 ][ 2 ] ; 
		loge_y   = LOG[ 2 ][ 3 ] ;
		
	}
	
	double logrho_xx, u_xx, v_xx, loge_xx ; 
	double logrho_xy, u_xy, v_xy, loge_xy ;
	double logrho_yy, u_yy, v_yy, loge_yy ;
	
	if( m >= 3 ){
		
		logrho_xx  = LOG[ 3 ][ 0 ] ; 
		u_xx       = LOG[ 3 ][ 1 ] ; 
		v_xx       = LOG[ 3 ][ 2 ] ; 
		loge_xx    = LOG[ 3 ][ 3 ] ; 
		
		logrho_xy  = LOG[ 4 ][ 0 ] ; 
		u_xy       = LOG[ 4 ][ 1 ] ; 
		v_xy       = LOG[ 4 ][ 2 ] ; 
		loge_xy    = LOG[ 4 ][ 3 ] ;
		
		logrho_yy  = LOG[ 5 ][ 0 ] ; 
		u_yy       = LOG[ 5 ][ 1 ] ; 
		v_yy       = LOG[ 5 ][ 2 ] ; 
		loge_yy    = LOG[ 5 ][ 3 ] ;
		
	}
	
	double logrho_xxx, u_xxx, v_xxx, loge_xxx ; 
	double logrho_xxy, u_xxy, v_xxy, loge_xxy ;
	double logrho_xyy, u_xyy, v_xyy, loge_xyy ;
	double logrho_yyy, u_yyy, v_yyy, loge_yyy ;
	
	if( m >= 6 )
	{	
		logrho_xxx = LOG[ 6 ][ 0 ] ; 
		u_xxx      = LOG[ 6 ][ 1 ] ; 
		v_xxx      = LOG[ 6 ][ 2 ] ; 
		loge_xxx   = LOG[ 6 ][ 3 ] ; 
		
		logrho_xxy  = LOG[ 7 ][ 0 ] ; 
		u_xxy       = LOG[ 7 ][ 1 ] ; 
		v_xxy       = LOG[ 7 ][ 2 ] ; 
		loge_xxy    = LOG[ 7 ][ 3 ] ;
		
		logrho_xyy  = LOG[ 8 ][ 0 ] ; 
		u_xyy       = LOG[ 8 ][ 1 ] ; 
		v_xyy       = LOG[ 8 ][ 2 ] ; 
		loge_xyy    = LOG[ 8 ][ 3 ] ;
		
		logrho_yyy  = LOG[ 9 ][ 0 ] ; 
		u_yyy       = LOG[ 9 ][ 1 ] ; 
		v_yyy       = LOG[ 9 ][ 2 ] ; 
		loge_yyy    = LOG[ 9 ][ 3 ] ;		
	}
	
	double logrho_xxxx, u_xxxx, v_xxxx, loge_xxxx ; 
	double logrho_xxxy, u_xxxy, v_xxxy, loge_xxxy ;
	double logrho_xxyy, u_xxyy, v_xxyy, loge_xxyy ;
	double logrho_xyyy, u_xyyy, v_xyyy, loge_xyyy ;
	double logrho_yyyy, u_yyyy, v_yyyy, loge_yyyy ;
	
	if( m >= 10 )
	{	
		logrho_xxxx = LOG[ 10 ][ 0 ] ; 
		u_xxxx      = LOG[ 10 ][ 1 ] ; 
		v_xxxx      = LOG[ 10 ][ 2 ] ; 
		loge_xxxx   = LOG[ 10 ][ 3 ] ; 
		
		logrho_xxxy = LOG[ 11 ][ 0 ] ; 
		u_xxxy      = LOG[ 11 ][ 1 ] ; 
		v_xxxy      = LOG[ 11 ][ 2 ] ; 
		loge_xxxy   = LOG[ 11 ][ 3 ] ;
		
		logrho_xxyy = LOG[ 12 ][ 0 ] ; 
		u_xxyy      = LOG[ 12 ][ 1 ] ; 
		v_xxyy      = LOG[ 12 ][ 2 ] ; 
		loge_xxyy   = LOG[ 12 ][ 3 ] ;
		
		logrho_xyyy = LOG[ 13 ][ 0 ] ; 
		u_xyyy      = LOG[ 13 ][ 1 ] ; 
		v_xyyy      = LOG[ 13 ][ 2 ] ; 
		loge_xyyy   = LOG[ 13 ][ 3 ] ;
		
		logrho_yyyy = LOG[ 14 ][ 0 ] ; 
		u_yyyy      = LOG[ 14 ][ 1 ] ; 
		v_yyyy      = LOG[ 14 ][ 2 ] ; 
		loge_yyyy   = LOG[ 14 ][ 3 ] ;		
	}
	
	// PERFORM THE CONVERSION	
	
	switch ( m )
	{
		case 0 : // 0 
		{
			Q[ 0 ] = exp(logrho) ;
			Q[ 1 ] = exp(logrho)*u ;
			Q[ 2 ] = exp(logrho)*v ;
			Q[ 3 ] = exp(loge) + 0.5*exp(logrho)*(u*u + v*v) ;
			break ;
		}
		
		case 1 : // x der
		{			
			Q[ 0 ] = exp(logrho)*logrho_x ;
			Q[ 1 ] = exp(logrho)*u_x + exp(logrho)*u*logrho_x ;
			Q[ 2 ] = exp(logrho)*v_x + exp(logrho)*v*logrho_x ;
			Q[ 3 ] = exp(loge)*loge_x + (exp(logrho)*(2.0*u_x*u + 2*v_x*
			         v))/2.0 + (exp(logrho)*logrho_x*(u*u + v*v))/2.0 ;
			
			break ;
		}
		case 2 : // y der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_y ;
			Q[ 1 ] = exp(logrho)*u_y + exp(logrho)*u*logrho_y ;
			Q[ 2 ] = exp(logrho)*v_y + exp(logrho)*v*logrho_y ;
			Q[ 3 ] = exp(loge)*loge_y + (exp(logrho)*(2*u_y*u + 2*v_y*
			         v))/2.0 + (exp(logrho)*logrho_y*(u*u + v*v))/2.0 ; 
			
			break ;
		}
		case 3 : // xx der 
		{						
			Q[ 0 ] = exp(logrho)*logrho_xx + exp(logrho)*logrho_x*
			         logrho_x ;
			Q[ 1 ] = exp(logrho)*u_xx + exp(logrho)*logrho_x*logrho_x*
			         u + exp(logrho)*u*logrho_xx + 2.0*exp(logrho)*
			         logrho_x*u_x ;
			Q[ 2 ] = exp(logrho)*v_xx + exp(logrho)*logrho_x*logrho_x*
			         v + exp(logrho)*v*logrho_xx + 2.0*exp(logrho)*
			         logrho_x*v_x ;
			Q[ 3 ] = (exp(logrho)*(2.0*u*u_xx + 2.0*v*v_xx + 2.0*u_x*
			          u_x + 2.0*v_x*v_x))/2.0 + exp(loge)*loge_x*
			          loge_x + exp(loge)*loge_xx + (exp(logrho)*
			          logrho_x*logrho_x*(u*u + v*v))/2.0 + (exp(logrho)*
			         (u*u + v*v)*logrho_xx)/2.0 + exp(logrho)*logrho_x*
			         (2.0*u_x*u + 2.0*v_x*v) ;
			
			break ;
		}
		case 4 : // xy der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_xy + exp(logrho)*logrho_y*
			         logrho_x ;
			Q[ 1 ] = exp(logrho)*u_xy + exp(logrho)*u*logrho_xy + 
			         exp(logrho)*u_y*logrho_x + exp(logrho)*u_x*
			         logrho_y + exp(logrho)*logrho_y*u*logrho_x ;
			Q[ 2 ] = exp(logrho)*v_xy + exp(logrho)*v*logrho_xy + 
			         exp(logrho)*v_y*logrho_x + exp(logrho)*v_x*
			         logrho_y + exp(logrho)*logrho_y*v*logrho_x ;
			Q[ 3 ] = (exp(logrho)*(2.0*u*u_xy + 2.0*v*v_xy + 2.0*u_x*
			          u_y + 2.0*v_x*v_y))/2.0 + exp(loge)*loge_xy + 
			          exp(loge)*loge_x*loge_y + (exp(logrho)*(u*u + 
			          v*v)*logrho_xy)/2.0 + (exp(logrho)*logrho_y*(2.0*
			          u_x*u + 2.0*v_x*v))/2.0 + (exp(logrho)*logrho_x*(
			          2.0*u_y*u + 2.0*v_y*v))/2.0 + (exp(logrho)*
			          logrho_x*logrho_y*(u*u + v*v))/2.0 ;
			
			break ;	
		}		
		case 5 : // yy der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_yy + exp(logrho)*logrho_y*
			         logrho_y ;
			Q[ 1 ] = exp(logrho)*u_yy + exp(logrho)*logrho_y*logrho_y*
			         u + exp(logrho)*u*logrho_yy + 2.0*exp(logrho)*
			         logrho_y*u_y ;
			Q[ 2 ] = exp(logrho)*v_yy + exp(logrho)*logrho_y*logrho_y*
			         v + exp(logrho)*v*logrho_yy + 2.0*exp(logrho)*
			         logrho_y*v_y ;
			Q[ 3 ] = (exp(logrho)*(2.0*u*u_yy + 2.0*v*v_yy + 2.0*u_y*
			          u_y + 2.0*v_y*v_y))/2.0 + exp(loge)*loge_y*
			          loge_y + exp(loge)*loge_yy + (exp(logrho)*
			          logrho_y*logrho_y*(u*u + v*v))/2.0 + (exp(logrho)*
			         (u*u + v*v)*logrho_yy)/2.0 + exp(logrho)*logrho_y*
			         (2.0*u_y*u + 2.0*v_y*v) ;
			
			
			break ;	
		}	
		
		// TODO 
			
		case 6 : // xxx der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_xxx + exp(logrho)*logrho_x*
			         logrho_x*logrho_x + 3.0*exp(logrho)*logrho_x*
			         logrho_xx ;
			Q[ 1 ] = exp(logrho)*u_xxx + 3.0*exp(logrho)*logrho_x*u_xx + 
			         3.0*exp(logrho)*u_x*logrho_xx + exp(logrho)*
			         logrho_x*logrho_x*logrho_x*u + exp(logrho)*u*
			         logrho_xxx + 3.0*exp(logrho)*logrho_x*logrho_x*
			         u_x + 3.0*exp(logrho)*logrho_x*u*logrho_xx ;
			Q[ 2 ] = exp(logrho)*v_xxx + 3.0*exp(logrho)*logrho_x*v_xx + 
			         3.0*exp(logrho)*v_x*logrho_xx + exp(logrho)*
			         logrho_x*logrho_x*logrho_x*v + exp(logrho)*v*
			         logrho_xxx + 3.0*exp(logrho)*logrho_x*logrho_x*
			         v_x + 3.0*exp(logrho)*logrho_x*v*logrho_xx ;
			Q[ 3 ] = (exp(logrho)*(6.0*u_x*u_xx + 6.0*v_x*v_xx + 2.0*u*
			         u_xxx + 2.0*v*v_xxx))/2.0 + exp(loge)*loge_xxx + 
			         exp(loge)*loge_x*loge_x*loge_x + 3.0*exp(loge)*
			         loge_x*loge_xx + (3.0*exp(logrho)*logrho_x*
			         logrho_x*(2.0*u_x*u + 2.0*v_x*v))/2.0 + (exp(
			         logrho)*(u*u + v*v)*logrho_xxx)/2.0 + (3.0*exp(
			         logrho)*(2.0*u_x*u + 2.0*v_x*v)*logrho_xx)/2.0 + (
			         exp(logrho)*logrho_x*logrho_x*logrho_x*(u*u + 
			         v*v))/2.0 + (3.0*exp(logrho)*logrho_x*(2.0*u*u_xx + 
			         2.0*v*v_xx + 2.0*u_x*u_x + 2.0*v_x*v_x))/2.0 + (
			         3.0*exp(logrho)*logrho_x*(u*u + v*v)*
			         logrho_xx)/2.0 ;
			
			break ;	
		}		
		case 7 : // xxy der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_xxy + 2.0*exp(logrho)*logrho_x*
			         logrho_xy + exp(logrho)*logrho_y*logrho_xx + 
			         exp(logrho)*logrho_x*logrho_x*logrho_y ;
			Q[ 1 ] = exp(logrho)*u_xxy + 2.0*exp(logrho)*logrho_x*u_xy + 
			         exp(logrho)*logrho_y*u_xx + 2*exp(logrho)*u_x*
			         logrho_xy + exp(logrho)*u_y*logrho_xx + exp(
			         logrho)*u*logrho_xxy + exp(logrho)*logrho_x*
			         logrho_x*u_y + exp(logrho)*logrho_x*logrho_x*
			         logrho_y*u + 2.0*exp(logrho)*logrho_x*u*logrho_xy + 
			         exp(logrho)*logrho_y*u*logrho_xx + 2.0*exp(logrho)*
			         logrho_x*logrho_y*u_x ;
			Q[ 2 ] = exp(logrho)*v_xxy + exp(logrho)*logrho_x*logrho_x*
			         v_y + 2.0*exp(logrho)*logrho_x*v_xy + exp(logrho)*
			         logrho_y*v_xx + 2.0*exp(logrho)*v_x*logrho_xy + 
			         exp(logrho)*v_y*logrho_xx + exp(logrho)*v*
			         logrho_xxy + exp(logrho)*logrho_x*logrho_x*
			         logrho_y*v + 2.0*exp(logrho)*logrho_x*v*logrho_xy + 
			         exp(logrho)*logrho_y*v*logrho_xx + 2.0*exp(logrho)*
			         logrho_x*logrho_y*v_x ;
			Q[ 3 ] = exp(loge)*loge_xxy + (exp(logrho)*(4.0*u_x*u_xy + 
			         2.0*u_y*u_xx + 4.0*v_x*v_xy + 2.0*v_y*v_xx + 2.0*
			         u*u_xxy + 2.0*v*v_xxy))/2.0 + 2.0*exp(loge)*loge_x*
			         loge_xy + exp(loge)*loge_y*loge_xx + (exp(logrho)*
			         logrho_x*logrho_x*(2.0*u_y*u + 2.0*v_y*v))/2.0 + (
			         exp(logrho)*(u*u + v*v)*logrho_xxy)/2.0 + exp(
			         logrho)*(2.0*u_x*u + 2.0*v_x*v)*logrho_xy + (
			         exp(logrho)*(2.0*u_y*u + 2.0*v_y*v)*logrho_xx)/
			         2.0 + exp(logrho)*logrho_x*(2.0*u*u_xy + 2.0*v*
			         v_xy + 2.0*u_x*u_y + 2.0*v_x*v_y) + (exp(logrho)*
			         logrho_y*(2.0*u*u_xx + 2.0*v*v_xx + 2.0*u_x*u_x + 
			         2.0*v_x*v_x))/2.0 + exp(loge)*loge_x*loge_x*
			         loge_y + exp(logrho)*logrho_x*logrho_y*(2.0*u_x*u + 
			         2.0*v_x*v) + (exp(logrho)*logrho_x*logrho_x*
			         logrho_y*(u*u + v*v))/2.0 + exp(logrho)*logrho_x*(
			         u*u + v*v)*logrho_xy + (exp(logrho)*logrho_y*(u*u + 
			         v*v)*logrho_xx)/2.0 ;
			
			break ;	
		}		
		case 8 : // xyy der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_xyy + exp(logrho)*logrho_x*
			         logrho_yy + 2.0*exp(logrho)*logrho_y*logrho_xy + 
			         exp(logrho)*logrho_x*logrho_y*logrho_y ;
			Q[ 1 ] = exp(logrho)*u_xyy + exp(logrho)*logrho_x*u_yy + 
			         2.0*exp(logrho)*logrho_y*u_xy + exp(logrho)*u_x*
			         logrho_yy + 2.0*exp(logrho)*u_y*logrho_xy + exp(
			         logrho)*u*logrho_xyy + exp(logrho)*logrho_y*
			         logrho_y*u_x + exp(logrho)*logrho_x*logrho_y*
			         logrho_y*u + exp(logrho)*logrho_x*u*logrho_yy + 
			         2.0*exp(logrho)*logrho_y*u*logrho_xy + 2.0*exp(
			         logrho)*logrho_x*logrho_y*u_y ;
			Q[ 2 ] = exp(logrho)*v_xyy + exp(logrho)*logrho_y*logrho_y*
			         v_x + exp(logrho)*logrho_x*v_yy + 2.0*exp(logrho)*
			         logrho_y*v_xy + exp(logrho)*v_x*logrho_yy + 2.0*
			         exp(logrho)*v_y*logrho_xy + exp(logrho)*v*
			         logrho_xyy + exp(logrho)*logrho_x*logrho_y*
			         logrho_y*v + exp(logrho)*logrho_x*v*logrho_yy + 
			         2.0*exp(logrho)*logrho_y*v*logrho_xy + 2.0*exp(
			         logrho)*logrho_x*logrho_y*v_y ;
			Q[ 3 ] = exp(loge)*loge_xyy + (exp(logrho)*(2.0*u_x*u_yy + 
			         4.0*u_y*u_xy + 2.0*v_x*v_yy + 4.0*v_y*v_xy + 2.0*u*
			         u_xyy + 2.0*v*v_xyy))/2.0 + exp(loge)*loge_x*
			         loge_yy + 2.0*exp(loge)*loge_y*loge_xy + (exp(
			         logrho)*logrho_y*logrho_y*(2.0*u_x*u + 2.0*v_x*
			         v))/2.0 + (exp(logrho)*(u*u + v*v)*logrho_xyy)/
			         2.0 + (exp(logrho)*(2.0*u_x*u + 2.0*v_x*v)*
			         logrho_yy)/2.0 + exp(logrho)*(2.0*u_y*u + 2.0*v_y*
			         v)*logrho_xy + exp(logrho)*logrho_y*(2.0*u*u_xy + 
			         2.0*v*v_xy + 2.0*u_x*u_y + 2.0*v_x*v_y) + (exp(
			         logrho)*logrho_x*(2.0*u*u_yy + 2.0*v*v_yy + 2.0*
			         u_y*u_y + 2.0*v_y*v_y))/2.0 + exp(loge)*loge_x*
			         loge_y*loge_y + exp(logrho)*logrho_x*logrho_y*(2.0*
			         u_y*u + 2.0*v_y*v) + (exp(logrho)*logrho_x*
			         logrho_y*logrho_y*(u*u + v*v))/2.0 + (exp(logrho)*
			         logrho_x*(u*u + v*v)*logrho_yy)/2.0 + exp(logrho)*
			         logrho_y*(u*u + v*v)*logrho_xy ;
			
			break ;	
		}
		case 9 : // yyy der 
		{			
			Q[ 0 ] = exp(logrho)*logrho_yyy + exp(logrho)*logrho_y*
			         logrho_y*logrho_y + 3*exp(logrho)*logrho_y*
			         logrho_yy;
			Q[ 1 ] = exp(logrho)*u_yyy + 3.0*exp(logrho)*logrho_y*
			         logrho_y*u_y + 3.0*exp(logrho)*logrho_y*u_yy + 3.0*
			         exp(logrho)*u_y*logrho_yy + exp(logrho)*logrho_y*
			         logrho_y*logrho_y*u + exp(logrho)*u*logrho_yyy + 
			         3.0*exp(logrho)*logrho_y*u*logrho_yy ;
			Q[ 2 ] = exp(logrho)*v_yyy + 3.0*exp(logrho)*logrho_y*
			         logrho_y*v_y + 3*exp(logrho)*logrho_y*v_yy + 3.0*
			         exp(logrho)*v_y*logrho_yy + exp(logrho)*logrho_y*
			         logrho_y*logrho_y*v + exp(logrho)*v*logrho_yyy + 
			         3.0*exp(logrho)*logrho_y*v*logrho_yy ;
			Q[ 3 ] = (exp(logrho)*(6.0*u_y*u_yy + 6.0*v_y*v_yy + 2.0*u*
			          u_yyy + 2.0*v*v_yyy))/2.0 + exp(loge)*loge_yyy + 
			          exp(loge)*loge_y*loge_y*loge_y + 3.0*exp(loge)*
			          loge_y*loge_yy + (3.0*exp(logrho)*logrho_y*
			          logrho_y*(2.0*u_y*u + 2.0*v_y*v))/2.0 + (exp(
			          logrho)*(u*u + v*v)*logrho_yyy)/2.0 + (3.0*exp(
			          logrho)*(2.0*u_y*u + 2.0*v_y*v)*logrho_yy)/2.0 + (
			          exp(logrho)*logrho_y*logrho_y*logrho_y*(u*u + 
			          v*v))/2.0 + (3.0*exp(logrho)*logrho_y*(2.0*u*
			          u_yy + 2.0*v*v_yy + 2.0*u_y*u_y + 2.0*v_y*v_y))/
			          2.0 + (3.0*exp(logrho)*logrho_y*(u*u + v*v)*
			          logrho_yy)/2.0 ;
			
			break ;	
		}
		case 10 : // xxxx der 
		{			
			Q[ 0 ] = exp(logrho)*pow(logrho_x,4) + 6*exp(logrho)*pow(logrho_x,2)*logrho_xx + 
			         4*logrho_xxx*exp(logrho)*logrho_x + 3*exp(logrho)*pow(logrho_xx,2) + logrho_xxxx*exp(logrho); 
			Q[ 1 ] = u_xxxx*exp(logrho) + logrho_xxxx*u*exp(logrho) + 4*logrho_x*u_xxx*exp(logrho) + 6*logrho_xx*u_xx*exp(logrho) + 
			         4*logrho_xxx*u_x*exp(logrho) + pow(logrho_x,4)*u*exp(logrho) + 3*pow(logrho_xx,2)*u*exp(logrho) + 4*pow(logrho_x,3)*u_x*exp(logrho) + 
					 6*pow(logrho_x,2)*u_xx*exp(logrho) + 4*logrho_x*logrho_xxx*u*exp(logrho) + 12*logrho_x*logrho_xx*u_x*exp(logrho) + 
					 6*pow(logrho_x,2)*logrho_xx*u*exp(logrho); 
			Q[ 2 ] = v_xxxx*exp(logrho) + logrho_xxxx*v*exp(logrho) + 4*logrho_x*v_xxx*exp(logrho) + 6*logrho_xx*v_xx*exp(logrho) + 
			         4*logrho_xxx*v_x*exp(logrho) + pow(logrho_x,4)*v*exp(logrho) + 3*pow(logrho_xx,2)*v*exp(logrho) + 4*pow(logrho_x,3)*v_x*exp(logrho) + 
			         6*pow(logrho_x,2)*v_xx*exp(logrho) + 4*logrho_x*logrho_xxx*v*exp(logrho) + 12*logrho_x*logrho_xx*v_x*exp(logrho) + 
					 6*pow(logrho_x,2)*logrho_xx*v*exp(logrho);
			Q[ 3 ] = (exp(logrho)*(6*pow(u_xx,2) + 6*pow(v_xx,2) + 2*u*u_xxxx + 8*u_x*u_xxx + 2*v*v_xxxx + 8*v_x*v_xxx))/2 + 
			          loge_xxxx*exp(loge) + pow(loge_x,4)*exp(loge) + 3*pow(loge_xx,2)*exp(loge) + (pow(logrho_x,4)*exp(logrho)*(u*u + v*v))/2 + 
					 (3*pow(logrho_xx,2)*exp(logrho)*(u*u + v*v))/2 + 4*loge_x*loge_xxx*exp(loge) + 2*logrho_x*exp(logrho)*(2*u*u_xxx + 6*u_x*u_xx + 
					  2*v*v_xxx + 6*v_x*v_xx) + 3*pow(logrho_x,2)*exp(logrho)*(2*u_x*u_x + 2*v_x*v_x + 2*u*u_xx + 2*v*v_xx) + 
					  6*loge_x*loge_x*loge_xx*exp(loge) + 2*logrho_xxx*exp(logrho)*(2*u*u_x + 2*v*v_x) + (logrho_xxxx*exp(logrho)*(u*u + v*v))/2 + 
					  2*pow(logrho_x,3)*exp(logrho)*(2*u*u_x + 2*v*v_x) + 3*logrho_xx*exp(logrho)*(2*u_x*u_x + 2*v_x*v_x + 2*u*u_xx + 2*v*v_xx) + 
					  2*logrho_x*logrho_xxx*exp(logrho)*(u*u + v*v) + 3*logrho_x*logrho_x*logrho_xx*exp(logrho)*(u*u + v*v) + 
					  6*logrho_x*logrho_xx*exp(logrho)*(2*u*u_x + 2*v*v_x);
						
			break ;	
		}
		case 11 : // xxxy der 
		{			
			Q[ 0 ] = logrho_y*exp(logrho)*pow(logrho_x,3) + 3*logrho_xy*exp(logrho)*pow(logrho_x,2) + 3*logrho_xxy*exp(logrho)*logrho_x + logrho_xxxy*exp(logrho) ;
			Q[ 1 ] = u_xxxy*exp(logrho) + logrho_xxxy*u*exp(logrho) + 3*logrho_x*u_xxy*exp(logrho) + 3*logrho_xxy*u_x*exp(logrho) + 3*pow(logrho_x,2)*u_xy*exp(logrho) + pow(logrho_x,3)*u_y*exp(logrho) + 3*logrho_x*logrho_xxy*u*exp(logrho) + 6*logrho_x*logrho_xy*u_x*exp(logrho) + pow(logrho_x,3)*logrho_y*u*exp(logrho) + 3*pow(logrho_x,2)*logrho_xy*u*exp(logrho) + 3*pow(logrho_x,2)*logrho_y*u_x*exp(logrho); 
			Q[ 2 ] = v_xxxy*exp(logrho) + logrho_xxxy*v*exp(logrho) + 3*logrho_x*v_xxy*exp(logrho) + 3*logrho_xxy*v_x*exp(logrho) + 3*pow(logrho_x,2)*v_xy*exp(logrho) + pow(logrho_x,3)*v_y*exp(logrho) + 3*logrho_x*logrho_xxy*v*exp(logrho) + 6*logrho_x*logrho_xy*v_x*exp(logrho) + pow(logrho_x,3)*logrho_y*v*exp(logrho) + 3*pow(logrho_x,2)*logrho_xy*v*exp(logrho) + 3*pow(logrho_x,2)*logrho_y*v_x*exp(logrho); 
			Q[ 3 ] = loge_xxxy*exp(loge) + (exp(logrho)*(2*u*u_xxxy + 6*u_x*u_xxy + 2*v*v_xxxy + 6*v_x*v_xxy))/2 + 3*loge_x*loge_xxy*exp(loge) + (3*logrho_x*exp(logrho)*(2*u*u_xxy + 4*u_x*u_xy + 2*v*v_xxy + 4*v_x*v_xy))/2 + (3*logrho_xy*exp(logrho)*(2*u_x*u_x + 2*v_x*v_x))/2 + pow(loge_x,3)*loge_y*exp(loge) + 3*pow(loge_x,2)*loge_xy*exp(loge) + (3*pow(logrho_x,2)*exp(logrho)*(2*u*u_xy + 2*u_x*u_y + 2*v*v_xy + 2*v_x*v_y))/2 + (3*logrho_xxy*exp(logrho)*(2*u*u_x + 2*v*v_x))/2 + (logrho_xxxy*exp(logrho)*(u*u+v*v))/2 + (pow(logrho_x,3)*exp(logrho)*(2*u*u_y + 2*v*v_y))/2 + (3*logrho_x*logrho_xxy*exp(logrho)*(u*u+v*v))/2 + (3*pow(logrho_x,2)*logrho_y*exp(logrho)*(2*u*u_x + 2*v*v_x))/2 + (pow(logrho_x,3)*logrho_y*exp(logrho)*(u*u+v*v))/2 + (3*pow(logrho_x,2)*logrho_xy*exp(logrho)*(u*u+v*v))/2 + (3*logrho_x*logrho_y*exp(logrho)*(2*u_x*u_x + 2*v_x*v_x))/2 + 3*logrho_x*logrho_xy*exp(logrho)*(2*u*u_x + 2*v*v_x);
	
			break ;	
		}
		case 12 : // xxyy der 
		{			
			Q[ 0 ] = exp(logrho)*pow(logrho_x,2)*pow(logrho_y,2) + 4*exp(logrho)*logrho_x*logrho_y*logrho_xy + 2*logrho_xyy*exp(logrho)*logrho_x + 2*exp(logrho)*pow(logrho_xy,2) + logrho_xxyy*exp(logrho) ;
			Q[ 1 ] = u_xxyy*exp(logrho) + logrho_xxyy*u*exp(logrho) + 2*logrho_x*u_xyy*exp(logrho) + 4*logrho_xy*u_xy*exp(logrho) + 2*logrho_xyy*u_x*exp(logrho) + 2*pow(logrho_xy,2)*u*exp(logrho) + pow(logrho_x,2)*pow(logrho_y,2)*u*exp(logrho) + 2*logrho_x*logrho_xyy*u*exp(logrho) + 4*logrho_x*logrho_y*u_xy*exp(logrho) + 4*logrho_y*logrho_xy*u_x*exp(logrho) + 4*logrho_x*logrho_xy*u_y*exp(logrho) + 2*logrho_x*pow(logrho_y,2)*u_x*exp(logrho) + 2*pow(logrho_x,2)*logrho_y*u_y*exp(logrho) + 4*logrho_x*logrho_y*logrho_xy*u*exp(logrho); 
			Q[ 2 ] = v_xxyy*exp(logrho) + logrho_xxyy*v*exp(logrho) + 2*logrho_x*v_xyy*exp(logrho) + 4*logrho_xy*v_xy*exp(logrho) + 2*logrho_xyy*v_x*exp(logrho) + 2*pow(logrho_xy,2)*v*exp(logrho) + pow(logrho_x,2)*pow(logrho_y,2)*v*exp(logrho) + 2*logrho_x*logrho_xyy*v*exp(logrho) + 4*logrho_x*logrho_y*v_xy*exp(logrho) + 4*logrho_y*logrho_xy*v_x*exp(logrho) + 4*logrho_x*logrho_xy*v_y*exp(logrho) + 2*logrho_x*pow(logrho_y,2)*v_x*exp(logrho) + 2*pow(logrho_x,2)*logrho_y*v_y*exp(logrho) + 4*logrho_x*logrho_y*logrho_xy*v*exp(logrho); 
			Q[ 3 ] = (exp(logrho)*(4*pow(u_xy,2) + 4*pow(v_xy,2) + 2*u*u_xxyy + 4*u_x*u_xyy + 2*v*v_xxyy + 4*v_x*v_xyy))/2 + loge_xxyy*exp(loge) + 2*pow(loge_xy,2)*exp(loge) + pow(logrho_xy,2)*exp(logrho)*(u*u+v*v) + 2*loge_x*loge_xyy*exp(loge) + 2*logrho_xy*exp(logrho)*(2*u*u_xy + 2*u_x*u_y + 2*v*v_xy + 2*v_x*v_y) + logrho_x*exp(logrho)*(2*u*u_xyy + 4*u_xy*u_y + 2*v*v_xyy + 4*v_xy*v_y) + logrho_xyy*exp(logrho)*(2*u*u_x + 2*v*v_x) + logrho_y*exp(logrho)*(4*u_x*u_xy + 4*v_x*v_xy) + (logrho_xxyy*exp(logrho)*(u*u+v*v))/2 + (pow(logrho_y,2)*exp(logrho)*(2*u_x*u_x + 2*v_x*v_x))/2 + (pow(logrho_x,2)*exp(logrho)*(2*pow(u_y,2) + 2*pow(v_y,2)))/2 + pow(loge_x,2)*pow(loge_y,2)*exp(loge) + logrho_x*logrho_xyy*exp(logrho)*(u*u+v*v) + logrho_x*pow(logrho_y,2)*exp(logrho)*(2*u*u_x + 2*v*v_x) + pow(logrho_x,2)*logrho_y*exp(logrho)*(2*u*u_y + 2*v*v_y) + 4*loge_x*loge_y*loge_xy*exp(loge) + 2*logrho_x*logrho_y*exp(logrho)*(2*u*u_xy + 2*u_x*u_y + 2*v*v_xy + 2*v_x*v_y) + (pow(logrho_x,2)*pow(logrho_y,2)*exp(logrho)*(u*u+v*v))/2 + 2*logrho_y*logrho_xy*exp(logrho)*(2*u*u_x + 2*v*v_x) + 2*logrho_x*logrho_xy*exp(logrho)*(2*u*u_y + 2*v*v_y) + 2*logrho_x*logrho_y*logrho_xy*exp(logrho)*(u*u+v*v);
			
			break ;	
		}
		case 13 : // xyyy der 
		{			
			Q[ 0 ] = logrho_x*exp(logrho)*pow(logrho_y,3) + 3*logrho_xy*exp(logrho)*pow(logrho_y,2) + 3*logrho_xyy*exp(logrho)*logrho_y + logrho_xyyy*exp(logrho); 
			Q[ 1 ] = u_xyyy*exp(logrho) + logrho_xyyy*u*exp(logrho) + 3*logrho_y*u_xyy*exp(logrho) + 3*logrho_xyy*u_y*exp(logrho) + pow(logrho_y,3)*u_x*exp(logrho) + 3*pow(logrho_y,2)*u_xy*exp(logrho) + 3*logrho_y*logrho_xyy*u*exp(logrho) + 6*logrho_y*logrho_xy*u_y*exp(logrho) + logrho_x*pow(logrho_y,3)*u*exp(logrho) + 3*pow(logrho_y,2)*logrho_xy*u*exp(logrho) + 3*logrho_x*pow(logrho_y,2)*u_y*exp(logrho); 
			Q[ 2 ] = v_xyyy*exp(logrho) + logrho_xyyy*v*exp(logrho) + 3*logrho_y*v_xyy*exp(logrho) + 3*logrho_xyy*v_y*exp(logrho) + pow(logrho_y,3)*v_x*exp(logrho) + 3*pow(logrho_y,2)*v_xy*exp(logrho) + 3*logrho_y*logrho_xyy*v*exp(logrho) + 6*logrho_y*logrho_xy*v_y*exp(logrho) + logrho_x*pow(logrho_y,3)*v*exp(logrho) + 3*pow(logrho_y,2)*logrho_xy*v*exp(logrho) + 3*logrho_x*pow(logrho_y,2)*v_y*exp(logrho); 
			Q[ 3 ] = loge_xyyy*exp(loge) + (exp(logrho)*(2*u*u_xyyy + 6*u_xyy*u_y + 2*v*v_xyyy + 6*v_xyy*v_y))/2 + 3*loge_y*loge_xyy*exp(loge) + (3*logrho_y*exp(logrho)*(2*u*u_xyy + 4*u_xy*u_y + 2*v*v_xyy + 4*v_xy*v_y))/2 + (3*logrho_xy*exp(logrho)*(2*pow(u_y,2) + 2*pow(v_y,2)))/2 + loge_x*pow(loge_y,3)*exp(loge) + 3*pow(loge_y,2)*loge_xy*exp(loge) + (3*pow(logrho_y,2)*exp(logrho)*(2*u*u_xy + 2*u_x*u_y + 2*v*v_xy + 2*v_x*v_y))/2 + (3*logrho_xyy*exp(logrho)*(2*u*u_y + 2*v*v_y))/2 + (logrho_xyyy*exp(logrho)*(u*u+v*v))/2 + (pow(logrho_y,3)*exp(logrho)*(2*u*u_x + 2*v*v_x))/2 + (3*logrho_y*logrho_xyy*exp(logrho)*(u*u+v*v))/2 + (3*logrho_x*pow(logrho_y,2)*exp(logrho)*(2*u*u_y + 2*v*v_y))/2 + (logrho_x*pow(logrho_y,3)*exp(logrho)*(u*u+v*v))/2 + (3*pow(logrho_y,2)*logrho_xy*exp(logrho)*(u*u+v*v))/2 + (3*logrho_x*logrho_y*exp(logrho)*(2*pow(u_y,2) + 2*pow(v_y,2)))/2 + 3*logrho_y*logrho_xy*exp(logrho)*(2*u*u_y + 2*v*v_y);
					
			break ;	
		}
		case 14 : // yyyy der 
		{			
			Q[ 0 ] = exp(logrho)*pow(logrho_y,4) + 6*exp(logrho)*pow(logrho_y,2)*logrho_yy + 4*logrho_yyy*exp(logrho)*logrho_y + 3*exp(logrho)*pow(logrho_yy,2) + logrho_yyyy*exp(logrho); 
			Q[ 1 ] = u_yyyy*exp(logrho) + logrho_yyyy*u*exp(logrho) + 4*logrho_y*u_yyy*exp(logrho) + 6*logrho_yy*u_yy*exp(logrho) + 4*logrho_yyy*u_y*exp(logrho) + pow(logrho_y,4)*u*exp(logrho) + 3*pow(logrho_yy,2)*u*exp(logrho) + 4*pow(logrho_y,3)*u_y*exp(logrho) + 6*pow(logrho_y,2)*u_yy*exp(logrho) + 4*logrho_y*logrho_yyy*u*exp(logrho) + 12*logrho_y*logrho_yy*u_y*exp(logrho) + 6*pow(logrho_y,2)*logrho_yy*u*exp(logrho); 
			Q[ 2 ] = v_yyyy*exp(logrho) + logrho_yyyy*v*exp(logrho) + 4*logrho_y*v_yyy*exp(logrho) + 6*logrho_yy*v_yy*exp(logrho) + 4*logrho_yyy*v_y*exp(logrho) + pow(logrho_y,4)*v*exp(logrho) + 3*pow(logrho_yy,2)*v*exp(logrho) + 4*pow(logrho_y,3)*v_y*exp(logrho) + 6*pow(logrho_y,2)*v_yy*exp(logrho) + 4*logrho_y*logrho_yyy*v*exp(logrho) + 12*logrho_y*logrho_yy*v_y*exp(logrho) + 6*pow(logrho_y,2)*logrho_yy*v*exp(logrho);
			Q[ 3 ] = (exp(logrho)*(6*pow(u_yy,2) + 6*pow(v_yy,2) + 2*u*u_yyyy + 8*u_y*u_yyy + 2*v*v_yyyy + 8*v_y*v_yyy))/2 + loge_yyyy*exp(loge) + pow(loge_y,4)*exp(loge) + 3*pow(loge_yy,2)*exp(loge) + (pow(logrho_y,4)*exp(logrho)*(u*u+v*v))/2 + (3*pow(logrho_yy,2)*exp(logrho)*(u*u+v*v))/2 + 4*loge_y*loge_yyy*exp(loge) + 2*logrho_y*exp(logrho)*(2*u*u_yyy + 6*u_y*u_yy + 2*v*v_yyy + 6*v_y*v_yy) + 3*pow(logrho_y,2)*exp(logrho)*(2*pow(u_y,2) + 2*pow(v_y,2) + 2*u*u_yy + 2*v*v_yy) + 6*pow(loge_y,2)*loge_yy*exp(loge) + 2*logrho_yyy*exp(logrho)*(2*u*u_y + 2*v*v_y) + (logrho_yyyy*exp(logrho)*(u*u+v*v))/2 + 2*pow(logrho_y,3)*exp(logrho)*(2*u*u_y + 2*v*v_y) + 3*logrho_yy*exp(logrho)*(2*pow(u_y,2) + 2*pow(v_y,2) + 2*u*u_yy + 2*v*v_yy) + 2*logrho_y*logrho_yyy*exp(logrho)*(u*u+v*v) + 3*pow(logrho_y,2)*logrho_yy*exp(logrho)*(u*u+v*v) + 6*logrho_y*logrho_yy*exp(logrho)*(2*u*u_y + 2*v*v_y) ;			
			
			break ;	
		}		
		
	}	                   
	
	return Q ; 
					
	
}



/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 



