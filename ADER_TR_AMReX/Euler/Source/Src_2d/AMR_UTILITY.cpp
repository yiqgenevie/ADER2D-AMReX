/* ------------------------------------------------------------------ */
/*                                                                    */
/*                   AMREX C++ INTERFACE FUNCTIONS                    */
/*                                                                    */
/*                                                                    */
/*   This File contains C++ interface functions that are used within  */ 
/*   AMReX Level.                                                     */ 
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
#include "GLOBAL.H"
#include "MACROS.H"
#include "NUM_FLUX.H"
#include "PARAMETERS.H"
#include "SRC2D_HEADER.H"
#include "WENO.H"
 
// NAMESPACE

using namespace std ;
using namespace amrex ;
using namespace GLOBAL ;



/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                      COMPUTE TIME STEP DT                          */
/*                                                                    */
/* ------------------------------------------------------------------ */  


void ComputeDT(double & UMAX, Box const& box, Array4<Real> const& 
               S_old, int DIRPAR, AccessVariable& V){   
	
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("ComputeDT", ComputeDT);
	
	/*
    // IMPLICIT NONE : used vars
    */    
     
    double C, U, P ;	
    
    /*
    // AMReX BoxLimits
    */       
    				 
	const auto lo = lbound(box) ;
    const auto hi = ubound(box) ;  
    
    /*
    // BOX ITERATIONS
    */  
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    double Gam = Params->getGamma() ; 
	
	for(int j = lo.y; j <= hi.y ; j++){
        
		for(int i = lo.x; i <= hi.x ; i++){
		    
		    P = ( S_old(i,j,0,V["ET"]) - 0.5*( S_old(i,j,0,V["MX"])*
		          S_old(i,j,0,V["MX"])/S_old(i,j,0,V["RHO"]) + 
		          S_old(i,j,0,V["MY"])*S_old(i,j,0,V["MY"])/
	              S_old(i,j,0,V["RHO"]) ) )*( Gam - 1 ) ;	
	              
			C = sqrt( Gam*P/S_old(i,j,0,V["RHO"]) ) ;				
			U = (DIRPAR == 0) ? S_old(i,j,0,V["MX"])/S_old(i,j,0,V["RHO"]) 
			                  : S_old(i,j,0,V["MY"])/S_old(i,j,0,V["RHO"]) ;			
			UMAX = fmax( UMAX, fabs( U ) + C ) ; 			
		
		}
						
	}
		
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                         NUMERICAL FLUXES                           */
/*                                                                    */
/* ------------------------------------------------------------------ */  


void ADER_FLUX( Box const& box, Array4<Real> const& S_old, Array4<Real> 
                const& Flx, Real const dx, Real const dy, Real const dt,
                string Dir, int Iter ){ 
					
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("ADER_FLUX", ADER_FLUX);
	
	/*
    // AMReX BoxLimits
    */   
    
    const auto lo = lbound(box) ;
    const auto hi = ubound(box) ;  
    
    // VARIABLES INITIALISATION
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    NUMERICAL_FLUX *NUM_FLX = NUM_FLX->getInstance() ; 
    WENO_RECONSRUCTION *WENO_REC = WENO_REC->getInstance() ;   	
		
    int M = Params->getAccuracy() ;
    int NVARS = Params->getNVARQ() ; 	
	int DIRPAR = ( Dir == "X" ) ? 0 : 1 ; 
	int indLRX = ( Dir == "X" ) ? 1 : 0 ; 
	int indLRY = ( Dir == "X" ) ? 0 : 1 ;
	int sizeSX = ( Dir == "X" ) ? 2*M : 2*M - 1 ; 
	int sizeSY = ( Dir == "X" ) ? 2*M - 1 : 2*M ;
	
	VECT_D QL(NVARS) ; VECT_D QR(NVARS) ; VECT_D FLUX(NVARS,0) ; 	
	
	MAT3_D STN(sizeSY,MAT2_D(sizeSX,VECT_D(NVARS))) ;	
	
	MAT3_D QLW3D(M*(M+1)/2,MAT2_D(2,VECT_D(NVARS,0))) ; 
	MAT3_D QRW3D(M*(M+1)/2,MAT2_D(2,VECT_D(NVARS,0))) ; 
	
	// Use Toro-titarev solver (2) to provide initial data
	
    // int GRP_SOLV = ( Iter < GLOBAL::MTR ) ? 2 : Params->getGRPSOLV() ;
    
	// new update by Yuechen/////////
	int base_solv = Params->getGRPSOLV();
	int GRP_SOLV;

	// 只对 TR0 / TR1 用 TT 做前若干步“预测”
	// 其他情况（TT, TT_FORCEALPHA, HEOC, HEOC_FORCEALPHA）
	// 一律从头到尾用自己
	if (base_solv == 0 /*TR0*/ || base_solv == 1 /*TR1*/)
	{
		GRP_SOLV = (Iter < GLOBAL::MTR) ? 2 /*TT*/ : base_solv;
	}
	else
	{
		GRP_SOLV = base_solv;
	}
    // Set Num Flux
    
    NUM_FLX->setTAUandDIR( dt, Dir ) ; 
    
    // if( GRP_SOLV != 2 ) 
	// 	NUM_FLX->Compute_Dmk() ; 

	if (base_solv == 0 || base_solv == 1)
	{
		NUM_FLX->Compute_Dmk();
	}
	
	/* CYCLE ON ALL CELLS */
		
	for(int j = lo.y; j <= hi.y + DIRPAR ; ++j)
	{			
		for(int i = lo.x; i <= hi.x + 1 - DIRPAR ; ++i)
		{		
			/* EXTRACT THE STATE FOR COMPUTING THE EIGENVECTORS */
			
			for(int k = 0; k < NVARS; k++)
			{	
				QL[ k ] = S_old( i - indLRX, j - indLRY,0, k ) ;
				QR[ k ] = S_old( i, j, 0, k ) ;
			}			
			
			/* EXTRACT THE 2M X 2M-1 MATRIX */
			
			for( int i2 = -M + 1 ; i2 <= M - 1 ; i2++ )
			{								
				for( int i1 = -M ;  i1 <= M - 1 ; i1++ )
				{					
					if( Dir == "X" )
					{
						for( int k = 0; k < NVARS; k++ )
						{					
							STN[i2+M-1][i1+M][k] = S_old(i+i1,j+i2,0,k) ;

							if(isnan(STN[i2+M-1][i1+M][k]))
							{
								//amrex::Abort("NaN in stencil for WENO direction X. Program aborted!");  @rd609 mod HERE 
							}
						}																				
					}					
					if( Dir == "Y" )
					{
						for( int k = 0; k < NVARS; k++ )
						{	
							STN[i1+M][i2+M-1][k] = S_old(i+i2,j+i1,0,k) ;

							if(isnan(STN[i1+M][i2+M-1][k]))
							{
								//amrex::Abort("NaN in stencil for WENO direction Y. Program aborted!"); @rd609 mod HERE 
							} 
						}																											
					}
					
					
				} 			 		
			}									
					
			/* WENO RECONSTRUCTION */
						
			WENO_REC->setValues( STN, QL, QR, dx, dy, GRP_SOLV, Dir ) ; 			
			
			WENO_REC->WENO2D( ) ;			
			
			/* GRP SOLVER */ 			
			
			NUM_FLX->setWENValues( WENO_REC->getResult( "L" ),
			                       WENO_REC->getResult( "R" ) ) ;			
			
			FLUX = NUM_FLX->GRP_Solve(i,j,GRP_SOLV) ;
										
			for(int k = 0; k < NVARS; k++)
			{
				Flx(i,j,0,k) = FLUX[ k ] ;
			}			
		}		
	}
							  
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                     UPDATE & FLUXES SCALING                        */
/*                                                                    */
/* ------------------------------------------------------------------ */  



void UPDATE(Box const & box, Array4<Real> const & S_old, Array4<Real> 
            const & S_new, Array4<Real> const & FlxX, Array4<Real> const 
            & FlxY, Real const dx, Real const dy, Real const dt, int 
            NVART){ 		
	/*
    // AMReX Profiling
    */  
    
	BL_PROFILE_VAR("UPDATE", UPDATE);
	
	/*
    // AMReX BoxLimits
    */   
    
    const auto lo = lbound(box) ;
    const auto hi = ubound(box) ;  	
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    int NVARS = Params->getNVARQ() ; 
        
    /*
    // Update
    */     
    
    for(int j = lo.y; j <= hi.y ; ++j)
	{	
		for(int i = lo.x; i <= hi.x ; ++i)
		{
			for(int k = 0; k < NVARS; k++)
			{					
				S_new(i,j,0,k) = S_old(i,j,0,k) + 
				               dt/dx*(FlxX(i,j,0,k) - FlxX(i+1,j,0,k)) + 
				               dt/dy*(FlxY(i,j,0,k) - FlxY(i,j+1,0,k)) ;	
			}						
		}		
	}
        
    /*
    // Reflux: Rescale Fluxes
    */	
	
	for(int j = lo.y; j <= hi.y ; ++j)
	{        
		for(int i = lo.x; i <= hi.x + 1 ; ++i)
		{ 
			for(int k = 0; k < NVARS; k++)
			{					
				FlxX( i,j,0,k ) = dt*dy*FlxX(i,j,0,k) ; 
			}			
		}		
	}
	
	for(int i = lo.x; i <= hi.x ; ++i)
	{        
		for(int j = lo.y; j <= hi.y + 1 ; ++j)
		{ 
			for(int k = 0; k < NVARS; k++)
			{					
				FlxY( i,j,0,k ) = dt*dx*FlxY(i,j,0,k) ; 
			}			
		}		
	}			

}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                     COMPUTE L1, L2 Linf ERRORS                     */
/*                                                                    */
/* ------------------------------------------------------------------ */  


void L_ERRS( Box const& box, Array4<Real> const & S_new, int Var,  Real 
             const dx, Real const dy, Real const Time, Real prob_lo_x, 
             Real prob_lo_y, TUPLE2_D const & GLX, TUPLE2_D const & GLY, 
             Real& L1, Real& L2, Real& Linf ){ 
	
	/*
    // Domain Limits
    */  

					 
	const auto lo = lbound(box) ;
    const auto hi = ubound(box) ; 
    
    /*
    // # vars
    */ 
    
    PARAMETERS_READ *Params = Params->getInstance() ;
    
    int NQ  = Params->getNVARQ() ;
    int NPS = Params->getNSPACE_HR() ; 
    double x, y ;
         
    VECT_D W_EXA, Q_EXA ;
    
    /*
    // Errors
    */ 
    
    for(int j = lo.y; j <= hi.y ; j++)
    { 		
		y = prob_lo_y + (j + 0.5)*dy ;
				       
		for(int i = lo.x; i <= hi.x ; i++)
		{ 			
			x = prob_lo_x + (i + 0.5)*dx ;
						
			Q_EXA = IC_CELL_INTEGRAL(x,y,dx,dy,GLX,GLY,NPS,Time) ;	

			//Q_EXA = P2C( W_EXA ) ; 
					    
		    L1 += dx*dy*fabs(S_new(i,j,0,Var) - Q_EXA[ Var ]) ;			
			L2 += dx*dy*pow (S_new(i,j,0,Var) - Q_EXA[ Var ], 2) ;	
			Linf = fmax(Linf, fabs(S_new(i,j,0,Var) - Q_EXA[ Var ])) ;		
		}		
	}
				 
				 
}


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                       WRITE OUTPUT FILE                            */
/*                                                                    */
/* ------------------------------------------------------------------ */ 

void WRITE_ERRORS( double L1, double L2, double Linf ){
	
	std::ofstream outFile ; 
	std::string Filename = "StudyConv/Err_EULER_2D_ADER_TT";	
	Filename += ".dat" ;
	
	outFile.open( Filename ) ;

    outFile << "# This File is the Output of AMReX_ADER_TT and " ;
    outFile << "  contains the L1, L2 and Linf errors together with " ;
    outFile << "  the run time" << std::endl ;
	outFile << "# L1 nlin L2 nlin Linf nlin Run time " << std::endl ;
	outFile << fixed << showpoint;
	outFile << setprecision(10);
	outFile << L1   << " \n " << endl ;
	outFile << L2   << " \n " << endl ;
	outFile << Linf << " \n " << endl ;
	outFile.close() ;	
}

void WRITE_RUNTIME( double runtime ){
	
	std::ofstream outFile;
	std::string Filename = "StudyConv/Err_EULER_2D_ADER_TT";	
	Filename += ".dat" ;	
	outFile.open( Filename, std::ios_base::app ) ;
	outFile << std::setprecision( 4 ) << runtime << " \n " 
	        << endl ;
	outFile.close() ;
}





/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 
