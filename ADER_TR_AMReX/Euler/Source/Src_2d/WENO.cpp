/* ------------------------------------------------------------------ */
/*                                                                    */
/*                        WENO RECONSTRUCTION                         */
/*                                                                    */
/*                                                                    */
/*   This File contains all the subroutines which are necessary to    */
/*   implement the WENO spatial reconstruction procedure.             */  
/*                                                                    */
/*                                                                    */
/* ------------------------------------------------------------------ */             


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
#include <chrono>  
#include <tuple>


// AMReX PACKAGES

#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>

using namespace std ;
using namespace amrex ;


// INCLUDE HEADERS & MACROS

#include "PARAMETERS.H"
#include "SRC2D_HEADER.H"
#include "MACROS.H"
#include "WENO.H" 



/* ------------------------------------------------------------------ */
/*                                                                    */
/*               FUNCTIONS FOR THE WENO RECONSTRUCTION                */
/*                                                                    */
/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::setValues( MAT3_D const & QSten, VECT_D const & 
                                    QL, VECT_D const & QR, double const 
                                    dx, double const dy, int GRP_Solv, 
                                    string Dir ){
										
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Set some values for the WENO reconstruction.        */
	/*                                                                */
	/* Input    : QSten,    a matrix containing the stencil for WENO  */
	/*                      in terms of conserved variables ;         */
	/*            QL,       vector of conserved variables in the cell */   
	/*                      at the left of the cell boundary ;        */
	/*            QR,       vector of conserved variables in the cell */   
	/*                      at the right of the cell boundary ;       */
	/*            dx,       the mesh grid size in x-dir ;             */
	/*            dy,       the mesh grid size in y-dir ;             */
	/*            GRP_Solv, the solver used for the Generalised RP ;  */
	/*            Dir,      reconstruct to compute the flux in "Dir". */  
	/*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::setValues()",setValues) ;

    m_IsNeg = false ; 

    m_QStencil = QSten ; 

	m_QL = QL ; m_QR = QR ; m_Dir = Dir ;
	m_Dh1 = ( Dir == "X" ) ? dx : dy ;
	m_Dh2 = ( Dir == "X" ) ? dy : dx ;	 	
	
	// Compute Eigenvectors 
	EIGEN_LR( m_QL, m_QR, m_R_EIG, m_L_EIG, m_Dir ) ;
	
	// Sizes x,y 
	
	m_sizeX = ( m_Dir == "X" ) ? 2*m_M : 2*m_M - 1 ; 
	m_sizeY = ( m_Dir == "X" ) ? 2*m_M - 1 : 2*m_M ;
	
	// GRP solver
	
	switch (GRP_Solv)
    {
        case TR0:   // 0
        {
            if (m_GRPSolv != TR0)
            {
                m_MaxDer = 0 + 1;   // 只到 Qt
                this->resize();
                m_GRPSolv = TR0;
            }
            break;
        }

        case TR1:   // 1
        {
            if (m_GRPSolv != TR1)
            {
                m_MaxDer = 1 + 1;   // Qt, Qtt
                this->resize();
                m_GRPSolv = TR1;
            }
            break;
        }

        // ===== 高阶类：TT / TT_FORCEALPHA / HEOC / HEOC_FORCEALPHA =====
        case TT:              // 2
        case TT_FORCEALPHA:   // 3
        case HEOC:            // 4
        case HEOC_FORCEALPHA: // 5
        {
            if (m_GRPSolv != GRP_Solv)
            {
                m_MaxDer = m_M;  // 全阶 CK 导数
                this->resize();
                m_GRPSolv = TT;
            }
            break;
        }

        default:
        {
            amrex::Abort("WENO_RECONSRUCTION::setValues: GRP_Solv not found.");
            break;
        }
    }
}
// 	switch( GRP_Solv )
// 	{
// 	    case 0 :
// 	    {			
// 			if( m_GRPSolv != TR0 )
// 			{ 
// 				m_MaxDer = 0+1 ;
// 				this-> resize() ;
// 				m_GRPSolv = TR0 ; 
// 			}
// 			break ; 
// 		}
// 		case 1 : 
// 		{		
// 			if( m_GRPSolv != TR1 )
// 			{
// 				m_MaxDer = 1+1 ;
// 				this-> resize() ;
// 				m_GRPSolv = TR1 ;
// 			}
// 			break ;
// 		}	
// 		case 2 :
// 		{
// 			if( m_GRPSolv != TT )
// 			{
// 				m_MaxDer = m_M ; 
// 				this-> resize() ;
// 				m_GRPSolv = TT ;
// 			}
// 			break ;
// 		}
// 		default:
// 		{
// 			amrex::Abort("wENO.CPP:: GRP_Solv not found. Abort");
// 			break;
// 		} 
// 	}	
			
// }


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO2D( void ){
									 
    /* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Perform the 2D dimension by dimension WENO          */
	/*            reconstruction.                                     */
	/*                                                                */
	/* Output   : m_QL_W & m_QR_W, members of the class; the result   */ 
	/*                             of the WENO reconstruction.        */
    /*                                                                */
    /* -------------------------------------------------------------- */	
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO2D()",WENO2D) ; 
    
    
	/* RESTART CHECKPOINT FOR THE WENO RECONSTRUCTION */
	
	WENO_RESTART :	 
	
	if( m_USE_FORT == true && m_GRPSolv == TR1 && m_IsNeg == false )
		this-> WENO2D_Fortran() ; 
	else
		this-> WENO2D_Cpp() ; 
	
	/* CHECK RHO & P ARE BOTH POSITIVE */ 
	
	m_IsNeg = false ; 
	
	if( m_CHECK )
	{		
		for( int p = 0 ; p < m_NPS ; p++ )
		{
			this->CheckRhoAndP(m_QL_Fin[ 0 ][ p ]) ; 
			this->CheckRhoAndP(m_QR_Fin[ 0 ][ p ]) ;
		}	 
		
		/* REDO THE RECONSTRUCTION IF either RHO or P IS NEGATIVE  */ 
		
		if( m_IsNeg ) goto WENO_RESTART ;
	}
		
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO2D_Cpp( void )
{
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO2D_Cpp()",WENO2D_Cpp) ; 
	
	/* FIRST SWEEP */
	
	m_M2 = m_MaxDer ;
	this-> resizePolynomials() ;
	
	for( int i2 = 0 ; i2 < 2*m_M - 1 ; i2++ )
	{	
		/* TRANSFORM VARIABLES */
		
		this-> Q2WENVar( i2 ) ;
										
		for( int v = 0 ; v < m_NVARS ; v++ )
		{	
			this-> set_1DStencils( i2, v ) ;			
			this-> WENO1( i2, v ) ;		       
		}
	}
			
	/* SECOND SWEEP IN THE Y DIRECTION */	
			
	for( int der = 0 ; der < m_MaxDer ; der++ )
	{
		m_M2 = m_M - der ;
		this-> resizePolynomials() ; 		
		        
		for( int v = 0 ; v < m_NVARS ; v++ )
		{
			this-> set_2DStencils( v, der ) ;			
			this-> WENO2( v, der ) ; 
		}									
	}
	
	/* TRANSFORM BACK TO CONSERVED VARIABLES */
	
	this->WENVar2Q() ;
	
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO2D_Fortran( void ) 
{
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO2D_Fortran()",
    WENO2D_Fortran) ; 
	
	if( m_WENVAR != 1 ) 
	{
		std::cerr<<"Fortran is implemented for CHAR vars only"<< endl ;
		std::cerr<<"Please use CHAR or use C++"<< endl ;
		std::_Exit(EXIT_FAILURE) ; 		
	}
	
	// Copy the Q_Stencil into an array pointer 
	 
	for( int i1 = 0 ; i1 < 2*m_M ; i1++ )
	{
		for( int i2 = 0 ; i2 < 2*m_M-1 ; i2++ )
		{
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_QSten_Fort[ m_NVARS*2*m_M*i2+m_NVARS*i1+v ] = ( 
				m_Dir == "X" ) ? m_QStencil[ i2 ][ i1 ][ v ] : 
				m_QStencil[ i1 ][ i2 ][ v ] ; 
			}
		}
	}
	
	// Perform the WENO reconstruction in Fortran (Titarev code)
	
	switch( m_M ) 
	{
		case 2 : 
		{
			std::cerr<< "No Fortran implementation for M = 2 "<< endl ; 
			std::_Exit(EXIT_FAILURE) ;
			break ; 
		}
		case 3 : 
		{
			if( m_Dir == "X" )
			{
				WENOX_3( m_QSten_Fort, & m_Dh1, & m_Dh2, m_QLW_Fort, 
				         m_QRW_Fort) ; 
			}
			if( m_Dir == "Y" )
			{
				WENOY_3( m_QSten_Fort, & m_Dh2, & m_Dh1, m_QLW_Fort, 
				         m_QRW_Fort) ; 
			}
			break ; 
		}
		case 4 :
		{
			if( m_Dir == "X" )
				WENOX_4( m_QSten_Fort, & m_Dh1, & m_Dh2, m_QLW_Fort, 
				         m_QRW_Fort) ; 
			if( m_Dir == "Y" )
				WENOY_4( m_QSten_Fort, & m_Dh2, & m_Dh1, m_QLW_Fort, 
						 m_QRW_Fort) ; 
			break ;  
		}
		default :
		{
			std::cerr<< "No Fortran implementation for M = 5 "<< endl ; 
			std::_Exit(EXIT_FAILURE) ;
			break ; 
		} 
		
	}
	
	// Transform the results into the matrix 	
	
	int Cmax = m_MaxDer*(m_MaxDer+1)/2 ;
	
	for( int c = 0 ; c < Cmax ; c++ )
	{
		for( int p = 0 ; p < m_NPS ; p++ )
		{
			for( int v = 0 ; v < m_NVARS ; v++ )
			{
				m_QL_Fin[ c ][ p ][ v ] = 
				m_QLW_Fort[ Cmax*m_NPS*v+Cmax*p+c ] ;
				 
				m_QR_Fin[ c ][ p ][ v ] = 
				m_QRW_Fort[ Cmax*m_NPS*v+Cmax*p+c ] ;
			}
		}
	}
		
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::set_1DStencils( int i2, int v ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Extract the stencil for the 1st sweep of the WENO   */
	/*            reconstruction.                                     */
	/*                                                                */
	/* Input    : i2,  index in the dimension normal to the sweep ;   */   
	/*            v,   v-th WENO variable (conserved, chars, pos).    */
	/*                                                                */
	/* Output   : m_StencilL &                                        */
	/*            m_StencilR ,  members of the class. The stencils    */
	/*                          for the 1st sweep to compute the flux */
	/*                          the left and right boundaries.        */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::set_1DStencils()",
    set1DStencils); 
    
    
	if( m_Dir == "X" )
	{
		int iF = m_sizeX*m_sizeY*v+m_sizeX*i2 ; 
		memcpy(&m_StencilL[0],&m_VStencil[iF],m_sizeY*sizeof(double));
		memcpy(&m_StencilR[0],&m_VStencil[iF+1],m_sizeY*sizeof(double));
	}
	
	if( m_Dir == "Y" )
	{
		int iF = m_sizeX*m_sizeY*v+m_sizeY*i2 ; 
		memcpy(&m_StencilL[0],&m_VStencil[iF],m_sizeX*sizeof(double));
		memcpy(&m_StencilR[0],&m_VStencil[iF+1],m_sizeX*sizeof(double));
	}	
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::set_2DStencils( int v, int der ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Extract the stencil for the 2nd sweep of the WENO   */
	/*            reconstruction.                                     */
	/*                                                                */
	/* Input    : v,    v-th WENO variable (conserved, chars, pos) ;  */
	/*            der,  der-th spatial derivative.      	          */
	/*                                                                */
	/* Output   : m_StencilL &                                        */
	/*            m_StencilR ,  members of the class. The stencils    */
	/*                          for the 2nd sweep to compute the flux */
	/*                          the left and right boundaries.        */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::set_2DStencils()",
    set2DStencils); 
        
	m_i = m_MaxDer*m_sizeS*v+m_sizeS*der ; 
	memcpy(&m_StencilL[0],&m_VLFirstSweep[m_i],(2*m_M-1)*sizeof(double));
	memcpy(&m_StencilR[0],&m_VRFirstSweep[m_i],(2*m_M-1)*sizeof(double));			
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::Q2WENVar( int i2 ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Transform the original stencil in terms of the WENO */
	/*            variables.                                          */
	/*                                                                */
	/* Input    : i2,  index in the dimension normal to the sweep ;   */  
	/*                                                                */
	/* Output   : m_VStencil, members of the class; stencil in terms  */
	/*                        of the transformed variables.           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::Q2WENVar()",Q2WENVar) ;     
    			   	
	int WENOVAR = (m_IsNeg) ? 3 : m_WENVAR ; 
	
	for( int i1 = 0 ; i1 < 2*m_M ; i1++ )
	{
		m_Q = ( m_Dir == "X" ) ? m_QStencil[ i2 ][ i1 ]
							   : m_QStencil[ i1 ][ i2 ] ; 
		
		switch( WENOVAR )
		{
			case 0 :
			{
				m_V = m_Q ; 
				break ; 
			}
			case 1 :
			{
				CONS2CHAR( m_Q, m_L_EIG, m_V ) ;
				break ; 
			}
			case 2 :
			{
				std::cerr << "To implement " << endl ; 
				std::_Exit(EXIT_FAILURE) ;
				break ; 
			}
			case 3 : 
			{
				m_V = Q2LOG( m_Q ) ;
				break ; 
			}
			default:
			{
				amrex::Abort("WENO.CPP::Q2WENVar WENOVAR not found. Aborted");
				break;
			}
		}

		
		m_i = 2*m_M*i2+i1 ;
		
		for( int v = 0 ; v < m_NVARS ; v++ )
		{					
			m_VStencil[m_i+m_sizeX*m_sizeY*v] = m_V[ v ] ; 			
		}		
	}
		
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENVar2Q( ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Transform back to conserved variables.              */
	/*                                                                */
	/* Output   : m_QL_Fin &                                          */
	/*            m_QR_Fin ,  members of the class. The output of the */
	/*                        WENO econstruction at the left and      */
	/*                        right boundaries.                       */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENVar2Q()",WENVar2Q); 
    
    // Transform back to conserved variables
    				   	
	int WENOVAR = (m_IsNeg) ? 3 : m_WENVAR ; 
	int Cmax = (m_MaxDer+1)*m_MaxDer/2 ;
		
	for( int p = 0 ; p < m_NPS ; p++ )
	{		
		switch( WENOVAR )
		{
			case 0 :
			{
				for( int c = 0 ; c < Cmax ; c++ )
				{
					m_i = m_NPS*m_NVARS*c+m_NVARS*p ; 					
					memcpy(&m_QL_Fin[ c ][ p ][ 0 ],&m_VL_Fin[m_i],
					m_NVARS*sizeof(double));
					memcpy(&m_QR_Fin[ c ][ p ][ 0 ],&m_VR_Fin[m_i],
					m_NVARS*sizeof(double)); 
				}
				break ; 
			}
			case 1 :
			{
				for( int c = 0 ; c < Cmax ; c++ )
				{
					m_i = m_NPS*m_NVARS*c+m_NVARS*p ;
					memcpy(&m_V[ 0 ],&m_VL_Fin[m_i],m_NVARS*
					sizeof(double)) ;
					CHAR2CONS( m_V, m_R_EIG, m_QL_Fin[ c ][ p ] ) ;
					memcpy(&m_V[ 0 ],&m_VR_Fin[m_i],m_NVARS*
					sizeof(double)) ; 
					CHAR2CONS(m_V, m_R_EIG, m_QR_Fin[ c ][ p ] ) ;
				}
				break ;
			}
			case 2 :
			{
				std::cerr << "To implement " << endl ; 
				std::_Exit(EXIT_FAILURE) ;
				break ; 
			}
			case 3 :
			{													
				for( int c = 0 ; c < Cmax ; c++ )
				{	
					m_i = m_NPS*m_NVARS*c+m_NVARS*p ; 					
					memcpy(&m_DVL[ c ][ 0 ],&m_VL_Fin[m_i],m_NVARS*
					sizeof(double));
					memcpy(&m_DVR[ c ][ 0 ],&m_VR_Fin[m_i],m_NVARS*
					sizeof(double));					
				}
				for( int c = 0 ; c < Cmax ; c++ )
				{
					m_QL_Fin[ c ][ p ] = LOG2Q( m_DVL, c ) ;
					m_QR_Fin[ c ][ p ] = LOG2Q( m_DVR, c ) ; 
				}					
				break ;				
			}
			default:
			{
				amrex::Abort("WENO.CPP::WENVar2Q WENOVAR not found. Aborted");
				break;
			}
		}		
	}
	
		
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO1( int i2, int v ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Perform the First Sweep of the WENO reconstruction. */
	/*                                                                */
	/* Input    : i2,  index in the dimension normal to the sweep ;   */                                       
	/*            v,   the v-th variable.                             */
	/*                                                                */
	/* Output   : m_VLFirstSweep &                                    */
	/*            m_VRFirstSweep ,  members of the class; the WENO    */
	/*                              polynomial along with its deriva- */
	/*                              tives at left and right of the    */
	/*                              cell boundary.                    */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO1()",WENO1); 
    
    
	/* LEFT SIDE WENO POLYNOMIAL */
	
	m_S = m_SR ; 
	m_D = m_DR ;
		
	this->WENO_ALPHA( m_StencilL ) ;			
	this->WENO_P( m_StencilL, m_Dh1 ) ;
	
	m_i = m_sizeS*m_MaxDer*v+i2 ; 
	
	for( int m = 0 ; m < m_MaxDer ; m++ )
	{
		m_VLFirstSweep[ m_i+m_sizeS*m ] = m_PW[ m ] ; 
	}
	
	/* RIGHT SIDE WENO POLYNOMIAL */
	
	m_S = m_SL ; 
	m_D = m_DL ;
		
	this->WENO_ALPHA( m_StencilR ) ;		
	this->WENO_P( m_StencilR, m_Dh1 ) ;
	
	for( int m = 0 ; m < m_MaxDer ; m++ )
	{
		m_VRFirstSweep[ m_i+m_sizeS*m] = m_PW[ m ] ;
	}
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO2( int v, int der ){	
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Perform the Second Sweep of the WENO reconstruction.*/
	/*                                                                */
	/* Input    : STEN,  stencil for the reconstruction ;             */
	/*            LOR,   refer to reconstruction on left or right     */
	/*                   boundary ;                                   */
	/*            v,     the v-th variable ;                          */
	/*            der,   the der-th spatial derivative.               */
	/*                                                                */
	/* Output   : m_QL2/m_QR2, member of the class; the reconstructed */
	/*                         polynomial at all GL space integration */
	/*                         points and its derivatives up to M2.   */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO2()",WENO2); 
    
    // Second Sweep in the direction normal to the boundary 
    
	for( int p = 0 ; p < m_NPS ; p++ )
	{				
		/* SELECT THE S & D MATRICES */
		
		switch( p )
		{
			case 0 :
			{
				m_S = m_S1 ;
				m_D = m_D1 ;
				break ;  
			}
			case 1 :
			{
				m_S = m_S2 ;
				m_D = m_D2 ;
				break ;  
			}
			case 2 :
			{
				m_S = m_S3 ;
				m_D = m_D3 ;
				break ;   
			}
			case 3 :
			{
				m_S = m_S4 ;
				m_D = m_D4 ;
				break ;   
			}
			default:
			{
				amrex::Abort("WENO.CPP::WENO2 case p>3 not implemented/supported. Aborted");
				break;
			}
		}
		
		/* COMPUTE THE WEIGHTS & POLYNOMIAL */
	    
		WENO_ALPHA( m_StencilL ) ;			
		WENO_P( m_StencilL, m_Dh2 ) ;

		m_PL = m_PW ; 
				
		WENO_ALPHA( m_StencilR ) ;			
		WENO_P( m_StencilR, m_Dh2 ) ;
		
		m_PR = m_PW ;
		
		/* OUTPUT OF SECOND SWEEP */
		
		for( int m = 0 ; m < m_M2 ; m++ )
		{
			m_der_incre = ( m_Dir == "X" ) ? m : der ;
			m_der_index = (der + m)*(der + m + 1)/2 + m_der_incre ;
			
			m_i = m_NPS*m_NVARS*m_der_index+m_NVARS*p+v ; 
			
			m_VL_Fin[ m_i ] = m_PL[ m ] ; 
			m_VR_Fin[ m_i ] = m_PR[ m ] ; 		
		}
	}	
	
}


/* ------------------------------------------------------------------ */


void WENO_RECONSRUCTION::WENO_P( VECT_D const & q_STEN, double Dh ){
						   	
    /* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Construct the interpolation polynomials before the  */
	/*            weighting procedure.                                */
	/*                                                                */
	/* Input    : q_STEN, the stencil vector ;                        */
	/*            Dh,     mesh grid spacing.                          */
	/*                                                                */
	/* Output   : PW,  Member of the class; the weighted polynomial   */
	/*                 and its derivatives.                           */
    /*                                                                */
    /* -------------------------------------------------------------- */
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO_P()",WENO_P); 
    
	switch( m_M )
	{
		case 2 : 
		{			
			m_CQ1[ 0 ] = m_CW[ 0 ]*q_STEN[ 0 ] +
			             m_CW[ 1 ]*q_STEN[ 1 ] ;
			m_CQ1[ 1 ] = m_CW[ 2 ]*q_STEN[ 0 ] +
			             m_CW[ 3 ]*q_STEN[ 1 ] ;
			
			m_CQ2[ 0 ] = m_CW[ 4 ]*q_STEN[ 1 ] +
			             m_CW[ 5 ]*q_STEN[ 2 ] ;
			m_CQ2[ 1 ] = m_CW[ 6 ]*q_STEN[ 1 ] +
			             m_CW[ 7 ]*q_STEN[ 2 ] ;
			
			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] ) ;
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] ) ;
			
			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] ;
			             
			if( m_M2 >= 2 ){
				
				m_h = 1.0/Dh ; 
			
				m_P[ 2 ] = m_h*( m_S[ 2 ]*m_CQ1[ 0 ] + 
							     m_S[ 3 ]*m_CQ1[ 1 ] ) ; // rd609 6 August 2025 : index m_S were 3 and 4
				m_P[ 3 ] = m_h*( m_S[ 2 ]*m_CQ2[ 0 ] + 
								 m_S[ 3 ]*m_CQ2[ 1 ] ) ;
                
                m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 2 ] + 
			                m_ALPHA[ 1 ]*m_P[ 3 ] ;	
			
			}			
			
			break ;			
		}
		
		case 3 :
		{		
			m_CQ1[ 0 ] = m_CW[ 0 ]*q_STEN[ 0 ] +
			             m_CW[ 1 ]*q_STEN[ 1 ] + 
			             m_CW[ 2 ]*q_STEN[ 2 ] ;
			m_CQ1[ 1 ] = m_CW[ 3 ]*q_STEN[ 0 ] +
			             m_CW[ 4 ]*q_STEN[ 1 ] +
			             m_CW[ 5 ]*q_STEN[ 2 ] ;
			m_CQ1[ 2 ] = m_CW[ 6 ]*q_STEN[ 0 ] +
			             m_CW[ 7 ]*q_STEN[ 1 ] +
			             m_CW[ 8 ]*q_STEN[ 2 ] ;
			           
			m_CQ2[ 0 ] = m_CW[  9 ]*q_STEN[ 1 ] +
			             m_CW[ 10 ]*q_STEN[ 2 ] + 
			             m_CW[ 11 ]*q_STEN[ 3 ] ;
			m_CQ2[ 1 ] = m_CW[ 12 ]*q_STEN[ 1 ] +
			             m_CW[ 13 ]*q_STEN[ 2 ] +
			             m_CW[ 14 ]*q_STEN[ 3 ] ;
			m_CQ2[ 2 ] = m_CW[ 15 ]*q_STEN[ 1 ] +
			             m_CW[ 16 ]*q_STEN[ 2 ] +
			             m_CW[ 17 ]*q_STEN[ 3 ] ;
			           
			m_CQ3[ 0 ] = m_CW[ 18 ]*q_STEN[ 2 ] +
			             m_CW[ 19 ]*q_STEN[ 3 ] + 
			             m_CW[ 20 ]*q_STEN[ 4 ] ;
			m_CQ3[ 1 ] = m_CW[ 21 ]*q_STEN[ 2 ] +
			             m_CW[ 22 ]*q_STEN[ 3 ] +
			             m_CW[ 23 ]*q_STEN[ 4 ] ;
			m_CQ3[ 2 ] = m_CW[ 24 ]*q_STEN[ 2 ] +
			             m_CW[ 25 ]*q_STEN[ 3 ] +
			             m_CW[ 26 ]*q_STEN[ 4 ] ;
			

			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] +
			               m_S[ 2 ]*m_CQ1[ 2 ] ) ;
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] +
			               m_S[ 2 ]*m_CQ2[ 2 ] ) ;
			m_P[ 2 ] = 1*( m_S[ 0 ]*m_CQ3[ 0 ] + 
			               m_S[ 1 ]*m_CQ3[ 1 ] +
			               m_S[ 2 ]*m_CQ3[ 2 ] ) ;
			
			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] +
			            m_ALPHA[ 2 ]*m_P[ 2 ] ;
			                  
			if( m_M2 >= 2 )
			{				
				m_h = 1.0/Dh ;
				 
				m_P[ 3 ] = m_h*( m_S[ 3 ]*m_CQ1[ 0 ] + 
								 m_S[ 4 ]*m_CQ1[ 1 ] +
								 m_S[ 5 ]*m_CQ1[ 2 ] ) ;
				m_P[ 4 ] = m_h*( m_S[ 3 ]*m_CQ2[ 0 ] + 
								 m_S[ 4 ]*m_CQ2[ 1 ] +
								 m_S[ 5 ]*m_CQ2[ 2 ] ) ;	
				m_P[ 5 ] = m_h*( m_S[ 3 ]*m_CQ3[ 0 ] + 
								 m_S[ 4 ]*m_CQ3[ 1 ] +
								 m_S[ 5 ]*m_CQ3[ 2 ] ) ;	
									   
			    m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 3 ] + 
			                m_ALPHA[ 1 ]*m_P[ 4 ] +
			                m_ALPHA[ 2 ]*m_P[ 5 ] ;
			}
			                       
			if( m_M2 >= 3 )
			{                  
				m_h /= Dh ;
				
				m_P[ 6 ] = m_h*( m_S[ 6 ]*m_CQ1[ 0 ] + 
								 m_S[ 7 ]*m_CQ1[ 1 ] +
								 m_S[ 8 ]*m_CQ1[ 2 ] ) ;
				m_P[ 7 ] = m_h*( m_S[ 6 ]*m_CQ2[ 0 ] + 
								 m_S[ 7 ]*m_CQ2[ 1 ] +
								 m_S[ 8 ]*m_CQ2[ 2 ] ) ;	
				m_P[ 8 ] = m_h*( m_S[ 6 ]*m_CQ3[ 0 ] + 
								 m_S[ 7 ]*m_CQ3[ 1 ] +
								 m_S[ 8 ]*m_CQ3[ 2 ] ) ;
										  
			    m_PW[ 2 ] = m_ALPHA[ 0 ]*m_P[ 6 ] + 
			                m_ALPHA[ 1 ]*m_P[ 7 ] +
			                m_ALPHA[ 2 ]*m_P[ 8 ] ;			                          
			}	
						
			break ; 			
		}
		
		case 4 : 
		{
			m_CQ1[ 0 ] = m_CW[ 0 ]*q_STEN[ 0 ] +
			             m_CW[ 1 ]*q_STEN[ 1 ] + 
			             m_CW[ 2 ]*q_STEN[ 2 ] +
			             m_CW[ 3 ]*q_STEN[ 3 ] ;			           
			m_CQ1[ 1 ] = m_CW[ 4 ]*q_STEN[ 0 ] +
			             m_CW[ 5 ]*q_STEN[ 1 ] + 
			             m_CW[ 6 ]*q_STEN[ 2 ] +
			             m_CW[ 7 ]*q_STEN[ 3 ] ;			           
			m_CQ1[ 2 ] = m_CW[ 8 ]*q_STEN[ 0 ] +
			             m_CW[ 9 ]*q_STEN[ 1 ] + 
			             m_CW[ 10 ]*q_STEN[ 2 ] +
			             m_CW[ 11 ]*q_STEN[ 3 ] ;			
			m_CQ1[ 3 ] = m_CW[ 12 ]*q_STEN[ 0 ] +
			             m_CW[ 13 ]*q_STEN[ 1 ] + 
			             m_CW[ 14 ]*q_STEN[ 2 ] +
			             m_CW[ 15 ]*q_STEN[ 3 ] ;
			           
			m_CQ2[ 0 ] = m_CW[ 16 ]*q_STEN[ 1 ] +
			             m_CW[ 17 ]*q_STEN[ 2 ] + 
			             m_CW[ 18 ]*q_STEN[ 3 ] +
			             m_CW[ 19 ]*q_STEN[ 4 ] ;			           
			m_CQ2[ 1 ] = m_CW[ 20 ]*q_STEN[ 1 ] +
			             m_CW[ 21 ]*q_STEN[ 2 ] + 
			             m_CW[ 22 ]*q_STEN[ 3 ] +
			             m_CW[ 23 ]*q_STEN[ 4 ] ;			           
			m_CQ2[ 2 ] = m_CW[ 24 ]*q_STEN[ 1 ] +
			             m_CW[ 25 ]*q_STEN[ 2 ] + 
			             m_CW[ 26 ]*q_STEN[ 3 ] +
			             m_CW[ 27 ]*q_STEN[ 4 ] ;			
			m_CQ2[ 3 ] = m_CW[ 28 ]*q_STEN[ 1 ] +
			             m_CW[ 29 ]*q_STEN[ 2 ] + 
			             m_CW[ 30 ]*q_STEN[ 3 ] +
			             m_CW[ 31 ]*q_STEN[ 4 ] ;
			           
			m_CQ3[ 0 ] = m_CW[ 32 ]*q_STEN[ 2 ] +
			             m_CW[ 33 ]*q_STEN[ 3 ] + 
			             m_CW[ 34 ]*q_STEN[ 4 ] +
			             m_CW[ 35 ]*q_STEN[ 5 ] ;			           
			m_CQ3[ 1 ] = m_CW[ 36 ]*q_STEN[ 2 ] +
			             m_CW[ 37 ]*q_STEN[ 3 ] + 
			             m_CW[ 38 ]*q_STEN[ 4 ] +
			             m_CW[ 39 ]*q_STEN[ 5 ] ;			           
			m_CQ3[ 2 ] = m_CW[ 40 ]*q_STEN[ 2 ] +
			             m_CW[ 41 ]*q_STEN[ 3 ] + 
			             m_CW[ 42 ]*q_STEN[ 4 ] +
			             m_CW[ 43 ]*q_STEN[ 5 ] ;			
			m_CQ3[ 3 ] = m_CW[ 44 ]*q_STEN[ 2 ] +
			             m_CW[ 45 ]*q_STEN[ 3 ] + 
			             m_CW[ 46 ]*q_STEN[ 4 ] +
			             m_CW[ 47 ]*q_STEN[ 5 ] ;
			           
			m_CQ4[ 0 ] = m_CW[ 48 ]*q_STEN[ 3 ] +
			             m_CW[ 49 ]*q_STEN[ 4 ] + 
			             m_CW[ 50 ]*q_STEN[ 5 ] +
			             m_CW[ 51 ]*q_STEN[ 6 ] ;			           
			m_CQ4[ 1 ] = m_CW[ 52 ]*q_STEN[ 3 ] +
			             m_CW[ 53 ]*q_STEN[ 4 ] + 
			             m_CW[ 54 ]*q_STEN[ 5 ] +
			             m_CW[ 55 ]*q_STEN[ 6 ] ;			           
			m_CQ4[ 2 ] = m_CW[ 56 ]*q_STEN[ 3 ] +
			             m_CW[ 57 ]*q_STEN[ 4 ] + 
			             m_CW[ 58 ]*q_STEN[ 5 ] +
			             m_CW[ 59 ]*q_STEN[ 6 ] ;			
			m_CQ4[ 3 ] = m_CW[ 60 ]*q_STEN[ 3 ] +
			             m_CW[ 61 ]*q_STEN[ 4 ] + 
			             m_CW[ 62 ]*q_STEN[ 5 ] +
			             m_CW[ 63 ]*q_STEN[ 6 ] ;
			         			

			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] +
						   m_S[ 2 ]*m_CQ1[ 2 ] +
			               m_S[ 3 ]*m_CQ1[ 3 ] ) ;			                  
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] +
			               m_S[ 2 ]*m_CQ2[ 2 ] +
			               m_S[ 3 ]*m_CQ2[ 3 ] ) ;			
			m_P[ 2 ] = 1*( m_S[ 0 ]*m_CQ3[ 0 ] + 
			               m_S[ 1 ]*m_CQ3[ 1 ] +
			               m_S[ 2 ]*m_CQ3[ 2 ] +
			               m_S[ 3 ]*m_CQ3[ 3 ] ) ;			                  
			m_P[ 3 ] = 1*( m_S[ 0 ]*m_CQ4[ 0 ] + 
			               m_S[ 1 ]*m_CQ4[ 1 ] +
			               m_S[ 2 ]*m_CQ4[ 2 ] +
			               m_S[ 3 ]*m_CQ4[ 3 ] ) ;
			
			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] +
			            m_ALPHA[ 2 ]*m_P[ 2 ] +
			            m_ALPHA[ 3 ]*m_P[ 3 ] ;	
			                  
			if( m_M2 >= 2 )
			{
				m_h = 1.0/Dh ;
				
				m_P[ 4 ] = m_h*( m_S[ 4 ]*m_CQ1[ 0 ] + 
							     m_S[ 5 ]*m_CQ1[ 1 ] +
								 m_S[ 6 ]*m_CQ1[ 2 ] +
								 m_S[ 7 ]*m_CQ1[ 3 ] ) ;			                       
				m_P[ 5 ] = m_h*( m_S[ 4 ]*m_CQ2[ 0 ] + 
								 m_S[ 5 ]*m_CQ2[ 1 ] +
								 m_S[ 6 ]*m_CQ2[ 2 ] +
								 m_S[ 7 ]*m_CQ2[ 3 ] ) ;			                       
				m_P[ 6 ] = m_h*( m_S[ 4 ]*m_CQ3[ 0 ] + 
								 m_S[ 5 ]*m_CQ3[ 1 ] +
								 m_S[ 6 ]*m_CQ3[ 2 ] +
								 m_S[ 7 ]*m_CQ3[ 3 ] ) ;			
				m_P[ 7 ] = m_h*( m_S[ 4 ]*m_CQ4[ 0 ] + 
								 m_S[ 5 ]*m_CQ4[ 1 ] +
								 m_S[ 6 ]*m_CQ4[ 2 ] +
								 m_S[ 7 ]*m_CQ4[ 3 ] ) ; 
									   
				m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 4 ] + 
			                m_ALPHA[ 1 ]*m_P[ 5 ] +
			                m_ALPHA[ 2 ]*m_P[ 6 ] +
			                m_ALPHA[ 3 ]*m_P[ 7 ] ;
			}
			
			if( m_M2 >= 3 )
			{       
				m_h /= Dh ;
				             
				m_P[ 8 ] = m_h*( m_S[ 8 ]*m_CQ1[ 0 ] + 
								 m_S[ 9 ]*m_CQ1[ 1 ] +
								 m_S[ 10 ]*m_CQ1[ 2 ] +
								 m_S[ 11 ]*m_CQ1[ 3 ] ) ;
				m_P[ 9 ] = m_h*( m_S[ 8 ]*m_CQ2[ 0 ] + 
								 m_S[ 9 ]*m_CQ2[ 1 ] +
								 m_S[ 10 ]*m_CQ2[ 2 ] +
								 m_S[ 11 ]*m_CQ2[ 3 ] ) ;
				m_P[ 10 ] = m_h*( m_S[ 8 ]*m_CQ3[ 0 ] + 
								  m_S[ 9 ]*m_CQ3[ 1 ] +
								  m_S[ 10 ]*m_CQ3[ 2 ] +
								  m_S[ 11 ]*m_CQ3[ 3 ] ) ;
				m_P[ 11 ] = m_h*( m_S[ 8 ]*m_CQ4[ 0 ] + 
								  m_S[ 9 ]*m_CQ4[ 1 ] +
								  m_S[ 10 ]*m_CQ4[ 2 ] +
								  m_S[ 11 ]*m_CQ4[ 3 ] ) ;
										  
				m_PW[ 2 ] = m_ALPHA[ 0 ]*m_P[ 8 ] + 
			                m_ALPHA[ 1 ]*m_P[ 9 ] +
			                m_ALPHA[ 2 ]*m_P[ 10 ] +
			                m_ALPHA[ 3 ]*m_P[ 11 ] ;	
			}
			
			if( m_M2 >= 4 )
			{
				m_h /= Dh ; 
							
				m_P[ 12 ] = m_h*( m_S[ 12 ]*m_CQ1[ 0 ] + 
								  m_S[ 13 ]*m_CQ1[ 1 ] +
								  m_S[ 14 ]*m_CQ1[ 2 ] +
								  m_S[ 15 ]*m_CQ1[ 3 ] ) ;
				m_P[ 13 ] = m_h*( m_S[ 12 ]*m_CQ2[ 0 ] + 
								  m_S[ 13 ]*m_CQ2[ 1 ] +
								  m_S[ 14 ]*m_CQ2[ 2 ] +
								  m_S[ 15 ]*m_CQ2[ 3 ] ) ;
				m_P[ 14 ] = m_h*( m_S[ 12 ]*m_CQ3[ 0 ] + 
								  m_S[ 13 ]*m_CQ3[ 1 ] +
								  m_S[ 14 ]*m_CQ3[ 2 ] +
								  m_S[ 15 ]*m_CQ3[ 3 ] ) ;
				m_P[ 15 ] = m_h*( m_S[ 12 ]*m_CQ4[ 0 ] + 
								  m_S[ 13 ]*m_CQ4[ 1 ] +
								  m_S[ 14 ]*m_CQ4[ 2 ] +
								  m_S[ 15 ]*m_CQ4[ 3 ] ) ;
											 
				m_PW[ 3 ] = m_ALPHA[ 0 ]*m_P[ 12 ] + 
			                m_ALPHA[ 1 ]*m_P[ 13 ] +
			                m_ALPHA[ 2 ]*m_P[ 14 ] +
			                m_ALPHA[ 3 ]*m_P[ 15 ] ;	
			}
						
			break ;			
		}
		case 5 : 
		{					
			m_CQ1[ 0 ] =  m_CW[ 0 ]*q_STEN[ 0 ] +
			              m_CW[ 1 ]*q_STEN[ 1 ] + 
			              m_CW[ 2 ]*q_STEN[ 2 ] +
			              m_CW[ 3 ]*q_STEN[ 3 ] +
						  m_CW[ 4 ]*q_STEN[ 4 ];			           
			m_CQ1[ 1 ] =  m_CW[ 5 ]*q_STEN[ 0 ] +
			              m_CW[ 6 ]*q_STEN[ 1 ] + 
			              m_CW[ 7 ]*q_STEN[ 2 ] +
			              m_CW[ 8 ]*q_STEN[ 3 ] +
						  m_CW[ 9 ]*q_STEN[ 4 ];
			m_CQ1[ 2 ] = m_CW[ 10 ]*q_STEN[ 0 ] +
			             m_CW[ 11 ]*q_STEN[ 1 ] + 
			             m_CW[ 12 ]*q_STEN[ 2 ] +
			             m_CW[ 13 ]*q_STEN[ 3 ] +
						 m_CW[ 14 ]*q_STEN[ 4 ];			
			m_CQ1[ 3 ] = m_CW[ 15 ]*q_STEN[ 0 ] +
			             m_CW[ 16 ]*q_STEN[ 1 ] + 
			             m_CW[ 17 ]*q_STEN[ 2 ] +
			             m_CW[ 18 ]*q_STEN[ 3 ] +
						 m_CW[ 19 ]*q_STEN[ 4 ];			
			m_CQ1[ 4 ] = m_CW[ 20 ]*q_STEN[ 0 ] +
			             m_CW[ 21 ]*q_STEN[ 1 ] + 
			             m_CW[ 22 ]*q_STEN[ 2 ] +
			             m_CW[ 23 ]*q_STEN[ 3 ] +
						 m_CW[ 24 ]*q_STEN[ 4 ];
			           
			m_CQ2[ 0 ] = m_CW[ 25 ]*q_STEN[ 1 ] +
			             m_CW[ 26 ]*q_STEN[ 2 ] + 
			             m_CW[ 27 ]*q_STEN[ 3 ] +
			             m_CW[ 28 ]*q_STEN[ 4 ] +
						 m_CW[ 29 ]*q_STEN[ 5 ];		           
			m_CQ2[ 1 ] = m_CW[ 30 ]*q_STEN[ 1 ] +
			             m_CW[ 31 ]*q_STEN[ 2 ] + 
			             m_CW[ 32 ]*q_STEN[ 3 ] +
			             m_CW[ 33 ]*q_STEN[ 4 ] +
						 m_CW[ 34 ]*q_STEN[ 5 ];			           
			m_CQ2[ 2 ] = m_CW[ 35 ]*q_STEN[ 1 ] +
			             m_CW[ 36 ]*q_STEN[ 2 ] + 
			             m_CW[ 37 ]*q_STEN[ 3 ] +
			             m_CW[ 38 ]*q_STEN[ 4 ] +
						 m_CW[ 39 ]*q_STEN[ 5 ];			
			m_CQ2[ 3 ] = m_CW[ 40 ]*q_STEN[ 1 ] +
			             m_CW[ 41 ]*q_STEN[ 2 ] + 
			             m_CW[ 42 ]*q_STEN[ 3 ] +
			             m_CW[ 43 ]*q_STEN[ 4 ] +
						 m_CW[ 44 ]*q_STEN[ 5 ];
			m_CQ2[ 4 ] = m_CW[ 45 ]*q_STEN[ 1 ] +
			             m_CW[ 46 ]*q_STEN[ 2 ] + 
			             m_CW[ 47 ]*q_STEN[ 3 ] +
			             m_CW[ 48 ]*q_STEN[ 4 ] +
						 m_CW[ 49 ]*q_STEN[ 5 ];
			           
			m_CQ3[ 0 ] = m_CW[ 50 ]*q_STEN[ 2 ] +
			             m_CW[ 51 ]*q_STEN[ 3 ] + 
			             m_CW[ 52 ]*q_STEN[ 4 ] +
			             m_CW[ 53 ]*q_STEN[ 5 ] +
						 m_CW[ 54 ]*q_STEN[ 6 ];
			m_CQ3[ 1 ] = m_CW[ 55 ]*q_STEN[ 2 ] +
			             m_CW[ 56 ]*q_STEN[ 3 ] + 
			             m_CW[ 57 ]*q_STEN[ 4 ] +
			             m_CW[ 58 ]*q_STEN[ 5 ] +
						 m_CW[ 59 ]*q_STEN[ 6 ];			           
			m_CQ3[ 2 ] = m_CW[ 60 ]*q_STEN[ 2 ] +
			             m_CW[ 61 ]*q_STEN[ 3 ] + 
			             m_CW[ 62 ]*q_STEN[ 4 ] +
			             m_CW[ 63 ]*q_STEN[ 5 ] +
						 m_CW[ 64 ]*q_STEN[ 6 ];			
			m_CQ3[ 3 ] = m_CW[ 65 ]*q_STEN[ 2 ] +
			             m_CW[ 66 ]*q_STEN[ 3 ] + 
			             m_CW[ 67 ]*q_STEN[ 4 ] +
			             m_CW[ 68 ]*q_STEN[ 5 ] +
						 m_CW[ 69 ]*q_STEN[ 6 ];
			m_CQ3[ 4 ] = m_CW[ 70 ]*q_STEN[ 2 ] +
			             m_CW[ 71 ]*q_STEN[ 3 ] + 
			             m_CW[ 72 ]*q_STEN[ 4 ] +
			             m_CW[ 73 ]*q_STEN[ 5 ] +
						 m_CW[ 74 ]*q_STEN[ 6 ];
			           
			m_CQ4[ 0 ] = m_CW[ 75 ]*q_STEN[ 3 ] +
			             m_CW[ 76 ]*q_STEN[ 4 ] + 
			             m_CW[ 77 ]*q_STEN[ 5 ] +
			             m_CW[ 78 ]*q_STEN[ 6 ] +
						 m_CW[ 79 ]*q_STEN[ 7 ];			           
			m_CQ4[ 1 ] = m_CW[ 80 ]*q_STEN[ 3 ] +
			             m_CW[ 81 ]*q_STEN[ 4 ] + 
			             m_CW[ 82 ]*q_STEN[ 5 ] +
			             m_CW[ 83 ]*q_STEN[ 6 ] +
						 m_CW[ 84 ]*q_STEN[ 7 ];			           
			m_CQ4[ 2 ] = m_CW[ 85 ]*q_STEN[ 3 ] +
			             m_CW[ 86 ]*q_STEN[ 4 ] + 
			             m_CW[ 87 ]*q_STEN[ 5 ] +
			             m_CW[ 88 ]*q_STEN[ 6 ] +
						 m_CW[ 89 ]*q_STEN[ 7 ];			
			m_CQ4[ 3 ] = m_CW[ 90 ]*q_STEN[ 3 ] +
			             m_CW[ 91 ]*q_STEN[ 4 ] + 
			             m_CW[ 92 ]*q_STEN[ 5 ] +
			             m_CW[ 93 ]*q_STEN[ 6 ] +
						 m_CW[ 94 ]*q_STEN[ 7 ];
			m_CQ4[ 4 ] = m_CW[ 95 ]*q_STEN[ 3 ] +
			             m_CW[ 96 ]*q_STEN[ 4 ] + 
			             m_CW[ 97 ]*q_STEN[ 5 ] +
			             m_CW[ 98 ]*q_STEN[ 6 ] +
						 m_CW[ 99 ]*q_STEN[ 7 ];
			
			m_CQ5[ 0 ] = m_CW[ 100 ]*q_STEN[ 4 ] +
			             m_CW[ 101 ]*q_STEN[ 5 ] + 
			             m_CW[ 102 ]*q_STEN[ 6 ] +
			             m_CW[ 103 ]*q_STEN[ 7 ] +
						 m_CW[ 104 ]*q_STEN[ 8 ];			           
			m_CQ5[ 1 ] = m_CW[ 105 ]*q_STEN[ 4 ] +
			             m_CW[ 106 ]*q_STEN[ 5 ] + 
			             m_CW[ 107 ]*q_STEN[ 6 ] +
			             m_CW[ 108 ]*q_STEN[ 7 ] +
						 m_CW[ 109 ]*q_STEN[ 8 ];			           
			m_CQ5[ 2 ] = m_CW[ 110 ]*q_STEN[ 4 ] +
			             m_CW[ 111 ]*q_STEN[ 5 ] + 
			             m_CW[ 112 ]*q_STEN[ 6 ] +
			             m_CW[ 113 ]*q_STEN[ 7 ] +
						 m_CW[ 114 ]*q_STEN[ 8 ];			
			m_CQ5[ 3 ] = m_CW[ 115 ]*q_STEN[ 4 ] +
			             m_CW[ 116 ]*q_STEN[ 5 ] + 
			             m_CW[ 117 ]*q_STEN[ 6 ] +
			             m_CW[ 118 ]*q_STEN[ 7 ] +
						 m_CW[ 119 ]*q_STEN[ 8 ];
			m_CQ5[ 4 ] = m_CW[ 120 ]*q_STEN[ 4 ] +
			             m_CW[ 121 ]*q_STEN[ 5 ] + 
			             m_CW[ 122 ]*q_STEN[ 6 ] +
			             m_CW[ 123 ]*q_STEN[ 7 ] +
						 m_CW[ 124 ]*q_STEN[ 8 ];
						           
			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] +
			               m_S[ 2 ]*m_CQ1[ 2 ] +
			               m_S[ 3 ]*m_CQ1[ 3 ] +
			               m_S[ 4 ]*m_CQ1[ 4 ] ) ;			                  
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] +
			               m_S[ 2 ]*m_CQ2[ 2 ] +
			               m_S[ 3 ]*m_CQ2[ 3 ] +
			               m_S[ 4 ]*m_CQ2[ 4 ] ) ;			
			m_P[ 2 ] = 1*( m_S[ 0 ]*m_CQ3[ 0 ] + 
			               m_S[ 1 ]*m_CQ3[ 1 ] +
			               m_S[ 2 ]*m_CQ3[ 2 ] +
			               m_S[ 3 ]*m_CQ3[ 3 ] +
			               m_S[ 4 ]*m_CQ3[ 4 ] ) ;
			m_P[ 3 ] = 1*( m_S[ 0 ]*m_CQ4[ 0 ] + 
			               m_S[ 1 ]*m_CQ4[ 1 ] +
			               m_S[ 2 ]*m_CQ4[ 2 ] +
			               m_S[ 3 ]*m_CQ4[ 3 ] +
			               m_S[ 4 ]*m_CQ4[ 4 ] ) ;
			m_P[ 4 ] = 1*( m_S[ 0 ]*m_CQ5[ 0 ] + 
			               m_S[ 1 ]*m_CQ5[ 1 ] +
			               m_S[ 2 ]*m_CQ5[ 2 ] +
			               m_S[ 3 ]*m_CQ5[ 3 ] +
			               m_S[ 4 ]*m_CQ5[ 4 ] ) ;					   
			
			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] +
			            m_ALPHA[ 2 ]*m_P[ 2 ] +
			            m_ALPHA[ 3 ]*m_P[ 3 ] + 
			            m_ALPHA[ 4 ]*m_P[ 4 ] ;
			          
			if( m_M2 >= 2 )
			{	
				m_h = 1.0/Dh ;
				
				m_P[ 5 ] = m_h*( m_S[ 5 ]*m_CQ1[ 0 ] + 
								 m_S[ 6 ]*m_CQ1[ 1 ] +
								 m_S[ 7 ]*m_CQ1[ 2 ] +
								 m_S[ 8 ]*m_CQ1[ 3 ] +
								 m_S[ 9 ]*m_CQ1[ 4 ] ) ;			                  
				m_P[ 6 ] = m_h*( m_S[ 5 ]*m_CQ2[ 0 ] + 
								 m_S[ 6 ]*m_CQ2[ 1 ] +
								 m_S[ 7 ]*m_CQ2[ 2 ] +
								 m_S[ 8 ]*m_CQ2[ 3 ] +
								 m_S[ 9 ]*m_CQ2[ 4 ] ) ;			
				m_P[ 7 ] = m_h*( m_S[ 5 ]*m_CQ3[ 0 ] + 
								 m_S[ 6 ]*m_CQ3[ 1 ] +
								 m_S[ 7 ]*m_CQ3[ 2 ] +
								 m_S[ 8 ]*m_CQ3[ 3 ] +
								 m_S[ 9 ]*m_CQ3[ 4 ] ) ;
				m_P[ 8 ] = m_h*( m_S[ 5 ]*m_CQ4[ 0 ] + 
								 m_S[ 6 ]*m_CQ4[ 1 ] +
								 m_S[ 7 ]*m_CQ4[ 2 ] +
								 m_S[ 8 ]*m_CQ4[ 3 ] +
								 m_S[ 9 ]*m_CQ4[ 4 ] ) ;
				m_P[ 9 ] = m_h*( m_S[ 5 ]*m_CQ5[ 0 ] + 
								 m_S[ 6 ]*m_CQ5[ 1 ] +
								 m_S[ 7 ]*m_CQ5[ 2 ] +
								 m_S[ 8 ]*m_CQ5[ 3 ] +
								 m_S[ 9 ]*m_CQ5[ 4 ] ) ;			
				
				m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 5 ] + 
						    m_ALPHA[ 1 ]*m_P[ 6 ] +
						    m_ALPHA[ 2 ]*m_P[ 7 ] +
						    m_ALPHA[ 3 ]*m_P[ 8 ] + 
						    m_ALPHA[ 4 ]*m_P[ 9 ] ;	
			}
			
			if( m_M2 >= 3 )
			{	
				m_h /= Dh ;
				
				m_P[ 10 ] = m_h*( m_S[ 10 ]*m_CQ1[ 0 ] + 
								  m_S[ 11 ]*m_CQ1[ 1 ] +
								  m_S[ 12 ]*m_CQ1[ 2 ] +
								  m_S[ 13 ]*m_CQ1[ 3 ] +
								  m_S[ 14 ]*m_CQ1[ 4 ] ) ;			                  
				m_P[ 11 ] = m_h*( m_S[ 10 ]*m_CQ2[ 0 ] + 
								  m_S[ 11 ]*m_CQ2[ 1 ] +
								  m_S[ 12 ]*m_CQ2[ 2 ] +
								  m_S[ 13 ]*m_CQ2[ 3 ] +
								  m_S[ 14 ]*m_CQ2[ 4 ] ) ;			
				m_P[ 12 ] = m_h*( m_S[ 10 ]*m_CQ3[ 0 ] + 
								  m_S[ 11 ]*m_CQ3[ 1 ] +
								  m_S[ 12 ]*m_CQ3[ 2 ] +
								  m_S[ 13 ]*m_CQ3[ 3 ] +
								  m_S[ 14 ]*m_CQ3[ 4 ] ) ;
				m_P[ 13 ] = m_h*( m_S[ 10 ]*m_CQ4[ 0 ] + 
								  m_S[ 11 ]*m_CQ4[ 1 ] +
								  m_S[ 12 ]*m_CQ4[ 2 ] +
								  m_S[ 13 ]*m_CQ4[ 3 ] +
								  m_S[ 14 ]*m_CQ4[ 4 ] ) ;
				m_P[ 14 ] = m_h*( m_S[ 10 ]*m_CQ5[ 0 ] + 
								  m_S[ 11 ]*m_CQ5[ 1 ] +
								  m_S[ 12 ]*m_CQ5[ 2 ] +
								  m_S[ 13 ]*m_CQ5[ 3 ] +
								  m_S[ 14 ]*m_CQ5[ 4 ] ) ;			
				
				m_PW[ 2 ] = m_ALPHA[ 0 ]*m_P[ 10 ] + 
						    m_ALPHA[ 1 ]*m_P[ 11 ] +
						    m_ALPHA[ 2 ]*m_P[ 12 ] +
						    m_ALPHA[ 3 ]*m_P[ 13 ] + 
						    m_ALPHA[ 4 ]*m_P[ 14 ] ;
			}
			
			if( m_M2 >= 4 )
			{	
				m_h /= Dh ;
				
				m_P[ 15 ] = m_h*( m_S[ 15 ]*m_CQ1[ 0 ] + 
								  m_S[ 16 ]*m_CQ1[ 1 ] +
								  m_S[ 17 ]*m_CQ1[ 2 ] +
								  m_S[ 18 ]*m_CQ1[ 3 ] +
								  m_S[ 19 ]*m_CQ1[ 4 ] ) ;			                  
				m_P[ 16 ] = m_h*( m_S[ 15 ]*m_CQ2[ 0 ] + 
								  m_S[ 16 ]*m_CQ2[ 1 ] +
								  m_S[ 17 ]*m_CQ2[ 2 ] +
								  m_S[ 18 ]*m_CQ2[ 3 ] +
								  m_S[ 19 ]*m_CQ2[ 4 ] ) ;			
				m_P[ 17 ] = m_h*( m_S[ 15 ]*m_CQ3[ 0 ] + 
							      m_S[ 16 ]*m_CQ3[ 1 ] +
							      m_S[ 17 ]*m_CQ3[ 2 ] +
							      m_S[ 18 ]*m_CQ3[ 3 ] +
							      m_S[ 19 ]*m_CQ3[ 4 ] ) ;
				m_P[ 18 ] = m_h*( m_S[ 15 ]*m_CQ4[ 0 ] + 
								  m_S[ 16 ]*m_CQ4[ 1 ] +
								  m_S[ 17 ]*m_CQ4[ 2 ] +
								  m_S[ 18 ]*m_CQ4[ 3 ] +
								  m_S[ 19 ]*m_CQ4[ 4 ] ) ;
				m_P[ 19 ] = m_h*( m_S[ 15 ]*m_CQ5[ 0 ] + 
								  m_S[ 16 ]*m_CQ5[ 1 ] +
								  m_S[ 17 ]*m_CQ5[ 2 ] +
								  m_S[ 18 ]*m_CQ5[ 3 ] +
								  m_S[ 19 ]*m_CQ5[ 4 ] ) ;			
				
				m_PW[ 3 ] = m_ALPHA[ 0 ]*m_P[ 15 ] + 
						    m_ALPHA[ 1 ]*m_P[ 16 ] +
						    m_ALPHA[ 2 ]*m_P[ 17 ] +
						    m_ALPHA[ 3 ]*m_P[ 18 ] + 
						    m_ALPHA[ 4 ]*m_P[ 19 ] ;
			}
			
			if( m_M2 >= 5 )
			{
				m_h /= Dh ;
				
				m_P[ 20 ] = m_h*( m_S[ 20 ]*m_CQ1[ 0 ] + 
								  m_S[ 21 ]*m_CQ1[ 1 ] +
			                      m_S[ 22 ]*m_CQ1[ 2 ] +
							      m_S[ 23 ]*m_CQ1[ 3 ] +
							      m_S[ 24 ]*m_CQ1[ 4 ] ) ;
								                  
				m_P[ 21 ] = m_h*( m_S[ 20 ]*m_CQ2[ 0 ] + 
								  m_S[ 21 ]*m_CQ2[ 1 ] +
								  m_S[ 22 ]*m_CQ2[ 2 ] +
								  m_S[ 23 ]*m_CQ2[ 3 ] +
								  m_S[ 24 ]*m_CQ2[ 4 ] ) ;
								                  
				m_P[ 22 ] = m_h*( m_S[ 20 ]*m_CQ3[ 0 ] + 
							      m_S[ 21 ]*m_CQ3[ 1 ] +
							      m_S[ 22 ]*m_CQ3[ 2 ] +
							      m_S[ 23 ]*m_CQ3[ 3 ] +
							      m_S[ 24 ]*m_CQ3[ 4 ] ) ;
								                  
				m_P[ 23 ] = m_h*( m_S[ 20 ]*m_CQ4[ 0 ] + 
								  m_S[ 21 ]*m_CQ4[ 1 ] +
								  m_S[ 22 ]*m_CQ4[ 2 ] +
								  m_S[ 23 ]*m_CQ4[ 3 ] +
								  m_S[ 24 ]*m_CQ4[ 4 ] ) ;
								                 
				m_P[ 24 ] = m_h*( m_S[ 20 ]*m_CQ5[ 0 ] + 
							      m_S[ 21 ]*m_CQ5[ 1 ] +
							      m_S[ 22 ]*m_CQ5[ 2 ] +
							      m_S[ 23 ]*m_CQ5[ 3 ] +
							      m_S[ 24 ]*m_CQ5[ 4 ] ) ;
								                  		
				
				m_PW[ 4 ] = m_ALPHA[ 0 ]*m_P[ 20 ] + 
						    m_ALPHA[ 1 ]*m_P[ 21 ] +
						    m_ALPHA[ 2 ]*m_P[ 22 ] +
						    m_ALPHA[ 3 ]*m_P[ 23 ] + 
						    m_ALPHA[ 4 ]*m_P[ 24 ] ;	
			}
			
			break ; 
		}
		case 6 :
		{
			const int N = m_M;

			for(int k = 0; k < N; ++k) 
			{
				int base = k * (N*N);               // 25*k
				for(int i = 0; i < N; ++i) {
					double sum = 0.0;
					for(int j = 0; j < N; ++j) {
						sum += m_CW[ base + i*N + j ]  // row‑i of block k
							* q_STEN[ k + j ];        // shifted window in q_STEN
					}
					if(k==0)
					{
						m_CQ1[i] = sum;
					}
					else if(k==1)
					{
						m_CQ2[i] = sum;
					}
					else if(k==2)
					{
						m_CQ3[i] = sum;
					}
					else if(k==3)
					{
						m_CQ4[i] = sum;
					}
					else if(k==4)
					{
						m_CQ5[i] = sum;
					}
					else if(k==5)
					{
						m_CQ6[i] = sum;
					}
				}
			}	
						           
			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] +
			               m_S[ 2 ]*m_CQ1[ 2 ] +
			               m_S[ 3 ]*m_CQ1[ 3 ] +
			               m_S[ 4 ]*m_CQ1[ 4 ] +
						   m_S[ 5 ]*m_CQ1[ 5 ]) ;			                  
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] +
			               m_S[ 2 ]*m_CQ2[ 2 ] +
			               m_S[ 3 ]*m_CQ2[ 3 ] +
			               m_S[ 4 ]*m_CQ2[ 4 ] +
						   m_S[ 5 ]*m_CQ2[ 5 ]) ;			
			m_P[ 2 ] = 1*( m_S[ 0 ]*m_CQ3[ 0 ] + 
			               m_S[ 1 ]*m_CQ3[ 1 ] +
			               m_S[ 2 ]*m_CQ3[ 2 ] +
			               m_S[ 3 ]*m_CQ3[ 3 ] +
			               m_S[ 4 ]*m_CQ3[ 4 ] +
						   m_S[ 5 ]*m_CQ3[ 5 ]) ;
			m_P[ 3 ] = 1*( m_S[ 0 ]*m_CQ4[ 0 ] + 
			               m_S[ 1 ]*m_CQ4[ 1 ] +
			               m_S[ 2 ]*m_CQ4[ 2 ] +
			               m_S[ 3 ]*m_CQ4[ 3 ] +
			               m_S[ 4 ]*m_CQ4[ 4 ] +
						   m_S[ 5 ]*m_CQ4[ 5 ] ) ;
			m_P[ 4 ] = 1*( m_S[ 0 ]*m_CQ5[ 0 ] + 
			               m_S[ 1 ]*m_CQ5[ 1 ] +
			               m_S[ 2 ]*m_CQ5[ 2 ] +
			               m_S[ 3 ]*m_CQ5[ 3 ] +
			               m_S[ 4 ]*m_CQ5[ 4 ] +
						   m_S[ 5 ]*m_CQ5[ 5 ] ) ;
			m_P[ 5 ] = 1*( m_S[ 0 ]*m_CQ6[ 0 ] + 
			               m_S[ 1 ]*m_CQ6[ 1 ] +
			               m_S[ 2 ]*m_CQ6[ 2 ] +
			               m_S[ 3 ]*m_CQ6[ 3 ] +
			               m_S[ 4 ]*m_CQ6[ 4 ] +
						   m_S[ 5 ]*m_CQ6[ 5 ] ) ;			
			
			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] +
			            m_ALPHA[ 2 ]*m_P[ 2 ] +
			            m_ALPHA[ 3 ]*m_P[ 3 ] + 
			            m_ALPHA[ 4 ]*m_P[ 4 ] +
						m_ALPHA[ 5 ]*m_P[ 5 ] ;
			          
			if( m_M2 >= 2 )
			{	
				m_h = 1.0/Dh ;
				
				m_P[ 6 ] = m_h*( m_S[ 6 ] *m_CQ1[ 0 ] + 
								 m_S[ 7 ] *m_CQ1[ 1 ] +
								 m_S[ 8 ] *m_CQ1[ 2 ] +
								 m_S[ 9 ] *m_CQ1[ 3 ] +
								 m_S[ 10 ]*m_CQ1[ 4 ] +
								 m_S[ 11 ]*m_CQ1[ 5 ] ) ;			                  
				m_P[ 7 ] = m_h*( m_S[ 6 ] *m_CQ2[ 0 ] + 
								 m_S[ 7 ] *m_CQ2[ 1 ] +
								 m_S[ 8 ] *m_CQ2[ 2 ] +
								 m_S[ 9 ] *m_CQ2[ 3 ] +
								 m_S[ 10 ]*m_CQ2[ 4 ] +
								 m_S[ 11 ]*m_CQ2[ 5 ] ) ;			
				m_P[ 8 ] = m_h*( m_S[ 6 ] *m_CQ3[ 0 ] + 
								 m_S[ 7 ] *m_CQ3[ 1 ] +
								 m_S[ 8 ] *m_CQ3[ 2 ] +
								 m_S[ 9 ] *m_CQ3[ 3 ] +
								 m_S[ 10 ]*m_CQ3[ 4 ] +
								 m_S[ 11 ]*m_CQ3[ 5 ] ) ;
				m_P[ 9 ] = m_h*( m_S[ 6 ] *m_CQ4[ 0 ] + 
								 m_S[ 7 ] *m_CQ4[ 1 ] +
								 m_S[ 8 ] *m_CQ4[ 2 ] +
								 m_S[ 9 ] *m_CQ4[ 3 ] +
								 m_S[ 10 ]*m_CQ4[ 4 ] +
								 m_S[ 11 ]*m_CQ4[ 5 ] ) ;
				m_P[ 10 ] = m_h*( m_S[ 6 ] *m_CQ5[ 0 ] + 
								 m_S[ 7 ] *m_CQ5[ 1 ] +
								 m_S[ 8 ] *m_CQ5[ 2 ] +
								 m_S[ 9 ] *m_CQ5[ 3 ] +
								 m_S[ 10 ]*m_CQ5[ 4 ] +
								 m_S[ 11 ]*m_CQ5[ 5 ] ) ;				
				m_P[ 11 ] = m_h*( m_S[ 6 ] *m_CQ6[ 0 ] + 
								 m_S[ 7 ] *m_CQ6[ 1 ] +
								 m_S[ 8 ] *m_CQ6[ 2 ] +
								 m_S[ 9 ] *m_CQ6[ 3 ] +
								 m_S[ 10 ]*m_CQ6[ 4 ] +
								 m_S[ 11 ]*m_CQ6[ 5 ] ) ;
				
				m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 6 ] + 
						    m_ALPHA[ 1 ]*m_P[ 7 ] +
						    m_ALPHA[ 2 ]*m_P[ 8 ] +
						    m_ALPHA[ 3 ]*m_P[ 9 ] + 
						    m_ALPHA[ 4 ]*m_P[ 10 ] +
							m_ALPHA[ 5 ]*m_P[ 11 ];	
			}
			
			if( m_M2 >= 3 )
			{	
				m_h /= Dh ;
				
				m_P[ 12 ] = m_h*( m_S[ 12 ]*m_CQ1[ 0 ] + 
								  m_S[ 13 ]*m_CQ1[ 1 ] +
								  m_S[ 14 ]*m_CQ1[ 2 ] +
								  m_S[ 15 ]*m_CQ1[ 3 ] +
								  m_S[ 16 ]*m_CQ1[ 4 ] +
								  m_S[ 17 ]*m_CQ1[ 5 ] ) ;			                  
				m_P[ 13 ] = m_h*( m_S[ 12 ]*m_CQ2[ 0 ] + 
								  m_S[ 13 ]*m_CQ2[ 1 ] +
								  m_S[ 14 ]*m_CQ2[ 2 ] +
								  m_S[ 15 ]*m_CQ2[ 3 ] +
								  m_S[ 16 ]*m_CQ2[ 4 ] +
								  m_S[ 17 ]*m_CQ2[ 5 ] ) ;				
				m_P[ 14 ] = m_h*( m_S[ 12 ]*m_CQ3[ 0 ] + 
								  m_S[ 13 ]*m_CQ3[ 1 ] +
								  m_S[ 14 ]*m_CQ3[ 2 ] +
								  m_S[ 15 ]*m_CQ3[ 3 ] +
								  m_S[ 16 ]*m_CQ3[ 4 ] +
								  m_S[ 17 ]*m_CQ3[ 5 ] ) ;
				m_P[ 15 ] = m_h*( m_S[ 12 ]*m_CQ4[ 0 ] + 
								  m_S[ 13 ]*m_CQ4[ 1 ] +
								  m_S[ 14 ]*m_CQ4[ 2 ] +
								  m_S[ 15 ]*m_CQ4[ 3 ] +
								  m_S[ 16 ]*m_CQ4[ 4 ] +
								  m_S[ 17 ]*m_CQ4[ 5 ] ) ;
				m_P[ 16 ] = m_h*( m_S[ 12 ]*m_CQ5[ 0 ] + 
								  m_S[ 13 ]*m_CQ5[ 1 ] +
								  m_S[ 14 ]*m_CQ5[ 2 ] +
								  m_S[ 15 ]*m_CQ5[ 3 ] +
								  m_S[ 16 ]*m_CQ5[ 4 ] +
								  m_S[ 17 ]*m_CQ5[ 5 ] ) ;
				m_P[ 17 ] = m_h*( m_S[ 12 ]*m_CQ6[ 0 ] + 
								  m_S[ 13 ]*m_CQ6[ 1 ] +
								  m_S[ 14 ]*m_CQ6[ 2 ] +
								  m_S[ 15 ]*m_CQ6[ 3 ] +
								  m_S[ 16 ]*m_CQ6[ 4 ] +
								  m_S[ 17 ]*m_CQ6[ 5 ] ) ;			
				
				m_PW[ 2 ] = m_ALPHA[ 0 ]*m_P[ 12 ] + 
						    m_ALPHA[ 1 ]*m_P[ 13 ] +
						    m_ALPHA[ 2 ]*m_P[ 14 ] +
						    m_ALPHA[ 3 ]*m_P[ 15 ] + 
						    m_ALPHA[ 4 ]*m_P[ 16 ] +
							m_ALPHA[ 5 ]*m_P[ 17 ] ;
			}
			
			if( m_M2 >= 4 )
			{	
				m_h /= Dh ;
				
				m_P[ 18 ] = m_h*( m_S[ 18 ]*m_CQ1[ 0 ] + 
								  m_S[ 19 ]*m_CQ1[ 1 ] +
								  m_S[ 20 ]*m_CQ1[ 2 ] +
								  m_S[ 21 ]*m_CQ1[ 3 ] +
								  m_S[ 22 ]*m_CQ1[ 4 ] +
								  m_S[ 23 ]*m_CQ1[ 5 ] ) ;			                  
				m_P[ 19 ] = m_h*( m_S[ 18 ]*m_CQ2[ 0 ] + 
								  m_S[ 19 ]*m_CQ2[ 1 ] +
								  m_S[ 20 ]*m_CQ2[ 2 ] +
								  m_S[ 21 ]*m_CQ2[ 3 ] +
								  m_S[ 22 ]*m_CQ2[ 4 ] +
								  m_S[ 23 ]*m_CQ2[ 5 ] ) ;			
				m_P[ 20 ] = m_h*( m_S[ 18 ]*m_CQ3[ 0 ] + 
								  m_S[ 19 ]*m_CQ3[ 1 ] +
								  m_S[ 20 ]*m_CQ3[ 2 ] +
								  m_S[ 21 ]*m_CQ3[ 3 ] +
								  m_S[ 22 ]*m_CQ3[ 4 ] +
								  m_S[ 23 ]*m_CQ3[ 5 ] ) ;
				m_P[ 21 ] = m_h*( m_S[ 18 ]*m_CQ4[ 0 ] + 
								  m_S[ 19 ]*m_CQ4[ 1 ] +
								  m_S[ 20 ]*m_CQ4[ 2 ] +
								  m_S[ 21 ]*m_CQ4[ 3 ] +
								  m_S[ 22 ]*m_CQ4[ 4 ] +
								  m_S[ 23 ]*m_CQ4[ 5 ] ) ;
				m_P[ 22 ] = m_h*( m_S[ 18 ]*m_CQ5[ 0 ] + 
								  m_S[ 19 ]*m_CQ5[ 1 ] +
								  m_S[ 20 ]*m_CQ5[ 2 ] +
								  m_S[ 21 ]*m_CQ5[ 3 ] +
								  m_S[ 22 ]*m_CQ5[ 4 ] +
								  m_S[ 23 ]*m_CQ5[ 5 ] ) ;
				m_P[ 23 ] = m_h*( m_S[ 18 ]*m_CQ6[ 0 ] + 
								  m_S[ 19 ]*m_CQ6[ 1 ] +
								  m_S[ 20 ]*m_CQ6[ 2 ] +
								  m_S[ 21 ]*m_CQ6[ 3 ] +
								  m_S[ 22 ]*m_CQ6[ 4 ] +
								  m_S[ 23 ]*m_CQ6[ 5 ] ) ;			
				
				m_PW[ 3 ] = m_ALPHA[ 0 ]*m_P[ 18 ] + 
						    m_ALPHA[ 1 ]*m_P[ 19 ] +
						    m_ALPHA[ 2 ]*m_P[ 20 ] +
						    m_ALPHA[ 3 ]*m_P[ 21 ] + 
						    m_ALPHA[ 4 ]*m_P[ 22 ] +
							m_ALPHA[ 5 ]*m_P[ 23 ] ;
			}
			
			if( m_M2 >= 5 )
			{
				m_h /= Dh ;
				
				m_P[ 24 ] = m_h*( m_S[ 24 ]*m_CQ1[ 0 ] + 
								  m_S[ 25 ]*m_CQ1[ 1 ] +
			                      m_S[ 26 ]*m_CQ1[ 2 ] +
							      m_S[ 27 ]*m_CQ1[ 3 ] +
							      m_S[ 28 ]*m_CQ1[ 4 ] +
								  m_S[ 29 ]*m_CQ1[ 5 ]);			                  
				m_P[ 25 ] = m_h*( m_S[ 24 ]*m_CQ2[ 0 ] + 
								  m_S[ 25 ]*m_CQ2[ 1 ] +
			                      m_S[ 26 ]*m_CQ2[ 2 ] +
							      m_S[ 27 ]*m_CQ2[ 3 ] +
							      m_S[ 28 ]*m_CQ2[ 4 ] +
								  m_S[ 29 ]*m_CQ2[ 5 ]);
				m_P[ 26 ] = m_h*( m_S[ 24 ]*m_CQ3[ 0 ] + 
								  m_S[ 25 ]*m_CQ3[ 1 ] +
			                      m_S[ 26 ]*m_CQ3[ 2 ] +
							      m_S[ 27 ]*m_CQ3[ 3 ] +
							      m_S[ 28 ]*m_CQ3[ 4 ] +
								  m_S[ 29 ]*m_CQ3[ 5 ]);
				m_P[ 27 ] = m_h*( m_S[ 24 ]*m_CQ4[ 0 ] + 
								  m_S[ 25 ]*m_CQ4[ 1 ] +
			                      m_S[ 26 ]*m_CQ4[ 2 ] +
							      m_S[ 27 ]*m_CQ4[ 3 ] +
							      m_S[ 28 ]*m_CQ4[ 4 ] +
								  m_S[ 29 ]*m_CQ4[ 5 ]);
				m_P[ 28 ] = m_h*( m_S[ 24 ]*m_CQ5[ 0 ] + 
								  m_S[ 25 ]*m_CQ5[ 1 ] +
			                      m_S[ 26 ]*m_CQ5[ 2 ] +
							      m_S[ 27 ]*m_CQ5[ 3 ] +
							      m_S[ 28 ]*m_CQ5[ 4 ] +
								  m_S[ 29 ]*m_CQ5[ 5 ]);
				m_P[ 29 ] = m_h*( m_S[ 24 ]*m_CQ6[ 0 ] + 
								  m_S[ 25 ]*m_CQ6[ 1 ] +
			                      m_S[ 26 ]*m_CQ6[ 2 ] +
							      m_S[ 27 ]*m_CQ6[ 3 ] +
							      m_S[ 28 ]*m_CQ6[ 4 ] +
								  m_S[ 29 ]*m_CQ6[ 5 ]);	
				
				m_PW[ 4 ] = m_ALPHA[ 0 ]*m_P[ 24 ] + 
						    m_ALPHA[ 1 ]*m_P[ 25 ] +
						    m_ALPHA[ 2 ]*m_P[ 26 ] +
						    m_ALPHA[ 3 ]*m_P[ 27 ] + 
						    m_ALPHA[ 4 ]*m_P[ 28 ] +
							m_ALPHA[ 5 ]*m_P[ 29 ] ;	
			}
			
			if( m_M2 >= 6 )
			{
				m_h /= Dh ;
				
				m_P[ 30 ] = m_h*( m_S[ 30 ]*m_CQ1[ 0 ] + 
								  m_S[ 31 ]*m_CQ1[ 1 ] +
			                      m_S[ 32 ]*m_CQ1[ 2 ] +
							      m_S[ 33 ]*m_CQ1[ 3 ] +
							      m_S[ 34 ]*m_CQ1[ 4 ] +
								  m_S[ 35 ]*m_CQ1[ 5 ]);			                  
				m_P[ 31 ] = m_h*( m_S[ 30 ]*m_CQ2[ 0 ] + 
								  m_S[ 31 ]*m_CQ2[ 1 ] +
			                      m_S[ 32 ]*m_CQ2[ 2 ] +
							      m_S[ 33 ]*m_CQ2[ 3 ] +
							      m_S[ 34 ]*m_CQ2[ 4 ] +
								  m_S[ 35 ]*m_CQ2[ 5 ]);
				m_P[ 32 ] = m_h*( m_S[ 30 ]*m_CQ3[ 0 ] + 
								  m_S[ 31 ]*m_CQ3[ 1 ] +
			                      m_S[ 32 ]*m_CQ3[ 2 ] +
							      m_S[ 33 ]*m_CQ3[ 3 ] +
							      m_S[ 34 ]*m_CQ3[ 4 ] +
								  m_S[ 35 ]*m_CQ3[ 5 ]);
				m_P[ 33 ] = m_h*( m_S[ 30 ]*m_CQ4[ 0 ] + 
								  m_S[ 31 ]*m_CQ4[ 1 ] +
			                      m_S[ 32 ]*m_CQ4[ 2 ] +
							      m_S[ 33 ]*m_CQ4[ 3 ] +
							      m_S[ 34 ]*m_CQ4[ 4 ] +
								  m_S[ 35 ]*m_CQ4[ 5 ]);
				m_P[ 34 ] = m_h*( m_S[ 30 ]*m_CQ5[ 0 ] + 
								  m_S[ 31 ]*m_CQ5[ 1 ] +
			                      m_S[ 32 ]*m_CQ5[ 2 ] +
							      m_S[ 33 ]*m_CQ5[ 3 ] +
							      m_S[ 34 ]*m_CQ5[ 4 ] +
								  m_S[ 35 ]*m_CQ5[ 5 ]);
				m_P[ 35 ] = m_h*( m_S[ 30 ]*m_CQ6[ 0 ] + 
								  m_S[ 31 ]*m_CQ6[ 1 ] +
			                      m_S[ 32 ]*m_CQ6[ 2 ] +
							      m_S[ 33 ]*m_CQ6[ 3 ] +
							      m_S[ 34 ]*m_CQ6[ 4 ] +
								  m_S[ 35 ]*m_CQ6[ 5 ]);	
				
				m_PW[ 5 ] = m_ALPHA[ 0 ]*m_P[ 30 ] + 
						    m_ALPHA[ 1 ]*m_P[ 31 ] +
						    m_ALPHA[ 2 ]*m_P[ 32 ] +
						    m_ALPHA[ 3 ]*m_P[ 33 ] + 
						    m_ALPHA[ 4 ]*m_P[ 34 ] +
							m_ALPHA[ 5 ]*m_P[ 35 ] ;	
			}
			
			break ; 
		}
		case 7 :
		{
			const int N = m_M;

			for(int k = 0; k < N; ++k) 
			{
				int base = k * (N*N);               
				for(int i = 0; i < N; ++i) {
					double sum = 0.0;
					for(int j = 0; j < N; ++j) {
						sum += m_CW[ base + i*N + j ]  // row‑i of block k
							* q_STEN[ k + j ];        // shifted window in q_STEN
					}
					if(k==0)
					{
						m_CQ1[i] = sum;
					}
					else if(k==1)
					{
						m_CQ2[i] = sum;
					}
					else if(k==2)
					{
						m_CQ3[i] = sum;
					}
					else if(k==3)
					{
						m_CQ4[i] = sum;
					}
					else if(k==4)
					{
						m_CQ5[i] = sum;
					}
					else if(k==5)
					{
						m_CQ6[i] = sum;
					}
					else if(k==6)
					{
						m_CQ7[i] = sum;
					}
				}
			}	
						           
			m_P[ 0 ] = 1*( m_S[ 0 ]*m_CQ1[ 0 ] + 
			               m_S[ 1 ]*m_CQ1[ 1 ] +
			               m_S[ 2 ]*m_CQ1[ 2 ] +
			               m_S[ 3 ]*m_CQ1[ 3 ] +
			               m_S[ 4 ]*m_CQ1[ 4 ] +
						   m_S[ 5 ]*m_CQ1[ 5 ] +
						   m_S[ 6 ]*m_CQ1[ 6 ]) ;			                  
			m_P[ 1 ] = 1*( m_S[ 0 ]*m_CQ2[ 0 ] + 
			               m_S[ 1 ]*m_CQ2[ 1 ] +
			               m_S[ 2 ]*m_CQ2[ 2 ] +
			               m_S[ 3 ]*m_CQ2[ 3 ] +
			               m_S[ 4 ]*m_CQ2[ 4 ] +
						   m_S[ 5 ]*m_CQ2[ 5 ] +
						   m_S[ 6 ]*m_CQ2[ 6 ]) ;			
			m_P[ 2 ] = 1*( m_S[ 0 ]*m_CQ3[ 0 ] + 
			               m_S[ 1 ]*m_CQ3[ 1 ] +
			               m_S[ 2 ]*m_CQ3[ 2 ] +
			               m_S[ 3 ]*m_CQ3[ 3 ] +
			               m_S[ 4 ]*m_CQ3[ 4 ] +
						   m_S[ 5 ]*m_CQ3[ 5 ] +
						   m_S[ 6 ]*m_CQ3[ 6 ]) ;
			m_P[ 3 ] = 1*( m_S[ 0 ]*m_CQ4[ 0 ] + 
			               m_S[ 1 ]*m_CQ4[ 1 ] +
			               m_S[ 2 ]*m_CQ4[ 2 ] +
			               m_S[ 3 ]*m_CQ4[ 3 ] +
			               m_S[ 4 ]*m_CQ4[ 4 ] +
						   m_S[ 5 ]*m_CQ4[ 5 ] +
						   m_S[ 6 ]*m_CQ4[ 6 ]) ;
			m_P[ 4 ] = 1*( m_S[ 0 ]*m_CQ5[ 0 ] + 
			               m_S[ 1 ]*m_CQ5[ 1 ] +
			               m_S[ 2 ]*m_CQ5[ 2 ] +
			               m_S[ 3 ]*m_CQ5[ 3 ] +
			               m_S[ 4 ]*m_CQ5[ 4 ] +
						   m_S[ 5 ]*m_CQ5[ 5 ] +
						   m_S[ 6 ]*m_CQ5[ 6 ]) ;
			m_P[ 5 ] = 1*( m_S[ 0 ]*m_CQ6[ 0 ] + 
			               m_S[ 1 ]*m_CQ6[ 1 ] +
			               m_S[ 2 ]*m_CQ6[ 2 ] +
			               m_S[ 3 ]*m_CQ6[ 3 ] +
			               m_S[ 4 ]*m_CQ6[ 4 ] +
						   m_S[ 5 ]*m_CQ6[ 5 ] +
						   m_S[ 6 ]*m_CQ6[ 6 ]) ;			
			m_P[ 6 ] = 1*( m_S[ 0 ]*m_CQ7[ 0 ] + 
			               m_S[ 1 ]*m_CQ7[ 1 ] +
			               m_S[ 2 ]*m_CQ7[ 2 ] +
			               m_S[ 3 ]*m_CQ7[ 3 ] +
			               m_S[ 4 ]*m_CQ7[ 4 ] +
						   m_S[ 5 ]*m_CQ7[ 5 ] +
						   m_S[ 6 ]*m_CQ7[ 6 ]) ;

			m_PW[ 0 ] = m_ALPHA[ 0 ]*m_P[ 0 ] + 
			            m_ALPHA[ 1 ]*m_P[ 1 ] +
			            m_ALPHA[ 2 ]*m_P[ 2 ] +
			            m_ALPHA[ 3 ]*m_P[ 3 ] + 
			            m_ALPHA[ 4 ]*m_P[ 4 ] +
						m_ALPHA[ 5 ]*m_P[ 5 ] +
						m_ALPHA[ 6 ]*m_P[ 6 ] ;
			          
			if( m_M2 >= 2 )
			{	
				m_h = 1.0/Dh ;
				
				m_P[ 7 ] = m_h*( m_S[ 7 ] *m_CQ1[ 0 ] + 
								 m_S[ 8 ] *m_CQ1[ 1 ] +
								 m_S[ 9 ] *m_CQ1[ 2 ] +
								 m_S[ 10 ]*m_CQ1[ 3 ] +
								 m_S[ 11 ]*m_CQ1[ 4 ] +
								 m_S[ 12 ]*m_CQ1[ 5 ] +
								 m_S[ 13 ]*m_CQ1[ 6 ] ) ;			                  
				m_P[ 8 ] = m_h*( m_S[ 7 ] *m_CQ2[ 0 ] + 
								 m_S[ 8 ] *m_CQ2[ 1 ] +
								 m_S[ 9 ] *m_CQ2[ 2 ] +
								 m_S[ 10 ]*m_CQ2[ 3 ] +
								 m_S[ 11 ]*m_CQ2[ 4 ] +
								 m_S[ 12 ]*m_CQ2[ 5 ] +
								 m_S[ 13 ]*m_CQ2[ 6 ] ) ;			
				m_P[ 9 ] = m_h*( m_S[ 7 ] *m_CQ3[ 0 ] + 
								 m_S[ 8 ] *m_CQ3[ 1 ] +
								 m_S[ 9 ] *m_CQ3[ 2 ] +
								 m_S[ 10 ]*m_CQ3[ 3 ] +
								 m_S[ 11 ]*m_CQ3[ 4 ] +
								 m_S[ 12 ]*m_CQ3[ 5 ] +
								 m_S[ 13 ]*m_CQ3[ 6 ] ) ;
				m_P[ 10 ] = m_h*(m_S[ 7 ] *m_CQ4[ 0 ] + 
								 m_S[ 8 ] *m_CQ4[ 1 ] +
								 m_S[ 9 ] *m_CQ4[ 2 ] +
								 m_S[ 10 ]*m_CQ4[ 3 ] +
								 m_S[ 11 ]*m_CQ4[ 4 ] +
								 m_S[ 12 ]*m_CQ4[ 5 ] +
								 m_S[ 13 ]*m_CQ4[ 6 ] ) ;
				m_P[ 11 ] = m_h*(m_S[ 7 ] *m_CQ5[ 0 ] + 
								 m_S[ 8 ] *m_CQ5[ 1 ] +
								 m_S[ 9 ] *m_CQ5[ 2 ] +
								 m_S[ 10 ]*m_CQ5[ 3 ] +
								 m_S[ 11 ]*m_CQ5[ 4 ] +
								 m_S[ 12 ]*m_CQ5[ 5 ] +
								 m_S[ 13 ]*m_CQ5[ 6 ] ) ;				
				m_P[ 12 ] = m_h*(m_S[ 7 ] *m_CQ6[ 0 ] + 
								 m_S[ 8 ] *m_CQ6[ 1 ] +
								 m_S[ 9 ] *m_CQ6[ 2 ] +
								 m_S[ 10 ]*m_CQ6[ 3 ] +
								 m_S[ 11 ]*m_CQ6[ 4 ] +
								 m_S[ 12 ]*m_CQ6[ 5 ] +
								 m_S[ 13 ]*m_CQ6[ 6 ] ) ;
				m_P[ 13 ] = m_h*(m_S[ 7 ] *m_CQ7[ 0 ] + 
								 m_S[ 8 ] *m_CQ7[ 1 ] +
								 m_S[ 9 ] *m_CQ7[ 2 ] +
								 m_S[ 10 ]*m_CQ7[ 3 ] +
								 m_S[ 11 ]*m_CQ7[ 4 ] +
								 m_S[ 12 ]*m_CQ7[ 5 ] +
								 m_S[ 13 ]*m_CQ7[ 6 ] ) ;

				m_PW[ 1 ] = m_ALPHA[ 0 ]*m_P[ 7 ] + 
						    m_ALPHA[ 1 ]*m_P[ 8 ] +
						    m_ALPHA[ 2 ]*m_P[ 9 ] +
						    m_ALPHA[ 3 ]*m_P[ 10 ] + 
						    m_ALPHA[ 4 ]*m_P[ 11 ] +
							m_ALPHA[ 5 ]*m_P[ 12 ] +
							m_ALPHA[ 6 ]*m_P[ 13 ];
			}
			
			if( m_M2 >= 3 )
			{	
				m_h /= Dh ;
				
				m_P[ 14 ] = m_h*( m_S[ 14 ]*m_CQ1[ 0 ] + 
								  m_S[ 15 ]*m_CQ1[ 1 ] +
								  m_S[ 16 ]*m_CQ1[ 2 ] +
								  m_S[ 17 ]*m_CQ1[ 3 ] +
								  m_S[ 18 ]*m_CQ1[ 4 ] +
								  m_S[ 19 ]*m_CQ1[ 5 ] +
								  m_S[ 20 ]*m_CQ1[ 6 ]) ;			                  
				m_P[ 15 ] = m_h*( m_S[ 14 ]*m_CQ2[ 0 ] + 
								  m_S[ 15 ]*m_CQ2[ 1 ] +
								  m_S[ 16 ]*m_CQ2[ 2 ] +
								  m_S[ 17 ]*m_CQ2[ 3 ] +
								  m_S[ 18 ]*m_CQ2[ 4 ] +
								  m_S[ 19 ]*m_CQ2[ 5 ] +
								  m_S[ 20 ]*m_CQ2[ 6 ]) ;			
				m_P[ 16 ] = m_h*( m_S[ 14 ]*m_CQ3[ 0 ] + 
								  m_S[ 15 ]*m_CQ3[ 1 ] +
								  m_S[ 16 ]*m_CQ3[ 2 ] +
								  m_S[ 17 ]*m_CQ3[ 3 ] +
								  m_S[ 18 ]*m_CQ3[ 4 ] +
								  m_S[ 19 ]*m_CQ3[ 5 ] +
								  m_S[ 20 ]*m_CQ3[ 6 ]) ;
				m_P[ 17 ] = m_h*( m_S[ 14 ]*m_CQ4[ 0 ] + 
								  m_S[ 15 ]*m_CQ4[ 1 ] +
								  m_S[ 16 ]*m_CQ4[ 2 ] +
								  m_S[ 17 ]*m_CQ4[ 3 ] +
								  m_S[ 18 ]*m_CQ4[ 4 ] +
								  m_S[ 19 ]*m_CQ4[ 5 ] +
								  m_S[ 20 ]*m_CQ4[ 6 ]) ;
				m_P[ 18 ] = m_h*( m_S[ 14 ]*m_CQ5[ 0 ] + 
								  m_S[ 15 ]*m_CQ5[ 1 ] +
								  m_S[ 16 ]*m_CQ5[ 2 ] +
								  m_S[ 17 ]*m_CQ5[ 3 ] +
								  m_S[ 18 ]*m_CQ5[ 4 ] +
								  m_S[ 19 ]*m_CQ5[ 5 ] +
								  m_S[ 20 ]*m_CQ5[ 6 ]) ;
				m_P[ 19 ] = m_h*( m_S[ 14 ]*m_CQ6[ 0 ] + 
								  m_S[ 15 ]*m_CQ6[ 1 ] +
								  m_S[ 16 ]*m_CQ6[ 2 ] +
								  m_S[ 17 ]*m_CQ6[ 3 ] +
								  m_S[ 18 ]*m_CQ6[ 4 ] +
								  m_S[ 19 ]*m_CQ6[ 5 ] +
								  m_S[ 20 ]*m_CQ6[ 6 ]) ;
				m_P[ 20 ] = m_h*( m_S[ 14 ]*m_CQ7[ 0 ] + 
								  m_S[ 15 ]*m_CQ7[ 1 ] +
								  m_S[ 16 ]*m_CQ7[ 2 ] +
								  m_S[ 17 ]*m_CQ7[ 3 ] +
								  m_S[ 18 ]*m_CQ7[ 4 ] +
								  m_S[ 19 ]*m_CQ7[ 5 ] +
								  m_S[ 20 ]*m_CQ7[ 6 ]) ;		
				
				m_PW[ 2 ] = m_ALPHA[ 0 ]*m_P[ 14 ] + 
						    m_ALPHA[ 1 ]*m_P[ 15 ] +
						    m_ALPHA[ 2 ]*m_P[ 16 ] +
						    m_ALPHA[ 3 ]*m_P[ 17 ] + 
						    m_ALPHA[ 4 ]*m_P[ 18 ] +
							m_ALPHA[ 5 ]*m_P[ 19 ] +
							m_ALPHA[ 6 ]*m_P[ 20 ];
			}
			
			if( m_M2 >= 4 )
			{	
				m_h /= Dh ;
				
				m_P[ 21 ] = m_h*( m_S[ 21 ]*m_CQ1[ 0 ] + 
								  m_S[ 22 ]*m_CQ1[ 1 ] +
								  m_S[ 23 ]*m_CQ1[ 2 ] +
								  m_S[ 24 ]*m_CQ1[ 3 ] +
								  m_S[ 25 ]*m_CQ1[ 4 ] +
								  m_S[ 26 ]*m_CQ1[ 5 ] +
								  m_S[ 27 ]*m_CQ1[ 6 ]) ;			                  
				m_P[ 22 ] = m_h*( m_S[ 21 ]*m_CQ2[ 0 ] + 
								  m_S[ 22 ]*m_CQ2[ 1 ] +
								  m_S[ 23 ]*m_CQ2[ 2 ] +
								  m_S[ 24 ]*m_CQ2[ 3 ] +
								  m_S[ 25 ]*m_CQ2[ 4 ] +
								  m_S[ 26 ]*m_CQ2[ 5 ] +
								  m_S[ 27 ]*m_CQ2[ 6 ]) ;			
				m_P[ 23 ] = m_h*( m_S[ 21 ]*m_CQ3[ 0 ] + 
								  m_S[ 22 ]*m_CQ3[ 1 ] +
								  m_S[ 23 ]*m_CQ3[ 2 ] +
								  m_S[ 24 ]*m_CQ3[ 3 ] +
								  m_S[ 25 ]*m_CQ3[ 4 ] +
								  m_S[ 26 ]*m_CQ3[ 5 ] +
								  m_S[ 27 ]*m_CQ3[ 6 ]) ;
				m_P[ 24 ] = m_h*( m_S[ 21 ]*m_CQ4[ 0 ] + 
								  m_S[ 22 ]*m_CQ4[ 1 ] +
								  m_S[ 23 ]*m_CQ4[ 2 ] +
								  m_S[ 24 ]*m_CQ4[ 3 ] +
								  m_S[ 25 ]*m_CQ4[ 4 ] +
								  m_S[ 26 ]*m_CQ4[ 5 ] +
								  m_S[ 27 ]*m_CQ4[ 6 ]) ;
				m_P[ 25 ] = m_h*( m_S[ 21 ]*m_CQ5[ 0 ] + 
								  m_S[ 22 ]*m_CQ5[ 1 ] +
								  m_S[ 23 ]*m_CQ5[ 2 ] +
								  m_S[ 24 ]*m_CQ5[ 3 ] +
								  m_S[ 25 ]*m_CQ5[ 4 ] +
								  m_S[ 26 ]*m_CQ5[ 5 ] +
								  m_S[ 27 ]*m_CQ5[ 6 ]) ;
				m_P[ 26 ] = m_h*( m_S[ 21 ]*m_CQ6[ 0 ] + 
								  m_S[ 22 ]*m_CQ6[ 1 ] +
								  m_S[ 23 ]*m_CQ6[ 2 ] +
								  m_S[ 24 ]*m_CQ6[ 3 ] +
								  m_S[ 25 ]*m_CQ6[ 4 ] +
								  m_S[ 26 ]*m_CQ6[ 5 ] +
								  m_S[ 27 ]*m_CQ6[ 6 ]) ;
				m_P[ 27 ] = m_h*( m_S[ 21 ]*m_CQ7[ 0 ] + 
								  m_S[ 22 ]*m_CQ7[ 1 ] +
								  m_S[ 23 ]*m_CQ7[ 2 ] +
								  m_S[ 24 ]*m_CQ7[ 3 ] +
								  m_S[ 25 ]*m_CQ7[ 4 ] +
								  m_S[ 26 ]*m_CQ7[ 5 ] +
								  m_S[ 27 ]*m_CQ7[ 6 ]) ;		
				
				m_PW[ 3 ] = m_ALPHA[ 0 ]*m_P[ 21 ] + 
						    m_ALPHA[ 1 ]*m_P[ 22 ] +
						    m_ALPHA[ 2 ]*m_P[ 23 ] +
						    m_ALPHA[ 3 ]*m_P[ 24 ] + 
						    m_ALPHA[ 4 ]*m_P[ 25 ] +
							m_ALPHA[ 5 ]*m_P[ 26 ] +
							m_ALPHA[ 6 ]*m_P[ 27 ];
			}
			
			if( m_M2 >= 5 )
			{
				m_h /= Dh ;
				
				m_P[ 28 ] = m_h*( m_S[ 28 ]*m_CQ1[ 0 ] + 
								  m_S[ 29 ]*m_CQ1[ 1 ] +
								  m_S[ 30 ]*m_CQ1[ 2 ] +
								  m_S[ 31 ]*m_CQ1[ 3 ] +
								  m_S[ 32 ]*m_CQ1[ 4 ] +
								  m_S[ 33 ]*m_CQ1[ 5 ] +
								  m_S[ 34 ]*m_CQ1[ 6 ]) ;			                  
				m_P[ 29 ] = m_h*( m_S[ 28 ]*m_CQ2[ 0 ] + 
								  m_S[ 29 ]*m_CQ2[ 1 ] +
								  m_S[ 30 ]*m_CQ2[ 2 ] +
								  m_S[ 31 ]*m_CQ2[ 3 ] +
								  m_S[ 32 ]*m_CQ2[ 4 ] +
								  m_S[ 33 ]*m_CQ2[ 5 ] +
								  m_S[ 34 ]*m_CQ2[ 6 ]) ;			
				m_P[ 30 ] = m_h*( m_S[ 28 ]*m_CQ3[ 0 ] + 
								  m_S[ 29 ]*m_CQ3[ 1 ] +
								  m_S[ 30 ]*m_CQ3[ 2 ] +
								  m_S[ 31 ]*m_CQ3[ 3 ] +
								  m_S[ 32 ]*m_CQ3[ 4 ] +
								  m_S[ 33 ]*m_CQ3[ 5 ] +
								  m_S[ 34 ]*m_CQ3[ 6 ]) ;
				m_P[ 31 ] = m_h*( m_S[ 28 ]*m_CQ4[ 0 ] + 
								  m_S[ 29 ]*m_CQ4[ 1 ] +
								  m_S[ 30 ]*m_CQ4[ 2 ] +
								  m_S[ 31 ]*m_CQ4[ 3 ] +
								  m_S[ 32 ]*m_CQ4[ 4 ] +
								  m_S[ 33 ]*m_CQ4[ 5 ] +
								  m_S[ 34 ]*m_CQ4[ 6 ]) ;
				m_P[ 32 ] = m_h*( m_S[ 28 ]*m_CQ5[ 0 ] + 
								  m_S[ 29 ]*m_CQ5[ 1 ] +
								  m_S[ 30 ]*m_CQ5[ 2 ] +
								  m_S[ 31 ]*m_CQ5[ 3 ] +
								  m_S[ 32 ]*m_CQ5[ 4 ] +
								  m_S[ 33 ]*m_CQ5[ 5 ] +
								  m_S[ 34 ]*m_CQ5[ 6 ]) ;
				m_P[ 33 ] = m_h*( m_S[ 28 ]*m_CQ6[ 0 ] + 
								  m_S[ 29 ]*m_CQ6[ 1 ] +
								  m_S[ 30 ]*m_CQ6[ 2 ] +
								  m_S[ 31 ]*m_CQ6[ 3 ] +
								  m_S[ 32 ]*m_CQ6[ 4 ] +
								  m_S[ 33 ]*m_CQ6[ 5 ] +
								  m_S[ 34 ]*m_CQ6[ 6 ]) ;
				m_P[ 34 ] = m_h*( m_S[ 28 ]*m_CQ7[ 0 ] + 
								  m_S[ 29 ]*m_CQ7[ 1 ] +
								  m_S[ 30 ]*m_CQ7[ 2 ] +
								  m_S[ 31 ]*m_CQ7[ 3 ] +
								  m_S[ 32 ]*m_CQ7[ 4 ] +
								  m_S[ 33 ]*m_CQ7[ 5 ] +
								  m_S[ 34 ]*m_CQ7[ 6 ]) ;		
				
				m_PW[ 4 ] = m_ALPHA[ 0 ]*m_P[ 28 ] + 
						    m_ALPHA[ 1 ]*m_P[ 29 ] +
						    m_ALPHA[ 2 ]*m_P[ 30 ] +
						    m_ALPHA[ 3 ]*m_P[ 31 ] + 
						    m_ALPHA[ 4 ]*m_P[ 32 ] +
							m_ALPHA[ 5 ]*m_P[ 33 ] +
							m_ALPHA[ 6 ]*m_P[ 34 ];	
			}
			
			if( m_M2 >= 6 )
			{
				m_h /= Dh ;
				
				m_P[ 35 ] = m_h*( m_S[ 35 ]*m_CQ1[ 0 ] + 
								  m_S[ 36 ]*m_CQ1[ 1 ] +
								  m_S[ 37 ]*m_CQ1[ 2 ] +
								  m_S[ 38 ]*m_CQ1[ 3 ] +
								  m_S[ 39 ]*m_CQ1[ 4 ] +
								  m_S[ 40 ]*m_CQ1[ 5 ] +
								  m_S[ 41 ]*m_CQ1[ 6 ]) ;			                  
				m_P[ 36 ] = m_h*( m_S[ 35 ]*m_CQ2[ 0 ] + 
								  m_S[ 36 ]*m_CQ2[ 1 ] +
								  m_S[ 37 ]*m_CQ2[ 2 ] +
								  m_S[ 38 ]*m_CQ2[ 3 ] +
								  m_S[ 39 ]*m_CQ2[ 4 ] +
								  m_S[ 40 ]*m_CQ2[ 5 ] +
								  m_S[ 41 ]*m_CQ2[ 6 ]) ;			
				m_P[ 37 ] = m_h*( m_S[ 35 ]*m_CQ3[ 0 ] + 
								  m_S[ 36 ]*m_CQ3[ 1 ] +
								  m_S[ 37 ]*m_CQ3[ 2 ] +
								  m_S[ 38 ]*m_CQ3[ 3 ] +
								  m_S[ 39 ]*m_CQ3[ 4 ] +
								  m_S[ 40 ]*m_CQ3[ 5 ] +
								  m_S[ 41 ]*m_CQ3[ 6 ]) ;
				m_P[ 38 ] = m_h*( m_S[ 35 ]*m_CQ4[ 0 ] + 
								  m_S[ 36 ]*m_CQ4[ 1 ] +
								  m_S[ 37 ]*m_CQ4[ 2 ] +
								  m_S[ 38 ]*m_CQ4[ 3 ] +
								  m_S[ 39 ]*m_CQ4[ 4 ] +
								  m_S[ 40 ]*m_CQ4[ 5 ] +
								  m_S[ 41 ]*m_CQ4[ 6 ]) ;
				m_P[ 39 ] = m_h*( m_S[ 35 ]*m_CQ5[ 0 ] + 
								  m_S[ 36 ]*m_CQ5[ 1 ] +
								  m_S[ 37 ]*m_CQ5[ 2 ] +
								  m_S[ 38 ]*m_CQ5[ 3 ] +
								  m_S[ 39 ]*m_CQ5[ 4 ] +
								  m_S[ 40 ]*m_CQ5[ 5 ] +
								  m_S[ 41 ]*m_CQ5[ 6 ]) ;
				m_P[ 40 ] = m_h*( m_S[ 35 ]*m_CQ6[ 0 ] + 
								  m_S[ 36 ]*m_CQ6[ 1 ] +
								  m_S[ 37 ]*m_CQ6[ 2 ] +
								  m_S[ 38 ]*m_CQ6[ 3 ] +
								  m_S[ 39 ]*m_CQ6[ 4 ] +
								  m_S[ 40 ]*m_CQ6[ 5 ] +
								  m_S[ 41 ]*m_CQ6[ 6 ]) ;
				m_P[ 41 ] = m_h*( m_S[ 35 ]*m_CQ7[ 0 ] + 
								  m_S[ 36 ]*m_CQ7[ 1 ] +
								  m_S[ 37 ]*m_CQ7[ 2 ] +
								  m_S[ 38 ]*m_CQ7[ 3 ] +
								  m_S[ 39 ]*m_CQ7[ 4 ] +
								  m_S[ 40 ]*m_CQ7[ 5 ] +
								  m_S[ 41 ]*m_CQ7[ 6 ]) ;		
				
				m_PW[ 5 ] = m_ALPHA[ 0 ]*m_P[ 35 ] + 
						    m_ALPHA[ 1 ]*m_P[ 36 ] +
						    m_ALPHA[ 2 ]*m_P[ 37 ] +
						    m_ALPHA[ 3 ]*m_P[ 38 ] + 
						    m_ALPHA[ 4 ]*m_P[ 39 ] +
							m_ALPHA[ 5 ]*m_P[ 40 ] +
							m_ALPHA[ 6 ]*m_P[ 41 ];	
			}

			if( m_M2 >= 7 )
			{
				m_h /= Dh ;
				
				m_P[ 42 ] = m_h*( m_S[ 42 ]*m_CQ1[ 0 ] + 
								  m_S[ 43 ]*m_CQ1[ 1 ] +
								  m_S[ 44 ]*m_CQ1[ 2 ] +
								  m_S[ 45 ]*m_CQ1[ 3 ] +
								  m_S[ 46 ]*m_CQ1[ 4 ] +
								  m_S[ 47 ]*m_CQ1[ 5 ] +
								  m_S[ 48 ]*m_CQ1[ 6 ]) ;			                  
				m_P[ 43 ] = m_h*( m_S[ 42 ]*m_CQ2[ 0 ] + 
								  m_S[ 43 ]*m_CQ2[ 1 ] +
								  m_S[ 44 ]*m_CQ2[ 2 ] +
								  m_S[ 45 ]*m_CQ2[ 3 ] +
								  m_S[ 46 ]*m_CQ2[ 4 ] +
								  m_S[ 47 ]*m_CQ2[ 5 ] +
								  m_S[ 48 ]*m_CQ2[ 6 ]) ;			
				m_P[ 44 ] = m_h*( m_S[ 42 ]*m_CQ3[ 0 ] + 
								  m_S[ 43 ]*m_CQ3[ 1 ] +
								  m_S[ 44 ]*m_CQ3[ 2 ] +
								  m_S[ 45 ]*m_CQ3[ 3 ] +
								  m_S[ 46 ]*m_CQ3[ 4 ] +
								  m_S[ 47 ]*m_CQ3[ 5 ] +
								  m_S[ 48 ]*m_CQ3[ 6 ]) ;
				m_P[ 45 ] = m_h*( m_S[ 42 ]*m_CQ4[ 0 ] + 
								  m_S[ 43 ]*m_CQ4[ 1 ] +
								  m_S[ 44 ]*m_CQ4[ 2 ] +
								  m_S[ 45 ]*m_CQ4[ 3 ] +
								  m_S[ 46 ]*m_CQ4[ 4 ] +
								  m_S[ 47 ]*m_CQ4[ 5 ] +
								  m_S[ 48 ]*m_CQ4[ 6 ]) ;
				m_P[ 46 ] = m_h*( m_S[ 42 ]*m_CQ5[ 0 ] + 
								  m_S[ 43 ]*m_CQ5[ 1 ] +
								  m_S[ 44 ]*m_CQ5[ 2 ] +
								  m_S[ 45 ]*m_CQ5[ 3 ] +
								  m_S[ 46 ]*m_CQ5[ 4 ] +
								  m_S[ 47 ]*m_CQ5[ 5 ] +
								  m_S[ 48 ]*m_CQ5[ 6 ]) ;
				m_P[ 47 ] = m_h*( m_S[ 42 ]*m_CQ6[ 0 ] + 
								  m_S[ 43 ]*m_CQ6[ 1 ] +
								  m_S[ 44 ]*m_CQ6[ 2 ] +
								  m_S[ 45 ]*m_CQ6[ 3 ] +
								  m_S[ 46 ]*m_CQ6[ 4 ] +
								  m_S[ 47 ]*m_CQ6[ 5 ] +
								  m_S[ 48 ]*m_CQ6[ 6 ]) ;
				m_P[ 48 ] = m_h*( m_S[ 42 ]*m_CQ7[ 0 ] + 
								  m_S[ 43 ]*m_CQ7[ 1 ] +
								  m_S[ 44 ]*m_CQ7[ 2 ] +
								  m_S[ 45 ]*m_CQ7[ 3 ] +
								  m_S[ 46 ]*m_CQ7[ 4 ] +
								  m_S[ 47 ]*m_CQ7[ 5 ] +
								  m_S[ 48 ]*m_CQ7[ 6 ]) ;		
				
				m_PW[ 6 ] = m_ALPHA[ 0 ]*m_P[ 42 ] + 
						    m_ALPHA[ 1 ]*m_P[ 43 ] +
						    m_ALPHA[ 2 ]*m_P[ 44 ] +
						    m_ALPHA[ 3 ]*m_P[ 45 ] + 
						    m_ALPHA[ 4 ]*m_P[ 46 ] +
							m_ALPHA[ 5 ]*m_P[ 47 ] +
							m_ALPHA[ 6 ]*m_P[ 48 ];
			}
			
			break ; 
		}		
		default:
		{
			amrex::Abort("WENO.CPP::WENO_P case m_M>7 not implemented/supported. Aborted");
			break;
		}		
	}	
}


/* ------------------------------------------------------------------ */

//@rd609 check how optimal weights are derived 
void WENO_RECONSRUCTION::WENO_ALPHA( VECT_D const & qExt ){
						   	
    /* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Compute the weights.                                */
	/*                                                                */
	/* Input    : q_Ext,    the stencil vector.                       */
	/*                                                                */
	/* Output   : ALPHA,    member of the class. The weights of the   */
	/*                      WENO reconstruction.                      */
    /*                                                                */
    /* -------------------------------------------------------------- */	
	
	//
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::WENO_ALPHA()",WENO_ALPHA); 
    
	       
    // SMOOTHNESS INDICATORS  
	
	int M = m_M;               
	double bsum;
	int base;
	for(int k = 0; k < M; ++k) {
		bsum = 0.0;
		base = k * M * M;  // start of the k-th M×M block inside m_BW
		for(int i = 0; i < M; ++i) {
			for(int j = 0; j < M; ++j) {
				// m_BW[base + i*M + j] is C_{i,j} for the k-th stencil‑block
				bsum += m_BW[base + i*M + j]
				* qExt[k + i]
				* qExt[k + j];
			}
		}
		m_BETA[k] = bsum;
	}
    
    /*switch ( m_M )
    {
		case 2 : 
		{
			m_BETA[ 0 ] = qExt[ 0 ]*( m_BW[ 0 ]*qExt[ 0 ]   + 
			                          m_BW[ 1 ]*qExt[ 1 ] ) +
			              qExt[ 1 ]*( m_BW[ 2 ]*qExt[ 0 ]   + 
			                          m_BW[ 3 ]*qExt[ 1 ] ) ;          
			m_BETA[ 1 ] = qExt[ 1 ]*( m_BW[ 4 ]*qExt[ 1 ]   + 
			                          m_BW[ 5 ]*qExt[ 2 ] ) +
			              qExt[ 2 ]*( m_BW[ 6 ]*qExt[ 1 ]   + 
			                          m_BW[ 7 ]*qExt[ 2 ] ) ;
			
			break ;			
		}
		
		case 3 :
		{
			m_BETA[ 0 ] = qExt[ 0 ]*( m_BW[ 0 ]*qExt[ 0 ]   + 
			                          m_BW[ 1 ]*qExt[ 1 ]   +
			                          m_BW[ 2 ]*qExt[ 2 ] ) +
			              qExt[ 1 ]*( m_BW[ 4 ]*qExt[ 1 ]   +
			                          m_BW[ 5 ]*qExt[ 2 ] ) +
			              qExt[ 2 ]*( m_BW[ 8 ]*qExt[ 2 ] ) ;          
			                                  
			m_BETA[ 1 ] = qExt[ 1 ]*( m_BW[ 9 ]*qExt[ 1 ]   + 
			                          m_BW[ 10 ]*qExt[ 2 ]   +
			                          m_BW[ 11 ]*qExt[ 3 ] ) +
			              qExt[ 2 ]*( m_BW[ 13 ]*qExt[ 2 ]   +
			                          m_BW[ 14 ]*qExt[ 3 ] ) +
			              qExt[ 3 ]*( m_BW[ 17 ]*qExt[ 3 ] ) ;
			                        
			m_BETA[ 2 ] = qExt[ 2 ]*( m_BW[ 18 ]*qExt[ 2 ]   + 
			                          m_BW[ 19 ]*qExt[ 3 ]   +
			                          m_BW[ 20 ]*qExt[ 4 ] ) +
			              qExt[ 3 ]*( m_BW[ 22 ]*qExt[ 3 ]   +
			                          m_BW[ 23 ]*qExt[ 4 ] ) +
			              qExt[ 4 ]*( m_BW[ 26 ]*qExt[ 4 ] ) ;
			
			break ; 
		}
		
		case 4 :
		{
			m_BETA[ 0 ] = qExt[ 0 ]*( m_BW[ 0 ]*qExt[ 0 ]   + 
			                          m_BW[ 1 ]*qExt[ 1 ]   +
			                          m_BW[ 2 ]*qExt[ 2 ]   +
			                          m_BW[ 3 ]*qExt[ 3 ] ) +
			              qExt[ 1 ]*( m_BW[ 5 ]*qExt[ 1 ]   +
			                          m_BW[ 6 ]*qExt[ 2 ]   +
			                          m_BW[ 7 ]*qExt[ 3 ] ) +
			              qExt[ 2 ]*( m_BW[ 10 ]*qExt[ 2 ]   +
			                          m_BW[ 11 ]*qExt[ 3 ] ) + 
			              qExt[ 3 ]*( m_BW[ 15 ]*qExt[ 3 ] ) ;
			                        
			m_BETA[ 1 ] = qExt[ 1 ]*( m_BW[ 16 ]*qExt[ 1 ]   + 
			                          m_BW[ 17 ]*qExt[ 2 ]   +
			                          m_BW[ 18 ]*qExt[ 3 ]   +
			                          m_BW[ 19 ]*qExt[ 4 ] ) +
			              qExt[ 2 ]*( m_BW[ 21 ]*qExt[ 2 ]   +
			                          m_BW[ 22 ]*qExt[ 3 ]   +
			                          m_BW[ 23 ]*qExt[ 4 ] ) +
			              qExt[ 3 ]*( m_BW[ 26 ]*qExt[ 3 ]   +
			                          m_BW[ 27 ]*qExt[ 4 ] ) + 
			              qExt[ 4 ]*( m_BW[ 31 ]*qExt[ 4 ] ) ;
			                      
			m_BETA[ 2 ] = qExt[ 2 ]*( m_BW[ 32 ]*qExt[ 2 ]   + 
			                          m_BW[ 33 ]*qExt[ 3 ]   +
			                          m_BW[ 34 ]*qExt[ 4 ]   +
			                          m_BW[ 35 ]*qExt[ 5 ] ) +
			              qExt[ 3 ]*( m_BW[ 37 ]*qExt[ 3 ]   +
			                          m_BW[ 38 ]*qExt[ 4 ]   +
			                          m_BW[ 39 ]*qExt[ 5 ] ) +
			              qExt[ 4 ]*( m_BW[ 42 ]*qExt[ 4 ]   +
			                          m_BW[ 43 ]*qExt[ 5 ] ) + 
			              qExt[ 5 ]*( m_BW[ 47 ]*qExt[ 5 ] ) ;
			                       
			m_BETA[ 3 ] = qExt[ 3 ]*( m_BW[ 48 ]*qExt[ 3 ]   + 
			                          m_BW[ 49 ]*qExt[ 4 ]   +
			                          m_BW[ 50 ]*qExt[ 5 ]   +
			                          m_BW[ 51 ]*qExt[ 6 ] ) +
			              qExt[ 4 ]*( m_BW[ 53 ]*qExt[ 4 ]   +
			                          m_BW[ 54 ]*qExt[ 5 ]   +
			                          m_BW[ 55 ]*qExt[ 6 ] ) +
			              qExt[ 5 ]*( m_BW[ 58 ]*qExt[ 5 ]   +
			                          m_BW[ 59 ]*qExt[ 6 ] ) + 
			              qExt[ 6 ]*( m_BW[ 63 ]*qExt[ 6 ] ) ;
		                			
			break ;			
		}
		
		case 5 :
		{
			m_BETA[ 0 ] = qExt[ 0 ]*( m_BW[ 0 ]*qExt[ 0 ]   + 
									  m_BW[ 1 ]*qExt[ 1 ]   +
			                          m_BW[ 2 ]*qExt[ 2 ]   +
			                          m_BW[ 3 ]*qExt[ 3 ]   +
			                          m_BW[ 4 ]*qExt[ 4 ] ) +
			              qExt[ 1 ]*( m_BW[ 5 ]*qExt[ 0 ]   + 
			                          m_BW[ 6 ]*qExt[ 1 ]   +
			                          m_BW[ 7 ]*qExt[ 2 ]   +
			                          m_BW[ 8 ]*qExt[ 3 ]   +
			                          m_BW[ 9 ]*qExt[ 4 ] ) +
			              qExt[ 2 ]*( m_BW[ 10 ]*qExt[ 0 ]   + 
			                          m_BW[ 11 ]*qExt[ 1 ]   +
			                          m_BW[ 12 ]*qExt[ 2 ]   +
			                          m_BW[ 13 ]*qExt[ 3 ]   +
			                          m_BW[ 14 ]*qExt[ 4 ] ) +
			              qExt[ 3 ]*( m_BW[ 15 ]*qExt[ 0 ]   + 
			                          m_BW[ 16 ]*qExt[ 1 ]   +
			                          m_BW[ 17 ]*qExt[ 2 ]   +
			                          m_BW[ 18 ]*qExt[ 3 ]   +
			                          m_BW[ 19 ]*qExt[ 4 ] ) +
			              qExt[ 4 ]*( m_BW[ 20 ]*qExt[ 0 ]   + 
			                          m_BW[ 21 ]*qExt[ 1 ]   +
			                          m_BW[ 22 ]*qExt[ 2 ]   +
			                          m_BW[ 23 ]*qExt[ 3 ]   +
			                          m_BW[ 24 ]*qExt[ 4 ] ) ;
			                        
			m_BETA[ 1 ] = qExt[ 1 ]*( m_BW[ 25 ]*qExt[ 1 ]   + 
			                          m_BW[ 26 ]*qExt[ 2 ]   +
			                          m_BW[ 27 ]*qExt[ 3 ]   +
			                          m_BW[ 28 ]*qExt[ 4 ]   +
			                          m_BW[ 29 ]*qExt[ 5 ] ) +
			              qExt[ 2 ]*( m_BW[ 30 ]*qExt[ 1 ]   + 
			                          m_BW[ 31 ]*qExt[ 2 ]   +
			                          m_BW[ 32 ]*qExt[ 3 ]   +
			                          m_BW[ 33 ]*qExt[ 4 ]   +
			                          m_BW[ 34 ]*qExt[ 5 ] ) +
			              qExt[ 3 ]*( m_BW[ 35 ]*qExt[ 1 ]   + 
			                          m_BW[ 36 ]*qExt[ 2 ]   +
			                          m_BW[ 37 ]*qExt[ 3 ]   +
			                          m_BW[ 38 ]*qExt[ 4 ]   +
			                          m_BW[ 39 ]*qExt[ 5 ] ) +
			              qExt[ 4 ]*( m_BW[ 40 ]*qExt[ 1 ]   + 
			                          m_BW[ 41 ]*qExt[ 2 ]   +
			                          m_BW[ 42 ]*qExt[ 3 ]   +
			                          m_BW[ 43 ]*qExt[ 4 ]   +
			                          m_BW[ 44 ]*qExt[ 5 ] ) +
			              qExt[ 5 ]*( m_BW[ 45 ]*qExt[ 1 ]   + 
			                          m_BW[ 46 ]*qExt[ 2 ]   +
			                          m_BW[ 47 ]*qExt[ 3 ]   +
			                          m_BW[ 48 ]*qExt[ 4 ]   +
			                          m_BW[ 49 ]*qExt[ 5 ] ) ;
			
			m_BETA[ 2 ] = qExt[ 2 ]*( m_BW[ 50 ]*qExt[ 2 ]   + 
			                          m_BW[ 51 ]*qExt[ 3 ]   +
			                          m_BW[ 52 ]*qExt[ 4 ]   +
			                          m_BW[ 53 ]*qExt[ 5 ]   +
			                          m_BW[ 54 ]*qExt[ 6 ] ) +
			              qExt[ 3 ]*( m_BW[ 55 ]*qExt[ 2 ]   + 
			                          m_BW[ 56 ]*qExt[ 3 ]   +
			                          m_BW[ 57 ]*qExt[ 4 ]   +
			                          m_BW[ 58 ]*qExt[ 5 ]   +
			                          m_BW[ 59 ]*qExt[ 6 ] ) +
			              qExt[ 4 ]*( m_BW[ 60 ]*qExt[ 2 ]   + 
			                          m_BW[ 61 ]*qExt[ 3 ]   +
			                          m_BW[ 62 ]*qExt[ 4 ]   +
			                          m_BW[ 63 ]*qExt[ 5 ]   +
			                          m_BW[ 64 ]*qExt[ 6 ] ) +
			              qExt[ 5 ]*( m_BW[ 65 ]*qExt[ 2 ]   + 
			                          m_BW[ 66 ]*qExt[ 3 ]   +
			                          m_BW[ 67 ]*qExt[ 4 ]   +
			                          m_BW[ 68 ]*qExt[ 5 ]   +
			                          m_BW[ 69 ]*qExt[ 6 ] ) +
			              qExt[ 6 ]*( m_BW[ 70 ]*qExt[ 2 ]   + 
			                          m_BW[ 71 ]*qExt[ 3 ]   +
			                          m_BW[ 72 ]*qExt[ 4 ]   +
			                          m_BW[ 73 ]*qExt[ 5 ]   +
			                          m_BW[ 74 ]*qExt[ 6 ] ) ;
			                        
			m_BETA[ 3 ] = qExt[ 3 ]*( m_BW[ 75 ]*qExt[ 3 ]   + 
			                          m_BW[ 76 ]*qExt[ 4 ]   +
			                          m_BW[ 77 ]*qExt[ 5 ]   +
			                          m_BW[ 78 ]*qExt[ 6 ]   +
			                          m_BW[ 79 ]*qExt[ 7 ] ) +
			              qExt[ 4 ]*( m_BW[ 80 ]*qExt[ 3 ]   + 
			                          m_BW[ 81 ]*qExt[ 4 ]   +
			                          m_BW[ 82 ]*qExt[ 5 ]   +
			                          m_BW[ 83 ]*qExt[ 6 ]   +
			                          m_BW[ 84 ]*qExt[ 7 ] ) +
			              qExt[ 5 ]*( m_BW[ 85 ]*qExt[ 3 ]   + 
			                          m_BW[ 86 ]*qExt[ 4 ]   +
			                          m_BW[ 87 ]*qExt[ 5 ]   +
			                          m_BW[ 88 ]*qExt[ 6 ]   +
			                          m_BW[ 89 ]*qExt[ 7 ] ) +
			              qExt[ 6 ]*( m_BW[ 90 ]*qExt[ 3 ]   + 
			                          m_BW[ 91 ]*qExt[ 4 ]   +
			                          m_BW[ 92 ]*qExt[ 5 ]   +
			                          m_BW[ 93 ]*qExt[ 6 ]   +
			                          m_BW[ 94 ]*qExt[ 7 ] ) +
			              qExt[ 7 ]*( m_BW[ 95 ]*qExt[ 3 ]   + 
			                          m_BW[ 96 ]*qExt[ 4 ]   +
			                          m_BW[ 97 ]*qExt[ 5 ]   +
			                          m_BW[ 98 ]*qExt[ 6 ]   +
			                          m_BW[ 99 ]*qExt[ 7 ] ) ;
			                        
			m_BETA[ 4 ] = qExt[ 4 ]*( m_BW[ 100 ]*qExt[ 4 ]   + 
			                          m_BW[ 101 ]*qExt[ 5 ]   +
			                          m_BW[ 102 ]*qExt[ 6 ]   +
			                          m_BW[ 103 ]*qExt[ 7 ]   +
			                          m_BW[ 104 ]*qExt[ 8 ] ) +
			              qExt[ 5 ]*( m_BW[ 105 ]*qExt[ 4 ]   + 
			                          m_BW[ 106 ]*qExt[ 5 ]   +
			                          m_BW[ 107 ]*qExt[ 6 ]   +
			                          m_BW[ 108 ]*qExt[ 7 ]   +
			                          m_BW[ 109 ]*qExt[ 8 ] ) +
			              qExt[ 6 ]*( m_BW[ 110 ]*qExt[ 4 ]   + 
			                          m_BW[ 111 ]*qExt[ 5 ]   +
			                          m_BW[ 112 ]*qExt[ 6 ]   +
			                          m_BW[ 113 ]*qExt[ 7 ]   +
			                          m_BW[ 114 ]*qExt[ 8 ] ) +
			              qExt[ 7 ]*( m_BW[ 115 ]*qExt[ 4 ]   + 
			                          m_BW[ 116 ]*qExt[ 5 ]   +
			                          m_BW[ 117 ]*qExt[ 6 ]   +
			                          m_BW[ 118 ]*qExt[ 7 ]   +
			                          m_BW[ 119 ]*qExt[ 8 ] ) +
			              qExt[ 8 ]*( m_BW[ 120 ]*qExt[ 4 ]   + 
			                          m_BW[ 121 ]*qExt[ 5 ]   +
			                          m_BW[ 122 ]*qExt[ 6 ]   +
			                          m_BW[ 123 ]*qExt[ 7 ]   +
			                          m_BW[ 124 ]*qExt[ 8 ] ) ;
			                          
			break ;			
		}
		default:
		{
			amrex::Abort("WENO.CPP::WENO_ALPHA case m_M>5 not implemented/supported. Aborted");
			break;
		}			
	}*/
	
	bool allPositive = std::all_of(m_D.begin(), m_D.end(), [](double val) { return val >= 0; });

	double eps = 1.0E-6 ; 
	double AlphaSum = 0 ;

	if(allPositive)
	{	
		transform(m_D.begin(),m_D.end(),m_BETA.begin(),m_ALPHA.begin(),
		[eps](double &x,double &y){ return x/((eps+y)*(eps+y));});
		
		AlphaSum = std::accumulate(m_ALPHA.begin(),m_ALPHA.end(),0.0) ;
		
		transform(m_ALPHA.begin(), m_ALPHA.end(), m_ALPHA.begin(), 
		[AlphaSum](double &z){ return z/AlphaSum; });
	}
	else // TO BE TESTED
	{
		// procedure described in doi:10.1006/jcph.2001.6892 and used by Titarev to handle negative weights
		
		transform(m_D.begin(), m_D.end(), m_DPOS.begin(), 
		[](double &z){ return (0.5*(z+3.0*std::abs(z))); });
		transform(m_D.begin(),m_D.end(),m_DPOS.begin(),m_DNEG.begin(),
		[](double &x,double &y){ return y-x;});
		
		// adimensionalise using sigmas
		double Sigma_plus  = std::accumulate(m_DPOS.begin(),m_DPOS.end(),0.0) ;
		double Sigma_minus = std::accumulate(m_DNEG.begin(),m_DNEG.end(),0.0) ;
		
		transform(m_DPOS.begin(), m_DPOS.end(), m_DPOS.begin(), 
		[Sigma_plus](double &z){ return z/Sigma_plus; });
		transform(m_DNEG.begin(), m_DNEG.end(), m_DNEG.begin(), 
		[Sigma_minus](double &z){ return z/Sigma_minus; });

		// compute separate weights

		transform(m_DPOS.begin(),m_DPOS.end(),m_BETA.begin(),m_ALPHA_POS.begin(),
		[eps](double &x,double &y){ return x/((eps+y)*(eps+y));});
		
		AlphaSum = std::accumulate(m_ALPHA_POS.begin(),m_ALPHA_POS.end(),0.0) ;
		
		transform(m_ALPHA_POS.begin(), m_ALPHA_POS.end(), m_ALPHA_POS.begin(), 
		[AlphaSum](double &z){ return z/AlphaSum; });

		transform(m_DNEG.begin(),m_DNEG.end(),m_BETA.begin(),m_ALPHA_NEG.begin(),
		[eps](double &x,double &y){ return x/((eps+y)*(eps+y));});
		
		AlphaSum = std::accumulate(m_ALPHA_NEG.begin(),m_ALPHA_NEG.end(),0.0) ;
		
		transform(m_ALPHA_NEG.begin(), m_ALPHA_NEG.end(), m_ALPHA_NEG.begin(), 
		[AlphaSum](double &z){ return z/AlphaSum; });

		// FINAL WEIGHTS 

		transform(m_ALPHA_POS.begin(),m_ALPHA_POS.end(),m_ALPHA_NEG.begin(),m_ALPHA.begin(),
		[Sigma_plus,Sigma_minus](double &x,double &y){ return Sigma_plus*x-Sigma_minus*y;});

		AlphaSum = std::accumulate(m_ALPHA.begin(),m_ALPHA.end(),0.0);

		if(AlphaSum >= 1.000000001 || AlphaSum <= 0.9999999990 )
		{
			amrex::Abort("negative weights results in Alphas that do not sum up to 1! Aborted");
		}
		
	}	
}

void WENO_RECONSRUCTION::CheckRhoAndP(VECT_D const & Q ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Check the positivity of density and pressure.       */
	/*                                                                */
	/* Input    : Q,   the vector of conserved variables.             */
	/*                                                                */
    /* -------------------------------------------------------------- */
    
    //
    /* AMReX Profiling */
    //
    
    BL_PROFILE_VAR("WENO_RECONSRUCTION::CheckRhoAndP()",CheckRhoAndP); 
        
    m_CHECK_W = C2P( Q ) ;   
								
	if( m_CHECK_W[ 0 ] < 0 )
	{
		m_IsNeg = true ; 
		std::cout << "negative rho, use Positive in WENO " << endl ; 								
	}
	if( m_CHECK_W[ 3 ] < 0 )
	{
		m_IsNeg = true ; 
		std::cout << "negative P, use Positive in WENO " << endl ; 								
	}
	
}



/* ------------------------------------------------------------------ */
/*                                                                    */
/*                         END OF THE FILE                            */
/*                                                                    */
/* ------------------------------------------------------------------ */



