void NUMERICAL_FLUX::CRP_NL_HLLC( void ){
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Solve the RP for the Euler equations with an IG     */
	/*            using the HLLC RP solver.                           */
	/*                                                                */
	/* Output   : m_QLEAD, class member; the solution of the RP for   */
	/*                     the Euler equations evaluated at the       */
	/*                     Godunov state using the HLLC approximate   */
	/*                     RP solver.                                 */
    /*                                                                */
    /* -------------------------------------------------------------- */
      
    VECT_D QLStar ( m_NVARS ) ;
    VECT_D QRStar ( m_NVARS ) ;
    
    double SL, SR, SStar ;
    double KL, KR ;
    
    double VNormL = ( m_Dir == "X" ) ? m_WL[ 1 ] : m_WL[ 2 ] ; 
    double VNormR = ( m_Dir == "X" ) ? m_WR[ 1 ] : m_WR[ 2 ] ;  
    double VTanL  = ( m_Dir == "X" ) ? m_WL[ 2 ] : m_WL[ 1 ] ;
    double VTanR  = ( m_Dir == "X" ) ? m_WR[ 2 ] : m_WR[ 1 ] ;
    
    
    // SPEED ESTIMATES BASED ON PVRS
  			
	double cTilde, rhoTilde, PPVRS, PStar, qL, qR ;
		
	cTilde   = 0.5*(m_cL + m_cR) ;                          
	rhoTilde = 0.5*(m_QL[ 0 ] + m_QR[ 0 ]) ; 
	
	PPVRS = 0.5*(m_WL[ 3 ] + m_WR[ 3 ]) - 0.5*(VNormR - VNormL)*
	        rhoTilde*cTilde ;
	
	PStar = fmax(0.0, PPVRS) ;
	
	
	if( PStar <= m_WL[ 3 ] )
	{		
		qL = 1 ;		
	} 
	else 
	{		
		qL = sqrt(1 + (m_Gam + 1)/(2*m_Gam)*( 
			 PStar/m_WL[ 3 ] - 1)) ;				   
	}	
	if( PStar <= m_WR[ 3 ] ) 
	{		
		qR = 1 ; 	
	} 
	else 
	{	
		qR = sqrt(1 + (m_Gam + 1)/(2*m_Gam)*( 
			 PStar/m_WR[ 3 ] - 1)) ;				   
	}
	
	SL = VNormL - m_cL*qL ;
	SR = VNormR + m_cR*qR ;   		
	
    // HLLC FLUX       
    
    SStar = (m_WR[ 3 ] - m_WL[ 3 ] + m_QL[ 0 ]*VNormL*(SL - VNormL) -
             m_QR[ 0 ]*VNormR*(SR - VNormR))/(m_WL[ 0 ]*(SL - VNormL) - 
             m_WR[ 0 ]*(SR - VNormR)) ;
              
    
    KL = m_WL[ 0 ]*(SL - VNormL)/(SL - SStar) ;
    KR = m_WR[ 0 ]*(SR - VNormR)/(SR - SStar) ;
    
    
    QLStar[ 0 ] = KL ;
    QLStar[ 3 ] = KL*(m_QL[ 3 ]/m_QL[ 0 ] + (SStar - VNormL)*( 
                  SStar + m_WL[ 3 ]/( m_QL[ 0 ]*(SL - VNormL)))) ;
    
    
    QRStar[ 0 ] = KR ;
    QRStar[ 3 ] = KR*(m_QR[ 3 ]/m_QR[ 0 ] + (SStar - VNormR)*( 
                   SStar + m_WR[ 3 ]/(m_QR[ 0 ]*(SR - VNormR)))) ;
    
    
    QLStar[ 1 ] = ( m_Dir == "X" ) ? KL*SStar : KL*VTanL ;
    QRStar[ 1 ] = ( m_Dir == "X" ) ? KR*SStar : KR*VTanR ;
    
    QLStar[ 2 ] = ( m_Dir == "X" ) ? KL*VTanL : KL*SStar ;
    QRStar[ 2 ] = ( m_Dir == "X" ) ? KR*VTanR : KR*SStar ;
 
 	
	if( SL >= 0 )
	{	
		m_QLEAD = m_QL ;	
	}
	
	if( SL < 0 && SStar >= 0 ) 
	{	
		m_QLEAD = QLStar ;		
	}
	
	if( SStar < 0 && SR >= 0 )
	{	
		m_QLEAD = QRStar ;	
	}

	if( SR < 0 )
	{	
		m_QLEAD = m_QR ;	
	}	
	
	if( isnan( SL ) == 1 || isnan( SR ) == 1 )
	{	
		std::cerr << " NAN IN SL OR SR " << endl ;		
		std::_Exit(EXIT_FAILURE);	
	}			
	
}
