// UNDERSTAND THE WAVE PATTERN 	
	
	int PatternPar ; 	
	
	if( PStar < m_WL[ 3 ] && PStar < m_WR[ 3 ] )
	{	
		/* RAREFACTION-CONTACT-RAREFACTION */ 
		PatternPar = 1 ; 	
	} 
	
	if( PStar < m_WL[ 3 ] && PStar >= m_WR[ 3 ] )
	{
		/* RAREFACTION-CONTACT-SHOCK */	
		PatternPar = 2 ; 
	} 
	
	if( PStar >= m_WL[ 3 ] && PStar < m_WR[ 3 ] )
	{
		/* SHOCK-CONTACT-RAREFACTION */
		PatternPar = 3 ; 		
	} 
	
	if( PStar >= m_WL[ 3 ] && PStar >= m_WR[ 3 ] ) 
	{
		/* SHOCK-CONTACT-SHOCK */ 	
		PatternPar = 4 ; 
	} 
	
	
	
	
	/* ------------------------------------------------------------------ */


void NUMERICAL_FLUX::SAMPLE( double PStar, double UStar, int Par, double
                             csi ){  
	
	/* -------------------------------------------------------------- */
    /*                                                                */
	/* Purpose  : Sample the solution throughout the wave pattern.    */
    /*            Pressure and Velocity  in the Star Region are known */
    /*            along with the pattern configuration.               */
	/*                                                                */
	/* Input    : PStar,  pressure in the Star region ;               */
	/*            UStar,  velocity in the Star region ;               */
	/*            Par,    indicates the wave pattern:                 */
	/*                    Par = 1 ----> Raref-Contact-Raref           */
	/*                    Par = 2 ----> Raref-Contact-Shock           */
   	/*                    Par = 3 ----> Shock-Contact-Raref           */
	/*                    Par = 4 ----> Shock-Contact-Shock  ;        */
	/*            csi,    the value of the similarity variable        */
	/*                    csi = x/t at which the exact solution       */
	/*                    is computed ;                               */          
	/*                                                                */
	/* Output   : m_WLEAD,  class member; the exact solution of the   */
	/*                      RP expressed in primitive variables for   */
	/*                      the given csi.                            */
    /*                                                                */
    /* -------------------------------------------------------------- */   
    
    // SAMPLING THE SOLUTION     
    
    double rhoLStar, cLStar, ShL, StL, SL ; 
    double rhoRStar, cRStar, ShR, StR, SR ;
       
    
    if( Par == 1 || Par == 2 )
    {
		rhoLStar = m_WL[ 0 ]*pow(PStar/m_WL[ 3 ], 1.0/m_Gam) ;
		cLStar   = m_cL*pow(PStar/m_WL[ 3 ], m_G1) ; 
		ShL      = m_WL[ 1 ] - m_cL ; 
		StL      = UStar - cLStar ; 	
	}
	else
	{	
		rhoLStar = m_WL[ 0 ]*(PStar/m_WL[ 3 ] + m_G6)/(
                   1.0 + m_G6*PStar/m_WL[ 3 ]) ;            
        SL       = m_WL[ 1 ] - m_cL*sqrt(m_G1 + m_G2*PStar/m_WL[ 3 ]) ;			
	}
	
	if( Par == 1 || Par == 3 )
	{	
		rhoRStar = m_WR[ 0 ]*pow(PStar/m_WR[ 3 ], 1.0/m_Gam) ;            
        cRStar   = m_cR*pow(PStar/m_WR[ 3 ], m_G1) ; 
        ShR      = m_WR[ 1 ] + m_cR ; 
		StR      = UStar + cRStar ; 	
	}
	else
	{		
		rhoRStar = m_WR[ 0 ]*(PStar/m_WR[ 3 ] + m_G6)/(
                   1.0 + m_G6*PStar/m_WR[ 3 ]) ;            
        SR       = m_WR[ 1 ] + m_cR*sqrt(m_G1 + m_G2*PStar/m_WR[ 3 ]) ;		
	}	
	 
    switch( Par )
    {			
		case 1 : 
		{            	
			if( csi < ShL )
			{ 	
				m_WLEAD[ 0 ] = m_WL[ 0 ] ;
				m_WLEAD[ 1 ] = m_WL[ 1 ] ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ] ;
		    }
		    
		    if( csi >= ShL && csi < StL )
		    { 
				m_WLEAD[ 0 ] = m_WL[ 0 ]*pow(m_G5 + m_G6/m_cL*(
				               m_WL[ 1 ] - csi), m_G4) ;			
				m_WLEAD[ 1 ] = m_G5*(m_cL + m_G7*m_WL[ 1 ] + csi) ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ]*pow(m_G5 + m_G6/m_cL*(
				               m_WL[ 1 ] - csi), m_G3) ;						
		    }
		    
		    if( csi >= StL && csi < UStar )
		    { 	
				m_WLEAD[ 0 ] = rhoLStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= UStar && csi < StR )
		    { 	
				m_WLEAD[ 0 ] = rhoRStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= StR && csi < ShR )
		    { 				
				m_WLEAD[ 0 ] = m_WR[ 0 ]*pow(m_G5 - m_G6/m_cR*(
				               m_WR[ 1 ] - csi), m_G4) ;
				m_WLEAD[ 1 ] = m_G5*(-m_cR + m_G7*m_WR[ 1 ] + csi) ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ]*pow(m_G5 - m_G6/m_cR*(
				               m_WR[ 1 ] - csi), m_G3) ;
		    }
		    
		    if( csi >= ShR )
		    { 	
				m_WLEAD[ 0 ] = m_WR[ 0 ] ;
				m_WLEAD[ 1 ] = m_WR[ 1 ] ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ] ;
		    }			
			
			break ;				
		}
		
		case 2 : 
		{    			
			if ( csi < ShL )
			{ 	
				m_WLEAD[ 0 ] = m_WL[ 0 ] ;
				m_WLEAD[ 1 ] = m_WL[ 1 ] ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ] ;
		    }
		    
		    if( csi >= ShL && csi < StL )
		    { 	
				m_WLEAD[ 0 ] = m_WL[ 0 ]*pow(m_G5 + m_G6/m_cL*(
				               m_WL[ 1 ] - csi), m_G4) ;			
				m_WLEAD[ 1 ] = m_G5*(m_cL + m_G7*m_WL[ 1 ] + csi) ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ]*pow(m_G5 + m_G6/m_cL*(
				               m_WL[ 1 ] - csi), m_G3) ;
		    }
		    
		    if( csi >= StL && csi < UStar )
		    { 
				m_WLEAD[ 0 ] = rhoLStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= UStar && csi < SR )
		    { 
				m_WLEAD[ 0 ] = rhoRStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    		    
		    if( csi >= SR )
		    { 	
				m_WLEAD[ 0 ] = m_WR[ 0 ] ;
				m_WLEAD[ 1 ] = m_WR[ 1 ] ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ] ;
		    }			
			
			break ;
		}
		
		case 3 : 
		{		
			if( csi < SL )
			{ 	
				m_WLEAD[ 0 ] = m_WL[ 0 ] ;
				m_WLEAD[ 1 ] = m_WL[ 1 ] ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ] ;
		    }
		   		    
		    if( csi >= SL && csi < UStar )
		    { 	
				m_WLEAD[ 0 ] = rhoLStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= UStar && csi < StR )
		    { 	
				m_WLEAD[ 0 ] = rhoRStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= StR && csi < ShR ) 
		    { 
				m_WLEAD[ 0 ] = m_WR[ 0 ]*pow(m_G5 - m_G6/m_cR*(
				               m_WR[ 1 ] - csi), m_G4) ;
				m_WLEAD[ 1 ] = m_G5*(-m_cR + m_G7*m_WR[ 1 ] + csi) ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ]*pow(m_G5 - m_G6/m_cR*(
				               m_WR[ 1 ] - csi), m_G3) ;
		    }
		    
		    if( csi >= ShR )
		    { 
				m_WLEAD[ 0 ] = m_WR[ 0 ] ;
				m_WLEAD[ 1 ] = m_WR[ 1 ] ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ] ;
		    }			
			
			break ;
		}
		
		case 4 : 
		{		    
			if ( csi < SL )
			{ 
				m_WLEAD[ 0 ] = m_WL[ 0 ] ;
				m_WLEAD[ 1 ] = m_WL[ 1 ] ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = m_WL[ 3 ] ;
		    }		    
		   		    
		    if( csi >= SL && csi < UStar)
		    { 	
				m_WLEAD[ 0 ] = rhoLStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WL[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= UStar && csi < SR )
		    { 				
				m_WLEAD[ 0 ] = rhoRStar ;
				m_WLEAD[ 1 ] = UStar ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = PStar ;
		    }
		    
		    if( csi >= SR )
		    { 
				m_WLEAD[ 0 ] = m_WR[ 0 ] ;
				m_WLEAD[ 1 ] = m_WR[ 1 ] ;
				m_WLEAD[ 2 ] = m_WR[ 2 ] ;
				m_WLEAD[ 3 ] = m_WR[ 3 ] ;
		    }
			
			break ;			
		}		
	}
	
		
}
