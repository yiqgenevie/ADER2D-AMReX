#ifndef GLINT_H
#define GLINT_H

#include <vector>  
#include <string>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_TagBox.H>
#include <AmrLevelAdv.H>
#include <AmrLevelAdv.H>
#include <Adv_F.H>
#include <AMReX_ParmParse.H>
#include <AMReX_VisMF.H>


using namespace std; 
using namespace amrex; 


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*               GAUSS LEGENDRE INTEGRATION POINTS CLASS              */
/*                                                                    */
/* ------------------------------------------------------------------ */ 
 

class GL_INTEGRATION 
{
	static GL_INTEGRATION *instance ;
	
	int m_NPS ; 
	int m_NPS_HR ; 
	int m_NPT ;
	double m_dt ; 
	double m_dx ; 
	double m_dy ;
	
	std::vector<tuple<double,double>> m_GLXY_norm ;
	std::vector<tuple<double,double>> m_GLT_norm ;			
	std::vector<tuple<double,double>> m_GLX ;
	std::vector<tuple<double,double>> m_GLY ;
	std::vector<tuple<double,double>> m_GLT ;
	
	std::vector<tuple<double,double>> m_GLXY_norm_HR ;
	std::vector<tuple<double,double>> m_GLX_HR ;
	std::vector<tuple<double,double>> m_GLY_HR ;
	
	// Private constructor so that no objects can be created.
    
    GL_INTEGRATION( )
    {	
		PARAMETERS_READ *Params = Params->getInstance() ;
        m_NPT = Params->getNTIME() ; 
        m_NPS = Params->getNSPACE() ;
        m_NPS_HR = Params->getNSPACE_HR() ; 
        
        m_GLT_norm.resize(m_NPT) ; 
        m_GLXY_norm.resize(m_NPS) ;        
        m_GLXY_norm_HR.resize(m_NPS_HR) ;             
        
        switch( m_NPS )
		{		
			case 1 : 
			{					
				m_GLXY_norm[0] = make_tuple(1.0/2.0, 1.0) ; 						
				break ;				
			}		
			case 2 : 
			{			
				m_GLXY_norm[0] = make_tuple(1.0/2.0*(1.0 - 1.0/sqrt(
				3.0)), 0.5) ; 
				m_GLXY_norm[1] = make_tuple(1.0/2.0*(1.0 + 1.0/sqrt(
				3.0)), 0.5) ;						
				break ;				
			}		
			case 3 : 
			{				
				m_GLXY_norm[0] = make_tuple(1.0/2.0*(1.0 - sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				m_GLXY_norm[1] = make_tuple(1.0/2.0, 0.5*8.0/9.0) ; 
				m_GLXY_norm[2] = make_tuple(1.0/2.0*(1.0 + sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				
				break ; 			
			}
			
			case 4 : 
			{					
				m_GLXY_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.86113631159405257523), 0.5*0.34785484513745385735) ; 
				m_GLXY_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLXY_norm[2] = make_tuple(1.0/2.0*(1.0+
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLXY_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.86113631159405257523), 0.5*0.34785484513745385735) ;
   
				break ; 			
			}		
			case 5 : 
			{				
				m_GLXY_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.9061798459386640), 0.5*0.2369268850561891) ; 
				m_GLXY_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLXY_norm[2] = make_tuple(1.0/2.0*(1.0), 
				0.5*0.5688888888888889) ; 
				m_GLXY_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLXY_norm[4] = make_tuple(1.0/2.0*(1.0+
				0.9061798459386640), 0.5*0.2369268850561891) ;
				
				break ; 			
			}
			case 6 : 
			{				
				m_GLXY_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.9324695142031521), 0.5*0.1713244923791704) ; 
				m_GLXY_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLXY_norm[2] = make_tuple(1.0/2.0*(1.0-
				0.2386191860831969), 0.5*0.4679139345726910) ; 
				m_GLXY_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.2386191860831969), 0.5*0.4679139345726910) ;
				m_GLXY_norm[4] = make_tuple(1.0/2.0*(1.0+
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLXY_norm[5] = make_tuple(1.0/2.0*(1.0+
				0.9324695142031521), 0.5*0.1713244923791704) ;			
				
				break ; 			
			}
			default:
			{
				amrex::Abort("GL_INTEGRATION::m_NPS in space larger than 6. Abort");
				break;
			}				
		} 
		
		 switch( m_NPT )
		{		
			case 1 : 
			{					
				m_GLT_norm[0] = make_tuple(1.0/2.0, 1.0) ; 						
				break ;				
			}		
			case 2 : 
			{			
				m_GLT_norm[0] = make_tuple(1.0/2.0*(1.0 - 1.0/sqrt(
				3.0)), 0.5) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0*(1.0 + 1.0/sqrt(
				3.0)), 0.5) ;						
				break ;				
			}		
			case 3 : 
			{				
				m_GLT_norm[0] = make_tuple(1.0/2.0*(1.0 - sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0, 0.5*8.0/9.0) ; 
				m_GLT_norm[2] = make_tuple(1.0/2.0*(1.0 + sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				
				break ; 			
			}
			
			case 4 : 
			{					
				m_GLT_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.86113631159405257523), 0.5*0.34785484513745385735) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLT_norm[2] = make_tuple(1.0/2.0*(1.0+
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLT_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.86113631159405257523), 0.5*0.34785484513745385735) ;
				
				break ; 			
			}		
			case 5 : 
			{				
				m_GLT_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.9061798459386640), 0.5*0.2369268850561891) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLT_norm[2] = make_tuple(1.0/2.0*(1.0), 
				0.5*0.5688888888888889) ; 
				m_GLT_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLT_norm[4] = make_tuple(1.0/2.0*(1.0+
				0.9061798459386640), 0.5*0.2369268850561891) ;
				
				break ; 			
			}	
			case 6 : 
			{				
				m_GLT_norm[0] = make_tuple(1.0/2.0*(1.0-
				0.9324695142031521), 0.5*0.1713244923791704) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0*(1.0-
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLT_norm[2] = make_tuple(1.0/2.0*(1.0-
				0.2386191860831969), 0.5*0.4679139345726910) ; 
				m_GLT_norm[3] = make_tuple(1.0/2.0*(1.0+
				0.2386191860831969), 0.5*0.4679139345726910) ;
				m_GLT_norm[4] = make_tuple(1.0/2.0*(1.0+
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLT_norm[5] = make_tuple(1.0/2.0*(1.0+
				0.9324695142031521), 0.5*0.1713244923791704) ;			
				
				break ; 			
			}
			default:
			{
				amrex::Abort("GL_INTEGRATION::m_NPT in time larger than 6. Abort");
				break;
			}				
		}
		
		// HIGH RESOLUTION INTEGRATION FOR INITIAL CONDITIONS
		
		switch( m_NPS_HR )
		{		
			case 1 : 
			{					
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0, 1.0) ; 						
				break ;				
			}		
			case 2 : 
			{			
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0*(1.0 - 1.0/sqrt(
				3.0)), 0.5) ; 
				m_GLXY_norm_HR[1] = make_tuple(1.0/2.0*(1.0 + 1.0/sqrt(
				3.0)), 0.5) ;						
				break ;				
			}		
			case 3 : 
			{				
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0*(1.0 - sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				m_GLXY_norm_HR[1] = make_tuple(1.0/2.0, 0.5*8.0/9.0) ; 
				m_GLXY_norm_HR[2] = make_tuple(1.0/2.0*(1.0 + sqrt(
				3.0/5.0)), 0.5*5.0/9.0) ; 
				
				break ; 			
			}
			
			case 4 : 
			{					
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0*(1.0-
				0.86113631159405257523), 0.5*0.34785484513745385735) ; 
				m_GLXY_norm_HR[1] = make_tuple(1.0/2.0*(1.0-
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLXY_norm_HR[2] = make_tuple(1.0/2.0*(1.0+
				0.33998104358485626482), 0.5*0.65214515486254614265) ; 
				m_GLXY_norm_HR[3] = make_tuple(1.0/2.0*(1.0+
				0.86113631159405257523), 0.5*0.34785484513745385735) ;
				
				break ; 			
			}		
			case 5 : 
			{				
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0*(1.0-
				0.9061798459386640), 0.5*0.2369268850561891) ; 
				m_GLXY_norm_HR[1] = make_tuple(1.0/2.0*(1.0-
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLXY_norm_HR[2] = make_tuple(1.0/2.0*(1.0), 
				0.5*0.5688888888888889) ; 
				m_GLXY_norm_HR[3] = make_tuple(1.0/2.0*(1.0+
				0.5384693101056831), 0.5*0.4786286704993665) ; 
				m_GLXY_norm_HR[4] = make_tuple(1.0/2.0*(1.0+
				0.9061798459386640), 0.5*0.2369268850561891) ;
				
				break ; 			
			}
			case 6 : 
			{				
				m_GLXY_norm_HR[0] = make_tuple(1.0/2.0*(1.0-
				0.9324695142031521), 0.5*0.1713244923791704) ; 
				m_GLXY_norm_HR[1] = make_tuple(1.0/2.0*(1.0-
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLXY_norm_HR[2] = make_tuple(1.0/2.0*(1.0-
				0.2386191860831969), 0.5*0.4679139345726910) ; 
				m_GLXY_norm_HR[3] = make_tuple(1.0/2.0*(1.0+
				0.2386191860831969), 0.5*0.4679139345726910) ;
				m_GLXY_norm_HR[4] = make_tuple(1.0/2.0*(1.0+
				0.6612093864662645), 0.5*0.3607615730481386) ; 
				m_GLXY_norm_HR[5] = make_tuple(1.0/2.0*(1.0+
				0.9324695142031521), 0.5*0.1713244923791704) ;	
				
				break ; 			
			}				
			default:
			{
				amrex::Abort("GL_INTEGRATION::m_GLXY_norm_HR larger than 6. Abort");
				break;
			}				
		}                   
   
	} 
    
public:

	static GL_INTEGRATION *getInstance() {
      if (!instance)
      instance = new GL_INTEGRATION ;
      return instance;
    }
  	    
        
	// Set Functions 
	
	void setGLSPACE(double dx, double dy)
	{
		m_dx = dx ; 
		m_dy = dy ;
		
		m_GLX = m_GLXY_norm ; 
		m_GLY = m_GLXY_norm ;
		
		for (int k = 0; k < m_GLXY_norm.size(); k++)
		{
			get<0>( m_GLX[ k ] ) = get<0>( m_GLXY_norm[ k ] )*m_dx ; 
			get<0>( m_GLY[ k ] ) = get<0>( m_GLXY_norm[ k ] )*m_dy ;
		}		
	}
	
	void setGLSPACE_HIGH_RES(double dx, double dy)
	{
		m_GLX_HR = m_GLXY_norm_HR ; 
		m_GLY_HR = m_GLXY_norm_HR ;
		
		for (int k = 0; k < m_GLXY_norm_HR.size(); k++)
		{
			get<0>( m_GLX_HR[ k ] ) = get<0>( m_GLXY_norm_HR[ k ] )*dx ; 
			get<0>( m_GLY_HR[ k ] ) = get<0>( m_GLXY_norm_HR[ k ] )*dy ;
		}		
	}
	
	void setGLTIME(double dt)
	{
		m_dt = dt ; 
		
		m_GLT = m_GLT_norm ;
		
		for (int k = 0; k < m_GLT_norm.size(); k++)
		{
			get<0>( m_GLT[ k ] ) = get<0>( m_GLT_norm[ k ] )*m_dt ; 
		}
		
	}
	   
    // Get Functions 
   
    std::vector<tuple<double,double>> getGL(string XYT)
    {		
		if( XYT == "X" )
		{
			return m_GLX ;
		}
		else if( XYT == "Y" )
		{
			return m_GLY ;
		}
		else
		{
			return m_GLT ;
		}				
	}
	
	std::vector<tuple<double,double>> getGLXY_HIGH_RES(string XY)
    {		
		if( XY == "X" )
		{
			return m_GLX_HR ;
		}
		else
		{
			return m_GLY_HR ;
		}					
	}
	
	std::vector<tuple<double,double>> getGL_space_norm(void)
	{		
		return m_GLXY_norm ;		
	}
	
	std::vector<tuple<double,double>> getGL_time_norm(void)
	{		
		return m_GLT_norm ;		
	}
    			      
};


#endif
