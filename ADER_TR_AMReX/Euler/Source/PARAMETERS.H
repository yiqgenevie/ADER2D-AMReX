#ifndef PARAMETERS_H
#define PARAMETERS_H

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
/*                        PARAMETERS CLASS                            */
/*                                                                    */
/* ------------------------------------------------------------------ */ 
 

class PARAMETERS_READ 
{
	static PARAMETERS_READ *instance ;
	
	int m_M ;
	int m_NVARQ ;
	int m_NUMGROW ;
	int m_NUMSTATE ;
	int m_N_PNTS_SPACE ;
	int m_N_PNTS_SPACE_HR ;
	int m_N_PNTS_TIME ;
	double m_CFL ; 
	double m_MaxCFL ; 
	double m_Gamma ;
	double m_stop_time ; 	
	double m_alpha1;
	double m_alpha2;
	string m_ICTYPE_str ; 
	string m_GRPSOLV_str ; 
	string m_RPSOLV_str ; 
	string m_WENVAR_str ;
	string m_TIMEINT_str ; 
	enum ICTYPE  { SIN1D = 0, SMOOTHVORT = 1, SHVORT = 2, DMACH = 3,
		           RIEMANN2D = 4 } ;
	enum RPSOLV  { EX = 0, ADAP_NONIT = 1, HLLC = 2, HLL = 3, FORCE_ALPHA = 4 } ;
	enum GRPSOLV { TR0 = 0, TR1 = 1, TT = 2, TT_FORCEALPHA = 3, HEOC = 4, HEOC_FORCEALPHA = 5 } ;
	enum WENVAR  { CONS = 0, CHAR = 1, PRIM = 2, POSITIVE = 3 } ; 
	enum TIMEINT { GAUSSLEGENDRE = 0, SIMPSON = 1 } ; 
	enum ALPHASTRATEGY { 
    Strategy_A = 0,   // Algorithm C
    Strategy_B,       // Algorithm C+
    Strategy_C,       // D
    Strategy_D,       // Algorithm C++
    Strategy_E        // 
	};
	Vector<std::string> m_NAMES ; 
	std::vector<int> m_BCPAR ;
	std::vector<int> m_NCELLS ;
	std::vector<Real> m_prob_lo;
	std::vector<Real> m_prob_hi;

	ICTYPE  m_ICTYPE ;
	RPSOLV  m_RPSOLV ;
	GRPSOLV m_GRPSOLV ;
	WENVAR  m_WENVAR ;
	TIMEINT m_TIMEINT ; 
	ALPHASTRATEGY m_alpha_strategy;
	bool m_TRW ;
	bool m_WENO_CHECK ;
	bool m_USE_FORT_FLUX ;
	bool m_USE_FORT_WENO ;    
	bool m_ConstTimeStep ; 
	
	// Private constructor so that no objects can be created.
	
	PARAMETERS_READ( ){
		
		ParmParse p("amr") ;
		p.getarr("n_cell", m_NCELLS) ;		
		ParmParse pp("par");
		pp.get("ACCURACY", m_M) ;
		pp.get("NVARQ", m_NVARQ) ;
		pp.get("NP_TIME", m_N_PNTS_TIME) ;
		pp.get("NUMSTATE", m_NUMSTATE) ; 
		pp.get("CFL", m_CFL) ;
		pp.get("Gamma", m_Gamma) ;
		pp.get("WENO_CHECK", m_WENO_CHECK) ;
		pp.get("IC_TYPE", m_ICTYPE_str) ;
		pp.get("RIEMANN_SOLVER", m_RPSOLV_str) ;
		pp.get("GRP_SOLVER", m_GRPSOLV_str) ;
		pp.get("WENO_VARIABLE", m_WENVAR_str) ;
		pp.get("TIME_INTEGRATION", m_TIMEINT_str) ;
		pp.getarr("BC", m_BCPAR) ;		
		pp.getarr("VARIABLES", m_NAMES) ;
		pp.get("WENO_CHECK", m_WENO_CHECK) ;
		pp.get("USE_FORTRAN_FLUX", m_USE_FORT_FLUX) ; 
		pp.get("USE_FORTRAN_WENO", m_USE_FORT_WENO) ; 
	    pp.get("ConstTimeStep", m_ConstTimeStep) ; 
	    
		ParmParse ppp ; 
		ppp.get("stop_time",m_stop_time);

		ParmParse pgeom("geometry");
		pgeom.getarr("prob_lo", m_prob_lo);
		pgeom.getarr("prob_hi", m_prob_hi);

		ParmParse pppp("tr") ; 
		pppp.get("Weighted", m_TRW) ; 

		ParmParse pfa("forcealpha");
		m_alpha1 = 4.0;
		m_alpha2 = 6.0;

		pfa.query("a1", m_alpha1);
		pfa.query("a2", m_alpha2);
		
		m_NUMGROW = m_M ; 
		
		m_N_PNTS_SPACE_HR = 6 ; 
		
        // Set the ICTYPE variable
        
		if( m_ICTYPE_str == "SIN1D" ) 
		{		
			m_ICTYPE = SIN1D ;		
		}
		else if( m_ICTYPE_str == "SMOOTHVORT" ) 
		{
			m_ICTYPE = SMOOTHVORT ;
		}
		else if( m_ICTYPE_str == "SHVORT" ) 
		{
			m_ICTYPE = SHVORT ;
		}
		else if( m_ICTYPE_str == "DMACH" ) 
		{
			m_ICTYPE = DMACH ;
		}
		else if( m_ICTYPE_str == "RIEMANN2D" ) 
		{
			m_ICTYPE = RIEMANN2D ;
		}
		
		// Set the GRPSOLV variable
		 
		if( m_GRPSOLV_str == "TR0" ) 
		{		
			m_GRPSOLV = TR0 ;		
		}
		else if( m_GRPSOLV_str == "TR1" ) 
		{
			m_GRPSOLV = TR1 ;
		}
		else if( m_GRPSOLV_str == "TT" ) 
		{
			m_GRPSOLV = TT ;
		} 
		else if( m_GRPSOLV_str == "TT_FORCEALPHA" ) 
		{
			m_GRPSOLV = TT_FORCEALPHA ;
		} 
		else if ( m_GRPSOLV_str == "HEOC" ) 
		{
			m_GRPSOLV = HEOC ;
		}
		else if( m_GRPSOLV_str == "HEOC_FORCEALPHA" ) 
		{
			m_GRPSOLV = HEOC_FORCEALPHA ;
		}
		
		// Set the RPSOLV variable
		 
		if( m_RPSOLV_str == "EX" ) 
		{		
			m_RPSOLV = EX ;		
		}
		else if( m_RPSOLV_str == "ADAP_NONIT" ) 
		{
			m_RPSOLV = ADAP_NONIT ;
		}
		else if( m_RPSOLV_str == "HLLC" ) 
		{
			m_RPSOLV = HLLC ;
		}
		else if( m_RPSOLV_str == "HLL" ) 
		{
			m_RPSOLV = HLL ;
		}
		else if ( m_RPSOLV_str == "FORCE_ALPHA" ) 
		{
			m_RPSOLV = FORCE_ALPHA ;
		}
		
		// Set the WENVAR variable
		
		if( m_WENVAR_str == "CONS" ) 
		{		
			m_WENVAR = CONS ;		
		}
		else if( m_WENVAR_str == "CHAR" ) 
		{
			m_WENVAR = CHAR ;
		}
		else if( m_WENVAR_str == "PRIM" ) 
		{
			m_WENVAR = PRIM ;
		}
		else if( m_WENVAR_str == "POSITIVE" ) 
		{
			m_WENVAR = POSITIVE ;
		}
		
		// Set Time integration 
		
		if( m_TIMEINT_str == "GAUSSLEGENDRE" ) 
		{		
			std::cout<< "time integration set to GAUSSLEGENDRE" << std::endl;
			m_TIMEINT = GAUSSLEGENDRE ;		
		}
		else if( m_TIMEINT_str == "SIMPSON" ) 
		{
			std::cout<< "time integration set to SIMPSON" << std::endl;
			m_TIMEINT = SIMPSON ;
		}
		else
		{
			amrex::Abort("time integration not set");
		}
		
		// overwrite input for time integration 

		switch( m_M )
		{		
			case 1 : 
			{			
				m_N_PNTS_SPACE = 1 ;		
				m_N_PNTS_TIME = 1;	
				break ;				
			}
			case 2 : 
			{			
				m_N_PNTS_SPACE = 2 ;
				m_N_PNTS_TIME = 2;					
				break ;				
			}
			case 3 : 
			{			
				m_N_PNTS_SPACE = 2 ;
				m_N_PNTS_TIME = 2;					
				break ;				
			}
			case 4 : 
			{			
				m_N_PNTS_SPACE = 2 ;	
				m_N_PNTS_TIME = 3;				
				break ;				
			}
			case 5 : 
			{			
				m_N_PNTS_SPACE = 4 ;	//@rd609 check the fourth		
				m_N_PNTS_TIME = 3;	
				
				break ;				
			}
			case 6 : 
			{			
				m_N_PNTS_SPACE = 4 ;	
				m_N_PNTS_TIME = 4;			
				break ;				
			}
			case 7 : 
			{			
				m_N_PNTS_SPACE = 4 ;	
				m_N_PNTS_TIME = 4;			
				break ;				
			}
			default:
			{
				amrex::Abort("PARAMETERS_READ::Gaussian points in space not set. Abort");
				break;
			}		
		}
		
		if( m_N_PNTS_TIME != 3 && m_TIMEINT == SIMPSON )
		{
			std::cout<< "Simpson rule requires 3 points "<< endl ;
			std::cout<< "# points in time has been reset to 3 "<< endl ;
			m_N_PNTS_TIME = 3 ; 			
		}
		
		// Compute MaxCFL
		this-> ComputeMaxCFL() ;
		if( m_CFL > m_MaxCFL ) 
		{ 
			m_CFL = m_MaxCFL ; 
			std::cout << "I have reset the CFL to " << m_CFL
			          << " to do not exceed the limit " << endl ;
		}		
	} 
  	    
    public :
    
    static PARAMETERS_READ *getInstance() {
      if (!instance)
      instance = new PARAMETERS_READ ;
      return instance;
    }
    
    ~PARAMETERS_READ( ){ } 
	    
    // GET FUNCTIONS 
    
    int getNCELLS( int dir )
    { 
		return ( dir == 0 ) ? m_NCELLS[ 0 ] : m_NCELLS[ 1 ] ; 
	}
	    
    int getNVARQ(){ return m_NVARQ ; }
    
    int getNTIME(){ return m_N_PNTS_TIME ; }
      
    int getNUMGROW(){ return m_NUMGROW ; }
    
    int getNUMSTATE(){ return m_NUMSTATE ; }
    
    int getNSPACE(){ return m_N_PNTS_SPACE ; }
    
    int getNSPACE_HR(){ return m_N_PNTS_SPACE_HR ; }
    
    int getAccuracy(){ return m_M ; }
	
	double getAlpha1() const { return m_alpha1; }
	double getAlpha2() const { return m_alpha2; }
	int    getAlphaStrategy() const { return m_alpha_strategy; }

    
    double getCFL(){ return m_CFL ; }
    
    double getMaxCFL(){ return m_MaxCFL ; }
    
    double getGamma(){ return m_Gamma ; }
    
    double getTout(){ return m_stop_time ; }
        
    Vector<std::string> getVARNAMES(){ return m_NAMES ; }
    
    std::vector<int> getBCPAR(){ return m_BCPAR ; }
    
    int getICTYPE(){ return m_ICTYPE ; }
	
	int getRPSOLV(){ return m_RPSOLV ; }
	
	int getGRPSOLV(){ return m_GRPSOLV ; }
	
	int getWENVAR(){ return m_WENVAR ; } 
	
	int getTIMEINT(){ return m_TIMEINT ; }
	
	bool getWENO_CHECK(){ return m_WENO_CHECK ; }
	
	bool getUSE_FORT_FLUX(){ return m_USE_FORT_FLUX ; }	   
	
	bool getUSE_FORT_WENO(){ return m_USE_FORT_WENO ; }	   
	
	bool getUSE_WEIGH_TR(){ return m_TRW ; }	
	
	bool getUSE_ConstDT(){ return m_ConstTimeStep ; }   
	
	double getDx(int dir) const {
    return (m_prob_hi[dir] - m_prob_lo[dir]) / m_NCELLS[dir];
	}
	
	// OTHER FUNCTIONS
	
	// Max CFL 
    
    void ComputeMaxCFL( )
    {
		double SafetyCoeff = 0.95 ;  
		
		if( m_GRPSOLV == TT )
		{
			m_MaxCFL = 0.5 ; 
		}
		else if( m_GRPSOLV == TR0 )
		{
			switch( m_M )
			{
				case 2 : 
				{
					m_MaxCFL = 0.59/2.0 ; 
					break ; 
				}
				case 3 : 
				{
					m_MaxCFL = 0.38/2.0 ; 
					break ; 
				}
				case 4 : 
				{
					m_MaxCFL = 0.22/2.0 ; 
					break ; 
				}
				default:
				{
					amrex::Abort("PARAMETERS_READ::m_GRPSOLV == TR0 m_MaxCFL not set. Abort");
					break;
				}
			}
		}
		else if( m_GRPSOLV == TR1 )
		{
			switch( m_M )
			{
				case 2 : 
				{
					m_MaxCFL = 0.5 ; 
					break ; 
				}
				case 3 : 
				{
					m_MaxCFL = 0.76/2.0 ; 
					break ; 
				}
				case 4 : 
				{
					m_MaxCFL = 0.57/2.0 ; 
					break ; 
				}
				case 5 : 
				{
					m_MaxCFL = 0.44/2.0 ; 
					break ; 
				}
				case 6 : 
				{
					m_MaxCFL = 0.33/2.0 ; 
					break ; 
				}
				case 7 : 
				{
					m_MaxCFL = 0.24/2.0 ; 
					break ; 
				}
				default:
				{
					amrex::Abort("PARAMETERS_READ::m_GRPSOLV == TR1 m_MaxCFL not set. Abort");
					break;
				}	
			}
			
		}

		else if( m_GRPSOLV == TT_FORCEALPHA )
		{
			// TT–FORCE-α: take same limit as TT (you can tune later)
			m_MaxCFL = 0.5 ;
		}
		else if( m_GRPSOLV == HEOC || m_GRPSOLV == HEOC_FORCEALPHA )
		{
			// HEOC / HEOC–FORCE-α: start with a safe choice
			// (you can later calibrate per m_M if needed)
			m_MaxCFL = 0.5 ;
		}
		else
		{
			amrex::Abort("PARAMETERS_READ::ComputeMaxCFL: unknown GRPSOLV. Abort");
		}
		
		m_MaxCFL *= SafetyCoeff ; 
				
	}    
    			      
};


#endif
