#ifndef NUM_FLUX
#define NUM_FLUX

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

#include "SRC2D_HEADER.H"
#include "PARAMETERS.H"
#include "GAUSS_LEGENDRE.H"
#include "AlphaSolver.H"
#include "GLOBAL.H"
#include "WENO.H" 
#include "MACROS.H"


/* ------------------------------------------------------------------ */
/*                                                                    */
/*                   CLASS FOR THE NUMERICAL FLUX                     */
/*                                                                    */
/* ------------------------------------------------------------------ */


class NUMERICAL_FLUX 
{	
	static NUMERICAL_FLUX *instance ;
	
	// Size, Solver, # Variables & Direction
	
	int m_I ; 
	int m_J ; 
	int m_M ;
	int m_NX ; 
	int m_NY ; 
	int m_NVARS ; 
	int m_NPS ;
	int m_NPT ;

    Real m_dx, m_dy, m_dt;
    Real m_alpha;

    // void setSpaceTime(Real dx, Real dy, Real dt)
    // {
    //     m_dx = dx;
    //     m_dy = dy;
    //     m_dt = dt;
    // }

	enum EXPANSION_TYPE { STATE = 0, FLUX = 1 } ;
	EXPANSION_TYPE m_EXPANS ; 
	enum GRP{ TR0 = 0, TR1 = 1, TT = 2, TT_FORCEALPHA = 3, HEOC = 4, HEOC_FORCEALPHA = 5 } ; 
	GRP m_GRPSolv ;	
	string m_Dir ; 
	
	// Gamma Variables 
	
	double m_Gam ;
	double m_G1 ; 
	double m_G2 ; 
	double m_G3 ; 
	double m_G4 ; 
	double m_G5 ; 
	double m_G6 ; 
	double m_G7 ; 
	
	// Riemann Solver
	
	int m_NR_MaxIter ; 
	double m_NR_TOL ; 	
	enum RIEMANN_SOLVER { EX = 0, ADAP_NONIT = 1, HLLC = 2, HLL = 3, FORCE_ALPHA = 4 } ;
    RIEMANN_SOLVER m_RPSOLV ;      
   
	// Integration 
	VECT_D m_TAU ; 
	VECT_D m_WeightsTime ; 
	VECT_D m_WeightsSpace ; 	
	
	std::vector<tuple<double,double>> m_GLXY_norm ;
	std::vector<tuple<double,double>> m_GLT_norm ; 
	
	// Leading Term
	
	double m_cL ; 
	double m_cR ;
	double m_cLEAD ;  
	double m_UM ; 
	double m_PM ; 
	double m_SL ; 
	double m_SM ; 
	double m_SR ; 
	VECT_D m_QL ;
	VECT_D m_QR ; 
	VECT_D m_WL ;
	VECT_D m_WR ; 
	VECT_D m_QLEAD ;
	VECT_D m_WLEAD ; 
	VECT_D m_FluxLEAD ;
	VECT_D m_R_EIG_LEAD ; 
	VECT_D m_L_EIG_LEAD ;
	VECT_D m_LAMBDA_LEAD ;
	
	// High-order Terms
	
	VECT_D m_DQ ; 
	VECT_D m_QL_DXY ;
	VECT_D m_QR_DXY ;
	MAT2_D m_Q_DXY ;  
	MAT2_D m_Q_DTIME ;
	MAT2_D m_F_DTIME ;
		
	// Weno 
	
	MAT3_D m_QL_WENO ; 
	MAT3_D m_QR_WENO ;
	
	// Flux
	
	VECT_D m_Flux ; 
	VECT_D m_QTaylor ;
	VECT_D m_FluxTaylor ;  
	MAT3_D m_FLUX_XYT ;
	
	// TR reconstruction 
	
	bool m_TRW ;
	bool m_ConstDt ;  
	int m_MTR ;
	int m_IndTR ;
	int m_IndTR_n ; 
	double** m_DmkMAT ; 
	VECT_D m_P_TR ;
	VECT_D m_BETA ;
	VECT_D m_ALPHA ; 
	VECT_D m_GAMMA ;
	VECT_D m_q_TR_Sten ;
	MAT2_D m_Polys_TR ;  
	MAT2_D m_QTR_n ;  
	MAT3_D m_QTR_hist ;	 
	
	// Fortran 
	
	bool m_USE_FORT ; 
	int  m_Dir_Fort ; 
	double* m_Q_DXY_Fort ; 		
	double* m_Q_DTIME_Fort ;
	double* m_F_DTIME_Fort ;
	double* m_Q_DER_Fort ; 
	double* m_QL_DXY_Fort ;  
	double* m_QR_DXY_Fort ; 
	double* m_L_EIG_Fort ; 
	double* m_R_EIG_Fort ; 
	double* m_LAMBDA_Fort ;   	
    
    // ====== HEOC: per-side time-derivative storage ======
    std::vector<VECT_D> m_Q_DTIME_L;   // L-side time derivatives
    std::vector<VECT_D> m_Q_DTIME_R;   // R-side time derivatives

    // Fortran CK predictor buffers (pure double)
    VECT_D m_Q_DXY_Fort_L;     // size = nDersSpace * m_NVARS
    VECT_D m_Q_DTIME_Fort_L;   // size = m_M * m_NVARS
    VECT_D m_Q_DXY_Fort_R;
    VECT_D m_Q_DTIME_Fort_R;
    bool m_HEOC_allocated  = false; 
    // void AllocateHEOCStorage();
    // Private constructor so that no objects can be created.
    
    NUMERICAL_FLUX( )
    {	
		GL_INTEGRATION *GL = GL->getInstance() ;
		PARAMETERS_READ *Params = Params->getInstance() ;
		
		// Solver 
		
		switch( Params->getGRPSOLV() )
        {
			case 0 :
			{
				m_GRPSolv = TR0 ; 
				break ; 
			}
			case 1 :
			{
				m_GRPSolv = TR1 ; 
				break ;
			}
			case 2 :
			{
				m_GRPSolv = TT ; 
				break ;
			}
            case 3 :
            {
                m_GRPSolv = TT_FORCEALPHA ; 
                break ;
            }
            case 4 :
            {
                m_GRPSolv = HEOC ; 
                break ;
            }
            case 5 :
            {
                m_GRPSolv = HEOC_FORCEALPHA ;
                break ;
            }
			default:
			{
				amrex::Abort("NUMERICAL_FLUX.H::getGRPSOLV not found. Abort");
				break;
			}		
		}
		
		// Size Variables
		
        m_M = Params->getAccuracy() ;
        m_NVARS = Params->getNVARQ() ;
        m_NPS = Params->getNSPACE() ; 
        m_NPT = Params->getNTIME() ;  
        m_NX  = Params->getNCELLS(0) ;
        m_NY  = Params->getNCELLS(1) ;
        
        // Integration Points
        
        m_GLXY_norm = GL->getGL_space_norm() ; 
        
        switch( Params->getTIMEINT() )
        {
			case 0 : 
			{
				m_GLT_norm  = GL->getGL_time_norm() ;
				break ; 
			}
			case 1 : 
			{	
				m_GLT_norm.resize(m_NPT) ; 
				m_GLT_norm[0] = make_tuple(0.0, 1.0/6.0) ; 
				m_GLT_norm[1] = make_tuple(1.0/2.0, 4.0/6.0) ; 
				m_GLT_norm[2] = make_tuple(1.0, 1.0/6.0) ; 
				break;							
			}
			default:
			{
				amrex::Abort("NUMERICAL_FLUX.H::Params->getTIMEINT() not found. { GAUSSLEGENDRE = 0, SIMPSON = 1 }. Abort");
				break;
			}
		}       
        
        m_TAU.resize(m_NPT) ; 
        m_WeightsTime.resize(m_NPT) ; 
        m_WeightsSpace.resize(m_NPS) ;
        
        for(int pt = 0 ; pt < m_NPT ; pt++)
		{						
			m_WeightsTime[ pt ] = get<1>( m_GLT_norm[ pt ] ) ;		
		}
		for(int ps = 0 ; ps < m_NPS ; ps++)
		{						
			m_WeightsSpace[ ps ] = get<1>( m_GLXY_norm[ ps ] ) ;		
		}                   
        
        // Gamma Variables 
        
        m_Gam = Params->getGamma() ; 
        m_G1 = (m_Gam - 1)/(2*m_Gam) ; 
		m_G2 = (m_Gam + 1)/(2*m_Gam) ; 
		m_G3 = 2*m_Gam/(m_Gam - 1) ; 
		m_G4 = 2/(m_Gam - 1) ; 
		m_G5 = 2/(m_Gam + 1) ; 
		m_G6 = (m_Gam - 1)/(m_Gam + 1) ; 
		m_G7 = (m_Gam - 1)/2 ; 
		
		// Riemann Solver
		
		m_NR_TOL = 1.0E-9 ; 
		m_NR_MaxIter = 100 ;
		
		switch( Params->getRPSOLV() )
        {
			case 0 :
			{
				m_RPSOLV = EX ; 
				break ; 
			}
			case 1 :
			{
				m_RPSOLV = ADAP_NONIT ; 
				break ;
			}
			case 2 :
			{
				m_RPSOLV = HLLC ; 
				break ;
			}
			case 3 :
			{
				m_RPSOLV = HLL ; 
				break ;
			}
            case 4 :
            {
                m_RPSOLV = FORCE_ALPHA ;
                break ;
            }
			default:
			{
				amrex::Abort("NUMERICAL_FLUX.H:: Params->getRPSOLV() not found. { EXACT = 0, ADAP_NONIT = 1, HLLC = 2, HLL = 3, FORCE_ALPHA = 4 }. Abort");
				break;
			}			
		}
		
		if( m_RPSOLV == EX || m_RPSOLV == ADAP_NONIT )
		{
			m_EXPANS = STATE ; 
		}
		else if( m_RPSOLV == HLLC || m_RPSOLV == HLL )
		{
			m_EXPANS = FLUX ;
		}else if( m_RPSOLV == FORCE_ALPHA )
        {
            m_EXPANS = FLUX ;
        }
        // new update by Yuechen and need review
		
		// Leading Term 
		
		m_QL.resize(m_NVARS) ; 
		m_QR.resize(m_NVARS) ; 
		m_WL.resize(m_NVARS) ; 
		m_WR.resize(m_NVARS) ;
		m_QLEAD.resize(m_NVARS) ;
		m_WLEAD.resize(m_NVARS) ;
		m_FluxLEAD.resize(m_NVARS) ;
		m_LAMBDA_LEAD.resize(m_NVARS) ; 
		m_R_EIG_LEAD.resize(m_NVARS*m_NVARS) ;
		m_L_EIG_LEAD.resize(m_NVARS*m_NVARS) ;
	
		// High-order Terms
		
		m_DQ.resize(m_NVARS) ; 
		m_QL_DXY.resize(m_NVARS) ; 
		m_QR_DXY.resize(m_NVARS) ;			
		m_Q_DXY.resize(m_M*(m_M+1)/2,VECT_D(m_NVARS)) ; 
		m_Q_DTIME.resize(m_M,VECT_D(m_NVARS)) ; 
		m_F_DTIME.resize(m_M,VECT_D(m_NVARS)) ; 				
				
		// Numerical Flux 
		
		m_Flux.resize(m_NVARS) ; 
		m_QTaylor.resize(m_NVARS) ; 
		m_FluxTaylor.resize(m_NVARS) ; 
		m_FLUX_XYT.resize(m_NPS,MAT2_D(m_NPT,VECT_D(m_NVARS))) ; 
		
		// TR reconstruction 
	    
	    m_TRW = Params->getUSE_WEIGH_TR() ; 
	    m_ConstDt = Params->getUSE_ConstDT() ; 
	     			
		if( m_GRPSolv == TR0 || m_GRPSolv == TR1 )
			m_MTR = ( m_GRPSolv == TR0 ) ? m_M-1 : m_M-2 ;  
		else
			m_MTR = m_M ;
			
		m_P_TR.resize(m_MTR+1) ;
		m_BETA.resize(m_MTR+1) ; 
		m_GAMMA.resize(m_MTR+1) ; 
		m_ALPHA.resize(m_MTR+1) ; 
		m_Polys_TR.resize(m_MTR+1,VECT_D(m_MTR+1)) ;
		m_QTR_n.resize(m_NPS,VECT_D(m_NVARS)) ; 
		m_QTR_hist.resize(m_NPS,MAT2_D(m_NVARS,VECT_D(m_MTR))) ;
		
		m_DmkMAT = new double*[m_MTR] ; 
		
		for( int i = 0 ; i < m_MTR ; i++ )
		{
			m_DmkMAT[ i ] = new double [ (i+2)*(i+2) ] ;
		}
	
		// Fortran 
		
		m_USE_FORT = Params->getUSE_FORT_FLUX() ; 
		
		if( m_USE_FORT == 1 )
		{ 
			// CK 
			m_Q_DTIME_Fort = new double [ m_M*m_NVARS ] ; 
			m_F_DTIME_Fort = new double [ m_M*m_NVARS ] ; 
			m_Q_DXY_Fort   = new double [ m_M*(m_M+1)/2*m_NVARS] ; 	
			// Deriv x y solver
			m_Q_DER_Fort  = new double [ m_NVARS ] ; 
			m_QL_DXY_Fort = new double [ m_NVARS ] ; 
			m_QR_DXY_Fort = new double [ m_NVARS ] ;
			m_L_EIG_Fort  = new double [ m_NVARS*m_NVARS ] ; 
			m_R_EIG_Fort  = new double [ m_NVARS*m_NVARS ] ; 
			m_LAMBDA_Fort = new double [ m_NVARS ] ;  		
		} 
		  
	} 
    
public: 
        
    static NUMERICAL_FLUX *getInstance() {
      if (!instance)
      instance = new NUMERICAL_FLUX ;
      return instance;
    }
    
    // Set Functions
    
    void setTAUandDIR( double dt, string Dir )
    {
		m_Dir = Dir ;
		m_Dir_Fort = ( Dir == "X" ) ? 0 : 1 ; 
		
		for( int pt = 0; pt < m_NPT; pt++ )
		{
			m_TAU[ pt ] = get<0>( m_GLT_norm[ pt ] )*dt ; 
		}
	}
   
	void setWENValues( MAT3_D const & QLWENO, MAT3_D const & QRWENO )
	{	
		m_QL_WENO = QLWENO ;
		m_QR_WENO = QRWENO ; 
	}
	
	void SetIndexes( int i, int j )
	{	
		m_I = i ; 
		m_J = j ; 
		
		m_IndTR   = ( m_Dir == "X" ) ? m_NPS*(m_NX+1)*m_J + m_NPS*m_I	
	                                 : m_NPS*(m_NY+1)*m_I + m_NPS*m_J ;
	                             
		m_IndTR_n = ( m_Dir == "X" ) ? m_NPS*(m_NX+1)*m_J+m_NPS*m_I 
								     : m_NPS*(m_NY+1)*m_I+m_NPS*m_J ; 
	}
	
	void SetGlobalTR_n( void )
	{	
		for( int ps = 0 ; ps < m_NPS ; ps++ )
		{
			if( m_Dir == "X" )
			{
				GLOBAL::RH_TR_X_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 0 ] ;
				GLOBAL::MX_TR_X_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 1 ] ;
				GLOBAL::MY_TR_X_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 2 ] ;
				GLOBAL::ET_TR_X_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 3 ] ;	
			}
			if( m_Dir == "Y" )
			{
				GLOBAL::RH_TR_Y_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 0 ] ;
				GLOBAL::MX_TR_Y_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 1 ] ;
				GLOBAL::MY_TR_Y_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 2 ] ;
				GLOBAL::ET_TR_Y_n[ m_IndTR_n+ps ] = m_QTR_n[ ps ][ 3 ] ;
			}
		}
	}
	
	// Main Member Functions 	
	
	void LeadingTerm( int ) ; 
	void HighOrderTerms_TT( int ) ; 
	void NumericalFluxGLPoints( int ) ; 
	void NumericalFluxCellBoundary( void ) ; 
    VECT_D GRP_Solve( int, int, int ) ; 
    
    // Numerical Method Functions
    	
    void CRP_LIN( int ) ; 
    void EIG_LEAD( void ) ;
    void CRP_NL_EXACT( void ) ; 
    void CRP_NL_ADAP_NONIT( void ) ;
    void FORCE_ALPHA_LeadingTerm( void ) ;  
    // void FORCE_ALPHA_FluxLead( void ) ;


    void HLL_FLUX( void ) ;
    void HLLC_FLUX( void ) ;
    void ESTIME( void ) ;
    void SAMPLE( double ) ;       
    double GUESSP( void ) ;   
    double F_NR( double, string ) ;
    double dF_NR( double, string ) ; 
    VECT_D FLUX_FUNCTION( VECT_D const & ) ; 
    VECT_D FORCE_ALPHA_Flux(const VECT_D& QL, const VECT_D& QR); 
    int Factorial( int n ) ;
    //TR 
    void Compute_Dmk( void ) ; 
    void PolynomialsTR( void ) ;
    void TR_Beta( void ) ; 
    void TR_Alpha( void ) ;
    void TR_Gamma( void ) ;
    void ExtractHistoryTR( void ) ; 
    void HighOrderTerms_TR1( int ) ;
    void TimeReconstruction_1( int ) ;
    double D_mk( int const, int const, int const ) ; 

    // new update by Yuechen
    void HighOrderTerms_TT_FORCEALPHA(int p);
    // void HighOrderTerms_HEOC(int p);
    void HighOrderTerms_HEOC_FORCEALPHA(int p);
    // void Fill_Q_DXY_side (int ps, bool left_side, amrex::Real* Q_DXY_side);
    void AllocateHEOCStorage();
    void ComputeSideTimeDerivatives_HEOC (int ps);
    void NumericalFluxGLPoints_HEOC (int ps);
    void NumericalFluxGLPoints_FORCEALPHA_HEOC(int ps);
    // new update by Yuechen

	// CK 

	void CK( void ) ;
	void CKOld( void ) ;
	void CKNew( void ) ;
	void CKNew2( void ) ;
    void CK_TR1( void ) ; 

	void CK1stDer_optimised( void ) ;
	void CK2ndDer_optimised( void ) ;
	void CK3rdDer_optimised( void ) ;
	void CK4thDer_optimised( void ) ;
	void CK5thDer_optimised( void ) ;    
	
	double CK5_rho(
        double Gamma, double u0, double u1, double u2, double u3, double u4,
        double u5, double u6, double u7, double u8, double u9, double u10,
        double u11, double u12, double u13, double u14, double u15, double u16,
        double u17, double u18, double u19, double u20, double u21, double u22,
        double u23, double u24, double u25, double u26, double u27, double u28,
        double u29, double u30, double u31, double u32, double u33, double u34,
        double u35, double u36, double u37, double u38, double u39, double u40,
        double u41, double u42, double u43, double u44, double u45, double u46,
        double u47, double u48, double u49, double u50, double u51, double u52,
        double u53, double u54, double u55, double u56, double u57, double u58,
        double u59, double u60, double u61, double u62, double u63, double u64,
        double u65, double u66, double u67, double u68, double u69, double u70,
        double u71, double u72, double u73, double u74, double u75, double u76,
        double u77, double u78, double u79, double u80, double u81, double u82,
        double u83, double Gamma_pow2, double Gamma_pow3, double Gamma_pow4, double Gamma_pow5, double u0_pow10, double u0_pow11,
        double u0_pow2, double u0_pow3, double u0_pow4, double u0_pow5, double u0_pow6, double u0_pow7,
        double u0_pow8, double u0_pow9, double u1_pow2, double u1_pow3, double u1_pow4, double u1_pow5,
        double u1_pow6, double u1_pow7, double u10_pow2, double u10_pow3, double u10_pow4, double u10_pow5,
        double u11_pow2, double u11_pow3, double u12_pow2, double u13_pow2, double u14_pow2, double u15_pow2,
        double u16_pow2, double u17_pow2, double u18_pow2, double u19_pow2, double u2_pow2, double u2_pow3,
        double u2_pow4, double u2_pow5, double u2_pow6, double u2_pow7, double u20_pow2, double u21_pow2,
        double u22_pow2, double u23_pow2, double u3_pow2, double u3_pow3, double u4_pow2, double u4_pow3,
        double u4_pow4, double u4_pow5, double u5_pow2, double u5_pow3, double u5_pow4, double u5_pow5,
        double u6_pow2, double u6_pow3, double u6_pow4, double u6_pow5, double u7_pow2, double u7_pow3,
        double u8_pow2, double u8_pow3, double u8_pow4, double u8_pow5, double u9_pow2, double u9_pow3,
        double u9_pow4, double u9_pow5, double term1, double term3, double term4, double term6,
        double term8, double term10, double term17, double term27, double term28, double term29,
        double term30, double term31, double term36, double term77, double term95, double term97,
        double term101, double term124, double term166, double term204, double term214, double term222,
        double term234, double term309, double term328, double term329, double term332, double term365,
        double term368, double term381, double term394, double term475, double term610, double term612,
        double term613, double term679, double term696, double term708, double term714, double term715,
        double term741, double term743, double term781, double term796, double term817, double term876,
        double term877, double term908, double term970, double term981, double term987, double term1001,
        double term1032, double term1037, double term1042, double term1083, double term1084, double term1096,
        double term1102, double term1105, double term1134, double term1154, double term1174, double term1181,
        double term1252, double term1257, double term1304, double term1338, double term1347, double term1416,
        double term1423, double term1433, double term1474, double term1518, double term1520, double term1522,
        double term1524, double term1528, double term1530, double term1534, double term1538, double term1543,
        double term1551, double term1556, double term1557, double term1579, double term1582, double term1588,
        double term1589, double term1591, double term1601, double term1606, double term1608, double term1611,
        double term1621, double term1625, double term1651, double term1659, double term1685, double term1687,
        double term1689, double term1690, double term1694, double term1701, double term1707, double term1728,
        double term1741, double term1780, double term1802, double term1812, double term1815, double term1821,
        double term1825, double term1833, double term1860, double term1864, double term1867, double term1877,
        double term1881, double term1892, double term1898, double term1904, double term1961, double term1964,
        double term1972, double term2008, double term2176, double term2232, double term2235, double term2253,
        double term2279, double term2297, double term2305, double term2316, double term2333, double term2353,
        double term2603, double term2604, double term2609, double term2680, double term2686, double term2750,
        double term2783, double term2809, double term2836, double term2840, double term2849, double term2866,
        double term2912, double term2939, double term3056, double term3062, double term3073, double term3110,
        double term3161, double term3162, double term3166, double term3171, double term3173, double term3194,
        double term3222, double term3225, double term3227, double term3231, double term3287, double term3319,
        double term3378, double term3463, double term3492, double term3496, double term3501, double term3504,
        double term3526, double term3548, double term3551, double term3602, double term3634, double term3635,
        double term3652, double term3655, double term3657, double term3705, double term3954, double term3968,
        double term3970, double term3987, double term4052, double term4054, double term4065, double term4093,
        double term4116, double term4118, double term4217, double term4320, double term4337, double term4377,
        double term4434, double term4598, double term4666, double term4676, double term4848, double term4872,
        double term4902, double term4907, double term4943, double term4952, double term5034, double term5081,
        double term5135, double term5148, double term5168, double term5171, double term5191, double term5218,
        double term5227, double term5295, double term5342, double term5343, double term5345, double term5375,
        double term5386, double term5435, double term5647, double term6003, double term6006, double term6010,
        double term6013, double term6024, double term6048, double term6056, double term6059, double term6105,
        double term6162, double term6206, double term6209, double term6211, double term6257, double term6258,
        double term6322, double term6410, double term6436, double term6450, double term6487, double term6525,
        double term6534, double term6539, double term6595, double term6619, double term6673, double term6879,
        double term7026, double term7034, double term7113, double term7147, double term7149, double term7209,
        double term7234, double term7235, double term7238, double term7247, double term7257, double term7261,
        double term7262, double term7369, double term7373, double term7396, double term7527, double term7559,
        double term7688, double term7699, double term7746, double term7816, double term7850, double term7882,
        double term7894, double term8202, double term8224, double term8383, double term8393, double term8400,
        double term8442, double term8478, double term8504, double term8505, double term8534, double term8594,
        double term8595, double term8631, double term8641, double term8767, double term8804, double term8815,
        double term8829, double term8839, double term8857, double term8923, double term8963, double term9008,
        double term9020, double term9045, double term9073, double term9079, double term9208, double term9239,
        double term9246, double term9247, double term9328, double term9501, double term9533, double term9539,
        double term9659, double term9681, double term9689, double term9714, double term9793, double term9806,
        double term9862, double term9870, double term9941, double term10018, double term10172, double term10278,
        double term10280, double term10594, double term10602, double term10815, double term10829, double term10838,
        double term10858, double term10859, double term10877, double term10878, double term10900, double term11011,
        double term11251, double term11262, double term11288, double term11292, double term11403, double term11688,
        double term11734, double term11929, double term12038, double term12242, double term12288, double term12301,
        double term12342, double term12695, double term12698, double term12851, double term12893, double term13033,
        double term13205, double term13376, double term13393, double term13423, double term13594, double term13658,
        double term13695, double term13821, double term13931, double term13992, double term14040, double term14135,
        double term14141, double term14154, double term14211, double term14241, double term14360, double term14439,
        double term14547, double term14550, double term14731, double term14850, double term15390, double term15460,
        double term15570, double term15646, double term16050, double term16079, double term16351, double term16356,
        double term16459, double term16463, double term16525, double term16726, double term16816, double term17253,
        double term17517, double term17957, double term19388, double term19628, double term20109, double term20763,
        double term21199, double term21877, double term21879, double term23093, double term23481, double term24230);


		double CK5_momx(
        double Gamma, double u0, double u1, double u2, double u3, double u4,
        double u5, double u6, double u7, double u8, double u9, double u10,
        double u11, double u12, double u13, double u14, double u15, double u16,
        double u17, double u18, double u19, double u20, double u21, double u22,
        double u23, double u24, double u25, double u26, double u27, double u28,
        double u29, double u30, double u31, double u32, double u33, double u34,
        double u35, double u36, double u37, double u38, double u39, double u40,
        double u41, double u42, double u43, double u44, double u45, double u46,
        double u47, double u48, double u49, double u50, double u51, double u52,
        double u53, double u54, double u55, double u56, double u57, double u58,
        double u59, double u60, double u61, double u62, double u63, double u64,
        double u65, double u66, double u67, double u68, double u69, double u70,
        double u71, double u72, double u73, double u74, double u75, double u76,
        double u77, double u78, double u79, double u80, double u81, double u82,
        double u83, double Gamma_pow2, double Gamma_pow3, double Gamma_pow4, double Gamma_pow5, double u0_pow10, double u0_pow11,
        double u0_pow2, double u0_pow3, double u0_pow4, double u0_pow5, double u0_pow6, double u0_pow7,
        double u0_pow8, double u0_pow9, double u1_pow2, double u1_pow3, double u1_pow4, double u1_pow5,
        double u1_pow6, double u1_pow7, double u10_pow2, double u10_pow3, double u10_pow4, double u10_pow5,
        double u11_pow2, double u11_pow3, double u12_pow2, double u13_pow2, double u14_pow2, double u15_pow2,
        double u16_pow2, double u17_pow2, double u18_pow2, double u19_pow2, double u2_pow2, double u2_pow3,
        double u2_pow4, double u2_pow5, double u2_pow6, double u2_pow7, double u20_pow2, double u21_pow2,
        double u22_pow2, double u23_pow2, double u3_pow2, double u3_pow3, double u4_pow2, double u4_pow3,
        double u4_pow4, double u4_pow5, double u5_pow2, double u5_pow3, double u5_pow4, double u5_pow5,
        double u6_pow2, double u6_pow3, double u6_pow4, double u6_pow5, double u7_pow2, double u7_pow3,
        double u8_pow2, double u8_pow3, double u8_pow4, double u8_pow5, double u9_pow2, double u9_pow3,
        double u9_pow4, double u9_pow5, double term1, double term3, double term4, double term6,
        double term8, double term10, double term17, double term27, double term28, double term29,
        double term30, double term31, double term36, double term77, double term95, double term97,
        double term101, double term124, double term166, double term204, double term214, double term222,
        double term234, double term309, double term328, double term329, double term332, double term365,
        double term368, double term381, double term394, double term475, double term610, double term612,
        double term613, double term679, double term696, double term708, double term714, double term715,
        double term741, double term743, double term781, double term796, double term817, double term876,
        double term877, double term908, double term970, double term981, double term987, double term1001,
        double term1032, double term1037, double term1042, double term1083, double term1084, double term1096,
        double term1102, double term1105, double term1134, double term1154, double term1174, double term1181,
        double term1252, double term1257, double term1304, double term1338, double term1347, double term1416,
        double term1423, double term1433, double term1474, double term1518, double term1520, double term1522,
        double term1524, double term1528, double term1530, double term1534, double term1538, double term1543,
        double term1551, double term1556, double term1557, double term1579, double term1582, double term1588,
        double term1589, double term1591, double term1601, double term1606, double term1608, double term1611,
        double term1621, double term1625, double term1651, double term1659, double term1685, double term1687,
        double term1689, double term1690, double term1694, double term1701, double term1707, double term1728,
        double term1741, double term1780, double term1802, double term1812, double term1815, double term1821,
        double term1825, double term1833, double term1860, double term1864, double term1867, double term1877,
        double term1881, double term1892, double term1898, double term1904, double term1961, double term1964,
        double term1972, double term2008, double term2176, double term2232, double term2235, double term2253,
        double term2279, double term2297, double term2305, double term2316, double term2333, double term2353,
        double term2603, double term2604, double term2609, double term2680, double term2686, double term2750,
        double term2783, double term2809, double term2836, double term2840, double term2849, double term2866,
        double term2912, double term2939, double term3056, double term3062, double term3073, double term3110,
        double term3161, double term3162, double term3166, double term3171, double term3173, double term3194,
        double term3222, double term3225, double term3227, double term3231, double term3287, double term3319,
        double term3378, double term3463, double term3492, double term3496, double term3501, double term3504,
        double term3526, double term3548, double term3551, double term3602, double term3634, double term3635,
        double term3652, double term3655, double term3657, double term3705, double term3954, double term3968,
        double term3970, double term3987, double term4052, double term4054, double term4065, double term4093,
        double term4116, double term4118, double term4217, double term4320, double term4337, double term4377,
        double term4434, double term4598, double term4666, double term4676, double term4848, double term4872,
        double term4902, double term4907, double term4943, double term4952, double term5034, double term5081,
        double term5135, double term5148, double term5168, double term5171, double term5191, double term5218,
        double term5227, double term5295, double term5342, double term5343, double term5345, double term5375,
        double term5386, double term5435, double term5647, double term6003, double term6006, double term6010,
        double term6013, double term6024, double term6048, double term6056, double term6059, double term6105,
        double term6162, double term6206, double term6209, double term6211, double term6257, double term6258,
        double term6322, double term6410, double term6436, double term6450, double term6487, double term6525,
        double term6534, double term6539, double term6595, double term6619, double term6673, double term6879,
        double term7026, double term7034, double term7113, double term7147, double term7149, double term7209,
        double term7234, double term7235, double term7238, double term7247, double term7257, double term7261,
        double term7262, double term7369, double term7373, double term7396, double term7527, double term7559,
        double term7688, double term7699, double term7746, double term7816, double term7850, double term7882,
        double term7894, double term8202, double term8224, double term8383, double term8393, double term8400,
        double term8442, double term8478, double term8504, double term8505, double term8534, double term8594,
        double term8595, double term8631, double term8641, double term8767, double term8804, double term8815,
        double term8829, double term8839, double term8857, double term8923, double term8963, double term9008,
        double term9020, double term9045, double term9073, double term9079, double term9208, double term9239,
        double term9246, double term9247, double term9328, double term9501, double term9533, double term9539,
        double term9659, double term9681, double term9689, double term9714, double term9793, double term9806,
        double term9862, double term9870, double term9941, double term10018, double term10172, double term10278,
        double term10280, double term10594, double term10602, double term10815, double term10829, double term10838,
        double term10858, double term10859, double term10877, double term10878, double term10900, double term11011,
        double term11251, double term11262, double term11288, double term11292, double term11403, double term11688,
        double term11734, double term11929, double term12038, double term12242, double term12288, double term12301,
        double term12342, double term12695, double term12698, double term12851, double term12893, double term13033,
        double term13205, double term13376, double term13393, double term13423, double term13594, double term13658,
        double term13695, double term13821, double term13931, double term13992, double term14040, double term14135,
        double term14141, double term14154, double term14211, double term14241, double term14360, double term14439,
        double term14547, double term14550, double term14731, double term14850, double term15390, double term15460,
        double term15570, double term15646, double term16050, double term16079, double term16351, double term16356,
        double term16459, double term16463, double term16525, double term16726, double term16816, double term17253,
        double term17517, double term17957, double term19388, double term19628, double term20109, double term20763,
        double term21199, double term21877, double term21879, double term23093, double term23481, double term24230);

		double CK5_momy(
        double Gamma, double u0, double u1, double u2, double u3, double u4,
        double u5, double u6, double u7, double u8, double u9, double u10,
        double u11, double u12, double u13, double u14, double u15, double u16,
        double u17, double u18, double u19, double u20, double u21, double u22,
        double u23, double u24, double u25, double u26, double u27, double u28,
        double u29, double u30, double u31, double u32, double u33, double u34,
        double u35, double u36, double u37, double u38, double u39, double u40,
        double u41, double u42, double u43, double u44, double u45, double u46,
        double u47, double u48, double u49, double u50, double u51, double u52,
        double u53, double u54, double u55, double u56, double u57, double u58,
        double u59, double u60, double u61, double u62, double u63, double u64,
        double u65, double u66, double u67, double u68, double u69, double u70,
        double u71, double u72, double u73, double u74, double u75, double u76,
        double u77, double u78, double u79, double u80, double u81, double u82,
        double u83, double Gamma_pow2, double Gamma_pow3, double Gamma_pow4, double Gamma_pow5, double u0_pow10, double u0_pow11,
        double u0_pow2, double u0_pow3, double u0_pow4, double u0_pow5, double u0_pow6, double u0_pow7,
        double u0_pow8, double u0_pow9, double u1_pow2, double u1_pow3, double u1_pow4, double u1_pow5,
        double u1_pow6, double u1_pow7, double u10_pow2, double u10_pow3, double u10_pow4, double u10_pow5,
        double u11_pow2, double u11_pow3, double u12_pow2, double u13_pow2, double u14_pow2, double u15_pow2,
        double u16_pow2, double u17_pow2, double u18_pow2, double u19_pow2, double u2_pow2, double u2_pow3,
        double u2_pow4, double u2_pow5, double u2_pow6, double u2_pow7, double u20_pow2, double u21_pow2,
        double u22_pow2, double u23_pow2, double u3_pow2, double u3_pow3, double u4_pow2, double u4_pow3,
        double u4_pow4, double u4_pow5, double u5_pow2, double u5_pow3, double u5_pow4, double u5_pow5,
        double u6_pow2, double u6_pow3, double u6_pow4, double u6_pow5, double u7_pow2, double u7_pow3,
        double u8_pow2, double u8_pow3, double u8_pow4, double u8_pow5, double u9_pow2, double u9_pow3,
        double u9_pow4, double u9_pow5, double term1, double term3, double term4, double term6,
        double term8, double term10, double term17, double term27, double term28, double term29,
        double term30, double term31, double term36, double term77, double term95, double term97,
        double term101, double term124, double term166, double term204, double term214, double term222,
        double term234, double term309, double term328, double term329, double term332, double term365,
        double term368, double term381, double term394, double term475, double term610, double term612,
        double term613, double term679, double term696, double term708, double term714, double term715,
        double term741, double term743, double term781, double term796, double term817, double term876,
        double term877, double term908, double term970, double term981, double term987, double term1001,
        double term1032, double term1037, double term1042, double term1083, double term1084, double term1096,
        double term1102, double term1105, double term1134, double term1154, double term1174, double term1181,
        double term1252, double term1257, double term1304, double term1338, double term1347, double term1416,
        double term1423, double term1433, double term1474, double term1518, double term1520, double term1522,
        double term1524, double term1528, double term1530, double term1534, double term1538, double term1543,
        double term1551, double term1556, double term1557, double term1579, double term1582, double term1588,
        double term1589, double term1591, double term1601, double term1606, double term1608, double term1611,
        double term1621, double term1625, double term1651, double term1659, double term1685, double term1687,
        double term1689, double term1690, double term1694, double term1701, double term1707, double term1728,
        double term1741, double term1780, double term1802, double term1812, double term1815, double term1821,
        double term1825, double term1833, double term1860, double term1864, double term1867, double term1877,
        double term1881, double term1892, double term1898, double term1904, double term1961, double term1964,
        double term1972, double term2008, double term2176, double term2232, double term2235, double term2253,
        double term2279, double term2297, double term2305, double term2316, double term2333, double term2353,
        double term2603, double term2604, double term2609, double term2680, double term2686, double term2750,
        double term2783, double term2809, double term2836, double term2840, double term2849, double term2866,
        double term2912, double term2939, double term3056, double term3062, double term3073, double term3110,
        double term3161, double term3162, double term3166, double term3171, double term3173, double term3194,
        double term3222, double term3225, double term3227, double term3231, double term3287, double term3319,
        double term3378, double term3463, double term3492, double term3496, double term3501, double term3504,
        double term3526, double term3548, double term3551, double term3602, double term3634, double term3635,
        double term3652, double term3655, double term3657, double term3705, double term3954, double term3968,
        double term3970, double term3987, double term4052, double term4054, double term4065, double term4093,
        double term4116, double term4118, double term4217, double term4320, double term4337, double term4377,
        double term4434, double term4598, double term4666, double term4676, double term4848, double term4872,
        double term4902, double term4907, double term4943, double term4952, double term5034, double term5081,
        double term5135, double term5148, double term5168, double term5171, double term5191, double term5218,
        double term5227, double term5295, double term5342, double term5343, double term5345, double term5375,
        double term5386, double term5435, double term5647, double term6003, double term6006, double term6010,
        double term6013, double term6024, double term6048, double term6056, double term6059, double term6105,
        double term6162, double term6206, double term6209, double term6211, double term6257, double term6258,
        double term6322, double term6410, double term6436, double term6450, double term6487, double term6525,
        double term6534, double term6539, double term6595, double term6619, double term6673, double term6879,
        double term7026, double term7034, double term7113, double term7147, double term7149, double term7209,
        double term7234, double term7235, double term7238, double term7247, double term7257, double term7261,
        double term7262, double term7369, double term7373, double term7396, double term7527, double term7559,
        double term7688, double term7699, double term7746, double term7816, double term7850, double term7882,
        double term7894, double term8202, double term8224, double term8383, double term8393, double term8400,
        double term8442, double term8478, double term8504, double term8505, double term8534, double term8594,
        double term8595, double term8631, double term8641, double term8767, double term8804, double term8815,
        double term8829, double term8839, double term8857, double term8923, double term8963, double term9008,
        double term9020, double term9045, double term9073, double term9079, double term9208, double term9239,
        double term9246, double term9247, double term9328, double term9501, double term9533, double term9539,
        double term9659, double term9681, double term9689, double term9714, double term9793, double term9806,
        double term9862, double term9870, double term9941, double term10018, double term10172, double term10278,
        double term10280, double term10594, double term10602, double term10815, double term10829, double term10838,
        double term10858, double term10859, double term10877, double term10878, double term10900, double term11011,
        double term11251, double term11262, double term11288, double term11292, double term11403, double term11688,
        double term11734, double term11929, double term12038, double term12242, double term12288, double term12301,
        double term12342, double term12695, double term12698, double term12851, double term12893, double term13033,
        double term13205, double term13376, double term13393, double term13423, double term13594, double term13658,
        double term13695, double term13821, double term13931, double term13992, double term14040, double term14135,
        double term14141, double term14154, double term14211, double term14241, double term14360, double term14439,
        double term14547, double term14550, double term14731, double term14850, double term15390, double term15460,
        double term15570, double term15646, double term16050, double term16079, double term16351, double term16356,
        double term16459, double term16463, double term16525, double term16726, double term16816, double term17253,
        double term17517, double term17957, double term19388, double term19628, double term20109, double term20763,
        double term21199, double term21877, double term21879, double term23093, double term23481, double term24230);

		double CK5_Ene(
        double Gamma, double u0, double u1, double u2, double u3, double u4,
        double u5, double u6, double u7, double u8, double u9, double u10,
        double u11, double u12, double u13, double u14, double u15, double u16,
        double u17, double u18, double u19, double u20, double u21, double u22,
        double u23, double u24, double u25, double u26, double u27, double u28,
        double u29, double u30, double u31, double u32, double u33, double u34,
        double u35, double u36, double u37, double u38, double u39, double u40,
        double u41, double u42, double u43, double u44, double u45, double u46,
        double u47, double u48, double u49, double u50, double u51, double u52,
        double u53, double u54, double u55, double u56, double u57, double u58,
        double u59, double u60, double u61, double u62, double u63, double u64,
        double u65, double u66, double u67, double u68, double u69, double u70,
        double u71, double u72, double u73, double u74, double u75, double u76,
        double u77, double u78, double u79, double u80, double u81, double u82,
        double u83, double Gamma_pow2, double Gamma_pow3, double Gamma_pow4, double Gamma_pow5, double u0_pow10, double u0_pow11,
        double u0_pow2, double u0_pow3, double u0_pow4, double u0_pow5, double u0_pow6, double u0_pow7,
        double u0_pow8, double u0_pow9, double u1_pow2, double u1_pow3, double u1_pow4, double u1_pow5,
        double u1_pow6, double u1_pow7, double u10_pow2, double u10_pow3, double u10_pow4, double u10_pow5,
        double u11_pow2, double u11_pow3, double u12_pow2, double u13_pow2, double u14_pow2, double u15_pow2,
        double u16_pow2, double u17_pow2, double u18_pow2, double u19_pow2, double u2_pow2, double u2_pow3,
        double u2_pow4, double u2_pow5, double u2_pow6, double u2_pow7, double u20_pow2, double u21_pow2,
        double u22_pow2, double u23_pow2, double u3_pow2, double u3_pow3, double u4_pow2, double u4_pow3,
        double u4_pow4, double u4_pow5, double u5_pow2, double u5_pow3, double u5_pow4, double u5_pow5,
        double u6_pow2, double u6_pow3, double u6_pow4, double u6_pow5, double u7_pow2, double u7_pow3,
        double u8_pow2, double u8_pow3, double u8_pow4, double u8_pow5, double u9_pow2, double u9_pow3,
        double u9_pow4, double u9_pow5, double term1, double term3, double term4, double term6,
        double term8, double term10, double term17, double term27, double term28, double term29,
        double term30, double term31, double term36, double term77, double term95, double term97,
        double term101, double term124, double term166, double term204, double term214, double term222,
        double term234, double term309, double term328, double term329, double term332, double term365,
        double term368, double term381, double term394, double term475, double term610, double term612,
        double term613, double term679, double term696, double term708, double term714, double term715,
        double term741, double term743, double term781, double term796, double term817, double term876,
        double term877, double term908, double term970, double term981, double term987, double term1001,
        double term1032, double term1037, double term1042, double term1083, double term1084, double term1096,
        double term1102, double term1105, double term1134, double term1154, double term1174, double term1181,
        double term1252, double term1257, double term1304, double term1338, double term1347, double term1416,
        double term1423, double term1433, double term1474, double term1518, double term1520, double term1522,
        double term1524, double term1528, double term1530, double term1534, double term1538, double term1543,
        double term1551, double term1556, double term1557, double term1579, double term1582, double term1588,
        double term1589, double term1591, double term1601, double term1606, double term1608, double term1611,
        double term1621, double term1625, double term1651, double term1659, double term1685, double term1687,
        double term1689, double term1690, double term1694, double term1701, double term1707, double term1728,
        double term1741, double term1780, double term1802, double term1812, double term1815, double term1821,
        double term1825, double term1833, double term1860, double term1864, double term1867, double term1877,
        double term1881, double term1892, double term1898, double term1904, double term1961, double term1964,
        double term1972, double term2008, double term2176, double term2232, double term2235, double term2253,
        double term2279, double term2297, double term2305, double term2316, double term2333, double term2353,
        double term2603, double term2604, double term2609, double term2680, double term2686, double term2750,
        double term2783, double term2809, double term2836, double term2840, double term2849, double term2866,
        double term2912, double term2939, double term3056, double term3062, double term3073, double term3110,
        double term3161, double term3162, double term3166, double term3171, double term3173, double term3194,
        double term3222, double term3225, double term3227, double term3231, double term3287, double term3319,
        double term3378, double term3463, double term3492, double term3496, double term3501, double term3504,
        double term3526, double term3548, double term3551, double term3602, double term3634, double term3635,
        double term3652, double term3655, double term3657, double term3705, double term3954, double term3968,
        double term3970, double term3987, double term4052, double term4054, double term4065, double term4093,
        double term4116, double term4118, double term4217, double term4320, double term4337, double term4377,
        double term4434, double term4598, double term4666, double term4676, double term4848, double term4872,
        double term4902, double term4907, double term4943, double term4952, double term5034, double term5081,
        double term5135, double term5148, double term5168, double term5171, double term5191, double term5218,
        double term5227, double term5295, double term5342, double term5343, double term5345, double term5375,
        double term5386, double term5435, double term5647, double term6003, double term6006, double term6010,
        double term6013, double term6024, double term6048, double term6056, double term6059, double term6105,
        double term6162, double term6206, double term6209, double term6211, double term6257, double term6258,
        double term6322, double term6410, double term6436, double term6450, double term6487, double term6525,
        double term6534, double term6539, double term6595, double term6619, double term6673, double term6879,
        double term7026, double term7034, double term7113, double term7147, double term7149, double term7209,
        double term7234, double term7235, double term7238, double term7247, double term7257, double term7261,
        double term7262, double term7369, double term7373, double term7396, double term7527, double term7559,
        double term7688, double term7699, double term7746, double term7816, double term7850, double term7882,
        double term7894, double term8202, double term8224, double term8383, double term8393, double term8400,
        double term8442, double term8478, double term8504, double term8505, double term8534, double term8594,
        double term8595, double term8631, double term8641, double term8767, double term8804, double term8815,
        double term8829, double term8839, double term8857, double term8923, double term8963, double term9008,
        double term9020, double term9045, double term9073, double term9079, double term9208, double term9239,
        double term9246, double term9247, double term9328, double term9501, double term9533, double term9539,
        double term9659, double term9681, double term9689, double term9714, double term9793, double term9806,
        double term9862, double term9870, double term9941, double term10018, double term10172, double term10278,
        double term10280, double term10594, double term10602, double term10815, double term10829, double term10838,
        double term10858, double term10859, double term10877, double term10878, double term10900, double term11011,
        double term11251, double term11262, double term11288, double term11292, double term11403, double term11688,
        double term11734, double term11929, double term12038, double term12242, double term12288, double term12301,
        double term12342, double term12695, double term12698, double term12851, double term12893, double term13033,
        double term13205, double term13376, double term13393, double term13423, double term13594, double term13658,
        double term13695, double term13821, double term13931, double term13992, double term14040, double term14135,
        double term14141, double term14154, double term14211, double term14241, double term14360, double term14439,
        double term14547, double term14550, double term14731, double term14850, double term15390, double term15460,
        double term15570, double term15646, double term16050, double term16079, double term16351, double term16356,
        double term16459, double term16463, double term16525, double term16726, double term16816, double term17253,
        double term17517, double term17957, double term19388, double term19628, double term20109, double term20763,
        double term21199, double term21877, double term21879, double term23093, double term23481, double term24230);
    			      
};

// Lambda functions

const auto B1_f = [](double G1, double Dt1, double dt) -> Eigen::Matrix2d 
{
    if (G1 == 0.0 || Dt1 == 0.0) {
        throw std::domain_error("B1_f: G1 and Dt1 must be non-zero.");
    }
    const double factor = (dt * dt) / ((Dt1 * Dt1) * (G1 * G1));
    Eigen::Matrix2d K;
    K << 1.0, -1.0,
        -1.0,  1.0;
    return factor * K;	
};

const auto B2_f = [](double g1, double g2, double Dt, double dt) -> Eigen::Matrix3d 
{
    // Guard against divide-by-zero
    if (Dt == 0.0)                    throw std::domain_error("B2_f: Dt must be non-zero.");
    if (g1 == 0.0 || g2 == 0.0)       throw std::domain_error("B2_f: G1 and G2 must be non-zero.");
    if (g1 + g2 == 0.0)               throw std::domain_error("B2_f: G1+G2 must be non-zero.");

    // Handy shorthands (avoid pow for speed/accuracy)
    const double dt2 = dt*dt;
    const double dt3 = dt2*dt;
    const double dt4 = dt2*dt2;

    const double Dt2 = Dt*Dt;
    const double Dt4 = Dt2*Dt2;

    const double g1s  = g1*g1;
    const double g2s  = g2*g2;
    const double g12  = g1 + g2;
    const double g12s = g12*g12;

    Eigen::Matrix3d B2 = Eigen::Matrix3d::Zero();

    // Fill the entries that are explicitly defined in your MATLAB code
    // B2(1,1)
    B2(0,0) = ( (16.0*dt4)/3.0 + Dt2*dt2*(2.0*g1 + g2)*(2.0*g1 + g2) + 2.0*Dt*dt3*(2.0*g1 + g2) )
            / ( Dt4 * g1s * g12s );

    // B2(1,2)
    B2(0,1) = - ( Dt*(3.0*dt3*g1 + 2.0*dt3*g2)
                + (16.0*dt4)/3.0
                + Dt2*dt2*(2.0*g1s + 3.0*g1*g2 + g2s) )
            / ( Dt4 * g1s * g2 * g12 );

    // B2(1,3)
    B2(0,2) = ( g1*(2.0*g1 + g2)*Dt2*dt2
            + (3.0*g1 + g2)*Dt*dt3
            + (16.0*dt4)/3.0 )
            / ( Dt4 * g1 * g2 * g12s );

    // B2(2,2)
    B2(1,1) = ( Dt*(2.0*dt3*g1 + 2.0*dt3*g2)
            + (16.0*dt4)/3.0
            + Dt2*dt2*(g1s + 2.0*g1*g2 + g2s) )
            / ( Dt4 * g1s * g2s );

    // B2(2,3)
    B2(1,2) = - dt2/(Dt2 * g2s)
            - ( (16.0*dt4)/3.0 + Dt*(2.0*g1 + g2)*dt3 )
                / ( Dt4 * g1 * g2s * g12 );

    // B2(3,3)
    B2(2,2) = ( dt2*( 3.0*Dt2*g1s + 6.0*Dt*dt*g1 + 16.0*dt2 ) )
            / ( 3.0 * Dt4 * g2s * g12s );

    return B2;
};

const auto B3_f = [](double g1, double g2, double g3, double Dt, double dt) -> Eigen::Matrix4d 
{
    // Basic guards to avoid zero denominators seen in formulas
    if (Dt == 0.0)                     throw std::domain_error("B3_f: Dt must be non-zero.");
    if (g1 == 0.0 || g2 == 0.0 || g3 == 0.0)
        throw std::domain_error("B3_f: 	G1, G2, G3 must be non-zero.");
    
    const double g12   = g1 + g2;
    const double g23   = g2 + g3;
    const double g123  = g1 + g2 + g3;
    if (g12 == 0.0 || g23 == 0.0 || g123 == 0.0)
        throw std::domain_error("B3_f: (G1+G2), (G2+G3), and (G1+G2+G3) must be non-zero.");

    // Powers (avoid std::pow for speed/clarity)
    const double dt2 = dt*dt, dt3 = dt2*dt, dt4 = dt2*dt2, dt5 = dt2*dt3, dt6 = dt3*dt3;
    const double Dt2 = Dt*Dt, Dt3 = Dt2*Dt, Dt4 = Dt2*Dt2, Dt5 = Dt2*Dt3, Dt6 = Dt3*Dt3;

    const double g1s = g1*g1, g2s = g2*g2, g3s = g3*g3;

    Eigen::Matrix4d B3 = Eigen::Matrix4d::Zero();

    // ---- B3(1,1) [0,0] ----
    {
        const double S = 3.0*g1s + 4.0*g1*g2 + 2.0*g3*g1 + g2s + g3*g2;
        const double num =
            (249.0*dt6)/5.0
        + (2.0*Dt2*dt4*(81.0*g1s + 108.0*g1*g2 + 54.0*g1*g3 + 35.0*g2s + 35.0*g2*g3 + 8.0*g3s))/3.0
        + 2.0*Dt3*dt3*( 9.0*g1*g1*g1 + 18.0*g1s*g2 + 9.0*g1s*g3
                        + 11.0*g1*g2s + 11.0*g1*g2*g3 + 2.0*g1*g3s
                        + 2.0*g2*g2*g2 + 3.0*g2s*g3 + g2*g3s )
        + 15.0*Dt*dt5*(3.0*g1 + 2.0*g2 + g3)
        + Dt4*dt2*S*S;
        const double den = Dt6 * (g1s) * (g12*g12) * (g123*g123);
        B3(0,0) = num / den;
    }

    // ---- B3(1,2) [0,1] ----
    {
        const double numA =
            (249.0*dt6)/5.0
        + (15.0*Dt*dt5*(3.0*g1 + 2.0*g2))/2.0
        + (Dt2*dt4*(35.0*g1s + 51.0*g1*g2 + 16.0*g2s))/3.0
        + Dt3*dt3*g1*(g12*g12);
        const double denA = Dt6 * (g1*g1*g1) * g2 * g12 * g123;

        const double numB =
            (249.0*dt6)/5.0
        + (15.0*Dt*dt5*(5.0*g1 + 2.0*g2))/2.0
        + (Dt2*dt4*(108.0*g1s + 89.0*g1*g2 + 16.0*g2s))/3.0
        + Dt3*dt3*g1*(9.0*g1s + 11.0*g1*g2 + 3.0*g2s)
        + Dt4*dt2*(g1s)*(3.0*g1s + 5.0*g1*g2 + 2.0*g2s);
        const double denB = Dt6 * (g1*g1*g1) * g2 * g12 * g23;

        const double numC =
            dt2*( 6.0*Dt2*g1s + 9.0*Dt2*g1*g2 + 3.0*Dt2*g2s
                + 9.0*Dt*dt*g1 + 6.0*Dt*dt*g2 + 16.0*dt2 );
        const double denC = 3.0 * Dt4 * g1s * g2 * g12;

        B3(0,1) =  (numA/denA) - (numB/denB) - (numC/denC);
    }

    // ---- B3(1,3) [0,2] ----
    {
        const double num =
            Dt*( (45.0*dt5*g2)/2.0 + dt2*((75.0*dt3*g1)/2.0 + 15.0*dt3*g3) )
        + Dt2*( g2*((127.0*dt4*g1)/3.0 + 17.0*dt4*g3)
                + 36.0*dt4*g1s + (35.0*dt4*g2s)/3.0 + (16.0*dt4*g3s)/3.0 + (89.0*dt4*g1*g3)/3.0 )
        + Dt3*( dt3*g2*g2*g2
                + dt2*( 9.0*dt*g1*g1*g1 + 11.0*dt*g1*g1*g3 + 3.0*dt*g1*g3*g3 )
                + dt2*g2*( 16.0*dt*g1s + 11.0*dt*g1*g3 + dt*g3s )
                + dt2*g2s*( 8.0*dt*g1 + 2.0*dt*g3 ) )
        + Dt4*( g1*dt2*g2*g2*g2
                + (5.0*g1s + 2.0*g3*g1)*dt2*g2*g2
                + (7.0*g1*g1*g1 + 7.0*g1*g1*g3 + g1*g3s)*dt2*g2
                + (3.0*g1*g1*g1*g1 + 5.0*g1*g1*g1*g3 + 2.0*g1s*g3s)*dt2 )
        + (249.0*dt6)/5.0;
        const double den = Dt6 * g1 * g2 * g3 * (g12*g12) * g123;
        B3(0,2) = num / den;
    }

    // ---- B3(1,4) [0,3] ----
    {
        const double num =
            Dt4*( dt2*(3.0*g1*g1*g1*g1 + 7.0*g1*g1*g1*g2 + 5.0*g1s*g2s + g1*g2*g2*g2)
                + dt2*g3*(2.0*g1*g1*g1 + 3.0*g1s*g2 + g1*g2s) )
        + Dt2*( g3*((38.0*dt4*g1)/3.0 + (19.0*dt4*g2)/3.0)
                + 36.0*dt4*g1s + (35.0*dt4*g2s)/3.0 + (127.0*dt4*g1*g2)/3.0 )
        + Dt3*( dt2*(9.0*dt*g1*g1*g1 + 16.0*dt*g1s*g2 + 8.0*dt*g1*g2s + dt*g2*g2*g2)
                + dt2*g3*(5.0*dt*g1s + 5.0*dt*g1*g2 + dt*g2s) )
        + Dt*( (75.0*dt5*g1)/2.0 + (45.0*dt5*g2)/2.0 + (15.0*dt5*g3)/2.0 )
        + (249.0*dt6)/5.0;
        const double den = Dt6 * g1 * g3 * g12 * g23 * (g123*g123);
        B3(0,3) = - num / den;
    }

    // ---- B3(2,2) [1,1] ----
    {
        B3(1,1) =
            (249.0*dt6) / (5.0*Dt6*g1s*g2s*(g23*g23))
        + (15.0*dt5*(2.0*g1 + 2.0*g2 + g3)) / (Dt5*g1s*g2s*(g23*g23))
        + (2.0*dt4*(35.0*g1s + 70.0*g1*g2 + 35.0*g1*g3 + 35.0*g2s + 35.0*g2*g3 + 8.0*g3s))
            / (3.0*Dt4*g1s*g2s*(g23*g23))
        + (2.0*dt3*(g12)*(2.0*g1s + 4.0*g1*g2 + 3.0*g1*g3 + 2.0*g2s + 3.0*g2*g3 + g3s))
            / (Dt3*g1s*g2s*(g23*g23))
        + (dt2*(g12*g12)*(g123*g123)) / (Dt2*g1s*g2s*(g23*g23));
    }

    // ---- B3(2,3) [1,2] ----
    {
        const double t1 =  (dt2*(g123*g123)) / (Dt2*g2s*g3*(g23));
        const double t2 =  (249.0*dt6) / (5.0*Dt6*g1*g2s*g3*(g12)*(g23));
        const double t3 =  (dt3*( 4.0*g1*g1*g1 + 9.0*g1s*g2 + 6.0*g1s*g3
                                + 6.0*g1*g2s + 8.0*g1*g2*g3 + 2.0*g1*g3s
                                + g2*g2*g2 + 2.0*g2s*g3 + g2*g3s))
                        / (Dt3*g1*g2s*g3*(g12)*(g23));
        const double t4 =  (dt4*( 70.0*g1s + 105.0*g1*g2 + 70.0*g1*g3
                                + 35.0*g2s + 51.0*g2*g3 + 16.0*g3s))
                        / (3.0*Dt4*g1*g2s*g3*(g12)*(g23));
        const double t5 =  (15.0*dt5*(4.0*g1 + 3.0*g2 + 2.0*g3))
                        / (2.0*Dt5*g1*g2s*g3*(g12)*(g23));
        B3(1,2) = - (t1 + t2 + t3 + t4 + t5);
    }

    // ---- B3(2,4) [1,3] ----
    {
        const double num =
            Dt*( (15.0*dt5*g3)/2.0 + dt2*(30.0*dt3*g1 + (45.0*dt3*g2)/2.0) )
        + Dt3*( dt2*(4.0*dt*g1*g1*g1 + 9.0*dt*g1s*g2 + 6.0*dt*g1*g2s + dt*g2*g2*g2)
                + dt2*g3*(3.0*dt*g1s + 4.0*dt*g1*g2 + dt*g2s) )
        + Dt4*( dt2*(g1*g1*g1*g1 + 3.0*g1*g1*g1*g2 + 3.0*g1s*g2s + g1*g2*g2*g2)
                + dt2*g3*(g1*g1*g1 + 2.0*g1s*g2 + g1*g2s) )
        + Dt2*( dt2*( (70.0*dt2*g1s)/3.0 + 35.0*dt2*g1*g2 + (35.0*dt2*g2s)/3.0 )
                + dt2*g3*( (35.0*dt2*g1)/3.0 + (19.0*dt2*g2)/3.0 ) )
        + (249.0*dt6)/5.0;
        const double den = Dt6 * g1 * g2 * g3 * (g23*g23) * g123;
        B3(1,3) = num / den;
    }

    // ---- B3(3,3) [2,2] ----
    {
        B3(2,2) =
            (249.0*dt6) / (5.0*Dt6*g2s*g3s*(g12*g12))
        + (2.0*dt4*(35.0*g1s + 35.0*g1*g2 + 35.0*g1*g3 + 8.0*g2s + 16.0*g2*g3 + 8.0*g3s))
            / (3.0*Dt4*g2s*g3s*(g12*g12))
        + (15.0*dt5*(2.0*g1 + g2 + g3)) / (Dt5*g2s*g3s*(g12*g12))
        + (dt2*g1s*(g123*g123)) / (Dt2*g2s*g3s*(g12*g12))
        + (2.0*dt3*g1*( 2.0*g1s + 3.0*g1*g2 + 3.0*g1*g3 + g2s + 2.0*g2*g3 + g3s))
            / (Dt3*g2s*g3s*(g12*g12));
    }

    // ---- B3(3,4) [2,3] ----
    {
        const double num =
            Dt3*( dt2*(4.0*dt*g1*g1*g1 + 6.0*dt*g1s*g2 + 2.0*dt*g1*g2s)
                + dt2*g3*(3.0*dt*g1s + 2.0*dt*g2*g1) )
        + Dt4*( dt2*(g1*g1*g1*g1 + 2.0*g1*g1*g1*g2 + g1s*g2s)
                + dt2*g3*(g1*g1*g1 + g2*g1s) )
        + Dt*( 30.0*dt5*g1 + 15.0*dt5*g2 + (15.0*dt5*g3)/2.0 )
        + Dt2*( dt2*( (70.0*dt2*g1s)/3.0 + (70.0*dt2*g1*g2)/3.0 + (16.0*dt2*g2s)/3.0 )
                + dt2*g3*( (35.0*dt2*g1)/3.0 + (16.0*dt2*g2)/3.0 ) )
        + (249.0*dt6)/5.0;
        const double den = Dt6 * g2 * g3*g3 * g12 * g23 * g123;
        B3(2,3) = - num / den;
    }

    // ---- B3(4,4) [3,3] ----
    {
        const double num =
            Dt*( 30.0*dt5*g1 + 15.0*dt5*g2 )
        + Dt2*( (70.0*dt4*g1s)/3.0 + (70.0*dt4*g1*g2)/3.0 + (16.0*dt4*g2s)/3.0 )
        + (249.0*dt6)/5.0
        + Dt3*( 4.0*dt3*g1*g1*g1 + 6.0*dt3*g1s*g2 + 2.0*dt3*g1*g2s )
        + Dt4*dt2*( g1*g1*g1*g1 + 2.0*g1*g1*g1*g2 + g1s*g2s );
        const double den = Dt6 * g3s * (g23*g23) * (g123*g123);
        B3(3,3) = num / den;
    }

    return B3;
};

const auto B4_f = [](double g1, double g2, double g3, double g4,
                     double Dt, double dt) -> Eigen::Matrix<double,5,5> 
{
    using Mat55 = Eigen::Matrix<double,5,5>;
    using std::pow;

    Mat55 B4 = Mat55::Zero();

    // list of powers used 

    double dt2 = dt*dt;
    double dt3 = dt2*dt;
    double dt4 = dt3*dt;
    double dt5 = dt4*dt;
    double dt6 = dt5*dt;
    double dt7 = dt6*dt;
    double dt8 = dt7*dt;

    double Dt2 = Dt*Dt;
    double Dt3 = Dt2*Dt;
    double Dt4 = Dt3*Dt;
    double Dt5 = Dt4*Dt;
    double Dt6 = Dt5*Dt;
    double Dt7 = Dt6*Dt;
    double Dt8 = Dt7*Dt;

    double g1_2 = g1*g1;
    double g1_3 = g1_2*g1;
    double g1_4 = g1_3*g1;
    double g1_5 = g1_4*g1;
    double g1_6 = g1_5*g1;

    double g2_2 = g2*g2;
    double g2_3 = g2_2*g2;
    double g2_4 = g2_3*g2;
    double g2_5 = g2_4*g2;
    double g2_6 = g2_5*g2;

    double g3_2 = g3*g3;
    double g3_3 = g3_2*g3;
    double g3_4 = g3_3*g3;

    double g4_2 = g4*g4;

    double g1g2_2 = (g1+g2)*(g1+g2);
    double g2g3_2 = (g2+g3)*(g2+g3);
    double g3g4_2 = (g3+g4)*(g3+g4);
    
    double g1g2g3_2 = (g1+g2+g3)*(g1+g2+g3);
    double g2g3g4_2 = (g2+g3+g4)*(g2+g3+g4);

    double g1g2g3g4_2 = (g1+g2+g3+g4)*(g1+g2+g3+g4);


    // --- B4(1,1) -> [0,0]
    B4(0,0) = (dt2*(16*Dt6*g1_6+72*Dt6*g1_5*g2+48*Dt6*g1_5*g3+24*Dt6*g1_5*g4+129*Dt6*g1_4*
    g2_2+172*Dt6*g1_4*g2*g3+86*Dt6*g1_4*g2*g4+52*Dt6*g1_4*g3_2+52*Dt6*g1_4*g3*g4+ 
    9*Dt6*g1_4*g4_2+116*Dt6*g1_3*g2_3+232*Dt6*g1_3*g2_2*g3+116*Dt6*g1_3*g2_2*g4+  
    140*Dt6*g1_3*g2*g3_2+140*Dt6*g1_3*g2*g3*g4+24*Dt6*g1_3*g2*g4_2+24*Dt6*g1_3*   
    g3_3+36*Dt6*g1_3*g3_2*g4+12*Dt6*g1_3*g3*g4_2+54*Dt6*g1_2*g2_4+144*Dt6*g1_2*   
    g2_3*g3+72*Dt6*g1_2*g2_3*g4+130*Dt6*g1_2*g2_2*g3_2+130*Dt6*g1_2*g2_2*g3*g4+22* 
    Dt6*g1_2*g2_2*g4_2+44*Dt6*g1_2*g2*g3_3+66*Dt6*g1_2*g2*g3_2*g4+22*Dt6*g1_2*g2* 
    g3*g4_2+4*Dt6*g1_2*g3_4+8*Dt6*g1_2*g3_3*g4+4*Dt6*g1_2*g3_2*g4_2+12*Dt6*g1*    
    g2_5+40*Dt6*g1*g2_4*g3+20*Dt6*g1*g2_4*g4+48*Dt6*g1*g2_3*g3_2+48*Dt6*g1*g2_3*  
    g3*g4+8*Dt6*g1*g2_3*g4_2+24*Dt6*g1*g2_2*g3_3+36*Dt6*g1*g2_2*g3_2*g4+12*Dt6*g1*
    g2_2*g3*g4_2+4*Dt6*g1*g2*g3_4+8*Dt6*g1*g2*g3_3*g4+4*Dt6*g1*g2*g3_2*g4_2+Dt6*  
    g2_6+4*Dt6*g2_5*g3+2*Dt6*g2_5*g4+6*Dt6*g2_4*g3_2+6*Dt6*g2_4*g3*g4+Dt6*g2_4*  
    g4_2+4*Dt6*g2_3*g3_3+6*Dt6*g2_3*g3_2*g4+2*Dt6*g2_3*g3*g4_2+Dt6*g2_2*g3_4+2*   
    Dt6*g2_2*g3_3*g4+Dt6*g2_2*g3_2*g4_2+48*Dt5*dt*g1_5+180*Dt5*dt*g1_4*g2+120*    
    Dt5*dt*g1_4*g3+60*Dt5*dt*g1_4*g4+258*Dt5*dt*g1_3*g2_2+344*Dt5*dt*g1_3*g2*g3+  
    172*Dt5*dt*g1_3*g2*g4+104*Dt5*dt*g1_3*g3_2+104*Dt5*dt*g1_3*g3*g4+18*Dt5*dt*   
    g1_3*g4_2+174*Dt5*dt*g1_2*g2_3+348*Dt5*dt*g1_2*g2_2*g3+174*Dt5*dt*g1_2*g2_2*g4+
    210*Dt5*dt*g1_2*g2*g3_2+210*Dt5*dt*g1_2*g2*g3*g4+36*Dt5*dt*g1_2*g2*g4_2+36*    
    Dt5*dt*g1_2*g3_3+54*Dt5*dt*g1_2*g3_2*g4+18*Dt5*dt*g1_2*g3*g4_2+54*Dt5*dt*g1*  
    g2_4+144*Dt5*dt*g1*g2_3*g3+72*Dt5*dt*g1*g2_3*g4+130*Dt5*dt*g1*g2_2*g3_2+130*   
    Dt5*dt*g1*g2_2*g3*g4+22*Dt5*dt*g1*g2_2*g4_2+44*Dt5*dt*g1*g2*g3_3+66*Dt5*dt*g1*
    g2*g3_2*g4+22*Dt5*dt*g1*g2*g3*g4_2+4*Dt5*dt*g1*g3_4+8*Dt5*dt*g1*g3_3*g4+4*Dt5*
    dt*g1*g3_2*g4_2+6*Dt5*dt*g2_5+20*Dt5*dt*g2_4*g3+10*Dt5*dt*g2_4*g4+24*Dt5*dt*  
    g2_3*g3_2+24*Dt5*dt*g2_3*g3*g4+4*Dt5*dt*g2_3*g4_2+12*Dt5*dt*g2_2*g3_3+18*Dt5* 
    dt*g2_2*g3_2*g4+6*Dt5*dt*g2_2*g3*g4_2+2*Dt5*dt*g2*g3_4+4*Dt5*dt*g2*g3_3*g4+2*  
    Dt5*dt*g2*g3_2*g4_2+224*Dt4*dt2*g1_4+672*Dt4*dt2*g1_3*g2+448*Dt4*dt2*g1_3* 
    g3+224*Dt4*dt2*g1_3*g4+726*Dt4*dt2*g1_2*g2_2+968*Dt4*dt2*g1_2*g2*g3+484*    
    Dt4*dt2*g1_2*g2*g4+296*Dt4*dt2*g1_2*g3_2+296*Dt4*dt2*g1_2*g3*g4+54*Dt4*    
    dt2*g1_2*g4_2+332*Dt4*dt2*g1*g2_3+664*Dt4*dt2*g1*g2_2*g3+332*Dt4*dt2*g1*   
    g2_2*g4+404*Dt4*dt2*g1*g2*g3_2+404*Dt4*dt2*g1*g2*g3*g4+72*Dt4*dt2*g1*g2*    
    g4_2+72*Dt4*dt2*g1*g3_3+108*Dt4*dt2*g1*g3_2*g4+36*Dt4*dt2*g1*g3*g4_2+54*    
    Dt4*dt2*g2_4+144*Dt4*dt2*g2_3*g3+72*Dt4*dt2*g2_3*g4+(394*Dt4*dt2*g2_2*    
    g3_2)/3+(394*Dt4*dt2*g2_2*g3*g4)/3+(70*Dt4*dt2*g2_2*g4_2)/3+(140*Dt4*dt2*g2*
    g3_3)/3+70*Dt4*dt2*g2*g3_2*g4+(70*Dt4*dt2*g2*g3*g4_2)/3+(16*Dt4*dt2*g3_4)/3+
    (32*Dt4*dt2*g3_3*g4)/3 + (16*Dt4*dt2*g3_2*g4_2)/3+368*Dt3*dt3*g1_3+828*Dt3*
    dt3*g1_2*g2+552*Dt3*dt3*g1_2*g3+276*Dt3*dt3*g1_2*g4+597*Dt3*dt3*g1*g2_2+   
    796*Dt3*dt3*g1*g2*g3+398*Dt3*dt3*g1*g2*g4+244*Dt3*dt3*g1*g3_2+244*Dt3*dt3*
    g1*g3*g4+45*Dt3*dt3*g1*g4_2+137*Dt3*dt3*g2_3+274*Dt3*dt3*g2_2*g3+137*Dt3*  
    dt3*g2_2*g4+167*Dt3*dt3*g2*g3_2+167*Dt3*dt3*g2*g3*g4+30*Dt3*dt3*g2*g4_2+30*
    Dt3*dt3*g3_3+45*Dt3*dt3*g3_2*g4+15*Dt3*dt3*g3*g4_2+912*Dt2*dt4*g1_2+1368* 
    Dt2*dt4*g1*g2+912*Dt2*dt4*g1*g3+456*Dt2*dt4*g1*g4+(2529*Dt2*dt4*g2_2)/5+  
    (3372*Dt2*dt4*g2*g3)/5+(1686*Dt2*dt4*g2*g4)/5+(1092*Dt2*dt4*g3_2)/5+(1092*  
    Dt2*dt4*g3*g4)/5+(249*Dt2*dt4*g4_2)/5+736*Dt*dt5*g1+552*Dt*dt5*g2+368*Dt*   
    dt5*g3+184*Dt*dt5*g4+(27968*dt6)/35))/(Dt8*g1_2*g1g2_2*g1g2g3_2*g1g2g3g4_2);

    // --- B4(1,2) -> [0,1]
    B4(0,1) =- (dt2*(4*g1_3+9*g1_2*g2+6*g1_2*g3+3*g4*g1_2+6*g1*g2_2+8*g1*g2*g3+4*g4*g1*g2+2*  
    g1*g3_2+2*g4*g1*g3+g2_3+2*g2_2*g3+g4*g2_2+g2*g3_2+g4*g2*g3))/(Dt2*g1_2*g2*(g2+   
    g3)*(g2+g3+g4)) - (27968*dt8)/(35*Dt8*g1_2*g2*(g1+g2)*(g2+g3)*(g1+g2+g3)*(g2+g3+
    g4)*(g1+g2+g3+g4)) - (dt3*(18*g1_5+78*g1_4*g2+52*g1_4*g3+26*g1_4*g4+132*g1_3*    
    g2_2+176*g1_3*g2*g3+88*g1_3*g2*g4+53*g1_3*g3_2+53*g1_3*g3*g4+9*g1_3*g4_2+108*g1_2*
    g2_3+216*g1_2*g2_2*g3+108*g1_2*g2_2*g4+130*g1_2*g2*g3_2+130*g1_2*g2*g3*g4+22*g1_2*
    g2*g4_2+22*g1_2*g3_3+33*g1_2*g3_2*g4+11*g1_2*g3*g4_2+42*g1*g2_4+112*g1*g2_3*g3+56*
    g1*g2_3*g4+101*g1*g2_2*g3_2+101*g1*g2_2*g3*g4+17*g1*g2_2*g4_2+34*g1*g2*g3_3+51*g1*
    g2*g3_2*g4+17*g1*g2*g3*g4_2+3*g1*g3_4+6*g1*g3_3*g4+3*g1*g3_2*g4_2+6*g2_5+20*g2_4* 
    g3+10*g2_4*g4+24*g2_3*g3_2+24*g2_3*g3*g4+4*g2_3*g4_2+12*g2_2*g3_3+18*g2_2*g3_2*g4+
    6*g2_2*g3*g4_2+2*g2*g3_4+4*g2*g3_3*g4+2*g2*g3_2*g4_2))/(Dt3*g1_2*g2*(g1+g2)*(g2+ 
    g3)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) - (92*dt7*(7*g1+6*g2+4*g3+2*g4))/(Dt7* 
    g1_2*g2*(g1+g2)*(g2+g3)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) - (dt4*(336*g1_4+   
    1170*g1_3*g2+780*g1_3*g3+390*g1_3*g4+1494*g1_2*g2_2+1992*g1_2*g2*g3+996*g1_2*g2*  
    g4+606*g1_2*g3_2+606*g1_2*g3*g4+108*g1_2*g4_2+822*g1*g2_3+1644*g1*g2_2*g3+822*g1* 
    g2_2*g4+1000*g1*g2*g3_2+1000*g1*g2*g3*g4+178*g1*g2*g4_2+178*g1*g3_3+267*g1*g3_2*  
    g4+89*g1*g3*g4_2+162*g2_4+432*g2_3*g3+216*g2_3*g4+394*g2_2*g3_2+394*g2_2*g3*g4+70*
    g2_2*g4_2+140*g2*g3_3+210*g2*g3_2*g4+70*g2*g3*g4_2+16*g3_4+32*g3_3*g4+16*g3_2*    
    g4_2))/(3*Dt4*g1_2*g2*(g1+g2)*(g2+g3)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) -     
     (dt5*(460*g1_3+1194*g1_2*g2+796*g1_2*g3+398*g1_2*g4+1008*g1*g2_2+1344*g1*g2*g3+ 
    672*g1*g2*g4+411*g1*g3_2+411*g1*g3*g4+75*g1*g4_2+274*g2_3+548*g2_2*g3+274*g2_2*g4+
    334*g2*g3_2+334*g2*g3*g4+60*g2*g4_2+60*g3_3+90*g3_2*g4+30*g3*g4_2))/(2*Dt5*g1_2* 
    g2*(g1+g2)*(g2+g3)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) - (3*dt6*(1140*g1_2+1983*
    g1*g2+1322*g1*g3+661*g1*g4+843*g2_2+1124*g2*g3+562*g2*g4+364*g3_2+364*g3*g4+83*   
    g4_2))/(5*Dt6*g1_2*g2*(g1+g2)*(g2+g3)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) ; 

    // --- B4(1,3) -> [0,2]
    B4(0,2) =(dt2*(4*g1_3+9*g1_2*g2+6*g1_2*g3+3*g4*g1_2+6*g1*g2_2+8*g1*g2*g3+4*g4*g1*g2+2*g1* 
    g3_2+2*g4*g1*g3+g2_3+2*g2_2*g3+g4*g2_2+g2*g3_2+g4*g2*g3))/(Dt2*g2*g3*g1g2_2*  
    (g3+g4))+(27968*dt8)/(35*Dt8*g1*g2*g3*g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+   
    g4))+(dt4*(336*g1_4+954*g1_3*g2+780*g1_3*g3+390*g1_3*g4+954*g1_2*g2_2+1560*g1_2* 
    g2*g3+780*g1_2*g2*g4+606*g1_2*g3_2+606*g1_2*g3*g4+108*g1_2*g4_2+390*g1*g2_3+958*  
    g1*g2_2*g3+479*g1*g2_2*g4+746*g1*g2*g3_2+746*g1*g2*g3*g4+127*g1*g2*g4_2+178*g1*   
    g3_3+267*g1*g3_2*g4+89*g1*g3*g4_2+54*g2_4+178*g2_3*g3+89*g2_3*g4+210*g2_2*g3_2+   
    210*g2_2*g3*g4+35*g2_2*g4_2+102*g2*g3_3+153*g2*g3_2*g4+51*g2*g3*g4_2+16*g3_4+32*  
    g3_3*g4+16*g3_2*g4_2))/(3*Dt4*g1*g2*g3*g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+   
    g4))+(dt5*(460*g1_3+982*g1_2*g2+796*g1_2*g3+398*g1_2*g4+659*g1*g2_2+1070*g1*g2*  
    g3+535*g1*g2*g4+411*g1*g3_2+411*g1*g3*g4+75*g1*g4_2+137*g2_3+334*g2_2*g3+167*g2_2*
    g4+257*g2*g3_2+257*g2*g3*g4+45*g2*g4_2+60*g3_3+90*g3_2*g4+30*g3*g4_2))/(2*Dt5*g1*
    g2*g3*g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+g4))+(dt3*(18*g1_5+64*g1_4*g2+52*   
    g1_4*g3+26*g1_4*g4+85*g1_3*g2_2+138*g1_3*g2*g3+69*g1_3*g2*g4+53*g1_3*g3_2+53*g1_3*
    g3*g4+9*g1_3*g4_2+51*g1_2*g2_3+124*g1_2*g2_2*g3+62*g1_2*g2_2*g4+95*g1_2*g2*g3_2+  
    95*g1_2*g2*g3*g4+16*g1_2*g2*g4_2+22*g1_2*g3_3+33*g1_2*g3_2*g4+11*g1_2*g3*g4_2+13* 
    g1*g2_4+42*g1*g2_3*g3+21*g1*g2_3*g4+48*g1*g2_2*g3_2+48*g1*g2_2*g3*g4+8*g1*g2_2*   
    g4_2+22*g1*g2*g3_3+33*g1*g2*g3_2*g4+11*g1*g2*g3*g4_2+3*g1*g3_4+6*g1*g3_3*g4+3*g1* 
    g3_2*g4_2+g2_5+4*g2_4*g3+2*g2_4*g4+6*g2_3*g3_2+6*g2_3*g3*g4+g2_3*g4_2+4*g2_2*g3_3+
    6*g2_2*g3_2*g4+2*g2_2*g3*g4_2+g2*g3_4+2*g2*g3_3*g4+g2*g3_2*g4_2))/(Dt3*g1*g2*g3* 
    g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+g4))+(3*dt6*(1140*g1_2+1619*g1*g2+1322*g1*
    g3+661*g1*g4+562*g2_2+926*g2*g3+463*g2*g4+364*g3_2+364*g3*g4+83*g4_2))/(5*Dt6*g1*
    g2*g3*g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+g4))+(92*dt7*(7*g1+5*g2+4*g3+2*g4))/
    (Dt7*g1*g2*g3*g1g2_2*(g3+g4)*(g1+g2+g3)*(g1+g2+g3+g4))  ;

    // --- B4(1,4) -> [0,3]
    B4(0,3) =- (dt2*(4*g1_3+9*g1_2*g2+6*g1_2*g3+3*g4*g1_2+6*g1*g2_2+8*g1*g2*g3+4*g4*g1*g2+2*  
    g1*g3_2+2*g4*g1*g3+g2_3+2*g2_2*g3+g4*g2_2+g2*g3_2+g4*g2*g3))/(Dt2*g3*g4*(g2+g3)* 
    g1g2g3_2) - (dt3*(18*g1_5+64*g1_4*g2+26*g1_4*g4+85*g1_3*g2_2+69*g1_3*g2*g4+9*
    g1_3*g4_2+51*g1_2*g2_3+62*g1_2*g2_2*g4+16*g1_2*g2*g4_2+13*g1*g2_4+21*g1*g2_3*g4+8*
    g1*g2_2*g4_2+g2_5+2*g2_4*g4+g2_3*g4_2)+dt3*g3*(38*g1_4+101*g1_3*g2+34*g1_3*g4+91*
    g1_2*g2_2+61*g1_2*g2*g4+5*g1_2*g4_2+31*g1*g2_3+31*g1*g2_2*g4+5*g1*g2*g4_2+3*g2_4+ 
    4*g2_3*g4+g2_2*g4_2)+dt3*g3_2*(25*g1_3+45*g1_2*g2+10*g4*g1_2+23*g1*g2_2+10*g4*g1*
    g2+3*g2_3+2*g4*g2_2)+dt3*g3_3*(5*g1_2+5*g1*g2+g2_2))/(Dt3*g1*g3*g4*(g1+g2)*(g2+ 
    g3)*g1g2g3_2*(g1+g2+g3+g4)) - (27968*dt8)/(35*Dt8*g1*g3*g4*(g1+g2)*(g2+g3)* 
    g1g2g3_2*(g1+g2+g3+g4)) - ((dt4*(336*g1_4+954*g1_3*g2+390*g1_3*g4+954*g1_2*  
    g2_2+780*g1_2*g2*g4+108*g1_2*g4_2+390*g1*g2_3+479*g1*g2_2*g4+127*g1*g2*g4_2+54*   
    g2_4+89*g2_3*g4+35*g2_2*g4_2))/3+(dt4*g3*(564*g1_3+1128*g1_2*g2+390*g1_2*g4+691* 
    g1*g2_2+466*g1*g2*g4+38*g1*g4_2+127*g2_3+127*g2_2*g4+19*g2*g4_2))/3+(dt4*g3_2*   
    (282*g1_2+339*g1*g2+76*g4*g1+92*g2_2+38*g4*g2))/3+(dt4*g3_3*(38*g1+19*g2))/3)/   
    (Dt4*g1*g3*g4*(g1+g2)*(g2+g3)*g1g2g3_2*(g1+g2+g3+g4)) - (dt5*(460*g1_3+982* 
    g1_2*g2+584*g1_2*g3+398*g1_2*g4+659*g1*g2_2+783*g1*g2*g3+535*g1*g2*g4+199*g1*g3_2+
    274*g1*g3*g4+75*g1*g4_2+137*g2_3+244*g2_2*g3+167*g2_2*g4+122*g2*g3_2+167*g2*g3*g4+
    45*g2*g4_2+15*g3_3+30*g3_2*g4+15*g3*g4_2))/(2*Dt5*g1*g3*g4*(g1+g2)*(g2+g3)*g1g2g3_2*(g1+g2+g3+g4)) - (3*dt6*(1140*g1_2+1619*g1*g2+958*g1*g3+661*g1*g4+562*  
    g2_2+661*g2*g3+463*g2*g4+182*g3_2+265*g3*g4+83*g4_2))/(5*Dt6*g1*g3*g4*(g1+g2)*   
    (g2+g3)*g1g2g3_2*(g1+g2+g3+g4)) - (92*dt7*(7*g1+5*g2+3*g3+2*g4))/(Dt7*g1*g3*
    g4*(g1+g2)*(g2+g3)*g1g2g3_2*(g1+g2+g3+g4)) ;

    // --- B4(1,5) -> [0,4]
    B4(0,4) =(dt2*(3*Dt6*g1_5+10*Dt6*g1_4*g2+5*Dt6*g1_4*g3+12*Dt6*g1_3*g2_2+12*Dt6*g1_3* 
    g2*g3+2*Dt6*g1_3*g3_2+6*Dt6*g1_2*g2_3+9*Dt6*g1_2*g2_2*g3+3*Dt6*g1_2*g2*g3_2+  
    Dt6*g1*g2_4+2*Dt6*g1*g2_3*g3+Dt6*g1*g2_2*g3_2+12*Dt5*dt*g1_4+32*Dt5*dt*g1_3* 
    g2+16*Dt5*dt*g1_3*g3+29*Dt5*dt*g1_2*g2_2+29*Dt5*dt*g1_2*g2*g3+5*Dt5*dt*g1_2*  
    g3_2+10*Dt5*dt*g1*g2_3+15*Dt5*dt*g1*g2_2*g3+5*Dt5*dt*g1*g2*g3_2+Dt5*dt*g2_4+2*
    Dt5*dt*g2_3*g3+Dt5*dt*g2_2*g3_2+58*Dt4*dt2*g1_3+116*Dt4*dt2*g1_2*g2+58*Dt4*
    dt2*g1_2*g3+(212*Dt4*dt2*g1*g2_2)/3+(212*Dt4*dt2*g1*g2*g3)/3+(38*Dt4*dt2*  
    g1*g3_2)/3+(38*Dt4*dt2*g2_3)/3+19*Dt4*dt2*g2_2*g3+(19*Dt4*dt2*g2*g3_2)/3+93*
    Dt3*dt3*g1_2+124*Dt3*dt3*g1*g2+62*Dt3*dt3*g1*g3+(77*Dt3*dt3*g2_2)/2+(77*  
    Dt3*dt3*g2*g3)/2+(15*Dt3*dt3*g3_2)/2+(891*Dt2*dt4*g1)/5+(594*Dt2*dt4*g2)/ 
    5+(297*Dt2*dt4*g3)/5+92*Dt*dt5))/(Dt8*g1*(g1+g2)*(g3+g4)*(g1+g2+g3)*(g2+g3+   
    g4)*g1g2g3g4_2)+(dt2*(4*Dt6*g1_6+17*Dt6*g1_5*g2+10*Dt6*g1_5*g3+28*Dt6*  
    g1_4*g2_2+33*Dt6*g1_4*g2*g3+8*Dt6*g1_4*g3_2+22*Dt6*g1_3*g2_3+39*Dt6*g1_3*g2_2*
    g3+19*Dt6*g1_3*g2*g3_2+2*Dt6*g1_3*g3_3+8*Dt6*g1_2*g2_4+19*Dt6*g1_2*g2_3*g3+14*
    Dt6*g1_2*g2_2*g3_2+3*Dt6*g1_2*g2*g3_3+Dt6*g1*g2_5+3*Dt6*g1*g2_4*g3+3*Dt6*g1* 
    g2_3*g3_2+Dt6*g1*g2_2*g3_3+18*Dt5*dt*g1_5+64*Dt5*dt*g1_4*g2+38*Dt5*dt*g1_4*g3+
    85*Dt5*dt*g1_3*g2_2+101*Dt5*dt*g1_3*g2*g3+25*Dt5*dt*g1_3*g3_2+51*Dt5*dt*g1_2* 
    g2_3+91*Dt5*dt*g1_2*g2_2*g3+45*Dt5*dt*g1_2*g2*g3_2+5*Dt5*dt*g1_2*g3_3+13*Dt5* 
    dt*g1*g2_4+31*Dt5*dt*g1*g2_3*g3+23*Dt5*dt*g1*g2_2*g3_2+5*Dt5*dt*g1*g2*g3_3+    
    Dt5*dt*g2_5+3*Dt5*dt*g2_4*g3+3*Dt5*dt*g2_3*g3_2+Dt5*dt*g2_2*g3_3+112*Dt4*    
    dt2*g1_4+318*Dt4*dt2*g1_3*g2+188*Dt4*dt2*g1_3*g3+318*Dt4*dt2*g1_2*g2_2+376*
    Dt4*dt2*g1_2*g2*g3+94*Dt4*dt2*g1_2*g3_2+130*Dt4*dt2*g1*g2_3+(691*Dt4*dt2* 
    g1*g2_2*g3)/3+113*Dt4*dt2*g1*g2*g3_2+(38*Dt4*dt2*g1*g3_3)/3+18*Dt4*dt2*g2_4+
    (127*Dt4*dt2*g2_3*g3)/3+(92*Dt4*dt2*g2_2*g3_2)/3+(19*Dt4*dt2*g2*g3_3)/3+230*
    Dt3*dt3*g1_3+491*Dt3*dt3*g1_2*g2+292*Dt3*dt3*g1_2*g3+(659*Dt3*dt3*g1*     
    g2_2)/2+(783*Dt3*dt3*g1*g2*g3)/2+(199*Dt3*dt3*g1*g3_2)/2+(137*Dt3*dt3*g2_3)/
    2+122*Dt3*dt3*g2_2*g3+61*Dt3*dt3*g2*g3_2+(15*Dt3*dt3*g3_3)/2+684*Dt2*dt4* 
    g1_2+(4857*Dt2*dt4*g1*g2)/5+(2874*Dt2*dt4*g1*g3)/5+(1686*Dt2*dt4*g2_2)/5+   
    (1983*Dt2*dt4*g2*g3)/5+(546*Dt2*dt4*g3_2)/5+644*Dt*dt5*g1+460*Dt*dt5*g2+276*
    Dt*dt5*g3+(27968*dt6)/35))/(Dt8*g1*g4*(g1+g2)*(g3+g4)*(g1+g2+g3)*(g2+g3+g4)*   
    g1g2g3g4_2) ;

    // --- B4(2,2) -> [1,1]
    B4(1,1) =(27968*dt8)/(35*Dt8*g1_2*g2_2*g2g3_2*g2g3g4_2)+(2*dt4*(81*g1_4+324*g1_3*
    g2+216*g1_3*g3+108*g1_3*g4+486*g1_2*g2_2+648*g1_2*g2*g3+324*g1_2*g2*g4+197*g1_2*  
    g3_2+197*g1_2*g3*g4+35*g1_2*g4_2+324*g1*g2_3+648*g1*g2_2*g3+324*g1*g2_2*g4+394*g1*
    g2*g3_2+394*g1*g2*g3*g4+70*g1*g2*g4_2+70*g1*g3_3+105*g1*g3_2*g4+35*g1*g3*g4_2+81* 
    g2_4+216*g2_3*g3+108*g2_3*g4+197*g2_2*g3_2+197*g2_2*g3*g4+35*g2_2*g4_2+70*g2*g3_3+
    105*g2*g3_2*g4+35*g2*g3*g4_2+8*g3_4+16*g3_3*g4+8*g3_2*g4_2))/(3*Dt4*g1_2*g2_2*   
    g2g3_2*g2g3g4_2)+(dt5*(137*g1_3+411*g1_2*g2+274*g1_2*g3+137*g1_2*g4+411*  
    g1*g2_2+548*g1*g2*g3+274*g1*g2*g4+167*g1*g3_2+167*g1*g3*g4+30*g1*g4_2+137*g2_3+   
    274*g2_2*g3+137*g2_2*g4+167*g2*g3_2+167*g2*g3*g4+30*g2*g4_2+30*g3_3+45*g3_2*g4+15*
    g3*g4_2))/(Dt5*g1_2*g2_2*g2g3_2*g2g3g4_2)+(3*dt6*(843*g1_2+1686*g1*g2+   
    1124*g1*g3+562*g1*g4+843*g2_2+1124*g2*g3+562*g2*g4+364*g3_2+364*g3*g4+83*g4_2))/  
    (5*Dt6*g1_2*g2_2*g2g3_2*g2g3g4_2)+(184*dt7*(3*g1+3*g2+2*g3+g4))/(Dt7*   
    g1_2*g2_2*g2g3_2*g2g3g4_2)+(dt2*g1g2_2*g1g2g3_2*g1g2g3g4_2)/  
    (Dt2*g1_2*g2_2*g2g3_2*g2g3g4_2)+(2*dt3*(g1+g2)*(g1+g2+g3)*(3*g1_3+9*g1_2*
    g2+7*g1_2*g3+5*g1_2*g4+9*g1*g2_2+14*g1*g2*g3+10*g1*g2*g4+5*g1*g3_2+7*g1*g3*g4+2*  
    g1*g4_2+3*g2_3+7*g2_2*g3+5*g2_2*g4+5*g2*g3_2+7*g2*g3*g4+2*g2*g4_2+g3_3+2*g3_2*g4+ 
    g3*g4_2))/(Dt3*g1_2*g2_2*g2g3_2*g2g3g4_2) ;

    // --- B4(2,3) -> [1,2]
    B4(1,2) =- (dt2*g1g2g3_2*g1g2g3g4_2)/(Dt2*g2_2*g3*(g2+g3)*(g3+g4)*(g2+g3+g4)) - 
     (27968*dt8)/(35*Dt8*g1*g2_2*g3*(g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) - (92*dt7* 
    (6*g1+5*g2+4*g3+2*g4))/(Dt7*g1*g2_2*g3*(g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) -     
     (dt4*(162*g1_4+540*g1_3*g2+432*g1_3*g3+216*g1_3*g4+648*g1_2*g2_2+1042*g1_2*g2*  
    g3+521*g1_2*g2*g4+394*g1_2*g3_2+394*g1_2*g3*g4+70*g1_2*g4_2+324*g1*g2_3+788*g1*   
    g2_2*g3+394*g1*g2_2*g4+604*g1*g2*g3_2+604*g1*g2*g3*g4+105*g1*g2*g4_2+140*g1*g3_3+ 
    210*g1*g3_2*g4+70*g1*g3*g4_2+54*g2_4+178*g2_3*g3+89*g2_3*g4+210*g2_2*g3_2+210*    
    g2_2*g3*g4+35*g2_2*g4_2+102*g2*g3_3+153*g2*g3_2*g4+51*g2*g3*g4_2+16*g3_4+32*g3_3* 
    g4+16*g3_2*g4_2))/(3*Dt4*g1*g2_2*g3*(g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) - (dt5* 
    (274*g1_3+685*g1_2*g2+548*g1_2*g3+274*g1_2*g4+548*g1*g2_2+882*g1*g2*g3+441*g1*g2* 
    g4+334*g1*g3_2+334*g1*g3*g4+60*g1*g4_2+137*g2_3+334*g2_2*g3+167*g2_2*g4+257*g2*   
    g3_2+257*g2*g3*g4+45*g2*g4_2+60*g3_3+90*g3_2*g4+30*g3*g4_2))/(2*Dt5*g1*g2_2*g3*  
    (g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) - (3*dt6*(843*g1_2+1405*g1*g2+1124*g1*g3+562*
    g1*g4+562*g2_2+926*g2*g3+463*g2*g4+364*g3_2+364*g3*g4+83*g4_2))/(5*Dt6*g1*g2_2*  
    g3*(g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) - (dt3*(g1+g2+g3)*(6*g1_4+19*g1_3*g2+14*  
    g1_3*g3+10*g1_3*g4+21*g1_2*g2_2+31*g1_2*g2*g3+22*g1_2*g2*g4+10*g1_2*g3_2+14*g1_2* 
    g3*g4+4*g1_2*g4_2+9*g1*g2_3+20*g1*g2_2*g3+14*g1*g2_2*g4+13*g1*g2*g3_2+18*g1*g2*g3*
    g4+5*g1*g2*g4_2+2*g1*g3_3+4*g1*g3_2*g4+2*g1*g3*g4_2+g2_4+3*g2_3*g3+2*g2_3*g4+3*   
    g2_2*g3_2+4*g2_2*g3*g4+g2_2*g4_2+g2*g3_3+2*g2*g3_2*g4+g2*g3*g4_2))/(Dt3*g1*g2_2* 
    g3*(g1+g2)*(g2+g3)*(g3+g4)*(g2+g3+g4)) ;

    // --- B4(2,4) -> [1,3]
    B4(1,3) =(27968*dt8)/(35*Dt8*g1*g2*g3*g4*g2g3_2*(g1+g2+g3)*(g2+g3+g4))+(dt2*g1g2_2*g1g2g3g4_2)/(Dt2*g2*g3*g4*g2g3_2*(g2+g3+g4))+((dt4*(162*g1_4+540* 
    g1_3*g2+216*g1_3*g4+648*g1_2*g2_2+521*g1_2*g2*g4+70*g1_2*g4_2+324*g1*g2_3+394*g1* 
    g2_2*g4+105*g1*g2*g4_2+54*g2_4+89*g2_3*g4+35*g2_2*g4_2))/3+(dt4*g3*(324*g1_3+775*
    g1_2*g2+267*g1_2*g4+578*g1*g2_2+394*g1*g2*g4+35*g1*g4_2+127*g2_3+127*g2_2*g4+19*  
    g2*g4_2))/3+(dt4*g3_2*(197*g1_2+289*g1*g2+70*g4*g1+92*g2_2+38*g4*g2))/3+(dt4*   
    g3_3*(35*g1+19*g2))/3)/(Dt4*g1*g2*g3*g4*g2g3_2*(g1+g2+g3)*(g2+g3+g4))+(dt5*  
    (274*g1_3+685*g1_2*g2+411*g1_2*g3+274*g1_2*g4+548*g1*g2_2+655*g1*g2*g3+441*g1*g2* 
    g4+167*g1*g3_2+227*g1*g3*g4+60*g1*g4_2+137*g2_3+244*g2_2*g3+167*g2_2*g4+122*g2*   
    g3_2+167*g2*g3*g4+45*g2*g4_2+15*g3_3+30*g3_2*g4+15*g3*g4_2))/(2*Dt5*g1*g2*g3*g4* 
    g2g3_2*(g1+g2+g3)*(g2+g3+g4))+(3*dt6*(843*g1_2+1405*g1*g2+843*g1*g3+562*g1*g4+
    562*g2_2+661*g2*g3+463*g2*g4+182*g3_2+265*g3*g4+83*g4_2))/(5*Dt6*g1*g2*g3*g4*g2g3_2*(g1+g2+g3)*(g2+g3+g4))+(92*dt7*(6*g1+5*g2+3*g3+2*g4))/(Dt7*g1*g2*g3*g4*   
    g2g3_2*(g1+g2+g3)*(g2+g3+g4))+(dt3*(g1+g2)*(6*g1_4+19*g1_3*g2+15*g1_3*g3+10*  
    g1_3*g4+21*g1_2*g2_2+33*g1_2*g2*g3+22*g1_2*g2*g4+12*g1_2*g3_2+16*g1_2*g3*g4+4*    
    g1_2*g4_2+9*g1*g2_3+21*g1*g2_2*g3+14*g1*g2_2*g4+15*g1*g2*g3_2+20*g1*g2*g3*g4+5*g1*
    g2*g4_2+3*g1*g3_3+6*g1*g3_2*g4+3*g1*g3*g4_2+g2_4+3*g2_3*g3+2*g2_3*g4+3*g2_2*g3_2+ 
    4*g2_2*g3*g4+g2_2*g4_2+g2*g3_3+2*g2*g3_2*g4+g2*g3*g4_2))/(Dt3*g1*g2*g3*g4*g2g3_2*(g1+g2+g3)*(g2+g3+g4)) ;

    // --- B4(2,5) -> [1,4]
    B4(1,4) =- (dt2*(Dt6*g1_5+4*Dt6*g1_4*g2+2*Dt6*g1_4*g3+6*Dt6*g1_3*g2_2+6*Dt6*g1_3*g2* 
    g3+Dt6*g1_3*g3_2+4*Dt6*g1_2*g2_3+6*Dt6*g1_2*g2_2*g3+2*Dt6*g1_2*g2*g3_2+Dt6*  
    g1*g2_4+2*Dt6*g1*g2_3*g3+Dt6*g1*g2_2*g3_2+5*Dt5*dt*g1_4+16*Dt5*dt*g1_3*g2+8*  
    Dt5*dt*g1_3*g3+18*Dt5*dt*g1_2*g2_2+18*Dt5*dt*g1_2*g2*g3+3*Dt5*dt*g1_2*g3_2+8* 
    Dt5*dt*g1*g2_3+12*Dt5*dt*g1*g2_2*g3+4*Dt5*dt*g1*g2*g3_2+Dt5*dt*g2_4+2*Dt5*dt*
    g2_3*g3+Dt5*dt*g2_2*g3_2+36*Dt4*dt2*g1_3+(254*Dt4*dt2*g1_2*g2)/3+(127*Dt4*  
    dt2*g1_2*g3)/3+(184*Dt4*dt2*g1*g2_2)/3+(184*Dt4*dt2*g1*g2*g3)/3+(35*Dt4*    
    dt2*g1*g3_2)/3+(38*Dt4*dt2*g2_3)/3+19*Dt4*dt2*g2_2*g3+(19*Dt4*dt2*g2*g3_2)/
    3+(137*Dt3*dt3*g1_2)/2+107*Dt3*dt3*g1*g2+(107*Dt3*dt3*g1*g3)/2+(77*Dt3*    
    dt3*g2_2)/2+(77*Dt3*dt3*g2*g3)/2+(15*Dt3*dt3*g3_2)/2+(843*Dt2*dt4*g1)/5+   
    (594*Dt2*dt4*g2)/5+(297*Dt2*dt4*g3)/5+92*Dt*dt5))/(Dt8*g1*g2*(g2+g3)*(g3+   
    g4)*g2g3g4_2*(g1+g2+g3+g4)) - (dt2*(Dt6*g1_6+5*Dt6*g1_5*g2+3*Dt6*g1_5*g3+ 
    10*Dt6*g1_4*g2_2+12*Dt6*g1_4*g2*g3+3*Dt6*g1_4*g3_2+10*Dt6*g1_3*g2_3+18*Dt6*  
    g1_3*g2_2*g3+9*Dt6*g1_3*g2*g3_2+Dt6*g1_3*g3_3+5*Dt6*g1_2*g2_4+12*Dt6*g1_2*    
    g2_3*g3+9*Dt6*g1_2*g2_2*g3_2+2*Dt6*g1_2*g2*g3_3+Dt6*g1*g2_5+3*Dt6*g1*g2_4*g3+ 
    3*Dt6*g1*g2_3*g3_2+Dt6*g1*g2_2*g3_3+6*Dt5*dt*g1_5+25*Dt5*dt*g1_4*g2+15*Dt5*  
    dt*g1_4*g3+40*Dt5*dt*g1_3*g2_2+48*Dt5*dt*g1_3*g2*g3+12*Dt5*dt*g1_3*g3_2+30*    
    Dt5*dt*g1_2*g2_3+54*Dt5*dt*g1_2*g2_2*g3+27*Dt5*dt*g1_2*g2*g3_2+3*Dt5*dt*g1_2* 
    g3_3+10*Dt5*dt*g1*g2_4+24*Dt5*dt*g1*g2_3*g3+18*Dt5*dt*g1*g2_2*g3_2+4*Dt5*dt*  
    g1*g2*g3_3+Dt5*dt*g2_5+3*Dt5*dt*g2_4*g3+3*Dt5*dt*g2_3*g3_2+Dt5*dt*g2_2*g3_3+  
    54*Dt4*dt2*g1_4+180*Dt4*dt2*g1_3*g2+108*Dt4*dt2*g1_3*g3+216*Dt4*dt2*g1_2* 
    g2_2+(775*Dt4*dt2*g1_2*g2*g3)/3+(197*Dt4*dt2*g1_2*g3_2)/3+108*Dt4*dt2*g1*   
    g2_3+(578*Dt4*dt2*g1*g2_2*g3)/3+(289*Dt4*dt2*g1*g2*g3_2)/3+(35*Dt4*dt2*g1*  
    g3_3)/3+18*Dt4*dt2*g2_4+(127*Dt4*dt2*g2_3*g3)/3+(92*Dt4*dt2*g2_2*g3_2)/3+   
    (19*Dt4*dt2*g2*g3_3)/3+137*Dt3*dt3*g1_3+(685*Dt3*dt3*g1_2*g2)/2+(411*Dt3*  
    dt3*g1_2*g3)/2+274*Dt3*dt3*g1*g2_2+(655*Dt3*dt3*g1*g2*g3)/2+(167*Dt3*dt3*  
    g1*g3_2)/2+(137*Dt3*dt3*g2_3)/2+122*Dt3*dt3*g2_2*g3+61*Dt3*dt3*g2*g3_2+(15* 
    Dt3*dt3*g3_3)/2+(2529*Dt2*dt4*g1_2)/5+843*Dt2*dt4*g1*g2+(2529*Dt2*dt4*g1* 
    g3)/5+(1686*Dt2*dt4*g2_2)/5+(1983*Dt2*dt4*g2*g3)/5+(546*Dt2*dt4*g3_2)/5+552*
    Dt*dt5*g1+460*Dt*dt5*g2+276*Dt*dt5*g3+(27968*dt6)/35))/(Dt8*g1*g2*g4*(g2+g3)*
    (g3+g4)*g2g3g4_2*(g1+g2+g3+g4)) ;

    // --- B4(3,3) -> [2,2]
    B4(2,2) =(dt2*(Dt6*g1_6+4*Dt6*g1_5*g2+4*Dt6*g1_5*g3+2*Dt6*g1_5*g4+6*Dt6*g1_4*g2_2+12*
    Dt6*g1_4*g2*g3+6*Dt6*g1_4*g2*g4+6*Dt6*g1_4*g3_2+6*Dt6*g1_4*g3*g4+Dt6*g1_4*   
    g4_2+4*Dt6*g1_3*g2_3+12*Dt6*g1_3*g2_2*g3+6*Dt6*g1_3*g2_2*g4+12*Dt6*g1_3*g2*   
    g3_2+12*Dt6*g1_3*g2*g3*g4+2*Dt6*g1_3*g2*g4_2+4*Dt6*g1_3*g3_3+6*Dt6*g1_3*g3_2* 
    g4+2*Dt6*g1_3*g3*g4_2+Dt6*g1_2*g2_4+4*Dt6*g1_2*g2_3*g3+2*Dt6*g1_2*g2_3*g4+6*  
    Dt6*g1_2*g2_2*g3_2+6*Dt6*g1_2*g2_2*g3*g4+Dt6*g1_2*g2_2*g4_2+4*Dt6*g1_2*g2*    
    g3_3+6*Dt6*g1_2*g2*g3_2*g4+2*Dt6*g1_2*g2*g3*g4_2+Dt6*g1_2*g3_4+2*Dt6*g1_2*    
    g3_3*g4+Dt6*g1_2*g3_2*g4_2+6*Dt5*dt*g1_5+20*Dt5*dt*g1_4*g2+20*Dt5*dt*g1_4*g3+ 
    10*Dt5*dt*g1_4*g4+24*Dt5*dt*g1_3*g2_2+48*Dt5*dt*g1_3*g2*g3+24*Dt5*dt*g1_3*g2* 
    g4+24*Dt5*dt*g1_3*g3_2+24*Dt5*dt*g1_3*g3*g4+4*Dt5*dt*g1_3*g4_2+12*Dt5*dt*g1_2*
    g2_3+36*Dt5*dt*g1_2*g2_2*g3+18*Dt5*dt*g1_2*g2_2*g4+36*Dt5*dt*g1_2*g2*g3_2+36*  
    Dt5*dt*g1_2*g2*g3*g4+6*Dt5*dt*g1_2*g2*g4_2+12*Dt5*dt*g1_2*g3_3+18*Dt5*dt*g1_2*
    g3_2*g4+6*Dt5*dt*g1_2*g3*g4_2+2*Dt5*dt*g1*g2_4+8*Dt5*dt*g1*g2_3*g3+4*Dt5*dt*  
    g1*g2_3*g4+12*Dt5*dt*g1*g2_2*g3_2+12*Dt5*dt*g1*g2_2*g3*g4+2*Dt5*dt*g1*g2_2*    
    g4_2+8*Dt5*dt*g1*g2*g3_3+12*Dt5*dt*g1*g2*g3_2*g4+4*Dt5*dt*g1*g2*g3*g4_2+2*Dt5*
    dt*g1*g3_4+4*Dt5*dt*g1*g3_3*g4+2*Dt5*dt*g1*g3_2*g4_2+54*Dt4*dt2*g1_4+144*Dt4*
    dt2*g1_3*g2+144*Dt4*dt2*g1_3*g3+72*Dt4*dt2*g1_3*g4+(394*Dt4*dt2*g1_2*g2_2)/
    3+(788*Dt4*dt2*g1_2*g2*g3)/3+(394*Dt4*dt2*g1_2*g2*g4)/3+(394*Dt4*dt2*g1_2*  
    g3_2)/3+(394*Dt4*dt2*g1_2*g3*g4)/3+(70*Dt4*dt2*g1_2*g4_2)/3+(140*Dt4*dt2*g1*
    g2_3)/3+140*Dt4*dt2*g1*g2_2*g3+70*Dt4*dt2*g1*g2_2*g4+140*Dt4*dt2*g1*g2*g3_2+
    140*Dt4*dt2*g1*g2*g3*g4+(70*Dt4*dt2*g1*g2*g4_2)/3+(140*Dt4*dt2*g1*g3_3)/3+  
    70*Dt4*dt2*g1*g3_2*g4+(70*Dt4*dt2*g1*g3*g4_2)/3+(16*Dt4*dt2*g2_4)/3+(64*    
    Dt4*dt2*g2_3*g3)/3+(32*Dt4*dt2*g2_3*g4)/3+32*Dt4*dt2*g2_2*g3_2+32*Dt4*dt2*
    g2_2*g3*g4+(16*Dt4*dt2*g2_2*g4_2)/3+(64*Dt4*dt2*g2*g3_3)/3+32*Dt4*dt2*g2*   
    g3_2*g4+(32*Dt4*dt2*g2*g3*g4_2)/3+(16*Dt4*dt2*g3_4)/3+(32*Dt4*dt2*g3_3*g4)/ 
    3+(16*Dt4*dt2*g3_2*g4_2)/3+137*Dt3*dt3*g1_3+274*Dt3*dt3*g1_2*g2+274*Dt3*   
    dt3*g1_2*g3+137*Dt3*dt3*g1_2*g4+167*Dt3*dt3*g1*g2_2+334*Dt3*dt3*g1*g2*g3+  
    167*Dt3*dt3*g1*g2*g4+167*Dt3*dt3*g1*g3_2+167*Dt3*dt3*g1*g3*g4+30*Dt3*dt3* 
    g1*g4_2+30*Dt3*dt3*g2_3+90*Dt3*dt3*g2_2*g3+45*Dt3*dt3*g2_2*g4+90*Dt3*dt3* 
    g2*g3_2+90*Dt3*dt3*g2*g3*g4+15*Dt3*dt3*g2*g4_2+30*Dt3*dt3*g3_3+45*Dt3*dt3*
    g3_2*g4+15*Dt3*dt3*g3*g4_2+(2529*Dt2*dt4*g1_2)/5+(3372*Dt2*dt4*g1*g2)/5+    
    (3372*Dt2*dt4*g1*g3)/5+(1686*Dt2*dt4*g1*g4)/5+(1092*Dt2*dt4*g2_2)/5+(2184*  
    Dt2*dt4*g2*g3)/5+(1092*Dt2*dt4*g2*g4)/5+(1092*Dt2*dt4*g3_2)/5+(1092*Dt2*   
    dt4*g3*g4)/5+(249*Dt2*dt4*g4_2)/5+552*Dt*dt5*g1+368*Dt*dt5*g2+368*Dt*dt5*g3+
    184*Dt*dt5*g4+(27968*dt6)/35))/(Dt8*g2_2*g3_2*g1g2_2*g3g4_2) ;

    // --- B4(3,4) -> [2,3]
    B4(2,3) = - (dt2*g1_2*g1g2g3g4_2)/(Dt2*g2*g3_2*g4*(g2+g3)*(g3+g4)) - (27968*dt8)/   
    (35*Dt8*g2*g3_2*g4*(g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) - ((dt4*(162*g1_4+432*   
    g1_3*g2+216*g1_3*g4+394*g1_2*g2_2+394*g1_2*g2*g4+70*g1_2*g4_2+140*g1*g2_3+210*g1* 
    g2_2*g4+70*g1*g2*g4_2+16*g2_4+32*g2_3*g4+16*g2_2*g4_2))/3+(dt4*g3*(324*g1_3+591* 
    g1_2*g2+267*g1_2*g4+315*g1*g2_2+280*g1*g2*g4+35*g1*g4_2+48*g2_3+64*g2_2*g4+16*g2* 
    g4_2))/3+(dt4*g3_2*(197*g1_2+210*g1*g2+70*g4*g1+48*g2_2+32*g4*g2))/3+(dt4*g3_3* 
    (35*g1+16*g2))/3)/(Dt4*g2*g3_2*g4*(g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) - (92*dt7*
    (6*g1+4*g2+3*g3+2*g4))/(Dt7*g2*g3_2*g4*(g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) -     
     (dt5*(274*g1_3+548*g1_2*g2+411*g1_2*g3+274*g1_2*g4+334*g1*g2_2+501*g1*g2*g3+334*
    g1*g2*g4+167*g1*g3_2+227*g1*g3*g4+60*g1*g4_2+60*g2_3+135*g2_2*g3+90*g2_2*g4+90*g2*
    g3_2+120*g2*g3*g4+30*g2*g4_2+15*g3_3+30*g3_2*g4+15*g3*g4_2))/(2*Dt5*g2*g3_2*g4*  
    (g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) - (3*dt6*(843*g1_2+1124*g1*g2+843*g1*g3+562* 
    g1*g4+364*g2_2+546*g2*g3+364*g2*g4+182*g3_2+265*g3*g4+83*g4_2))/(5*Dt6*g2*g3_2*  
    g4*(g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) - (dt3*g1*(6*g1_4+20*g1_3*g2+15*g1_3*g3+  
    10*g1_3*g4+24*g1_2*g2_2+36*g1_2*g2*g3+24*g1_2*g2*g4+12*g1_2*g3_2+16*g1_2*g3*g4+4* 
    g1_2*g4_2+12*g1*g2_3+27*g1*g2_2*g3+18*g1*g2_2*g4+18*g1*g2*g3_2+24*g1*g2*g3*g4+6*  
    g1*g2*g4_2+3*g1*g3_3+6*g1*g3_2*g4+3*g1*g3*g4_2+2*g2_4+6*g2_3*g3+4*g2_3*g4+6*g2_2* 
    g3_2+8*g2_2*g3*g4+2*g2_2*g4_2+2*g2*g3_3+4*g2*g3_2*g4+2*g2*g3*g4_2))/(Dt3*g2*g3_2*
    g4*(g1+g2)*(g2+g3)*(g3+g4)*(g1+g2+g3)) ;

    // --- B4(3,5) -> [2,4]
    B4(2,4) = (dt2*(Dt6*g1_5+3*Dt6*g1_4*g2+2*Dt6*g1_4*g3+3*Dt6*g1_3*g2_2+4*Dt6*g1_3*g2*g3+
    Dt6*g1_3*g3_2+Dt6*g1_2*g2_3+2*Dt6*g1_2*g2_2*g3+Dt6*g1_2*g2*g3_2+5*Dt5*dt*    
    g1_4+12*Dt5*dt*g1_3*g2+8*Dt5*dt*g1_3*g3+9*Dt5*dt*g1_2*g2_2+12*Dt5*dt*g1_2*g2* 
    g3+3*Dt5*dt*g1_2*g3_2+2*Dt5*dt*g1*g2_3+4*Dt5*dt*g1*g2_2*g3+2*Dt5*dt*g1*g2*    
    g3_2+36*Dt4*dt2*g1_3+(197*Dt4*dt2*g1_2*g2)/3+(127*Dt4*dt2*g1_2*g3)/3+35*    
    Dt4*dt2*g1*g2_2+(140*Dt4*dt2*g1*g2*g3)/3+(35*Dt4*dt2*g1*g3_2)/3+(16*Dt4*   
    dt2*g2_3)/3+(32*Dt4*dt2*g2_2*g3)/3+(16*Dt4*dt2*g2*g3_2)/3+(137*Dt3*dt3*    
    g1_2)/2+(167*Dt3*dt3*g1*g2)/2+(107*Dt3*dt3*g1*g3)/2+(45*Dt3*dt3*g2_2)/2+30* 
    Dt3*dt3*g2*g3+(15*Dt3*dt3*g3_2)/2+(843*Dt2*dt4*g1)/5+(546*Dt2*dt4*g2)/5+  
    (297*Dt2*dt4*g3)/5+92*Dt*dt5))/(Dt8*g2*g3*(g1+g2)*g3g4_2*(g2+g3+g4)*(g1+g2+
    g3+g4))+(dt2*(Dt6*g1_6+4*Dt6*g1_5*g2+3*Dt6*g1_5*g3+6*Dt6*g1_4*g2_2+9*Dt6*   
    g1_4*g2*g3+3*Dt6*g1_4*g3_2+4*Dt6*g1_3*g2_3+9*Dt6*g1_3*g2_2*g3+6*Dt6*g1_3*g2*  
    g3_2+Dt6*g1_3*g3_3+Dt6*g1_2*g2_4+3*Dt6*g1_2*g2_3*g3+3*Dt6*g1_2*g2_2*g3_2+Dt6*
    g1_2*g2*g3_3+6*Dt5*dt*g1_5+20*Dt5*dt*g1_4*g2+15*Dt5*dt*g1_4*g3+24*Dt5*dt*g1_3*
    g2_2+36*Dt5*dt*g1_3*g2*g3+12*Dt5*dt*g1_3*g3_2+12*Dt5*dt*g1_2*g2_3+27*Dt5*dt*  
    g1_2*g2_2*g3+18*Dt5*dt*g1_2*g2*g3_2+3*Dt5*dt*g1_2*g3_3+2*Dt5*dt*g1*g2_4+6*Dt5*
    dt*g1*g2_3*g3+6*Dt5*dt*g1*g2_2*g3_2+2*Dt5*dt*g1*g2*g3_3+54*Dt4*dt2*g1_4+144*  
    Dt4*dt2*g1_3*g2+108*Dt4*dt2*g1_3*g3+(394*Dt4*dt2*g1_2*g2_2)/3+197*Dt4*dt2*
    g1_2*g2*g3+(197*Dt4*dt2*g1_2*g3_2)/3+(140*Dt4*dt2*g1*g2_3)/3+105*Dt4*dt2*g1*
    g2_2*g3+70*Dt4*dt2*g1*g2*g3_2+(35*Dt4*dt2*g1*g3_3)/3+(16*Dt4*dt2*g2_4)/3+16*
    Dt4*dt2*g2_3*g3+16*Dt4*dt2*g2_2*g3_2+(16*Dt4*dt2*g2*g3_3)/3+137*Dt3*dt3*  
    g1_3+274*Dt3*dt3*g1_2*g2+(411*Dt3*dt3*g1_2*g3)/2+167*Dt3*dt3*g1*g2_2+(501*  
    Dt3*dt3*g1*g2*g3)/2+(167*Dt3*dt3*g1*g3_2)/2+30*Dt3*dt3*g2_3+(135*Dt3*dt3* 
    g2_2*g3)/2+45*Dt3*dt3*g2*g3_2+(15*Dt3*dt3*g3_3)/2+(2529*Dt2*dt4*g1_2)/5+    
    (3372*Dt2*dt4*g1*g2)/5+(2529*Dt2*dt4*g1*g3)/5+(1092*Dt2*dt4*g2_2)/5+(1638*  
    Dt2*dt4*g2*g3)/5+(546*Dt2*dt4*g3_2)/5+552*Dt*dt5*g1+368*Dt*dt5*g2+276*Dt*   
    dt5*g3+(27968*dt6)/35))/(Dt8*g2*g3*g4*(g1+g2)*g3g4_2*(g2+g3+g4)*(g1+g2+g3+  
    g4)) ;

    // --- B4(4,4) -> [3,3]
    B4(3,3) = (dt2*(Dt6*g1_4+2*Dt6*g1_3*g2+Dt6*g1_2*g2_2+4*Dt5*dt*g1_3+6*Dt5*dt*g1_2*g2+2*
    Dt5*dt*g1*g2_2+(70*Dt4*dt2*g1_2)/3+(70*Dt4*dt2*g1*g2)/3+(16*Dt4*dt2*g2_2)/ 
    3+30*Dt3*dt3*g1+15*Dt3*dt3*g2+(249*Dt2*dt4)/5))/(Dt8*g3_2*g2g3_2*g1g2g3_2)+(dt2*(Dt6*g1_6+4*Dt6*g1_5*g2+2*Dt6*g1_5*g3+6*Dt6*g1_4*g2_2+6*Dt6*    
    g1_4*g2*g3+Dt6*g1_4*g3_2+4*Dt6*g1_3*g2_3+6*Dt6*g1_3*g2_2*g3+2*Dt6*g1_3*g2*    
    g3_2+Dt6*g1_2*g2_4+2*Dt6*g1_2*g2_3*g3+Dt6*g1_2*g2_2*g3_2+6*Dt5*dt*g1_5+20*    
    Dt5*dt*g1_4*g2+10*Dt5*dt*g1_4*g3+24*Dt5*dt*g1_3*g2_2+24*Dt5*dt*g1_3*g2*g3+4*  
    Dt5*dt*g1_3*g3_2+12*Dt5*dt*g1_2*g2_3+18*Dt5*dt*g1_2*g2_2*g3+6*Dt5*dt*g1_2*g2* 
    g3_2+2*Dt5*dt*g1*g2_4+4*Dt5*dt*g1*g2_3*g3+2*Dt5*dt*g1*g2_2*g3_2+54*Dt4*dt2*  
    g1_4+144*Dt4*dt2*g1_3*g2+72*Dt4*dt2*g1_3*g3+(394*Dt4*dt2*g1_2*g2_2)/3+(394* 
    Dt4*dt2*g1_2*g2*g3)/3+(70*Dt4*dt2*g1_2*g3_2)/3+(140*Dt4*dt2*g1*g2_3)/3+70*  
    Dt4*dt2*g1*g2_2*g3+(70*Dt4*dt2*g1*g2*g3_2)/3+(16*Dt4*dt2*g2_4)/3+(32*Dt4*  
    dt2*g2_3*g3)/3+(16*Dt4*dt2*g2_2*g3_2)/3+137*Dt3*dt3*g1_3+274*Dt3*dt3*g1_2* 
    g2+137*Dt3*dt3*g1_2*g3+167*Dt3*dt3*g1*g2_2+167*Dt3*dt3*g1*g2*g3+30*Dt3*    
    dt3*g1*g3_2+30*Dt3*dt3*g2_3+45*Dt3*dt3*g2_2*g3+15*Dt3*dt3*g2*g3_2+(2529*   
    Dt2*dt4*g1_2)/5+(3372*Dt2*dt4*g1*g2)/5+(1686*Dt2*dt4*g1*g3)/5+(1092*Dt2*   
    dt4*g2_2)/5+(1092*Dt2*dt4*g2*g3)/5+(249*Dt2*dt4*g3_2)/5+552*Dt*dt5*g1+368*  
    Dt*dt5*g2+184*Dt*dt5*g3+(27968*dt6)/35)+dt2*g4*(2*Dt6*g1_5+6*Dt6*g1_4*g2+2* 
    g3*Dt6*g1_4+6*Dt6*g1_3*g2_2+4*g3*Dt6*g1_3*g2+2*Dt6*g1_2*g2_3+2*g3*Dt6*g1_2*  
    g2_2+10*Dt5*dt*g1_4+24*Dt5*dt*g1_3*g2+8*g3*Dt5*dt*g1_3+18*Dt5*dt*g1_2*g2_2+12*
    g3*Dt5*dt*g1_2*g2+4*Dt5*dt*g1*g2_3+4*g3*Dt5*dt*g1*g2_2+72*Dt4*dt2*g1_3+(394* 
    Dt4*dt2*g1_2*g2)/3+(140*g3*Dt4*dt2*g1_2)/3+70*Dt4*dt2*g1*g2_2+(140*g3*Dt4* 
    dt2*g1*g2)/3+(32*Dt4*dt2*g2_3)/3+(32*g3*Dt4*dt2*g2_2)/3+137*Dt3*dt3*g1_2+  
    167*Dt3*dt3*g1*g2+60*g3*Dt3*dt3*g1+45*Dt3*dt3*g2_2+30*g3*Dt3*dt3*g2+(1686*
    Dt2*dt4*g1)/5+(1092*Dt2*dt4*g2)/5+(498*g3*Dt2*dt4)/5+184*Dt*dt5))/(Dt8*   
    g3_2*g4_2*g2g3_2*g1g2g3_2) ;

    // --- B4(4,5) -> [3,4]
    B4(3,4) = - (Dt*(184*dt7*g3+dt2*(552*dt5*g1+368*dt5*g2))+Dt5*(dt2*(6*dt*g1_5+20*dt*   
    g1_4*g2+24*dt*g1_3*g2_2+12*dt*g1_2*g2_3+2*dt*g1*g2_4)+dt2*g3*(10*dt*g1_4+24*dt*  
    g1_3*g2+18*dt*g1_2*g2_2+4*dt*g1*g2_3)+dt2*g3_2*(4*dt*g1_3+6*dt*g1_2*g2+2*dt*g1*  
    g2_2))+Dt3*(dt2*(137*dt3*g1_3+274*dt3*g1_2*g2+167*dt3*g1*g2_2+30*dt3*g2_3)+ 
    dt2*g3_2*(30*dt3*g1+15*dt3*g2)+dt2*g3*(137*dt3*g1_2+167*dt3*g1*g2+45*dt3*  
    g2_2))+Dt4*(dt2*(54*dt2*g1_4+144*dt2*g1_3*g2+(394*dt2*g1_2*g2_2)/3+(140*dt2*
    g1*g2_3)/3+(16*dt2*g2_4)/3)+dt2*g3_2*((70*dt2*g1_2)/3+(70*dt2*g1*g2)/3+(16*   
    dt2*g2_2)/3)+dt2*g3*(72*dt2*g1_3+(394*dt2*g1_2*g2)/3+70*dt2*g1*g2_2+(32*dt2*
    g2_3)/3))+Dt2*(dt2*((2529*dt4*g1_2)/5+(3372*dt4*g1*g2)/5+(1092*dt4*g2_2)/5)+ 
    (249*dt6*g3_2)/5+dt2*g3*((1686*dt4*g1)/5+(1092*dt4*g2)/5))+(27968*dt8)/35+   
    Dt6*(dt2*(g1_6+4*g1_5*g2+6*g1_4*g2_2+4*g1_3*g2_3+g1_2*g2_4)+dt2*g3*(2*g1_5+6*  
    g1_4*g2+6*g1_3*g2_2+2*g1_2*g2_3)+dt2*g3_2*(g1_4+2*g1_3*g2+g1_2*g2_2)))/(Dt8*g3* 
    g4_2*(g2+g3)*(g3+g4)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4)) - (Dt3*(dt2*(36*dt2* 
    g1_3+(197*dt2*g1_2*g2)/3+35*dt2*g1*g2_2+(16*dt2*g2_3)/3)+dt2*g3*((70*dt2*    
    g1_2)/3+(70*dt2*g1*g2)/3+(16*dt2*g2_2)/3))+Dt*((249*dt6*g3)/5+dt2*((843*dt4* 
    g1)/5+(546*dt4*g2)/5))+Dt5*(dt2*(g1_5+3*g1_4*g2+3*g1_3*g2_2+g1_2*g2_3)+dt2*g3*
    (g1_4+2*g1_3*g2+g1_2*g2_2))+Dt2*(dt2*((137*dt3*g1_2)/2+(167*dt3*g1*g2)/2+(45* 
    dt3*g2_2)/2)+dt2*g3*(30*dt3*g1+15*dt3*g2))+92*dt7+Dt4*(dt2*(5*dt*g1_4+12*  
    dt*g1_3*g2+9*dt*g1_2*g2_2+2*dt*g1*g2_3)+dt2*g3*(4*dt*g1_3+6*dt*g1_2*g2+2*dt*g1*  
    g2_2)))/(Dt7*g3*g4*(g2+g3)*(g3+g4)*(g1+g2+g3)*(g2+g3+g4)*(g1+g2+g3+g4))  ;

    // --- B4(5,5) -> [4,4]
    B4(4,4) =(Dt*(184*dt7*g3+dt2*(552*dt5*g1+368*dt5*g2))+Dt5*(dt2*(6*dt*g1_5+20*dt*g1_4*
    g2+24*dt*g1_3*g2_2+12*dt*g1_2*g2_3+2*dt*g1*g2_4)+dt2*g3*(10*dt*g1_4+24*dt*g1_3*  
    g2+18*dt*g1_2*g2_2+4*dt*g1*g2_3)+dt2*g3_2*(4*dt*g1_3+6*dt*g1_2*g2+2*dt*g1*g2_2))+
    Dt3*(dt2*(137*dt3*g1_3+274*dt3*g1_2*g2+167*dt3*g1*g2_2+30*dt3*g2_3)+dt2*   
    g3_2*(30*dt3*g1+15*dt3*g2)+dt2*g3*(137*dt3*g1_2+167*dt3*g1*g2+45*dt3*g2_2))+
    Dt4*(dt2*(54*dt2*g1_4+144*dt2*g1_3*g2+(394*dt2*g1_2*g2_2)/3+(140*dt2*g1*    
    g2_3)/3+(16*dt2*g2_4)/3)+dt2*g3_2*((70*dt2*g1_2)/3+(70*dt2*g1*g2)/3+(16*dt2* 
    g2_2)/3)+dt2*g3*(72*dt2*g1_3+(394*dt2*g1_2*g2)/3+70*dt2*g1*g2_2+(32*dt2*     
    g2_3)/3))+Dt2*(dt2*((2529*dt4*g1_2)/5+(3372*dt4*g1*g2)/5+(1092*dt4*g2_2)/5)+ 
    (249*dt6*g3_2)/5+dt2*g3*((1686*dt4*g1)/5+(1092*dt4*g2)/5))+(27968*dt8)/35+   
    Dt6*(dt2*(g1_6+4*g1_5*g2+6*g1_4*g2_2+4*g1_3*g2_3+g1_2*g2_4)+dt2*g3*(2*g1_5+6*  
    g1_4*g2+6*g1_3*g2_2+2*g1_2*g2_3)+dt2*g3_2*(g1_4+2*g1_3*g2+g1_2*g2_2)))/(Dt8*    
    g4_2*g3g4_2*g2g3g4_2*g1g2g3g4_2) ;


    return B4;
};

#endif
