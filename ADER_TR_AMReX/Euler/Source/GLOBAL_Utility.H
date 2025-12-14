/* ------------------------------------------------------------------ */
/*                                                                    */
/*                      AMREX C++ GLOBAL SETUP                        */
/*                                                                    */
/*                                                                    */
/*   This File contains the routines to declare and update the TR     */
/*   Global variables.                                                */
/*                                                                    */
/*                                                                    */
/* ------------------------------------------------------------------ */             

#ifndef _GLOBALVARIABLES_UTILITY_

	#define _GLOBALVARIABLES_UTILITY_
	
	// INCLUDE 
	
	#include <AmrLevelAdv.H>
		
    #include <vector> 
    #include <string>
    #include "SRC2D_HEADER.H"
    #include "GLOBAL.H"
	#include <PARAMETERS.H>
    
     
    // Global Variables 

	int GLOBAL::MTR ; 
	double GLOBAL::dtConstant ; 
	std::vector<double> GLOBAL::dt_Vect ; 
	std::vector<double> GLOBAL::RH_TR_X ;  
	std::vector<double> GLOBAL::RH_TR_Y ;  
	std::vector<double> GLOBAL::MX_TR_X ;  
	std::vector<double> GLOBAL::MX_TR_Y ;  
	std::vector<double> GLOBAL::MY_TR_X ;  
	std::vector<double> GLOBAL::MY_TR_Y ;  
	std::vector<double> GLOBAL::ET_TR_X ;  
	std::vector<double> GLOBAL::ET_TR_Y ; 
	std::vector<double> GLOBAL::RH_TR_X_n ;  
	std::vector<double> GLOBAL::RH_TR_Y_n ;  
	std::vector<double> GLOBAL::MX_TR_X_n;  
	std::vector<double> GLOBAL::MX_TR_Y_n ;  
	std::vector<double> GLOBAL::MY_TR_X_n ;  
	std::vector<double> GLOBAL::MY_TR_Y_n ;  
	std::vector<double> GLOBAL::ET_TR_X_n ;  
	std::vector<double> GLOBAL::ET_TR_Y_n ;
	
	void ResizeGlobalTRVector( ) 
	{
		PARAMETERS_READ *Params = Params->getInstance() ;
		
		int M   = Params->getAccuracy() ;
		int NX  = Params->getNCELLS(0) ;
		int NY  = Params->getNCELLS(1) ;
		int NPS = Params->getNSPACE() ;
		
		GLOBAL::MTR = M ; 		
			
		if( Params->getGRPSOLV() == 0 || Params->getGRPSOLV() == 1 )
			GLOBAL::MTR = (	Params->getGRPSOLV() == 0 ) ? M-1 : M-2 ; 
		
		GLOBAL::dt_Vect.resize(GLOBAL::MTR) ; 				
		GLOBAL::RH_TR_X.resize(NPS*GLOBAL::MTR*(NX+1)*NY) ;  
		GLOBAL::RH_TR_Y.resize(NPS*GLOBAL::MTR*(NY+1)*NX) ;  
		GLOBAL::MX_TR_X.resize(NPS*GLOBAL::MTR*(NX+1)*NY) ;  
		GLOBAL::MX_TR_Y.resize(NPS*GLOBAL::MTR*(NY+1)*NX) ;  
		GLOBAL::MY_TR_X.resize(NPS*GLOBAL::MTR*(NX+1)*NY) ;  
		GLOBAL::MY_TR_Y.resize(NPS*GLOBAL::MTR*(NY+1)*NX) ;  
		GLOBAL::ET_TR_X.resize(NPS*GLOBAL::MTR*(NX+1)*NY) ;  
		GLOBAL::ET_TR_Y.resize(NPS*GLOBAL::MTR*(NY+1)*NX) ;
		
		GLOBAL::RH_TR_X_n.resize(NPS*(NX+1)*NY) ;  
		GLOBAL::RH_TR_Y_n.resize(NPS*(NY+1)*NX) ;  
		GLOBAL::MX_TR_X_n.resize(NPS*(NX+1)*NY) ;  
		GLOBAL::MX_TR_Y_n.resize(NPS*(NY+1)*NX) ;  
		GLOBAL::MY_TR_X_n.resize(NPS*(NX+1)*NY) ;  
		GLOBAL::MY_TR_Y_n.resize(NPS*(NY+1)*NX) ;  
		GLOBAL::ET_TR_X_n.resize(NPS*(NX+1)*NY) ;  
		GLOBAL::ET_TR_Y_n.resize(NPS*(NY+1)*NX) ;				
	}
	
	void UpdateGlobalTRVector( int rank )
	{
	    using namespace GLOBAL ;
				
		PARAMETERS_READ *Params = Params->getInstance() ;
		
		int NX = Params->getNCELLS(0) ;
		int NY = Params->getNCELLS(1) ;
		int NPS = Params->getNSPACE() ;  
		
		RH_TR_X.erase(RH_TR_X.begin(),RH_TR_X.begin()+NPS*(NX+1)*NY) ;
		MX_TR_X.erase(MX_TR_X.begin(),MX_TR_X.begin()+NPS*(NX+1)*NY) ;
		MY_TR_X.erase(MY_TR_X.begin(),MY_TR_X.begin()+NPS*(NX+1)*NY) ;
		ET_TR_X.erase(ET_TR_X.begin(),ET_TR_X.begin()+NPS*(NX+1)*NY) ;
				
		RH_TR_X.reserve(RH_TR_X.size() + RH_TR_X_n.size()) ; 
		MX_TR_X.reserve(MX_TR_X.size() + MX_TR_X_n.size()) ; 
		MY_TR_X.reserve(MY_TR_X.size() + MY_TR_X_n.size()) ; 
		ET_TR_X.reserve(ET_TR_X.size() + ET_TR_X_n.size()) ; 
		
		RH_TR_X.insert(RH_TR_X.end(),RH_TR_X_n.begin(),RH_TR_X_n.end());
		MX_TR_X.insert(MX_TR_X.end(),MX_TR_X_n.begin(),MX_TR_X_n.end());
		MY_TR_X.insert(MY_TR_X.end(),MY_TR_X_n.begin(),MY_TR_X_n.end());
		ET_TR_X.insert(ET_TR_X.end(),ET_TR_X_n.begin(),ET_TR_X_n.end());		
		
		RH_TR_Y.erase(RH_TR_Y.begin(),RH_TR_Y.begin()+NPS*(NY+1)*NX) ;
		MX_TR_Y.erase(MX_TR_Y.begin(),MX_TR_Y.begin()+NPS*(NY+1)*NX) ;
		MY_TR_Y.erase(MY_TR_Y.begin(),MY_TR_Y.begin()+NPS*(NY+1)*NX) ;
		ET_TR_Y.erase(ET_TR_Y.begin(),ET_TR_Y.begin()+NPS*(NY+1)*NX) ;
				
		RH_TR_Y.reserve(RH_TR_Y.size() + RH_TR_Y_n.size()) ; 
		MX_TR_Y.reserve(MX_TR_Y.size() + MX_TR_Y_n.size()) ; 
		MY_TR_Y.reserve(MY_TR_Y.size() + MY_TR_Y_n.size()) ; 
		ET_TR_Y.reserve(ET_TR_Y.size() + ET_TR_Y_n.size()) ; 
		
		RH_TR_Y.insert(RH_TR_Y.end(),RH_TR_Y_n.begin(),RH_TR_Y_n.end());
		MX_TR_Y.insert(MX_TR_Y.end(),MX_TR_Y_n.begin(),MX_TR_Y_n.end());
		MY_TR_Y.insert(MY_TR_Y.end(),MY_TR_Y_n.begin(),MY_TR_Y_n.end());
		ET_TR_Y.insert(ET_TR_Y.end(),ET_TR_Y_n.begin(),ET_TR_Y_n.end());				
	}  
    
#endif


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 



