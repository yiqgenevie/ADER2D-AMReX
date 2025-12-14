/* ------------------------------------------------------------------ */
/*                                                                    */
/*                      AMREX C++ GLOBAL SETUP                        */
/*                                                                    */
/*                                                                    */
/*   This File contains the declaration of all GLOBAL variables.      */
/*                                                                    */
/*                                                                    */
/* ------------------------------------------------------------------ */             

#ifndef _GLOBALVARIABLES_

	#define _GLOBALVARIABLES_
	
	// STD PACKAGES 

    #include <vector> 
	
	namespace GLOBAL
	{		
		/*
		// TR RECONSTRUCTION 
		*/
		
		extern int MTR ;		
		extern double dtConstant ; 		
		extern std::vector<double> dt_Vect ;		 
		extern std::vector<double> RH_TR_X ;
		extern std::vector<double> RH_TR_Y ; 
		extern std::vector<double> MX_TR_X ; 
		extern std::vector<double> MX_TR_Y ; 
		extern std::vector<double> MY_TR_X ; 
		extern std::vector<double> MY_TR_Y ; 
		extern std::vector<double> ET_TR_X ; 
		extern std::vector<double> ET_TR_Y ;
		
		extern std::vector<double> RH_TR_X_n ;
		extern std::vector<double> RH_TR_Y_n ; 
		extern std::vector<double> MX_TR_X_n ; 
		extern std::vector<double> MX_TR_Y_n ; 
		extern std::vector<double> MY_TR_X_n; 
		extern std::vector<double> MY_TR_Y_n ; 
		extern std::vector<double> ET_TR_X_n ; 
		extern std::vector<double> ET_TR_Y_n ;
	};
	
	    

#endif


/* ------------------------------------------------------------------ */             
/*                                                                    */
/*                        END OF THE FILE                             */
/*                                                                    */
/* ------------------------------------------------------------------ */ 



