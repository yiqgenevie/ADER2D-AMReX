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
#include <tuple>


// MY HEADER & MACROS

#include "SRC2D_HEADER.H"
#include "MACROS.H"
#include "NUM_FLUX.H"
#include "GLOBAL.H"


void NUMERICAL_FLUX::CK1stDer_optimised( )
{
	if( m_EXPANS == FLUX )
	{			
		amrex::Abort("flux expansion not tested yet. Aborted");	
	}

	double Gamma = m_Gam;

	double u0 = m_Q_DXY[ 0 ][ 0 ] ; 
	double u1 = m_Q_DXY[ 0 ][ 1 ] ; 
	double u2 = m_Q_DXY[ 0 ][ 2 ] ; 
	double u3 = m_Q_DXY[ 0 ][ 3 ] ; 

	double u4 = m_Q_DXY[ 1 ][ 0 ] ; 
	double u5 = m_Q_DXY[ 1 ][ 1 ] ; 
	double u6 = m_Q_DXY[ 1 ][ 2 ] ; 
	double u7 = m_Q_DXY[ 1 ][ 3 ] ;
		
	double u8 = m_Q_DXY[ 2 ][ 0 ] ; 
	double u9 = m_Q_DXY[ 2 ][ 1 ] ; 
	double u10 = m_Q_DXY[ 2 ][ 2 ] ; 
	double u11 = m_Q_DXY[ 2 ][ 3 ] ;

	// ----------------------------------------------------------- //


	double rho1,momx1,momy1,Ene1;

	/*HERE MAXIMA CLEANED OUTPUT */

	{
		double term1 = 1/u0;
		double term2 = 1/pow(u0,2);
		double term3 = pow(u1,2);
		double term4 = pow(u2,2);
		double term5 = u7-1.0E+0*term1*u2*u6-1.0E+0*term1*u1*u5+5.0E-1*term2*term4*u4+5.0E-1*term2*term3*u4;
		double term6 = Gamma-1;
		double term7 = (-1.0E+0*term1*u1*u9 )+5.0E-1*term2*term4*u8+5.0E-1*term2*term3*u8-1.0E+0*term1*u10*u2+u11;
		double term8 = (u3-5.0E-1*term1*term4-5.0E-1*term1*term3)*term6+u3;

		rho1 = (-u5)-u10;
		momx1 = (-term5*term6)-term1*u2*u9+term2*u1*u2*u8-2*term1*u1*u5+term2*term3*u4-term1*u1*u10;
		momy1 = (-term7*term6)+term2*term4*u8-term1*u1*u6-term1*u2*u5+term2*u1*u2*u4-2*term1*u10*u2;
		Ene1 = (-term1*u2*(term7*term6+u11))-term1*u1*(term5*term6+u7)+term2*u2*u8*term8-term1*u5*term8+term2*u1*u4*term8-term1*u10*term8;
	}


	// ----------------------------------------------------------- //

	m_Q_DTIME[ 1 ][ 0 ] = rho1;
	m_Q_DTIME[ 1 ][ 1 ] = momx1;
	m_Q_DTIME[ 1 ][ 2 ] = momy1;
	m_Q_DTIME[ 1 ][ 3 ] = Ene1;
	
}