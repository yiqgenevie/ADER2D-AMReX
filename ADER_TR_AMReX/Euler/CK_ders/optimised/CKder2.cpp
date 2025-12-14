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

void NUMERICAL_FLUX::CK2ndDer_optimised( )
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

	double u12 = m_Q_DXY[ 3 ][ 0 ] ; 
	double u13 = m_Q_DXY[ 3 ][ 1 ] ; 
	double u14 = m_Q_DXY[ 3 ][ 2 ] ; 
	double u15 = m_Q_DXY[ 3 ][ 3 ] ; 
		
	double u16 = m_Q_DXY[ 4 ][ 0 ] ; 
	double u17 = m_Q_DXY[ 4 ][ 1 ] ; 
	double u18 = m_Q_DXY[ 4 ][ 2 ] ; 
	double u19 = m_Q_DXY[ 4 ][ 3 ] ;
		
	double u20 = m_Q_DXY[ 5 ][ 0 ] ; 
	double u21 = m_Q_DXY[ 5 ][ 1 ] ; 
	double u22 = m_Q_DXY[ 5 ][ 2 ] ; 
	double u23 = m_Q_DXY[ 5 ][ 3 ] ;

	
	// ----------------------------------------------------------- //


	double rho1,momx1,momy1,Ene1;
	double rho2,momx2,momy2,Ene2;


	/*HERE MAXIMA CLEANED OUTPUT */

	{
		double term1 = 1/u0;
		double term2 = pow(u0,2);
		double term3 = 1/term2;
		double term4 = pow(u1,2);
		double term5 = pow(u2,2);
		double term6 = u7-1.0E+0*term1*u2*u6-1.0E+0*term1*u1*u5+5.0E-1*term3*term5*u4+5.0E-1*term3*term4*u4;
		double term7 = Gamma-1;
		double term8 = (-1.0E+0*term1*u1*u9)+5.0E-1*term3*term5*u8+5.0E-1*term3*term4*u8-1.0E+0*term1*u10*u2+u11;
		double term9 = (u3-5.0E-1*term1*term5-5.0E-1*term1*term4)*term7+u3;
		double term10 = pow(u0,3);
		double term11 = pow(u4,2);
		double term12 = -2*Gamma;
		double term13 = term12+2;
		double term14 = term12+6;
		double term15 = pow(u8,2);
		double term16 = Gamma-3;
		double term17 = pow(u6,2);
		double term18 = pow(u9,2);
		double term19 = pow(u10,2);
		double term20 = pow(u5,2);
		double term21 = 2*Gamma;
		double term22 = term21-2;
		double term23 = 4*Gamma;
		double term24 = term23-12;
		double term25 = term23-4;
		double term26 = pow(u0,4);
		double term27 = 1/term26;
		double term28 = pow(u1,3);
		double term29 = -3*Gamma;
		double term30 = term29+3;
		double term31 = term29+15;
		double term32 = Gamma-5;
		double term33 = -6*Gamma;
		double term34 = term33+6;
		double term35 = -4*Gamma;
		double term36 = term35+4;
		double term37 = term35+12;
		double term38 = 6*Gamma;
		double term39 = term38-6;
		double term40 = term10*u9*term22+term10*u6*term22+term2*u1*u8*term13+term2*u2*u4*term13;
		double term41 = term38-22;
		double term42 = u0*u1*u2*u4*term41;
		double term43 = Gamma-9;
		double term44 = 7*Gamma-7;
		double term45 = -10*Gamma;
		double term46 = pow(Gamma,2);
		double term47 = -2*term46;
		double term48 = term47+term45+24;
		double term49 = term47+term21;
		double term50 = term2*u2*u3*term49;
		double term51 = term46+Gamma-10;
		double term52 = pow(u2,3);
		double term53 = term46+Gamma-2;
		double term54 = term2*u1*u3*term49;
		double term55 = term46+term21-7;
		double term56 = term46+term21-3;
		double term57 = -term46;
		double term58 = term57-5*Gamma+12;
		double term59 = term57+Gamma;
		double term60 = 2*term46;
		double term61 = term60+term12;
		double term62 = term10*u3*term61;
		double term63 = term57+term29+4;
		double term64 = term57+Gamma+4;
		double term65 = term47+2;
		double term66 = term47+term35+6;
		double term67 = term60-2;
		double term68 = term60+term23-6;
		double term69 = -3*term46;
		double term70 = term69+term33+9;
		double term71 = term69+term33+21;
		double term72 = 4*term46;
		double term73 = term72+term35;
		double term74 = u0*u1*u3*term73;
		double term75 = term69+term29+6;
		double term76 = term69+term29+30;
		double term77 = u0*u2*u3*term73;
		double term78 = term12+10;
		double term79 = term2*u2*u9*term78;
		double term80 = u0*u1*u2*u8*term41;
		double term81 = term47+10;
		double term82 = term47+term33+8;
		double term83 = term2*u3*term49;
		double term84 = term60-Gamma-9;
		double term85 = term60+5*Gamma-7;
		double term86 = 16*Gamma;
		double term87 = term60+term86-18;
		double term88 = term46-9;
		double term89 = 3*term46;
		double term90 = term89+term23-7;
		double term91 = term60+term23-22;
		double term92 = -4*term46;
		double term93 = term92+term23;
		double term94 = term2*u3*term93;
		double term95 = term89-3;
		double term96 = 5*term46+term86-45;
		double term97 = 42-42*Gamma;
		double term98 = 8*term10*u3*Gamma;
		double term99 = 14-14*Gamma;
		double term100 = -12*Gamma;
		double term101 = term60+term100+10;
		double term102 = term60+term35+2;
		double term103 = term47+term23-2;
		double term104 = 12*Gamma;
		double term105 = term47+term104-6;
		double term106 = term26*u3*term73;
		double term107 = term47-18*Gamma+20;
		double term108 = term47+term12+4;
		double term109 = term72+term23;
		double term110 = -8*Gamma;
		double term111 = -8*term46;
		double term112 = term72+term104-16;
		double term113 = term10*u3*term93;
		double term114 = 6*term46;
		double term115 = term114+term100+6;
		double term116 = (-16*term46)-48*Gamma+64;
		double term117 = u0*term4*term5*(10*Gamma-10);
		double term118 = pow(u1,4);
		double term119 = term57+term21-1;
		double term120 = pow(u2,4);
		double term121 = 8*Gamma;
		double term122 = term46+term121-9;
		double term123 = term47+term33;
		double term124 = term104-4;
		double term125 = term111+term104-4;
		double term126 = term92-20*Gamma+8;
		double term127 = term92+32*Gamma-12;
		double term128 = term72+term121-4;
		double term129 = term60-30*Gamma+12;
		double term130 = term114+term45+4;
		double term131 = term4*term5*(40-40*Gamma);
		double term132 = term92-32*Gamma+36;
		double term133 = term72+term110+4;
		double term134 = -6*term46;
		double term135 = term134+term38;
		double term136 = term114+18*Gamma;
		double term137 = -36*Gamma;
		double term138 = term92+term137+40;
		double term139 = term92+term100;
		double term140 = term60+term104-14;
		double term141 = term114+48*Gamma-54;
		double term142 = (-10*term46)+20*Gamma-10;
		double term143 = term134+56*Gamma-50;
		double term144 = 12*term46;
		double term145 = term144+term100;
		double term146 = 16-16*Gamma;
		double term147 = term72+term137+32;
		double term148 = 38*Gamma-38;
		double term149 = term92-28*Gamma;
		double term150 = term72+74*Gamma-78;
		double term151 = term35-12*term46;
		double term152 = 8*term46+term38-14;
		double term153 = term144+42*Gamma-54;
		double term154 = term111+term110+16;

		rho1 = (-u5)-u10;
		momx1 = (-term6*term7)-term1*u2*u9+term3*u1*u2*u8-2*term1*u1*u5+term3*term4*u4-term1*u1*u10;
		momy1 = (-term8*term7)+term3*term5*u8-term1*u1*u6-term1*u2*u5+term3*u1*u2*u4-2*term1*u10*u2;
		Ene1 = (-term1*u2*(term8*term7+u11))-term1*u1*(term6*term7+u7)+term3*u2*u8*term9-term1*u5*term9+term3*u1*u4*term9-term1*u10*term9;
		rho2 = ((u9*(u0*u1*u8*term25-4*u0*u2*u4)+u6*(u0*u2*u4*term25+4*term2*u9-4*u0*u1*u8)+u10*(u0*u2*u8*term24+4*term2*u5-4*u0*u1*u4)+u5*(u0*u1*u4*term24-4*u0*u2*u8)+term10*u23*term22+term10*u15*term22+term2*term20*term14+term2*u2*u22*term14+term2*u1*u13*term14+term2*term19*term14+term2*term18*term13+term2*term17*term13+term2*u1*u21*term13+term2*u14*u2*term13+u12*(u0*term5*term7+u0*term4*term16)+u20*(u0*term4*term7+u0*term5*term16)+term15*(term5*term14+term4*term13)+term11*(term4*term14+term5*term13)+8*u1*u2*u4*u8+4*term2*u17*u2-4*u0*u1*u16*u2+4*term2*u1*u18)/term10)/2.0E+0;
		momx2 = (term27*(u5*(u4*(u0*term4*term96+u0*term5*term95+term94)+u0*u1*u2*u8*term91)+u6*(u8*(u0*term5*term90+u0*term4*term88+term83)+u0*u1*u2*u4*term87+term2*u2*u5*term66+term2*u1*u9*term78)+u10*(u4*(u0*term5*term85+u0*term4*term84+term83)+term2*u2*u6*term82+term2*u1*u5*term81+term80+term79)+u4*u8*(term77+term4*u2*term76+term52*term75)+term11*(term74+term28*term71+u1*term5*term70)+u7*(term10*u5*term68+term10*u10*term67+term2*u1*u4*term66+term2*u2*u8*term65)+u18*(term62+term2*term4*term64+term2*term5*term63)+u13*(term62+term2*term5*term59+term2*term4*term58)+u12*(u0*u1*term5*term56+u0*term28*term55+term54)+u16*(u0*term52*term53+u0*term4*u2*term51+term50)+term2*u1*term20*term48+u9*(u8*(u0*term4*term44+u0*term5*term43)+term42+term2*u2*u5*term37)+u11*term40+term10*u1*u15*term39+term10*u19*u2*term25+term10*u1*u23*term22+term2*u1*u2*u22*term14+term2*u1*term19*term14+term2*u1*u17*u2*term37+term2*u1*term18*term36+term2*u1*term17*term34+term2*u1*u14*u2*term34+u20*(u0*term28*term7+u0*u1*term5*term32)+u21*(term2*term4*term13+2*term2*term5)+term15*(u1*term5*term31+term28*term30)))/2.0E+0;
		momy2 = (term27*(u10*(u8*(u0*term5*term96+u0*term4*term95+term94)+u0*u1*u2*u4*term91+term2*u1*u9*term66+term2*u2*u5*term81+term2*u1*u6*term37)+u9*(u4*(u0*term4*term90+u0*term5*term88+term83)+u0*u1*u2*u8*term87+term2*u1*u5*term82)+u5*(u8*(u0*term4*term85+u0*term5*term84+term83)+term42)+term15*(term77+term52*term71+term4*u2*term70)+u4*u8*(term74+u1*term5*term76+term28*term75)+u11*(term10*u10*term68+term10*u5*term67+term2*u2*u8*term66+term2*u1*u4*term65)+u17*(term62+term2*term5*term64+term2*term4*term63)+u22*(term62+term2*term4*term59+term2*term5*term58)+u20*(u0*term4*u2*term56+u0*term52*term55+term50)+u16*(u0*term28*term53+u0*u1*term5*term51+term54)+term2*term19*u2*term48+u6*(u4*(u0*term5*term44+u0*term4*term43)+term80+term79+term2*u1*u5*term78)+u7*term40+term10*u2*u23*term39+term10*u1*u19*term25+term10*u15*u2*term22+term2*u2*term20*term14+term2*u1*u13*u2*term14+term2*u1*u18*u2*term37+term2*u2*term17*term36+term2*u2*term18*term34+term2*u1*u2*u21*term34+u12*(u0*term52*term7+u0*term4*u2*term32)+u14*(term2*term5*term13+2*term2*term4)+term11*(term4*u2*term31+term52*term30)))/2.0E+0;
		Ene2 = ((u10*(u4*(u0*u1*term5*term153+u0*term28*term152+term2*u1*u3*term151)+u8*(u0*term52*term150+term2*u2*u3*term149+u0*term4*u2*term148)+u5*(8*term10*u3*term46+term2*term5*term154+term2*term4*term154)+term2*u1*u2*u9*term147+term2*u1*u2*u6*term138)+u5*(u8*(u0*term4*u2*term153+u0*term52*term152+term2*u2*u3*term151)+u4*(u0*term28*term150+term2*u1*u3*term149+u0*u1*term5*term148))+u6*(u4*(term2*u2*u3*term145+u0*term4*u2*term143+u0*term52*term142)+u8*(u0*u1*term5*term141+u0*term28*term140+term2*u1*u3*term139)+term2*u1*u2*u5*term147+u9*(term98+term2*term5*term146+term2*term4*term146))+u9*(u8*(term2*u1*u3*term145+u0*u1*term5*term143+u0*term28*term142)+u4*(u0*term4*u2*term141+u0*term52*term140+term2*u2*u3*term139)+term2*u1*u2*u5*term138)+term15*(u3*(u0*term5*term136+u0*term4*term135)+term118*term133+term120*term132+term131)+term11*(u3*(u0*term4*term136+u0*term5*term135)+term120*term133+term118*term132+term131)+u7*(u4*(term2*term5*term130+term2*term4*term129+term113)+term10*u1*u10*term128+term10*u1*u5*term127+term2*u1*u2*u8*term126+term10*u2*u6*term125+term10*u2*u9*term124)+u11*(u8*(term2*term4*term130+term2*term5*term129+term113)+term10*u2*u5*term128+term10*u10*u2*term127+term2*u1*u2*u4*term126+term10*u1*u9*term125+term10*u1*u6*term124)+u12*(u3*(term2*term5*term61+term2*term4*term123)+u0*term118*term122+u0*term120*term119+term117)+u20*(u3*(term2*term4*term61+term2*term5*term123)+u0*term120*term122+u0*term118*term119+term117)+u4*u8*(u0*u1*u2*u3*(24*term46+24*Gamma)+u1*term52*term116+term28*u2*term116)+term17*(term2*term5*term115+term2*term4*term101+term113)+term18*(term2*term4*term115+term2*term5*term101+term113)+u16*(u0*u1*term52*term112+u0*term28*u2*term112+term2*u1*u2*u3*(term111+term110))+u17*(term10*u2*u3*term109+term2*term52*term108+term2*term4*u2*term107)+u18*(term10*u1*u3*term109+term2*term28*term108+term2*u1*term5*term107)+u23*(term106+term10*term5*term105+term10*term4*term103)+u15*(term106+term10*term4*term105+term10*term5*term103)+u14*(term2*term52*term102+term2*term4*u2*term101+term10*u2*u3*term93)+u21*(term2*term28*term102+term2*u1*term5*term101+term10*u1*u3*term93)+term26*pow(u7,2)*term73+term26*pow(u11,2)*term73+u22*(8*term10*u2*u3*Gamma+term2*term4*u2*term34+term2*term52*term99)+u13*(8*term10*u1*u3*Gamma+term2*u1*term5*term34+term2*term28*term99)+term20*(term98+term2*term5*term34+term2*term4*term97)+term19*(term98+term2*term4*term34+term2*term5*term97)+term10*u1*u19*u2*(term86-8))/pow(u0,5))/4.0E+0;
	}


	// ----------------------------------------------------------- //

	m_Q_DTIME[ 1 ][ 0 ] = rho1;
	m_Q_DTIME[ 1 ][ 1 ] = momx1;
	m_Q_DTIME[ 1 ][ 2 ] = momy1;
	m_Q_DTIME[ 1 ][ 3 ] = Ene1;

	m_Q_DTIME[ 2 ][ 0 ] = rho2;
	m_Q_DTIME[ 2 ][ 1 ] = momx2;
	m_Q_DTIME[ 2 ][ 2 ] = momy2;
	m_Q_DTIME[ 2 ][ 3 ] = Ene2;

}