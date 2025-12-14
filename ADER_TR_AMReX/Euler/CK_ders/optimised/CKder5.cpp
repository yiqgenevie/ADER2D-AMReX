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

void NUMERICAL_FLUX::CK5thDer_optimised( )
{

   if( m_EXPANS == FLUX )
	{			
		amrex::Abort("flux expansion not tested yet. Aborted");	
	}

	//amrex::Abort("CK FOR 5TH ORDER METHOD TO BE FIXED IN WXMAKIMA. ABORTED!");

	double Gamma = m_Gam;

	double u0 = m_Q_DXY[ 0 ][ 0 ] ; 
	double u1 = m_Q_DXY[ 0 ][ 1 ] ; 
	double u2 = m_Q_DXY[ 0 ][ 2 ] ; 
	double u3 = m_Q_DXY[ 0 ][ 3 ] ; 

	// x y 
	double u4 = m_Q_DXY[ 1 ][ 0 ] ; 
	double u5 = m_Q_DXY[ 1 ][ 1 ] ; 
	double u6 = m_Q_DXY[ 1 ][ 2 ] ; 
	double u7 = m_Q_DXY[ 1 ][ 3 ] ;
		
	double u8  = m_Q_DXY[ 2 ][ 0 ] ; 
	double u9  = m_Q_DXY[ 2 ][ 1 ] ; 
	double u10 = m_Q_DXY[ 2 ][ 2 ] ; 
	double u11 = m_Q_DXY[ 2 ][ 3 ] ;

	// xx xy yy 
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

	// xxx xxy xyy yyy
	double u24 = m_Q_DXY[ 6 ][ 0 ] ; 
	double u25 = m_Q_DXY[ 6 ][ 1 ] ; 
	double u26 = m_Q_DXY[ 6 ][ 2 ] ; 
	double u27 = m_Q_DXY[ 6 ][ 3 ] ; 
		
	double u28 = m_Q_DXY[ 7 ][ 0 ] ; 
	double u29 = m_Q_DXY[ 7 ][ 1 ] ; 
	double u30 = m_Q_DXY[ 7 ][ 2 ] ; 
	double u31 = m_Q_DXY[ 7 ][ 3 ] ;
		
	double u32 = m_Q_DXY[ 8 ][ 0 ] ; 
	double u33 = m_Q_DXY[ 8 ][ 1 ] ; 
	double u34 = m_Q_DXY[ 8 ][ 2 ] ; 
	double u35 = m_Q_DXY[ 8 ][ 3 ] ;
		
	double u36 = m_Q_DXY[ 9 ][ 0 ] ; 
	double u37 = m_Q_DXY[ 9 ][ 1 ] ; 
	double u38 = m_Q_DXY[ 9 ][ 2 ] ; 
	double u39 = m_Q_DXY[ 9 ][ 3 ] ;

	// xxxx xxxy xxyy xyyy yyyy
    double u40 = m_Q_DXY[ 10 ][ 0 ] ; 
	double u41 = m_Q_DXY[ 10 ][ 1 ] ; 
	double u42 = m_Q_DXY[ 10 ][ 2 ] ; 
	double u43 = m_Q_DXY[ 10 ][ 3 ] ; 
		
	double u44 = m_Q_DXY[ 11 ][ 0 ] ; 
	double u45 = m_Q_DXY[ 11 ][ 1 ] ; 
	double u46 = m_Q_DXY[ 11 ][ 2 ] ; 
	double u47 = m_Q_DXY[ 11 ][ 3 ] ;
		
	double u48 = m_Q_DXY[ 12 ][ 0 ] ; 
	double u49 = m_Q_DXY[ 12 ][ 1 ] ; 
	double u50 = m_Q_DXY[ 12 ][ 2 ] ; 
	double u51 = m_Q_DXY[ 12 ][ 3 ] ;

	double u52 = m_Q_DXY[ 13 ][ 0 ] ; 
	double u53 = m_Q_DXY[ 13 ][ 1 ] ; 
	double u54 = m_Q_DXY[ 13 ][ 2 ] ; 
	double u55 = m_Q_DXY[ 13 ][ 3 ] ;
		
	double u56 = m_Q_DXY[ 14 ][ 0 ] ; 
	double u57 = m_Q_DXY[ 14 ][ 1 ] ; 
	double u58 = m_Q_DXY[ 14 ][ 2 ] ; 
	double u59 = m_Q_DXY[ 14 ][ 3 ] ;

	// xxxxx xxxxy xxxyy xxyyy xyyyy yyyyyy

	double u60 = m_Q_DXY[ 15 ][ 0 ] ; 
	double u61 = m_Q_DXY[ 15 ][ 1 ] ; 
	double u62 = m_Q_DXY[ 15 ][ 2 ] ; 
	double u63 = m_Q_DXY[ 15 ][ 3 ] ; 
		
	double u64 = m_Q_DXY[ 16 ][ 0 ] ; 
	double u65 = m_Q_DXY[ 16 ][ 1 ] ; 
	double u66 = m_Q_DXY[ 16 ][ 2 ] ; 
	double u67 = m_Q_DXY[ 16 ][ 3 ] ;
		
	double u68 = m_Q_DXY[ 17 ][ 0 ] ; 
	double u69 = m_Q_DXY[ 17 ][ 1 ] ; 
	double u70 = m_Q_DXY[ 17 ][ 2 ] ; 
	double u71 = m_Q_DXY[ 17 ][ 3 ] ;

	double u72 = m_Q_DXY[ 18 ][ 0 ] ; 
	double u73 = m_Q_DXY[ 18 ][ 1 ] ; 
	double u74 = m_Q_DXY[ 18 ][ 2 ] ; 
	double u75 = m_Q_DXY[ 18 ][ 3 ] ;
		
	double u76 = m_Q_DXY[ 19 ][ 0 ] ; 
	double u77 = m_Q_DXY[ 19 ][ 1 ] ; 
	double u78 = m_Q_DXY[ 19 ][ 2 ] ; 
	double u79 = m_Q_DXY[ 19 ][ 3 ] ;

	double u80 = m_Q_DXY[ 20 ][ 0 ] ; 
	double u81 = m_Q_DXY[ 20 ][ 1 ] ; 
	double u82 = m_Q_DXY[ 20 ][ 2 ] ; 
	double u83 = m_Q_DXY[ 20 ][ 3 ] ;

	
	// ----------------------------------------------------------- //


	double rho1,momx1,momy1,Ene1;
	double rho2,momx2,momy2,Ene2;
    double rho3,momx3,momy3,Ene3;
    double rho4,momx4,momy4,Ene4;
	double rho5,momx5,momy5,Ene5;	

	// ----------------------------------------------------------- //
	
	{
		double Gamma_pow2 = pow(Gamma, 2);
		double Gamma_pow3 = pow(Gamma, 3);
		double Gamma_pow4 = pow(Gamma, 4);
		double Gamma_pow5 = pow(Gamma, 5);
		double u0_pow10 = pow(u0, 10);
		double u0_pow11 = pow(u0, 11);
		double u0_pow2 = pow(u0, 2);
		double u0_pow3 = pow(u0, 3);
		double u0_pow4 = pow(u0, 4);
		double u0_pow5 = pow(u0, 5);
		double u0_pow6 = pow(u0, 6);
		double u0_pow7 = pow(u0, 7);
		double u0_pow8 = pow(u0, 8);
		double u0_pow9 = pow(u0, 9);
		double u1_pow2 = pow(u1, 2);
		double u1_pow3 = pow(u1, 3);
		double u1_pow4 = pow(u1, 4);
		double u1_pow5 = pow(u1, 5);
		double u1_pow6 = pow(u1, 6);
		double u1_pow7 = pow(u1, 7);
		double u10_pow2 = pow(u10, 2);
		double u10_pow3 = pow(u10, 3);
		double u10_pow4 = pow(u10, 4);
		double u10_pow5 = pow(u10, 5);
		double u11_pow2 = pow(u11, 2);
		double u11_pow3 = pow(u11, 3);
		double u12_pow2 = pow(u12, 2);
		double u13_pow2 = pow(u13, 2);
		double u14_pow2 = pow(u14, 2);
		double u15_pow2 = pow(u15, 2);
		double u16_pow2 = pow(u16, 2);
		double u17_pow2 = pow(u17, 2);
		double u18_pow2 = pow(u18, 2);
		double u19_pow2 = pow(u19, 2);
		double u2_pow2 = pow(u2, 2);
		double u2_pow3 = pow(u2, 3);
		double u2_pow4 = pow(u2, 4);
		double u2_pow5 = pow(u2, 5);
		double u2_pow6 = pow(u2, 6);
		double u2_pow7 = pow(u2, 7);
		double u20_pow2 = pow(u20, 2);
		double u21_pow2 = pow(u21, 2);
		double u22_pow2 = pow(u22, 2);
		double u23_pow2 = pow(u23, 2);
		double u3_pow2 = pow(u3, 2);
		double u3_pow3 = pow(u3, 3);
		double u4_pow2 = pow(u4, 2);
		double u4_pow3 = pow(u4, 3);
		double u4_pow4 = pow(u4, 4);
		double u4_pow5 = pow(u4, 5);
		double u5_pow2 = pow(u5, 2);
		double u5_pow3 = pow(u5, 3);
		double u5_pow4 = pow(u5, 4);
		double u5_pow5 = pow(u5, 5);
		double u6_pow2 = pow(u6, 2);
		double u6_pow3 = pow(u6, 3);
		double u6_pow4 = pow(u6, 4);
		double u6_pow5 = pow(u6, 5);
		double u7_pow2 = pow(u7, 2);
		double u7_pow3 = pow(u7, 3);
		double u8_pow2 = pow(u8, 2);
		double u8_pow3 = pow(u8, 3);
		double u8_pow4 = pow(u8, 4);
		double u8_pow5 = pow(u8, 5);
		double u9_pow2 = pow(u9, 2);
		double u9_pow3 = pow(u9, 3);
		double u9_pow4 = pow(u9, 4);
		double u9_pow5 = pow(u9, 5);
		double term1 = u0_pow2;
		double term3 = u1_pow2;
		double term4 = u2_pow2;
		double term6 = u0_pow3;
		double term8 = u1_pow3;
		double term10 = u2_pow3;
		double term17 = u10_pow2;
		double term27 = u4_pow2;
		double term28 = u5_pow2;
		double term29 = u6_pow2;
		double term30 = u8_pow2;
		double term31 = u9_pow2;
		double term36 = u0_pow4;
		double term77 = Gamma_pow2;
		double term95 = u0_pow5;
		double term97 = u1_pow4;
		double term101 = u2_pow4;
		double term124 = u11_pow2;
		double term166 = u7_pow2;
		double term204 = u10_pow3;
		double term214 = u4_pow3;
		double term222 = u5_pow3;
		double term234 = u8_pow3;
		double term309 = u0_pow6;
		double term328 = 12*term36*term3;
		double term329 = 12*term36*term4;
		double term332 = -4*term6*term10;
		double term365 = u6_pow3;
		double term368 = -24*term95*u15;
		double term381 = 8*term36*u11;
		double term394 = u9_pow3;
		double term475 = 12*term36*u14;
		double term610 = -4*term36*term17;
		double term612 = -16*term95*u15;
		double term613 = -32*term36*u1*u18;
		double term679 = -4*term95*u15;
		double term696 = Gamma_pow3;
		double term708 = 24*term95*u11;
		double term714 = -12*term36*term3;
		double term715 = -12*term36*term4;
		double term741 = 16*term95*u19;
		double term743 = -12*term36*u13;
		double term781 = -4*term6*term8;
		double term796 = -2*term36*term3;
		double term817 = -4*term36*u13;
		double term876 = 4*term36*term3;
		double term877 = 4*term36*term4;
		double term908 = 8*term36*u13;
		double term970 = u0_pow7;
		double term981 = u1_pow5;
		double term987 = u2_pow5;
		double term1001 = 24*term6*term101;
		double term1032 = 24*term95*u1*u15;
		double term1037 = -16*term36*u11*u2;
		double term1042 = 8*term95*u11;
		double term1083 = -8*term6*term3*term4;
		double term1084 = term6*term101;
		double term1096 = -4*term95*u11;
		double term1102 = term6*term97;
		double term1105 = 6*term36*term4;
		double term1134 = 36*term36*term3;
		double term1154 = -16*term95*u19;
		double term1174 = -16*term6*term8;
		double term1181 = -4*term95*u13;
		double term1252 = -16*term95*u11;
		double term1257 = u3_pow2;
		double term1304 = 4*term36*u14;
		double term1338 = 4*term36*u1*term17;
		double term1347 = -16*term95*u13;
		double term1416 = -8*term36*term4;
		double term1423 = -16*term36*u13;
		double term1433 = 16*term95*u15;
		double term1474 = 40*term6*term4;
		double term1518 = u10_pow4;
		double term1520 = u12_pow2;
		double term1522 = u13_pow2;
		double term1524 = u14_pow2;
		double term1528 = u15_pow2;
		double term1530 = u16_pow2;
		double term1534 = u17_pow2;
		double term1538 = u18_pow2;
		double term1543 = u19_pow2;
		double term1551 = -96*term95*u15;
		double term1556 = -48*term95*u13;
		double term1557 = -160*term95*u18;
		double term1579 = u20_pow2;
		double term1582 = -32*term95*u1*u15;
		double term1588 = -24*term6*term8;
		double term1589 = 24*term36*term3;
		double term1591 = u21_pow2;
		double term1601 = u22_pow2;
		double term1606 = -32*term95*u14;
		double term1608 = -64*term95*u17;
		double term1611 = u23_pow2;
		double term1621 = 24*term309*u11;
		double term1625 = -32*term95*u11*u2;
		double term1651 = u4_pow4;
		double term1659 = 24*term36*term8;
		double term1685 = u5_pow4;
		double term1687 = 24*term36*term10;
		double term1689 = -24*term95*term3;
		double term1690 = -24*term95*term4;
		double term1694 = 16*term36*term10;
		double term1701 = 24*term36*term4;
		double term1707 = 48*term36*term3;
		double term1728 = u6_pow4;
		double term1741 = -64*term95*u18;
		double term1780 = u8_pow4;
		double term1802 = -48*term95*u14;
		double term1812 = -32*term95*u15;
		double term1815 = u9_pow4;
		double term1821 = -8*term95*u10*u11;
		double term1825 = 16*term95*u1*u15;
		double term1833 = 16*term95*u13;
		double term1860 = -24*term309*u15;
		double term1864 = 16*term95*u17;
		double term1867 = 16*term95*u1*u11;
		double term1877 = -24*term95*u14;
		double term1881 = -24*term95*u13;
		double term1892 = -24*term95*u18;
		double term1898 = -24*term95*u17;
		double term1904 = -40*term309*u11;
		double term1961 = 8*term36*term10;
		double term1964 = 8*term36*term8;
		double term1972 = -12*term36*term8;
		double term2008 = -12*term36*term10;
		double term2176 = 16*term95*u1*u13;
		double term2232 = 8*term95*u13;
		double term2235 = 8*term95*u15;
		double term2253 = 48*term95*u11*u2;
		double term2279 = 24*term95*u3;
		double term2297 = 4*term95*term3;
		double term2305 = -8*term36*term10;
		double term2316 = -16*term36*term8;
		double term2333 = -16*term36*term3;
		double term2353 = 8*term95*term4;
		double term2603 = -4*term95*term3;
		double term2604 = -4*term95*term4;
		double term2609 = 16*term36*term4;
		double term2680 = u0_pow8;
		double term2686 = 24*term309*term124;
		double term2750 = -72*term95*term4;
		double term2783 = 48*term36*term10;
		double term2809 = 72*term36*term10;
		double term2836 = -48*term95*term3*u2;
		double term2840 = 4*term36*term101;
		double term2849 = 48*term309*u11;
		double term2866 = -56*term95*term4;
		double term2912 = 240*term309*u15;
		double term2939 = 12*term36*term8;
		double term3056 = 72*term95*term4;
		double term3062 = 16*term309*u11*u2;
		double term3073 = 32*term309*u15;
		double term3110 = 72*term95*term3*u10;
		double term3161 = -40*term95*term3;
		double term3162 = -16*term95*term4;
		double term3166 = -8*term95*term10;
		double term3171 = -4*term36*term97;
		double term3173 = 12*term36*term101;
		double term3194 = -80*term95*u2*u3;
		double term3222 = 32*term36*term10;
		double term3225 = 8*term36*term97;
		double term3227 = -16*term95*term3;
		double term3231 = 8*term95*term10;
		double term3287 = -20*term95*term4;
		double term3319 = 80*term95*u13;
		double term3378 = -48*term95*u17;
		double term3463 = 64*term309*u15;
		double term3492 = -16*term95*u1*u17;
		double term3496 = 96*term95*u1*u11*u2;
		double term3501 = -32*term309*u11*u2;
		double term3504 = -80*term309*u13;
		double term3526 = -48*term309*u19;
		double term3548 = -48*term309*u11;
		double term3551 = 32*term309*u11*u2;
		double term3602 = 4*term309*term1257;
		double term3634 = 24*term95*term3;
		double term3635 = 24*term95*term4;
		double term3652 = -48*term36*term10;
		double term3655 = 32*term95*term4;
		double term3657 = -32*term36*term8;
		double term3705 = -32*term36*term10;
		double term3954 = -16*term95*u1*u19;
		double term3968 = -24*term95*u1*u14;
		double term3970 = 16*term309*u19;
		double term3987 = -16*term309*u15;
		double term4052 = -2*term36*term101;
		double term4054 = -8*term309*term1257;
		double term4065 = -8*term95*term4;
		double term4093 = -32*term95*term3;
		double term4116 = -12*term95*term8;
		double term4118 = (24*term309*u1*u3)+(-12*term95*u1*term4)+term4116;
		double term4217 = -128*term95*u13;
		double term4320 = -16*term95*u18;
		double term4337 = 4*term95*u13;
		double term4377 = 24*term309*u15;
		double term4434 = -8*term95*term3;
		double term4598 = -48*term309*u15;
		double term4666 = 24*term95*term10;
		double term4676 = 72*term95*term3;
		double term4848 = -32*term309*u17;
		double term4872 = 12*term36*term10;
		double term4902 = -8*term36*term101;
		double term4907 = -8*term95*term8;
		double term4943 = -12*term95*term10;
		double term4952 = 8*term95*term8;
		double term5034 = 24*term309*u14;
		double term5081 = 44*term36*u1*term4;
		double term5135 = -64*term309*u1*u15;
		double term5148 = -56*term95*u13;
		double term5168 = -32*term309*u10*u11;
		double term5171 = -64*term95*u1*u13;
		double term5191 = -80*term95*u1*u12;
		double term5218 = 16*term309*u11;
		double term5227 = 24*term309*u11*u2;
		double term5295 = -16*term95*term8;
		double term5342 = -20*term95*term3;
		double term5343 = -60*term95*term4;
		double term5345 = -24*term95*term10;
		double term5375 = 80*term36*term10;
		double term5386 = 40*term309*u3;
		double term5435 = -36*term95*term3;
		double term5647 = -56*term95*u1*u13;
		double term6003 = u1_pow6;
		double term6006 = -24*term970*term124;
		double term6010 = 48*term309*term124;
		double term6013 = 192*term309*u10*u11;
		double term6024 = u2_pow6;
		double term6048 = -72*term970*term124;
		double term6056 = -48*term95*term8;
		double term6059 = 24*term309*term3;
		double term6105 = -24*term95*term3*term4;
		double term6162 = 48*term36*term101;
		double term6206 = 24*term309*term4;
		double term6209 = -48*term95*term10;
		double term6211 = 60*term36*term97;
		double term6257 = u7_pow3;
		double term6258 = u11_pow3;
		double term6322 = -64*term95*term3;
		double term6410 = 96*term95*u1*u17;
		double term6436 = 64*term309*u1*u13;
		double term6450 = 24*term970*u11;
		double term6487 = 32*term95*term3;
		double term6525 = -32*term95*term8;
		double term6534 = -56*term95*u1*term4;
		double term6539 = 28*term36*term101;
		double term6595 = -8*term309*term4;
		double term6619 = -12*term309*term4;
		double term6673 = 96*term95*u14;
		double term6879 = 96*term95*u3;
		double term7026 = 96*term970*u15;
		double term7034 = -96*term309*u11*u2;
		double term7113 = -32*term309*term1257;
		double term7147 = -32*term309*term3;
		double term7149 = 8*term970*term1257;
		double term7209 = 16*term309*term1257;
		double term7234 = -48*term309*term3;
		double term7235 = -48*term309*term4;
		double term7238 = 16*term970*term1257;
		double term7247 = 40*term95*term8;
		double term7257 = 56*term95*term3*u2;
		double term7261 = -16*term309*term3;
		double term7262 = -32*term309*term4;
		double term7369 = 40*term309*term3;
		double term7373 = 64*term95*term8;
		double term7396 = -120*term95*term3;
		double term7527 = -64*term309*term1257;
		double term7559 = -240*term95*term4;
		double term7688 = 56*term309*term4;
		double term7699 = 48*term309*u10*u11;
		double term7746 = 48*term309*u14;
		double term7816 = 64*term309*term1257;
		double term7850 = -16*term970*term1257;
		double term7882 = 20*term36*term101;
		double term7894 = -144*term95*term3;
		double term8202 = 60*term36*term101;
		double term8224 = 48*term309*u19;
		double term8383 = 80*term309*u13;
		double term8393 = 80*term309*u17;
		double term8400 = 48*term970*u11;
		double term8442 = (-32*term95*u1*u2*u3)+(16*term36*u1*term10)+(16*term36*term8*u2);
		double term8478 = 8*term309*u1*term1257;
		double term8504 = -80*term95*term3;
		double term8505 = -80*term95*term4;
		double term8534 = 4*term95*term97;
		double term8594 = -24*term309*term3;
		double term8595 = -24*term309*term4;
		double term8631 = -32*term95*u1*u18;
		double term8641 = 32*term970*u15;
		double term8767 = u10_pow5;
		double term8804 = -120*term95*term8;
		double term8815 = -240*term95*term8;
		double term8829 = -120*term95*term10;
		double term8839 = 120*term309*term4;
		double term8857 = -360*term95*term10;
		double term8923 = -80*term970*u15;
		double term8963 = u4_pow5;
		double term9008 = -360*term95*term3;
		double term9020 = -40*term970*u11;
		double term9045 = u5_pow5;
		double term9073 = 360*term309*u13;
		double term9079 = -360*term95*u13;
		double term9208 = 80*term309*term3;
		double term9239 = 40*term309*term8;
		double term9246 = 40*term309*term10;
		double term9247 = -20*term95*term101;
		double term9328 = u8_pow5;
		double term9501 = -48*term970*u14;
		double term9533 = -48*term970*u21;
		double term9539 = 40*term309*u15;
		double term9659 = 16*term309*u10*u11;
		double term9681 = 144*term309*u11;
		double term9689 = -8*term970*u11;
		double term9714 = 160*term970*u11*u2;
		double term9793 = -48*term970*u3;
		double term9806 = -40*term95*term8;
		double term9862 = 60*term95*term3*term4;
		double term9870 = -272*term309*u15;
		double term9941 = 80*term309*term4;
		double term10018 = -24*term309*u14;
		double term10172 = -72*term309*u15;
		double term10278 = -72*term309*term4;
		double term10280 = 160*term970*u17;
		double term10594 = 64*term970*u11;
		double term10602 = -80*term309*term4;
		double term10815 = -8*term970*term1257;
		double term10829 = -24*term970*u15;
		double term10838 = -24*term970*u11;
		double term10858 = -184*term309*term3;
		double term10859 = 16*term309*term4;
		double term10877 = -4*term309*term4;
		double term10878 = 8*term970*u3;
		double term10900 = -40*term309*term8;
		double term11011 = -720*term6*term1257;
		double term11251 = 48*term309*term3;
		double term11262 = 40*term309*u1*u15;
		double term11288 = 48*term309*u15;
		double term11292 = 40*term309*u13;
		double term11403 = -40*term95*u13;
		double term11688 = 12*term309*term3;
		double term11734 = 56*term309*term3;
		double term11929 = 32*term309*u18;
		double term12038 = -8*term970*term124;
		double term12242 = -48*term95*term4;
		double term12288 = 8*term309*term3;
		double term12301 = 16*term309*term3;
		double term12342 = (24*term309*u2*u3)+term4943+(-12*term95*term3*u2);
		double term12695 = 240*term970*term124;
		double term12698 = -720*term309*term4;
		double term12851 = u6_pow5;
		double term12893 = 320*term970*u11;
		double term13033 = u9_pow5;
		double term13205 = 80*term970*u13;
		double term13376 = 80*term309*term10;
		double term13393 = -80*term309*term8;
		double term13423 = 160*term970*u11;
		double term13594 = 32*term95*term97;
		double term13658 = 96*term970*u11;
		double term13695 = 40*term36*term987;
		double term13821 = -80*term309*term3;
		double term13931 = 24*term309*u1*term17;
		double term13992 = 240*term309*term10;
		double term14040 = 8*term970*u19;
		double term14135 = 16*term309*u1*u11*u2;
		double term14141 = 80*term970*u11*u2;
		double term14154 = 48*term970*term1257;
		double term14211 = -192*term970*u11;
		double term14241 = 96*term970*term1257;
		double term14360 = 40*term970*term1257;
		double term14439 = -8*term309*term10;
		double term14547 = -96*term309*term4;
		double term14550 = 320*term309*term3;
		double term14731 = 8*term970*u1*term1257;
		double term14850 = 168*term309*term4;
		double term15390 = 112*term309*term4;
		double term15460 = -48*term970*term1257;
		double term15570 = -96*term970*term1257;
		double term15646 = -24*term309*term17;
		double term16050 = 48*term309*term4;
		double term16079 = 32*term309*term3;
		double term16351 = 12*term95*term101;
		double term16356 = -256*term309*u13;
		double term16459 = -80*term309*term3*u13;
		double term16463 = 160*term970*u13;
		double term16525 = -48*term970*u11;
		double term16726 = 24*term970*term1257;
		double term16816 = -96*term309*term3;
		double term17253 = 16*term970*term124;
		double term17517 = -56*term95*term8;
		double term17957 = -40*term970*term1257;
		double term19388 = 64*term970*u1*u15;
		double term19628 = -48*term309*u1*u14;
		double term20109 = 160*term970*term1257;
		double term20763 = 16*term970*u1*u19;
		double term21199 = -8*term309*term3*u19;
		double term21877 = u1_pow7;
		double term21879 = u2_pow7;
		double term23093 = u3_pow3;
		double term23481 = -1664*term36*term23093;
		double term24230 = 16*term970*u1*u11*u2;

		/* rho fifth derivative */

		rho5 = CK5_rho(Gamma,  u0,  u1,  u2,  u3,  u4, u5,  u6,  u7,  u8,  u9,  u10,
         u11,  u12,  u13,  u14,  u15,  u16,u17,  u18,  u19,  u20,  u21,  u22, u23,  u24,  u25,  u26,  u27,  u28,
         u29,  u30,  u31,  u32,  u33,  u34,
         u35,  u36,  u37,  u38,  u39,  u40,
         u41,  u42,  u43,  u44,  u45,  u46,
         u47,  u48,  u49,  u50,  u51,  u52,
         u53,  u54,  u55,  u56,  u57,  u58,
         u59,  u60,  u61,  u62,  u63,  u64,
		 u65,  u66,  u67,  u68,  u69,  u70,
		 u71,  u72,  u73,  u74,  u75,  u76,
		 u77,  u78,  u79,  u80,  u81,  u82,
		 u83, Gamma_pow2,  Gamma_pow3,  Gamma_pow4,  Gamma_pow5,  u0_pow10,  u0_pow11,
         u0_pow2,  u0_pow3,  u0_pow4,  u0_pow5,  u0_pow6,  u0_pow7,
         u0_pow8,  u0_pow9,  u1_pow2,  u1_pow3,  u1_pow4,  u1_pow5,
         u1_pow6,  u1_pow7,  u10_pow2,  u10_pow3,  u10_pow4,  u10_pow5,
         u11_pow2,  u11_pow3,  u12_pow2,  u13_pow2,  u14_pow2,  u15_pow2,
         u16_pow2,  u17_pow2,  u18_pow2,  u19_pow2,  u2_pow2,  u2_pow3,
         u2_pow4,  u2_pow5,  u2_pow6,  u2_pow7,  u20_pow2,  u21_pow2,
         u22_pow2,  u23_pow2,  u3_pow2,  u3_pow3,  u4_pow2,  u4_pow3,
         u4_pow4,  u4_pow5,  u5_pow2,  u5_pow3,  u5_pow4,  u5_pow5,
         u6_pow2,  u6_pow3,  u6_pow4,  u6_pow5,  u7_pow2,  u7_pow3,
         u8_pow2,  u8_pow3,  u8_pow4,  u8_pow5,  u9_pow2,  u9_pow3,
         u9_pow4,  u9_pow5,  term1,  term3,  term4,  term6,
         term8,  term10,  term17,  term27,  term28,  term29,
         term30,  term31,  term36,  term77,  term95,  term97,
         term101,  term124,  term166,  term204,  term214,  term222,
         term234,  term309,  term328,  term329,  term332,  term365,
         term368,  term381,  term394,  term475,  term610,  term612,
         term613,  term679,  term696,  term708,  term714,  term715,
         term741,  term743,  term781,  term796,  term817,  term876,
         term877,  term908,  term970,  term981,  term987,  term1001,
         term1032,  term1037,  term1042,  term1083,  term1084,  term1096,
         term1102,  term1105,  term1134,  term1154,  term1174,  term1181,
         term1252,  term1257,  term1304,  term1338,  term1347,  term1416,
         term1423,  term1433,  term1474,  term1518,  term1520,  term1522,
         term1524,  term1528,  term1530,  term1534,  term1538,  term1543,
         term1551,  term1556,  term1557,  term1579,  term1582,  term1588,
         term1589,  term1591,  term1601,  term1606,  term1608,  term1611,
         term1621,  term1625,  term1651,  term1659,  term1685,  term1687,
         term1689,  term1690,  term1694,  term1701,  term1707,  term1728,
         term1741,  term1780,  term1802,  term1812,  term1815,  term1821,
         term1825,  term1833,  term1860,  term1864,  term1867,  term1877,
         term1881,  term1892,  term1898,  term1904,  term1961,  term1964,
         term1972,  term2008,  term2176,  term2232,  term2235,  term2253,
         term2279,  term2297,  term2305,  term2316,  term2333,  term2353,
         term2603,  term2604,  term2609,  term2680,  term2686,  term2750,
         term2783,  term2809,  term2836,  term2840,  term2849,  term2866,
         term2912,  term2939,  term3056,  term3062,  term3073,  term3110,
         term3161,  term3162,  term3166,  term3171,  term3173,  term3194,
         term3222,  term3225,  term3227,  term3231,  term3287,  term3319,
         term3378,  term3463,  term3492,  term3496,  term3501,  term3504,
         term3526,  term3548,  term3551,  term3602,  term3634,  term3635,
         term3652,  term3655,  term3657,  term3705,  term3954,  term3968,
         term3970,  term3987,  term4052,  term4054,  term4065,  term4093,
         term4116,  term4118,  term4217,  term4320,  term4337,  term4377,
         term4434,  term4598,  term4666,  term4676,  term4848,  term4872,
         term4902,  term4907,  term4943,  term4952,  term5034,  term5081,
         term5135,  term5148,  term5168,  term5171,  term5191,  term5218,
         term5227,  term5295,  term5342,  term5343,  term5345,  term5375,
         term5386,  term5435,  term5647,  term6003,  term6006,  term6010,
         term6013,  term6024,  term6048,  term6056,  term6059,  term6105,
         term6162,  term6206,  term6209,  term6211,  term6257,  term6258,
         term6322,  term6410,  term6436,  term6450,  term6487,  term6525,
         term6534,  term6539,  term6595,  term6619,  term6673,  term6879,
         term7026,  term7034,  term7113,  term7147,  term7149,  term7209,
         term7234,  term7235,  term7238,  term7247,  term7257,  term7261,
         term7262,  term7369,  term7373,  term7396,  term7527,  term7559,
         term7688,  term7699,  term7746,  term7816,  term7850,  term7882,
         term7894,  term8202,  term8224,  term8383,  term8393,  term8400,
         term8442,  term8478,  term8504,  term8505,  term8534,  term8594,
         term8595,  term8631,  term8641,  term8767,  term8804,  term8815,
         term8829,  term8839,  term8857,  term8923,  term8963,  term9008,
         term9020,  term9045,  term9073,  term9079,  term9208,  term9239,
         term9246,  term9247,  term9328,  term9501,  term9533,  term9539,
         term9659,  term9681,  term9689,  term9714,  term9793,  term9806,
         term9862,  term9870,  term9941,  term10018,  term10172,  term10278,
         term10280,  term10594,  term10602,  term10815,  term10829,  term10838,
         term10858,  term10859,  term10877,  term10878,  term10900,  term11011,
         term11251,  term11262,  term11288,  term11292,  term11403,  term11688,
         term11734,  term11929,  term12038,  term12242,  term12288,  term12301,
         term12342,  term12695,  term12698,  term12851,  term12893,  term13033,
         term13205,  term13376,  term13393,  term13423,  term13594,  term13658,
         term13695,  term13821,  term13931,  term13992,  term14040,  term14135,
         term14141,  term14154,  term14211,  term14241,  term14360,  term14439,
         term14547,  term14550,  term14731,  term14850,  term15390,  term15460,
         term15570,  term15646,  term16050,  term16079,  term16351,  term16356,
         term16459,  term16463,  term16525,  term16726,  term16816,  term17253,
         term17517,  term17957,  term19388,  term19628,  term20109,  term20763,
         term21199,  term21877,  term21879,  term23093,  term23481,  term24230); 

		 /* Momx fifth derivative */

		momx5 = CK5_momx(Gamma,  u0,  u1,  u2,  u3,  u4, u5,  u6,  u7,  u8,  u9,  u10,
         u11,  u12,  u13,  u14,  u15,  u16,u17,  u18,  u19,  u20,  u21,  u22, u23,  u24,  u25,  u26,  u27,  u28,
         u29,  u30,  u31,  u32,  u33,  u34,
         u35,  u36,  u37,  u38,  u39,  u40,
         u41,  u42,  u43,  u44,  u45,  u46,
         u47,  u48,  u49,  u50,  u51,  u52,
         u53,  u54,  u55,  u56,  u57,  u58,
         u59,  u60,  u61,  u62,  u63,  u64,
		 u65,  u66,  u67,  u68,  u69,  u70,
		 u71,  u72,  u73,  u74,  u75,  u76,
		 u77,  u78,  u79,  u80,  u81,  u82,
		 u83, Gamma_pow2,  Gamma_pow3,  Gamma_pow4,  Gamma_pow5,  u0_pow10,  u0_pow11,
         u0_pow2,  u0_pow3,  u0_pow4,  u0_pow5,  u0_pow6,  u0_pow7,
         u0_pow8,  u0_pow9,  u1_pow2,  u1_pow3,  u1_pow4,  u1_pow5,
         u1_pow6,  u1_pow7,  u10_pow2,  u10_pow3,  u10_pow4,  u10_pow5,
         u11_pow2,  u11_pow3,  u12_pow2,  u13_pow2,  u14_pow2,  u15_pow2,
         u16_pow2,  u17_pow2,  u18_pow2,  u19_pow2,  u2_pow2,  u2_pow3,
         u2_pow4,  u2_pow5,  u2_pow6,  u2_pow7,  u20_pow2,  u21_pow2,
         u22_pow2,  u23_pow2,  u3_pow2,  u3_pow3,  u4_pow2,  u4_pow3,
         u4_pow4,  u4_pow5,  u5_pow2,  u5_pow3,  u5_pow4,  u5_pow5,
         u6_pow2,  u6_pow3,  u6_pow4,  u6_pow5,  u7_pow2,  u7_pow3,
         u8_pow2,  u8_pow3,  u8_pow4,  u8_pow5,  u9_pow2,  u9_pow3,
         u9_pow4,  u9_pow5,  term1,  term3,  term4,  term6,
         term8,  term10,  term17,  term27,  term28,  term29,
         term30,  term31,  term36,  term77,  term95,  term97,
         term101,  term124,  term166,  term204,  term214,  term222,
         term234,  term309,  term328,  term329,  term332,  term365,
         term368,  term381,  term394,  term475,  term610,  term612,
         term613,  term679,  term696,  term708,  term714,  term715,
         term741,  term743,  term781,  term796,  term817,  term876,
         term877,  term908,  term970,  term981,  term987,  term1001,
         term1032,  term1037,  term1042,  term1083,  term1084,  term1096,
         term1102,  term1105,  term1134,  term1154,  term1174,  term1181,
         term1252,  term1257,  term1304,  term1338,  term1347,  term1416,
         term1423,  term1433,  term1474,  term1518,  term1520,  term1522,
         term1524,  term1528,  term1530,  term1534,  term1538,  term1543,
         term1551,  term1556,  term1557,  term1579,  term1582,  term1588,
         term1589,  term1591,  term1601,  term1606,  term1608,  term1611,
         term1621,  term1625,  term1651,  term1659,  term1685,  term1687,
         term1689,  term1690,  term1694,  term1701,  term1707,  term1728,
         term1741,  term1780,  term1802,  term1812,  term1815,  term1821,
         term1825,  term1833,  term1860,  term1864,  term1867,  term1877,
         term1881,  term1892,  term1898,  term1904,  term1961,  term1964,
         term1972,  term2008,  term2176,  term2232,  term2235,  term2253,
         term2279,  term2297,  term2305,  term2316,  term2333,  term2353,
         term2603,  term2604,  term2609,  term2680,  term2686,  term2750,
         term2783,  term2809,  term2836,  term2840,  term2849,  term2866,
         term2912,  term2939,  term3056,  term3062,  term3073,  term3110,
         term3161,  term3162,  term3166,  term3171,  term3173,  term3194,
         term3222,  term3225,  term3227,  term3231,  term3287,  term3319,
         term3378,  term3463,  term3492,  term3496,  term3501,  term3504,
         term3526,  term3548,  term3551,  term3602,  term3634,  term3635,
         term3652,  term3655,  term3657,  term3705,  term3954,  term3968,
         term3970,  term3987,  term4052,  term4054,  term4065,  term4093,
         term4116,  term4118,  term4217,  term4320,  term4337,  term4377,
         term4434,  term4598,  term4666,  term4676,  term4848,  term4872,
         term4902,  term4907,  term4943,  term4952,  term5034,  term5081,
         term5135,  term5148,  term5168,  term5171,  term5191,  term5218,
         term5227,  term5295,  term5342,  term5343,  term5345,  term5375,
         term5386,  term5435,  term5647,  term6003,  term6006,  term6010,
         term6013,  term6024,  term6048,  term6056,  term6059,  term6105,
         term6162,  term6206,  term6209,  term6211,  term6257,  term6258,
         term6322,  term6410,  term6436,  term6450,  term6487,  term6525,
         term6534,  term6539,  term6595,  term6619,  term6673,  term6879,
         term7026,  term7034,  term7113,  term7147,  term7149,  term7209,
         term7234,  term7235,  term7238,  term7247,  term7257,  term7261,
         term7262,  term7369,  term7373,  term7396,  term7527,  term7559,
         term7688,  term7699,  term7746,  term7816,  term7850,  term7882,
         term7894,  term8202,  term8224,  term8383,  term8393,  term8400,
         term8442,  term8478,  term8504,  term8505,  term8534,  term8594,
         term8595,  term8631,  term8641,  term8767,  term8804,  term8815,
         term8829,  term8839,  term8857,  term8923,  term8963,  term9008,
         term9020,  term9045,  term9073,  term9079,  term9208,  term9239,
         term9246,  term9247,  term9328,  term9501,  term9533,  term9539,
         term9659,  term9681,  term9689,  term9714,  term9793,  term9806,
         term9862,  term9870,  term9941,  term10018,  term10172,  term10278,
         term10280,  term10594,  term10602,  term10815,  term10829,  term10838,
         term10858,  term10859,  term10877,  term10878,  term10900,  term11011,
         term11251,  term11262,  term11288,  term11292,  term11403,  term11688,
         term11734,  term11929,  term12038,  term12242,  term12288,  term12301,
         term12342,  term12695,  term12698,  term12851,  term12893,  term13033,
         term13205,  term13376,  term13393,  term13423,  term13594,  term13658,
         term13695,  term13821,  term13931,  term13992,  term14040,  term14135,
         term14141,  term14154,  term14211,  term14241,  term14360,  term14439,
         term14547,  term14550,  term14731,  term14850,  term15390,  term15460,
         term15570,  term15646,  term16050,  term16079,  term16351,  term16356,
         term16459,  term16463,  term16525,  term16726,  term16816,  term17253,
         term17517,  term17957,  term19388,  term19628,  term20109,  term20763,
         term21199,  term21877,  term21879,  term23093,  term23481,  term24230); 

		 /* Momy fifth derivative */

		momy5 = CK5_momy(Gamma,  u0,  u1,  u2,  u3,  u4, u5,  u6,  u7,  u8,  u9,  u10,
         u11,  u12,  u13,  u14,  u15,  u16,u17,  u18,  u19,  u20,  u21,  u22, u23,  u24,  u25,  u26,  u27,  u28,
         u29,  u30,  u31,  u32,  u33,  u34,
         u35,  u36,  u37,  u38,  u39,  u40,
         u41,  u42,  u43,  u44,  u45,  u46,
         u47,  u48,  u49,  u50,  u51,  u52,
         u53,  u54,  u55,  u56,  u57,  u58,
         u59,  u60,  u61,  u62,  u63,  u64,
		 u65,  u66,  u67,  u68,  u69,  u70,
		 u71,  u72,  u73,  u74,  u75,  u76,
		 u77,  u78,  u79,  u80,  u81,  u82,
		 u83, Gamma_pow2,  Gamma_pow3,  Gamma_pow4,  Gamma_pow5,  u0_pow10,  u0_pow11,
         u0_pow2,  u0_pow3,  u0_pow4,  u0_pow5,  u0_pow6,  u0_pow7,
         u0_pow8,  u0_pow9,  u1_pow2,  u1_pow3,  u1_pow4,  u1_pow5,
         u1_pow6,  u1_pow7,  u10_pow2,  u10_pow3,  u10_pow4,  u10_pow5,
         u11_pow2,  u11_pow3,  u12_pow2,  u13_pow2,  u14_pow2,  u15_pow2,
         u16_pow2,  u17_pow2,  u18_pow2,  u19_pow2,  u2_pow2,  u2_pow3,
         u2_pow4,  u2_pow5,  u2_pow6,  u2_pow7,  u20_pow2,  u21_pow2,
         u22_pow2,  u23_pow2,  u3_pow2,  u3_pow3,  u4_pow2,  u4_pow3,
         u4_pow4,  u4_pow5,  u5_pow2,  u5_pow3,  u5_pow4,  u5_pow5,
         u6_pow2,  u6_pow3,  u6_pow4,  u6_pow5,  u7_pow2,  u7_pow3,
         u8_pow2,  u8_pow3,  u8_pow4,  u8_pow5,  u9_pow2,  u9_pow3,
         u9_pow4,  u9_pow5,  term1,  term3,  term4,  term6,
         term8,  term10,  term17,  term27,  term28,  term29,
         term30,  term31,  term36,  term77,  term95,  term97,
         term101,  term124,  term166,  term204,  term214,  term222,
         term234,  term309,  term328,  term329,  term332,  term365,
         term368,  term381,  term394,  term475,  term610,  term612,
         term613,  term679,  term696,  term708,  term714,  term715,
         term741,  term743,  term781,  term796,  term817,  term876,
         term877,  term908,  term970,  term981,  term987,  term1001,
         term1032,  term1037,  term1042,  term1083,  term1084,  term1096,
         term1102,  term1105,  term1134,  term1154,  term1174,  term1181,
         term1252,  term1257,  term1304,  term1338,  term1347,  term1416,
         term1423,  term1433,  term1474,  term1518,  term1520,  term1522,
         term1524,  term1528,  term1530,  term1534,  term1538,  term1543,
         term1551,  term1556,  term1557,  term1579,  term1582,  term1588,
         term1589,  term1591,  term1601,  term1606,  term1608,  term1611,
         term1621,  term1625,  term1651,  term1659,  term1685,  term1687,
         term1689,  term1690,  term1694,  term1701,  term1707,  term1728,
         term1741,  term1780,  term1802,  term1812,  term1815,  term1821,
         term1825,  term1833,  term1860,  term1864,  term1867,  term1877,
         term1881,  term1892,  term1898,  term1904,  term1961,  term1964,
         term1972,  term2008,  term2176,  term2232,  term2235,  term2253,
         term2279,  term2297,  term2305,  term2316,  term2333,  term2353,
         term2603,  term2604,  term2609,  term2680,  term2686,  term2750,
         term2783,  term2809,  term2836,  term2840,  term2849,  term2866,
         term2912,  term2939,  term3056,  term3062,  term3073,  term3110,
         term3161,  term3162,  term3166,  term3171,  term3173,  term3194,
         term3222,  term3225,  term3227,  term3231,  term3287,  term3319,
         term3378,  term3463,  term3492,  term3496,  term3501,  term3504,
         term3526,  term3548,  term3551,  term3602,  term3634,  term3635,
         term3652,  term3655,  term3657,  term3705,  term3954,  term3968,
         term3970,  term3987,  term4052,  term4054,  term4065,  term4093,
         term4116,  term4118,  term4217,  term4320,  term4337,  term4377,
         term4434,  term4598,  term4666,  term4676,  term4848,  term4872,
         term4902,  term4907,  term4943,  term4952,  term5034,  term5081,
         term5135,  term5148,  term5168,  term5171,  term5191,  term5218,
         term5227,  term5295,  term5342,  term5343,  term5345,  term5375,
         term5386,  term5435,  term5647,  term6003,  term6006,  term6010,
         term6013,  term6024,  term6048,  term6056,  term6059,  term6105,
         term6162,  term6206,  term6209,  term6211,  term6257,  term6258,
         term6322,  term6410,  term6436,  term6450,  term6487,  term6525,
         term6534,  term6539,  term6595,  term6619,  term6673,  term6879,
         term7026,  term7034,  term7113,  term7147,  term7149,  term7209,
         term7234,  term7235,  term7238,  term7247,  term7257,  term7261,
         term7262,  term7369,  term7373,  term7396,  term7527,  term7559,
         term7688,  term7699,  term7746,  term7816,  term7850,  term7882,
         term7894,  term8202,  term8224,  term8383,  term8393,  term8400,
         term8442,  term8478,  term8504,  term8505,  term8534,  term8594,
         term8595,  term8631,  term8641,  term8767,  term8804,  term8815,
         term8829,  term8839,  term8857,  term8923,  term8963,  term9008,
         term9020,  term9045,  term9073,  term9079,  term9208,  term9239,
         term9246,  term9247,  term9328,  term9501,  term9533,  term9539,
         term9659,  term9681,  term9689,  term9714,  term9793,  term9806,
         term9862,  term9870,  term9941,  term10018,  term10172,  term10278,
         term10280,  term10594,  term10602,  term10815,  term10829,  term10838,
         term10858,  term10859,  term10877,  term10878,  term10900,  term11011,
         term11251,  term11262,  term11288,  term11292,  term11403,  term11688,
         term11734,  term11929,  term12038,  term12242,  term12288,  term12301,
         term12342,  term12695,  term12698,  term12851,  term12893,  term13033,
         term13205,  term13376,  term13393,  term13423,  term13594,  term13658,
         term13695,  term13821,  term13931,  term13992,  term14040,  term14135,
         term14141,  term14154,  term14211,  term14241,  term14360,  term14439,
         term14547,  term14550,  term14731,  term14850,  term15390,  term15460,
         term15570,  term15646,  term16050,  term16079,  term16351,  term16356,
         term16459,  term16463,  term16525,  term16726,  term16816,  term17253,
         term17517,  term17957,  term19388,  term19628,  term20109,  term20763,
         term21199,  term21877,  term21879,  term23093,  term23481,  term24230); 

		 /* Energy fifth derivative */

		Ene5 = CK5_Ene(Gamma,  u0,  u1,  u2,  u3,  u4, u5,  u6,  u7,  u8,  u9,  u10,
         u11,  u12,  u13,  u14,  u15,  u16,u17,  u18,  u19,  u20,  u21,  u22, u23,  u24,  u25,  u26,  u27,  u28,
         u29,  u30,  u31,  u32,  u33,  u34,
         u35,  u36,  u37,  u38,  u39,  u40,
         u41,  u42,  u43,  u44,  u45,  u46,
         u47,  u48,  u49,  u50,  u51,  u52,
         u53,  u54,  u55,  u56,  u57,  u58,
         u59,  u60,  u61,  u62,  u63,  u64,
		 u65,  u66,  u67,  u68,  u69,  u70,
		 u71,  u72,  u73,  u74,  u75,  u76,
		 u77,  u78,  u79,  u80,  u81,  u82,
		 u83, Gamma_pow2,  Gamma_pow3,  Gamma_pow4,  Gamma_pow5,  u0_pow10,  u0_pow11,
         u0_pow2,  u0_pow3,  u0_pow4,  u0_pow5,  u0_pow6,  u0_pow7,
         u0_pow8,  u0_pow9,  u1_pow2,  u1_pow3,  u1_pow4,  u1_pow5,
         u1_pow6,  u1_pow7,  u10_pow2,  u10_pow3,  u10_pow4,  u10_pow5,
         u11_pow2,  u11_pow3,  u12_pow2,  u13_pow2,  u14_pow2,  u15_pow2,
         u16_pow2,  u17_pow2,  u18_pow2,  u19_pow2,  u2_pow2,  u2_pow3,
         u2_pow4,  u2_pow5,  u2_pow6,  u2_pow7,  u20_pow2,  u21_pow2,
         u22_pow2,  u23_pow2,  u3_pow2,  u3_pow3,  u4_pow2,  u4_pow3,
         u4_pow4,  u4_pow5,  u5_pow2,  u5_pow3,  u5_pow4,  u5_pow5,
         u6_pow2,  u6_pow3,  u6_pow4,  u6_pow5,  u7_pow2,  u7_pow3,
         u8_pow2,  u8_pow3,  u8_pow4,  u8_pow5,  u9_pow2,  u9_pow3,
         u9_pow4,  u9_pow5,  term1,  term3,  term4,  term6,
         term8,  term10,  term17,  term27,  term28,  term29,
         term30,  term31,  term36,  term77,  term95,  term97,
         term101,  term124,  term166,  term204,  term214,  term222,
         term234,  term309,  term328,  term329,  term332,  term365,
         term368,  term381,  term394,  term475,  term610,  term612,
         term613,  term679,  term696,  term708,  term714,  term715,
         term741,  term743,  term781,  term796,  term817,  term876,
         term877,  term908,  term970,  term981,  term987,  term1001,
         term1032,  term1037,  term1042,  term1083,  term1084,  term1096,
         term1102,  term1105,  term1134,  term1154,  term1174,  term1181,
         term1252,  term1257,  term1304,  term1338,  term1347,  term1416,
         term1423,  term1433,  term1474,  term1518,  term1520,  term1522,
         term1524,  term1528,  term1530,  term1534,  term1538,  term1543,
         term1551,  term1556,  term1557,  term1579,  term1582,  term1588,
         term1589,  term1591,  term1601,  term1606,  term1608,  term1611,
         term1621,  term1625,  term1651,  term1659,  term1685,  term1687,
         term1689,  term1690,  term1694,  term1701,  term1707,  term1728,
         term1741,  term1780,  term1802,  term1812,  term1815,  term1821,
         term1825,  term1833,  term1860,  term1864,  term1867,  term1877,
         term1881,  term1892,  term1898,  term1904,  term1961,  term1964,
         term1972,  term2008,  term2176,  term2232,  term2235,  term2253,
         term2279,  term2297,  term2305,  term2316,  term2333,  term2353,
         term2603,  term2604,  term2609,  term2680,  term2686,  term2750,
         term2783,  term2809,  term2836,  term2840,  term2849,  term2866,
         term2912,  term2939,  term3056,  term3062,  term3073,  term3110,
         term3161,  term3162,  term3166,  term3171,  term3173,  term3194,
         term3222,  term3225,  term3227,  term3231,  term3287,  term3319,
         term3378,  term3463,  term3492,  term3496,  term3501,  term3504,
         term3526,  term3548,  term3551,  term3602,  term3634,  term3635,
         term3652,  term3655,  term3657,  term3705,  term3954,  term3968,
         term3970,  term3987,  term4052,  term4054,  term4065,  term4093,
         term4116,  term4118,  term4217,  term4320,  term4337,  term4377,
         term4434,  term4598,  term4666,  term4676,  term4848,  term4872,
         term4902,  term4907,  term4943,  term4952,  term5034,  term5081,
         term5135,  term5148,  term5168,  term5171,  term5191,  term5218,
         term5227,  term5295,  term5342,  term5343,  term5345,  term5375,
         term5386,  term5435,  term5647,  term6003,  term6006,  term6010,
         term6013,  term6024,  term6048,  term6056,  term6059,  term6105,
         term6162,  term6206,  term6209,  term6211,  term6257,  term6258,
         term6322,  term6410,  term6436,  term6450,  term6487,  term6525,
         term6534,  term6539,  term6595,  term6619,  term6673,  term6879,
         term7026,  term7034,  term7113,  term7147,  term7149,  term7209,
         term7234,  term7235,  term7238,  term7247,  term7257,  term7261,
         term7262,  term7369,  term7373,  term7396,  term7527,  term7559,
         term7688,  term7699,  term7746,  term7816,  term7850,  term7882,
         term7894,  term8202,  term8224,  term8383,  term8393,  term8400,
         term8442,  term8478,  term8504,  term8505,  term8534,  term8594,
         term8595,  term8631,  term8641,  term8767,  term8804,  term8815,
         term8829,  term8839,  term8857,  term8923,  term8963,  term9008,
         term9020,  term9045,  term9073,  term9079,  term9208,  term9239,
         term9246,  term9247,  term9328,  term9501,  term9533,  term9539,
         term9659,  term9681,  term9689,  term9714,  term9793,  term9806,
         term9862,  term9870,  term9941,  term10018,  term10172,  term10278,
         term10280,  term10594,  term10602,  term10815,  term10829,  term10838,
         term10858,  term10859,  term10877,  term10878,  term10900,  term11011,
         term11251,  term11262,  term11288,  term11292,  term11403,  term11688,
         term11734,  term11929,  term12038,  term12242,  term12288,  term12301,
         term12342,  term12695,  term12698,  term12851,  term12893,  term13033,
         term13205,  term13376,  term13393,  term13423,  term13594,  term13658,
         term13695,  term13821,  term13931,  term13992,  term14040,  term14135,
         term14141,  term14154,  term14211,  term14241,  term14360,  term14439,
         term14547,  term14550,  term14731,  term14850,  term15390,  term15460,
         term15570,  term15646,  term16050,  term16079,  term16351,  term16356,
         term16459,  term16463,  term16525,  term16726,  term16816,  term17253,
         term17517,  term17957,  term19388,  term19628,  term20109,  term20763,
         term21199,  term21877,  term21879,  term23093,  term23481,  term24230); 
						
	}


	m_Q_DTIME[ 5 ][ 0 ] = rho5;
	m_Q_DTIME[ 5 ][ 1 ] = momx5;
	m_Q_DTIME[ 5 ][ 2 ] = momy5;
	m_Q_DTIME[ 5 ][ 3 ] = Ene5;
	
}