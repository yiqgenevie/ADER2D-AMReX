
module ADER_FORTRAN  

! *********************************************************************!
!  FORTRAN SUBROUTINES TO SPEED UP THE ADER METHOD
! *********************************************************************!

implicit none 

	INTEGER :: NVARS = 4 
	REAL(8), PARAMETER ::  gamma = 1.4	
	REAL(8) :: EPS = 1D-6
	REAL(8), parameter :: pi= 3.141592653589793

PUBLIC :: DERIVSOLVERX
PUBLIC :: DERIVSOLVERY
PUBLIC :: WENOX_3
PUBLIC :: WENOX_4
PUBLIC :: WENOY_3	
PUBLIC :: CAUCHY_KOWA_FORT

CONTAINS 

	SUBROUTINE DERIVSOLVERX(LV_IN,RV_IN,LAMS,QL,QR,Q_DXY) &
	bind(C, name="DERIVSOLVERX")

		REAL(8) QL(4),QR(4),LAMS(4),DQ(4),DELTA(4)
		! matrix of  right and left  eigenvectors
		REAL(8) LV_IN(1:NVARS*NVARS), RV_IN(1:NVARS*NVARS) 
		REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
		integer k,i,j
		! the final result
		REAL(8) Q_DXY(4)
				
		DO i = 1,NVARS		
			DO j = 1,NVARS
				LV(i,j) = LV_IN((i-1)*NVARS+j)
				RV(i,j) = RV_IN((i-1)*NVARS+j)
			END DO 
		END DO
		
		! Now select cases

		IF ( LAMS(1) .GE. 0) THEN 
			Q_DXY = QL
			RETURN
		END IF   

		IF ( LAMS(4) .LE. 0) THEN
			Q_DXY = QR
			RETURN
		END IF   

		! Now select left of right star values
		! lam(2) = lam(3)

		! Jump of variables over x=0
		DQ = QR-QL

		If (LAMS(2) .GE. 0.D0 ) THEN 
			! left star values
			! Compute delta(1)
			DELTA(1)  = 0.D0
			Do k=1,4
				Delta(1) = Delta(1) + Lv(1,k)*DQ(k)
			Enddo
			do k=1,4
				Q_DXY(k) = QL(k) + Rv(k,1)*Delta(1)
			enddo
		Else
			! right star values
			! Compute delta(4)
			DELTA(4) = 0.D0
			Do k=1,4
				Delta(4) = Delta(4) + Lv(4,k)*DQ(k)
			Enddo
			do k=1,4
				Q_DXY(k) = QR(k) - Rv(K,4)*Delta(4)
			enddo
		Endif

	END SUBROUTINE
	
	
	SUBROUTINE DERIVSOLVERY(LV_IN,RV_IN,LAMS,QL,QR,Q_DXY)&
	bind(C, name="DERIVSOLVERY")

		REAL(8) QL(4),QR(4),LAMS(4),DQ(4),DELTA(4)
		! matrix of  right and left  eigenvectors
		REAL(8) LV_IN(1:NVARS*NVARS), RV_IN(1:NVARS*NVARS) 
		REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
		REAL(8) S
		integer k,i,j
		! the final result
		REAL(8) Q_DXY(4)
		
		DO i = 1,NVARS		
			DO j = 1,NVARS
				LV(i,j) = LV_IN((i-1)*NVARS+j)
				RV(i,j) = RV_IN((i-1)*NVARS+j)
			END DO 
		END DO

		! First of all swap 2 and 3 components
		S = QL(3)
		QL(3) = QL(2)
		QL(2) = S

		S = QR(3)
		QR(3) = QR(2)
		QR(2) = S

		If ( lams(1) .ge. 0) then
			Q_DXY = QL
			GOTO 101
		Endif  

		If ( lams(4) .le. 0) then
			Q_DXY = QR
			GOTO 101
		Endif  

		! Now select left of right star values
		! lam(2) = lam(3)

		! Jump of variables over x=0
		DQ = QR-QL

		If (lams(2) .ge. 0. ) then
			! left star values
			! Compute delta(1)
			Delta(1) = 0.D0
			Do k=1,4
				Delta(1) = Delta(1) + Lv(1,k)*DQ(k)
			Enddo
			do k=1,4
				Q_DXY(k) = QL(k) + Rv(k,1)*Delta(1)
			enddo
		Else
			! right star values
			! Compute delta(4)
			Delta(4)  =0.
			Do k=1,4
				Delta(4) = Delta(4) + Lv(4,k)*DQ(k)
			Enddo
			do k=1,4
				Q_DXY(k) = QR(k) - Rv(K,4)*Delta(4)
			enddo
		Endif
		
		101 Continue
		! swap back
		S = Q_DXY(3)
		Q_DXY(3) = Q_DXY(2)
		Q_DXY(2) = S
	
	END SUBROUTINE DERIVSOLVERY

	SUBROUTINE WENO1_3(U1D,UL,UR,ULX,URX,H)
		
		REAL(8) U1D(-2:3),h,u0,u1,u2
		Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3,AL0,AL1,AL2,M0,M1,M2
		REAL(8) UL,UR,ULX,URX


		DD0 = 3.D0/10; DD1 = 3.D0/5; DD2 = 1.D0/10

		IPS0 = (13.D0/12)*(U1d(0) - 2*U1d(+1) + U1d(+2))**2 +      0.25D0*(3*U1d(0) - 4*U1d(+1) + U1d(+2))**2
		IPS1 = (13.D0/12)*(U1d(-1) - 2*U1d(0) + U1d(+1))**2 +      0.25D0*(U1d(-1) - U1d(+1) )**2
		IPS2 = (13.D0/12)*(U1d(-2) - 2*U1d(-1) + U1d(0))**2 +      0.25D0*(U1d(-2) - 4*U1d(-1) + 3*U1d(0))**2

		AL0 =  DD0/(eps+IPS0)**2
		AL1 =  DD1/(eps+IPS1)**2
		AL2 =  DD2/(eps+IPS2)**2

		M0 = AL0/(AL0+AL1+AL2)
		M1 = AL1/(AL0+AL1+AL2)
		M2 = AL2/(AL0+AL1+AL2)

		u0 =  - U1D(2)   + 5*U1D(+1)  +    2*U1D(0)
		u1 =  - U1d(-1)  + 5*U1D(0)   +    2*U1D(+1)
		u2 =  2*U1d(-2)  - 7*U1D(-1)  +   11*U1D(0)
		UL   =  (M0*U0 + M1*U1 + M2*U2)/6

		u0 = (U1D(1) - U1D(0))  
		u1 = (U1D(1) - U1D(0))  
		u2 = (U1D(-2) - 3*U1D(-1) + 2*U1D(0))
		ULX =  (M0*u0 + M1*u1 + M2*u2)/H

		DD2 = 3.D0/10; DD1 = 3.D0/5; DD0 = 1.D0/10

		IPS0 = (13.D0/12)*(U1D(+1) - 2*U1D(+2) + U1D(+3))**2 + 0.25D0*(3*U1D(+1) - 4*U1D(+2) + U1D(3))**2
		IPS1 = (13.D0/12)*(U1D(0)  - 2*U1D(+1) + U1D(2))**2 +  0.25D0*(U1D(0) - U1D(2) )**2
		IPS2 = (13.D0/12)*(U1D(-1) - 2*U1D(0)  + U1D(+1))**2 + 0.25D0*(U1D(-1) - 4*U1D(0) + 3*U1D(+1))**2

		AL0 =  DD0/(EPS+IPS0)**2
		AL1 =  DD1/(EPS+IPS1)**2
		AL2 =  DD2/(EPS+IPS2)**2

		M0 = AL0/(AL0+AL1+AL2)
		M1 = AL1/(AL0+AL1+AL2)
		M2 = AL2/(AL0+AL1+AL2)

		u0 =    2*U1D(+3)   - 7*U1D(+2)   + 11*U1D(+1)
		u1 =   - U1D(+2)    + 5*U1D(+1)   +  2*U1D(0)
		u2 =   - U1D(-1)    + 5*U1D(0)     + 2*U1D(+1)
		UR   =  (M0*U0 + M1*U1 + M2*U2)/6

		u1 = (U1D(+1) - U1D(0))  
		u2 = (U1D(+1) - U1D(0))  
		u0 = -(U1D(+3) - 3*U1D(+2) + 2*U1D(+1))
		URX =  (M0*u0 + m1*u1+ M2*u2)/H

	END SUBROUTINE WENO1_3
	
	SUBROUTINE WENO1_4(U1D,UL,UR,ULX,URX,H)
		
		Real(8) U1D(-3:4)
		Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3
		REAL(8) UL,UR,ULX,URX,H
		Real(8) U0,U1,U2,U3, M3,M2,M1,M0,AL1,AL0,AL2,AL3


		! Left values
		Ips0 = 2107 *U1D(0)**2  - 9402* U1D(  + 1)* U1D(0) + 7042* U1D(0) *U1D(  + 2) &
		- 1854* U1D( 0) *U1D(  + 3) - 17246* U1D(  + 1) *U1D(  + 2)              &                                                
		- 3882* U1D(  + 2)* U1D(  + 3) + 11003* U1D(  + 1)**2  + 7043* U1D(  + 2)**2   &
		+ 547* U1D(  + 3)**2  + 4642* U1D(  + 1) *U1D(  + 3)

		IPS1 = 267 *U1D(  + 2)**2  - 1642 *U1D(  + 2) *U1D(  + 1) + 1602* U1D(  + 2) *U1D(0) &
		- 494 *U1D(  + 2)* U1D(  - 1) - 2522* U1D( 0)* U1D(  - 1) + 3443* U1D( 0)**2  &                                                      
		+ 547 *U1D(  - 1)**2  - 5966* U1D(  + 1)* U1D( 0) + 2843* U1D(  + 1)**2&
		+ 1922 *U1D(  + 1) *U1D(  - 1)

		  
		IPS2 = 267* U1D(  - 2)**2  - 494 *U1D(  + 1) *U1D(  - 2) - 1642* U1D(  - 1)* U1D(  - 2) &
		+ 1602* U1D( 0)* U1D(  - 2) - 5966 *U1D(0)* U1D(  - 1) + 3443 *U1D(0)**2   &                                        
		- 2522* U1D(  + 1)* U1D( 0) + 2843* U1D(  - 1)**2  + 547* U1D(  + 1)**2  &
		+ 1922* U1D(  + 1)* U1D(  - 1)

		IPS3 = 2107*U1D( 0)**2+7042*U1D(0)*U1D( -2)-1854*U1D( 0)*U1D( -3)-9402*U1D(0)*U1D( -1)- &
		  17246*U1D( -1)*U1D( -2)+4642*U1D( -1)*U1D( -3)+547*U1D( -3)**2-3882*U1D( -2)*U1D( -3) & 
		   +11003*U1D( -1)**2+7043*U1D( -2)**2

		DD0 = 4.D0/35; DD1 = 18.D0/35; DD2 = 12.D0/35; DD3 =  1.D0/35

		AL0 =  DD0/(eps+IPS0)**2
		AL1 =  DD1/(eps+IPS1)**2
		AL2 =  DD2/(eps+IPS2)**2
		AL3 =  DD3/(eps+IPS3)**2

		M0 = AL0/(AL0+AL1+AL2 + AL3)
		M1 = AL1/(AL0+AL1+AL2 + AL3)
		M2 = AL2/(AL0+AL1+AL2 + AL3)
		M3 = AL3/(AL0+AL1+AL2 + AL3)

		u0 =   U1D(0)/4    + 13*U1D( +1)/12   - 5*U1D( +2)/12    + U1D( +3)/12
		u1 = - U1D( -1)/12 +  7*U1D(0)/12     + 7*U1D( +1)/12    - U1D( +2)/12
		u2 =   U1D( -2)/12 -  5*U1D( -1)/12  + 13*U1D(0)  /12    + U1D( +1)/4
		u3 = - U1D( -3)/4  + 13*U1D( -2)/12  - 23*U1D( -1)/12 + 25*U1D(0)/12
		UL  =  M0*U0 + M1*U1 + M2*U2 + M3*U3 

		u0 = (- 11*U1D( 0)/12   +  9*U1D( 0+1)/12   + 3*U1D( 0+2)/12  -    U1D( 0+3)/12)
		u1 = (     U1D( 0-1)/12 - 15*U1D( 0)/12    + 15*U1D( 0+1)/12  -    U1D( 0+2)/12)
		u2 = (     U1D( 0-2)/12 -  3*U1D( 0-1)/12  -  9*U1D( 0)/12    + 11*U1D( 0+1)/12)
		u3 = ( -11*U1D( 0-3)/12 + 45*U1D( 0-2)/12  - 69*U1D( 0-1)/12  + 35*U1D( 0)/12 )
		ULX =  (M0*u0 + M1*u1 + M2*u2 + M3*u3)/H

		! Right values

		Ips0 = 2107 *U1D(+1)**2  - 9402* U1D(+1 + 1)* U1D(+1) + 7042* U1D(+1) *U1D(+1 + 2) &
		- 1854* U1D(+1) *U1D(+1 + 3) - 17246* U1D(+1 + 1) *U1D(+1 + 2)              &                                                
		- 3882* U1D(+1 + 2)* U1D(+1 + 3) + 11003* U1D(+1 + 1)**2  + 7043* U1D(+1 + 2)**2   &
		+ 547* U1D(+1 + 3)**2  + 4642* U1D(+1 + 1) *U1D(+1 + 3)

		   
		IPS1 = 267 *U1D(+1 + 2)**2  - 1642 *U1D(+1 + 2) *U1D(+1 + 1) + 1602* U1D(+1 + 2) *U1D(+1) &
		- 494 *U1D(+1 + 2)* U1D(+1 - 1) - 2522* U1D(+1)* U1D(+1 - 1) + 3443* U1D(+1)**2  &                                                      
		+ 547 *U1D(+1 - 1)**2  - 5966* U1D(+1 + 1)* U1D(+1) + 2843* U1D(+1 + 1)**2&
		+ 1922 *U1D(+1 + 1) *U1D(+1 - 1)

		  
		IPS2 = 267* U1D(+1 - 2)**2  - 494 *U1D(+1 + 1) *U1D(+1 - 2) - 1642* U1D(+1 - 1)* U1D(+1 - 2) &
		+ 1602* U1D(+1)* U1D(+1 - 2) - 5966 *U1D(+1)* U1D(+1 - 1) + 3443 *U1D(+1)**2   &                                        
		- 2522* U1D(+1 + 1)* U1D(+1) + 2843* U1D(+1 - 1)**2  + 547* U1D(+1 + 1)**2  &
		+ 1922* U1D(+1 + 1)* U1D(+1 - 1)


		IPS3 = 2107*U1D(+1)**2+7042*U1D(+1)*U1D(+1-2)-1854*U1D(+1)*U1D(+1-3)-9402*U1D(+1)*U1D(+1-1)- &
		  17246*U1D(+1-1)*U1D(+1-2)+4642*U1D(+1-1)*U1D(+1-3)+547*U1D(+1-3)**2-3882*U1D(+1-2)*U1D(+1-3) & 
		   +11003*U1D(+1-1)**2+7043*U1D(+1-2)**2

		DD3 = 4.D0/35; DD2 = 18.D0/35; DD1 = 12.D0/35; DD0 =  1.D0/35


		AL0 =  DD0/(eps+IPS0)**2
		AL1 =  DD1/(eps+IPS1)**2
		AL2 =  DD2/(eps+IPS2)**2
		AL3 =  DD3/(eps+IPS3)**2

		M0 = AL0/(AL0+AL1+AL2 + AL3 )
		M1 = AL1/(AL0+AL1+AL2 + AL3 )
		M2 = AL2/(AL0+AL1+AL2 + AL3 )
		M3 = AL3/(AL0+AL1+AL2 + AL3 )

		u3 =   U1D(+1)/4    + 13*U1D(0)/12   - 5*U1D(-1)/12    + U1D(-2)/12
		u2 = - U1D(+2)/12 +  7*U1D(+1)/12     + 7*U1D(0)/12    - U1D(-1)/12
		u1 =   U1D(+3)/12 -  5*U1D(+2)/12  + 13*U1D(+1)/12    + U1D(0)/4
		u0 = - U1D(+4)/4  + 13*U1D(+3)/12  - 23*U1D(+2)/12 + 25*U1D(+1)/12
		UR   =  M0*U0 + M1*U1 + M2*U2 + M3*U3 

		u3 = -(- 11*U1D(+1)/12   +  9*U1D(0)/12   + 3*U1D(-1)/12  -    U1D(-2)/12)
		u2 = -(     U1D(+2)/12 - 15*U1D(+1)/12    + 15*U1D(0)/12  -    U1D(-1)/12)
		u1 = -(     U1D(+3)/12 -  3*U1D(+2)/12  -  9*U1D(+1)/12    + 11*U1D(0)/12)
		u0 = -( -11*U1D(+4)/12 + 45*U1D(+3)/12  - 69*U1D(+2)/12  + 35*U1D(+1)/12)
		URX =  (M0*u0 + M1*u1 + M2*u2 + M3*u3)/h

	END SUBROUTINE WENO1_4	

	SUBROUTINE WENO2_3(Vector,Q1,Q2,Q1X,Q2X,H,num)
		Integer num
		Real(8) vector(-2:2),Q1,Q2,Q1X,Q2X,H
		Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3
		Real(8) U0,U1,U2,U3,M3, M2,M1,M0,AL1,AL0,AL2,AL3,g0,g1,g2,g3

		!Smoothness indicators
		IPS0 = (13.D0/12)*(Vector(0)  - 2*Vector(1) + Vector(2))**2  + 0.25D0*(3*Vector(0) - 4*Vector(1) + Vector(2))**2
		IPS1 = (13.D0/12)*(Vector(-1) - 2*Vector(0) + Vector(1))**2  + 0.25D0*(Vector(-1) - Vector(1) )**2
		IPS2 = (13.D0/12)*(Vector(-2) - 2*Vector(-1)+ Vector(0))**2  + 0.25D0*(Vector(-2) - 4*Vector(-1) + 3*Vector(0))**2


		Select Case(num)
		 Case(2)
		! y = -hy/2/DSQRT(3)
		! Compute nonlinear WENO weights
		DD2 = DSQRT(3.D0)*(70*DSQRT(3.D0)+1)/1080
		DD1 = 11.D0/18.D0
		DD0 = DSQRT(3.D0)*(70*DSQRT(3.D0)-1)/1080
		AL0 =  DD0/(EPS+IPS0)**2
		AL1 =  DD1/(EPS+IPS1)**2
		AL2 =  DD2/(EPS+IPS2)**2
		M0 = AL0/(AL0+AL1+AL2)
		M1 = AL1/(AL0+AL1+AL2)
		M2 = AL2/(AL0+AL1+AL2)

		 u0 = Vector(0)+(3*Vector(0)-4*Vector(1)+Vector(2))*DSQRT(3.D0)/12
		 u1 = Vector(0)-(-Vector(-1)+Vector(1))*DSQRT(3.D0)/12 
		 u2 = Vector(0)-(3*Vector(0)-4*Vector(-1)+Vector(-2))*DSQRT(3.D0)/12
		 Q1 = M0*U0+M1*U1+M2*U2	
		 !  the x derivative
		 u0 = -(9*Vector(0)-12*Vector(1)+3*Vector(2)+DSQRT(3.D0)*Vector(0)-2*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6
		 u1 = -(3*Vector(-1)-3*Vector(1)-2*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6
		 u2 = (9*Vector(0)-12*Vector(-1)+3*Vector(-2)-DSQRT(3.D0)*Vector(0)+2*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6
		 Q1X = (M0*U0+M1*U1+M2*U2)/h

		! y = hy/2/DSQRT(3)
		! Nonlinear WENO weights
		dd0 = DSQRT(3.D0)*(70*DSQRT(3.D0)+1)/1080
		dd1 = 11.D0/18.D0
		dd2 = DSQRT(3.D0)*(70*DSQRT(3.D0)-1)/1080
		AL0 =  DD0/(EPS  +IPS0)**2
		AL1 =  DD1/(EPS  +IPS1)**2
		AL2 =  DD2/(EPS  +IPS2)**2
		M0 = AL0/(AL0+AL1+AL2)
		M1 = AL1/(AL0+AL1+AL2)
		M2 = AL2/(AL0+AL1+AL2)

		u0 = Vector(0)-(3*Vector(0)-4*Vector(1)+Vector(2))*DSQRT(3.D0)/12
		u1 = Vector(0)-(Vector(-1)-Vector(1))*DSQRT(3.D0)/12
		u2 = Vector(0)-(-3*Vector(0)+4*Vector(-1)-Vector(-2))*DSQRT(3.D0)/12 
		Q2 = M0*U0+M1*U1+M2*U2
		! the x derivative
		u0 = (-9*Vector(0)+12*Vector(1)-3*Vector(2)+DSQRT(3.D0)*Vector(0)-2*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6
		u1 = (-3*Vector(-1)+3*Vector(1)-2*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6
		u2 = -(-9*Vector(0)+12*Vector(-1)-3*Vector(-2)-DSQRT(3.D0)*Vector(0)+2*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6
		Q2X= (M0*U0+M1*U1+M2*U2)/h

		 Case(1)
		! y = -hy/2/DSQRT(3)
		! Compute nonlinear WENO weights
		 DD2 = DSQRT(3.D0)*(70*DSQRT(3.D0)+1)/1080
		 DD1 = 11.D0/18.D0
		 DD0 = DSQRT(3.D0)*(70*DSQRT(3.D0)-1)/1080

		 AL0 =  DD0/(EPS+IPS0)**2
		 AL1 =  DD1/(EPS+IPS1)**2
		 AL2 =  DD2/(EPS+IPS2)**2

		 M0 = AL0/(AL0+AL1+AL2)
		 M1 = AL1/(AL0+AL1+AL2)
		 M2 = AL2/(AL0+AL1+AL2)

		 u0 = Vector(0)+(3*Vector(0)-4*Vector(1)+Vector(2))*DSQRT(3.D0)/12
		 u1 = Vector(0)-(-Vector(-1)+Vector(1))*DSQRT(3.D0)/12 
		 u2 = Vector(0)-(3*Vector(0)-4*Vector(-1)+Vector(-2))*DSQRT(3.D0)/12
		 Q1 = M0*U0+M1*U1+M2*U2	

		! y = hy/2/DSQRT(3)
		! Nonlinear WENO weights
		 dd0 = DSQRT(3.D0)*(70*DSQRT(3.D0)+1)/1080
		 dd1 = 11.D0/18.D0
		 dd2 = DSQRT(3.D0)*(70*DSQRT(3.D0)-1)/1080
		 AL0 =  DD0/(EPS  +IPS0)**2
		 AL1 =  DD1/(EPS  +IPS1)**2
		 AL2 =  DD2/(EPS  +IPS2)**2
		 M0 = AL0/(AL0+AL1+AL2)
		 M1 = AL1/(AL0+AL1+AL2)
		 M2 = AL2/(AL0+AL1+AL2)
		 
		 u0 = Vector(0)-(3*Vector(0)-4*Vector(1)+Vector(2))*DSQRT(3.D0)/12
		 u1 = Vector(0)-(Vector(-1)-Vector(1))*DSQRT(3.D0)/12
		 u2 = Vector(0)-(-3*Vector(0)+4*Vector(-1)-Vector(-2))*DSQRT(3.D0)/12 
		 Q2 = M0*U0+M1*U1+M2*U2
		
		END SELECT
		
	END SUBROUTINE WENO2_3
	
	SUBROUTINE WENO2_4 (Vector,Q1,Q2,Q1X,Q2X,H,num)
  
		Real(8) vector(-3:3),Q1,Q2,Q1X,Q2X,H
		Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3
		Real(8) U0,U1,U2,U3,M3, M2,M1,M0,AL1,AL0,AL2,AL3,g0,g1,g2,g3
		INTEGER NUM


		G0 = DSQRT(3.D0)*(50+3717*DSQRT(3.D0))/166320
		G1 = 72.D0/7.D0*(889.D0/63360.D0*DSQRT(3.D0)+587.D0/0.199584E7)*DSQRT(3.D0)
		G2 = 72.D0/7.D0*(889.D0/63360.D0*DSQRT(3.D0)-587.D0/0.199584E7)*DSQRT(3.D0)
		G3 = DSQRT(3.D0)*(-50+3717*DSQRT(3.D0))/166320


		Ips0 = 2107 *VECTOR(0)**2  - 9402* VECTOR(0 + 1)* VECTOR(0) + 7042* VECTOR(0) *VECTOR(0 + 2) &
		 - 1854* VECTOR(0) *VECTOR(0 + 3) - 17246* VECTOR(0 + 1) *VECTOR(0 + 2)              &                                                
		 - 3882* VECTOR(0 + 2)* VECTOR(0 + 3) + 11003* VECTOR(0 + 1)**2  + 7043* VECTOR(0 + 2)**2   &
		 + 547* VECTOR(0 + 3)**2  + 4642* VECTOR(0 + 1) *VECTOR(0 + 3)

			   
		IPS1 = 267 *VECTOR(0 + 2)**2  - 1642 *VECTOR(0 + 2) *VECTOR(0 + 1) + 1602* VECTOR(0 + 2) *VECTOR(0) &
		 - 494 *VECTOR(0 + 2)* VECTOR(0 - 1) - 2522* VECTOR(0)* VECTOR(0 - 1) + 3443* VECTOR(0)**2  &                                                      
		 + 547 *VECTOR(0 - 1)**2  - 5966* VECTOR(0 + 1)* VECTOR(0) + 2843* VECTOR(0 + 1)**2&
		 + 1922 *VECTOR(0 + 1) *VECTOR(0 - 1)
			  
		IPS2 = 267* VECTOR(0 - 2)**2  - 494 *VECTOR(0 + 1) *VECTOR(0 - 2) - 1642* VECTOR(0 - 1)* VECTOR(0 - 2) &
		 + 1602* VECTOR(0)* VECTOR(0 - 2) - 5966 *VECTOR(0)* VECTOR(0 - 1) + 3443 *VECTOR(0)**2   &                                        
		 - 2522* VECTOR(0 + 1)* VECTOR(0) + 2843* VECTOR(0 - 1)**2  + 547* VECTOR(0 + 1)**2  &
		 + 1922* VECTOR(0 + 1)* VECTOR(0 - 1)


		IPS3 = 2107*VECTOR(0)**2+7042*VECTOR(0)*VECTOR(0-2)-1854*VECTOR(0)*VECTOR(0-3)-9402*VECTOR(0)*VECTOR(0-1)- &
			  17246*VECTOR(0-1)*VECTOR(0-2)+4642*VECTOR(0-1)*VECTOR(0-3)+547*VECTOR(0-3)**2-3882*VECTOR(0-2)*VECTOR(0-3) & 
			   +11003*VECTOR(0-1)**2+7043*VECTOR(0-2)**2
		

		! y = -hy/2/DSQRT(3)
		DD0 = G3
		DD1 = G2
		DD2 = G1
		DD3 = G0

		AL0 =  DD0/(eps+IPS0)**2
		AL1 =  DD1/(eps+IPS1)**2
		AL2 =  DD2/(eps+IPS2)**2
		AL3 =  DD3/(eps+IPS3)**2

		M0 = AL0/(AL0+AL1+AL2 + AL3)
		M1 = AL1/(AL0+AL1+AL2 + AL3)
		M2 = AL2/(AL0+AL1+AL2 + AL3)
		M3 = AL3/(AL0+AL1+AL2 + AL3)

		SELECT CASE(NUM)
		 CASE(3)
		! Leading term
		U0 = Vector(0)-(-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3))*DSQRT(3.D0)/144- (-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3))*DSQRT(3.D0)/432
		U1 = Vector(0)-(-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2))*DSQRT(3.D0)/144+ (-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2))*DSQRT(3.D0)/432
		U2 = Vector(0)-(15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2))*DSQRT(3.D0)/144+ (3*Vector(0)-Vector(1)-3*Vector(-1)+Vector(-2))*DSQRT(3.D0)/432
		U3 = Vector(0)-(43*Vector(0)-69*Vector(-1)+33*Vector(-2)-7*Vector(-3))*DSQRT(3.D0)/144-  (Vector(0)-3*Vector(-1)+3*Vector(-2)-Vector(-3))*DSQRT(3.D0)/432
		Q1  = M0*U0+M1*U1+M2*U2+M3*U3

		!  the x derivative
		u0 =  (-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3)) /24+  (-2*Vector(0)+5*Vector(1)-4*Vector(2)+Vector(3)) *DSQRT(3.D0)/6+(-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3)) /24
		u1 = (-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2)) /24-	  (-2*Vector(0)+Vector(1)+Vector(-1)) *DSQRT(3.D0)/6-(-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2)) /24
		u2 = (15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2)) /24-	  (-2*Vector(0)+Vector(1)+Vector(-1)) *DSQRT(3.D0)/6+(-3*Vector(0)+Vector(1)+3*Vector(-1)-Vector(-2)) /24
		u3 = (43*Vector(0)-69*Vector(-1)+33*Vector(-2)-7*Vector(-3)) /24 - (2*Vector(0)-5*Vector(-1)+4*Vector(-2)-Vector(-3)) *DSQRT(3.D0)/6+(Vector(0)-3*Vector(-1)+3*Vector(-2)-Vector(-3)) /24
		Q1X = (M0*U0+M1*U1+M2*U2+M3*U3)/H

		CASE(2)
		! Leading term
		U0 = Vector(0)-(-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3))*DSQRT(3.D0)/144- (-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3))*DSQRT(3.D0)/432
		U1 = Vector(0)-(-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2))*DSQRT(3.D0)/144+ (-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2))*DSQRT(3.D0)/432
		U2 = Vector(0)-(15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2))*DSQRT(3.D0)/144+ (3*Vector(0)-Vector(1)-3*Vector(-1)+Vector(-2))*DSQRT(3.D0)/432
		U3 = Vector(0)-(43*Vector(0)-69*Vector(-1)+33*Vector(-2)-7*Vector(-3))*DSQRT(3.D0)/144-  (Vector(0)-3*Vector(-1)+3*Vector(-2)-Vector(-3))*DSQRT(3.D0)/432
		Q1  = M0*U0+M1*U1+M2*U2+M3*U3

		END SELECT

		! y = hy/2/DSQRT(3)

		DD0 = G0
		DD1 = G1
		DD2 = G2
		DD3 = G3

		AL0 =  DD0/(eps+IPS0)**2
		AL1 =  DD1/(eps+IPS1)**2
		AL2 =  DD2/(eps+IPS2)**2
		AL3 =  DD3/(eps+IPS3)**2

		M0 = AL0/(AL0+AL1+AL2 + AL3)
		M1 = AL1/(AL0+AL1+AL2 + AL3)
		M2 = AL2/(AL0+AL1+AL2 + AL3)
		M3 = AL3/(AL0+AL1+AL2 + AL3)

		SELECT CASE(NUM)
		CASE(3)
		! leading term
		u0 = Vector(0)+(-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3))*DSQRT(3.d0)/144+ (-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3))*DSQRT(3.d0)/432
		u1 =  Vector(0)+(-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2))*DSQRT(3.d0)/144-(-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2))*DSQRT(3.d0)/432
		u2 = Vector(0)+(15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2))*DSQRT(3.d0)/144- (3*Vector(0)-Vector(1)-3*Vector(-1)+Vector(-2))*DSQRT(3.d0)/432
		u3 = Vector(0)+(43*Vector(0)-69*Vector(-1)+33*Vector(-2)-7*Vector(-3))*DSQRT(3.d0)/144+ (Vector(0)-3*Vector(-1)+3*Vector(-2)-Vector(-3))*DSQRT(3.d0)/432
		Q2 = M0*U0+M1*U1+M2*U2+M3*U3

		! the x derivative
		u0 =(-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3)) /24- (-2*Vector(0)+5*Vector(1)-4*Vector(2)+Vector(3)) *DSQRT(3.d0)/6+(-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3)) /24
		u1 = (-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2)) /24+	 (-2*Vector(0)+Vector(1)+Vector(-1)) *DSQRT(3.d0)/6-(-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2)) /24
		u2 = (15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2)) /24+	  (-2*Vector(0)+Vector(1)+Vector(-1)) *DSQRT(3.d0)/6+(-3*Vector(0)+Vector(1)+3*Vector(-1)-Vector(-2)) /24
		u3 = -(-43*Vector(0)+69*Vector(-1)-33*Vector(-2)+7*Vector(-3)) /24-	 (-2*Vector(0)+5*Vector(-1)-4*Vector(-2)+Vector(-3)) *DSQRT(3.d0)/6-(-Vector(0)+3*Vector(-1)-3*Vector(-2)+Vector(-3)) /24
		Q2X = (M0*U0+M1*U1+M2*U2+M3*U3)/H

		CASE(2)
		! leading term
		u0 = Vector(0)+(-43*Vector(0)+69*Vector(1)-33*Vector(2)+7*Vector(3))*DSQRT(3.d0)/144+ (-Vector(0)+3*Vector(1)-3*Vector(2)+Vector(3))*DSQRT(3.d0)/432
		u1 =  Vector(0)+(-15*Vector(0)+27*Vector(1)-7*Vector(-1)-5*Vector(2))*DSQRT(3.d0)/144-(-3*Vector(0)+3*Vector(1)+Vector(-1)-Vector(2))*DSQRT(3.d0)/432
		u2 = Vector(0)+(15*Vector(0)+7*Vector(1)-27*Vector(-1)+5*Vector(-2))*DSQRT(3.d0)/144- (3*Vector(0)-Vector(1)-3*Vector(-1)+Vector(-2))*DSQRT(3.d0)/432
		u3 = Vector(0)+(43*Vector(0)-69*Vector(-1)+33*Vector(-2)-7*Vector(-3))*DSQRT(3.d0)/144+ (Vector(0)-3*Vector(-1)+3*Vector(-2)-Vector(-3))*DSQRT(3.d0)/432
		Q2 = M0*U0+M1*U1+M2*U2+M3*U3

		END SELECT

	END SUBROUTINE WENO2_4	


	SUBROUTINE WENOX_3( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
	bind(C, name="WENOX_3")
   
		integer i1,i2,k,cnt,p,l,ix,iy   
		REAL(8) Q1,Q2
		REAL(8) CharV(1:NVARS,-2:3,-2:2)
		! matrix of  right eigenvectors
		REAL(8) RV(1:NVARS,1:NVARS)
		! matrix of  left eigenvectors
		REAL(8) LV(1:NVARS,1:NVARS) ! ID(1:4,1:4)
		REAL(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
		REAL(8) VVV(1:4),U1D(-2:3)
		REAL(8) VecL(-2:2),VecR(-2:2), VecXL(-2:2),VecXR(-2:2)
		REAL(8) s1,s2 
		
		! Defined by me 
		REAL(8) G8 
		double precision, intent(in) :: state(1:120)
								   
		double precision :: CONSERV(1:NVARS,-2:3,-2:2) 
		REAL(8) :: dx,dy 
		REAL(8), DIMENSION(2,1:NVARS) :: V_XL,V_XR,VX_XL,VX_XR,VY_XL,VY_XR,VXX_XL,VXX_XR,VXY_XL,VXY_XR,VYY_XL,VYY_XR	
		REAL(8) :: QLWENO(1:3,1:2,1:NVARS), QRWENO(1:3,1:2,1:NVARS)

		REAL(8), intent(out) :: QL_OUTPUT(1:2*3*NVARS), QR_OUTPUT(1:2*3*NVARS) 
		
		! define the averaged state Us,VS,VTotS,As
		G8 = gamma-1.d0 

		!copy back 

		do i2 = 0,4
			do i1 = 0,5
				do k = 1,NVARS
					CONSERV(k,i1-2,i2-2) = state(NVARS*6*i2 + NVARS*i1 + k )
				end do 
			end do 
		end do   

		DS = 0.5*(CONSERV(1,0,0)+CONSERV(1,1,0))
		US = 0.5*(CONSERV(2,0,0)/CONSERV(1,0,0)+CONSERV(2,1,0)/CONSERV(1,1,0))
		VS = 0.5*(CONSERV(3,0,0)/CONSERV(1,0,0)+CONSERV(3,1,0)/CONSERV(1,1,0))
		ES = 0.5*(CONSERV(4,0,0)+CONSERV(4,1,0))

		! square of the velocity
		VTOTS = US**2 + VS**2
		PS = (GAMMA-1)*(ES - 0.5*DS*VTOTS)
		AS = DSQRT(GAMMA*PS/DS)
		HS = 0.5*VTOTS + AS**2/G8

		RV(1,1) =1.;        RV(1,2) = 1.;                RV(1,3) =0.;  RV(1,4) = 1.  
		RV(2,1) =Us-As;     RV(2,2) = Us;                RV(2,3) =0.;  RV(2,4) = Us+As 
		RV(3,1) =Vs;        RV(3,2) = Vs;                RV(3,3) =1.;  RV(3,4) = Vs   
		RV(4,1) =Hs-Us*As;  RV(4,2) = 0.5*(Us**2+Vs**2); RV(4,3) =Vs ; RV(4,4) = Hs+Us*As 


		LV(1,1) =   HS+AS*(US-AS)/(gamma-1); LV(1,2) = -(US+AS/(gamma-1)); LV(1,3) = -VS;            LV(1,4) = 1.D0
		LV(2,1) =-2*HS+4*AS**2/(gamma-1);    LV(2,2) = 2*US;            LV(2,3) = 2*VS;           LV(2,4) = -2.D0
		LV(3,1) =-2*VS*AS**2/(gamma-1);      LV(3,2) =   0.       ;     LV(3,3) = 2*AS**2/(gamma-1); LV(3,4) = 0.D0
		LV(4,1) = HS-AS*(US+AS)/(gamma-1);   LV(4,2) = -US+AS/(gamma-1);   LV(4,3) = - VS;           LV(4,4) = 1.D0  

		LV = LV*(Gamma-1)/(2*AS**2)

		do k=1,4
			do ix=-2,3
				do iy=-2,2
					CharV(k,ix,iy) = LV(k,1)*CONSERV(1,ix,iy) + &
								     LV(k,2)*CONSERV(2,ix,iy) + &
							         LV(k,3)*CONSERV(3,ix,iy) + &
							         LV(k,4)*CONSERV(4,ix,iy)
				enddo
			enddo
		enddo

		Do L=1,4

			! First make a one sweep normal to the boundary

			Do k=-2,2
			   U1D = CHARV(L,-2:3,K)
			   CALL WENO1_3(U1D,VECL(K),VECR(K),VECXL(K),VECXR(K),dx)
			Enddo

			! Now WENO reconstruction in y direction

			! first apply to extrapolated values
			CALL WENO2_3(VecL,V_XL(1,L),V_XL(2,L),VY_XL(1,L),VY_XL(2,L),dy,2)
			! next to x direvative
			CALL WENO2_3(VecXL,VX_XL(1,L),VX_XL(2,L),S1,S2,dy,1)
			
			CALL WENO2_3(VecR,V_XR(1,L),V_XR(2,L),VY_XR(1,L),VY_XR(2,L),dy,2)
			! next to x direvative
			CALL WENO2_3(VecXR,VX_XR(1,L),VX_XR(2,L),S1,S2,dy,1)
		Enddo
		!  ******************************************
		!  Final translation to physical variables
		!  ******************************************

		DO L=1,2

			! Left values
			Do k=1,4
			 VVV(K) = V_XL(L,1)*RV(K,1) + V_XL(L,2)*RV(K,2)+  V_XL(L,3)*RV(K,3) + V_XL(L,4)*RV(K,4)
			Enddo
			V_XL(L,:) = VVV

			Do k=1,4
			 VVV(K) = VX_XL(L,1)*RV(K,1) + VX_XL(L,2)*RV(K,2)+  VX_XL(L,3)*RV(K,3) + VX_XL(L,4)*RV(K,4)
			Enddo
			VX_XL(L,:) = VVV

			Do k=1,4
			 VVV(K) = VY_XL(L,1)*RV(K,1) + VY_XL(L,2)*RV(K,2)+  VY_XL(L,3)*RV(K,3) + VY_XL(L,4)*RV(K,4)
			Enddo
			VY_XL(L,:) = VVV

			! right values
			Do k=1,4
			 VVV(K) = V_XR(L,1)*RV(K,1) + V_XR(L,2)*RV(K,2)+ &
					  V_XR(L,3)*RV(K,3) + V_XR(L,4)*RV(K,4)
			Enddo
			V_XR(L,:) = VVV

			Do k=1,4
			 VVV(K) = VX_XR(L,1)*RV(K,1) + VX_XR(L,2)*RV(K,2)+  VX_XR(L,3)*RV(K,3) + VX_XR(L,4)*RV(K,4)
			Enddo
			VX_XR(L,:) = VVV

			Do k=1,4
			 VVV(K) = VY_XR(L,1)*RV(K,1) + VY_XR(L,2)*RV(K,2)+  VY_XR(L,3)*RV(K,3) + VY_XR(L,4)*RV(K,4)
			Enddo
			VY_XR(L,:) = VVV
		
		ENDDO
		 
		!OUTPUT 

		QLWENO(1,:,:) = V_XL 
		QLWENO(2,:,:) = VX_XL 
		QLWENO(3,:,:) = VY_XL 

		QRWENO(1,:,:) = V_XR 
		QRWENO(2,:,:) = VX_XR 
		QRWENO(3,:,:) = VY_XR 

		do cnt = 1,3
		do p = 0,1
		 do k = 0,3
		  QL_OUTPUT(cnt + 3*2*k + 3*p ) = QLWENO(cnt,p+1,k+1) 
		  QR_OUTPUT(cnt + 3*2*k + 3*p ) = QRWENO(cnt,p+1,k+1) 
		 end do
		end do
		end do	

	End SUBROUTINE WENOX_3
  
    ! WENO Y SUBROUTINE 
  
	SUBROUTINE WENOY_3( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
	bind(C, name="WENOY_3")

		integer i1,i2,cnt, p, k, L,IX,IY
		real(8) Q1,Q2
		real(8) CharV(1:4,-2:2,-2:3)
		! matrix of  right eigenvectors
		real(8) RV(1:4,1:4)
		! matrix of  left eigenvectors
		real(8) LV(1:4,1:4)
		real(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
		real(8) VVV(1:4)
		Real(8) U1D(-2:3)
		REAL(8) VecL(-2:2),VecR(-2:2), VecYL(-2:2),VecYR(-2:2), VecYYL(-2:2),VecYYR(-2:2)
		REAL(8) S1,S2

		! Defined by me 
		REAL(8)  G8 
		double precision, intent(in) :: state(1:120)                               
		double precision :: CONSERV(1:4,-2:2,-2:3) 
		REAL(8)  :: dx,dy 
		REAL(8), DIMENSION(2,1:4) :: V_YL,V_YR,VX_YL,VX_YR,VY_YL,VY_YR,VXX_YL,VXX_YR,VXY_YL,VXY_YR,VYY_YL,VYY_YR
		REAL(8) :: QLWENO(1:3,1:2,1:4), QRWENO(1:3,1:2,1:4)

		REAL(8), intent(out) :: QL_OUTPUT(1:24), QR_OUTPUT(1:24) 

		G8 = gamma-1.d0 

		! define the averaged state Us,VS,VTotS,As
		! for the purpose of projections SWAP  u and v

		do i2 = 0,4
			do i1 = 0,5
				do k = 1,NVARS
					CONSERV(k,i2-2,i1-2) = state(NVARS*6*i2 + NVARS*i1 + k )
				end do 
			end do 
		end do    

		DS = 0.5*(CONSERV(1,0,0)+CONSERV(1,0,1))
		! here V playes the role of u
		VS = 0.5*(CONSERV(2,0,0)/CONSERV(1,0,0)+CONSERV(2,0,1)/CONSERV(1,0,1))
		! here u playes the role of v
		US = 0.5*(CONSERV(3,0,0)/CONSERV(1,0,0)+CONSERV(3,0,1)/CONSERV(1,0,1))
		ES = 0.5*(CONSERV(4,0,0)+CONSERV(4,0,1))

		! square of the velocity
		VTOTS = US**2 + VS**2
		PS = (GAMMA-1)*(ES - 0.5*DS*VTOTS)
		AS = DSQRT(GAMMA*PS/DS)
		HS = 0.5*VTOTS + AS**2/G8

		RV(1,1) =1.;        RV(1,2) = 1.;                RV(1,3) =0.;  RV(1,4) = 1.  
		RV(2,1) =Us-As;     RV(2,2) = Us;                RV(2,3) =0.;  RV(2,4) = Us+As 
		RV(3,1) =Vs;        RV(3,2) = Vs;                RV(3,3) =1.;  RV(3,4) = Vs   
		RV(4,1) =Hs-Us*As;  RV(4,2) = 0.5*(Us**2+Vs**2); RV(4,3) =Vs ; RV(4,4) = Hs+Us*As 


		LV(1,1) =   HS+AS*(US-AS)/(gamma-1); LV(1,2) = -(US+AS/(gamma-1)); LV(1,3) = -VS;            LV(1,4) = 1.D0
		LV(2,1) =-2*HS+4*AS**2/(gamma-1);    LV(2,2) = 2*US;            LV(2,3) = 2*VS;           LV(2,4) = -2.D0
		LV(3,1) =-2*VS*AS**2/(gamma-1);      LV(3,2) =   0.       ;     LV(3,3) = 2*AS**2/(gamma-1); LV(3,4) = 0.D0
		LV(4,1) = HS-AS*(US+AS)/(gamma-1);   LV(4,2) = -US+AS/(gamma-1);   LV(4,3) = - VS;           LV(4,4) = 1.D0  

		LV = LV*(Gamma-1)/(2*AS**2)

		!   LV = 0.   DO K=1,4     LV(K,K) = 1   ENDDO   RV = LV


		!  Characteristic variables

		!            rho
		!  W = L [   rho*v  ]
		!            rho*u
		!            E 


		! now compute characteristic variables
		do ix=-2,2
			do iy=-2,3
				do k=1,4
				! CharV(k,ix,iy) = CSV(RkStage,k,i+ix,j+iy)
				! here do not forget to swap u and v 
					CharV(K,ix,iy) =  LV(k,1)*CONSERV(1,ix,iy) + &
									  LV(k,2)*CONSERV(3,ix,iy) + &
									  LV(k,3)*CONSERV(2,ix,iy) + &
									  LV(k,4)*CONSERV(4,ix,iy)	 
				enddo
			enddo
		enddo


		Do L=1,4

			! First make a one sweep normal to the boundary

			Do k=-2,2
			U1D = CHARV(L,K,-2:3)
			CALL WENO1_3(U1D,VECL(K),VECR(K),VECYL(K),VECYR(K),dy)
			Enddo

			! Now WENO reconstruction in y direction

			! first apply to extrapolated values
			CALL WENO2_3(VecL,V_YL(1,L),V_YL(2,L),VX_YL(1,L),VX_YL(2,L),dx,2)
			! NEXTt apply to derivatives
			CALL WENO2_3(VecYL,VY_YL(1,L),VY_YL(2,L),S1,S2,dx,1)

			CALL WENO2_3(VecR,V_YR(1,L),V_YR(2,L),VX_YR(1,L),VX_YR(2,L),dx,2)
			! NEXTt apply to derivatives
			CALL WENO2_3(VecYR,VY_YR(1,L),VY_YR(2,L),S1,S2,dx,1)
			
		Enddo


		!  ******************************************
		!  Final translation to physical variables
		!  Again swap u and v in the end
		!  ******************************************

		DO L=1,2

			! Left values
			Do k=1,4
			VVV(K) = V_YL(L,1)*RV(K,1) + V_YL(L,2)*RV(K,2)+ V_YL(L,3)*RV(K,3) + V_YL(L,4)*RV(K,4)
			Enddo
			V_YL(L,1) = VVV(1)
			V_YL(L,2) = VVV(3)
			V_YL(L,3) = VVV(2)
			V_YL(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VX_YL(L,1)*RV(K,1) + VX_YL(L,2)*RV(K,2)+ VX_YL(L,3)*RV(K,3) + VX_YL(L,4)*RV(K,4)
			Enddo
			VX_YL(L,1) = VVV(1)
			VX_YL(L,2) = VVV(3)
			VX_YL(L,3) = VVV(2)
			VX_YL(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VY_YL(L,1)*RV(K,1) + VY_YL(L,2)*RV(K,2)+ VY_YL(L,3)*RV(K,3) + VY_YL(L,4)*RV(K,4)
			Enddo
			VY_YL(L,1) = VVV(1)
			VY_YL(L,2) = VVV(3)
			VY_YL(L,3) = VVV(2)
			VY_YL(L,4) = VVV(4)

			! Right values

			Do k=1,4
			VVV(K) = V_YR(L,1)*RV(K,1) + V_YR(L,2)*RV(K,2)+  V_YR(L,3)*RV(K,3) + V_YR(L,4)*RV(K,4)
			Enddo
			V_YR(L,1) = VVV(1)
			V_YR(L,2) = VVV(3)
			V_YR(L,3) = VVV(2)
			V_YR(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VX_YR(L,1)*RV(K,1) + VX_YR(L,2)*RV(K,2)+ VX_YR(L,3)*RV(K,3) + VX_YR(L,4)*RV(K,4)
			Enddo
			VX_YR(L,1) = VVV(1)
			VX_YR(L,2) = VVV(3)
			VX_YR(L,3) = VVV(2)
			VX_YR(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VY_YR(L,1)*RV(K,1) + VY_YR(L,2)*RV(K,2)+ VY_YR(L,3)*RV(K,3) + VY_YR(L,4)*RV(K,4)
			Enddo
			VY_YR(L,1) = VVV(1)
			VY_YR(L,2) = VVV(3)
			VY_YR(L,3) = VVV(2)
			VY_YR(L,4) = VVV(4)

		ENDDO

		!OUTPUT 

		QLWENO(1,:,:) = V_YL 
		QLWENO(2,:,:) = VX_YL 
		QLWENO(3,:,:) = VY_YL 

		QRWENO(1,:,:) = V_YR 
		QRWENO(2,:,:) = VX_YR 
		QRWENO(3,:,:) = VY_YR 

		do cnt = 1,3
			do p = 0,1
				do k = 0,NVARS-1
					QL_OUTPUT(cnt + 3*2*k + 3*p ) = QLWENO(cnt,p+1,k+1) 
					QR_OUTPUT(cnt + 3*2*k + 3*p ) = QRWENO(cnt,p+1,k+1) 
				end do
			end do
		end do
		
    End subroutine WENOY_3
        
    
    SUBROUTINE WENOX_4( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
	bind(C, name="WENOX_4")
   
		integer i1,i2,k,cnt,p,l,ix,iy   
		REAL(8) Q1,Q2
		REAL(8) CharV(1:4,-3:4,-3:3)
		! matrix of  right eigenvectors
		REAL(8) RV(1:NVARS,1:NVARS)
		! matrix of  left eigenvectors
		REAL(8) LV(1:NVARS,1:NVARS) ! ID(1:4,1:4)
		REAL(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
		REAL(8) VVV(1:4),U1D(-3:4)
        REAL(8) VecL(-3:3),VecR(-3:3), VecXL(-3:3),VecXR(-3:3)
		REAL(8) s1,s2 
		
		! Defined by me 
		REAL(8) G8 
		double precision, intent(in) :: state(1:8*7*NVARS)
								   
		double precision :: CONSERV(1:NVARS,-3:4,-3:3) 
		REAL(8) :: dx,dy 
		REAL(8), DIMENSION(2,1:NVARS) :: V_XL,V_XR,VX_XL,VX_XR,VY_XL,VY_XR	
     	! for ADER4
		REAL(8) :: QLWENO(1:3,1:2,1:NVARS), QRWENO(1:3,1:2,1:NVARS)

		REAL(8), intent(out) :: QL_OUTPUT(1:2*3*NVARS), QR_OUTPUT(1:2*3*NVARS) 
		
		! define the averaged state Us,VS,VTotS,As
		G8 = gamma-1.d0 

		!copy back 

		do i2 = 0,6
			do i1 = 0,7
				do k = 1,NVARS
					CONSERV(k,i1-3,i2-3) = state(NVARS*8*i2 + NVARS*i1 + k )
				end do 
			end do 
		end do   

		DS = 0.5*(CONSERV(1,0,0)+CONSERV(1,1,0))
		US = 0.5*(CONSERV(2,0,0)/CONSERV(1,0,0)+CONSERV(2,1,0)/CONSERV(1,1,0))
		VS = 0.5*(CONSERV(3,0,0)/CONSERV(1,0,0)+CONSERV(3,1,0)/CONSERV(1,1,0))
		ES = 0.5*(CONSERV(4,0,0)+CONSERV(4,1,0))

		! square of the velocity
		VTOTS = US**2 + VS**2
		PS = (GAMMA-1)*(ES - 0.5*DS*VTOTS)
		AS = DSQRT(GAMMA*PS/DS)
		HS = 0.5*VTOTS + AS**2/G8

		RV(1,1) =1.;        RV(1,2) = 1.;                RV(1,3) =0.;  RV(1,4) = 1.  
		RV(2,1) =Us-As;     RV(2,2) = Us;                RV(2,3) =0.;  RV(2,4) = Us+As 
		RV(3,1) =Vs;        RV(3,2) = Vs;                RV(3,3) =1.;  RV(3,4) = Vs   
		RV(4,1) =Hs-Us*As;  RV(4,2) = 0.5*(Us**2+Vs**2); RV(4,3) =Vs ; RV(4,4) = Hs+Us*As 


		LV(1,1) =   HS+AS*(US-AS)/(gamma-1); LV(1,2) = -(US+AS/(gamma-1)); LV(1,3) = -VS;            LV(1,4) = 1.D0
		LV(2,1) =-2*HS+4*AS**2/(gamma-1);    LV(2,2) = 2*US;            LV(2,3) = 2*VS;           LV(2,4) = -2.D0
		LV(3,1) =-2*VS*AS**2/(gamma-1);      LV(3,2) =   0.       ;     LV(3,3) = 2*AS**2/(gamma-1); LV(3,4) = 0.D0
		LV(4,1) = HS-AS*(US+AS)/(gamma-1);   LV(4,2) = -US+AS/(gamma-1);   LV(4,3) = - VS;           LV(4,4) = 1.D0  

		LV = LV*(Gamma-1)/(2*AS**2)

		do k=1,4
			do ix=-3,4
				do iy=-3,3
					CharV(k,ix,iy) = LV(k,1)*CONSERV(1,ix,iy) + &
									 LV(k,2)*CONSERV(2,ix,iy) + &
							         LV(k,3)*CONSERV(3,ix,iy) + &
									 LV(k,4)*CONSERV(4,ix,iy)
				enddo
			enddo
		enddo

		Do L=1,4
			! First make a one sweep normal to the boundary

			Do k=-3,3
				U1D = CHARV(L,-3:4,K)
				CALL WENO1_4(U1D,VECL(K),VECR(K),VECXL(K),VECXR(K),dx)
			Enddo
			
			! Now WENO reconstruction in y direction

			! first apply to extrapolated values
			CALL WENO2_4(VecL,V_XL(1,L),V_XL(2,L),VY_XL(1,L),VY_XL(2,L),dy,3)
			! next  direvatives
			CALL WENO2_4(VecXL,VX_XL(1,L),VX_XL(2,L),S1,S2,dy,2)
			! first apply to extrapolated values
			CALL WENO2_4(VecR,V_XR(1,L),V_XR(2,L),VY_XR(1,L),VY_XR(2,L),dy,3)
			! next  direvatives
			CALL WENO2_4(VecXR,VX_XR(1,L),VX_XR(2,L),S1,S2,dy,2)
	   Enddo  

		!  ******************************************
		!  Final translation to physical variables
		!  ******************************************

		DO L=1,2

			! Left values
			Do k=1,4
			 VVV(K) = V_XL(L,1)*RV(K,1) + V_XL(L,2)*RV(K,2)+  V_XL(L,3)*RV(K,3) + V_XL(L,4)*RV(K,4)
			Enddo
			V_XL(L,:) = VVV

			Do k=1,4
			 VVV(K) = VX_XL(L,1)*RV(K,1) + VX_XL(L,2)*RV(K,2)+  VX_XL(L,3)*RV(K,3) + VX_XL(L,4)*RV(K,4)
			Enddo
			VX_XL(L,:) = VVV

			Do k=1,4
			 VVV(K) = VY_XL(L,1)*RV(K,1) + VY_XL(L,2)*RV(K,2)+  VY_XL(L,3)*RV(K,3) + VY_XL(L,4)*RV(K,4)
			Enddo
			VY_XL(L,:) = VVV

			! right values
			Do k=1,4
			 VVV(K) = V_XR(L,1)*RV(K,1) + V_XR(L,2)*RV(K,2)+ &
					  V_XR(L,3)*RV(K,3) + V_XR(L,4)*RV(K,4)
			Enddo
			V_XR(L,:) = VVV

			Do k=1,4
			 VVV(K) = VX_XR(L,1)*RV(K,1) + VX_XR(L,2)*RV(K,2)+  VX_XR(L,3)*RV(K,3) + VX_XR(L,4)*RV(K,4)
			Enddo
			VX_XR(L,:) = VVV

			Do k=1,4
			 VVV(K) = VY_XR(L,1)*RV(K,1) + VY_XR(L,2)*RV(K,2)+  VY_XR(L,3)*RV(K,3) + VY_XR(L,4)*RV(K,4)
			Enddo
			VY_XR(L,:) = VVV
		    
		ENDDO			
			
		  
		!OUTPUT 

		QLWENO(1,:,:) = V_XL 
		QLWENO(2,:,:) = VX_XL 
		QLWENO(3,:,:) = VY_XL 

		QRWENO(1,:,:) = V_XR 
		QRWENO(2,:,:) = VX_XR 
		QRWENO(3,:,:) = VY_XR 
	
		do cnt = 1,3
		do p = 0,1
		 do k = 0,NVARS-1
		  QL_OUTPUT(cnt + 3*2*k + 3*p ) = QLWENO(cnt,p+1,k+1) 
		  QR_OUTPUT(cnt + 3*2*k + 3*p ) = QRWENO(cnt,p+1,k+1) 
		 end do
		end do
		end do		

	End SUBROUTINE WENOX_4
	
	
	SUBROUTINE WENOY_4( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
	bind(C, name="WENOY_4")

		integer i1,i2,cnt, p, k, L, IX, IY
		real(8) Q1,Q2
		real(8) CharV(1:NVARS,-3:3,-3:4)
		! matrix of  right eigenvectors
		real(8) RV(1:NVARS,1:NVARS)
		! matrix of  left eigenvectors
		real(8) LV(1:NVARS,1:NVARS)
		real(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
		real(8) VVV(1:NVARS)
		Real(8) U1D(-3:4)
		REAL(8) VecL(-3:3),VecR(-3:3), VecYL(-3:3),VecYR(-3:3)
		REAL(8) S1,S2

		! Defined by me 
		REAL(8)  G8 
		double precision, intent(in) :: state(1:8*7*NVARS)                               
		double precision :: CONSERV(1:4,-3:3,-3:4) 
		REAL(8)  :: dx,dy 
		! for fluxes in y direction: Q(i,    j+1/2) 
		REAL(8), DIMENSION(2,1:4) :: V_YL,V_YR,VX_YL,VX_YR,VY_YL,VY_YR
		
		REAL(8) :: QLWENO(1:3,1:2,1:NVARS), QRWENO(1:3,1:2,1:NVARS)

		REAL(8), intent(out) :: QL_OUTPUT(1:2*3*NVARS), QR_OUTPUT(1:2*3*NVARS) 

		G8 = gamma-1.d0 

		! define the averaged state Us,VS,VTotS,As
		! for the purpose of projections SWAP  u and v

		do i2 = 0,6
			do i1 = 0,7
				do k = 1,NVARS
					CONSERV(k,i2-3,i1-3) = state(NVARS*8*i2 + NVARS*i1 + k )
				end do 
			end do 
		end do    

		DS = 0.5*(CONSERV(1,0,0)+CONSERV(1,0,1))
		! here V playes the role of u
		VS = 0.5*(CONSERV(2,0,0)/CONSERV(1,0,0)+CONSERV(2,0,1)/CONSERV(1,0,1))
		! here u playes the role of v
		US = 0.5*(CONSERV(3,0,0)/CONSERV(1,0,0)+CONSERV(3,0,1)/CONSERV(1,0,1))
		ES = 0.5*(CONSERV(4,0,0)+CONSERV(4,0,1))

		! square of the velocity
		VTOTS = US**2 + VS**2
		PS = (GAMMA-1)*(ES - 0.5*DS*VTOTS)
		AS = DSQRT(GAMMA*PS/DS)
		HS = 0.5*VTOTS + AS**2/G8

		RV(1,1) =1.;        RV(1,2) = 1.;                RV(1,3) =0.;  RV(1,4) = 1.  
		RV(2,1) =Us-As;     RV(2,2) = Us;                RV(2,3) =0.;  RV(2,4) = Us+As 
		RV(3,1) =Vs;        RV(3,2) = Vs;                RV(3,3) =1.;  RV(3,4) = Vs   
		RV(4,1) =Hs-Us*As;  RV(4,2) = 0.5*(Us**2+Vs**2); RV(4,3) =Vs ; RV(4,4) = Hs+Us*As 


		LV(1,1) =   HS+AS*(US-AS)/(gamma-1); LV(1,2) = -(US+AS/(gamma-1)); LV(1,3) = -VS;            LV(1,4) = 1.D0
		LV(2,1) =-2*HS+4*AS**2/(gamma-1);    LV(2,2) = 2*US;            LV(2,3) = 2*VS;           LV(2,4) = -2.D0
		LV(3,1) =-2*VS*AS**2/(gamma-1);      LV(3,2) =   0.       ;     LV(3,3) = 2*AS**2/(gamma-1); LV(3,4) = 0.D0
		LV(4,1) = HS-AS*(US+AS)/(gamma-1);   LV(4,2) = -US+AS/(gamma-1);   LV(4,3) = - VS;           LV(4,4) = 1.D0  

		LV = LV*(Gamma-1)/(2*AS**2)

		!   LV = 0.   DO K=1,4     LV(K,K) = 1   ENDDO   RV = LV


		!  Characteristic variables

		!            rho
		!  W = L [   rho*v  ]
		!            rho*u
		!            E 


		! now compute characteristic variables
		do ix=-3,3
			do iy=-3,4
				do k=1,4
				! CharV(k,ix,iy) = CSV(RkStage,k,i+ix,j+iy)
				! here do not forget to swap u and v 
				CharV(K,ix,iy) =  LV(k,1)*CONSERV(1,ix,iy) + &
								  LV(k,2)*CONSERV(3,ix,iy) + &
								  LV(k,3)*CONSERV(2,ix,iy) + &
						          LV(k,4)*CONSERV(4,ix,iy)	 
				enddo
			enddo
		enddo

		Do L=1,4

			! First make a one sweep normal to the boundary

			Do k=-3,3
				U1D = CHARV(L,K,-3:4)
				CALL WENO1_4(U1D,VECL(K),VECR(K),VECYL(K),VECYR(K),dy)
			Enddo

			! Now WENO reconstruction in y direction

			! first apply to extrapolated values
			CALL WENO2_4(VecL,V_YL(1,L),V_YL(2,L),VX_YL(1,L),VX_YL(2,L),dx,3)
			! Next apply to derivatives
			CALL WENO2_4(VecYL,VY_YL(1,L),VY_YL(2,L),S1,S2,dx,2)
			
			! first apply to extrapolated values
			CALL WENO2_4(VecR,V_YR(1,L),V_YR(2,L),VX_YR(1,L),VX_YR(2,L), dx,3)
			! Next apply to derivatives
			CALL WENO2_4(VecYR,VY_YR(1,L),VY_YR(2,L),S1,S2,dx,2)
		Enddo


		!  ******************************************
		!  Final translation to physical variables
		!  Again swap u and v in the end
		!  ******************************************

		DO L=1,2

			! Left values
			Do k=1,4
			VVV(K) = V_YL(L,1)*RV(K,1) + V_YL(L,2)*RV(K,2)+ V_YL(L,3)*RV(K,3) + V_YL(L,4)*RV(K,4)
			Enddo
			V_YL(L,1) = VVV(1)
			V_YL(L,2) = VVV(3)
			V_YL(L,3) = VVV(2)
			V_YL(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VX_YL(L,1)*RV(K,1) + VX_YL(L,2)*RV(K,2)+ VX_YL(L,3)*RV(K,3) + VX_YL(L,4)*RV(K,4)
			Enddo
			VX_YL(L,1) = VVV(1)
			VX_YL(L,2) = VVV(3)
			VX_YL(L,3) = VVV(2)
			VX_YL(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VY_YL(L,1)*RV(K,1) + VY_YL(L,2)*RV(K,2)+ VY_YL(L,3)*RV(K,3) + VY_YL(L,4)*RV(K,4)
			Enddo
			VY_YL(L,1) = VVV(1)
			VY_YL(L,2) = VVV(3)
			VY_YL(L,3) = VVV(2)
			VY_YL(L,4) = VVV(4)

			! Right values

			Do k=1,4
			VVV(K) = V_YR(L,1)*RV(K,1) + V_YR(L,2)*RV(K,2)+  V_YR(L,3)*RV(K,3) + V_YR(L,4)*RV(K,4)
			Enddo
			V_YR(L,1) = VVV(1)
			V_YR(L,2) = VVV(3)
			V_YR(L,3) = VVV(2)
			V_YR(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VX_YR(L,1)*RV(K,1) + VX_YR(L,2)*RV(K,2)+ VX_YR(L,3)*RV(K,3) + VX_YR(L,4)*RV(K,4)
			Enddo
			VX_YR(L,1) = VVV(1)
			VX_YR(L,2) = VVV(3)
			VX_YR(L,3) = VVV(2)
			VX_YR(L,4) = VVV(4)

			Do k=1,4
			VVV(K) = VY_YR(L,1)*RV(K,1) + VY_YR(L,2)*RV(K,2)+ VY_YR(L,3)*RV(K,3) + VY_YR(L,4)*RV(K,4)
			Enddo
			VY_YR(L,1) = VVV(1)
			VY_YR(L,2) = VVV(3)
			VY_YR(L,3) = VVV(2)
			VY_YR(L,4) = VVV(4)

		END DO
		
		!OUTPUT 

		QLWENO(1,:,:) = V_YL 
		QLWENO(2,:,:) = VX_YL 
		QLWENO(3,:,:) = VY_YL 
	
		QRWENO(1,:,:) = V_YR 
		QRWENO(2,:,:) = VX_YR 
		QRWENO(3,:,:) = VY_YR 

		do cnt = 1,10
			do p = 0,1
				do k = 0,NVARS-1
					QL_OUTPUT(cnt + 3*2*k + 3*p ) = QLWENO(cnt,p+1,k+1) 
					QR_OUTPUT(cnt + 3*2*k + 3*p ) = QRWENO(cnt,p+1,k+1) 
				end do
			end do
		end do
		
    End subroutine WENOY_4
 
	SUBROUTINE CAUCHY_KOWA_FORT( Q_DXY_IN, GAM, M, QorF, DIR, QF_DTIME_OUT ) &
	bind(C, name="CAUCHY_KOWA_FORT")
	   
	IMPLICIT REAL(8) (s,t)
		    
	    INTEGER, INTENT(IN) :: M, QorF, DIR
	    REAL(8), INTENT(IN) :: GAM
        DOUBLE PRECISION, INTENT(IN) :: Q_DXY_IN(1:M*(M+1)/2*NVARS)
        REAL(8) gm, EnKin 
		REAL(8) PRIM(NVARS+1),Q(NVARS)
		REAL(8) QX(NVARS),QY(NVARS)
		REAL(8) QXX(NVARS),QXY(NVARS),QYY(NVARS)
		REAL(8) QXXX(NVARS),QXXY(NVARS),QXYY(NVARS),QYYY(NVARS)
		REAL(8) Q_DXY(1:M*(M+1)/2,1:NVARS) 
		REAL(8) Q_DTIME(1:M,1:NVARS), F_DTIME(1:M,1:NVARS)
		REAL(8) QT(1:NVARS), QTT(1:NVARS), QTTT(1:NVARS)   
		DOUBLE PRECISION, INTENT(OUT) :: QF_DTIME_OUT(1:M*NVARS)
		integer :: i,j,ii
		DOUBLE PRECISION :: FS1, FS2, FS3, FS4
		
		GM = GAM	
		
		! Transform the input back as a 2d matrix
		
		DO i = 1,M*(M+1)/2
			DO j = 1,NVARS 
				Q_DXY(i,j) = Q_DXY_IN((i-1)*NVARS+j) 
			END DO 		
		END DO 
		
		Q(:) = Q_DXY(1,:)
		Q_DTIME(:,:) = 0.D0		
		Q_DTIME(1,:) = Q(:) 
		
		!Transform to primitive
		
		PRIM(1) = Q(1)
        PRIM(2) = Q(2)/Q(1)
        PRIM(3) = Q(3)/Q(1)     
        EnKin =  0.5*PRIM(1)*(PRIM(2)**2 + PRIM(3)**2)
		PRIM(4) = (GAM-1)*(Q(4)-EnKiN)
		PRIM(5) = sqrt(GAM*PRIM(4)/PRIM(1))
		
		! high-order space derivatives 
		
		IF( M .GE. 2 ) THEN 
			QX(:) = Q_DXY(2,:) 
			QY(:) = Q_DXY(3,:)
		END IF		
		IF( M .GE. 3 ) THEN 
			QXX(:) = Q_DXY(4,:) 
			QXY(:) = Q_DXY(5,:)
			QYY(:) = Q_DXY(6,:)
		END IF		
		IF( M .GE. 4 ) THEN 
			QXXX(:) = Q_DXY(7,:) 
			QXXY(:) = Q_DXY(8,:)
			QXYY(:) = Q_DXY(9,:)
			QYYY(:) = Q_DXY(10,:)
		END IF
		
        IF( M .GE. 2 ) THEN 
        
			Q_DTIME(2,1) =  -Qx(2)-Qy(3)
			
			t1 = Q(2)
			t2 = Q(1)
			t3 = 1/t2
			t5 = Qx(2)
			t8 = t1**2
			t9 = t2**2
			t10 = 1/t9
			t12 = Qx(1)
			t15 = Qx(4)
			t17 = Q(3)
			t18 = Qx(3)
			t23 = t17**2
			t30 = Qy(2)
			t33 = Qy(3)
			t37 = Qy(1)
			
			Q_DTIME(2,2) = -2*t1*t3*t5+t8*t10*t12-(gm-1)*(t15-(t1*t5+t17*t18)*t3+(t8+t23)*t10*t12/2)-t30*t17*t3-t1*t33*t3+t1*t17*t10*t37

			t1 = Qx(2)
			t2 = Q(3)
			t4 = Q(1)
			t5 = 1/t4
			t7 = Q(2)
			t8 = Qx(3)
			t12 = t4**2
			t13 = 1/t12
			t14 = Qx(1)
			t18 = Qy(3)
			t21 = t2**2
			t23 = Qy(1)
			t26 = Qy(4)
			t27 = Qy(2)
			t33 = t7**2
			
			Q_DTIME(2,3) = -t1*t2*t5-t7*t8*t5+t7*t2*t13*t14-2*t2*t5*t18+t21*t13*t23-(gm-1)*(t26-(t7*t27+t2*t18)*t5+(t33+t21)*t13*t23/2)


			t1 = Qx(2)
			t2 = Q(1)
			t3 = 1/t2
			t5 = Q(4)
			t6 = gm-1
			t7 = Q(2)
			t8 = t7**2
			t9 = Q(3)
			t10 = t9**2
			t11 = t8+t10
			t16 = t5+t6*(t5-t11*t3/2)
			t18 = t2**2
			t19 = 1/t18
			t21 = Qx(1)
			t25 = Qx(4)
			t27 = Qx(3)
			t32 = t11*t19
			t39 = Qy(3)
			t43 = Qy(1)
			t47 = Qy(4)
			t48 = Qy(2)
			
			Q_DTIME(2,4) = -t1*t3*t16+t7*t19*t16*t21-t7*t3*(t25+t6*(t25-(t7*t1+t9*t27)*t3+t32*t21/2))-t39*t3*t16+t19*t9*t16*t43-t9*t3*(t47+t6*(t47-(t7*t48+t9*t39)*t3+t32*t43/2))

		END IF 
		
		! for the third order ADER derivatives of the conservative variables

		IF( M .GE. 3 ) THEN 
		
			t1 = gm-1
			t2 = Qyy(4)
			t3 = Qy(2)
			t4 = t3**2
			t5 = Q(2)
			t6 = Qyy(2)
			t8 = Qy(3)
			t9 = t8**2
			t10 = Q(3)
			t11 = Qyy(3)
			t14 = Q(1)
			t15 = 1/t14
			t21 = t14**2
			t22 = 1/t21
			t24 = Qy(1)
			t26 = t5**2
			t27 = t10**2
			t28 = t26+t27
			t30 = 1/t21/t14
			t31 = t28*t30
			t32 = t24**2
			t34 = t28*t22
			t35 = Qyy(1)
			t41 = Qx(2)
			t42 = Qx(1)
			t47 = t42**2
			t51 = t22*t42
			t58 = t22*t24
			t61 = Qx(3)
			t65 = t5*t10
			t66 = Qxy(1)
			t77 = t1*(t2-(t4+t5*t6+t9+t10*t11)*t15+2*(t5*t3+t10*t8)*t22*t24-t31*t32+t34*t35/2)-4*t5*t22*t41*t42+2*t26*t30*t47-2*t3*t10*t51-2*t5*t8*t51-2*t41*t10*t58-2*t5*t61*t58-2*t65*t22*t66+2*t9*t15+2*t10*t15*t11-t27*t22*t35
			t89 = Qxy(2)
			t99 = Qxy(3)
			t103 = Qxx(4)
			t104 = t41**2
			t105 = Qxx(2)
			t107 = t61**2
			t108 = Qxx(3)
			t119 = Qxx(1)
			t131 = -4*t10*t22*t8*t24+2*t27*t30*t32+4*t65*t30*t24*t42+2*t89*t10*t15+2*t3*t61*t15+2*t41*t8*t15+2*t5*t99*t15+t1*(t103-(t104+t5*t105+t107+t10*t108)*t15+2*(t5*t41+t10*t61)*t22*t42-t31*t47+t34*t119/2)+2*t104*t15+2*t5*t15*t105-t26*t22*t119
			
			Q_DTIME(3,1) = t77+t131

			! ************ QTT(2)

			t1 = Q(2)
			t2 = Q(1)
			t3 = 1/t2
			t4 = t1*t3
			t5 = Qx(2)
			t8 = t1**2
			t9 = t2**2
			t10 = 1/t9
			t11 = t8*t10
			t12 = Qx(1)
			t14 = gm-1
			t15 = Qx(4)
			t17 = Q(3)
			t18 = Qx(3)
			t20 = t1*t5+t17*t18
			t23 = t17**2
			t24 = t8+t23
			t25 = t24*t10
			t29 = t14*(t15-t20*t3+t25*t12/2)
			t30 = Qy(2)
			t31 = t30*t17
			t33 = Qy(3)
			t34 = t1*t33
			t36 = t1*t17
			t37 = Qy(1)
			t38 = t10*t37
			t40 = -2*t4*t5+t11*t12-t29-t31*t3-t34*t3+t36*t38
			t44 = t1*t10
			t45 = -t5-t33
			t49 = t5**2
			t55 = Qxx(2)
			t59 = 1/t9/t2
			t60 = t8*t59
			t61 = t12**2
			t64 = Qxx(1)
			t66 = Qxx(4)
			t68 = t18**2
			t69 = Qxx(3)
			t74 = 2*t20*t10
			t76 = t24*t59
			t81 = t14*(t66-(t49+t1*t55+t68+t17*t69)*t3+t74*t12-t76*t61+t25*t64/2)
			t82 = Qxy(2)
			t84 = t82*t17*t3
			t86 = t30*t18*t3
			t87 = t10*t12
			t88 = t31*t87
			t90 = t5*t33*t3
			t91 = Qxy(3)
			t93 = t1*t91*t3
			t94 = t34*t87
			t95 = t5*t17
			t96 = t95*t38
			t97 = t1*t18
			t98 = t97*t38
			t99 = t59*t37
			t102 = 2*t36*t99*t12
			t103 = Qxy(1)
			t105 = t36*t10*t103
			t106 = -2*t49*t3+4*t44*t5*t12-2*t4*t55-2*t60*t61+t11*t64-t81-t84-t86+t88-t90-t93+t94+t96+t98-t102+t105
			t112 = t12*t45
			t115 = -t55-t91
			t118 = Q(4)
			t123 = t118+t14*(t118-t24*t3/2)
			t126 = t123*t12
			t130 = t15+t29
			t151 = t123*t37
			t153 = -t55*t3*t123+2*t5*t10*t126-2*t5*t3*t130-2*t1*t59*t123*t61+2*t44*t130*t12+t44*t123*t64-t4*(t66+t81)-t91*t3*t123+t33*t10*t126-t33*t3*t130+t18*t10*t151
			t158 = t17*t10
			t163 = t18*t3
			t164 = Qy(4)
			t167 = t1*t30+t17*t33
			t173 = t14*(t164-t167*t3+t25*t37/2)
			t174 = t164+t173
			t178 = t17*t3
			t179 = Qxy(4)
			t187 = 2*t167*t10
			t192 = t37*t12
			t197 = t14*(t179-(t5*t30+t1*t82+t18*t33+t17*t91)*t3+t187*t12/2+t74*t37/2-t76*t192+t25*t103/2)
			t207 = t23*t10
			t209 = -t95*t3-t97*t3+t36*t87-2*t178*t33+t207*t37-t173
			t237 = t23*t59
			t241 = -t55*t17*t3-2*t5*t18*t3+2*t95*t87-t1*t69*t3+2*t97*t87-2*t36*t59*t61+t36*t10*t64-2*t163*t33+2*t158*t33*t12-2*t178*t91+2*t158*t37*t18-2*t237*t192+t207*t103-t197
			t257 = -2*t17*t59*t151*t12+t158*t130*t37+t158*t123*t103-t163*t174+t158*t174*t12-t178*(t179+t197)-(t40*t5+t1*t106+t209*t18+t17*t241)*t3+t74*t45/2+(t1*t40+t17*t209)*t10*t12-t76*t112+t25*t115/2
			t274 = Qyy(2)
			t282 = Qyy(3)
			t287 = t37**2
			t291 = Qyy(1)
			t294 = -2*t30*t3*t5+2*t44*t5*t37-2*t4*t82+2*t44*t12*t30-2*t60*t192+t11*t103-t197-t274*t17*t3-2*t30*t33*t3+2*t31*t38-t1*t282*t3+2*t34*t38-2*t36*t59*t287+t36*t10*t291
			t299 = t10*t45
			t303 = t33**2
			t314 = Qyy(4)
			t315 = t30**2
			t327 = -t84-t90+t96-t86-t93+t98+t88+t94-t102+t105-2*t303*t3+4*t158*t33*t37-2*t178*t282-2*t237*t287+t207*t291-t14*(t314-(t315+t1*t274+t303+t17*t282)*t3+t187*t37-t76*t287+t25*t291/2)

			Q_DTIME(3,2) = -2*t40*t3*t5+2*t44*t5*t45-2*t4*t106+2*t44*t12*t40-2*t60*t112+t11*t115-t14*(t153+t257)-t294*t17*t3-t30*t209*t3+t31*t299-t40*t33*t3-t1*t327*t3+t34*t299+t40*t17*t38+t1*t209*t38-2*t36*t99*t45+t36*t10*(-t82-t282)

			! ***********************  QTT(3)

			t1 = Qx(2)
			t2 = t1**2
			t3 = Q(1)
			t4 = 1/t3
			t7 = Q(2)
			t8 = t3**2
			t9 = 1/t8
			t10 = t7*t9
			t11 = Qx(1)
			t15 = t7*t4
			t16 = Qxx(2)
			t19 = t7**2
			t21 = 1/t8/t3
			t22 = t19*t21
			t23 = t11**2
			t26 = t19*t9
			t27 = Qxx(1)
			t29 = gm-1
			t30 = Qxx(4)
			t32 = Qx(3)
			t33 = t32**2
			t34 = Q(3)
			t35 = Qxx(3)
			t42 = t7*t1+t34*t32
			t43 = 2*t42*t9
			t45 = t34**2
			t46 = t19+t45
			t47 = t46*t21
			t49 = t46*t9
			t54 = Qxy(2)
			t56 = t4*t54*t34
			t57 = Qy(2)
			t59 = t57*t32*t4
			t60 = t57*t34
			t61 = t9*t11
			t62 = t60*t61
			t63 = Qy(3)
			t65 = t1*t63*t4
			t66 = Qxy(3)
			t68 = t7*t66*t4
			t69 = t7*t63
			t70 = t69*t61
			t71 = t1*t34
			t72 = Qy(1)
			t73 = t9*t72
			t74 = t71*t73
			t75 = t7*t32
			t76 = t75*t73
			t77 = t7*t34
			t81 = 2*t77*t21*t72*t11
			t82 = Qxy(1)
			t84 = t77*t9*t82
			t85 = -2*t2*t4+4*t10*t1*t11-2*t15*t16-2*t22*t23+t26*t27-t29*(t30-(t2+t7*t16+t33+t34*t35)*t4+t43*t11-t47*t23+t49*t27/2)-t56-t59+t62-t65-t68+t70+t74+t76-t81+t84
			t91 = t34*t4
			t94 = t45*t9
			t96 = Qy(4)
			t99 = t7*t57+t34*t63
			t105 = t29*(t96-t99*t4+t49*t72/2)
			t106 = -t71*t4-t75*t4+t77*t61-2*t91*t63+t94*t72-t105
			t109 = -t1-t63
			t110 = t9*t109
			t115 = Qx(4)
			t121 = t29*(t115-t42*t4+t49*t11/2)
			t125 = -2*t15*t1+t26*t11-t121-t60*t4-t69*t4+t77*t73
			t147 = t34*t9
			t156 = t45*t21
			t157 = t72*t11
			t161 = Qxy(4)
			t169 = 2*t99*t9
			t178 = t29*(t161-(t1*t57+t7*t54+t32*t63+t34*t66)*t4+t169*t11/2+t43*t72/2-t47*t157+t49*t82/2)
			t179 = -t16*t34*t4-2*t1*t32*t4+2*t71*t61-t7*t35*t4+2*t75*t61-2*t77*t21*t23+t77*t9*t27-2*t32*t4*t63+2*t147*t63*t11-2*t91*t66+2*t147*t72*t32-2*t156*t157+t94*t82-t178
			t200 = t63**2
			t206 = Qyy(3)
			t209 = t72**2
			t212 = Qyy(1)
			t214 = Qyy(4)
			t215 = t57**2
			t216 = Qyy(2)
			t227 = t29*(t214-(t215+t7*t216+t200+t34*t206)*t4+t169*t72-t47*t209+t49*t212/2)
			t228 = -t56-t65+t74-t59-t68+t76+t62+t70-t81+t84-2*t200*t4+4*t147*t63*t72-2*t91*t206-2*t156*t209+t94*t212-t227
			t234 = t72*t109
			t237 = -t54-t206
			t240 = Q(4)
			t245 = t240+t29*(t240-t46*t4/2)
			t248 = t245*t72
			t251 = t96+t105
			t254 = t245*t11
			t264 = t57*t4
			t265 = t115+t121
			t273 = -t54*t4*t245+t1*t9*t248-t1*t4*t251+t57*t9*t254-2*t7*t21*t254*t72+t10*t251*t11+t10*t245*t82-t264*t265+t10*t265*t72-t15*(t161+t178)-t206*t4*t245
			t321 = -2*t264*t1+2*t10*t1*t72-2*t15*t54+2*t10*t11*t57-2*t22*t157+t26*t82-t178-t216*t34*t4-2*t57*t63*t4+2*t60*t73-t7*t206*t4+2*t69*t73-2*t77*t21*t209+t77*t9*t212
			t339 = 2*t63*t9*t248-2*t63*t4*t251-2*t34*t21*t245*t209+2*t147*t251*t72+t147*t245*t212-t91*(t214+t227)-(t125*t57+t7*t321+t106*t63+t34*t228)*t4+t169*t109/2+(t7*t125+t34*t106)*t9*t72-t47*t234+t49*t237/2
			
			Q_DTIME(3,3) = -t85*t34*t4-t1*t106*t4+t71*t110-t125*t32*t4-t7*t179*t4+t75*t110+t125*t34*t61+t7*t106*t61-2*t77*t21*t11*t109+t77*t9*(-t16-t66)-2*t4*t106*t63+2*t147*t63*t109-2*t91*t228+2*t147*t72*t106-2*t156*t234+t94*t237-t29*(t273+t339) 

			! ******************** QTT(4)

			t1 = Qx(2)
			t2 = t1**2
			t3 = Q(1)
			t4 = 1/t3
			t7 = Q(2)
			t8 = t3**2
			t9 = 1/t8
			t10 = t7*t9
			t11 = Qx(1)
			t15 = t7*t4
			t16 = Qxx(2)
			t19 = t7**2
			t21 = 1/t8/t3
			t22 = t19*t21
			t23 = t11**2
			t26 = t19*t9
			t27 = Qxx(1)
			t29 = gm-1
			t30 = Qxx(4)
			t32 = Qx(3)
			t33 = t32**2
			t34 = Q(3)
			t35 = Qxx(3)
			t42 = t7*t1+t34*t32
			t43 = 2*t42*t9
			t45 = t34**2
			t46 = t19+t45
			t47 = t46*t21
			t49 = t46*t9
			t53 = t29*(t30-(t2+t7*t16+t33+t34*t35)*t4+t43*t11-t47*t23+t49*t27/2)
			t54 = Qxy(2)
			t56 = t54*t34*t4
			t57 = Qy(2)
			t59 = t57*t32*t4
			t60 = t57*t34
			t61 = t9*t11
			t62 = t60*t61
			t63 = Qy(3)
			t65 = t1*t63*t4
			t66 = Qxy(3)
			t68 = t7*t66*t4
			t69 = t7*t63
			t70 = t69*t61
			t71 = t1*t34
			t72 = Qy(1)
			t73 = t9*t72
			t74 = t71*t73
			t75 = t7*t32
			t76 = t75*t73
			t77 = t7*t34
			t81 = 2*t77*t21*t72*t11
			t82 = Qxy(1)
			t84 = t77*t9*t82
			t85 = -2*t2*t4+4*t10*t1*t11-2*t15*t16-2*t22*t23+t26*t27-t53-t56-t59+t62-t65-t68+t70+t74+t76-t81+t84
			t87 = Q(4)
			t92 = t87+t29*(t87-t46*t4/2)
			t94 = t1*t9
			t95 = -t1-t63
			t96 = t92*t95
			t98 = t1*t4
			t99 = t98*t92
			t100 = t92*t11
			t101 = t10*t100
			t102 = Qx(4)
			t108 = t29*(t102-t42*t4+t49*t11/2)
			t109 = t102+t108
			t110 = t15*t109
			t111 = t63*t4
			t112 = t111*t92
			t113 = t34*t9
			t114 = t92*t72
			t115 = t113*t114
			t116 = t34*t4
			t117 = Qy(4)
			t120 = t7*t57+t34*t63
			t126 = t29*(t117-t120*t4+t49*t72/2)
			t127 = t117+t126
			t128 = t116*t127
			t135 = -2*t15*t1+t26*t11-t108-t60*t4-t69*t4+t77*t73
			t142 = t45*t9
			t144 = -t71*t4-t75*t4+t77*t61-2*t116*t63+t142*t72-t126
			t146 = t7*t135+t34*t144
			t153 = -t99+t101-t110-t112+t115-t128+t29*(-t99+t101-t110-t112+t115-t128-t146*t4+t49*t95/2)
			t157 = t7*t21
			t163 = -t16-t66
			t171 = t16*t4*t92
			t173 = 2*t94*t100
			t175 = 2*t98*t109
			t178 = 2*t157*t92*t23
			t181 = 2*t10*t109*t11
			t183 = t10*t92*t27
			t185 = t15*(t30+t53)
			t187 = t66*t4*t92
			t188 = t63*t9
			t189 = t188*t100
			t190 = t111*t109
			t192 = t32*t9*t114
			t193 = t34*t21
			t194 = t114*t11
			t196 = 2*t193*t194
			t197 = t109*t72
			t198 = t113*t197
			t199 = t92*t82
			t200 = t113*t199
			t201 = t32*t4
			t202 = t201*t127
			t203 = t127*t11
			t204 = t113*t203
			t205 = Qxy(4)
			t213 = 2*t120*t9
			t218 = t72*t11
			t223 = t29*(t205-(t1*t57+t7*t54+t32*t63+t34*t66)*t4+t213*t11/2+t43*t72/2-t47*t218+t49*t82/2)
			t224 = t205+t223
			t225 = t116*t224
			t226 = -t171+t173-t175-t178+t181+t183-t185-t187+t189-t190+t192
			t256 = t45*t21
			t260 = -t16*t34*t4-2*t1*t32*t4+2*t71*t61-t7*t35*t4+2*t75*t61-2*t77*t21*t23+t77*t9*t27-2*t201*t63+2*t113*t63*t11-2*t116*t66+2*t113*t72*t32-2*t256*t218+t142*t82-t223
			t267 = 2*t146*t9
			t274 = -t196+t198+t200-t202+t204-t225-(t135*t1+t7*t85+t144*t32+t34*t260)*t4+t43*t95/2+t267*t11/2-t47*t11*t95+t49*t163/2
			t277 = -t171+t173-t175-t178+t181+t183-t185-t187+t189-t190+t192-t196+t198+t200-t202+t204-t225+t29*(t226+t274)
			t279 = t63**2
			t285 = Qyy(3)
			t288 = t72**2
			t291 = Qyy(1)
			t293 = Qyy(4)
			t294 = t57**2
			t295 = Qyy(2)
			t306 = t29*(t293-(t294+t7*t295+t279+t34*t285)*t4+t213*t72-t47*t288+t49*t291/2)
			t307 = -t56-t65+t74-t59-t68+t76+t62+t70-t81+t84-2*t279*t4+4*t113*t63*t72-2*t116*t285-2*t256*t288+t142*t291-t306
			t319 = -t54-t285
			t327 = t54*t4*t92
			t328 = t94*t114
			t329 = t98*t127
			t331 = t57*t9*t100
			t333 = 2*t157*t194
			t334 = t10*t203
			t335 = t10*t199
			t336 = t57*t4
			t337 = t336*t109
			t338 = t10*t197
			t339 = t15*t224
			t341 = t285*t4*t92
			t343 = 2*t188*t114
			t345 = 2*t111*t127
			t348 = 2*t193*t92*t288
			t351 = 2*t113*t127*t72
			t353 = t113*t92*t291
			t355 = t116*(t293+t306)
			t356 = -t327+t328-t329+t331-t333+t334+t335-t337+t338-t339-t341
			t387 = -2*t336*t1+2*t10*t1*t72-2*t15*t54+2*t10*t11*t57-2*t22*t218+t26*t82-t223-t295*t34*t4-2*t57*t63*t4+2*t60*t73-t7*t285*t4+2*t69*t73-2*t77*t21*t288+t77*t9*t291
			t402 = t343-t345-t348+t351+t353-t355-(t135*t57+t7*t387+t144*t63+t34*t307)*t4+t213*t95/2+t267*t72/2-t47*t72*t95+t49*t319/2
			t405 = -t327+t328-t329+t331-t333+t334+t335-t337+t338-t339-t341+t343-t345-t348+t351+t353-t355+t29*(t356+t402)

			Q_DTIME(3,4) = -t85*t4*t92+t94*t96-t98*t153+t135*t9*t100-2*t157*t100*t95+t10*t153*t11+t10*t92*t163-t135*t4*t109+t10*t109*t95-t15*t277-t307*t4*t92+t188*t96-t111*t153+t144*t9*t114-2*t193*t114*t95+t113*t153*t72+t113*t92*t319-t144*t4*t127+t113*t127*t95-t116*t405

		END IF
		
		
		IF ( M .GE. 4 ) THEN 
			! QTTT(1)

			t1 = Q(2)
			t2 = Q(1)
			t3 = 1/t2
			t4 = t1*t3
			t5 = Qx(2)
			t8 = t1**2
			t9 = t2**2
			t10 = 1/t9
			t11 = t8*t10
			t12 = Qx(1)
			t14 = gm-1
			t15 = Qx(4)
			t17 = Q(3)
			t18 = Qx(3)
			t20 = t1*t5+t17*t18
			t23 = t17**2
			t24 = t8+t23
			t25 = t24*t10
			t29 = t14*(t15-t20*t3+t25*t12/2)
			t30 = Qy(2)
			t31 = t30*t17
			t33 = Qy(3)
			t34 = t1*t33
			t36 = t1*t17
			t37 = Qy(1)
			t38 = t10*t37
			t40 = -2*t4*t5+t11*t12-t29-t31*t3-t34*t3+t36*t38
			t41 = Qxy(3)
			t45 = t5*t17
			t47 = t1*t18
			t49 = t10*t12
			t51 = t17*t3
			t54 = t23*t10
			t56 = Qy(4)
			t59 = t1*t30+t17*t33
			t65 = t14*(t56-t59*t3+t25*t37/2)
			t66 = -t45*t3-t47*t3+t36*t49-2*t51*t33+t54*t37-t65
			t68 = Qyy(3)
			t71 = t9**2
			t72 = 1/t71
			t73 = t23*t72
			t74 = t37**2
			t75 = t74*t37
			t78 = Qxyy(2)
			t80 = t78*t17*t3
			t81 = t33*t3
			t84 = t17*t10
			t89 = 1/t9/t2
			t90 = t23*t89
			t91 = Qyy(1)
			t92 = t37*t91
			t95 = t17*t89
			t102 = Qyyy(3)
			t105 = Qxyy(3)
			t107 = t1*t105*t3
			t109 = t5*t68*t3
			t110 = Qyy(2)
			t112 = t110*t18*t3
			t113 = Qyyy(4)
			t116 = Qyyy(2)
			t126 = t30**2
			t128 = t33**2
			t130 = t126+t1*t110+t128+t17*t68
			t131 = 2*t130*t10
			t134 = 2*t59*t89
			t137 = 2*t59*t10
			t140 = t24*t72
			t143 = t24*t89
			t146 = Qyyy(1)
			t150 = t14*(t113-(6*t30*t110+2*t1*t116+6*t33*t68+2*t17*t102)*t3/2+3.E0/2.E0*t131*t37-3*t134*t74+3.E0/2.E0*t137*t91+3*t140*t75-3*t143*t92+t25*t146/2)
			t152 = Qxy(2)
			t155 = 2*t152*t33*t3
			t156 = t89*t12
			t157 = t156*t37
			t159 = 4*t31*t157
			t163 = 2*t36*t89*t91*t12
			t164 = t89*t37
			t165 = Qxy(1)
			t168 = 4*t36*t164*t165
			t169 = 6*t73*t75-t80-6*t81*t68+6*t84*t68*t37-6*t90*t92-12*t95*t33*t74+6*t84*t33*t91-2*t51*t102-t107-t109-t112-t150+t54*t146-t155-t159-t163-t168
			t173 = 6*t36*t72*t74*t12
			t175 = 4*t34*t157
			t176 = Qxyy(1)
			t178 = t36*t10*t176
			t179 = t10*t91
			t180 = t45*t179
			t181 = t10*t165
			t183 = 2*t31*t181
			t184 = t89*t74
			t186 = 2*t45*t184
			t187 = t152*t17
			t189 = 2*t187*t38
			t190 = t110*t17
			t191 = t190*t49
			t192 = t47*t179
			t194 = 2*t34*t181
			t195 = t1*t68
			t196 = t195*t49
			t198 = 2*t47*t184
			t199 = t1*t41
			t201 = 2*t199*t38
			t202 = t30*t33
			t204 = 2*t202*t49
			t205 = t5*t33
			t207 = 2*t205*t38
			t208 = t30*t18
			t210 = 2*t208*t38
			t213 = 2*t30*t41*t3
			t214 = t128*t10
			t217 = t173-t175+t178+t180+t183-t186+t189+t191+t192+t194+t196-t198+t201+t204+t207+t210-t213+6*t214*t37
			t218 = t169+t217
			t221 = Qxxx(2)
			t222 = Qxxy(3)
			t223 = -t221-t222
			t225 = -t5-t33
			t227 = t89*t225*t12
			t230 = t1*t66
			t233 = t1*t89
			t238 = Qxx(2)
			t239 = -t238-t41
			t240 = t10*t239
			t243 = t164*t225
			t246 = t5*t3
			t249 = t5**2
			t250 = t249*t10
			t253 = Qxxy(2)
			t256 = t30*t3
			t259 = Qxxy(1)
			t261 = Qxxy(4)
			t268 = Qxx(3)
			t282 = t5*t30+t1*t152+t18*t33+t17*t41
			t283 = 2*t282*t10
			t285 = t12**2
			t287 = Qxx(1)
			t291 = t18**2
			t293 = t249+t1*t238+t291+t17*t268
			t294 = 2*t293*t10
			t297 = 2*t20*t89
			t298 = t37*t12
			t301 = 2*t20*t10
			t303 = t37*t285
			t306 = t165*t12
			t309 = t37*t287
			t313 = t261-(2*t238*t30+4*t5*t152+2*t1*t253+2*t268*t33+4*t18*t41+2*t17*t222)*t3/2+t283*t12-t134*t285+t137*t287/2+t294*t37/2-2*t297*t298+t301*t165+3*t140*t303-2*t143*t306-t143*t309+t25*t259/2
			t314 = t14*t313
			t315 = t5*t12
			t319 = t1*t10
			t323 = t8*t89
			t329 = -4*t246*t152-t80+2*t250*t37-2*t4*t253-2*t256*t238-t107-t109-t112-t155+t11*t259-t314-t159-t163-t168+t173-t175-8*t233*t315*t37+4*t319*t152*t12-4*t323*t306+2*t319*t287*t30
			t338 = t8*t72
			t345 = t30*t10
			t348 = t191+t192+t194+t196-t198+t201+t204+t207+t210+4*t345*t315-t213
			t354 = t10*t225
			t363 = t187*t3
			t364 = t205*t3
			t365 = t45*t38
			t366 = t208*t3
			t367 = t199*t3
			t368 = t47*t38
			t369 = t31*t49
			t370 = t34*t49
			t372 = 2*t36*t157
			t373 = t36*t181
			t376 = t33*t37
			t384 = Qyy(4)
			t392 = t14*(t384-t130*t3+t137*t37-t143*t74+t25*t91/2)
			t393 = -t363-t364+t365-t366-t367+t368+t369+t370-t372+t373-2*t128*t3+4*t84*t376-2*t51*t68-2*t90*t74+t54*t91-t392
			t397 = -t152-t68
			t407 = 2*t40*t41*t3+2*t66*t3*t68+2*t51*t218-t11*t223+4*t34*t227+4*t230*t157+8*t233*t5*t225*t12-2*t34*t240+4*t47*t243+2*(t329-4*t233*t285*t30+2*t319*t238*t37-2*t323*t309+6*t338*t303+4*t319*t5*t165+t178+t180+t183-t186+t189+t348)*t17*t3-2*t205*t354-2*t208*t354-2*t36*t10*(-t253-t105)-2*t1*t393*t49+4*t36*t89*t397*t12+4*t36*t164*t239+4*t45*t243
			t410 = t238*t17
			t412 = t5*t18
			t417 = t1*t268
			t421 = t89*t285
			t424 = t10*t287
			t426 = t18*t3
			t429 = t33*t12
			t434 = t37*t18
			t440 = Qxy(4)
			t451 = t14*(t440-t282*t3+t137*t12/2+t301*t37/2-t143*t298+t25*t165/2)
			t452 = -t410*t3-2*t412*t3+2*t45*t49-t417*t3+2*t47*t49-2*t36*t421+t36*t424-2*t426*t33+2*t84*t429-2*t51*t41+2*t84*t434-2*t90*t298+t54*t165-t451
			t456 = -t78-t102
			t459 = t37*t225
			t469 = t40*t17
			t478 = t89*t165
			t484 = t5*t37
			t489 = t12*t30
			t506 = -2*t256*t5+2*t319*t484-2*t4*t152+2*t319*t489-2*t323*t298+t11*t165-t451-t190*t3-2*t202*t3+2*t31*t38-t195*t3+2*t34*t38-2*t36*t184+t36*t179
			t519 = Qxx(4)
			t527 = t14*(t519-t293*t3+t301*t12-t143*t285+t25*t287/2)
			t528 = -2*t249*t3+4*t319*t315-2*t4*t238-2*t323*t285+t11*t287-t527-t363-t366+t369-t364-t367+t370+t365+t368-t372+t373
			t534 = t1*t40+t17*t66
			t535 = 2*t534*t10
			t538 = t110*t3
			t539 = t15+t29
			t542 = Q(4)
			t547 = t542+t14*(t542-t24*t3/2)
			t549 = t384+t392
			t556 = t547*t37
			t560 = Qxyy(4)
			t585 = t74*t12
			t588 = t91*t12
			t590 = t37*t165
			t595 = t560-(4*t152*t30+2*t5*t110+2*t1*t78+4*t41*t33+2*t18*t68+2*t17*t105)*t3/2+t283*t37+t131*t12/2-2*t134*t298+t137*t165-t297*t74+t301*t91/2+3*t140*t585-t143*t588-2*t143*t590+t25*t176/2
			t596 = t14*t595
			t599 = t547*t165
			t603 = t56+t65
			t604 = t603*t12
			t609 = t547*t12
			t610 = t609*t37
			t613 = t535*t91/2-t538*t539-t78*t3*t547-t246*t549-t102*t3*t547-2*t134*t459+3*t68*t10*t556+t137*t397-t4*(t560+t596)-4*t233*t599*t37-4*t233*t604*t37-4*t30*t89*t610
			t614 = t1*t72
			t658 = -3*t110*t33*t3-t116*t17*t3-3*t30*t68*t3+2*t126*t10*t12-2*t538*t5-t1*t102*t3+t11*t176-4*t256*t152+6*t338*t585+4*t319*t165*t30-6*t36*t164*t91-8*t233*t489*t37+4*t319*t152*t37+3*t195*t38-4*t323*t590
			t691 = -6*t34*t184+3*t34*t179+2*t319*t5*t91-2*t323*t588+2*t319*t12*t110+3*t31*t179+6*t36*t72*t75+t36*t10*t146-4*t233*t5*t74+4*t345*t484+6*t202*t38+3*t190*t38-6*t31*t184-t596-2*t4*t78
			t706 = t33*t89
			t707 = t547*t74
			t710 = t33*t10
			t711 = t547*t91
			t714 = t5*t10
			t723 = t37*t397
			t726 = t539*t37
			t729 = t440+t451
			t733 = t74*t225
			t736 = 6*t614*t609*t74-(4*t506*t30+2*t40*t110+2*t1*(t658+t691)+4*t393*t33+2*t66*t68+2*t17*t218)*t3/2+2*t345*t599-6*t706*t707+3*t710*t711+t714*t711+t319*t547*t176+t319*t539*t91-2*t233*t539*t74-2*t143*t723+2*t345*t726+2*t319*t729*t37+3*t140*t733
			t740 = t5*t89
			t758 = t603*t37
			t769 = t17*t72
			t776 = t131*t225/2-2*t740*t707+t84*t547*t146-2*t233*t609*t91+2*(t40*t30+t1*t506+t66*t33+t17*t393)*t10*t37-6*t95*t556*t91+2*t714*t758+3*t84*t603*t91+2*t319*t603*t165+2*t345*t604+6*t769*t547*t75-3*t68*t3*t603
			t779 = t91*t225
			t801 = 2*t534*t89
			t807 = t319*t549*t12-t143*t779+6*t710*t758-6*t95*t603*t74+3*t84*t549*t37-t51*(t113+t150)+t110*t10*t609+t25*t456/2+2*t152*t10*t556-2*t152*t3*t603-t801*t74-2*t256*t729-3*t81*t549
			t813 = t285*t12
			t817 = t1*t222*t3
			t820 = 2*t152*t18*t3
			t821 = t12*t287
			t834 = t253*t17*t3
			t835 = Qxxx(4)
			t842 = Qxxx(3)
			t858 = Qxxx(1)
			t862 = t14*(t835-(6*t5*t238+2*t1*t221+6*t18*t268+2*t17*t842)*t3/2+3.E0/2.E0*t294*t12-3*t297*t285+3.E0/2.E0*t301*t287+3*t140*t813-3*t143*t821+t25*t858/2)
			t864 = t30*t268*t3
			t871 = t238*t33*t3
			t873 = 2*t208*t49
			t875 = 2*t412*t38
			t876 = -2*t4*t221+6*t338*t813-t817-t820-6*t323*t821+6*t319*t238*t12+6*t319*t5*t287-12*t233*t5*t285-t834-t862-t864-6*t246*t238+6*t250*t12+t11*t858-t871+t873+t875
			t878 = 2*t205*t49
			t879 = t410*t38
			t881 = 2*t187*t49
			t883 = 2*t45*t181
			t885 = 2*t31*t421
			t886 = t31*t424
			t888 = t36*t10*t259
			t889 = t417*t38
			t891 = 2*t199*t49
			t893 = 2*t47*t181
			t894 = t34*t424
			t896 = 2*t34*t421
			t899 = 2*t36*t164*t287
			t903 = 6*t36*t72*t37*t285
			t906 = 4*t36*t478*t12
			t908 = 4*t45*t157
			t910 = 4*t47*t157
			t913 = 2*t5*t41*t3
			t914 = t878+t879+t881+t883-t885+t886+t888+t889+t891+t893+t894-t896-t899+t903-t906-t908-t910-t913
			t915 = t876+t914
			t924 = t285*t225
			t927 = -2*t214*t225+2*t30*t452*t3-t54*t456-12*t36*t72*t459*t12+4*t31*t227+8*t95*t33*t225*t37+4*t469*t157+2*t40*t3*t238-2*t5*t66*t38+4*t36*t478*t225-2*t506*t17*t49+2*t528*t33*t3+t14*(t613+t736+t776+t807)+2*t4*t915+4*t393*t3*t33+2*t506*t18*t3-6*t338*t924
			t941 = t287*t225
			t949 = t10*t397
			t952 = t12*t239
			t976 = -2*t84*t91*t66+4*t95*t74*t66-4*t66*t10*t376-2*t528*t17*t38+2*t323*t941-2*t319*t238*t225-2*t199*t354-2*t47*t949+4*t323*t952-4*t319*t5*t239+4*t233*t285*t40-2*t469*t181-2*t30*t66*t49-2*t230*t181-4*t84*t393*t37-2*t1*t452*t38-2*t45*t949
			t1010 = t41*t3
			t1039 = -4*t1010*t33-t817-t820-t834-t864-2*t426*t68-2*t51*t105+t54*t176-t871-t596+2*t84*t91*t18+4*t84*t33*t165+6*t73*t585-4*t90*t590+4*t84*t41*t37-4*t95*t74*t18-2*t90*t588+2*t84*t68*t12+t873+t875
			t1040 = t18*t10
			t1049 = t893+t894-t896-8*t95*t429*t37-t899+t903-t906-t908-t910-t913+2*t214*t12
			t1066 = t519+t527
			t1077 = t547*t287
			t1079 = t547*t285
			t1086 = -t51*(t261+t314)+6*t614*t547*t813+2*t84*t539*t165+3*t319*t539*t287+t84*t1066*t37+3*t238*t10*t609+2*t41*t10*t609+t268*t10*t556+t710*t1077-6*t740*t1079+t319*t547*t858+3*t714*t1077
			t1118 = -2*t143*t952+3*t319*t1066*t12+2*t1040*t604-4*t18*t89*t610-4*t95*t726*t12+6*t769*t556*t285+t84*t547*t259+2*t1040*t599-2*t95*t556*t287-2*t95*t603*t285+t84*t603*t287+3*t140*t924-t143*t941
			t1126 = t539*t12
			t1146 = -2*t297*t225*t12+2*t84*t729*t12+2*t710*t1126+2*t1040*t726+6*t714*t1126-6*t233*t539*t285-2*t426*t729+t301*t239-t221*t3*t547-t81*t1066+t25*t223/2-t4*(t835+t862)
			t1153 = t268*t3
			t1213 = -8*t95*t434*t12-6*t36*t156*t287+6*t412*t49+4*t84*t165*t18-4*t95*t33*t285+4*t84*t41*t12-t1*t842*t3-2*t51*t222-t221*t17*t3-2*t1153*t33-3*t238*t18*t3+t54*t259-4*t426*t41-t314+6*t36*t72*t813
			t1248 = t36*t10*t858+3*t410*t49+3*t47*t424+4*t1040*t429+3*t417*t49-6*t47*t421+2*t84*t37*t268+6*t73*t303-6*t45*t421+2*t84*t33*t287-2*t90*t309-4*t90*t306+3*t45*t424+2*t291*t10*t37-3*t5*t268*t3
			t1264 = -t801*t285-3*t246*t1066-3*t238*t3*t539-t1153*t603+t294*t225/2-2*t706*t1079-4*t95*t599*t12-6*t233*t609*t287-t222*t3*t547-2*t1010*t539-(4*t528*t5+2*t40*t238+2*t1*t915+4*t452*t18+2*t66*t268+2*t17*(t1213+t1248))*t3/2+2*(t40*t5+t1*t528+t66*t18+t17*t452)*t10*t12+t535*t287/2
			t1277 = -2*t40*t18*t38-2*t319*t287*t40-4*t40*t10*t315-2*t40*t33*t49-2*t187*t354-4*t319*t528*t12+4*t90*t723-6*t73*t733-2*t84*t68*t225-2*t31*t240+2*t90*t779-4*t84*t33*t397-2*t250*t225+2*t1*(t1039+4*t1040*t376+t878+t879+t881+t883-t885+t886+t888+t889+t891+t1049)*t3+t14*(t1086+t1118+t1146+t1264)+2*t152*t66*t3+4*t528*t3*t5+2*t5*t393*t3
			Q_DTIME(4,1) = t407+t927+t976+t1277

			! QTTT(2)
			t1 = Q(2)
			t2 = Qxy(2)
			t3 = Q(3)
			t4 = t2*t3
			t5 = Q(1)
			t6 = 1/t5
			t7 = t4*t6
			t8 = Qx(2)
			t9 = Qy(3)
			t10 = t8*t9
			t11 = t10*t6
			t12 = t8*t3
			t13 = t5**2
			t14 = 1/t13
			t15 = Qy(1)
			t16 = t14*t15
			t17 = t12*t16
			t18 = Qy(2)
			t19 = Qx(3)
			t20 = t18*t19
			t21 = t20*t6
			t22 = Qxy(3)
			t23 = t1*t22
			t24 = t23*t6
			t25 = t1*t19
			t26 = t25*t16
			t27 = t18*t3
			t28 = Qx(1)
			t29 = t14*t28
			t30 = t27*t29
			t31 = t1*t9
			t32 = t31*t29
			t33 = t1*t3
			t35 = 1/t13/t5
			t36 = t35*t15
			t37 = t36*t28
			t38 = t33*t37
			t39 = 2*t38
			t40 = Qxy(1)
			t41 = t14*t40
			t42 = t33*t41
			t43 = t9**2
			t45 = 2*t43*t6
			t46 = t3*t14
			t47 = t9*t15
			t49 = 4*t46*t47
			t50 = t3*t6
			t51 = Qyy(3)
			t53 = 2*t50*t51
			t54 = t3**2
			t55 = t54*t35
			t56 = t15**2
			t58 = 2*t55*t56
			t59 = t54*t14
			t60 = Qyy(1)
			t61 = t59*t60
			t62 = gm-1
			t63 = Qyy(4)
			t64 = t18**2
			t65 = Qyy(2)
			t68 = t64+t1*t65+t43+t3*t51
			t73 = t1*t18+t3*t9
			t74 = 2*t73*t14
			t76 = t1**2
			t77 = t76+t54
			t78 = t77*t35
			t80 = t77*t14
			t84 = t62*(t63-t68*t6+t74*t15-t78*t56+t80*t60/2)
			t85 = -t7-t11+t17-t21-t24+t26+t30+t32-t39+t42-t45+t49-t53-t58+t61-t84
			t86 = t1*t85
			t87 = -t8-t9
			t88 = t14*t87
			t91 = t76*t35
			t92 = t28**2
			t94 = 2*t91*t92
			t105 = t94-2*t17-2*t26-2*t42+4*t38+2*t11+2*t24+2*t21-2*t30+2*t7-2*t32
			t106 = t76*t14
			t107 = Qxx(1)
			t108 = t106*t107
			t109 = t1*t6
			t110 = Qxx(2)
			t112 = 2*t109*t110
			t113 = t8**2
			t115 = 2*t113*t6
			t116 = Qxx(4)
			t118 = t19**2
			t119 = Qxx(3)
			t121 = t113+t1*t110+t118+t3*t119
			t126 = t1*t8+t3*t19
			t127 = 2*t126*t14
			t133 = t62*(t116-t121*t6+t127*t28-t78*t92+t80*t107/2)
			t134 = t1*t14
			t135 = t8*t28
			t137 = 4*t134*t135
			t138 = -t108+t112+t115+t133-t137-t61+t45+t53+t58-t49+t84
			t139 = t105+t138
			t140 = t14*t139
			t145 = t28*t139
			t154 = Qy(4)
			t160 = t62*(t154-t73*t6+t80*t15/2)
			t161 = -t12*t6-t25*t6+t33*t29-2*t50*t9+t59*t15-t160
			t162 = t1*t161
			t163 = -t2-t51
			t164 = t14*t163
			t167 = t13**2
			t168 = 1/t167
			t169 = t76*t168
			t170 = t87**2
			t171 = t28*t170
			t174 = -t110-t22
			t175 = t174*t87
			t178 = t35*t170
			t181 = t1*t35
			t188 = Qx(4)
			t194 = t62*(t188-t126*t6+t80*t28/2)
			t198 = -2*t109*t8+t106*t28-t194-t27*t6-t31*t6+t33*t16
			t202 = t18*t6
			t205 = t8*t15
			t210 = t28*t18
			t213 = t28*t15
			t217 = Qxy(4)
			t222 = t8*t18+t1*t2+t19*t9+t3*t22
			t233 = t62*(t217-t222*t6+t74*t28/2+t127*t15/2-t78*t213+t80*t40/2)
			t234 = t65*t3
			t236 = t18*t9
			t241 = t1*t51
			t245 = t35*t56
			t248 = t14*t60
			t250 = -2*t202*t8+2*t134*t205-2*t109*t2+2*t134*t210-2*t91*t213+t106*t40-t233-t234*t6-2*t236*t6+2*t27*t16-t241*t6+2*t31*t16-2*t33*t245+t33*t248
			t251 = t250*t3
			t254 = t18*t161
			t257 = -t115+t137-t112-t94+t108-t133-t7-t21+t30-t11-t24+t32+t17+t26-t39+t42
			t261 = t198*t6
			t264 = t8*t87
			t269 = t28*t198
			t272 = t28*t87
			t276 = t110*t6
			t277 = Q(4)
			t282 = t277+t62*(t277-t77*t6/2)
			t283 = t276*t282
			t284 = t8*t14
			t285 = t282*t28
			t287 = 2*t284*t285
			t288 = t8*t6
			t289 = t188+t194
			t291 = 2*t288*t289
			t292 = t282*t92
			t294 = 2*t181*t292
			t295 = t289*t28
			t297 = 2*t134*t295
			t298 = t282*t107
			t299 = t134*t298
			t300 = t116+t133
			t301 = t109*t300
			t302 = t22*t6
			t303 = t302*t282
			t304 = t9*t14
			t305 = t304*t285
			t306 = t9*t6
			t307 = t306*t289
			t308 = t19*t14
			t309 = t282*t15
			t310 = t308*t309
			t311 = -t283+t287-t291-t294+t297+t299-t301-t303+t305-t307+t310
			t312 = t3*t35
			t313 = t309*t28
			t315 = 2*t312*t313
			t316 = t289*t15
			t317 = t46*t316
			t318 = t282*t40
			t319 = t46*t318
			t320 = t19*t6
			t321 = t154+t160
			t322 = t320*t321
			t323 = t321*t28
			t324 = t46*t323
			t325 = t217+t233
			t326 = t50*t325
			t330 = t110*t3
			t332 = t8*t19
			t337 = t1*t119
			t341 = t35*t92
			t344 = t14*t107
			t348 = t9*t28
			t353 = t15*t19
			t359 = -t330*t6-2*t332*t6+2*t12*t29-t337*t6+2*t25*t29-2*t33*t341+t33*t344-2*t320*t9+2*t46*t348-2*t50*t22+2*t46*t353-2*t55*t213+t59*t40-t233
			t361 = t198*t8+t1*t257+t161*t19+t3*t359
			t368 = t1*t198+t3*t161
			t369 = 2*t368*t14
			t375 = -t315+t317+t319-t322+t324-t326-t361*t6+t127*t87/2+t369*t28/2-t78*t272+t80*t174/2
			t377 = t62*(t311+t375)
			t381 = t198*t9
			t385 = t198*t3
			t388 = t36*t87
			t392 = -2*t261*t8+2*t134*t264-2*t109*t257+2*t134*t269-2*t91*t272+t106*t174-t377-t251*t6-t254*t6+t27*t88-t381*t6-t86*t6+t31*t88+t385*t16+t162*t16-2*t33*t388+t33*t164
			t404 = Qxyy(1)
			t405 = t59*t404
			t407 = t18*t119*t6
			t409 = t113*t14
			t411 = 6*t409*t28
			t413 = t8*t22*t6
			t416 = 2*t320*t51
			t418 = 4*t302*t9
			t419 = Qxxx(1)
			t420 = t106*t419
			t421 = t43*t14
			t423 = 2*t421*t28
			t425 = t110*t9*t6
			t427 = t10*t29
			t429 = t12*t41
			t431 = t332*t16
			t433 = -t405+2*t407-t411+4*t413+t416+t418-t420-t423+2*t425-4*t427-4*t429-4*t431
			t434 = t12*t37
			t436 = t35*t40
			t438 = t33*t436*t28
			t441 = t33*t36*t107
			t443 = t168*t15
			t445 = t33*t443*t92
			t447 = t25*t37
			t449 = Qxxy(1)
			t451 = t33*t14*t449
			t455 = 4*t46*t22*t15
			t456 = t15*t40
			t458 = 4*t55*t456
			t461 = 4*t312*t56*t19
			t462 = t337*t16
			t464 = t31*t344
			t466 = t31*t341
			t468 = t25*t41
			t470 = 8*t434+8*t438+4*t441-12*t445+8*t447-2*t451-t455+t458+t461-2*t462-2*t464+4*t466-4*t468
			t472 = t27*t344
			t474 = t20*t29
			t476 = t4*t29
			t478 = t330*t16
			t480 = t27*t341
			t482 = t23*t29
			t484 = Qxxx(2)
			t486 = 2*t109*t484
			t489 = 8*t312*t348*t15
			t490 = Qxyy(4)
			t495 = Qxyy(2)
			t502 = Qxyy(3)
			t508 = 2*t222*t14
			t510 = 2*t68*t14
			t513 = 2*t73*t35
			t517 = 2*t126*t35
			t521 = t77*t168
			t522 = t56*t28
			t525 = t60*t28
			t531 = t490-(4*t2*t18+2*t8*t65+2*t1*t495+4*t22*t9+2*t19*t51+2*t3*t502)*t6/2+t508*t15+t510*t28/2-2*t513*t213+t74*t40-t517*t56+t127*t60/2+3*t521*t522-t78*t525-2*t78*t456+t80*t404/2
			t532 = t62*t531
			t533 = t54*t168
			t535 = 6*t533*t522
			t538 = 2*t46*t60*t19
			t541 = 4*t46*t9*t40
			t543 = 4*t308*t47
			t544 = -2*t472-4*t474-4*t476-2*t478+4*t480-4*t482+t486+t489+t532-t535-t538-t541-t543
			t547 = 2*t46*t51*t28
			t549 = 2*t55*t525
			t550 = Qxxy(3)
			t552 = t1*t550*t6
			t556 = 6*t134*t110*t28
			t559 = 12*t181*t8*t92
			t562 = 6*t134*t8*t107
			t563 = t28*t107
			t565 = 6*t91*t563
			t566 = Qxxx(4)
			t573 = Qxxx(3)
			t579 = 2*t121*t14
			t586 = t92*t28
			t594 = t62*(t566-(6*t8*t110+2*t1*t484+6*t19*t119+2*t3*t573)*t6/2+3.E0/2.E0*t579*t28-3*t517*t92+3.E0/2.E0*t127*t107+3*t521*t586-3*t78*t563+t80*t419/2)
			t596 = 6*t288*t110
			t598 = 6*t169*t586
			t600 = 2*t50*t502
			t602 = t2*t19*t6
			t604 = Qxxy(2)
			t606 = t604*t3*t6
			t608 = -t547+t549+2*t552-t556+t559-t562+t565+t594+t596-t598+t600+4*t602+2*t606
			t610 = t433+t470+t544+t608
			t634 = t18*t14
			t639 = 2*t86*t16+2*t134*t257*t15-2*t385*t245+t385*t248+2*t134*t40*t198-4*t181*t264*t15-4*t181*t269*t15+2*t251*t16+2*t134*t2*t87+2*t634*t264+2*t236*t88
			t642 = t40*t87
			t646 = t35*t60
			t652 = t272*t15
			t668 = 2*t31*t164-2*t91*t642+t241*t88-2*t33*t646*t87-4*t31*t388+6*t169*t652-4*t181*t272*t18-4*t27*t388-4*t33*t36*t163+2*t254*t16+2*t27*t164+t234*t88
			t670 = Qyyy(3)
			t671 = -t495-t670
			t677 = t198*t14
			t680 = t28*t163
			t683 = t174*t15
			t703 = Qyyy(2)
			t706 = t65*t6
			t710 = t56*t15
			t732 = -4*t202*t2-2*t109*t495-t703*t3*t6-2*t706*t8+t106*t404-t532+6*t33*t168*t710-6*t27*t245+3*t234*t16+3*t27*t248+4*t634*t205+6*t236*t16+2*t64*t14*t28+4*t134*t2*t15-2*t91*t525
			t755 = Qyyy(1)
			t772 = 2*t134*t28*t65+2*t134*t8*t60+6*t169*t522+3*t241*t16-6*t31*t245+4*t134*t40*t18+3*t31*t248-4*t181*t8*t56-4*t91*t456+t33*t14*t755-6*t33*t36*t60-8*t181*t210*t15-t1*t670*t6-3*t18*t51*t6-3*t65*t9*t6
			t773 = t732+t772
			t776 = t33*t14*t671+t162*t248-2*t162*t245+2*t677*t205-2*t91*t680-2*t91*t683+2*t134*t8*t163+2*t134*t174*t18+2*t634*t269+2*t381*t16+2*t134*t28*t250-t773*t3*t6
			t780 = 2*t50*t670
			t782 = t495*t3*t6
			t784 = 6*t421*t15
			t786 = t2*t9*t6
			t787 = 2*t786
			t789 = t1*t502*t6
			t791 = t8*t51*t6
			t792 = t27*t41
			t793 = 2*t792
			t794 = t12*t245
			t795 = 2*t794
			t796 = t4*t16
			t797 = 2*t796
			t798 = t12*t248
			t800 = t33*t14*t404
			t801 = t234*t29
			t802 = t25*t248
			t803 = t241*t29
			t804 = t23*t16
			t805 = 2*t804
			t806 = t25*t245
			t807 = 2*t806
			t808 = t236*t29
			t809 = 2*t808
			t810 = -t780-t782+t784-t787-t789-t791+t793-t795+t797+t798+t800+t801+t802+t803+t805-t807+t809
			t811 = t10*t16
			t812 = 2*t811
			t813 = t20*t16
			t814 = 2*t813
			t815 = t31*t41
			t816 = 2*t815
			t817 = t27*t37
			t818 = 4*t817
			t819 = t168*t56
			t821 = t33*t819*t28
			t822 = 6*t821
			t823 = t31*t37
			t824 = 4*t823
			t826 = t33*t646*t28
			t827 = 2*t826
			t829 = t33*t36*t40
			t830 = 4*t829
			t833 = 6*t46*t9*t60
			t836 = 12*t312*t9*t56
			t839 = 6*t46*t51*t15
			t840 = t15*t60
			t842 = 6*t55*t840
			t844 = t65*t19*t6
			t845 = t59*t755
			t847 = t18*t22*t6
			t848 = 2*t847
			t849 = Qyyy(4)
			t874 = t62*(t849-(6*t18*t65+2*t1*t703+6*t9*t51+2*t3*t670)*t6/2+3.E0/2.E0*t510*t15-3*t513*t56+3.E0/2.E0*t74*t60+3*t521*t710-3*t78*t840+t80*t755/2)
			t876 = 6*t533*t710
			t878 = 6*t306*t51
			t879 = t812+t814+t816-t818+t822-t824-t827-t830+t833-t836+t839-t842-t844+t845-t848-t874+t876-t878
			t880 = t810+t879
			t889 = 2*t109*t604
			t891 = 2*t202*t110
			t892 = t106*t449
			t893 = t92*t15
			t895 = 6*t169*t893
			t896 = t107*t15
			t898 = 2*t91*t896
			t901 = 2*t134*t110*t15
			t902 = -t782-t889-t787-t789-t791+t793-t795+t797+t798+t800+t801-t891+t892+t802+t803+t895-t898+t901+t805-t807
			t904 = 4*t634*t135
			t907 = 8*t181*t135*t15
			t910 = 2*t134*t107*t18
			t912 = Qxxy(4)
			t939 = t40*t28
			t945 = t912-(2*t110*t18+4*t8*t2+2*t1*t604+2*t119*t9+4*t19*t22+2*t3*t550)*t6/2+t508*t28-t513*t92+t74*t107/2+t579*t15/2-2*t517*t213+t127*t40+3*t521*t893-2*t78*t939-t78*t896+t80*t449/2
			t946 = t62*t945
			t948 = 4*t91*t939
			t951 = 4*t134*t8*t40
			t954 = 4*t134*t2*t28
			t957 = 4*t181*t92*t18
			t959 = 2*t409*t15
			t961 = 4*t288*t2
			t962 = -t827-t830-t946-t948+t951+t954-t957-t844+t959-t848-t961
			t964 = t902+t904+t809+t812+t814+t816-t818+t822-t907+t910-t824+t962
			t980 = -t604-t502
			t982 = t51*t6
			t983 = t982*t289
			t988 = t912+t946
			t989 = t109*t988
			t990 = 2*t361*t14
			t993 = t490+t532
			t994 = t50*t993
			t999 = t198*t18+t1*t250+t161*t9+t3*t85
			t1000 = 2*t999*t14
			t1004 = 2*t306*t325
			t1006 = t604*t6*t282
			t1009 = t282*t60
			t1010 = t1009*t28
			t1012 = 2*t312*t1010
			t1013 = t202*t300
			t1015 = 2*t288*t325
			t1016 = t2*t6
			t1018 = 2*t1016*t289
			t1019 = t63+t84
			t1020 = t320*t1019
			t1022 = 2*t302*t321
			t1023 = -t983+t74*t174/2+t508*t87/2-t989+t990*t15/2-t994+t1000*t28/2-t1004-t1006+t80*t980/2-t1012-t1013-t1015-t1018-t1020-t1022
			t1026 = t1019*t28
			t1027 = t46*t1026
			t1029 = 2*t304*t316
			t1031 = 2*t634*t295
			t1032 = t300*t15
			t1033 = t134*t1032
			t1035 = 2*t284*t316
			t1039 = t15*t87
			t1042 = t325*t28
			t1044 = 2*t134*t1042
			t1045 = t289*t40
			t1047 = 2*t134*t1045
			t1049 = 2*t304*t323
			t1050 = t325*t15
			t1052 = 2*t46*t1050
			t1053 = t289*t60
			t1054 = t46*t1053
			t1055 = t369*t40/2+t1027+t1029+t1031+t1033+t1035-t78*t680-t78*t642-t513*t272-t517*t1039-t78*t683+t1044+t1047+t1049+t1052+t1054
			t1057 = t321*t92
			t1059 = 2*t181*t1057
			t1060 = t321*t15
			t1062 = 2*t308*t1060
			t1063 = t295*t15
			t1065 = 4*t181*t1063
			t1066 = t1060*t28
			t1068 = 4*t312*t1066
			t1069 = t321*t40
			t1071 = 2*t46*t1069
			t1074 = t285*t40
			t1076 = 4*t181*t1074
			t1077 = t9*t35
			t1079 = 4*t1077*t313
			t1080 = t51*t14
			t1081 = t1080*t285
			t1082 = t22*t14
			t1084 = 2*t1082*t309
			t1085 = t19*t35
			t1086 = t282*t56
			t1088 = 2*t1085*t1086
			t1090 = 2*t304*t318
			t1091 = t18*t35
			t1093 = 2*t1091*t292
			t1094 = t634*t298
			t1095 = t110*t14
			t1096 = t1095*t309
			t1097 = t2*t14
			t1099 = 2*t1097*t285
			t1100 = -t1059+t1062-t1065-t1068+t1071+3*t521*t652-t1076-t1079+t1081+t1084-t1088+t1090-t1093+t1094+t1096+t1099
			t1101 = t321*t107
			t1102 = t134*t1101
			t1104 = 2*t284*t323
			t1105 = t289*t56
			t1107 = 2*t312*t1105
			t1115 = 2*t413
			t1116 = 2*t427
			t1117 = 2*t429
			t1118 = 2*t431
			t1119 = 4*t434
			t1120 = 4*t438
			t1121 = 2*t441
			t1122 = 6*t445
			t1123 = 4*t447
			t1124 = t405-t407-t1115-t416-t418+t423-t425+t1116+t1117+t1118-t1119-t1120-t1121+t1122-t1123+t451+t455-t458-t461+t462
			t1125 = 2*t466
			t1126 = 2*t468
			t1127 = 2*t474
			t1128 = 2*t476
			t1129 = 2*t480
			t1130 = 2*t482
			t1132 = 2*t602
			t1133 = -t532+t535+t538+t541+t543+t547-t549-t552-t600-t1132-t606
			t1135 = t1124+t464-t1125+t1126+t472+t1127+t1128+t478-t1129+t1130-t489+t1133
			t1140 = 2*t368*t35
			t1142 = t298*t15
			t1144 = 2*t181*t1142
			t1145 = t309*t40
			t1147 = 4*t312*t1145
			t1148 = t8*t35
			t1150 = 4*t1148*t313
			t1151 = t3*t168
			t1152 = t1086*t28
			t1154 = 6*t1151*t1152
			t1155 = t1*t168
			t1156 = t292*t15
			t1158 = 6*t1155*t1156
			t1159 = t282*t404
			t1160 = t46*t1159
			t1161 = t282*t449
			t1162 = t134*t1161
			t1163 = t308*t1009
			t1165 = 2*t284*t318
			t1166 = t276*t321
			t1170 = t502*t6*t282
			t1171 = t1102+t1104-t1107-(t257*t18+t198*t2+t8*t250+t1*t964+t359*t9+t161*t22+t19*t85+t3*t1135)*t6-t1140*t213-t1144-t1147-t1150+t1154+t1158+t1160+t1162+t1163+t1165-t1166+t127*t163/2-t1170
			t1174 = t62*(t1023+t1055+t1100+t1171)
			t1175 = -t198*t51*t6-t1*t880*t6-2*t202*t257-2*t18*t85*t6-2*t109*t964-2*t250*t6*t8-t65*t161*t6-2*t261*t2+6*t33*t819*t87-2*t250*t9*t6+t106*t980-t1174
			t1182 = 2*t86*t88+t27*t140+2*t134*t8*t139-2*t91*t145+2*t162*t164+6*t169*t171-4*t91*t175-2*t31*t178-4*t181*t8*t170+4*t134*t174*t198+2*t251*t88+2*t254*t88+4*t134*t257*t87-2*t392*t6*t8-4*t162*t388-2*t250*t161*t6-2*t33*t36*t139+t106*t610-(t639+t668+t776+t1175)*t3*t6-t392*t9*t6
			t1193 = t35*t163
			t1204 = t257*t3
			t1206 = t8*t161
			t1209 = t198*t19
			t1211 = t1*t359
			t1216 = t35*t28
			t1217 = t1216*t87
			t1220 = t14*t174
			t1222 = t161*t6
			t1225 = t9*t87
			t1230 = t15*t161
			t1236 = t1016*t282
			t1237 = t284*t309
			t1238 = t288*t321
			t1239 = t634*t285
			t1241 = 2*t181*t313
			t1242 = t134*t323
			t1243 = t134*t318
			t1244 = t202*t289
			t1245 = t134*t316
			t1246 = t109*t325
			t1247 = t982*t282
			t1248 = -t1236+t1237-t1238+t1239-t1241+t1242+t1243-t1244+t1245-t1246-t1247
			t1250 = 2*t304*t309
			t1252 = 2*t306*t321
			t1254 = 2*t312*t1086
			t1256 = 2*t46*t1060
			t1257 = t46*t1009
			t1258 = t50*t1019
			t1268 = t1250-t1252-t1254+t1256+t1257-t1258-t999*t6+t74*t87/2+t369*t15/2-t78*t1039+t80*t163/2
			t1270 = t62*(t1248+t1268)
			t1271 = -t1204*t6-t1206*t6+t12*t88-t1209*t6-t1211*t6+t25*t88+t385*t29+t162*t29-2*t33*t1217+t33*t1220-2*t1222*t9+2*t46*t1225-2*t50*t85+2*t46*t1230-2*t55*t1039+t59*t163-t1270
			t1274 = t198**2
			t1284 = t257*t6
			t1287 = -t484-t550
			t1289 = -t407+t411-t1115+t420-t425+t1116+t1117+t1118-t1119-t1120-t1121+t1122-t1123+t451+t462+t464-t1125
			t1290 = t1126+t472+t1127+t1128+t478-t1129+t1130-t486-t552+t556-t559+t562-t565-t594-t596+t598-t1132-t606
			t1291 = t1289+t1290
			t1295 = t8*t85*t6
			t1297 = t2*t161*t6
			t1299 = t1*t1135*t6
			t1303 = t257*t9*t6
			t1305 = t18*t359*t6
			t1306 = t31*t1220
			t1307 = t25*t164
			t1309 = t33*t14*t980
			t1310 = t12*t164
			t1311 = -4*t1284*t8+t106*t1287-2*t109*t1291-t1295-t1297-t1299-2*t261*t110-t1303-t1305+t1306+t1307+t1309+t1310
			t1312 = t4*t88
			t1313 = t27*t1220
			t1314 = t1211*t16
			t1315 = t86*t29
			t1316 = t1204*t16
			t1317 = t162*t41
			t1318 = t254*t29
			t1319 = t1206*t16
			t1320 = t251*t29
			t1321 = t1209*t16
			t1322 = t381*t29
			t1325 = 2*t33*t436*t87
			t1328 = 2*t33*t1193*t28
			t1329 = t1312+t1313+t1314+t1315+t1316+t1317+t1318+t1319+t1320+t1321+t1322-t1325-t1328
			t1333 = 6*t33*t168*t652
			t1336 = 2*t33*t36*t174
			t1338 = 2*t385*t37
			t1340 = 2*t12*t388
			t1342 = 2*t27*t1217
			t1344 = 2*t162*t37
			t1346 = 2*t31*t1217
			t1348 = 2*t25*t388
			t1349 = t20*t88
			t1350 = t385*t41
			t1351 = t10*t88
			t1355 = t964*t3*t6
			t1356 = t1333-t1336-t1338-t1340-t1342-t1344-t1346-t1348+t1349+t1350+t1351+2*t409*t87-t1355
			t1366 = t28*t174
			t1374 = t92*t87
			t1377 = t107*t87
			t1386 = t306*t300
			t1390 = t484*t6*t282
			t1392 = 3*t276*t289
			t1394 = t119*t6
			t1395 = t1394*t321
			t1396 = t50*t988
			t1398 = t109*(t566+t594)
			t1400 = 3*t288*t300
			t1404 = 2*t320*t325
			t1406 = -t1386+t80*t1287/2-t1390-t1392-t1140*t92-t1395-t1396-t1398-t1400+t369*t107/2-t1404+t127*t174
			t1408 = 2*t302*t289
			t1411 = 2*t312*t1057
			t1412 = t46*t1101
			t1418 = 2*t46*t1042
			t1420 = 2*t304*t295
			t1423 = 2*t1082*t285
			t1425 = 3*t1095*t285
			t1469 = -t1*t573*t6-2*t1394*t9-3*t110*t19*t6-4*t320*t22-3*t8*t119*t6-t946+2*t118*t14*t15-2*t50*t550+t59*t449-8*t312*t353*t28-6*t33*t1216*t107+2*t46*t15*t119-2*t55*t896+3*t12*t344+3*t330*t29
			t1505 = 4*t46*t22*t28-4*t55*t939+4*t46*t40*t19-4*t312*t9*t92+2*t46*t9*t107-6*t12*t341+6*t533*t893-6*t25*t341+6*t332*t29+4*t308*t348+6*t33*t168*t586+t33*t14*t419+3*t25*t344+3*t337*t29-t484*t3*t6
			t1506 = t1469+t1505
			t1514 = 6*t181*t289*t92
			t1515 = -t1408+t990*t28-t1411+t1412-2*t517*t272+3*t521*t1374+t1418+t1420-t78*t1377+t1423+t1425-(4*t257*t8+2*t198*t110+2*t1*t1291+4*t359*t19+2*t161*t119+2*t3*t1506)*t6/2-t1514
			t1519 = 3*t134*t289*t107
			t1521 = 2*t46*t1045
			t1523 = 6*t284*t295
			t1525 = 2*t308*t323
			t1527 = 4*t312*t1063
			t1531 = t550*t6*t282
			t1532 = t46*t1032
			t1534 = 2*t308*t316
			t1536 = 2*t312*t1142
			t1539 = 6*t181*t285*t107
			t1541 = 4*t312*t1074
			t1542 = t1519+t1521+t1523+t1525-t1527+t579*t87/2-t1531+t1532+t1534-t1536-t1539-t1541
			t1544 = 4*t1085*t313
			t1546 = 6*t1151*t1156
			t1548 = 3*t284*t298
			t1549 = t46*t1161
			t1551 = t134*t282*t419
			t1553 = 2*t308*t318
			t1555 = t119*t14*t309
			t1556 = t304*t298
			t1559 = 6*t1155*t282*t586
			t1561 = 2*t1077*t292
			t1566 = 3*t134*t300*t28
			t1568 = 6*t1148*t292
			t1569 = -t1544+t1546+t1548+t1549+t1551+t1553+t1555+t1556+t1559-t1561-2*t78*t1366+t1566-t1568
			t1572 = t62*(t1406+t1515+t1542+t1569)
			t1574 = t198*t22*t6
			t1575 = t23*t88
			t1577 = t250*t19*t6
			t1578 = -4*t181*t92*t198+2*t134*t107*t198-8*t181*t264*t28-4*t91*t1366+4*t677*t135+4*t134*t257*t28+6*t169*t1374-2*t91*t1377+2*t134*t110*t87+4*t134*t8*t174-t1572-t1574+t1575-t1577
			t1580 = t1311+t1329+t1356+t1578
			t1585 = t85*t6
			t1590 = -t1295-t1297+2*t421*t87-t1299-t1303-t1305-4*t1585*t9-2*t1222*t51+t1306+t1307+t1309+t1310+t1312
			t1591 = t1313+t1314+t1315+t1316+t1317+t1318+t1319+t1320+t1321+t1322-t1325-t1328+t1333
			t1599 = t15*t163
			t1602 = t56*t87
			t1605 = -t1336-t1338-t1340-t1342-t1344-t1346-t1348+t1349+t1350+2*t46*t51*t87+4*t46*t9*t163-4*t55*t1599+6*t533*t1602
			t1612 = t161*t14
			t1621 = t60*t87
			t1645 = -3*t982*t321-2*t202*t325-t109*t993-t495*t6*t282+t510*t87/2-2*t1016*t321-3*t306*t1019+t74*t163+t1000*t15-t670*t6*t282+t369*t60/2-t50*(t849+t874)
			t1686 = -t288*t1019-(4*t250*t18+2*t198*t65+2*t1*t773+4*t85*t9+2*t161*t51+2*t3*t880)*t6/2+2*t134*t1069+3*t46*t321*t60-6*t312*t321*t56+6*t304*t1060+2*t284*t1060+2*t134*t1050-2*t513*t1039+t134*t1026+3*t46*t1019*t15+3*t521*t1602-2*t78*t1599
			t1711 = -2*t181*t1105+2*t634*t316+2*t634*t323+t134*t1053-t78*t1621+2*t634*t318-6*t1077*t1086+t46*t282*t755+6*t1151*t282*t710+3*t1080*t309+3*t304*t1009-2*t1148*t1086
			t1735 = 2*t1097*t309+t284*t1009+t65*t14*t285-2*t181*t1010-4*t1091*t313+t134*t1159-t1140*t56-4*t181*t1145-4*t181*t1066+6*t1155*t1152-6*t312*t309*t60-t706*t289+t80*t671/2
			t1742 = t1351+2*t46*t60*t161-4*t312*t56*t161+4*t1612*t47-t1355-8*t312*t1225*t15+4*t46*t85*t15-2*t55*t1621-t62*(t1645+t1686+t1711+t1735)-2*t50*t880-t1574+t1575-t1577+t59*t671

			t1750 = t161**2
			t1760 = -t1386-t1390-t1392-t1395-t1396-t1398-t1400-t1404-t1408-t1411+t1412+t1418+t1420+t1423+t1425-t1514+t1519+t1521+t1523+t1525
			t1761 = -t1527-t1531+t1532+t1534-t1536+t1572-t1539-t1541-t1544+t1546+t1548+t1549+t1551+t1553+t1555+t1556+t1559-t1561+t1566-t1568
			t1764 = t282*t87
			t1765 = t1764*t28
			t1773 = -t1236+t1237-t1238+t1239-t1241+t1242+t1243-t1244+t1245-t1246-t1247+t1250-t1252-t1254+t1256+t1257-t1258+t1270
			t1775 = t359*t6
			t1777 = -t983-t989-t994-t1004-t1006-t1012-t1013-t1015-t1018-t1020-t1022+t1027
			t1778 = t1029+t1031+t1033+t1035+t1044+t1047+t1049+t1052+t1054-t1059+t1062-t1065-t1068
			t1780 = t1071-t1076-t1079+t1081+t1084-t1088+t1090-t1093+t1094+t1096+t1099+t1102+t1104
			t1781 = -t1107+t1174-t1144-t1147-t1150+t1154+t1158+t1160+t1162+t1163+t1165-t1166-t1170
			t1816 = t385*t344-2*t1775*t9-2*t50*t1135-2*t320*t85+t59*t980-2*t8*t359*t6-t198*t119*t6-2*t1222*t22-t1*t1506*t6+2*t1211*t29+2*t1209*t29
			t1845 = -2*t385*t341+2*t308*t1225+2*t332*t88+t330*t88+2*t46*t22*t87+2*t46*t9*t174-2*t55*t683+2*t46*t163*t19+2*t12*t1220+2*t46*t15*t359+2*t46*t85*t28-2*t55*t642
			t1873 = -2*t257*t19*t6-2*t162*t341+2*t1612*t348+2*t308*t1230+t337*t88-2*t55*t680+2*t1206*t29+2*t46*t40*t161+t162*t344-4*t12*t1217-4*t312*t1225*t28-4*t312*t1039*t19
			t1902 = 6*t533*t652-4*t312*t1230*t28-4*t33*t1216*t174-t110*t161*t6+2*t25*t1220-2*t33*t35*t107*t87+6*t33*t168*t92*t87-4*t25*t1217+t33*t14*t1287-t1174+2*t1204*t29-t1291*t3*t6
			t1911 = -t283+t287-t291-t294+t297+t299-t301-t303+t305-t307+t310-t315+t317+t319-t322+t324-t326+t377
			t1915 = t288*t282
			t1916 = t134*t285
			t1917 = t109*t289
			t1918 = t306*t282
			t1919 = t46*t309
			t1920 = t50*t321
			t1927 = -t1915+t1916-t1917-t1918+t1919-t1920+t62*(-t1915+t1916-t1917-t1918+t1919-t1920-t368*t6+t80*t87/2)
			t1933 = (t1274+t1*t392+t1750+t3*t1271)*t14*t28+t990*t87+t127*t139/2+t369*t174-t109*(t1760+t1761)-2*t1077*t1765-2*t312*t316*t87-t1291*t6*t282-t320*t1773-t1775*t321-t50*(t1777+t1778+t1780+t1781)-(2*t392*t8+4*t198*t257+2*t1*t1580+2*t1271*t19+4*t161*t359+2*t3*(t1816+t1845+t1873+t1902))*t6/2-t517*t170-2*t288*t1911-t306*t1911-t276*t1927-2*t1085*t309*t87-t1585*t289
			t1946 = t282*t174
			t1951 = t282*t163
			t1955 = t1927*t28
			t1963 = t1927*t15
			t1968 = -t261*t300+t46*t325*t87+t1612*t318-t1222*t325-2*t1284*t289+t134*t300*t87+t1082*t1764-2*t78*t175+2*t284*t1946+t1095*t1764+t304*t1946+t308*t1951+t46*t282*t980+2*t284*t1955+2*t257*t14*t285+t134*t282*t1287+t308*t1963-2*t198*t35*t292
			t1991 = t289*t87
			t2010 = t677*t298+t46*t1773*t28+t304*t1955+6*t1151*t282*t652+t46*t1911*t15+t359*t14*t309-2*t312*t309*t174-4*t181*t295*t87-2*t1140*t272+t46*t289*t163+t304*t1991+2*t284*t1991+2*t134*t289*t174+t134*t1927*t107-2*t181*t1927*t92+t46*t1927*t40+2*t134*t1911*t28+t85*t14*t285
			t2011 = t321*t87
			t2053 = -2*t312*t2011*t28+3*t521*t171+2*t677*t295+t1612*t316+t308*t2011+t1612*t323-t78*t145+t46*t321*t174-2*t312*t318*t87-2*t312*t1951*t28-4*t1148*t1765+6*t1155*t292*t87-2*t161*t35*t313-2*t312*t1963*t28-4*t181*t285*t174-2*t181*t298*t87-t1135*t6*t282-t302*t1927+t80*t610/2
			t2073 = t780+2*t782-t784+t889+4*t786+2*t789+2*t791-4*t792+4*t794-4*t796-2*t798-2*t800
			t2081 = -2*t801+t891-t892-2*t802-2*t803-t895+t898-t901-4*t804+4*t806-t904-4*t808-4*t811
			t2090 = -4*t813-4*t815+8*t817-12*t821+t907-t910+8*t823+4*t826+8*t829+t946+t948-t951-t954
			t2093 = t957-t833+t836-t839+t842+2*t844-t959-t845+4*t847+t874-t876+t961+t878
			t2099 = -2*t198*t85*t6-t18*t1271*t6-2*t109*t1580-t1*(t1590+t1591+t1605+t1742)*t6-4*t261*t257-t62*(t1933+t1968+t2010+t2053)+4*t677*t264+2*t381*t88+2*t198*t161*t16+t33*t14*(t2073+t2081+t2090+t2093)+t31*t140
			Q_DTIME(4,2) = t1182+6*t33*t443*t170-8*t181*t269*t87+t392*t3*t16-2*t27*t178-4*t33*t1193*t87-4*t385*t388+2*t385*t164+2*t134*t28*t392+t1*t1271*t16+2*t1274*t14*t28+t2099


			! QTTT(3)

			t1 = Q(2)
			t2 = Qxx(2)
			t3 = Q(3)
			t4 = t2*t3
			t5 = Q(1)
			t6 = 1/t5
			t8 = Qx(2)
			t9 = Qx(3)
			t10 = t8*t9
			t13 = t8*t3
			t14 = t5**2
			t15 = 1/t14
			t16 = Qx(1)
			t17 = t15*t16
			t20 = Qxx(3)
			t21 = t1*t20
			t23 = t1*t9
			t26 = t1*t3
			t28 = 1/t14/t5
			t29 = t16**2
			t30 = t28*t29
			t33 = Qxx(1)
			t34 = t15*t33
			t36 = t9*t6
			t37 = Qy(3)
			t40 = t3*t15
			t41 = t37*t16
			t44 = t3*t6
			t45 = Qxy(3)
			t48 = Qy(1)
			t49 = t48*t9
			t52 = t3**2
			t53 = t52*t28
			t54 = t48*t16
			t57 = t52*t15
			t58 = Qxy(1)
			t60 = gm-1
			t61 = Qxy(4)
			t62 = Qy(2)
			t64 = Qxy(2)
			t68 = t8*t62+t1*t64+t9*t37+t3*t45
			t73 = t1*t62+t3*t37
			t74 = 2*t73*t15
			t79 = t1*t8+t3*t9
			t80 = 2*t79*t15
			t83 = t1**2
			t84 = t83+t52
			t85 = t84*t28
			t87 = t84*t15
			t91 = t60*(t61-t68*t6+t74*t16/2+t80*t48/2-t85*t54+t87*t58/2)
			t92 = -t4*t6-2*t10*t6+2*t13*t17-t21*t6+2*t23*t17-2*t26*t30+t26*t34-2*t36*t37+2*t40*t41-2*t44*t45+2*t40*t49-2*t53*t54+t57*t58-t91
			t93 = t1*t92
			t94 = -t8-t37
			t95 = t15*t94
			t98 = t8**2
			t100 = 2*t98*t6
			t101 = t1*t15
			t102 = t8*t16
			t104 = 4*t101*t102
			t105 = t1*t6
			t107 = 2*t105*t2
			t108 = t83*t28
			t110 = 2*t108*t29
			t111 = t83*t15
			t112 = t111*t33
			t113 = Qxx(4)
			t115 = t9**2
			t117 = t98+t1*t2+t115+t3*t20
			t125 = t60*(t113-t117*t6+t80*t16-t85*t29+t87*t33/2)
			t126 = t64*t3
			t127 = t126*t6
			t128 = t62*t9
			t129 = t128*t6
			t130 = t62*t3
			t131 = t130*t17
			t132 = t8*t37
			t133 = t132*t6
			t134 = t1*t45
			t135 = t134*t6
			t136 = t1*t37
			t137 = t136*t17
			t138 = t15*t48
			t139 = t13*t138
			t140 = t23*t138
			t141 = t28*t48
			t142 = t141*t16
			t143 = t26*t142
			t144 = 2*t143
			t145 = t15*t58
			t146 = t26*t145
			t147 = -t100+t104-t107-t110+t112-t125-t127-t129+t131-t133-t135+t137+t139+t140-t144+t146
			t148 = t147*t3
			t151 = Qyy(4)
			t152 = t62**2
			t153 = Qyy(2)
			t155 = t37**2
			t156 = Qyy(3)
			t158 = t152+t1*t153+t155+t3*t156
			t162 = t48**2
			t164 = Qyy(1)
			t168 = t60*(t151-t158*t6+t74*t48-t85*t162+t87*t164/2)
			t174 = 2*t53*t162
			t175 = t168-2*t146-2*t140-2*t139-2*t137+t110-t104+t174-t112+t100+t107
			t183 = 2*t155*t6
			t185 = 2*t44*t156
			t186 = t37*t48
			t188 = 4*t40*t186
			t189 = t57*t164
			t190 = t125+4*t143+2*t129+2*t133+2*t135+2*t127-2*t131+t183+t185-t188-t189
			t191 = t175+t190
			t192 = t48*t191
			t195 = -t64-t156
			t202 = Qy(4)
			t208 = t60*(t202-t73*t6+t87*t48/2)
			t209 = -t13*t6-t23*t6+t26*t17-2*t44*t37+t57*t48-t208
			t213 = -t127-t133+t139-t129-t135+t140+t131+t137-t144+t146-t183+t188-t185-t174+t189-t168
			t218 = t8*t209
			t224 = Qx(4)
			t230 = t60*(t224-t79*t6+t87*t16/2)
			t234 = -2*t105*t8+t111*t16-t230-t130*t6-t136*t6+t26*t138
			t235 = t234*t9
			t239 = t234*t3
			t241 = t1*t209
			t243 = t28*t16
			t244 = t243*t94
			t247 = -t2-t45
			t248 = t15*t247
			t250 = t209*t6
			t253 = t37*t94
			t258 = t48*t209
			t261 = t48*t94
			t265 = t64*t6
			t266 = Q(4)
			t271 = t266+t60*(t266-t84*t6/2)
			t272 = t265*t271
			t273 = t8*t15
			t274 = t271*t48
			t275 = t273*t274
			t276 = t8*t6
			t277 = t202+t208
			t278 = t276*t277
			t279 = t62*t15
			t280 = t271*t16
			t281 = t279*t280
			t282 = t1*t28
			t283 = t280*t48
			t285 = 2*t282*t283
			t286 = t277*t16
			t287 = t101*t286
			t288 = t271*t58
			t289 = t101*t288
			t290 = t62*t6
			t291 = t224+t230
			t292 = t290*t291
			t293 = t291*t48
			t294 = t101*t293
			t295 = t61+t91
			t296 = t105*t295
			t297 = t156*t6
			t298 = t297*t271
			t299 = -t272+t275-t278+t281-t285+t287+t289-t292+t294-t296-t298
			t300 = t37*t15
			t302 = 2*t300*t274
			t303 = t37*t6
			t305 = 2*t303*t277
			t306 = t3*t28
			t307 = t271*t162
			t309 = 2*t306*t307
			t310 = t277*t48
			t312 = 2*t40*t310
			t313 = t271*t164
			t314 = t40*t313
			t315 = t151+t168
			t316 = t44*t315
			t320 = t8*t48
			t325 = t16*t62
			t331 = t153*t3
			t333 = t62*t37
			t338 = t1*t156
			t342 = t28*t162
			t345 = t15*t164
			t347 = -2*t290*t8+2*t101*t320-2*t105*t64+2*t101*t325-2*t108*t54+t111*t58-t91-t331*t6-2*t333*t6+2*t130*t138-t338*t6+2*t136*t138-2*t26*t342+t26*t345
			t351 = t234*t62+t1*t347+t209*t37+t3*t213
			t358 = t1*t234+t3*t209
			t359 = 2*t358*t15
			t365 = t302-t305-t309+t312+t314-t316-t351*t6+t74*t94/2+t359*t48/2-t85*t261+t87*t195/2
			t367 = t60*(t299+t365)
			t368 = -t148*t6-t218*t6+t13*t95-t235*t6-t93*t6+t23*t95+t239*t17+t241*t17-2*t26*t244+t26*t248-2*t250*t37+2*t40*t253-2*t44*t213+2*t40*t258-2*t53*t261+t57*t195-t367
			t372 = t94**2
			t373 = t28*t372
			t376 = Qxxx(1)
			t377 = t111*t376
			t378 = t14**2
			t379 = 1/t378
			t380 = t83*t379
			t381 = t29*t16
			t383 = 6*t380*t381
			t384 = t45*t6
			t386 = 4*t384*t37
			t387 = Qxxx(2)
			t389 = 2*t105*t387
			t390 = t98*t15
			t392 = 6*t390*t16
			t393 = Qxyy(1)
			t394 = t57*t393
			t396 = 6*t276*t2
			t397 = Qxyy(4)
			t402 = Qxyy(2)
			t409 = Qxyy(3)
			t415 = 2*t68*t15
			t417 = 2*t158*t15
			t420 = 2*t73*t28
			t424 = 2*t79*t28
			t428 = t84*t379
			t429 = t162*t16
			t432 = t164*t16
			t434 = t48*t58
			t439 = t397-(4*t64*t62+2*t8*t153+2*t1*t402+4*t45*t37+2*t9*t156+2*t3*t409)*t6/2+t415*t48+t417*t16/2-2*t420*t54+t74*t58-t424*t162+t80*t164/2+3*t428*t429-t85*t432-2*t85*t434+t87*t393/2
			t440 = t60*t439
			t443 = t26*t379*t48*t29
			t447 = 8*t306*t41*t48
			t448 = t132*t17
			t450 = t128*t17
			t452 = -t377-t383+t386+t389-t392-t394+t396+t440-12*t443+t447-4*t448-4*t450
			t454 = 2*t36*t156
			t456 = t62*t20*t6
			t458 = t23*t145
			t460 = t136*t30
			t462 = t136*t34
			t464 = t134*t17
			t466 = t21*t138
			t468 = t155*t15
			t470 = 2*t468*t16
			t471 = t13*t145
			t473 = Qxxy(1)
			t475 = t26*t15*t473
			t477 = t130*t34
			t479 = t126*t17
			t481 = t130*t30
			t483 = t454+2*t456-4*t458+4*t460-2*t462-4*t464-2*t466-t470-4*t471-2*t475-2*t477-4*t479+4*t481
			t486 = 4*t53*t434
			t489 = 4*t306*t162*t9
			t490 = t9*t15
			t492 = 4*t490*t186
			t493 = t4*t138
			t497 = 2*t40*t164*t9
			t500 = 2*t40*t156*t16
			t503 = 4*t40*t37*t58
			t506 = 4*t40*t45*t48
			t507 = t52*t379
			t509 = 6*t507*t429
			t511 = 2*t53*t432
			t512 = t28*t58
			t514 = t26*t512*t16
			t516 = t13*t142
			t519 = t26*t141*t33
			t521 = t486+t489-t492-2*t493-t497-t500-t503-t506-t509+t511+8*t514+8*t516+4*t519
			t522 = t23*t142
			t524 = t10*t138
			t526 = Qxxx(4)
			t533 = Qxxx(3)
			t539 = 2*t117*t15
			t548 = t16*t33
			t554 = t60*(t526-(6*t8*t2+2*t1*t387+6*t9*t20+2*t3*t533)*t6/2+3.E0/2.E0*t539*t16-3*t424*t29+3.E0/2.E0*t80*t33+3*t428*t381-3*t85*t548+t87*t376/2)
			t557 = 12*t282*t8*t29
			t560 = 6*t101*t2*t16
			t563 = 6*t101*t8*t33
			t565 = 6*t108*t548
			t566 = Qxxy(2)
			t568 = t566*t3*t6
			t571 = t64*t9*t6
			t574 = 2*t44*t409
			t576 = t8*t45*t6
			t579 = t2*t37*t6
			t581 = Qxxy(3)
			t583 = t1*t581*t6
			t585 = 8*t522-4*t524+t554+t557-t560-t563+t565+2*t568+4*t571+t574+4*t576+2*t579+2*t583
			t591 = t1*t409*t6
			t593 = t111*t473
			t596 = 6*t40*t37*t164
			t599 = 12*t306*t37*t162
			t602 = 6*t40*t156*t48
			t603 = t48*t164
			t605 = 6*t53*t603
			t607 = 2*t290*t2
			t608 = t162*t48
			t610 = 6*t507*t608
			t612 = 6*t303*t156
			t613 = Qyyy(1)
			t614 = t57*t613
			t616 = t8*t156*t6
			t618 = Qyyy(3)
			t620 = 2*t44*t618
			t621 = 2*t591-t593-t596+t599-t602+t605+t607-t610+t612-t614+2*t616+t620
			t622 = t136*t145
			t624 = t23*t342
			t626 = t13*t342
			t629 = 4*t279*t102
			t630 = t333*t17
			t632 = t128*t138
			t636 = 2*t101*t2*t48
			t637 = t33*t48
			t639 = 2*t108*t637
			t640 = t23*t345
			t644 = 4*t101*t8*t58
			t645 = t16*t58
			t647 = 4*t108*t645
			t650 = 4*t101*t64*t16
			t653 = 2*t101*t33*t62
			t654 = -4*t622+4*t624+4*t626-t629-4*t630-4*t632-t636+t639-2*t640-t644+t647-t650-t653
			t656 = t331*t17
			t659 = t26*t15*t393
			t661 = t13*t345
			t663 = t130*t145
			t665 = t136*t142
			t667 = Qyyy(4)
			t670 = Qyyy(2)
			t693 = t60*(t667-(6*t62*t153+2*t1*t670+6*t37*t156+2*t3*t618)*t6/2+3.E0/2.E0*t417*t48-3*t420*t162+3.E0/2.E0*t74*t164+3*t428*t608-3*t85*t603+t87*t613/2)
			t696 = 8*t282*t102*t48
			t697 = t130*t142
			t699 = t379*t162
			t701 = t26*t699*t16
			t703 = t28*t164
			t705 = t26*t703*t16
			t709 = 4*t282*t29*t62
			t711 = t26*t141*t58
			t713 = t132*t138
			t715 = -2*t656-2*t659-2*t661-4*t663+8*t665+t693+t696+8*t697-12*t701+4*t705+t709+8*t711-4*t713
			t716 = t29*t48
			t718 = 6*t380*t716
			t719 = t134*t138
			t721 = t338*t17
			t723 = t126*t138
			t725 = Qxxy(4)
			t757 = t725-(2*t2*t62+4*t8*t64+2*t1*t566+2*t20*t37+4*t9*t45+2*t3*t581)*t6/2+t415*t16-t420*t29+t74*t33/2+t539*t48/2-2*t424*t54+t80*t58+3*t428*t716-2*t85*t645-t85*t637+t87*t473/2
			t758 = t60*t757
			t760 = t62*t45*t6
			t763 = 4*t276*t64
			t765 = 6*t468*t48
			t767 = 2*t390*t48
			t769 = t402*t3*t6
			t772 = t153*t9*t6
			t775 = 2*t105*t566
			t777 = t64*t37*t6
			t779 = -t718-4*t719-2*t721-4*t723+t758+4*t760+t763-t765-t767+2*t769+2*t772+t775+4*t777
			t781 = t621+t654+t715+t779
			t791 = t209**2
			t798 = t15*t191
			t803 = 6*t443
			t804 = 2*t448
			t805 = 2*t450
			t806 = 2*t458
			t807 = 2*t460
			t808 = 2*t464
			t809 = 2*t471
			t810 = t377+t383-t389+t392-t396+t803+t804+t805-t456+t806-t807+t462+t808+t466+t809+t475+t477
			t811 = 2*t479
			t812 = 2*t481
			t813 = 4*t514
			t814 = 4*t516
			t815 = 2*t519
			t816 = 4*t522
			t817 = 2*t524
			t818 = 2*t571
			t819 = 2*t576
			t820 = t811-t812+t493-t813-t814-t815-t816+t817-t554-t557+t560+t563-t565-t568-t818-t819-t579-t583
			t821 = t810+t820
			t825 = t8*t213*t6
			t828 = -t387-t581
			t831 = t64*t209*t6
			t832 = t148*t138
			t834 = t147*t37*t6
			t835 = -t386+t394-t440+t803-t447+t804+t805-t454-t456+t806-t807+t462+t808+t466+t470+t809+t475+t477+t811-t812
			t837 = -t813-t814-t815-t816+t817-t568-t818-t574-t819-t579-t583
			t839 = t835-t486-t489+t492+t493+t497+t500+t503+t506+t509-t511+t837
			t841 = t1*t839*t6
			t843 = t347*t9*t6
			t844 = t8*t94
			t849 = 2*t239*t142
			t850 = t141*t94
			t852 = 2*t13*t850
			t854 = 2*t130*t244
			t855 = -2*t105*t821-t825+2*t390*t94+t111*t828-t831+t832-t834-t841-t843-8*t282*t844*t16-t849-t852-t854
			t858 = 2*t26*t141*t247
			t860 = t261*t16
			t862 = 6*t26*t379*t860
			t863 = t218*t138
			t864 = -t566-t409
			t866 = t26*t15*t864
			t867 = t132*t95
			t868 = t128*t95
			t869 = t93*t138
			t870 = t241*t145
			t871 = t15*t195
			t872 = t13*t871
			t873 = t347*t3
			t874 = t873*t17
			t875 = t234*t37
			t876 = t875*t17
			t877 = t126*t95
			t878 = t130*t248
			t879 = -t858+t862+t863+t866+t867+t868+t869+t870+t872+t874+t876+t877+t878
			t881 = t1*t213
			t882 = t881*t17
			t884 = 2*t23*t850
			t887 = 2*t26*t512*t94
			t891 = t16*t247
			t894 = t29*t94
			t897 = t33*t94
			t900 = t234*t15
			t903 = t134*t95
			t904 = t136*t248
			t912 = 2*t136*t244
			t913 = t882-t884-t887-4*t282*t29*t234-4*t108*t891+6*t380*t894-2*t108*t897+4*t900*t102+t903+t904+2*t101*t33*t234+4*t101*t147*t16-t912
			t917 = 2*t26*t28*t195*t16
			t918 = t62*t209
			t919 = t918*t17
			t920 = t23*t871
			t922 = 2*t241*t142
			t923 = t234*t6
			t935 = t234*t8+t1*t147+t209*t9+t3*t92
			t936 = 2*t935*t15
			t940 = t113+t125
			t943 = t725+t758
			t945 = t20*t6
			t949 = 2*t358*t28
			t996 = -4*t36*t45-t387*t3*t6-3*t2*t9*t6-2*t945*t37-3*t8*t20*t6+t57*t473-t758+2*t115*t15*t48-2*t44*t581-t1*t533*t6+2*t40*t48*t20+6*t507*t716-6*t13*t30+4*t40*t58*t9+2*t40*t37*t33
			t1032 = -4*t306*t37*t29-8*t306*t49*t16-6*t26*t243*t33+3*t4*t17+3*t13*t34-2*t53*t637+3*t21*t17+3*t23*t34-6*t23*t30+6*t10*t17+4*t490*t41+t26*t15*t376+6*t26*t379*t381+4*t40*t45*t16-4*t53*t645
			t1033 = t996+t1032
			t1039 = t80*t247-t105*(t526+t554)+t539*t94/2+t936*t16-t581*t6*t271-3*t276*t940-t44*t943-t945*t277+t359*t33/2-t949*t29-2*t36*t295-(4*t147*t8+2*t234*t2+2*t1*t821+4*t92*t9+2*t209*t20+2*t3*t1033)*t6/2
			t1042 = t274*t33
			t1045 = t3*t379
			t1046 = t274*t29
			t1049 = t288*t16
			t1052 = t8*t28
			t1053 = t271*t29
			t1058 = t271*t33
			t1060 = t271*t473
			t1064 = t1*t379
			t1068 = t295*t16
			t1071 = t37*t28
			t1076 = -2*t384*t291-2*t306*t1042+6*t1045*t1046-4*t306*t1049-6*t1052*t1053+2*t490*t293+t300*t1058+t40*t1060-2*t85*t891+6*t1064*t271*t381+2*t40*t1068-2*t1071*t1053+2*t490*t288
			t1078 = t2*t15
			t1084 = t291*t16
			t1089 = t277*t33
			t1093 = t277*t29
			t1096 = t291*t58
			t1105 = t940*t48
			t1107 = 3*t1078*t280-6*t282*t291*t29+2*t300*t1084+3*t428*t894+t40*t1089+2*t490*t286-2*t306*t1093+2*t40*t1096-t85*t897+3*t101*t291*t33+6*t273*t1084+t40*t1105
			t1110 = t45*t15
			t1115 = t293*t16
			t1118 = t94*t16
			t1124 = t9*t28
			t1132 = t2*t6
			t1140 = 3*t273*t1058+2*t1110*t280+t101*t271*t376-4*t306*t1115-2*t424*t1118+3*t101*t940*t16-4*t1124*t283-6*t282*t280*t33+t20*t15*t274-3*t1132*t291-t387*t6*t271-t303*t940+t87*t828/2
			t1144 = t239*t145
			t1151 = t147*t6
			t1155 = t62*t92*t6
			t1157 = t234*t45*t6
			t1158 = 2*t622
			t1159 = 2*t624
			t1160 = 2*t626
			t1161 = 2*t630
			t1162 = 2*t632
			t1163 = -t591+t593-t607-t616+t1158-t1159-t1160+t629+t1161+t1162+t636-t639+t640+t644-t647+t650+t653+t656+t659+t661
			t1164 = 2*t663
			t1165 = 4*t665
			t1166 = 4*t697
			t1167 = 6*t701
			t1168 = 2*t705
			t1169 = 4*t711
			t1170 = 2*t713
			t1172 = 2*t719
			t1173 = 2*t723
			t1174 = 2*t760
			t1175 = 2*t777
			t1176 = t1172+t721+t1173-t758-t1174-t763+t767-t769-t772-t775-t1175
			t1178 = t1163+t1164-t1165-t696-t1166+t1167-t1168-t709-t1169+t1170+t718+t1176
			t1180 = t1178*t3*t6
			t1181 = t235*t138
			t1182 = -t917+t919+t920-t922-2*t923*t2-t60*(t1039+t1076+t1107+t1140)+t1144+4*t101*t8*t247+2*t101*t2*t94-4*t1151*t8-t1155-t1157-t1180+t1181
			t1189 = t276*t271
			t1190 = t101*t280
			t1191 = t105*t291
			t1192 = t303*t271
			t1193 = t40*t274
			t1194 = t44*t277
			t1201 = -t1189+t1190-t1191-t1192+t1193-t1194+t60*(-t1189+t1190-t1191-t1192+t1193-t1194-t358*t6+t87*t94/2)
			t1209 = t1132*t271
			t1211 = 2*t273*t280
			t1213 = 2*t276*t291
			t1215 = 2*t282*t1053
			t1217 = 2*t101*t1084
			t1218 = t101*t1058
			t1219 = t105*t940
			t1220 = t384*t271
			t1221 = t300*t280
			t1222 = t303*t291
			t1223 = t490*t274
			t1225 = 2*t306*t283
			t1226 = t40*t293
			t1227 = t40*t288
			t1228 = t36*t277
			t1229 = t40*t286
			t1230 = t44*t295
			t1231 = -t1209+t1211-t1213-t1215+t1217+t1218-t1219-t1220+t1221-t1222+t1223
			t1241 = -t1225+t1226+t1227-t1228+t1229-t1230-t935*t6+t80*t94/2+t359*t16/2-t85*t1118+t87*t247/2
			t1243 = t60*(t1231+t1241)
			t1244 = -t1209+t1211-t1213-t1215+t1217+t1218-t1219-t1220+t1221-t1222+t1223-t1225+t1226+t1227-t1228+t1229-t1230+t1243
			t1247 = t1201*t48
			t1250 = t271*t195
			t1252 = -t402-t618
			t1259 = t195*t94
			t1264 = t64*t15
			t1265 = t271*t94
			t1267 = t156*t15
			t1274 = t277*t94
			t1278 = -t1178*t6*t271-t297*t1201-2*t282*t280*t195-2*t306*t1201*t162+t101*t1244*t48+2*t300*t1247+t273*t1250+t40*t271*t1252-2*t949*t261+t40*t315*t94-2*t85*t1259+t101*t271*t864+t1264*t1265+t1267*t1265+2*t300*t1250+2*t40*t277*t195+t273*t1274+2*t300*t1274
			t1287 = t209*t15
			t1295 = t291*t94
			t1297 = t48*t372
			t1300 = t1265*t48
			t1303 = -t272+t275-t278+t281-t285+t287+t289-t292+t294-t296-t298+t302-t305-t309+t312+t314-t316+t367
			t1316 = t101*t277*t247-t250*t315-2*t282*t288*t94+t900*t286+t900*t293+2*t1287*t310+t101*t291*t195+t101*t295*t94-t85*t192+t279*t1295+3*t428*t1297-2*t1052*t1300+t101*t1303*t16+2*t213*t15*t274+t40*t1201*t164+t273*t1247-2*t209*t28*t307+t1287*t313
			t1329 = t1201*t16
			t1331 = t271*t247
			t1344 = 2*t351*t15
			t1346 = t213*t6
			t1352 = t276*t315
			t1354 = t44*(t667+t693)
			t1356 = 6*t300*t310
			t1359 = 6*t306*t277*t162
			t1361 = 2*t273*t310
			t1362 = t277*t58
			t1364 = 2*t101*t1362
			t1366 = 2*t279*t286
			t1369 = 3*t40*t277*t164
			t1372 = 3*t40*t315*t48
			t1373 = t295*t48
			t1375 = 2*t101*t1373
			t1376 = t315*t16
			t1377 = t101*t1376
			t1379 = 2*t290*t295
			t1381 = 2*t279*t288
			t1383 = 2*t279*t293
			t1384 = t291*t162
			t1386 = 2*t282*t1384
			t1387 = t291*t164
			t1388 = t101*t1387
			t1390 = t153*t15*t280
			t1391 = t271*t393
			t1392 = t101*t1391
			t1394 = t40*t271*t613
			t1396 = 2*t1264*t274
			t1397 = -t1352-t1354+t1356-t1359+t1361+t1364+t1366+t1369+t1372+t1375+t1377-t1379+t1381+t1383-t1386+t1388+t1390+t1392+t1394+t1396
			t1398 = t273*t313
			t1400 = 2*t1052*t307
			t1403 = 6*t1045*t271*t608
			t1405 = 6*t1071*t307
			t1407 = 3*t300*t313
			t1409 = 3*t1267*t274
			t1410 = t280*t162
			t1412 = 6*t1064*t1410
			t1413 = t288*t48
			t1415 = 4*t282*t1413
			t1416 = t62*t28
			t1418 = 4*t1416*t283
			t1420 = 2*t265*t277
			t1422 = 3*t303*t315
			t1425 = 6*t306*t274*t164
			t1426 = t280*t164
			t1428 = 2*t282*t1426
			t1429 = t397+t440
			t1430 = t105*t1429
			t1431 = t286*t48
			t1433 = 4*t282*t1431
			t1435 = t402*t6*t271
			t1437 = t618*t6*t271
			t1438 = t164*t94
			t1442 = -t1352-t1354+t1356-t1359+t1361+t1364+t1366+t1369-t85*t1438+t1372-2*t420*t261+t1375
			t1443 = t162*t94
			t1446 = t48*t195
			t1449 = t1377-t1379+t1381+3*t428*t1443+t1383-2*t85*t1446-t1386+t1388+t1390+t1392+t1394+t1396+t1398
			t1454 = -t1400+t1403-t1405+t1407+t1409+t1412-t1415-t1418-t1420-t1422+t87*t1252/2+t1344*t48
			t1462 = t153*t6
			t1490 = t111*t393-t670*t3*t6-2*t1462*t8-4*t290*t64-3*t153*t37*t6-t440-2*t105*t402-t1*t618*t6-4*t282*t8*t162+6*t380*t429-4*t108*t434+6*t26*t379*t608+t26*t15*t613+3*t130*t345+3*t331*t138
			t1529 = 6*t333*t138-6*t130*t342+2*t152*t15*t16-3*t62*t156*t6+4*t279*t320+2*t101*t8*t164+2*t101*t16*t153-2*t108*t432+3*t136*t345-6*t136*t342+4*t101*t58*t62+3*t338*t138+4*t101*t64*t48-6*t26*t141*t164-8*t282*t325*t48
			t1530 = t1490+t1529
			t1537 = -t591+t596-t599+t602-t605+t610-t612+t614-t616-t620+t1158-t1159-t1160+t1161+t1162+t640+t656
			t1538 = t659+t661+t1164-t1165-t693-t1166+t1167-t1168-t1169+t1170+t1172+t721+t1173-t1174+t765-t769-t772-t1175
			t1539 = t1537+t1538
			t1552 = 3*t297*t277
			t1553 = t1462*t291
			t1554 = -t1425-t1428-(4*t347*t62+2*t234*t153+2*t1*t1530+4*t213*t37+2*t209*t156+2*t3*t1539)*t6/2-t949*t162+t359*t164/2-t1430+t417*t94/2-t1433-t1435-t1437+t74*t195-t1552-t1553
			t1557 = t60*(t1442+t1449+t1454+t1554)
			t1558 = t1398-t1400+t1403-t1405+t1407+t1409+t1412-t1415-t1418-t1420-t1422-t1425-t1428-t1430-t1433-t1435-t1437+t1557-t1552-t1553
			t1565 = -2*t282*t1295*t48+6*t1045*t307*t94-4*t1071*t1300-2*t282*t286*t94+t279*t1329+t279*t1331+t347*t15*t280+t147*t15*t274+2*t40*t1303*t48+t900*t288-4*t306*t274*t195+t1344*t94-2*t1346*t277-2*t234*t28*t283-t44*(t1397+t1558)+t359*t195-t1539*t6*t271-t290*t1244
			t1577 = t16*t234
			t1594 = -2*t923*t8+2*t101*t844-2*t105*t147+2*t101*t1577-2*t108*t1118+t111*t247-t1243-t873*t6-t918*t6+t130*t95-t875*t6-t881*t6+t136*t95+t239*t138+t241*t138-2*t26*t850+t26*t871
			t1609 = t16*t195
			t1612 = t247*t48
			t1629 = -4*t136*t850-4*t282*t1118*t62-4*t130*t850+2*t101*t8*t195-2*t108*t1609-2*t108*t1612+2*t101*t247*t62+2*t881*t138+6*t26*t699*t94-4*t282*t1577*t48-4*t26*t141*t195
			t1654 = 2*t918*t138+t331*t95+t26*t15*t1252+t241*t345+2*t130*t871+2*t873*t138+2*t101*t147*t48+2*t101*t58*t234+2*t101*t16*t347+2*t279*t1577+t239*t345+2*t279*t844
			t1670 = t58*t94
			t1673 = t347*t6
			t1682 = 2*t333*t95+2*t900*t320+2*t875*t138-2*t239*t342+t338*t95+2*t136*t871+2*t101*t64*t94-2*t108*t1670-2*t1673*t8-t234*t156*t6-t1*t1539*t6+6*t380*t860
			t1709 = 2*t384*t277
			t1711 = 2*t265*t291
			t1713 = 2*t101*t1068
			t1715 = 2*t300*t293
			t1717 = 2*t279*t1084
			t1718 = t101*t1105
			t1719 = t40*t1387
			t1721 = 2*t101*t1096
			t1723 = 2*t306*t1384
			t1725 = 2*t273*t293
			t1727 = 2*t273*t286
			t1729 = 2*t300*t286
			t1731 = 2*t282*t1093
			t1733 = 2*t40*t1362
			t1734 = t101*t1089
			t1736 = 2*t490*t310
			t1737 = -t1709-t1711+t1713+t1715+t1717+t1718+t1719+t1721-t1723+t1725+t1727+t1729-t1731+t1733+t1734+t1736
			t1738 = t40*t1376
			t1740 = 2*t40*t1373
			t1741 = t1078*t274
			t1743 = 2*t1110*t274
			t1745 = 2*t300*t288
			t1747 = 2*t1416*t1053
			t1748 = t279*t1058
			t1750 = 2*t1124*t307
			t1752 = 2*t273*t288
			t1753 = t1267*t280
			t1755 = 2*t1264*t280
			t1759 = 2*t276*t295
			t1761 = 4*t306*t1431
			t1763 = 4*t1071*t283
			t1765 = 6*t1045*t1410
			t1766 = t1738+t1740+t1741+t1743+t1745-t1747+t1748-t1750+t1752+t1753+t1755+t1344*t16/2-t1759-t1761-t1763+t1765
			t1769 = 4*t282*t1049
			t1771 = 4*t306*t1413
			t1773 = 4*t1052*t283
			t1775 = 2*t306*t1426
			t1776 = t290*t940
			t1787 = t101*t1060
			t1788 = t297*t291
			t1790 = 2*t282*t1042
			t1791 = -t1769-t1771-t1773-t1775-t1776-t85*t1670-t424*t261-t85*t1612-t85*t1609-t949*t54-t420*t1118+t74*t247/2+t936*t48/2+t1787-t1788-t1790
			t1792 = t490*t313
			t1793 = t36*t315
			t1795 = t409*t6*t271
			t1797 = 6*t1064*t1046
			t1810 = 2*t303*t295
			t1812 = 4*t282*t1115
			t1813 = t40*t1391
			t1814 = t105*t943
			t1823 = t44*t1429
			t1825 = t566*t6*t271
			t1826 = t1132*t277
			t1829 = t1792-t1793-t1795+t1797-(t147*t62+t234*t64+t8*t347+t1*t1178+t92*t37+t209*t45+t9*t213+t3*t839)*t6-t1810-t1812+t1813-t1814+3*t428*t860+t415*t94/2+t80*t195/2+t87*t864/2-t1823-t1825-t1826+t359*t58/2
			t1832 = t60*(t1737+t1766+t1791+t1829)
			t1833 = -t153*t209*t6-2*t241*t342-2*t347*t37*t6-2*t62*t213*t6-t1530*t3*t6-2*t923*t64-2*t26*t703*t94-2*t105*t1178-4*t282*t844*t48+t111*t864-2*t290*t147-t1832
			t1871 = 2*t468*t94-8*t306*t253*t48+2*t40*t156*t94-2*t53*t1438-4*t53*t1446+6*t507*t1443+4*t40*t213*t48+2*t40*t164*t209-4*t306*t162*t209+4*t1287*t186+4*t40*t37*t195-t825+t57*t1252
			t1874 = -t831+t832-t834-t841-t843-2*t44*t1539-t849-t852-t854-t858+t862+t863+t866
			t1878 = t867+t868+t869+t870+t872+t874+t876+t877+t878+t882-2*t250*t156-t884-t887
			t1881 = t903+t904-4*t1346*t37-t912-t917+t919+t920-t922+t1144-t1155-t1157-t1557-t1180+t1181
			t1883 = t1871+t1874+t1878+t1881
			t1901 = -t1709-t1711+t1713+t1715+t1717+t1718+t1719+t1721-t1723+t1725+t1727+t1729
			t1902 = -t1731+t1733+t1734+t1736+t1738+t1740+t1741+t1743+t1745-t1747+t1748-t1750+t1752
			t1904 = t1753+t1755-t1759-t1761-t1763+t1765-t1769-t1771-t1773-t1775-t1776+t1787-t1788
			t1905 = -t1790+t1792-t1793-t1795+t1797-t1810-t1812+t1813-t1814-t1823-t1825-t1826+t1832
			t1909 = t234**2
			t1931 = -t420*t372-2*t1416*t280*t94-t276*t1303-(2*t1594*t62+4*t234*t347+2*t1*(t1629+t1654+t1682+t1833)+2*t368*t37+4*t209*t213+2*t3*t1883)*t6/2+6*t1064*t271*t860-2*t282*t1329*t48+t87*t781/2-2*t303*t1303+t101*t1201*t58-t105*(t1901+t1902+t1904+t1905)+(t1909+t1*t1594+t791+t3*t368)*t15*t48-t265*t1201-2*t306*t313*t94-t1673*t291-t923*t295-4*t306*t310*t94-2*t282*t1331*t48-t1151*t277+t74*t191/2
			t1938 = 2*t93*t95+2*t148*t95-2*t53*t192+4*t40*t195*t209+4*t40*t213*t94+2*t40*t48*t368-2*t23*t373+t26*t15*(t452+t483+t521+t585)+t57*t781-2*t147*t209*t6-2*t368*t6*t37-t8*t368*t6+2*t791*t15*t48+2*t40*t37*t191+t23*t798+t13*t798-4*t250*t213-(t855+t879+t913+t1182)*t3*t6-t60*(t1278+t1316+t1565+t1931)-2*t234*t92*t6
			t2016 = -4*t306*t261*t9-4*t13*t244-2*t8*t92*t6-4*t306*t253*t16-4*t23*t244+6*t26*t379*t29*t94-4*t306*t258*t16-4*t26*t243*t247-2*t53*t1609+t21*t95+2*t23*t248
			t2042 = 2*t40*t213*t16+2*t40*t48*t92+t239*t34-2*t239*t30+2*t235*t17+2*t10*t95+2*t490*t258+2*t40*t58*t209+t241*t34+t26*t15*t828+2*t148*t17+2*t93*t17
			t2070 = 2*t490*t253+2*t13*t248+2*t40*t195*t9+2*t40*t45*t94-2*t53*t1670+t4*t95+2*t40*t37*t247-2*t53*t1612-2*t241*t30+2*t1287*t41+2*t218*t17-2*t36*t213
			t2096 = -t234*t20*t6-t1*t1033*t6-2*t147*t9*t6+t57*t864-2*t26*t28*t33*t94-t821*t3*t6-2*t250*t45-2*t44*t839-t2*t209*t6+6*t507*t860-2*t92*t6*t37-t1832
			t2101 = 2*t235*t95+6*t26*t379*t16*t372+4*t1287*t253+6*t507*t1297+2*t234*t209*t17-4*t26*t28*t247*t94-4*t239*t244-t1594*t9*t6+t1*t368*t17+t1594*t3*t17-t1*(t2016+t2042+t2070+t2096)*t6
			Q_DTIME(4,3) = t1938-4*t241*t244-2*t26*t243*t191-8*t306*t258*t94+2*t241*t248+2*t218*t95+2*t239*t248-2*t44*t1883-2*t13*t373-4*t306*t37*t372-4*t53*t1259+t2101

			! QTTT(4)

			t1 = Q(2)
			t2 = Q(1)
			t3 = t2**2
			t4 = 1/t3
			t5 = t1*t4
			t6 = Qxx(2)
			t7 = 1/t2
			t8 = t6*t7
			t9 = Q(4)
			t10 = gm-1
			t11 = t1**2
			t12 = Q(3)
			t13 = t12**2
			t14 = t11+t13
			t19 = t9+t10*(t9-t14*t7/2)
			t20 = t8*t19
			t21 = Qx(2)
			t22 = t21*t4
			t23 = Qx(1)
			t24 = t19*t23
			t26 = 2*t22*t24
			t27 = t21*t7
			t28 = Qx(4)
			t30 = Qx(3)
			t32 = t1*t21+t12*t30
			t35 = t14*t4
			t39 = t10*(t28-t32*t7+t35*t23/2)
			t40 = t28+t39
			t42 = 2*t27*t40
			t44 = 1/t3/t2
			t45 = t1*t44
			t46 = t23**2
			t47 = t19*t46
			t49 = 2*t45*t47
			t50 = t40*t23
			t52 = 2*t5*t50
			t53 = Qxx(1)
			t54 = t19*t53
			t55 = t5*t54
			t56 = t1*t7
			t57 = Qxx(4)
			t58 = t21**2
			t60 = t30**2
			t61 = Qxx(3)
			t63 = t58+t1*t6+t60+t12*t61
			t66 = 2*t32*t4
			t68 = t14*t44
			t73 = t10*(t57-t63*t7+t66*t23-t68*t46+t35*t53/2)
			t74 = t57+t73
			t75 = t56*t74
			t76 = Qxy(3)
			t77 = t76*t7
			t78 = t77*t19
			t79 = Qy(3)
			t80 = t79*t4
			t81 = t80*t24
			t82 = t79*t7
			t83 = t82*t40
			t84 = t30*t4
			t85 = Qy(1)
			t86 = t19*t85
			t87 = t84*t86
			t88 = t12*t44
			t89 = t86*t23
			t91 = 2*t88*t89
			t92 = t12*t4
			t93 = t40*t85
			t94 = t92*t93
			t95 = Qxy(1)
			t96 = t19*t95
			t97 = t92*t96
			t98 = t30*t7
			t99 = Qy(4)
			t100 = Qy(2)
			t103 = t1*t100+t12*t79
			t109 = t10*(t99-t103*t7+t35*t85/2)
			t110 = t99+t109
			t111 = t98*t110
			t112 = t110*t23
			t113 = t92*t112
			t114 = t12*t7
			t115 = Qxy(4)
			t117 = Qxy(2)
			t121 = t21*t100+t1*t117+t30*t79+t12*t76
			t124 = 2*t103*t4
			t129 = t85*t23
			t134 = t10*(t115-t121*t7+t124*t23/2+t66*t85/2-t68*t129+t35*t95/2)
			t135 = t115+t134
			t136 = t114*t135
			t137 = -t20+t26-t42-t49+t52+t55-t75-t78+t81-t83+t87
			t140 = t11*t4
			t142 = t100*t12
			t144 = t1*t79
			t146 = t1*t12
			t147 = t4*t85
			t149 = -2*t56*t21+t140*t23-t39-t142*t7-t144*t7+t146*t147
			t152 = 2*t58*t7
			t153 = t21*t23
			t155 = 4*t5*t153
			t157 = 2*t56*t6
			t158 = t11*t44
			t160 = 2*t158*t46
			t161 = t140*t53
			t162 = t117*t12
			t163 = t162*t7
			t164 = t100*t30
			t165 = t164*t7
			t166 = t4*t23
			t167 = t142*t166
			t168 = t21*t79
			t169 = t168*t7
			t170 = t1*t76
			t171 = t170*t7
			t172 = t144*t166
			t173 = t21*t12
			t174 = t173*t147
			t175 = t1*t30
			t176 = t175*t147
			t177 = t44*t85
			t178 = t177*t23
			t179 = t146*t178
			t180 = 2*t179
			t181 = t4*t95
			t182 = t146*t181
			t183 = -t152+t155-t157-t160+t161-t73-t163-t165+t167-t169-t171+t172+t174+t176-t180+t182
			t190 = t13*t4
			t192 = -t173*t7-t175*t7+t146*t166-2*t114*t79+t190*t85-t109
			t194 = t6*t12
			t196 = t21*t30
			t201 = t1*t61
			t205 = t44*t46
			t208 = t4*t53
			t212 = t79*t23
			t217 = t85*t30
			t220 = t13*t44
			t224 = -t194*t7-2*t196*t7+2*t173*t166-t201*t7+2*t175*t166-2*t146*t205+t146*t208-2*t98*t79+2*t92*t212-2*t114*t76+2*t92*t217-2*t220*t129+t190*t95-t134
			t226 = t149*t21+t1*t183+t192*t30+t12*t224
			t229 = -t21-t79
			t234 = t1*t149+t12*t192
			t235 = 2*t234*t4
			t238 = t23*t229
			t240 = -t6-t76
			t243 = -t91+t94+t97-t111+t113-t136-t226*t7+t66*t229/2+t235*t23/2-t68*t238+t35*t240/2
			t245 = t10*(t137+t243)
			t246 = -t20+t26-t42-t49+t52+t55-t75-t78+t81-t83+t87-t91+t94+t97-t111+t113-t136+t245
			t250 = t117*t7
			t251 = t250*t19
			t252 = t22*t86
			t253 = t27*t110
			t254 = t100*t4
			t255 = t254*t24
			t257 = 2*t45*t89
			t258 = t5*t112
			t259 = t5*t96
			t260 = t100*t7
			t261 = t260*t40
			t262 = t5*t93
			t263 = t56*t135
			t264 = Qyy(3)
			t265 = t264*t7
			t266 = t265*t19
			t268 = 2*t80*t86
			t270 = 2*t82*t110
			t271 = t85**2
			t272 = t19*t271
			t274 = 2*t88*t272
			t275 = t110*t85
			t277 = 2*t92*t275
			t278 = Qyy(1)
			t279 = t19*t278
			t280 = t92*t279
			t281 = Qyy(4)
			t282 = t100**2
			t283 = Qyy(2)
			t285 = t79**2
			t287 = t282+t1*t283+t285+t12*t264
			t295 = t10*(t281-t287*t7+t124*t85-t68*t271+t35*t278/2)
			t296 = t281+t295
			t297 = t114*t296
			t298 = -t251+t252-t253+t255-t257+t258+t259-t261+t262-t263-t266
			t302 = t21*t85
			t307 = t23*t100
			t313 = t283*t12
			t315 = t100*t79
			t320 = t1*t264
			t324 = t44*t271
			t327 = t4*t278
			t329 = -2*t260*t21+2*t5*t302-2*t56*t117+2*t5*t307-2*t158*t129+t140*t95-t134-t313*t7-2*t315*t7+2*t142*t147-t320*t7+2*t144*t147-2*t146*t324+t146*t327
			t333 = 2*t285*t7
			t334 = t79*t85
			t336 = 4*t92*t334
			t338 = 2*t114*t264
			t340 = 2*t220*t271
			t341 = t190*t278
			t342 = -t163-t169+t174-t165-t171+t176+t167+t172-t180+t182-t333+t336-t338-t340+t341-t295
			t344 = t149*t100+t1*t329+t192*t79+t12*t342
			t351 = t85*t229
			t353 = -t117-t264
			t356 = t268-t270-t274+t277+t280-t297-t344*t7+t124*t229/2+t235*t85/2-t68*t351+t35*t353/2
			t358 = t10*(t298+t356)
			t359 = -t251+t252-t253+t255-t257+t258+t259-t261+t262-t263-t266+t268-t270-t274+t277+t280-t297+t358
			t363 = t149*t4
			t364 = t19*t240
			t367 = t342*t4
			t368 = t19*t229
			t378 = t160-2*t182-2*t176-2*t174-2*t172-2*t167+t340-t336+t73+4*t179+2*t165
			t382 = 2*t169+2*t171+2*t163-t161+t152+t157-t155-t341+t333+t338+t295
			t383 = t378+t382
			t384 = t19*t383
			t387 = t183*t4
			t390 = t79*t44
			t391 = t229**2
			t392 = t19*t391
			t395 = t27*t19
			t396 = t5*t24
			t397 = t56*t40
			t398 = t82*t19
			t399 = t92*t86
			t400 = t114*t110
			t407 = -t395+t396-t397-t398+t399-t400+t10*(-t395+t396-t397-t398+t399-t400-t234*t7+t35*t229/2)
			t411 = t407*t229
			t414 = t183*t7
			t415 = t414*t19
			t416 = t22*t368
			t417 = t27*t407
			t418 = t363*t24
			t419 = t24*t229
			t421 = 2*t45*t419
			t422 = t407*t23
			t423 = t5*t422
			t424 = t5*t364
			t425 = t149*t7
			t426 = t425*t40
			t427 = t40*t229
			t428 = t5*t427
			t429 = t56*t246
			t431 = t342*t7
			t432 = t431*t19
			t433 = t80*t368
			t434 = t82*t407
			t435 = t192*t4
			t436 = t435*t86
			t437 = t86*t229
			t439 = 2*t88*t437
			t440 = t407*t85
			t441 = t92*t440
			t442 = t19*t353
			t443 = t92*t442
			t444 = t192*t7
			t445 = t444*t110
			t446 = t110*t229
			t447 = t92*t446
			t448 = t114*t359
			t449 = -t415+t416-t417+t418-t421+t423+t424-t426+t428-t429-t432+t433
			t450 = t149**2
			t453 = t21*t229
			t458 = t23*t149
			t464 = t329*t12
			t466 = t100*t192
			t468 = t4*t229
			t470 = t149*t79
			t472 = t1*t342
			t475 = t149*t12
			t477 = t1*t192
			t479 = t177*t229
			t482 = t4*t353
			t484 = -2*t425*t21+2*t5*t453-2*t56*t183+2*t5*t458-2*t158*t238+t140*t240-t245-t464*t7-t466*t7+t142*t468-t470*t7-t472*t7+t144*t468+t475*t147+t477*t147-2*t146*t479+t146*t482
			t486 = t192**2
			t487 = t183*t12
			t489 = t21*t192
			t492 = t149*t30
			t494 = t1*t224
			t499 = t44*t23
			t500 = t499*t229
			t503 = t4*t240
			t507 = t79*t229
			t512 = t85*t192
			t518 = -t487*t7-t489*t7+t173*t468-t492*t7-t494*t7+t175*t468+t475*t166+t477*t166-2*t146*t500+t146*t503-2*t444*t79+2*t92*t507-2*t114*t342+2*t92*t512-2*t220*t351+t190*t353-t358
			t520 = t450+t1*t484+t486+t12*t518
			t527 = -t434+t436-t439+t441+t443-t445+t447-t448-t520*t7+t235*t229-t68*t391+t35*t383/2
			t530 = -t432+t433-t434+t436-t439+t441+t443-t445+t447-t448+t10*(t449+t527)
			t531 = -t415+t416-t417+t418-t421+t423+t424-t426+t428-t429+t530
			t537 = 2*t5*t246*t229+2*t92*t359*t229+2*t363*t364+2*t367*t368+t22*t384+t80*t384+2*t387*t368-2*t390*t392+2*t5*t407*t240+2*t22*t411+t5*t531*t23-4*t88*t440*t229
			t538 = t3**2
			t539 = 1/t538
			t540 = t1*t539
			t545 = 2*t82*t359
			t547 = 2*t431*t110
			t548 = t22*t446
			t549 = t110*t240
			t550 = t5*t549
			t552 = t92*t296*t229
			t553 = t364*t85
			t555 = 2*t45*t553
			t556 = t40*t353
			t557 = t5*t556
			t558 = t254*t427
			t559 = t135*t229
			t560 = t5*t559
			t561 = t363*t93
			t563 = 2*t435*t275
			t564 = t363*t112
			t567 = 2*t92*t110*t353
			t569 = 2*t80*t440
			t571 = t92*t407*t278
			t572 = -t545-t547+t548+t550+t552-t555+t557+t558+t560+t561+t563+t564+t567+t569+t571
			t573 = t363*t96
			t574 = t407*t95
			t575 = t5*t574
			t576 = t387*t86
			t578 = 2*t367*t86
			t580 = t329*t4*t24
			t581 = t246*t85
			t582 = t5*t581
			t583 = t254*t422
			t584 = t435*t279
			t585 = t192*t44
			t587 = 2*t585*t272
			t590 = 2*t92*t359*t85
			t591 = t22*t440
			t594 = 2*t88*t407*t271
			t595 = Qxxy(2)
			t596 = Qxyy(3)
			t597 = -t595-t596
			t598 = t19*t597
			t599 = t5*t598
			t600 = Qxyy(2)
			t601 = Qyyy(3)
			t602 = -t600-t601
			t604 = t92*t19*t602
			t605 = t22*t442
			t606 = t117*t4
			t607 = t606*t368
			t608 = t573+t575+t576+t578+t580+t582+t583+t584-t587+t590+t591-t594+t599+t604+t605+t607
			t610 = t264*t4
			t611 = t610*t368
			t613 = 2*t80*t442
			t614 = t254*t364
			t615 = t359*t23
			t616 = t5*t615
			t618 = 4*t390*t437
			t619 = t21*t44
			t621 = 2*t619*t437
			t622 = t427*t85
			t624 = 2*t45*t622
			t625 = t100*t44
			t627 = 2*t625*t419
			t630 = 4*t88*t86*t353
			t633 = 4*t88*t275*t229
			t634 = t149*t44
			t636 = 2*t634*t89
			t639 = 6*t92*t79*t278
			t642 = 12*t88*t79*t271
			t645 = 6*t92*t264*t85
			t646 = Qxyy(1)
			t648 = t146*t4*t646
			t649 = t320*t166
			t650 = t175*t327
			t651 = t144*t181
			t652 = 2*t651
			t653 = t170*t147
			t654 = 2*t653
			t655 = t175*t324
			t656 = 2*t655
			t657 = t313*t166
			t658 = t173*t327
			t659 = t142*t181
			t660 = 2*t659
			t661 = t162*t147
			t662 = 2*t661
			t663 = t173*t324
			t664 = 2*t663
			t665 = t315*t166
			t666 = 2*t665
			t667 = t168*t147
			t668 = 2*t667
			t669 = t164*t147
			t670 = 2*t669
			t671 = t639-t642+t645+t648+t649+t650+t652+t654-t656+t657+t658+t660+t662-t664+t666+t668+t670
			t672 = t85*t278
			t674 = 6*t220*t672
			t676 = t146*t177*t95
			t677 = 4*t676
			t678 = t142*t178
			t679 = 4*t678
			t680 = t144*t178
			t681 = 4*t680
			t683 = t100*t76*t7
			t684 = 2*t683
			t686 = 2*t114*t601
			t688 = t283*t30*t7
			t690 = t1*t596*t7
			t691 = t44*t278
			t693 = t146*t691*t23
			t694 = 2*t693
			t695 = Qyyy(1)
			t696 = t190*t695
			t697 = Qyyy(4)
			t700 = Qyyy(2)
			t710 = 2*t287*t4
			t713 = 2*t103*t44
			t718 = t14*t539
			t719 = t271*t85
			t727 = t10*(t697-(6*t100*t283+2*t1*t700+6*t79*t264+2*t12*t601)*t7/2+3.E0/2.E0*t710*t85-3*t713*t271+3.E0/2.E0*t124*t278+3*t718*t719-3*t68*t672+t35*t695/2)
			t728 = t285*t4
			t730 = 6*t728*t85
			t732 = t117*t79*t7
			t733 = 2*t732
			t735 = t21*t264*t7
			t737 = 6*t82*t264
			t738 = t13*t539
			t740 = 6*t738*t719
			t741 = t539*t271
			t743 = t146*t741*t23
			t744 = 6*t743
			t746 = t600*t12*t7
			t747 = -t674-t677-t679-t681-t684-t686-t688-t690-t694+t696-t727+t730-t733-t735-t737+t740+t744-t746
			t748 = t671+t747
			t750 = t748*t7*t19
			t753 = 2*t88*t279*t229
			t754 = t40*t278
			t755 = t5*t754
			t758 = 3*t92*t296*t85
			t759 = t296*t23
			t760 = t5*t759
			t761 = t110*t95
			t763 = 2*t5*t761
			t764 = t135*t85
			t766 = 2*t5*t764
			t768 = 2*t254*t93
			t769 = t40*t271
			t771 = 2*t45*t769
			t773 = 2*t254*t112
			t776 = 6*t88*t110*t271
			t777 = t12*t539
			t780 = 6*t777*t19*t719
			t782 = 2*t619*t272
			t783 = t19*t646
			t784 = t5*t783
			t785 = t22*t279
			t787 = t283*t4*t24
			t789 = 2*t22*t275
			t791 = 6*t80*t275
			t794 = 3*t92*t110*t278
			t796 = 3*t80*t279
			t798 = 2*t606*t86
			t800 = t92*t19*t695
			t801 = t755+t758+t760+t763+t766+t768-t771+t773-t776+t780-t782+t784+t785+t787+t789+t791+t794+t796+t798+t800
			t803 = 2*t254*t96
			t805 = 6*t390*t272
			t807 = 3*t610*t86
			t808 = t112*t85
			t810 = 4*t45*t808
			t811 = t24*t278
			t813 = 2*t45*t811
			t815 = 4*t625*t89
			t816 = t96*t85
			t818 = 4*t45*t816
			t821 = 6*t88*t86*t278
			t822 = Qxyy(4)
			t838 = 2*t121*t4
			t845 = 2*t32*t44
			t849 = t271*t23
			t852 = t278*t23
			t854 = t85*t95
			t859 = t822-(4*t117*t100+2*t21*t283+2*t1*t600+4*t76*t79+2*t30*t264+2*t12*t596)*t7/2+t838*t85+t710*t23/2-2*t713*t129+t124*t95-t845*t271+t66*t278/2+3*t718*t849-t68*t852-2*t68*t854+t35*t646/2
			t860 = t10*t859
			t861 = t822+t860
			t862 = t56*t861
			t863 = t27*t296
			t864 = t24*t271
			t866 = 6*t540*t864
			t868 = 2*t250*t110
			t870 = 3*t265*t110
			t872 = t601*t7*t19
			t874 = 2*t260*t135
			t875 = t755+t758+t760+t763+t766+t768-t771+t773-t776+t780-t782+t784
			t878 = t271*t229
			t881 = t278*t229
			t883 = t85*t353
			t886 = t785+t787+t789+t791+t794-2*t713*t351+3*t718*t878-t68*t881-2*t68*t883+t796+t798+t800+t803
			t892 = -t805+t807-t810-t813-t815-t818-t821-t862-t863+t866+t235*t278/2+t710*t229/2
			t893 = 2*t234*t44
			t896 = 2*t344*t4
			t917 = t11*t539
			t942 = 4*t5*t95*t100-6*t146*t177*t278+4*t5*t117*t85+3*t320*t147-4*t158*t854+6*t917*t849-4*t45*t21*t271+2*t5*t23*t283-2*t158*t852+2*t5*t21*t278+6*t146*t539*t719+t146*t4*t695-6*t142*t324+3*t142*t327+3*t313*t147
			t955 = t283*t7
			t975 = 4*t254*t302+6*t315*t147+3*t144*t327-6*t144*t324-t860+t140*t646+2*t282*t4*t23-2*t955*t21-3*t283*t79*t7-2*t56*t600-3*t100*t264*t7-t1*t601*t7-4*t260*t117-t700*t12*t7-8*t45*t307*t85
			t976 = t942+t975
			t989 = t600*t7*t19
			t991 = 3*t82*t296
			t993 = t114*(t697+t727)
			t994 = t955*t40
			t995 = -t893*t271-t868-t870-t872+t124*t353+t896*t85+t35*t602/2-t874-(4*t329*t100+2*t149*t283+2*t1*t976+4*t342*t79+2*t192*t264+2*t12*t748)*t7/2-t989-t991-t993-t994
			t998 = t10*(t875+t886+t892+t995)
			t999 = t803-t805+t807-t810-t813-t815-t818-t821-t862-t863+t866-t868-t870-t872-t874+t998-t989-t991-t993-t994
			t1001 = t114*(t801+t999)
			t1002 = t260*t246
			t1003 = -t545-t547+t548+t550+t552-t555+t557+t558+t560+t561+t563+t564+t567+t569+t571+t573+t575+t576
			t1006 = t578+t580+t582+t583+t584-t587+t590+t591-t594+t599+t604+t605+t607+t611+t613+t614+t616-t68*t85*t383
			t1016 = t96*t229
			t1018 = 2*t45*t1016
			t1029 = t95*t229
			t1037 = t240*t85
			t1049 = -4*t45*t453*t85-t149*t264*t7+t320*t468-2*t158*t1029+2*t144*t482+2*t5*t240*t100-2*t158*t1037+2*t5*t21*t353+2*t472*t147+2*t464*t147+t146*t4*t602
			t1073 = t313*t468+2*t142*t482+2*t5*t183*t85+t477*t327-2*t477*t324+2*t466*t147+2*t5*t95*t149+t475*t327-2*t475*t324+2*t470*t147+2*t254*t458+2*t363*t302
			t1082 = t23*t353
			t1085 = t238*t85
			t1108 = 2*t5*t23*t329+2*t315*t468+2*t254*t453-2*t158*t1082+6*t917*t1085-4*t144*t479+6*t146*t741*t229-4*t45*t458*t85+2*t5*t117*t229-4*t45*t238*t100-2*t146*t691*t229-2*t329*t79*t7
			t1120 = 8*t45*t153*t85
			t1121 = t23*t95
			t1123 = 4*t158*t1121
			t1126 = 4*t5*t117*t23
			t1129 = 4*t5*t21*t95
			t1132 = 2*t5*t53*t100
			t1135 = 4*t45*t46*t100
			t1136 = t53*t85
			t1138 = 2*t158*t1136
			t1139 = t46*t85
			t1141 = 6*t917*t1139
			t1144 = 2*t5*t6*t85
			t1145 = -t1120+t648+t649+t650+t652+t654-t656-t1123+t1126+t1129+t1132-t1135-t1138+t1141+t1144+t657+t658+t660+t662-t664
			t1147 = 4*t254*t153
			t1150 = 2*t56*t595
			t1152 = 4*t27*t117
			t1153 = Qxxy(1)
			t1154 = t140*t1153
			t1155 = t58*t4
			t1157 = 2*t1155*t85
			t1158 = Qxxy(4)
			t1169 = Qxxy(3)
			t1179 = 2*t63*t4
			t1192 = t1158-(2*t6*t100+4*t21*t117+2*t1*t595+2*t61*t79+4*t30*t76+2*t12*t1169)*t7/2+t838*t23-t713*t46+t124*t53/2+t1179*t85/2-2*t845*t129+t66*t95+3*t718*t1139-2*t68*t1121-t68*t1136+t35*t1153/2
			t1193 = t10*t1192
			t1195 = 2*t260*t6
			t1196 = -t1150-t694-t1152+t1154+t1157-t733-t735+t744-t1193-t746-t1195
			t1198 = t1145+t666+t668+t670+t1147-t677-t679-t681-t684-t688-t690+t1196
			t1210 = t329*t7
			t1214 = t135*t23
			t1216 = 2*t5*t1214
			t1218 = 2*t80*t112
			t1219 = t110*t46
			t1221 = 2*t45*t1219
			t1223 = 2*t80*t93
			t1225 = 2*t254*t50
			t1227 = 2*t22*t93
			t1229 = 2*t88*t769
			t1230 = t74*t85
			t1231 = t5*t1230
			t1232 = t92*t754
			t1233 = t40*t95
			t1235 = 2*t5*t1233
			t1237 = 2*t92*t761
			t1238 = t110*t53
			t1239 = t5*t1238
			t1241 = 2*t84*t275
			t1243 = 2*t22*t112
			t1244 = t92*t759
			t1246 = 2*t27*t135
			t1247 = t1216+t1218-t1221+t1223+t1225+t1227-t1229+t1231+t1232+t1235+t1237+t1239+t1241+t1243+t1244-t1246
			t1249 = 2*t92*t764
			t1252 = 2*t80*t96
			t1258 = 2*t22*t96
			t1260 = 2*t606*t24
			t1261 = t610*t24
			t1262 = t92*t783
			t1263 = t19*t1153
			t1264 = t5*t1263
			t1265 = t254*t54
			t1267 = 2*t625*t47
			t1268 = t76*t4
			t1270 = 2*t1268*t86
			t1271 = t6*t4
			t1272 = t1271*t86
			t1273 = t1249-t68*t1082+t1252-t845*t351-t68*t1037-t893*t129-t68*t1029+t1258+t1260+t1261+t1262+t1264+t1265-t1267+t1270+t1272
			t1275 = t30*t44
			t1277 = 2*t1275*t272
			t1278 = t84*t279
			t1280 = t50*t85
			t1282 = 4*t45*t1280
			t1283 = t47*t85
			t1285 = 6*t540*t1283
			t1287 = 2*t88*t811
			t1288 = t24*t95
			t1290 = 4*t45*t1288
			t1292 = 6*t777*t864
			t1294 = 2*t82*t135
			t1296 = 4*t88*t808
			t1301 = t1158+t1193
			t1302 = t56*t1301
			t1306 = 4*t619*t89
			t1307 = t98*t296
			t1308 = -t1277+t1278-t713*t238-t1282+t1285-t1287-t1290+t1292-t1294-t1296+t896*t23/2+t235*t95/2-t1302+t35*t597/2-t1306-t1307
			t1309 = 2*t226*t4
			t1312 = t260*t74
			t1316 = 2*t250*t40
			t1318 = 2*t77*t110
			t1320 = 4*t390*t89
			t1322 = 4*t88*t816
			t1328 = t595*t7*t19
			t1331 = t114*t861
			t1332 = t8*t110
			t1333 = t54*t85
			t1335 = 2*t45*t1333
			t1344 = 2*t728*t23
			t1346 = t100*t61*t7
			t1348 = t21*t76*t7
			t1349 = 2*t1348
			t1351 = t6*t79*t7
			t1353 = 2*t98*t264
			t1355 = t1*t1169*t7
			t1356 = t190*t646
			t1358 = t595*t12*t7
			t1359 = t194*t147
			t1360 = t173*t181
			t1361 = 2*t1360
			t1362 = t142*t208
			t1363 = t142*t205
			t1364 = 2*t1363
			t1367 = 2*t92*t278*t30
			t1370 = 4*t92*t79*t95
			t1372 = 4*t84*t334
			t1374 = t146*t4*t1153
			t1375 = t44*t95
			t1377 = t146*t1375*t23
			t1378 = 4*t1377
			t1381 = t146*t539*t85*t46
			t1382 = 6*t1381
			t1385 = 2*t92*t264*t23
			t1386 = t1344-t860-t1346-t1349-t1351-t1353-t1355+t1356-t1358+t1359+t1361+t1362-t1364+t1367+t1370+t1372+t1374-t1378+t1382+t1385
			t1388 = 6*t738*t849
			t1391 = 4*t88*t271*t30
			t1393 = 4*t220*t854
			t1395 = 2*t220*t852
			t1397 = t146*t177*t53
			t1398 = 2*t1397
			t1399 = t173*t178
			t1400 = 4*t1399
			t1401 = t144*t208
			t1402 = t201*t147
			t1405 = 4*t92*t76*t85
			t1406 = t164*t166
			t1407 = 2*t1406
			t1409 = t196*t147
			t1410 = 2*t1409
			t1411 = t175*t181
			t1412 = 2*t1411
			t1413 = t144*t205
			t1414 = 2*t1413
			t1415 = t175*t178
			t1416 = 4*t1415
			t1417 = t170*t166
			t1418 = 2*t1417
			t1420 = 4*t77*t79
			t1422 = 2*t114*t596
			t1425 = 8*t88*t212*t85
			t1426 = t162*t166
			t1427 = 2*t1426
			t1428 = t168*t166
			t1429 = 2*t1428
			t1431 = t117*t30*t7
			t1432 = 2*t1431
			t1433 = t1410+t1412-t1414-t1416+t1418-t1420-t1422-t1425+t1427+t1429-t1432
			t1435 = t1386+t1388-t1391-t1393-t1395-t1398-t1400+t1401+t1402+t1405+t1407+t1433
			t1440 = t265*t40
			t1442 = t596*t7*t19
			t1443 = t1309*t85/2-t1312+3*t718*t1085-t1316-t1318-t1320-t1322+t66*t353/2+t124*t240/2-t1328+t838*t229/2-t1331-t1332-t1335-(t183*t100+t149*t117+t21*t329+t1*t1198+t224*t79+t192*t76+t30*t342+t12*t1435)*t7-t1440-t1442
			t1446 = t10*(t1247+t1273+t1308+t1443)
			t1447 = -2*t100*t342*t7-2*t260*t183-t1*t748*t7-4*t142*t479-2*t56*t1198-t283*t192*t7-t976*t12*t7-2*t425*t117-4*t146*t177*t353-2*t1210*t21+t140*t597-t1446      
			t1457 = t100*t224*t7
			t1458 = t144*t503
			t1459 = t170*t468
			t1460 = t175*t482
			t1461 = t494*t147
			t1462 = t472*t166
			t1463 = t470*t166
			t1464 = t475*t181
			t1465 = t492*t147
			t1466 = t487*t147
			t1467 = t142*t503
			t1468 = t173*t482
			t1469 = t477*t181
			t1470 = -t1457+t1458+t1459+t1460+t1461+t1462+t1463+t1464+t1465+t1466+t1467+t1468+t1469
			t1471 = t489*t147
			t1472 = t466*t166
			t1474 = t146*t4*t597
			t1475 = t464*t166
			t1476 = t168*t468
			t1477 = t164*t468
			t1478 = t162*t468
			t1480 = 2*t475*t178
			t1482 = 2*t477*t178
			t1485 = 6*t146*t539*t1085
			t1488 = 2*t146*t1375*t229
			t1492 = 2*t146*t44*t353*t23
			t1494 = 2*t142*t500
			t1495 = t1471+t1472+t1474+t1475+t1476+t1477+t1478-t1480-t1482+t1485-t1488-t1492-t1494
			t1498 = 2*t175*t479
			t1501 = 2*t146*t177*t240
			t1503 = 2*t173*t479
			t1530 = -t1498-t1501-t1503+4*t92*t79*t353-2*t220*t881+2*t92*t264*t229-4*t220*t883+6*t738*t878+4*t92*t342*t85-4*t88*t271*t192+2*t92*t278*t192+4*t435*t334-8*t88*t507*t85
			t1534 = t183*t79*t7
			t1536 = 2*t144*t500
			t1540 = t117*t192*t7
			t1542 = t149*t76*t7
			t1544 = t1*t1435*t7
			t1551 = t329*t30*t7
			t1553 = t1198*t12*t7
			t1555 = t21*t342*t7
			t1556 = -4*t431*t79-t1534-t1536+2*t728*t229-t1540-t1542-t1544-2*t444*t264+t190*t602-2*t114*t748-t998-t1551-t1553-t1555
			t1558 = t1470+t1495+t1530+t1556
			t1564 = t27*t359
			t1565 = t414*t110
			t1566 = -2*t893*t351+3*t718*t85*t391-t618-t621-t624-t627-t630-t633-t636-t750-t753-t1001-t1002-2*t68*t353*t229-t1018-(2*t484*t100+4*t149*t329+2*t1*(t1049+t1073+t1108+t1447)+2*t518*t79+4*t192*t342+2*t12*t1558)*t7/2-t1564-t1565
			t1568 = 2*t80*t446
			t1569 = t1210*t40
			t1570 = t112*t229
			t1572 = 2*t45*t1570
			t1580 = t1120-t639+t642-t645-2*t648-2*t649-2*t650-4*t651-4*t653+4*t655+t1123-t1126
			t1588 = -t1129-t1132+t1135+t1138-t1141-t1144-2*t657-2*t658-4*t659-4*t661+4*t663-4*t665-4*t667
			t1598 = -4*t669-t1147+t674+8*t676+8*t678+8*t680+4*t683+t686+2*t688+2*t690+t1150+4*t693+t1152
			t1603 = -t696+t727-t1154-t730-t1157+4*t732+2*t735+t737-t740-12*t743+t1193+2*t746+t1195
			t1605 = t1580+t1588+t1598+t1603
			t1608 = t265*t407
			t1611 = 2*t520*t4
			t1617 = 6*t540*t19*t1085
			t1619 = t1198*t7*t19
			t1623 = 6*t777*t272*t229
			t1624 = t1216+t1218-t1221+t1223+t1225+t1227-t1229+t1231+t1232+t1235+t1237+t1239
			t1625 = t1241+t1243+t1244-t1246+t1249+t1252+t1258+t1260+t1261+t1262+t1264+t1265-t1267
			t1627 = t1270+t1272-t1277+t1278-t1282+t1285-t1287-t1290+t1292-t1294-t1296-t1302-t1306
			t1628 = -t1307-t1312-t1316-t1318-t1320-t1322-t1328-t1331-t1332-t1335-t1440+t1446-t1442
			t1630 = t1624+t1625+t1627+t1628
			t1631 = t56*t1630
			t1632 = t425*t135
			t1633 = t24*t353
			t1635 = 2*t45*t1633
			t1636 = t444*t296
			t1637 = t422*t85
			t1639 = 2*t45*t1637
			t1640 = t250*t407
			t1641 = t1568-t1569-t1572+t235*t353+t35*t1605/2-t1608+t124*t383/2+t1611*t85/2+t896*t229+t1617-t1619-t713*t391+t1623-t1631-t1632-t1635-t1636-t1639-t1640
			t1645 = t611+t613+t614+t616-t618-t621-t624-t627-t630-t633-t636-t750-t753-t1001-t1002+t10*(t1003+t1006+t1566+t1641)
			t1646 = -t1018-t1564-t1565+t1568-t1569-t1572-t1608+t1617-t1619+t1623-t1631-t1632-t1635-t1636-t1639-t1640
			t1670 = t1435*t7*t19
			t1673 = 2*t5*t40*t240
			t1674 = t92*t556
			t1676 = 2*t363*t50
			t1677 = t80*t427
			t1679 = 2*t22*t427
			t1680 = t367*t24
			t1681 = t92*t559
			t1682 = t435*t93
			t1683 = t92*t598
			t1684 = Qxxx(2)
			t1685 = -t1684-t1169
			t1687 = t5*t19*t1685
			t1689 = 2*t22*t364
			t1690 = t435*t96
			t1691 = t1271*t368
			t1694 = 2*t5*t246*t23
			t1695 = -t1670+t1673+t1674+t1676+t1677+t1679+t1680+t1681+t1682+t1683+t1687+t1689+t1690+t1691+t1694
			t1696 = t1268*t368
			t1697 = t80*t364
			t1698 = t84*t442
			t1700 = 2*t634*t47
			t1701 = t363*t54
			t1702 = t92*t581
			t1704 = t5*t407*t53
			t1705 = t84*t440
			t1707 = t5*t74*t229
			t1708 = t435*t112
			t1709 = t92*t549
			t1710 = t84*t446
			t1712 = 2*t387*t24
			t1714 = t224*t4*t86
			t1716 = 2*t88*t1637
			t1719 = 2*t45*t54*t229
			t1720 = t1696+t1697+t1698-t1700+t1701+t1702+t1704+t1705+t1707+t1708+t1709+t1710+t1712+t1714-t1716-t1719
			t1724 = 2*t45*t407*t46
			t1725 = t92*t574
			t1726 = t80*t422
			t1727 = t92*t615
			t1729 = 2*t22*t422
			t1730 = t425*t74
			t1732 = 2*t1275*t437
			t1734 = 2*t88*t1016
			t1737 = 6*t777*t19*t1085
			t1740 = 6*t540*t47*t229
			t1742 = 2*t88*t1633
			t1744 = 2*t88*t622
			t1747 = 4*t45*t50*t229
			t1749 = 2*t88*t1570
			t1751 = 2*t88*t553
			t1753 = 2*t585*t89
			t1754 = -t1724+t1725+t1726+t1727+t1729-t1730-t1732-t1734+t1737+t1740-t1742-t1744-t1747-t1749-t1751-t1753
			t1756 = 2*t27*t246
			t1757 = t82*t246
			t1758 = Qxxx(1)
			t1759 = t140*t1758
			t1761 = 2*t56*t1684
			t1762 = t23*t53
			t1764 = 6*t158*t1762
			t1767 = 6*t5*t6*t23
			t1768 = t1759-t1346-t1349-t1351-t1355-t1358-t1761+t1359+t1361+t1362-t1364+t1374-t1378+t1382-t1398-t1764+t1767
			t1771 = 6*t5*t21*t53
			t1772 = t46*t23
			t1774 = 6*t917*t1772
			t1776 = 6*t1155*t23
			t1777 = Qxxx(4)
			t1784 = Qxxx(3)
			t1803 = t10*(t1777-(6*t21*t6+2*t1*t1684+6*t30*t61+2*t12*t1784)*t7/2+3.E0/2.E0*t1179*t23-3*t845*t46+3.E0/2.E0*t66*t53+3*t718*t1772-3*t68*t1762+t35*t1758/2)
			t1806 = 12*t45*t21*t46
			t1808 = 6*t27*t6
			t1809 = t1771-t1400+t1401+t1402+t1407+t1410+t1774+t1412-t1414-t1416+t1418+t1776-t1803-t1806+t1427+t1429-t1432-t1808
			t1810 = t1768+t1809
			t1812 = t1810*t7*t19
			t1814 = 2*t390*t419
			t1815 = t444*t135
			t1816 = t114*t1630
			t1819 = 4*t45*t24*t240
			t1821 = 3*t27*t74
			t1824 = 6*t45*t24*t53
			t1826 = 2*t1268*t24
			t1828 = 2*t390*t47
			t1830 = t61*t4*t86
			t1832 = t5*t19*t1758
			t1834 = 3*t1271*t24
			t1836 = 2*t84*t93
			t1839 = 3*t5*t74*t23
			t1840 = t92*t1238
			t1842 = 2*t80*t50
			t1844 = 2*t84*t112
			t1845 = t80*t54
			t1847 = 6*t619*t47
			t1849 = 3*t22*t54
			t1850 = t92*t1230
			t1852 = 6*t22*t50
			t1855 = 6*t45*t40*t46
			t1858 = 3*t5*t40*t53
			t1860 = 2*t92*t1233
			t1861 = -t1821-t1824+t1826-t1828+t1830+t1832+t1834+t1836+t1839+t1840+t1842+t1844+t1845-t1847+t1849+t1850+t1852-t1855+t1858+t1860
			t1863 = 2*t84*t96
			t1866 = 6*t540*t19*t1772
			t1867 = t92*t1263
			t1869 = 2*t92*t1214
			t1871 = 2*t88*t1219
			t1873 = 3*t8*t40
			t1875 = 2*t88*t1333
			t1877 = 4*t88*t1280
			t1879 = 6*t777*t1283
			t1880 = t82*t74
			t1882 = 2*t98*t135
			t1884 = t1169*t7*t19
			t1886 = 4*t1275*t89
			t1887 = t114*t1301
			t1889 = t1684*t7*t19
			t1891 = 2*t77*t40
			t1893 = 4*t88*t1288
			t1894 = t23*t240
			t1897 = -t1821-t1824+t1826-t1828+t1830+t1832+t1834+t1836+t1839-2*t68*t1894+t1840+t1842
			t1900 = t46*t229
			t1903 = t53*t229
			t1905 = t1844+t1845-t1847+t1849+t1850-2*t845*t238+3*t718*t1900-t68*t1903+t1852-t1855+t1858+t1860+t1863
			t1909 = t1866+t1867+t1869-t1871-t1873-t1875-t1877+t1879-t1880-t1882+t235*t53/2-t1884
			t1915 = t56*(t1777+t1803)
			t1917 = t61*t7
			t1918 = t1917*t110
			t1967 = 3*t175*t208-2*t114*t1169+6*t738*t1139+3*t173*t208+t146*t4*t1758+6*t146*t539*t1772+4*t84*t212+6*t196*t166+4*t92*t95*t30-2*t220*t1136+2*t92*t85*t61-4*t88*t79*t46+2*t92*t79*t53+3*t194*t166+4*t92*t76*t23
			t2000 = -4*t220*t1121-6*t173*t205-8*t88*t217*t23-4*t98*t76-6*t146*t499*t53-2*t1917*t79-t1*t1784*t7-6*t175*t205-t1684*t12*t7+t190*t1153-3*t21*t61*t7+3*t201*t166-t1193+2*t60*t4*t85-3*t6*t30*t7
			t2001 = t1967+t2000
			t2007 = -t893*t46-t1886+t1309*t23-t1887-t1889+t1179*t229/2-t1891-t1893-t1915+t66*t240-t1918+t35*t1685/2-(4*t183*t21+2*t149*t6+2*t1*t1810+4*t224*t30+2*t192*t61+2*t12*t2001)*t7/2
			t2010 = t10*(t1897+t1905+t1909+t2007)
			t2011 = t1863+t1866+t1867+t1869-t1871-t1873-t1875-t1877+t1879-t1880-t1882-t1884-t1886-t1887-t1889-t1891-t1893+t2010-t1915-t1918
			t2013 = t56*(t1861+t2011)
			t2014 = t8*t407
			t2015 = t224*t7
			t2016 = t2015*t110
			t2018 = 4*t619*t419
			t2019 = -t1670+t1673+t1674+t1676+t1677+t1679+t1680+t1681+t1682+t1683+t1687+t1689+t1690+t1691+t1694+t1696+t1697+t1698
			t2020 = -t1700+t1701+t1702+t1704+t1705+t1707+t1708+t1709+t1710+t1712+t1714-t1716-t1719-t1724+t1725+t1726+t1727+t1729
			t2032 = -2*t68*t240*t229+3*t718*t23*t391-t68*t23*t383-2*t893*t238-t1730-t1732-t1734+t1737+t1740-t1742-t1744-t1747-t1749-t1751-t1753-t1756-t1757-t1812
			t2064 = 4*t5*t21*t240-4*t158*t1894+2*t5*t6*t229-2*t158*t1903+6*t917*t1900+4*t363*t153-4*t45*t46*t149+4*t5*t183*t23-t1457+t1458+t1459+t1460+t1461
			t2065 = t1462+t1463+t1464+t1465+t1466+t1467+t1468+t1469+t1471+t1472+t1474+t1475+t1476
			t2072 = t1477+t1478+2*t5*t53*t149-t1480-t1482+t1485-t1488-t1492-t1494-t1498-t1501-t1503-2*t56*t1810
			t2083 = -t1534-t1536-t1540-t1542+2*t1155*t229-t1544-4*t414*t21-8*t45*t453*t23-t2010-t1551-t1553+t140*t1685-t1555-2*t425*t6
			t2085 = t2064+t2065+t2072+t2083
			t2116 = t190*t597-4*t173*t500-4*t88*t351*t30+6*t738*t1085-4*t88*t507*t23+2*t435*t212+2*t92*t85*t224-2*t220*t1037+2*t92*t76*t229+t194*t468-2*t220*t1029
			t2142 = 2*t92*t79*t240+2*t494*t166+2*t92*t342*t23+t477*t208+2*t175*t503+t201*t468+2*t173*t503-2*t220*t1082+2*t92*t353*t30+2*t487*t166+2*t492*t166-2*t475*t205
			t2174 = 2*t489*t166+t475*t208+2*t92*t95*t192-2*t477*t205+2*t84*t512+t146*t4*t1685+2*t84*t507+2*t196*t468-2*t183*t30*t7-4*t146*t499*t240-2*t146*t44*t53*t229+6*t146*t539*t46*t229
			t2199 = -t1810*t12*t7-4*t88*t512*t23-4*t175*t500-t1*t2001*t7-t149*t61*t7-t6*t192*t7-2*t21*t224*t7-2*t98*t342-2*t114*t1435-2*t444*t76-t1446-2*t2015*t79
			t2213 = -t1344+t860-t1759+2*t1346+4*t1348+2*t1351+t1353+2*t1355-t1356+2*t1358+t1761-2*t1359
			t2220 = -4*t1360-2*t1362+4*t1363-t1367-t1370-t1372-2*t1374+8*t1377-12*t1381-t1385-t1388+t1391+t1393
			t2229 = t1395+4*t1397+t1764-t1767-t1771+8*t1399-2*t1401-2*t1402-t1405-4*t1406-4*t1409-t1774-4*t1411
			t2236 = 4*t1413+8*t1415-4*t1417+t1420-t1776+t1422+t1425+t1803+t1806-4*t1426-4*t1428+4*t1431+t1808
			t2238 = t2213+t2220+t2229+t2236
			t2241 = t77*t407
			t2243 = 2*t414*t40
			t2244 = t98*t359
			t2245 = t431*t40
			t2246 = t1309*t229+t1611*t23/2-t1814-t1815-t1816-t1819-t845*t391-t2013-t2014+t66*t383/2-t2016+t235*t240-t2018-(2*t484*t21+4*t149*t183+2*t1*t2085+2*t518*t30+4*t192*t224+2*t12*(t2116+t2142+t2174+t2199))*t7/2+t35*t2238/2-t2241-t2243-t2244-t2245
			t2250 = -t1756-t1757-t1812-t1814-t1815-t1816-t1819-t2013-t2014-t2016-t2018+t10*(t2019+t2020+t2032+t2246)-t2241-t2243-t2244-t2245
			t2259 = 6*t540*t24*t391-t114*(t572+t608+t1645+t1646)-4*t45*t422*t229-4*t634*t419-4*t45*t364*t229-4*t88*t442*t229-4*t585*t437-2*t45*t24*t383-2*t88*t86*t383-t56*(t1695+t1720+t1754+t2250)-t27*t531-2*t414*t407-2*t444*t359

			t2286 = -2*t425*t246-t82*t531-t1558*t7*t19-t484*t7*t40-2*t431*t407-t2085*t7*t19+2*t92*t407*t353+2*t435*t440+t5*t19*t2238-2*t88*t110*t391+2*t363*t427+2*t363*t422
			t2315 = 2*t435*t442+t518*t4*t86-2*t619*t392+2*t435*t446-2*t45*t40*t391+t92*t110*t383+t5*t40*t383+2*t80*t411+t484*t4*t24+t92*t531*t85+6*t777*t86*t391+t92*t19*t1605-t518*t7*t110
			Q_DTIME(4,4) = t537+t2259+t2286+t2315
			 
		END IF 		
		
		! FLUX EXPANSION 
		
		IF ( QorF .EQ. 1 ) THEN 
				
		    IF ( M .GE. 2 ) THEN 
		    
				QT(1) = Q_DTIME(2,1)
				QT(2) = Q_DTIME(2,2)
				QT(3) = Q_DTIME(2,3)
				QT(4) = Q_DTIME(2,4)
				
				IF ( DIR .EQ. 0 ) THEN 
				
					F_DTIME(2,1) = QT(2)
					F_DTIME(2,2) = 2*Q(2)/Q(1)*QT(2)-Q(2)**2/Q(1)**2*QT(1)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)
					F_DTIME(2,3) = QT(2)*Q(3)/Q(1)+Q(2)*QT(3)/Q(1)-Q(2)*Q(3)/Q(1)**2*QT(1)
					F_DTIME(2,4) = QT(2)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-Q(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+Q(2)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)) 			
				
				ELSE
					
					F_DTIME(2,1) = QT(3)
					F_DTIME(2,2) = QT(3)*Q(2)/Q(1)+Q(3)*QT(2)/Q(1)-Q(3)*Q(2)/Q(1)**2*QT(1)
					F_DTIME(2,3) = 2*Q(3)/Q(1)*QT(3)-Q(3)**2/Q(1)**2*QT(1)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)
					F_DTIME(2,4) = QT(3)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-Q(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+Q(3)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))
				
				END IF 
				
			END IF 
			
			IF ( M .GE. 3 ) THEN 
		    
				QTT(1) = Q_DTIME(3,1)
				QTT(2) = Q_DTIME(3,2)
				QTT(3) = Q_DTIME(3,3)
				QTT(4) = Q_DTIME(3,4)
				
				IF ( DIR .EQ. 0 ) THEN 
				
					F_DTIME(3,1) = QTT(2)
					F_DTIME(3,2) = 2*QT(2)**2/Q(1)-4*Q(2)/Q(1)**2*QT(2)*QT(1)+2*Q(2)/Q(1)*QTT(2)+2*Q(2)**2/Q(1)**3*QT(1)**2-Q(2)**2/Q(1)**2*QTT(1)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2)
					F_DTIME(3,3) = QTT(2)*Q(3)/Q(1)+2*QT(2)*QT(3)/Q(1)-2*QT(2)*Q(3)/Q(1)**2*QT(1)+Q(2)*QTT(3)/Q(1)-2*Q(2)*QT(3)/Q(1)**2*QT(1)+2*Q(2)*Q(3)/Q(1)**3*QT(1)**2-Q(2)*Q(3)/Q(1)**2*QTT(1)  
				    FS1 = QTT(2)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-2*QT(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+2*QT(2)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))	
					F_DTIME(3,4) = FS1+2*Q(2)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2-2*Q(2)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)-Q(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)+Q(2)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))

				ELSE 
				
					F_DTIME(3,1) = QTT(3)
					F_DTIME(3,2) = QTT(3)*Q(2)/Q(1)+2*QT(3)*QT(2)/Q(1)-2*QT(3)*Q(2)/Q(1)**2*QT(1)+Q(3)*QTT(2)/Q(1)-2*Q(3)*QT(2)/Q(1)**2*QT(1)+2*Q(3)*Q(2)/Q(1)**3*QT(1)**2-Q(3)*Q(2)/Q(1)**2*QTT(1)
					F_DTIME(3,3) = 2*QT(3)**2/Q(1)-4*Q(3)/Q(1)**2*QT(3)*QT(1)+2*Q(3)/Q(1)*QTT(3)+2*Q(3)**2/Q(1)**3*QT(1)**2-Q(3)**2/Q(1)**2*QTT(1)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2)
					FS1 = QTT(3)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-2*QT(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+2*QT(3)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))	  
					F_DTIME(3,4) =  FS1+2*Q(3)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2-2*Q(3)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)-Q(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)+Q(3)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))

				END IF 
				
			END IF 			
			
			IF ( M .GE. 4 ) THEN 
		    
				QTTT(1) = Q_DTIME(4,1)
				QTTT(2) = Q_DTIME(4,2)
				QTTT(3) = Q_DTIME(4,3)
				QTTT(4) = Q_DTIME(4,4)
				
				IF ( DIR .EQ. 0 ) THEN 
				
					F_DTIME(4,1) = QTTT(2)
					FS1 = 6*QT(2)/Q(1)*QTT(2)-6*QT(2)**2/Q(1)**2*QT(1)+12*Q(2)/Q(1)**3*QT(2)*QT(1)**2-6*Q(2)/Q(1)**2*QTT(2)*QT(1)-6*Q(2)/Q(1)**2*QT(2)*QTT(1)
					F_DTIME(4,2) = FS1+2*Q(2)/Q(1)*QTTT(2)-6*Q(2)**2/Q(1)**4*QT(1)**3+6*Q(2)**2/Q(1)**3*QT(1)*QTT(1)-Q(2)**2/Q(1)**2*QTTT(1)+(gm-1)*(QTTT(4)-(6*QT(2)*QTT(2)+2*Q(2)*QTTT(2)+6*QT(3)*QTT(3)+2*Q(3)*QTTT(3))/Q(1)/2+3.E0/2.E0*(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)**2*QT(1)-3*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**3*QT(1)**2+3.E0/2.E0*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QTT(1)+3*(Q(2)**2+Q(3)**2)/Q(1)**4*QT(1)**3-3*(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)*QTT(1)+(Q(2)**2+Q(3)**2)/Q(1)**2*QTTT(1)/2)
					F_DTIME(4,3) = QTTT(2)*Q(3)/Q(1)+3*QTT(2)*QT(3)/Q(1)+3*QT(2)*QTT(3)/Q(1)+Q(2)*QTTT(3)/Q(1)+6*QT(2)*Q(3)/Q(1)**3*QT(1)**2+6*Q(2)*QT(3)/Q(1)**3*QT(1)**2-6*Q(2)*Q(3)/Q(1)**4*QT(1)**3+6*Q(2)*Q(3)/Q(1)**3*QT(1)*QTT(1)-3*QTT(2)*Q(3)/Q(1)**2*QT(1)-6*QT(2)*QT(3)/Q(1)**2*QT(1)-3*QT(2)*Q(3)/Q(1)**2*QTT(1)-3*Q(2)*QTT(3)/Q(1)**2*QT(1)-3*Q(2)*QT(3)/Q(1)**2*QTT(1)-Q(2)*Q(3)/Q(1)**2*QTTT(1)
					FS2 = QTTT(2)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))+3*QTT(2)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))+3*QT(2)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))
					FS3 = FS2+6*QT(2)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2
					FS1 = FS3-6*Q(2)/Q(1)**4*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**3+6*Q(2)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)*QTT(1)+Q(2)/Q(1)*(QTTT(4)+(gm-1)*(QTTT(4)-(6*QT(2)*QTT(2)+2*Q(2)*QTTT(2)+6*QT(3)*QTT(3)+2*Q(3)*QTTT(3))/Q(1)/2+3.E0/2.E0*(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)**2*QT(1)-3*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**3*QT(1)**2+3.E0/2.E0*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QTT(1)+3*(Q(2)**2+Q(3)**2)/Q(1)**4*QT(1)**3-3*(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)*QTT(1)+(Q(2)**2+Q(3)**2)/Q(1)**2*QTTT(1)/2))
					FS2 = FS1-3*QTT(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)-6*QT(2)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)-3*QT(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)
					F_DTIME(4,4) = FS2+6*Q(2)/Q(1)**3*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)**2-3*Q(2)/Q(1)**2*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))*QT(1)-3*Q(2)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QTT(1)-Q(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTTT(1) 
					
				ELSE 
					
					F_DTIME(4,1) = QTTT(3)
					F_DTIME(4,2) = QTTT(3)*Q(2)/Q(1)+3*QTT(3)*QT(2)/Q(1)-6*Q(3)*Q(2)/Q(1)**4*QT(1)**3+6*Q(3)*Q(2)/Q(1)**3*QT(1)*QTT(1)-Q(3)*Q(2)/Q(1)**2*QTTT(1)+6*Q(3)*QT(2)/Q(1)**3*QT(1)**2-3*Q(3)*QT(2)/Q(1)**2*QTT(1)+6*QT(3)*Q(2)/Q(1)**3*QT(1)**2-6*QT(3)*QT(2)/Q(1)**2*QT(1)-3*QT(3)*Q(2)/Q(1)**2*QTT(1)-3*Q(3)*QTT(2)/Q(1)**2*QT(1)+3*QT(3)*QTT(2)/Q(1)+Q(3)*QTTT(2)/Q(1)-3*QTT(3)*Q(2)/Q(1)**2*QT(1) 
					FS1 = 6*QT(3)/Q(1)*QTT(3)-6*QT(3)**2/Q(1)**2*QT(1)+12*Q(3)/Q(1)**3*QT(3)*QT(1)**2-6*Q(3)/Q(1)**2*QTT(3)*QT(1)-6*Q(3)/Q(1)**2*QT(3)*QTT(1)
					F_DTIME(4,3) = FS1+2*Q(3)/Q(1)*QTTT(3)-6*Q(3)**2/Q(1)**4*QT(1)**3+6*Q(3)**2/Q(1)**3*QT(1)*QTT(1)-Q(3)**2/Q(1)**2*QTTT(1)+(gm-1)*(QTTT(4)-(6*QT(2)*QTT(2)+2*Q(2)*QTTT(2)+6*QT(3)*QTT(3)+2*Q(3)*QTTT(3))/Q(1)/2+3.E0/2.E0*(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)**2*QT(1)-3*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**3*QT(1)**2+3.E0/2.E0*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QTT(1)+3*(Q(2)**2+Q(3)**2)/Q(1)**4*QT(1)**3-3*(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)*QTT(1)+(Q(2)**2+Q(3)**2)/Q(1)**2*QTTT(1)/2) 
					FS2 = 6*QT(3)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2-3*QTT(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+QTTT(3)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))
					FS3 = FS2+3*QTT(3)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))
					FS4 = FS3-6*QT(3)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)
					FS1 = FS4-3*QT(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)+Q(3)/Q(1)*(QTTT(4)+(gm-1)*(QTTT(4)-(6*QT(2)*QTT(2)+2*Q(2)*QTTT(2)+6*QT(3)*QTT(3)+2*Q(3)*QTTT(3))/Q(1)/2+3.E0/2.E0*(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)**2*QT(1)-3*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**3*QT(1)**2+3.E0/2.E0*(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QTT(1)+3*(Q(2)**2+Q(3)**2)/Q(1)**4*QT(1)**3-3*(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)*QTT(1)+(Q(2)**2+Q(3)**2)/Q(1)**2*QTTT(1)/2))
					FS2 = FS1-3*Q(3)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QTT(1)-Q(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTTT(1)-6*Q(3)/Q(1)**4*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**3
					FS3 = FS2+6*Q(3)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)*QTT(1)
					F_DTIME(4,4) = FS3-3*Q(3)/Q(1)**2*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))*QT(1)+6*Q(3)/Q(1)**3*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)**2+3*QT(3)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))

				END IF 
				
			END IF 	
		
		END IF 
		
		! OUTPUT 
		
		DO i = 1,M 		
			DO j = 1,NVARS
			    IF ( QorF .EQ. 0 ) THEN 
					QF_DTIME_OUT((i-1)*NVARS+j) = Q_DTIME(i,j) 
				ELSE
					QF_DTIME_OUT((i-1)*NVARS+j) = F_DTIME(i,j) 
				END IF
			END DO
		END DO 

	END SUBROUTINE CAUCHY_KOWA_FORT
	

 END MODULE ADER_FORTRAN


