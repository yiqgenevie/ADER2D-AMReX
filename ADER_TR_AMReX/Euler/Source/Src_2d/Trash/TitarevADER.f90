
module TitarevADER 

! *************************************************************************************
! V.A. Titarev ADER MODULE 

!  Finite volume flux-expansion ADER3 code
!  Use HLLC flux as the building block
!  Transmissive, reflective or periodic boundary conditions
!  Mesh indexes: i=1,nx; j=1,ny like in the scalar case

implicit none 

	REAL(8), PARAMETER ::  gamma = 1.4	
	REAL(8) :: EPS = 1D-6
	REAL(8), parameter :: pi= 3.141592653589793

public :: WENOX
public :: WENOY

contains  

 SUBROUTINE WENO1(U1D,UL,UR,ULX,URX,ULXX,URXX,H)
  REAL(8) U1D(-2:3),h,u0,u1,u2
  Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3,AL0,AL1,AL2,M0,M1,M2
  REAL(8) UL,UR,ULX,URX,ULXX,URXX,ULXXX,URXXX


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

   u0 = (U1D(2) - 2*U1D(+1) + U1D(0)  )
   u1 = (U1D(1) - 2*U1D(0)   + U1D(-1))
   u2 = (U1D(0)   - 2*U1D(-1) + U1D(-2))  
   ULXX =  (M0*u0 + M1*u1 + M2*u2)/H**2; 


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

   u1 = (U1D(+2) - 2*U1D(+1) + U1D(0) )
   u2 = (U1D(+1) - 2*U1D(0)   + U1D(-1))
   u0 = (U1D(+3) - 2*U1D(+2) + U1D(+1))
   URXX =  (M0*u0 + M1*u1 + M2*u2)/H**2; 

 END SUBROUTINE WENO1

 ! Purpose:  values of u(x) at -h/(2DSQRT(3)) and  h/(2DSQRT(3)) for cell (-h,h)
 ! Use i-2,i-1,i,i+1,i+2

 SUBROUTINE WENO2(Vector,Q1,Q2,Q1X,Q2X,Q1XX,Q2XX,H,num)
  Integer num
  Real(8) vector(-2:2),Q1,Q2,Q1X,Q2X,Q1XX,Q2XX,H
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
     !  the XX derivative
     u0 =  (   Vector(0) - 2*Vector(1)  +  Vector(2))
     u1 = -( 2*Vector(0) -   Vector(1)  -  Vector(-1))
     u2 =  (   Vector(0) - 2*Vector(-1) +  Vector(-2))
     Q1XX = (M0*U0+M1*U1+M2*U2)/h**2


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
    !  the XX derivative
    u0 = (Vector(0)-2*Vector(1)+Vector(2))
    u1 = -(2*Vector(0)-Vector(1)-Vector(-1))
    u2 = (Vector(0)-2*Vector(-1)+Vector(-2))
    Q2XX = (M0*U0+M1*U1+M2*U2)/h**2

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
     !  the x derivative
     u0 = -(9*Vector(0)-12*Vector(1)+3*Vector(2)+DSQRT(3.D0)*Vector(0)-2*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6
     u1 = -(3*Vector(-1)-3*Vector(1)-2*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6
     u2 = (9*Vector(0)-12*Vector(-1)+3*Vector(-2)-DSQRT(3.D0)*Vector(0)+2*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6
     Q1X = (M0*U0+M1*U1+M2*U2)/h

     Q1XX = 0.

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
     !  the XX derivative
     Q2XX = 0.

	 Case(0)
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
     Q1X =  0.
     Q1XX = 0.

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
    Q2X= 0.
    !  the XX derivative
    Q2XX = 0.
	END SELECT
 END SUBROUTINE WENO2


 Subroutine WENOX( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
   bind(C, name="WENOX")
   
   integer i1,i2,k,cnt,p,l,ix,iy   
   REAL(8) Q1,Q2
   REAL(8) CharV(1:4,-2:3,-2:2)
   ! matrix of  right eigenvectors
   REAL(8) RV(1:4,1:4)
   ! matrix of  left eigenvectors
   REAL(8) LV(1:4,1:4) ! ID(1:4,1:4)
   REAL(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
   REAL(8) VVV(1:4),U1D(-2:3)
   REAL(8) VecL(-2:2),VecR(-2:2), VecXL(-2:2),VecXR(-2:2), VecXXL(-2:2),VecXXR(-2:2)
   REAL(8) s1,s2  
   
   ! Defined by me 
   REAL(8) G8 
   double precision, intent(in) :: state(1:120)
                               
   double precision :: CONSERV(1:4,-2:3,-2:2) 
   REAL(8) :: dx,dy 
   REAL(8), DIMENSION(2,1:4) :: V_XL,V_XR,VX_XL,VX_XR,VY_XL,VY_XR,VXX_XL,VXX_XR,VXY_XL,VXY_XR,VYY_XL,VYY_XR	
   REAL(8), DIMENSION(2,1:4) :: V_YL,V_YR,VX_YL,VX_YR,VY_YL,VY_YR,VXX_YL,VXX_YR,VXY_YL,VXY_YR,VYY_YL,VYY_YR
   REAL(8) :: QLWENO(1:6,1:2,1:4), QRWENO(1:6,1:2,1:4)
   
   REAL(8), intent(out) :: QL_OUTPUT(1:48), QR_OUTPUT(1:48) 

   ! define the averaged state Us,VS,VTotS,As
   G8 = gamma-1.d0 
   
   !copy back 
   
   do i2 = 0,4
	do i1 = 0,5
	 do k = 1,4
		CONSERV(k,i1-2,i2-2) = state(4*6*i2 + 4*i1 + k )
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
	   CALL WENO1(U1D,VECL(K),VECR(K),VECXL(K),VECXR(K),VECXXL(K),VECXXR(K),dx)
	Enddo
 
    ! Now WENO reconstruction in y direction

    ! first apply to extrapolated values
    CALL WENO2(VecL,V_XL(1,L),V_XL(2,L),VY_XL(1,L),VY_XL(2,L),VYY_XL(1,L),VYY_XL(2,L),dy,2)
	! next to x direvative
    CALL WENO2(VecXL,VX_XL(1,L),VX_XL(2,L),VXY_XL(1,L),VXY_XL(2,L),S1,S2,dy,1)
	! finally to xx direvative
    CALL WENO2(VecXXL,VXX_XL(1,L),VXX_XL(2,L),S1,S2,S1,S2,dy,0)

    CALL WENO2(VecR,V_XR(1,L),V_XR(2,L),VY_XR(1,L),VY_XR(2,L),VYY_XR(1,L),VYY_XR(2,L),dy,2)
	! next to x direvative
    CALL WENO2(VecXR,VX_XR(1,L),VX_XR(2,L),VXY_XR(1,L),VXY_XR(2,L),S1,S2,dy,1)
	! finally to xx direvative
    CALL WENO2(VecXXR,VXX_XR(1,L),VXX_XR(2,L),S1,S2,S1,S2,dy,0)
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

   Do k=1,4
     VVV(K) = VXX_XL(L,1)*RV(K,1) + VXX_XL(L,2)*RV(K,2)+  VXX_XL(L,3)*RV(K,3) + VXX_XL(L,4)*RV(K,4)
   Enddo
   VXX_XL(L,:) = VVV

   Do k=1,4
     VVV(K) = VXY_XL(L,1)*RV(K,1) + VXY_XL(L,2)*RV(K,2)+  VXY_XL(L,3)*RV(K,3) + VXY_XL(L,4)*RV(K,4)
   Enddo
   VXY_XL(L,:) = VVV

   Do k=1,4
     VVV(K) = VYY_XL(L,1)*RV(K,1) + VYY_XL(L,2)*RV(K,2)+  VYY_XL(L,3)*RV(K,3) + VYY_XL(L,4)*RV(K,4)
   Enddo
   VYY_XL(L,:) = VVV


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

   Do k=1,4
     VVV(K) = VXX_XR(L,1)*RV(K,1) + VXX_XR(L,2)*RV(K,2)+  VXX_XR(L,3)*RV(K,3) + VXX_XR(L,4)*RV(K,4)
   Enddo
   VXX_XR(L,:) = VVV

   Do k=1,4
     VVV(K) = VXY_XR(L,1)*RV(K,1) + VXY_XR(L,2)*RV(K,2)+  VXY_XR(L,3)*RV(K,3) + VXY_XR(L,4)*RV(K,4)
   Enddo
   VXY_XR(L,:) = VVV

   Do k=1,4
     VVV(K) = VYY_XR(L,1)*RV(K,1) + VYY_XR(L,2)*RV(K,2)+  VYY_XR(L,3)*RV(K,3) + VYY_XR(L,4)*RV(K,4)
   Enddo
   VYY_XR(L,:) = VVV
      
   !OUTPUT 
   
   QLWENO(1,:,:) = V_XL 
   QLWENO(2,:,:) = VX_XL 
   QLWENO(3,:,:) = VY_XL 
   QLWENO(4,:,:) = VXX_XL 
   QLWENO(5,:,:) = VXY_XL 
   QLWENO(6,:,:) = VYY_XL 
   
   QRWENO(1,:,:) = V_XR 
   QRWENO(2,:,:) = VX_XR 
   QRWENO(3,:,:) = VY_XR 
   QRWENO(4,:,:) = VXX_XR 
   QRWENO(5,:,:) = VXY_XR 
   QRWENO(6,:,:) = VYY_XR  
   
   do cnt = 1,6
    do p = 0,1
     do k = 0,3
	  QL_OUTPUT(cnt + 6*2*k + 6*p ) = QLWENO(cnt,p+1,k+1) 
	  QR_OUTPUT(cnt + 6*2*k + 6*p ) = QRWENO(cnt,p+1,k+1) 
     end do
    end do
   end do

   ENDDO
   
  End subroutine WENOX
  
  ! WENO Y SUBROUTINE 
  
  Subroutine WENOY( state, dx, dy, QL_OUTPUT, QR_OUTPUT ) &
   bind(C, name="WENOY")
   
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
   REAL(8), DIMENSION(2,1:4) :: V_XL,V_XR,VX_XL,VX_XR,VY_XL,VY_XR,VXX_XL,VXX_XR,VXY_XL,VXY_XR,VYY_XL,VYY_XR	
   REAL(8), DIMENSION(2,1:4) :: V_YL,V_YR,VX_YL,VX_YR,VY_YL,VY_YR,VXX_YL,VXX_YR,VXY_YL,VXY_YR,VYY_YL,VYY_YR
   REAL(8) :: QLWENO(1:6,1:2,1:4), QRWENO(1:6,1:2,1:4)
   
   REAL(8), intent(out) :: QL_OUTPUT(1:48), QR_OUTPUT(1:48) 
   
   G8 = gamma-1.d0 

   ! define the averaged state Us,VS,VTotS,As
   ! for the purpose of projections SWAP  u and v
   
   do i2 = 0,4
	do i1 = 0,5
	 do k = 1,4
		CONSERV(k,i2-2,i1-2) = state(4*6*i2 + 4*i1 + k )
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
	   CALL WENO1(U1D,VECL(K),VECR(K),VECYL(K),VECYR(K),VECYYL(K),VECYYR(K),dy)
	Enddo

    ! Now WENO reconstruction in y direction

    ! first apply to extrapolated values
    CALL WENO2(VecL,V_YL(1,L),V_YL(2,L),VX_YL(1,L),VX_YL(2,L),VXX_YL(1,L),VXX_YL(2,L),dx,2)
    ! NEXTt apply to derivatives
    CALL WENO2(VecYL,VY_YL(1,L),VY_YL(2,L),VXY_YL(1,L),VXY_YL(2,L),S1,S2,dx,1)
    CALL WENO2(VecYYL,VYY_YL(1,L),VYY_YL(2,L),S1,S2,S1,S2,dx,0)

    CALL WENO2(VecR,V_YR(1,L),V_YR(2,L),VX_YR(1,L),VX_YR(2,L),VXX_YR(1,L),VXX_YR(2,L),dx,2)
    ! NEXTt apply to derivatives
    CALL WENO2(VecYR,VY_YR(1,L),VY_YR(2,L),VXY_YR(1,L),VXY_YR(2,L),S1,S2,dx,1)
    CALL WENO2(VecYYR,VYY_YR(1,L),VYY_YR(2,L),S1,S2,S1,S2,dx,0)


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

   Do k=1,4
     VVV(K) = VXX_YL(L,1)*RV(K,1) + VXX_YL(L,2)*RV(K,2)+ VXX_YL(L,3)*RV(K,3) + VXX_YL(L,4)*RV(K,4)
   Enddo
   VXX_YL(L,1) = VVV(1)
   VXX_YL(L,2) = VVV(3)
   VXX_YL(L,3) = VVV(2)
   VXX_YL(L,4) = VVV(4)

   Do k=1,4
     VVV(K) = VXY_YL(L,1)*RV(K,1) + VXY_YL(L,2)*RV(K,2)+ VXY_YL(L,3)*RV(K,3) + VXY_YL(L,4)*RV(K,4)
   Enddo
   VXY_YL(L,1) = VVV(1)
   VXY_YL(L,2) = VVV(3)
   VXY_YL(L,3) = VVV(2)
   VXY_YL(L,4) = VVV(4)

   Do k=1,4
     VVV(K) = VYY_YL(L,1)*RV(K,1) + VYY_YL(L,2)*RV(K,2)+ VYY_YL(L,3)*RV(K,3) + VYY_YL(L,4)*RV(K,4)
   Enddo
   VYY_YL(L,1) = VVV(1)
   VYY_YL(L,2) = VVV(3)
   VYY_YL(L,3) = VVV(2)
   VYY_YL(L,4) = VVV(4)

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

   Do k=1,4
     VVV(K) = VXX_YR(L,1)*RV(K,1) + VXX_YR(L,2)*RV(K,2)+ VXX_YR(L,3)*RV(K,3) + VXX_YR(L,4)*RV(K,4)
   Enddo
   VXX_YR(L,1) = VVV(1)
   VXX_YR(L,2) = VVV(3)
   VXX_YR(L,3) = VVV(2)
   VXX_YR(L,4) = VVV(4)

   Do k=1,4
     VVV(K) = VXY_YR(L,1)*RV(K,1) + VXY_YR(L,2)*RV(K,2)+ VXY_YR(L,3)*RV(K,3) + VXY_YR(L,4)*RV(K,4)
   Enddo
   VXY_YR(L,1) = VVV(1)
   VXY_YR(L,2) = VVV(3)
   VXY_YR(L,3) = VVV(2)
   VXY_YR(L,4) = VVV(4)

   Do k=1,4
     VVV(K) = VYY_YR(L,1)*RV(K,1) + VYY_YR(L,2)*RV(K,2)+ VYY_YR(L,3)*RV(K,3) + VYY_YR(L,4)*RV(K,4)
   Enddo
   VYY_YR(L,1) = VVV(1)
   VYY_YR(L,2) = VVV(3)
   VYY_YR(L,3) = VVV(2)
   VYY_YR(L,4) = VVV(4)
   ENDDO
   
   !OUTPUT 
   
   QLWENO(1,:,:) = V_YL 
   QLWENO(2,:,:) = VX_YL 
   QLWENO(3,:,:) = VY_YL 
   QLWENO(4,:,:) = VXX_YL 
   QLWENO(5,:,:) = VXY_YL 
   QLWENO(6,:,:) = VYY_YL 
   
   QRWENO(1,:,:) = V_YR 
   QRWENO(2,:,:) = VX_YR 
   QRWENO(3,:,:) = VY_YR 
   QRWENO(4,:,:) = VXX_YR 
   QRWENO(5,:,:) = VXY_YR 
   QRWENO(6,:,:) = VYY_YR  
   
   do cnt = 1,6
    do p = 0,1
     do k = 0,3
	  QL_OUTPUT(cnt + 6*2*k + 6*p ) = QLWENO(cnt,p+1,k+1) 
	  QR_OUTPUT(cnt + 6*2*k + 6*p ) = QRWENO(cnt,p+1,k+1) 
     end do
    end do
   end do


  End subroutine WENOY

 END module  TitarevADER


!void WENOX( double*, const amrex_real*, const amrex_real*, 
!double*, double* ) ;
!void WENOY( double*, const amrex_real*, const amrex_real*, 
!double*, double* ) ;
