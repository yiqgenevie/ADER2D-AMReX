

! *************************************************************************************
! Programmer V.A. Titarev

module ADER3_TITAREV 

!  Finite volume flux-expansion ADER3 code
!   Use HLLC flux as the building block
!  Transmissive, reflective or periodic boundary conditions
!  Mesh indexes: i=1,nx; j=1,ny like in the scalar case

!  Last update:  01/01/2004

 IMPLICIT NONE

 ! number of cells
 Integer, parameter ::  Nx = 64, Ny = NX

 ! Exact Riemann solver = 0
 ! Hllc = 1
 ! MUSTA (2 stages) = 2 (zero stage is FORCE)
 Integer, parameter ::  FluxType = 0

 REAL(8) :: TIME = 10.d0

 REAL(8) ::  CFL = 0.45d0

! Declaration of initial condition 
! ICTYPE = 1 :  EXPLOSION  test problem
! ICTYPE = 2 :  VORTEX  EVOLUTION  test problem

 Integer, parameter :: ICTYPE = 2

! Declaration of boundary condition 
! BCType = 1 : transmissive
! BCType = 2 : reflecive
! bctype = 3 : periodic
 Integer, parameter :: BCTYPE = 3

 Integer, Parameter ::  OutFreq  = 100000	
 Integer, Parameter ::  PLOTFreq = 100000

 REAL(8), PARAMETER ::  Lx = -5.d0, Rx = 5.d0 , Hx = (Rx-LX)/Nx
 REAL(8), PARAMETER ::  Ly = -5.d0, Ry = 5.d0 , Hy = (Ry-LY)/Ny

 REAL(8), PARAMETER ::  gamma = 1.4d0


 ! Vector of conservative variables CSV(rho,rhou,rhov,E) 
 ! First  index: RK stage
 ! Second index: conservative variable
 ! Third and forth: i,j - spatial coordinates
 ! and Primitive variables, PV = (rho,u,v,P,C)
 REAL(8)   CSV(1:4,-4:nx+5, -4:ny+5),  PV(1:5,1:nx,1:ny)
 REAL(8)   FX(1:4,0:nx,1:ny),     FY(1:4,1:nx,0:ny)

 ! Boundary extrapolated values
 ! for fluxes in x direction: Q(i+1/2,j) 
 REAL(8), DIMENSION(2,1:4,0:nx,1:ny) :: Q_XL,Q_XR,QX_XL,QX_XR,QY_XL,QY_XR,QXX_XL,QXX_XR,QXY_XL,QXY_XR,QYY_XL,QYY_XR

 ! for fluxes in y direction: Q(i,    j+1/2) 
 REAL(8), DIMENSION(2,1:4,1:nx,0:ny) :: Q_YL,Q_YR,QX_YL,QX_YR,QY_YL,QY_YR,QXX_YL,QXX_YR,QXY_YL,QXY_YR,QYY_YL,QYY_YR

 REAL(8) FluxTotal(1:4,1:nx,1:ny)
 REAL(8) :: EPS = 1.0D-6


 REAL(8), parameter :: pi= 3.141592653589793d0

 REAL(8) DT,T_
 INTEGER I, IT,j,k
 REAL(8) g1,g2,g3,g4,g5,g6,g7,g8
 ! left states for the Riemann solver
 REAL(8) DL,PL,UL,VL,CL,EL
 ! right states for the Riemann solver
 REAL(8) DR,UR,VR,PR,CR,ER
 ! wave speeds
 REAL(8) SL,SM,SR
 ! star values of velocity and pressure
 Real(8)  UM,PM

 REAL(8) EnKin, FHLLC(1:4)

 ! Compiting  Time  for the whole run
 REAL(4) Time_total
! Compiting  Time  for the reconstruction
 REAL(4) Time_rec
! Compiting  Time  for the flux computation
 REAL(4) Time_flux

 ! Error in conservative variables
 REAL(8) Error0(1:4),Error1(1:4)

	
 public :: ADER3_MAIN_TITAREV
 
CONTAINS 

 SUBROUTINE ADER3_MAIN_TITAREV(DUMMY) & 
 bind(C, name="ADER3_MAIN_TITAREV")

!-------------------------- START THE PROGRAM--------------------------
 
 INTEGER, INTENT(INOUT) :: DUMMY
 INTEGER :: I, J 
  
 ! initialise of variables, grid etc
  CALL INITALL
 ! If (ictype .eq. 2 .or. ictype .eq. 3) Call VortexExact
  
! Call Output

  PRINT*
  PRINT*,' Finite volume ADER3 scheme' 
  T_=0.D0
  Write(*,'(a,f8.2)') '   Output time     ',time
  Write(*,'(a,i4 )')  '   Number of cells ',nx
  Write(*,'(a,f6.4)') '   Cell size       ',hx

  Time_total = SECNDS(0.0)


 ! START TIME CYCLE
 IT=0
 DO  !
 Call TimeStep 
 CALL SOLVE
 print*, "ADER3 TITAREV TIME = ", T_ 
 ! advance time and time counter
 T_ = T_  + DT
 IT = IT+1

 IF ( MOD(IT,OutFreq) ==0) PRINT*,' it= ',it,'  t= ',T_

! check whether we reached the output time
 IF ( ABS(T_ - TIME)/TIME .LE. 1D-5) GOTO 101
 ! IF ( MOD(IT,PLOTFreq) .EQ. 0) Call OutputTecplot

 ENDDO
  
  101 CONTINUE
  
  !DO I=1,NX
  !DO J=1,NY
	!PRINT*, " I = ", I, "J = ", J, "DENS = ", CSV(1,I,J) 
  !END DO 
  !END DO 
  
  
  PRINT*," I HAVE REACHED THE FINAL TIME = ", T_
  PRINT*,' THE END'

  Print*,' Number of time steps : ',it

  Time_total = SECNDS(time_total)


 Write(*,'(A,F7.3,2x,a)')   ' It took            ',time_total/60, 'mins to run.'
 Write(*,'(A,2(F7.3,2x,a))')' Reconstruction     ',time_rec/60,  'mins. ',time_rec/time_total,' %'
 Write(*,'(A,2(F7.3,2x,a))')' Flux evaluation    ',time_flux/60, 'mins. ',time_flux/time_total,' %'
 Write(1,'(A,2(F7.3,2x,a))')' Rest               ',(time_total-time_flux-time_rec)/60, 'mins. ',(time_total-time_flux-time_rec)/time_total,' %'
 
 Open(1,file='time.txt')

 Write(1,'(A,F7.3,2x,a)')   ' It too             ',time_total/60, 'mins to run.'
 Write(1,'(A,2(F7.3,2x,a))')' Reconstruction     ',time_rec/60,  'mins. ',time_rec/time_total,' %'
 Write(1,'(A,2(F7.3,2x,a))')' Flux evaluation    ',time_flux/60, 'mins. ',time_flux/time_total,' %'
 Write(1,'(A,2(F7.3,2x,a))')' Rest               ',(time_total-time_flux-time_rec)/60, 'mins. ',(time_total-time_flux-time_rec)/time_total,' %'

 
 Write(1,'(A,F7.2)')' Output time        ',time
 write(1,*)'  CFL = ',CFL

 Write(1,'(A,i4,a,i4)')'   nx = ',nx,' ny = ',ny


 if (ictype .eq. 2  .or. ictype .eq. 3) then
  Call VortexError
  ERROR1 = ERROR1 !/(RX-LX)/(RY-LY)
  Write(1,*)'  Density error:'
  write(1,'(2(a,e11.4))')' maximum norm:', Error0(1), '   integral norm:', Error1(1)
  write(1,'(2X,I4,2(4X,E11.4))')NX,Error0(1),Error1(1)
  Write(*,*)'  Density error:'
  write(*,'(2(a,e11.4))')' maximum norm:', Error0(1),'   integral norm:', Error1(1)
 Endif

 close(1)

 !Call Output

 OPEN(UNIT = 111, FILE = 'rho.dat', STATUS = 'UNKNOWN')
 WRITE(111,*)'TITLE="Density" '
 WRITE(111,*)'VARIABLES="X" "Y" "D"'
 !Call OutPutTecplot
 Close(111)
 
 read*
 
 END SUBROUTINE ADER3_MAIN_TITAREV

  SUBROUTINE  Output
  
  
  integer i,j
  REAL(8) Y

  101 format(7(2x,F8.3))
  open(1,file='res.dat')
  do i=1,nx
  do j=1,ny
   write(1,101)LX+i*hx-hx/2.d0,LY+j*hy-hy/2.d0,PV(1,i,j),PV(2,i,j),PV(3,i,j),PV(4,i,j)
  enddo
  enddo
  close(1)


 202 format(6(2x,e11.4))
 open(1,file='1d.dat')
  WRITE(1,*)'       X             RHO          U          P       T'
  j=(ny-1)/2+1
  Y = LY+j*hy-hy/2.d0
  do i=1,nx
   write(1,202) LX+i*hx -hx/2.d0,PV(1,i,j),PV(2,i,j),PV(4,i,j),PV(4,i,j)/PV(1,i,j)/(GAMMA-1.d0)
  enddo
 close(1)
 End subroutine   
  


  SUBROUTINE TimeStep	  
   REAL(8) frac,sx,sy

   frac = 1.0d+9

   do j=1,ny
   Do i=1,nx
    sx =  abs(PV(2,i,j)) + PV(5,i,j)
    sy =  abs(PV(3,i,j)) + PV(5,i,j)
    frac = min(frac, hx/SX,hy/SY)
   Enddo
   enddo

  ! set time step
   Dt = MIN(CFL*frac, TIME-T_)
   !IF ( IT<10)  Then
    ! Dt = MIN(0.1*CFL*frac, TIME-T_)
   !Else
     !Dt = MIN(CFL*frac, TIME-T_)
   !Endif

  END SUBROUTINE



 Subroutine OutPutTecplot
    Integer i,j
	REAL(8) x,y
  
     55 Format (2x,F6.2,2(2x,F6.3))
     WRITE(111,*)'ZONE ',',I=',nx, ',J=',ny,',F="POINT"'
    
     DO  J = 1,ny
         DO  I = 1,nx
		    x = LX+i*hx-hx/2.d0
			y = LY+j*hy-hy/2.d0
			! density
            WRITE(111,55)X,Y,PV(1,i,j)
		 Enddo
     Enddo

 End subroutine



  Subroutine Update
   Integer i,j,k
  
   Do i=1,nx
   Do j=1,ny
    Do k=1,4
     FluxTotal(K,i,j) = - (FX(K,i,j) - FX(K,i-1,j))/hx - (FY(K,i,j) - FY(K,i,j-1))/hy
    Enddo
   Enddo
   Enddo

   Do i=1,nx
   Do j=1,ny
    Do k=1,4
       CSV(K,i,j)  =  CSV(K,i,j)  + Dt*FluxTotal(K,i,j)
    Enddo
   Enddo 
   Enddo

  End subroutine

   SUBROUTINE FLUEVALX(CS, FLUX)

!    Purpose: to compute flux vector components FLUX(K) given the
!             components U(K) of the vector of conserved variables
!
!     Declaration of variables
!
      REAL(8)   CS(4), FLUX(4), D, U, V, P, E
!
!     Compute physical variables
      D = CS(1)
      U = CS(2)/D
      V = CS(3)/D
      P = G8*(CS(4) - 0.5d0*D*U*U- 0.5d0*D*V*V)
      E = CS(4)
!     Compute fluxes

      FLUX(1) = D*U
      FLUX(2) = D*U*U + P
      FLUX(3) = D*U*V
      FLUX(4) = U*(E + P)
   END subroutine


   SUBROUTINE FLUEVALY(CS, FLUX)
      REAL(8)   CS(4), FLUX(4), D, U, V, P, E
!
!     Compute physical variables
      D = CS(1)
      U = CS(2)/D
      V = CS(3)/D
      P = G8*(CS(4) - 0.5d0*D*U*U- 0.5d0*D*V*V)
      E = CS(4)
!     Compute fluxes

      FLUX(1) = D*V
      FLUX(2) = D*V*U
      FLUX(3) = D*V*V + P
      FLUX(4) = V*(E + P)
   END subroutine


 Subroutine Q0(x,y,Q)
  REAL(8) x,y,Q(1:4)
  REAL(8) U1,U2,U3,r0,x0,y0,r
  REAL(8) :: ep = 5.d0
  REAL(8) temp,u,v,d,E,ent,s,exponential1, exponential2


 Select case(ictype)
 case(1)

  ! Explosion
   x0 =	(Rx+LX)/2.d0
   y0 = (Ry+LY)/2.d0

!   R0  = min(max(Rx,ABS(LX)),max(Ry,ABS(LY)))/5

   R0 = 0.4d0

   r = (x-x0)**2.d0 + (y-y0)**2.d0
   r = DSQRT(r)

   ! Set similar density but much smaller temperature

   if ( r .le. r0) then
!  if ( ABS(y) .le. r0) then
    Q(1)  = 1.d0
    Q(2)  = 1.0d-10
    Q(3)  = 1.0d-10
    Q(4)  = Q(1)/(gamma-1.d0)
   else
    Q(1)  = 0.125d0
    Q(2)  = 1.0d-10
    Q(3)  = 1.0d-10
    Q(4)  = 0.1d0/(gamma-1.d0)
   endif

! Q(1)  = 1.;   Q(2)  = 1d-10;   Q(3)  = 1d-10;   Q(4)  = Q(1)/(gamma-1);


 Case(2)

  S = RX-LX

  101 CONTINUE
  IF ( X .LE. LX) THEN
   X = X + S
   GOTO 101
  ENDIF

  IF ( X > RX) THEN
   X = X - S
   GOTO 101
  ENDIF

  S = RY-LY

  102 CONTINUE
  IF ( Y .LE. LY) THEN
   Y = Y + S
   GOTO 102
  ENDIF
  IF ( Y > RY) THEN
   Y = Y - S
   GOTO 102
  ENDIF
	
  ! Vortex
  ! Uniform flow with u=v=1, T=1, rho=1
  ! velocity

  x0 = (Rx+LX)/2.d0
  y0 = (Ry+LY)/2.d0

  R = DSQRT( (x-x0)**2.d0 + (y-y0)**2.d0)
  exponential1 = exp(0.5d0*(1.d0-r**2.d0))
  u = 1.d0 + (0.5d0*ep/pi)*exponential1*(-y+y0)
  v = 1.d0 + (0.5d0*ep/pi)*exponential1*(+x-x0)
  exponential2 = dexp(1.d0-r**2.d0)
  Temp = 1.d0 - (gamma-1.d0)*ep*ep*exponential2/(8.d0*gamma*pi**2.d0)
  D = Temp**(1.d0/(gamma-1.d0))
  Ent = D*Temp/D**(gamma)
  
  Q(1) = D
  Q(2) = D*U
  Q(3) = D*V
  Q(4) = 0.5d0*D*U**2.d0 + 0.5d0*D*V**2.d0 + D*Temp/(gamma-1.d0)


 case default
  print*,' Error'
  read*
  stop
 end select
 End subroutine


 Subroutine SetBC
  integer j
  integer refl

  Select case(bctype)


  case(1,2)

   ! Reflective or transmissive boundaries

  if (bctype .eq. 1) refl = 1
  if (bctype .eq. 2) refl = -1  


  ! Hotizontal sweep
  do j=1,ny

   ! left boundary
   Do i=0,-4,-1    
    CSV(1,i,j) =      CSV(1, abs(i)+1, j)
    CSV(2,i,j) = Refl*CSV(2, abs(i)+1, j);   
    CSV(3,i,j) =      CSV(3, abs(i)+1, j);   
    CSV(4,i,j) =      CSV(4, abs(i)+1, j);   
   Enddo
   ! right boundary   
   Do i=1,4
    CSV(1,nx+i,j) =      CSV(1, nx-i+1, j)
    CSV(2,nx+i,j) = Refl*CSV(2, nx-i+1, j);   
    CSV(3,nx+i,j) =      CSV(3, nx-i+1, j);   
    CSV(4,nx+i,j) =      CSV(4, nx-i+1, j);   
   Enddo
 Enddo

   ! Y BOUNDARY
  do i=1,nx
  ! bottom boundary
   Do j=0,-4,-1
    CSV(1, i,j) =      CSV(1, i,abs(j)+1)   
    CSV(2, i,j) =      CSV(2, i,abs(j)+1)   
    CSV(3, i,j) = Refl*CSV(3, i,abs(j)+1)
    CSV(4, i,j) =      CSV(4, i,abs(j)+1)
   Enddo

   ! top boundary
   Do j=1,4
   CSV(1,i,ny+j) =      CSV(1, i,ny-j+1);   
   CSV(2,i,ny+j) =      CSV(2, i,ny-j+1);   
   CSV(3,i,ny+j) = Refl*CSV(3, i,ny-j+1);   
   CSV(4,i,ny+j) =      CSV(4, i,ny-j+1);   
   Enddo
 Enddo

  Case(3)

  ! PERIODIC BOUNDARIES  FOR THE VORTEX EVOLUTION TEST PROBLEM

  ! Horizontal sweep
   do j=1,ny
     do  i=-4,0
        do k=1,4
         CSV(k, i,j) = CSV(k, i+nx,j);     
	    enddo
	  enddo
     do  i=nx+1,nx+5
        do k=1,4
         CSV(k, i,j) = CSV(k, i-nx,j);     
	    enddo
	  enddo
     enddo  

   ! Vertical sweep
  do i=1,nx
   do j=-4,0
   do k=1,4
    CSV(k, i,j) = CSV(k, i,j+ny)
   enddo
   enddo   
   do j=ny+1,ny+5
   do k=1,4
    CSV(k, i,j) = CSV(k, i,j-ny)
   enddo
   enddo
   enddo  
   
   
     

   ! Repeat with total area

   do j=-4,ny+5
     do  i=-4,0
        do k=1,4
         CSV(k, i,j) = CSV(k, i+nx,j);     
	    enddo
	  enddo
     do  i=nx+1,nx+5
        do k=1,4
         CSV(k, i,j) = CSV(k, i-nx,j);     
	    enddo
	  enddo
     enddo  

   ! Vertical sweep
  do i=-4,nx+5
   do j=-4,0
   do k=1,4
    CSV(k, i,j) = CSV(k, i,j+ny)
   enddo
   enddo   
   do j=ny+1,ny+5
   do k=1,4
    CSV(k, i,j) = CSV(k, i,j-ny)
   enddo
   enddo
   enddo   
   
   
   
   ! MINE BCS 
   
   !do i = -4,0    
	!do j = -4,0 
	!	do k=1,4
    !     CSV(k, i,j) = CSV(k, nx+i,ny+j);     
	 !   enddo	
	!end do   
   !end do
   
   !do i = -4,0    
	!do j = ny+1,ny+5 
	!	do k=1,4
     !    CSV(k, i,j) = CSV(k, nx+i,-ny+j);     
	 !   enddo	
	!end do   
  ! end do
   
  ! do i = nx+1,nx+5    
	!do j = -4,0 
	!	do k=1,4
    !     CSV(k, i,j) = CSV(k, -nx+i,ny+j);     
	!    enddo	
	!end do   
  ! end do
   
   !do i = nx+1,nx+5    
	!do j = ny+1,ny+5 
	!	do k=1,4
    !     CSV(k, i,j) = CSV(k, -nx+i,-ny+j);     
	!    enddo	
	!end do   
   !end do

 End select

 End subroutine   



 Subroutine InitAll
  INTEGER I,J,i1,i2
  REAL(8) X,Y,x0,y0,QS(1:4)
  REAL(8) w1,w2,xgauss(4),weights(4)

   weights(1) = 0.34785484513745385735d0
   weights(2) = 0.65214515486254614265d0
   weights(3) = 0.65214515486254614265d0
   weights(4) = 0.34785484513745385735d0

   xgauss(1) =  -0.86113631159405257523d0
   xgauss(2) =  -0.33998104358485626482d0
   xgauss(3) =   0.33998104358485626482d0
   xgauss(4) =   0.86113631159405257523d0

   G1 = (gamma - 1.d0)/(2.d0*gamma)
   G2 = (gamma + 1.d0)/(2.d0*gamma)
   G3 = 2.d0*gamma/(gamma - 1.d0)
   G4 = 2.d0/(gamma - 1.d0)
   G5 = 2.d0/(gamma + 1.d0)
   G6 = (gamma - 1.d0)/(gamma + 1.d0)
   G7 = (gamma - 1.d0)/2.d0
   G8 = gamma - 1.d0
  
   

  DO I=1,Nx
  DO J=1,NY
  
  
  x0 = LX+i*hx - hx/2.d0
  y0 = LY+j*hy - hy/2.d0

 ! The Gauss Rule with 4 nodes
  Csv(:,i,j)  = 0.d0

  do i1=1,4
  do i2=1,4
     x = x0 + hx*xgauss(i1)/2.d0
     y = y0 + hy*xgauss(i2)/2.d0
    
	 CALL  Q0(x,y,QS)
	 CSV(:,i,j) = CSV(:,i,j) + QS*weights(i1)*weights(i2)/4.d0 
  enddo
  enddo
  
  print*, " x = ", x0, "y = ", y0, "rho = ", CSV(1,i,j), " mx = ", CSV(2,i,j), " my = ", CSV(3,i,j), " energy = ", CSV(4,i,j) 
     
 ENDDO
 Enddo


 Do  j=1,ny
 DO I=1,Nx
  PV(1,i,j) = CSV(1,I,j)
  PV(2,i,j) = CSV(2,I,j)/Csv(1,i,j)
  PV(3,i,j) = CSV(3,I,j)/Csv(1,i,j)
  EnKin =  0.5d0*PV(1,i,j)*(PV(2,i,j)**2.d0 + PV(3,i,j)**2.d0)
  PV(4,i,j) = (gamma-1.d0)*( CSV(4,i,j) - EnKiN)
  PV(5,i,j) = DSQRT(gamma*Pv(4,i,j)/Pv(1,i,j))
 ENDDO
 Enddo


  Time_total = 0.
  Time_rec = 0.
  Time_flux = 0.

 End subroutine



 SUBROUTINE WENO1(U1D,UL,UR,ULX,URX,ULXX,URXX,H)
  REAL(8) U1D(-2:3),h,u0,u1,u2
  Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3,AL0,AL1,AL2,M0,M1,M2
  REAL(8) UL,UR,ULX,URX,ULXX,URXX,ULXXX,URXXX


   DD0 = 3.D0/10.d0; DD1 = 3.D0/5.d0; DD2 = 1.D0/10.d0

   IPS0 = (13.D0/12.d0)*(U1d(0) - 2.d0*U1d(+1) + U1d(+2))**2.d0 +      0.25D0*(3.d0*U1d(0) - 4.d0*U1d(+1) + U1d(+2))**2.d0
   IPS1 = (13.D0/12.d0)*(U1d(-1) - 2.d0*U1d(0) + U1d(+1))**2.d0 +      0.25D0*(U1d(-1) - U1d(+1) )**2.d0
   IPS2 = (13.D0/12.d0)*(U1d(-2) - 2.d0*U1d(-1) + U1d(0))**2.d0 +      0.25D0*(U1d(-2) - 4.d0*U1d(-1) + 3.d0*U1d(0))**2.d0

   AL0 =  DD0/(eps+IPS0)**2.d0
   AL1 =  DD1/(eps+IPS1)**2.d0
   AL2 =  DD2/(eps+IPS2)**2.d0

   M0 = AL0/(AL0+AL1+AL2)
   M1 = AL1/(AL0+AL1+AL2)
   M2 = AL2/(AL0+AL1+AL2)

   u0 =  - U1D(2)   + 5.d0*U1D(+1)  +    2.d0*U1D(0)
   u1 =  - U1d(-1)  + 5.d0*U1D(0)   +    2.d0*U1D(+1)
   u2 =  2.d0*U1d(-2)  - 7.d0*U1D(-1)  +   11.d0*U1D(0)
   UL   =  (M0*U0 + M1*U1 + M2*U2)/6.d0

   u0 = (U1D(1) - U1D(0))  
   u1 = (U1D(1) - U1D(0))  
   u2 = (U1D(-2) - 3.d0*U1D(-1) + 2.d0*U1D(0))
   ULX =  (M0*u0 + M1*u1 + M2*u2)/H

   u0 = (U1D(2) - 2.d0*U1D(+1) + U1D(0)  )
   u1 = (U1D(1) - 2.d0*U1D(0)   + U1D(-1))
   u2 = (U1D(0)   - 2.d0*U1D(-1) + U1D(-2))  
   ULXX =  (M0*u0 + M1*u1 + M2*u2)/H**2.d0; 


   DD2 = 3.D0/10.d0; DD1 = 3.D0/5.d0; DD0 = 1.D0/10.d0

   IPS0 = (13.D0/12.d0)*(U1D(+1) - 2.d0*U1D(+2) + U1D(+3))**2.d0 + 0.25D0*(3.d0*U1D(+1) - 4.d0*U1D(+2) + U1D(3))**2.d0
   IPS1 = (13.D0/12.d0)*(U1D(0)  - 2.d0*U1D(+1) + U1D(2))**2.d0 +  0.25D0*(U1D(0) - U1D(2) )**2.d0
   IPS2 = (13.D0/12.d0)*(U1D(-1) - 2.d0*U1D(0)  + U1D(+1))**2.d0 + 0.25D0*(U1D(-1) - 4.d0*U1D(0) + 3.d0*U1D(+1))**2.d0

   AL0 =  DD0/(EPS+IPS0)**2.d0
   AL1 =  DD1/(EPS+IPS1)**2.d0
   AL2 =  DD2/(EPS+IPS2)**2.d0

   M0 = AL0/(AL0+AL1+AL2)
   M1 = AL1/(AL0+AL1+AL2)
   M2 = AL2/(AL0+AL1+AL2)

   u0 =    2.d0*U1D(+3)   - 7.d0*U1D(+2)   + 11.d0*U1D(+1)
   u1 =   - U1D(+2)    + 5.d0*U1D(+1)   +  2.d0*U1D(0)
   u2 =   - U1D(-1)    + 5.d0*U1D(0)     + 2.d0*U1D(+1)
   UR   =  (M0*U0 + M1*U1 + M2*U2)/6.d0

   u1 = (U1D(+1) - U1D(0))  
   u2 = (U1D(+1) - U1D(0))  
   u0 = -(U1D(+3) - 3.d0*U1D(+2) + 2.d0*U1D(+1))
   URX =  (M0*u0 + m1*u1+ M2*u2)/H

   u1 = (U1D(+2) - 2.d0*U1D(+1) + U1D(0) )
   u2 = (U1D(+1) - 2.d0*U1D(0)   + U1D(-1))
   u0 = (U1D(+3) - 2.d0*U1D(+2) + U1D(+1))
   URXX =  (M0*u0 + M1*u1 + M2*u2)/H**2.d0; 


 END SUBROUTINE

 ! Purpose:  values of u(x) at -h/(2DSQRT(3)) and  h/(2DSQRT(3)) for cell (-h,h)
 ! Use i-2,i-1,i,i+1,i+2

 SUBROUTINE WENO2(Vector,Q1,Q2,Q1X,Q2X,Q1XX,Q2XX,H,num)
  Integer num
  Real(8) vector(-2:2),Q1,Q2,Q1X,Q2X,Q1XX,Q2XX,H
  Real(8) IPS0,IPS1,IPS2,IPS3,DD0,DD1,DD2,DD3
  Real(8) U0,U1,U2,U3,M3, M2,M1,M0,AL1,AL0,AL2,AL3,g0,g1,g2,g3

    !Smoothness indicators
    IPS0 = (13.D0/12.d0)*(Vector(0)  - 2.d0*Vector(1) + Vector(2))**2.d0  + 0.25D0*(3.d0*Vector(0) - 4.d0*Vector(1) + Vector(2))**2.d0
    IPS1 = (13.D0/12.d0)*(Vector(-1) - 2.d0*Vector(0) + Vector(1))**2.d0  + 0.25D0*(Vector(-1) - Vector(1) )**2.d0
    IPS2 = (13.D0/12.d0)*(Vector(-2) - 2.d0*Vector(-1)+ Vector(0))**2.d0  + 0.25D0*(Vector(-2) - 4.d0*Vector(-1) + 3.d0*Vector(0))**2.d0

  
    Select Case(num)
	 Case(2)
    ! y = -hy/2/DSQRT(3)
    ! Compute nonlinear WENO weights
	DD2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1.d0)/1080.d0
	DD1 = 11.D0/18.D0
	DD0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0
    AL0 =  DD0/(EPS+IPS0)**2.d0
    AL1 =  DD1/(EPS+IPS1)**2.d0
    AL2 =  DD2/(EPS+IPS2)**2.d0
    M0 = AL0/(AL0+AL1+AL2)
    M1 = AL1/(AL0+AL1+AL2)
    M2 = AL2/(AL0+AL1+AL2)

	 u0 = Vector(0)+(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
	 u1 = Vector(0)-(-Vector(-1)+Vector(1))*DSQRT(3.D0)/12.d0 
	 u2 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(-1)+Vector(-2))*DSQRT(3.D0)/12.d0
     Q1 = M0*U0+M1*U1+M2*U2	
     !  the x derivative
     u0 = -(9.d0*Vector(0)-12.d0*Vector(1)+3.d0*Vector(2)+DSQRT(3.D0)*Vector(0)-2*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6.d0
     u1 = -(3.d0*Vector(-1)-3.d0*Vector(1)-2.d0*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6.d0
     u2 = (9.d0*Vector(0)-12.d0*Vector(-1)+3.d0*Vector(-2)-DSQRT(3.D0)*Vector(0)+2.d0*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6.d0
     Q1X = (M0*U0+M1*U1+M2*U2)/h
     !  the XX derivative
     u0 =  (   Vector(0) - 2.d0*Vector(1)  +  Vector(2))
     u1 = -( 2.d0*Vector(0) -   Vector(1)  -  Vector(-1))
     u2 =  (   Vector(0) - 2*Vector(-1) +  Vector(-2))
     Q1XX = (M0*U0+M1*U1+M2*U2)/h**2.d0


    ! y = hy/2/DSQRT(3)
    ! Nonlinear WENO weights
    dd0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1.d0)/1080.d0
	dd1 = 11.D0/18.D0
	dd2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0
    AL0 =  DD0/(EPS  +IPS0)**2.d0
    AL1 =  DD1/(EPS  +IPS1)**2.d0
    AL2 =  DD2/(EPS  +IPS2)**2.d0
    M0 = AL0/(AL0+AL1+AL2)
    M1 = AL1/(AL0+AL1+AL2)
    M2 = AL2/(AL0+AL1+AL2)

	u0 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
    u1 = Vector(0)-(Vector(-1)-Vector(1))*DSQRT(3.D0)/12.d0
    u2 = Vector(0)-(-3.d0*Vector(0)+4.d0*Vector(-1)-Vector(-2))*DSQRT(3.D0)/12.d0 
    Q2 = M0*U0+M1*U1+M2*U2
    ! the x derivative
    u0 = (-9.d0*Vector(0)+12.d0*Vector(1)-3.d0*Vector(2)+DSQRT(3.D0)*Vector(0)-2.d0*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6.d0
    u1 = (-3.d0*Vector(-1)+3.d0*Vector(1)-2.d0*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6.d0
    u2 = -(-9.d0*Vector(0)+12.d0*Vector(-1)-3.d0*Vector(-2)-DSQRT(3.D0)*Vector(0)+2.d0*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6.d0
    Q2X= (M0*U0+M1*U1+M2*U2)/h
    !  the XX derivative
    u0 = (Vector(0)-2*Vector(1)+Vector(2))
    u1 = -(2.d0*Vector(0)-Vector(1)-Vector(-1))
    u2 = (Vector(0)-2.d0*Vector(-1)+Vector(-2))
    Q2XX = (M0*U0+M1*U1+M2*U2)/h**2.d0

	 Case(1)
    ! y = -hy/2/DSQRT(3)
    ! Compute nonlinear WENO weights
	 DD2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1.d0)/1080.d0
	 DD1 = 11.D0/18.D0
 	 DD0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0

     AL0 =  DD0/(EPS+IPS0)**2.d0
     AL1 =  DD1/(EPS+IPS1)**2.d0
     AL2 =  DD2/(EPS+IPS2)**2.d0

     M0 = AL0/(AL0+AL1+AL2)
     M1 = AL1/(AL0+AL1+AL2)
     M2 = AL2/(AL0+AL1+AL2)

	 u0 = Vector(0)+(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
	 u1 = Vector(0)-(-Vector(-1)+Vector(1))*DSQRT(3.D0)/12.d0 
	 u2 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(-1)+Vector(-2))*DSQRT(3.D0)/12.d0
     Q1 = M0*U0+M1*U1+M2*U2	
     !  the x derivative
     u0 = -(9.d0*Vector(0)-12.d0*Vector(1)+3.d0*Vector(2)+DSQRT(3.D0)*Vector(0)-2.d0*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6.d0
     u1 = -(3.d0*Vector(-1)-3.d0*Vector(1)-2.d0*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6.d0
     u2 = (9.d0*Vector(0)-12.d0*Vector(-1)+3.d0*Vector(-2)-DSQRT(3.D0)*Vector(0)+2.d0*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6.d0
     Q1X = (M0*U0+M1*U1+M2*U2)/h

     Q1XX = 0.d0

    ! y = hy/2/DSQRT(3)
    ! Nonlinear WENO weights
     dd0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1)/1080.d0
	 dd1 = 11.D0/18.D0
	 dd2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0
     AL0 =  DD0/(EPS  +IPS0)**2.d0
     AL1 =  DD1/(EPS  +IPS1)**2.d0
     AL2 =  DD2/(EPS  +IPS2)**2.d0
     M0 = AL0/(AL0+AL1+AL2)
     M1 = AL1/(AL0+AL1+AL2)
     M2 = AL2/(AL0+AL1+AL2)
	 
	 u0 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
     u1 = Vector(0)-(Vector(-1)-Vector(1))*DSQRT(3.D0)/12.d0
     u2 = Vector(0)-(-3.d0*Vector(0)+4.d0*Vector(-1)-Vector(-2))*DSQRT(3.D0)/12.d0 
     Q2 = M0*U0+M1*U1+M2*U2
    ! the x derivative
     u0 = (-9.d0*Vector(0)+12.d0*Vector(1)-3.d0*Vector(2)+DSQRT(3.D0)*Vector(0)-2.d0*DSQRT(3.D0)*Vector(1)+DSQRT(3.D0)*Vector(2))/6.d0
     u1 = (-3.d0*Vector(-1)+3.d0*Vector(1)-2.d0*DSQRT(3.D0)*Vector(0)+DSQRT(3.D0)*Vector(-1)+DSQRT(3.D0)*Vector(1))/6.d0
     u2 = -(-9.d0*Vector(0)+12.d0*Vector(-1)-3.d0*Vector(-2)-DSQRT(3.D0)*Vector(0)+2.d0*DSQRT(3.D0)*Vector(-1)-DSQRT(3.D0)*Vector(-2))/6.d0
     Q2X= (M0*U0+M1*U1+M2*U2)/h
     !  the XX derivative
     Q2XX = 0.d0

	 Case(0)
     ! y = -hy/2/DSQRT(3)
     ! Compute nonlinear WENO weights
	 DD2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1.d0)/1080.d0
	 DD1 = 11.D0/18.D0
	 DD0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0

     AL0 =  DD0/(EPS+IPS0)**2.d0
     AL1 =  DD1/(EPS+IPS1)**2.d0
     AL2 =  DD2/(EPS+IPS2)**2.d0

     M0 = AL0/(AL0+AL1+AL2)
     M1 = AL1/(AL0+AL1+AL2)
     M2 = AL2/(AL0+AL1+AL2)

	 u0 = Vector(0)+(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
	 u1 = Vector(0)-(-Vector(-1)+Vector(1))*DSQRT(3.D0)/12.d0 
	 u2 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(-1)+Vector(-2))*DSQRT(3.D0)/12.d0
     Q1 = M0*U0+M1*U1+M2*U2	
     !  the x derivative
     Q1X =  0.d0
     Q1XX = 0.d0

    ! y = hy/2/DSQRT(3)
    ! Nonlinear WENO weights
    dd0 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)+1.d0)/1080.d0
	dd1 = 11.D0/18.D0
	dd2 = DSQRT(3.D0)*(70.d0*DSQRT(3.D0)-1.d0)/1080.d0
    AL0 =  DD0/(EPS  +IPS0)**2.d0
    AL1 =  DD1/(EPS  +IPS1)**2.d0
    AL2 =  DD2/(EPS  +IPS2)**2.d0
    M0 = AL0/(AL0+AL1+AL2)
    M1 = AL1/(AL0+AL1+AL2)
    M2 = AL2/(AL0+AL1+AL2)
	u0 = Vector(0)-(3.d0*Vector(0)-4.d0*Vector(1)+Vector(2))*DSQRT(3.D0)/12.d0
    u1 = Vector(0)-(Vector(-1)-Vector(1))*DSQRT(3.D0)/12.d0
    u2 = Vector(0)-(-3.d0*Vector(0)+4.d0*Vector(-1)-Vector(-2))*DSQRT(3.D0)/12.d0 
    Q2 = M0*U0+M1*U1+M2*U2
    ! the x derivative
    Q2X= 0.d0
    !  the XX derivative
    Q2XX = 0.d0
	END SELECT
 END SUBROUTINE

      SUBROUTINE ESTIME(PM,UM,SL,SR,SM)
!                                                                       
!     Purpose: to compute wave speed estimates for the HLLC Riemann     
!              solver using and adaptive approximate-state Riemann
!              solver including the PVRS, TRRS and TSRS solvers
!              See Section 9.5, Chapter 9 of Springer book                   
!
!
!     Declaration of variables
!  
      REAL(8)    COV,  BL,BR,CUP,GEL,GER,PM,PMAX, PMIN,PPV,PQ, &
              PTL, PTR, QMAX, QUSER, SL, SM, SR, UM
  

!  cov - covolume, set to zero here 

      cov = 0.d0

      QUSER = 2.d0
 
!     Compute guess pressure from PVRS Riemann solver
 
      CUP  = 0.25d0*(DL + DR)*(CL + CR)
      PPV  = 0.5d0*(PL + PR) + 0.5d0*(UL - UR)*CUP
      PPV  = MAX(0.0d0, PPV)
      PMIN = MIN(PL,  PR)
      PMAX = MAX(PL,  PR)
      QMAX = PMAX/PMIN
  
      IF(QMAX.LE.QUSER.AND.(PMIN.LE.PPV.AND.PPV.LE.PMAX))THEN
  
!        Select PRVS Riemann solver
 
         PM = PPV
         UM = 0.5d0*(UL + UR) + 0.5d0*(PL - PR)/CUP 
  
      ELSE
 
         BL = 1.d0 - COV*DL
         BR = 1.d0 - COV*DR
 
         IF(PPV.LT.PMIN)THEN
 
!           Select Two-Rarefaction Riemann solver
 
            PQ  = (PL/PR)**G1
            UM  = (PQ*UL/CL/BL + UR/CR/BR + G4*(PQ - 1.d0)) 
            UM  = UM/(PQ/CL/BL + 1.d0/CR/BR)
            PTL = 1.d0 + G7*(UL - UM)/CL/BL
            PTR = 1.d0 + G7*(UM - UR)/CR/BR
            PM  = 0.5d0*(PL*PTL**G3 + PR*PTR**G3)
  	     
         ELSE
 
!           Use Two-Shock Riemann solver with PVRS as estimate
 
            GEL = DSQRT((G5*BL/DL)/(G6*PL + PPV))
            GER = DSQRT((G5*BR/DR)/(G6*PR + PPV))
            PM  = (GEL*PL + GER*PR - (UR - UL))/(GEL + GER)
            UM  = 0.5d0*(UL + UR) + 0.5d0*(GER*(PM - PR) - GEL*(PM - PL))	     
         ENDIF
      ENDIF
   
!     Find speeds
 
      IF(PM.LE.PL)THEN
         SL = UL - CL
      ELSE
         SL = UL - CL*DSQRT(1.d0 + G2*(PM/PL - 1.d0))
      ENDIF
 
      SM = UM
 
      IF(PM.LE.PR)THEN
         SR = UR + CR
      ELSE
         SR = UR + CR*DSQRT(1.d0 + G2*(PM/PR - 1.d0))
      ENDIF
 
      END subroutine


  SUBROUTINE HLLC_FLUX

!     Purpose: to compute the Godunov flux with the HLLC Riemann solver
 
      INTEGER  K 
      real(8)  ENEL, ENER
      real(8)   FDL(4), FDR(4), FSL(4), FSR(4)
	  real(8)   CSL(4), CSR(4), CDL(4), CDR(4)
 
      FDL(1) = DL*UL
      FDL(2) = DL*UL*UL + PL
      FDL(3) = DL*UL*VL
      FDL(4) = UL*(EL + PL)

      FDR(1) = DR*UR
      FDR(2) = DR*UR*UR + PR
      FDR(3) = DR*UR*VR
      FDR(4) = UR*(ER + PR) 

      CDL(1) = DL
      CDL(2) = DL*UL
      CDL(3) = DL*VL
      CDL(4) = EL

      CDR(1) = DR
      CDR(2) = DR*UR
      CDR(3) = DR*VR
      CDR(4) = ER

!        Estimates for wave speeds using adaptive are already calculated
!        approximate-state Riemann solvers

      ! fully supersonic flow to the left
	  IF (SL .ge. 0 ) then
         FHLLC(1) = FDL(1)
         FHLLC(2) = FDL(2)
         FHLLC(3) = FDL(3)
         FHLLC(4) = FDL(4)
      Else

      ! fully supersonic flow to the right
	  IF (SR .le. 0 ) then
         FHLLC(1) = FDR(1)
         FHLLC(2) = FDR(2)
         FHLLC(3) = FDR(3)
         FHLLC(4) = FDR(4)	     
      Else

     ! now choose eihter  left or right star FX
      IF ( SM .ge. 0) then
!        Choose left star flux

!        Compute left star state U*L
         ENEL = EL/DL   + (SM - UL)*(SM + PL/(DL*(SL - UL)))
         CSL(1) = DL*(SL - UL)/(SL - SM)
         CSL(2) = CSL(1)*SM
         CSL(3) = CSL(1)*VL
         CSL(4) = CSL(1)*ENEL

		 do k=1,4
           FSL(K) = FDL(K)   + SL*(CSL(K) - CDL(K))
		 enddo
  
         FHLLC(1) = FSL(1)
         FHLLC(2) = FSL(2)
         FHLLC(3) = FSL(3)
         FHLLC(4) = FSL(4)
	 Else

!       choose right star flux

!        Compute right star state U*R

         ENER = ER/DR   + (SM - UR)*(SM + PR/(DR*(SR - UR)))
         CSR(1) = DR*(SR - UR)/(SR - SM)
         CSR(2) = CSR(1)*SM
         CSR(3) = CSR(1)*VR
         CSR(4) = CSR(1)*ENER
 
!        Compute and store star fluxes F*L and F*R
		 do k=1,4
           FSR(K) = FDR(K)   + SR*(CSR(K) - CDR(K))
		 enddo

         FHLLC(1) = FSR(1)
         FHLLC(2) = FSR(2)
         FHLLC(3) = FSR(3)
         FHLLC(4) = FSR(4)
	 Endif
	 Endif
	 Endif
   END SUBROUTINE


  ! Riemann solver
  Subroutine RiemannSolver(Prim)
    Real(8) Prim(5),D, P,U,V
    REAL(8)  C, CML, CMR,  PML, PMR,  SHL, SHR, STL, STR
   ! X/T = S
   Real(8) S

	S = 0.d0 ! cell interface position
   
	IF ( um > 0.d0) then
	 !  choose left to the contact wave
     V = VL
	 if ( PM>PL) then
!           Left shock!
            PML = PM/PL
            SL  = UL - CL*DSQRT(G2*PML + G1)!
            IF(S.LE.SL)THEN!
!              Sampled point is left data state!
               D = DL
               U = UL
               P = PL
            ELSE
!              Sampled point is Star Left state
               D = DL*(PML + G6)/(PML*G6 + 1.d0)
               U = UM
               P = PM
            ENDIF
	 else
!           Left rarefaction
            SHL = UL - CL
            IF(S.LE.SHL)THEN
!              Sampled point is left data state
               D = DL
               U = UL
               P = PL
            ELSE
               CML = CL*(PM/PL)**G1
               STL = UM - CML
               IF(S.GT.STL)THEN
!                 Sampled point is Star Left state
                  D = DL*(PM/PL)**(1.d0/GAMMA)
                  U = UM
                  P = PM
               ELSE
!                 Sampled point is inside left fan
                  U = G5*(CL + G7*UL + S)
                  C = G5*(CL + G7*(UL - S))
                  D = DL*(C/CL)**G4
                  P = PL*(C/CL)**G3
               ENDIF
            ENDIF
         ENDIF
    ELSE
	 !  choose right to the contact wave
	 V = VR
	 if ( PM>PR) then
!           Right shock!
            PMR = PM/PR
            SR  = UR + CR*DSQRT(G2*PMR + G1)!
            IF(S.GE.SR)THEN!
!              Sampled point is right data state
               D = DR
               U = UR
               P = PR
            ELSE
!              Sampled point is Star Right state
               D = DR*(PMR + G6)/(PMR*G6 + 1.d0)
               U = UM
               P = PM
            ENDIF
	 else
!           Right rarefaction
            SHR = UR + CR
            IF(S.GE.SHR)THEN
!              Sampled point is right data state
               D = DR
               U = UR
               P = PR
            ELSE
               CMR = CR*(PM/PR)**G1
               STR = UM + CMR 
               IF(S.LE.STR)THEN
!                 Sampled point is Star Right state
                  D = DR*(PM/PR)**(1.d0/GAMMA)
                  U = UM
                  P = PM
               ELSE
!                 Sampled point is inside left fan
                  U = G5*(-CR + G7*UR + S)
                  C = G5*(CR - G7*(UR - S))
                  D = DR*(C/CR)**G4
                  P = PR*(C/CR)**G3
               ENDIF
            ENDIF
         ENDIF

	 endif

     ! sound speed
     C  = DSQRT(GAMMA*P/D)
	 Prim(1) = D
	 Prim(2) = U
	 Prim(3) = V
	 Prim(4) = P
	 Prim(5) = C

  End subroutine





 Subroutine WENOX
   integer i,j,k,l,ix,iy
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
   REAL(8) xFace, yCenter

   Do i=0,nx
   Do j=1,ny

   ! define the averaged state Us,VS,VTotS,As
   DS = 0.5d0*(CSV(1,i,j)+CSV(1,i+1,j))
   US = 0.5d0*(CSV(2,i,j)/CSV(1,i,j)+CSV(2,i+1,j)/CSV(1,i+1,j))
   VS = 0.5d0*(CSV(3,i,j)/CSV(1,i,j)+CSV(3,i+1,j)/CSV(1,i+1,j))
   ES = 0.5d0*(CSV(4,i,j)+CSV(4,i+1,j))
   ! square of the velocity
   VTOTS = US**2d0 + VS**2d0
   PS = (GAMMA-1.d0)*(ES - 0.5d0*DS*VTOTS)
   AS = DSQRT(GAMMA*PS/DS)
   HS = 0.5d0*VTOTS + AS**2.d0/G8

   RV(1,1) =1.d0;      RV(1,2) = 1.d0;                      RV(1,3) =0.d0;  RV(1,4) = 1.d0  
   RV(2,1) =Us-As;     RV(2,2) = Us;                        RV(2,3) =0.d0;  RV(2,4) = Us+As 
   RV(3,1) =Vs;        RV(3,2) = Vs;                        RV(3,3) =1.d0;  RV(3,4) = Vs   
   RV(4,1) =Hs-Us*As;  RV(4,2) = 0.5d0*(Us**2.d0+Vs**2.d0); RV(4,3) =Vs ;   RV(4,4) = Hs+Us*As 


   LV(1,1) =   HS+AS*(US-AS)/(gamma-1.d0);          LV(1,2) = -(US+AS/(gamma-1.d0)); LV(1,3) = -VS;                        LV(1,4) = 1.D0
   LV(2,1) =-2.d0*HS+4.d0*AS**2.d0/(gamma-1.d0);    LV(2,2) = 2.d0*US;               LV(2,3) = 2.d0*VS;                    LV(2,4) = -2.D0
   LV(3,1) =-2.d0*VS*AS**2.d0/(gamma-1.d0);         LV(3,2) =   0.d0       ;         LV(3,3) = 2.d0*AS**2.d0/(gamma-1.d0); LV(3,4) = 0.D0
   LV(4,1) = HS-AS*(US+AS)/(gamma-1.d0);            LV(4,2) = -US+AS/(gamma-1.d0);   LV(4,3) = - VS;                       LV(4,4) = 1.D0  

   LV = LV*(Gamma-1.d0)/(2.d0*AS**2.d0)

	IF ( IT .EQ. 0 .AND. I .EQ. 0 .AND. J.EQ.1 ) THEN
    
		xFace = LX+i*hx
		yCenter = LY+j*hy -hy/2.d0
		print*, " " 
	    print*, " " 
	    print*, " " 
		print*, " xFace = ", xFace , "yCenter = ", yCenter
	END IF
	IF ( IT .EQ. 0 .AND. I .EQ. 0 .AND. J.EQ.1 ) THEN
	print*, " STENCIL INPUT " 
	print*, " " 
	end if 

   do k=1,4
     do iy=-2,2
      do ix=-2,3
	   CharV(k,ix,iy) = LV(k,1)*CSV(1,i+ix,j+iy) + &
	                    LV(k,2)*CSV(2,i+ix,j+iy) + &
	        			LV(k,3)*CSV(3,i+ix,j+iy) + &
						LV(k,4)*CSV(4,i+ix,j+iy)
	
		!CharV(k,ix,iy) = CSV(k,i+ix,j+iy)
	 
			IF ( IT .EQ. 0 .AND. I .EQ. 0 .AND. J.EQ.1 ) THEN
			 print*, CSV(2,i+ix,j+iy)
		    end if  		   
       enddo
      enddo 
      
      IF ( IT .EQ. 0 .AND. I .EQ. 0 .AND. J.EQ.1 ) then 
		print*, " " 
      end if 
   enddo


   Do L=1,4

    ! First make a one sweep normal to the boundary

	Do k=-2,2
	   U1D = CHARV(L,-2:3,K)
	   CALL WENO1(U1D,VECL(K),VECR(K),VECXL(K),VECXR(K),VECXXL(K),VECXXR(K),HX)
	Enddo
 
    ! Now WENO reconstruction in y direction

    ! first apply to extrapolated values
    CALL WENO2(VecL,Q_XL(1,L,I,J),Q_XL(2,L,I,J),QY_XL(1,L,I,J),QY_XL(2,L,I,J),QYY_XL(1,L,I,J),QYY_XL(2,L,I,J),hy,2)
	! next to x direvative
    CALL WENO2(VecXL,QX_XL(1,L,I,J),QX_XL(2,L,I,J),QXY_XL(1,L,I,J),QXY_XL(2,L,I,J),S1,S2,hy,1)
	! finally to xx direvative
    CALL WENO2(VecXXL,QXX_XL(1,L,I,J),QXX_XL(2,L,I,J),S1,S2,S1,S2,hy,0)

    CALL WENO2(VecR,Q_XR(1,L,I,J),Q_XR(2,L,I,J),QY_XR(1,L,I,J),QY_XR(2,L,I,J),QYY_XR(1,L,I,J),QYY_XR(2,L,I,J),hy,2)
	! next to x direvative
    CALL WENO2(VecXR,QX_XR(1,L,I,J),QX_XR(2,L,I,J),QXY_XR(1,L,I,J),QXY_XR(2,L,I,J),S1,S2,hy,1)
	! finally to xx direvative
    CALL WENO2(VecXXR,QXX_XR(1,L,I,J),QXX_XR(2,L,I,J),S1,S2,S1,S2,hy,0)
   Enddo


 !  ******************************************
 !  Final translation to physical variables
 !  ******************************************
	
	DO L=1,2

  ! Left values
   Do k=1,4
     VVV(K) = Q_XL(L,1,I,J)*RV(K,1) + Q_XL(L,2,I,J)*RV(K,2)+  Q_XL(L,3,I,J)*RV(K,3) + Q_XL(L,4,I,J)*RV(K,4)
   Enddo
   Q_XL(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QX_XL(L,1,I,J)*RV(K,1) + QX_XL(L,2,I,J)*RV(K,2)+  QX_XL(L,3,I,J)*RV(K,3) + QX_XL(L,4,I,J)*RV(K,4)
   Enddo
   QX_XL(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QY_XL(L,1,I,J)*RV(K,1) + QY_XL(L,2,I,J)*RV(K,2)+  QY_XL(L,3,I,J)*RV(K,3) + QY_XL(L,4,I,J)*RV(K,4)
   Enddo
   QY_XL(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QXX_XL(L,1,I,J)*RV(K,1) + QXX_XL(L,2,I,J)*RV(K,2)+  QXX_XL(L,3,I,J)*RV(K,3) + QXX_XL(L,4,I,J)*RV(K,4)
   Enddo
   QXX_XL(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QXY_XL(L,1,I,J)*RV(K,1) + QXY_XL(L,2,I,J)*RV(K,2)+  QXY_XL(L,3,I,J)*RV(K,3) + QXY_XL(L,4,I,J)*RV(K,4)
   Enddo
   QXY_XL(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QYY_XL(L,1,I,J)*RV(K,1) + QYY_XL(L,2,I,J)*RV(K,2)+  QYY_XL(L,3,I,J)*RV(K,3) + QYY_XL(L,4,I,J)*RV(K,4)
   Enddo
   QYY_XL(L,:,I,J) = VVV


   ! right values
   Do k=1,4
     VVV(K) = Q_XR(L,1,I,J)*RV(K,1) + Q_XR(L,2,I,J)*RV(K,2)+ &
	          Q_XR(L,3,I,J)*RV(K,3) + Q_XR(L,4,I,J)*RV(K,4)
   Enddo
   Q_XR(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QX_XR(L,1,I,J)*RV(K,1) + QX_XR(L,2,I,J)*RV(K,2)+  QX_XR(L,3,I,J)*RV(K,3) + QX_XR(L,4,I,J)*RV(K,4)
   Enddo
   QX_XR(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QY_XR(L,1,I,J)*RV(K,1) + QY_XR(L,2,I,J)*RV(K,2)+  QY_XR(L,3,I,J)*RV(K,3) + QY_XR(L,4,I,J)*RV(K,4)
   Enddo
   QY_XR(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QXX_XR(L,1,I,J)*RV(K,1) + QXX_XR(L,2,I,J)*RV(K,2)+  QXX_XR(L,3,I,J)*RV(K,3) + QXX_XR(L,4,I,J)*RV(K,4)
   Enddo
   QXX_XR(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QXY_XR(L,1,I,J)*RV(K,1) + QXY_XR(L,2,I,J)*RV(K,2)+  QXY_XR(L,3,I,J)*RV(K,3) + QXY_XR(L,4,I,J)*RV(K,4)
   Enddo
   QXY_XR(L,:,I,J) = VVV

   Do k=1,4
     VVV(K) = QYY_XR(L,1,I,J)*RV(K,1) + QYY_XR(L,2,I,J)*RV(K,2)+  QYY_XR(L,3,I,J)*RV(K,3) + QYY_XR(L,4,I,J)*RV(K,4)
   Enddo
   QYY_XR(L,:,I,J) = VVV


   ENDDO
   
   if( IT .EQ. 0 .AND. I .EQ. 0 .AND. J.EQ.1) THEN 
   print*, " LEFT RECONSTRUCTION " 
   print*, Q_XL(1,1,I,J), " ", Q_XL(2,1,I,J)
   print*, QX_XL(1,1,I,J), " ", QX_XL(2,1,I,J)
   print*, QY_XL(1,1,I,J), " ", QY_XL(2,1,I,J)
   print*, QXX_XL(1,1,I,J), " ", QXX_XL(2,1,I,J)
   print*, QXY_XL(1,1,I,J), " ", QXY_XL(2,1,I,J)
   print*, QYY_XL(1,1,I,J), " ", QYY_XL(2,1,I,J)
   print*, " RIGHT RECONSTRUCTION " 
   print*, Q_XR(1,1,I,J), " ", Q_XR(2,1,I,J)
   print*, QX_XR(1,1,I,J), " ", QX_XR(2,1,I,J)
   print*, QY_XR(1,1,I,J), " ", QY_XR(2,1,I,J)
   print*, QXX_XR(1,1,I,J), " ", QXX_XR(2,1,I,J)
   print*, QXY_XR(1,1,I,J), " ", QXY_XR(2,1,I,J)
   print*, QYY_XR(1,1,I,J), " ", QYY_XR(2,1,I,J)
   print*, " " 
   print*, " " 
   print*, " " 
   
   END IF 

   Enddo ! i
   Enddo ! j
  End subroutine   





  Subroutine WENOY
   integer i,j,k,L,IX,IY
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
   REAL(8) yFace,xcenter

  
   Do j=0,ny
    Do i=1,nx

   ! define the averaged state Us,VS,VTotS,As
   ! for the purpose of projections SWAP  u and v

   DS = 0.5d0*(CSV( 1,i,j)+CSV( 1,i,j+1))
   ! here V playes the role of u
   VS = 0.5d0*(CSV( 2,i,j)/CSV( 1,i,j)+CSV( 2,i,j+1)/CSV( 1,i,j+1))
   ! here u playes the role of v
   US = 0.5d0*(CSV( 3,i,j)/CSV( 1,i,j)+CSV( 3,i,j+1)/CSV( 1,i,j+1))
   ES = 0.5d0*(CSV( 4,i,j)+CSV( 4,i,j+1))
   
   ! square of the velocity
   VTOTS = US**2.d0 + VS**2.d0
   PS = (GAMMA-1.d0)*(ES - 0.5d0*DS*VTOTS)
   AS = DSQRT(GAMMA*PS/DS)
   HS = 0.5d0*VTOTS + AS**2.d0/G8

   RV(1,1) =1.d0;        RV(1,2) = 1.d0;                      RV(1,3) =0.d0;  RV(1,4) = 1.d0  
   RV(2,1) =Us-As;       RV(2,2) = Us;                        RV(2,3) =0.d0;  RV(2,4) = Us+As 
   RV(3,1) =Vs;          RV(3,2) = Vs;                        RV(3,3) =1.d0;  RV(3,4) = Vs   
   RV(4,1) =Hs-Us*As;    RV(4,2) = 0.5d0*(Us**2.d0+Vs**2.d0); RV(4,3) =Vs ;   RV(4,4) = Hs+Us*As 


   LV(1,1) =   HS+AS*(US-AS)/(gamma-1.d0);          LV(1,2) = -(US+AS/(gamma-1.d0)); LV(1,3) = -VS;                        LV(1,4) = 1.D0
   LV(2,1) =-2.d0*HS+4.d0*AS**2.d0/(gamma-1.d0);    LV(2,2) = 2.d0*US;               LV(2,3) = 2.d0*VS;                    LV(2,4) = -2.D0
   LV(3,1) =-2.d0*VS*AS**2.d0/(gamma-1.d0);         LV(3,2) =   0.d0       ;         LV(3,3) = 2.d0*AS**2.d0/(gamma-1.d0); LV(3,4) = 0.D0
   LV(4,1) = HS-AS*(US+AS)/(gamma-1.d0);            LV(4,2) = -US+AS/(gamma-1.d0);   LV(4,3) = - VS;                       LV(4,4) = 1.D0  

   LV = LV*(gamma-1.d0)/(2.d0*AS**2.d0)

!   LV = 0.   DO K=1,4     LV(K,K) = 1   ENDDO   RV = LV


!  Characteristic variables

!            rho
!  W = L [   rho*v  ]
!            rho*u
!            E 	

   IF ( IT .EQ. 0 .AND. I .EQ. 1 .AND. J.EQ.0 ) THEN
    
		yFace = LY+j*hy
		xcenter = LX+i*hx - hx/2
		print*, " " 
	    print*, " " 
	    print*, " " 
		print*, " xcenter = ", xcenter , "yface = ", yFace
	END IF
	IF ( IT .EQ. 0 .AND. I .EQ. 1 .AND. J.EQ.0 ) THEN
	print*, " STENCIL INPUT " 
	print*, " " 
	end if 
   ! now compute characteristic variables
    do ix=-2,2
     do iy=-2,3
	  do k=1,4
		   ! CharV(k,ix,iy) = CSV(RkStage,k,i+ix,j+iy)
		   ! here do not forget to swap u and v 
		   CharV(K,ix,iy) =  LV(k,1)*CSV(1,i+ix,j+iy) + &
							 LV(k,2)*CSV(3,i+ix,j+iy) + &
							 LV(k,3)*CSV(2,i+ix,j+iy) + &
							 LV(k,4)*CSV(4,i+ix,j+iy)	
		  
		   IF ( IT .EQ. 0 .AND. k .eq. 1 .AND. I .EQ. 1 .AND. J.EQ.0 ) THEN
			 print*, CSV(1,i+ix,j+iy)
		   end if  
		   
       enddo
      enddo 
      
      IF ( IT .EQ. 0 .AND. I .EQ. 1 .AND. J.EQ.0 ) then 
		print*, " " 
      end if 
           
    enddo

  
   Do L=1,4
   
    ! First make a one sweep normal to the boundary

	Do k=-2,2
	   U1D = CHARV(L,K,-2:3)
	   CALL WENO1(U1D,VECL(K),VECR(K),VECYL(K),VECYR(K),VECYYL(K),VECYYR(K),HY)
	Enddo


    ! Now WENO reconstruction in y direction

    ! first apply to extrapolated values
    CALL WENO2(VecL,Q_YL(1,L,I,J),Q_YL(2,L,I,J),QX_YL(1,L,I,J),QX_YL(2,L,I,J),QXX_YL(1,L,I,J),QXX_YL(2,L,I,J),hx,2)
    ! NEXTt apply to derivatives
    CALL WENO2(VecYL,QY_YL(1,L,I,J),QY_YL(2,L,I,J),QXY_YL(1,L,I,J),QXY_YL(2,L,I,J),S1,S2,hx,1)
    CALL WENO2(VecYYL,QYY_YL(1,L,I,J),QYY_YL(2,L,I,J),S1,S2,S1,S2,hx,0)

    CALL WENO2(VecR,Q_YR(1,L,I,J),Q_YR(2,L,I,J),QX_YR(1,L,I,J),QX_YR(2,L,I,J),QXX_YR(1,L,I,J),QXX_YR(2,L,I,J),hx,2)
    ! NEXTt apply to derivatives
    CALL WENO2(VecYR,QY_YR(1,L,I,J),QY_YR(2,L,I,J),QXY_YR(1,L,I,J),QXY_YR(2,L,I,J),S1,S2,hx,1)
    CALL WENO2(VecYYR,QYY_YR(1,L,I,J),QYY_YR(2,L,I,J),S1,S2,S1,S2,hx,0)	

   Enddo


 !  ******************************************
 !  Final translation to physical variables
 !  Again swap u and v in the end
 !  ******************************************



  DO L=1,2

   ! Left values
   Do k=1,4
     VVV(K) = Q_YL(L,1,I,J)*RV(K,1) + Q_YL(L,2,I,J)*RV(K,2)+ Q_YL(L,3,I,J)*RV(K,3) + Q_YL(L,4,I,J)*RV(K,4)
   Enddo
   Q_YL(L,1,I,J) = VVV(1)
   Q_YL(L,2,I,J) = VVV(3)
   Q_YL(L,3,I,J) = VVV(2)
   Q_YL(L,4,I,J) = VVV(4)

   Do k=1,4
     VVV(K) = QX_YL(L,1,I,J)*RV(K,1) + QX_YL(L,2,I,J)*RV(K,2)+ QX_YL(L,3,I,J)*RV(K,3) + QX_YL(L,4,I,J)*RV(K,4)
   Enddo
   QX_YL(L,1,I,J) = VVV(1)
   QX_YL(L,2,I,J) = VVV(3)
   QX_YL(L,3,I,J) = VVV(2)
   QX_YL(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QY_YL(L,1,I,J)*RV(K,1) + QY_YL(L,2,I,J)*RV(K,2)+ QY_YL(L,3,I,J)*RV(K,3) + QY_YL(L,4,I,J)*RV(K,4)
   Enddo
   QY_YL(L,1,I,J) = VVV(1)
   QY_YL(L,2,I,J) = VVV(3)
   QY_YL(L,3,I,J) = VVV(2)
   QY_YL(L,4,I,J) = VVV(4)

   Do k=1,4
     VVV(K) = QXX_YL(L,1,I,J)*RV(K,1) + QXX_YL(L,2,I,J)*RV(K,2)+ QXX_YL(L,3,I,J)*RV(K,3) + QXX_YL(L,4,I,J)*RV(K,4)
   Enddo
   QXX_YL(L,1,I,J) = VVV(1)
   QXX_YL(L,2,I,J) = VVV(3)
   QXX_YL(L,3,I,J) = VVV(2)
   QXX_YL(L,4,I,J) = VVV(4)

   Do k=1,4
     VVV(K) = QXY_YL(L,1,I,J)*RV(K,1) + QXY_YL(L,2,I,J)*RV(K,2)+ QXY_YL(L,3,I,J)*RV(K,3) + QXY_YL(L,4,I,J)*RV(K,4)
   Enddo
   QXY_YL(L,1,I,J) = VVV(1)
   QXY_YL(L,2,I,J) = VVV(3)
   QXY_YL(L,3,I,J) = VVV(2)
   QXY_YL(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QYY_YL(L,1,I,J)*RV(K,1) + QYY_YL(L,2,I,J)*RV(K,2)+ QYY_YL(L,3,I,J)*RV(K,3) + QYY_YL(L,4,I,J)*RV(K,4)
   Enddo
   QYY_YL(L,1,I,J) = VVV(1)
   QYY_YL(L,2,I,J) = VVV(3)
   QYY_YL(L,3,I,J) = VVV(2)
   QYY_YL(L,4,I,J) = VVV(4)

   ! Right values

   Do k=1,4
     VVV(K) = Q_YR(L,1,I,J)*RV(K,1) + Q_YR(L,2,I,J)*RV(K,2)+  Q_YR(L,3,I,J)*RV(K,3) + Q_YR(L,4,I,J)*RV(K,4)
   Enddo
   Q_YR(L,1,I,J) = VVV(1)
   Q_YR(L,2,I,J) = VVV(3)
   Q_YR(L,3,I,J) = VVV(2)
   Q_YR(L,4,I,J) = VVV(4)

   Do k=1,4
     VVV(K) = QX_YR(L,1,I,J)*RV(K,1) + QX_YR(L,2,I,J)*RV(K,2)+ QX_YR(L,3,I,J)*RV(K,3) + QX_YR(L,4,I,J)*RV(K,4)
   Enddo
   QX_YR(L,1,I,J) = VVV(1)
   QX_YR(L,2,I,J) = VVV(3)
   QX_YR(L,3,I,J) = VVV(2)
   QX_YR(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QY_YR(L,1,I,J)*RV(K,1) + QY_YR(L,2,I,J)*RV(K,2)+ QY_YR(L,3,I,J)*RV(K,3) + QY_YR(L,4,I,J)*RV(K,4)
   Enddo
   QY_YR(L,1,I,J) = VVV(1)
   QY_YR(L,2,I,J) = VVV(3)
   QY_YR(L,3,I,J) = VVV(2)
   QY_YR(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QXX_YR(L,1,I,J)*RV(K,1) + QXX_YR(L,2,I,J)*RV(K,2)+ QXX_YR(L,3,I,J)*RV(K,3) + QXX_YR(L,4,I,J)*RV(K,4)
   Enddo
   QXX_YR(L,1,I,J) = VVV(1)
   QXX_YR(L,2,I,J) = VVV(3)
   QXX_YR(L,3,I,J) = VVV(2)
   QXX_YR(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QXY_YR(L,1,I,J)*RV(K,1) + QXY_YR(L,2,I,J)*RV(K,2)+ QXY_YR(L,3,I,J)*RV(K,3) + QXY_YR(L,4,I,J)*RV(K,4)
   Enddo
   QXY_YR(L,1,I,J) = VVV(1)
   QXY_YR(L,2,I,J) = VVV(3)
   QXY_YR(L,3,I,J) = VVV(2)
   QXY_YR(L,4,I,J) = VVV(4)


   Do k=1,4
     VVV(K) = QYY_YR(L,1,I,J)*RV(K,1) + QYY_YR(L,2,I,J)*RV(K,2)+ QYY_YR(L,3,I,J)*RV(K,3) + QYY_YR(L,4,I,J)*RV(K,4)
   Enddo
   QYY_YR(L,1,I,J) = VVV(1)
   QYY_YR(L,2,I,J) = VVV(3)
   QYY_YR(L,3,I,J) = VVV(2)
   QYY_YR(L,4,I,J) = VVV(4)
   ENDDO
   
	
   if( IT .EQ. 0 .AND. I .EQ. 1 .AND. J.EQ.0) THEN 
   print*, " LEFT RECONSTRUCTION " 
   print*, Q_YL(1,1,I,J), " ", Q_YL(2,1,I,J)
   print*, QX_YL(1,1,I,J), " ", QX_YL(2,1,I,J)
   print*, QY_YL(1,1,I,J), " ", QY_YL(2,1,I,J)
   print*, QXX_YL(1,1,I,J), " ", QXX_YL(2,1,I,J)
   print*, QXY_YL(1,1,I,J), " ", QXY_YL(2,1,I,J)
   print*, QYY_YL(1,1,I,J), " ", QYY_YL(2,1,I,J)
   print*, " RIGHT RECONSTRUCTION " 
   print*, Q_YR(1,1,I,J), " ", Q_YR(2,1,I,J)
   print*, QX_YR(1,1,I,J), " ", QX_YR(2,1,I,J)
   print*, QY_YR(1,1,I,J), " ", QY_YR(2,1,I,J)
   print*, QXX_YR(1,1,I,J), " ", QXX_YR(2,1,I,J)
   print*, QXY_YR(1,1,I,J), " ", QXY_YR(2,1,I,J)
   print*, QYY_YR(1,1,I,J), " ", QYY_YR(2,1,I,J)
   print*, " " 
   print*, " " 
   print*, " " 
   
   END IF 
   
   Enddo
   Enddo
  End subroutine     



  


 Subroutine VortexExact
  integer i,n
  real(8) x,y,QS(1:4),d,u,v,p,e,h
  n = 200
  h = (Rx-Lx) /n


 202 format(7(2x,e11.4))
 open(1,file='exact.dat')
  WRITE(1,*)'       X             RHO          U            V           P'

  do i=1,n
   x =LX+i*h - h/2.d0 ! +TIME
   y = (Ly+Ry)/2.d0   !+TIME
!   IF ( X >RX) X = X-RX
!   IF ( X <RX) X = X+LX
!   IF ( Y >RY) Y = Y-RY
!   IF ( Y <RY) Y = Y+LY
   CALL Q0(x,y,QS)
   d = QS(1)
   u = QS(2)/d
   v = QS(3)/d
   e = QS(4)
   p = (gamma-1.d0)*(e - 0.5d0*d*u**2.d0- 0.5d0*d*v**2.d0)
   write(1,202) x,d,u,v,p
  enddo
 close(1)
 End subroutine   




 Subroutine VortexError
  integer i,j,k,i1,i2
  real(8) x,y,QS(1:4),QS1(1:4),x0,y0
  real(8) xgauss(4),weights(4)

   weights(1) = 0.34785484513745385735d0
   weights(2) = 0.65214515486254614265d0
   weights(3) = 0.65214515486254614265d0
   weights(4) = 0.34785484513745385735d0

   xgauss(1) =  -0.86113631159405257523d0
   xgauss(2) =  -0.33998104358485626482d0
   xgauss(3) =   0.33998104358485626482d0
   xgauss(4) =   0.86113631159405257523d0



  Error0 = 0.d0  
  Error1 = 0.d0


 DO I=1,Nx
 Do  j=1,ny
   y0 = LY+j*hy -  hy/2.d0 - time
   x0 = LX+i*hx -  hx/2.d0 - time

  QS1(:)  = 0.0d0

  do i1=1,4
  do i2=1,4
     x = x0 + hx*xgauss(i1)/2.d0
     y = y0 + hy*xgauss(i2)/2.d0
	 CALL  Q0(x,y,QS)
	 QS1(:) = QS1(:) + QS*weights(i1)*weights(i2)/4.d0 
  enddo
  enddo

   Do k=1,4
    Error0(k) = max(Error0(k), abs(CSV(k,i,j) - QS1(k)))
    Error1(k) = Error1(k)   +  abs(CSV(k,i,j) - QS1(k))*hx*hy
   Enddo
 ENDDO
 Enddo

 End subroutine

 

  SUBROUTINE JacobX(Prim,lams,LV,RV)

   REAL(8) PRIM(5),LAMS(4)
   ! matrix of  right and left  eigenvectors
   REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
   REAL(8) US,VS,VtotS,AS,HS,ES,PS,DS
   integer k

   ! define the averaged state Us,VS,VTotS,As
   DS = prim(1)
   US = prim(2)
   VS = prim(3)
   ! square of the velocity
   VTOTS = US**2.d0 + VS**2.d0
   PS = prim(4)
   AS = DSQRT(GAMMA*PS/DS)
   HS = 0.5d0*VTOTS + AS**2.d0/G8

   RV(1,1) =1.d0;        RV(1,2) = 1.d0;                   RV(1,3) =0.d0;     RV(1,4) = 1.d0  
   RV(2,1) =Us-As;       RV(2,2) = Us;                        RV(2,3) =0.d0;  RV(2,4) = Us+As 
   RV(3,1) =Vs;          RV(3,2) = Vs;                        RV(3,3) =1.d0;  RV(3,4) = Vs   
   RV(4,1) =Hs-Us*As;    RV(4,2) = 0.5d0*(Us**2.d0+Vs**2.d0); RV(4,3) =Vs ;   RV(4,4) = Hs+Us*As 

   LV(1,1) =   HS+AS*(US-AS)/(GAMMA-1.d0);          LV(1,2) = -(US+AS/(GAMMA-1.d0)); LV(1,3) = -VS;                        LV(1,4) = 1.D0
   LV(2,1) =-2.d0*HS+4.d0*AS**2.d0/(GAMMA-1.d0);    LV(2,2) = 2.d0*US;               LV(2,3) = 2.d0*VS;                    LV(2,4) = -2.D0
   LV(3,1) =-2.d0*VS*AS**2.d0/(GAMMA-1.d0);         LV(3,2) =   0.d0       ;         LV(3,3) = 2.d0*AS**2.d0/(GAMMA-1.d0); LV(3,4) = 0.D0
   LV(4,1) = HS-AS*(US+AS)/(GAMMA-1.d0);            LV(4,2) = -US+AS/(GAMMA-1.d0);   LV(4,3) = - VS;                       LV(4,4) = 1.D0  

   LV = LV*(GAMMA-1.d0)/(2.d0*AS**2.d0)

   ! eigenvalues
   lams(1) =  prim(2) - prim(5)
   lams(2) =  prim(2)
   lams(3) =  prim(2)
   lams(4) =  prim(2) + prim(5)

  END SUBROUTINE



  SUBROUTINE JacobY(Prim,lams,LV,RV)

   REAL(8) PRIM(5),LAMS(4)
   ! matrix of  right and left  eigenvectors
   REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
   REAL(8) US,VS,VtotS,AS,HS,ES,PS,DS,S
   integer k

   ! define the averaged state Us,VS,VTotS,As   
   !  !!!!!!!! swap here
   DS = prim(1)
   US = prim(3)
   VS = prim(2)
   ! square of the velocity
   VTOTS = US**2.d0 + VS**2.d0
   PS = prim(4)
   AS = DSQRT(GAMMA*PS/DS)
   HS = 0.5d0*VTOTS + AS**2.d0/G8


   RV(1,1) =1.d0;        RV(1,2) = 1.d0;                      RV(1,3) =0.d0;  RV(1,4) = 1.d0  
   RV(2,1) =Us-As;       RV(2,2) = Us;                        RV(2,3) =0.d0;  RV(2,4) = Us+As 
   RV(3,1) =Vs;          RV(3,2) = Vs;                        RV(3,3) =1.d0;  RV(3,4) = Vs   
   RV(4,1) =Hs-Us*As;    RV(4,2) = 0.5d0*(Us**2.d0+Vs**2.d0); RV(4,3) =Vs  ;  RV(4,4) = Hs+Us*As 


   LV(1,1) =   HS+AS*(US-AS)/(gamma-1.d0);          LV(1,2) = -(US+AS/(gamma-1.d0)); LV(1,3) = -VS;                         LV(1,4) = 1.D0
   LV(2,1) =-2.d0*HS+4.d0*AS**2.d0/(gamma-1.d0);    LV(2,2) = 2.d0*US;               LV(2,3) = 2.d0*VS;                     LV(2,4) = -2.D0
   LV(3,1) =-2.d0*VS*AS**2.d0/(gamma-1.d0);         LV(3,2) =   0.d0       ;         LV(3,3) = 2.d0*AS**2.d0/(gamma-1.d0);  LV(3,4) = 0.D0
   LV(4,1) = HS-AS*(US+AS)/(gamma-1.d0);            LV(4,2) = -US+AS/(gamma-1.d0);   LV(4,3) = - VS;                        LV(4,4) = 1.D0  

   LV = LV*(gamma-1.d0)/(2.d0*AS**2.d0)

   ! eigenvalues
   lams(1) =  prim(3) - prim(5)
   lams(2) =  prim(3)
   lams(3) =  prim(3)
   lams(4) =  prim(3) + prim(5)

  END SUBROUTINE



  SUBROUTINE DERIVSOLVERX(LV,RV,lams,QL,QR,Q)

   REAL(8) QL(4),QR(4),LAMS(4),DQ(4),DELTA(4)
   ! matrix of  right and left  eigenvectors
   REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
   integer k
   ! the final result
   REAL(8) Q(4)

  ! Now select cases
   
   If ( lams(1) .ge. 0.d0) then
    Q = QL
	RETURN
   Endif  

   If ( lams(4) .le. 0.d0) then
    Q = QR
	RETURN
   Endif  

   ! Now select left of right star values
   ! lam(2) = lam(3)

   ! Jump of variables over x=0
   DQ = QR-QL

   If (lams(2) .ge. 0.d0 ) then
    ! left star values
	! Compute delta(1)
	Delta(1)  =0.d0
	Do k=1,4
	 Delta(1) = Delta(1) + Lv(1,k)*DQ(k)
	Enddo
    do k=1,4
	 Q(k) = QL(k) + Rv(k,1)*Delta(1)
	enddo
   Else
    ! right star values
	! Compute delta(4)
	Delta(4)  =0.d0
	Do k=1,4
	 Delta(4) = Delta(4) + Lv(4,k)*DQ(k)
	Enddo
    do k=1,4
	 Q(k) = QR(k) - Rv(K,4)*Delta(4)
	enddo
   Endif

  END SUBROUTINE


  SUBROUTINE DERIVSOLVERY(LV,RV,lams,QL,QR,Q)

   REAL(8) QL(4),QR(4),Q(4),LAMS(4),DQ(4),DELTA(4)
   ! matrix of  right and left  eigenvectors
   REAL(8) RV(1:4,1:4), LV(1:4,1:4) 
   REAL(8) S
   integer k

   ! First of all swap 2 and 3 components
   S = QL(3)
   QL(3) = QL(2)
   QL(2) = S

   S = QR(3)
   QR(3) = QR(2)
   QR(2) = S
   

   If ( lams(1) .ge. 0.d0) then
    Q = QL
	GOTO 101
   Endif  

   If ( lams(4) .le. 0.d0) then
    Q = QR
	GOTO 101
   Endif  

   ! Now select left of right star values
   ! lam(2) = lam(3)

   ! Jump of variables over x=0
   DQ = QR-QL

   If (lams(2) .ge. 0.d0 ) then
    ! left star values
	! Compute delta(1)
	Delta(1)  =0.d0
	Do k=1,4
	 Delta(1) = Delta(1) + Lv(1,k)*DQ(k)
	Enddo
    do k=1,4
	 Q(k) = QL(k) + Rv(k,1)*Delta(1)
	enddo
   Else
    ! right star values
	! Compute delta(4)
	Delta(4)  =0.d0
	Do k=1,4
	 Delta(4) = Delta(4) + Lv(4,k)*DQ(k)
	Enddo
    do k=1,4
	 Q(k) = QR(k) - Rv(K,4)*Delta(4)
	enddo
   Endif



   101 Continue
   ! swap back
   S = Q(3)
   Q(3) = Q(2)
   Q(2) = S
  END SUBROUTINE



 Subroutine SOLVE
  integer i,j
  Real(4) s 


    ! Setup boundary conditions
    Call SetBc

    ! Perform reconstruction
    S = SECNDS(0.0)
	CALL WENOX
	CALL WENOY
    S = SECNDS(s)
    Time_rec = Time_rec + S

    ! Evaluate the fluxes
    S = SECNDS(0.0)
    Call FluxX
    Call FluxY
    S = SECNDS(s)
    Time_flux = Time_flux + S


	! Update the solution
    Call Update

  ! compute primitive variables (second order) at time t_+dt
   Do i=1,nx
    Do j=1,ny
     PV(1,i,j) = CSV(1,i,j)
     PV(2,i,j) = CSV(2,i,j)/CSV(1,i,j)
     PV(3,i,j) = CSV(3,i,j)/CSV(1,i,j)
     EnKin =  0.5d0*PV(1,i,j)*(PV(2,i,j)**2.d0 + PV(3,i,j)**2.d0)
     PV(4,i,j) = (Gamma-1.d0)*( CSV(4,i,j) - EnKiN)
     PV(5,i,j) = DSQRT(gamma*Pv(4,i,j)/Pv(1,i,j))
    Enddo
   enddo
  End subroutine


  SUBROUTINE FluxX
   integer i,j,k,L
   Real(8) prim(5)
   ! solution of the Riemann problem at cell interface positions
   REAL(8) :: CSV0(4),QADER(4)
   REAL(8) :: QX(4),QY(4),QT(4)
   REAL(8) :: QXX(4),QXY(4),QYY(4),QTT(4)
   Real(8) tau,FLU(4)   
   ! matrix of  right and left  eigenvectors + eigenvalues
   REAL(8) RV(1:4,1:4), LV(1:4,1:4),LAMS(4)
   REAL(8) FT(4), FTT(4)
   Real(8) Nodes(0:2),WEI(0:2)

    Nodes(0) = 0.d0;        Nodes(1) = DT/2.d0;    Nodes(2) = DT
	WEI(0)  = 1.D0/6.d0;	WEI(1)  = 4.D0/6.d0;   WEI(2)  = 1.D0/6.d0;

    do i=0,nx
	do j=1,ny

     FX(:,i,j) = 0.d0

     DO L=1,2

     ! Solve Riemann problem (i,i+1) and store quantities in I 
     ! Input parameters DL.UL,VL,PL,CL,EL and DR,UR,VR,PR,CR,ER

      DL  = Q_XL(L,1,i,j)
      UL  = Q_XL(L,2,i,j)/Q_XL(L,1,i,j)
      VL  = Q_XL(L,3,i,j)/Q_XL(L,1,i,j)
      EL  = Q_XL(L,4,i,j)
      PL  = (GAMMA-1.d0)*( EL - 0.5d0*DL*UL**2.d0 - 0.5d0*DL*VL**2.d0)
	  CL  = DSQRT(GAMMA*PL/DL)

      DR  = Q_XR(L,1,i,j)
      UR  = Q_XR(L,2,i,j)/Q_XR(L,1,i,j)
      VR  = Q_XR(L,3,i,j)/Q_XR(L,1,i,j)
      ER  = Q_XR(L,4,i,j)
      PR  = (GAMMA-1.d0)*(ER - 0.5d0*DR*UR**2.d0 - 0.5d0*DR*VR**2.d0)
	  CR  = DSQRT(GAMMA*PR/DR)

      ! calculate wave speed estimates
      CALL ESTIME(PM,UM,SL,SR,SM)

      ! Solve the Riemann problem
	  CALL  RiemannSolver(Prim)

	  CSV0(1) = prim(1)
	  CSV0(2) = prim(1)*prim(2)
	  CSV0(3) = prim(1)*prim(3)
	  CSV0(4) = prim(4)/(gamma-1.d0) + 0.5d0*prim(1)*( prim(2)**2.d0 + prim(3)**2.d0 )

      ! Now solve for derivatives
	  ! Compute eigenstructure
      CALL JacobX(Prim,lams,LV,RV)

      ! SUBROUTINE DERIVSOLVERX(LV,RV,lams,QL,QR,Q)
	  CALL DERIVSOLVERX(LV,RV,lams,QX_XL(L,:,I,J),QX_XR(L,:,I,J),QX)
	  CALL DERIVSOLVERX(LV,RV,lams,QY_XL(L,:,I,J),QY_XR(L,:,I,J),QY)
	  CALL DERIVSOLVERX(LV,RV,lams,QXX_XL(L,:,I,J),QXX_XR(L,:,I,J),QXX)
	  CALL DERIVSOLVERX(LV,RV,lams,QXY_XL(L,:,I,J),QXY_XR(L,:,I,J),QXY)
	  CALL DERIVSOLVERX(LV,RV,lams,QYY_XL(L,:,I,J),QYY_XR(L,:,I,J),QYY)

      !  The Cauchy - Kovalevski procedure
	  CALL Kovalevski(CSV0,PRIM,QX,QY,QT,QXX,QXY,QYY,QTT)

      ! finally the flux

	  ! compute the leading term
      Select case(FluxType)
	   case(0)
  !     Simpson integration is OK
   	    FHLLC = 0.d0
		DO K=0,2
         QADER = CSV0 + NODES(K)*QT + 0.5d0*NODES(K)**2.d0*QTT 
         CALL FLUEVALX(QADER, FLU)
	     FHLLC = FHLLC + FLU*WEI(K)
        ENDDO

	   case(1)
	    Call HLLC_flux
	   	! compute flux derivatives
        CALL FluxTimeDerivX(CSV0,QT,QTT,FT,FTT)
        FHLLC = FHLLC + FT*DT/2.d0 + FTT*DT**2.d0/6.d0
	   case(2)
	   
	    CALL MUSTA_FLUX(HX,DT)
	   	! compute flux derivatives
        CALL FluxTimeDerivX(CSV0,QT,QTT,FT,FTT)
        FHLLC = FHLLC + FT*DT/2.d0 + FTT*DT**2.d0/6.d0
      End select

	  DO K=1,4
	   FX(K,i,j) = FX(K,i,j) + 0.5d0*FHLLC(K)
	  ENDDO

     ENDDO

     enddo
	enddo
  END SUBROUTINE
  

  SUBROUTINE FluxTimeDerivX(Q,QT,QTT,FT,FTT)
   REAL(8) Q(4),QT(4),QTT(4),FT(4),FTT(4)
   REAL(8) GM,s1

    
    GM = GAMMA
	FT(1) =   QT(2)
	FT(2) = 2*Q(2)/Q(1)*QT(2)-Q(2)**2/Q(1)**2*QT(1)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)
    FT(3) = QT(2)*Q(3)/Q(1)+Q(2)*QT(3)/Q(1)-Q(2)*Q(3)/Q(1)**2*QT(1)
    FT(4) = QT(2)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-Q(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+Q(2)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)) 

	FTT = 0.

	FTT(1) = QTT(2)
    FTT(2) = 2*QT(2)**2/Q(1)-4*Q(2)/Q(1)**2*QT(2)*QT(1)+2*Q(2)/Q(1)*QTT(2)+2*Q(2)**2/Q(1)**3*QT(1)**2-Q(2)**2/Q(1)**2*QTT(1)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2)

    FTT(3) = QTT(2)*Q(3)/Q(1)+2*QT(2)*QT(3)/Q(1)-2*QT(2)*Q(3)/Q(1)**2*QT(1)+Q(2)*QTT(3)/Q(1)-2*Q(2)*QT(3)/Q(1)**2*QT(1)+2*Q(2)*Q(3)/Q(1)**3*QT(1)**2-Q(2)*Q(3)/Q(1)**2*QTT(1)  
		
	S1 = QTT(2)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-2*QT(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+2*QT(2)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))	
	FTT(4) = s1+2*Q(2)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2-2*Q(2)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)-Q(2)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)+Q(2)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))


	END SUBROUTINE



  SUBROUTINE FluxY
   integer i,j,L
   Real(8) prim(5),s
   ! solution of the Riemann problem at cell interface positions
   REAL(8) :: CSV0(4),QADER(4)
   REAL(8) :: QX(4),QY(4),QT(4)
   REAL(8) :: QXX(4),QXY(4),QYY(4),QTT(4)
   REAL(8) TAU, FLU(4)
   ! matrix of  right and left  eigenvectors + eigenvalues
   REAL(8) RV(1:4,1:4), LV(1:4,1:4),LAMS(4)
   REAL(8) FT(4), FTT(4)
   Real(8) Nodes(0:2),WEI(0:2)

    Nodes(0) = 0.d0;    Nodes(1) = DT/2.d0;    Nodes(2) = DT
	WEI(0)  = 1.D0/6;	WEI(1)  = 4.D0/6.d0;	WEI(2)  = 1.D0/6.d0;


    do i=1,nx
	do j=0,ny

      FY(:,i,j) = 0.d0

     ! Solve Riemann problem (j,j+1) and store quantities in I 
     ! Input parameters DL.UL,VL,PL,CL,EL and DR,UR,VR,PR,CR,ER

     DO L=1,2
	  ! SWAP HERE U AND V
      DL  = Q_YL(L,1,i,j)
      VL  = Q_YL(L,2,i,j)/Q_YL(L,1,i,j)
      UL  = Q_YL(L,3,i,j)/Q_YL(L,1,i,j)
	  EL  = Q_YL(L,4,i,j)
      PL  = (GAMMA-1.d0)*( EL - 0.5d0*DL*UL**2.d0 - 0.5d0*DL*VL**2.d0)
	  CL  = DSQRT(GAMMA*PL/DL)

      DR  = Q_YR(L,1,i,j)
      VR  = Q_YR(L,2,i,j)/Q_YR(L,1,i,j)
      UR  = Q_YR(L,3,i,j)/Q_YR(L,1,i,j)
      ER  = Q_YR(L,4,i,j)
      PR  = (GAMMA-1.d0)*(ER - 0.5d0*DR*UR**2.d0 - 0.5d0*DR*VR**2.d0)
	  CR  = DSQRT(GAMMA*PR/DR)


      ! calculate wave speed estimates
      CALL ESTIME(PM,UM,SL,SR,SM)
      ! Solve the Riemann problem
	  CALL  RiemannSolver(Prim)

      ! swap back
      S = Prim(3)
	  Prim(3) = Prim(2)
	  Prim(2) = S

	  CSV0(1) = prim(1)
	  CSV0(2) = prim(1)*prim(2)
	  CSV0(3) = prim(1)*prim(3)
	  CSV0(4) = prim(4)/(gamma-1.d0) + 0.5d0*prim(1)*( prim(2)**2.d0 + prim(3)**2.d0 )

      ! so now the intercell vectors of primitive and conservative variables are usual ones

      ! Now solve for derivatives

	  ! Compute eigenstructure
      CALL JacobY(Prim,lams,LV,RV)

	  CALL DERIVSOLVERY(LV,RV,lams,QX_YL(L,:,I,J),QX_YR(L,:,I,J),QX)
	  CALL DERIVSOLVERY(LV,RV,lams,QY_YL(L,:,I,J),QY_YR(L,:,I,J),QY)
	  CALL DERIVSOLVERY(LV,RV,lams,QXX_YL(L,:,I,J),QXX_YR(L,:,I,J),QXX)
	  CALL DERIVSOLVERY(LV,RV,lams,QXY_YL(L,:,I,J),QXY_YR(L,:,I,J),QXY)
	  CALL DERIVSOLVERY(LV,RV,lams,QYY_YL(L,:,I,J),QYY_YR(L,:,I,J),QYY)

      !  The Cauchy - Kovalevski procedure
	  CALL Kovalevski(CSV0,PRIM,QX,QY,QT,QXX,QXY,QYY,QTT)

  
     ! finally the flux
      Select case(FluxType)
	   case(0)
  !     Simpson integration is OK
   	    FHLLC = 0.d0
		DO K=0,2
         QADER = CSV0 + NODES(K)*QT + 0.5d0*NODES(K)**2.d0*QTT 
         CALL FLUEVALY(QADER, FLU)
	     FHLLC = FHLLC + FLU*WEI(K)
        ENDDO
	   case(1)
	   ! compute the leading term
	    Call HLLC_flux
 	   ! swap 2 and 3 components back
	    S = fhllc(3)
	    fhllc(3) = fhllc(2)
	    fhllc(2) = s
	    ! compute flux derivatives
        CALL FluxTimeDerivY(CSV0,QT,QTT,FT,FTT)
        FHLLC = FHLLC + FT*DT/2 + FTT*DT**2.d0/6.d0
	   case(2)
	   ! compute the leading term
	    CALL MUSTA_FLUX(HY,DT)
 	   ! swap 2 and 3 components back
	    S = fhllc(3)
	    fhllc(3) = fhllc(2)
	    fhllc(2) = s
	    ! compute flux derivatives
        CALL FluxTimeDerivY(CSV0,QT,QTT,FT,FTT)
        FHLLC = FHLLC + FT*DT/2.d0 + FTT*DT**2.d0/6.d0
      End select
	  DO K=1,4
	   FY(K,i,j) = FY(K,i,j) + 0.5d0*FHLLC(K)
	  ENDDO
 
     ENDDO

	enddo
	enddo

  END SUBROUTINE


  SUBROUTINE FluxTimeDerivY(Q,QT,QTT,FT,FTT)
   REAL(8) Q(4),QT(4),QTT(4),FT(4),FTT(4)
   REAL(8) GM,s1

    
    GM = GAMMA

    FT(1) = QT(3)
	FT(2) = QT(3)*Q(2)/Q(1)+Q(3)*QT(2)/Q(1)-Q(3)*Q(2)/Q(1)**2*QT(1)
    FT(3) = 2*Q(3)/Q(1)*QT(3)-Q(3)**2/Q(1)**2*QT(1)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2)
    FT(4) = QT(3)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-Q(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+Q(3)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))

    FTT(1) = QTT(3)
    FTT(2) = QTT(3)*Q(2)/Q(1)+2*QT(3)*QT(2)/Q(1)-2*QT(3)*Q(2)/Q(1)**2*QT(1)+Q(3)*QTT(2)/Q(1)-2*Q(3)*QT(2)/Q(1)**2*QT(1)+2*Q(3)*Q(2)/Q(1)**3*QT(1)**2-Q(3)*Q(2)/Q(1)**2*QTT(1)
    FTT(3) = 2*QT(3)**2/Q(1)-4*Q(3)/Q(1)**2*QT(3)*QT(1)+2*Q(3)/Q(1)*QTT(3)+2*Q(3)**2/Q(1)**3*QT(1)**2-Q(3)**2/Q(1)**2*QTT(1)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2)

    s1 = QTT(3)/Q(1)*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))-2*QT(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)+2*QT(3)/Q(1)*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))	  
	FTT(4) = s1+2*Q(3)/Q(1)**3*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QT(1)**2-2*Q(3)/Q(1)**2*(QT(4)+(gm-1)*(QT(4)-(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)/2+(Q(2)**2+Q(3)**2)/Q(1)**2*QT(1)/2))*QT(1)-Q(3)/Q(1)**2*(Q(4)+(gm-1)*(Q(4)-(Q(2)**2+Q(3)**2)/Q(1)/2))*QTT(1)+Q(3)/Q(1)*(QTT(4)+(gm-1)*(QTT(4)-(2*QT(2)**2+2*Q(2)*QTT(2)+2*QT(3)**2+2*Q(3)*QTT(3))/Q(1)/2+(2*Q(2)*QT(2)+2*Q(3)*QT(3))/Q(1)**2*QT(1)-(Q(2)**2+Q(3)**2)/Q(1)**3*QT(1)**2+(Q(2)**2+Q(3)**2)/Q(1)**2*QTT(1)/2))

	END SUBROUTINE

   SUBROUTINE MUSTA_FLUX(H,DT)
  !   Purpose: to compute the FORCE2 flux 
      INTEGER K, L,STAGES
      Real(8) H,DT,ERR
      Real(8) QL(4),UM(4),QR(4),FL(4),FM(4),FR(4),FO(4),UMOL(4)
	  Real(8) ALFDI,ALFIN,DTODX,DXODT,ALPHA

      STAGES = 3
	  ALPHA = 1.
      DTODX = DT/H
      DXODT = H/DT
      ALFDI = ALPHA*DTODX
      ALFIN = 1.0/ALFDI


      FL(1) = DL*UL
      FL(2) = DL*UL*UL + PL
      FL(3) = DL*UL*VL
      FL(4) = UL*(EL + PL)

      FR(1) = DR*UR
      FR(2) = DR*UR*UR + PR
      FR(3) = DR*UR*VR
      FR(4) = UR*(ER + PR) 

      QL(1) = DL
      QL(2) = DL*UL
      QL(3) = DL*VL
      QL(4) = EL

      QR(1) = DR
      QR(2) = DR*UR
      QR(3) = DR*VR
      QR(4) = ER

      UMOL = 100.

      DO L=1,STAGES

         DO  K = 1, 4
!           Evaluate intermediate state UM
            UM(K) = 0.5*(QL(K)+QR(K)) - 0.5*ALFDI*(FR(K) - FL(K))
         ENDDO

!        Evaluate intermediate flux FM

         ! here use fluxevalx since it is correct here 
         CALL FLUEVALX(UM,FM)

!        Evaluate flux FORCE1
         DO K = 1, 4
            FO(K)=0.25*(FL(K)+2.0*FM(K)+FR(K)-ALFIN*(QR(K)-QL(K)))
         ENDDO


!        Open Riemann fun. Modify data left and right

         DO  K=1,4
            QL(K) = QL(K) - ALFDI*(FO(K)-FL(K))
            QR(K) = QR(K) - ALFDI*(FR(K)-FO(K))
         ENDDO   

!        Evaluate fluxes corresponding to modified data

         ! here use fluxevalx since it is correct here 
         CALL FLUEVALX(QL,FL)
         CALL FLUEVALX(QR,FR)

      ENDDO

      DO K=1,4
        FHLLC(K) = FO(K)
      ENDDO
   END SUBROUTINE



  SUBROUTINE Kovalevski(Q,PRIM,QX,QY,QT,QXX,QXY,QYY,QTT)
   Implicit Real(8) (s,t)
   REAL(8) PRIM(4),Q(4)
   REAL(8) QX(4),QY(4),QT(4)
   REAL(8) QXX(4),QXY(4),QYY(4),QTT(4)
   REAL(8) gm

    
	! input arrays:
	! leading term:
	! Prim - vector of primitive variables 
	! Q - vector of convervative ones
	! QX, QY - spatial derivatives

      ! prim = (d,u,v,p,c)
	  ! consev = (d,du,dv,E) = (d,m,n,E)

      ! for the second order ADER

      gm = gamma
      
	  QT = 0.d0

	  QT(1) =  -Qx(2)-Qy(3)
      t1 = Q(2)
      t2 = Q(1)
      t3 = 1.d0/t2
      t5 = Qx(2)
      t8 = t1**2.d0
      t9 = t2**2.d0
      t10 = 1/t9
      t12 = Qx(1)
      t15 = Qx(4)
      t17 = Q(3)
      t18 = Qx(3)
      t23 = t17**2.d0
      t30 = Qy(2)
      t33 = Qy(3)
      t37 = Qy(1)
      QT(2) = -2.d0*t1*t3*t5+t8*t10*t12-(gm-1.d0)*(t15-(t1*t5+t17*t18)*t3+(t8+t23)*t10*t12/2.d0)-t30*t17*t3-t1*t33*t3+t1*t17*t10*t37

      t1 = Qx(2)
      t2 = Q(3)
      t4 = Q(1)
      t5 = 1.d0/t4
      t7 = Q(2)
      t8 = Qx(3)
      t12 = t4**2.d0
      t13 = 1.d0/t12
      t14 = Qx(1)
      t18 = Qy(3)
      t21 = t2**2.d0
      t23 = Qy(1)
      t26 = Qy(4)
      t27 = Qy(2)
      t33 = t7**2.d0
      QT(3) = -t1*t2*t5-t7*t8*t5+t7*t2*t13*t14-2.d0*t2*t5*t18+t21*t13*t23-(gm-1.d0)*(t26-(t7*t27+t2*t18)*t5+(t33+t21)*t13*t23/2.d0)
	   

      t1 = Qx(2)
      t2 = Q(1)
      t3 = 1.d0/t2
      t5 = Q(4)
      t6 = gm-1.d0
      t7 = Q(2)
      t8 = t7**2.d0
      t9 = Q(3)
      t10 = t9**2.d0
      t11 = t8+t10
      t16 = t5+t6*(t5-t11*t3/2.d0)
      t18 = t2**2.d0
      t19 = 1.d0/t18
      t21 = Qx(1)
      t25 = Qx(4)
      t27 = Qx(3)
      t32 = t11*t19
      t39 = Qy(3)
      t43 = Qy(1)
      t47 = Qy(4)
      t48 = Qy(2)
      QT(4) = -t1*t3*t16+t7*t19*t16*t21-t7*t3*(t25+t6*(t25-(t7*t1+t9*t27)*t3+t32*t21/2.d0))-t39*t3*t16+t19*t9*t16*t43-t9*t3*(t47+t6*(t47-(t7*t48+t9*t39)*t3+t32*t43/2.d0))


     ! for the third order ADER derivatives of the conservative variables

	  t1 = gm-1.d0
      t2 = Qyy(4)
      t3 = Qy(2)
      t4 = t3**2.d0
      t5 = Q(2)
      t6 = Qyy(2)
      t8 = Qy(3)
      t9 = t8**2.d0
      t10 = Q(3)
      t11 = Qyy(3)
      t14 = Q(1)
      t15 = 1.d0/t14
      t21 = t14**2.d0
      t22 = 1.d0/t21
      t24 = Qy(1)
      t26 = t5**2.d0
      t27 = t10**2.d0
      t28 = t26+t27
      t30 = 1.d0/t21/t14
      t31 = t28*t30
      t32 = t24**2.d0
      t34 = t28*t22
      t35 = Qyy(1)
      t41 = Qx(2)
      t42 = Qx(1)
      t47 = t42**2.d0
      t51 = t22*t42
      t58 = t22*t24
      t61 = Qx(3)
      t65 = t5*t10
      t66 = Qxy(1)
      t77 = t1*(t2-(t4+t5*t6+t9+t10*t11)*t15+2.d0*(t5*t3+t10*t8)*t22*t24-t31*t32+t34*t35/2)-4.d0*t5*t22*t41*t42+2*t26*t30*t47-2.d0*t3*t10*t51-2.d0*t5*t8*t51-2.d0*t41*t10*t58-2.d0*t5*t61*t58-2.d0*t65*t22*t66+2.d0*t9*t15+2.d0*t10*t15*t11-t27*t22*t35
	  t89 = Qxy(2)
      t99 = Qxy(3)
      t103 = Qxx(4)
      t104 = t41**2.d0
      t105 = Qxx(2)
      t107 = t61**2.d0
      t108 = Qxx(3)
      t119 = Qxx(1)
      t131 = -4.d0*t10*t22*t8*t24+2.d0*t27*t30*t32+4.d0*t65*t30*t24*t42+2.d0*t89*t10*t15+2.d0*t3*t61*t15+2.d0*t41*t8*t15+2.d0*t5*t99*t15+t1*(t103-(t104+t5*t105+t107+t10*t108)*t15+2.d0*(t5*t41+t10*t61)*t22*t42-t31*t47+t34*t119/2.d0)+2.d0*t104*t15+2.d0*t5*t15*t105-t26*t22*t119
	  QTT(1) = t77+t131

     ! ************ QTT(2)

      t1 = Q(2)
      t2 = Q(1)
      t3 = 1.d0/t2
      t4 = t1*t3
      t5 = Qx(2)
      t8 = t1**2.d0
      t9 = t2**2.d0
      t10 = 1.d0/t9
      t11 = t8*t10
      t12 = Qx(1)
      t14 = gm-1.d0
      t15 = Qx(4)
      t17 = Q(3)
      t18 = Qx(3)
      t20 = t1*t5+t17*t18
      t23 = t17**2.d0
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
      t40 = -2.d0*t4*t5+t11*t12-t29-t31*t3-t34*t3+t36*t38
      t44 = t1*t10
      t45 = -t5-t33
      t49 = t5**2.d0
      t55 = Qxx(2)
      t59 = 1.d0/t9/t2
      t60 = t8*t59
      t61 = t12**2.d0
      t64 = Qxx(1)
      t66 = Qxx(4)
      t68 = t18**2.d0
      t69 = Qxx(3)
      t74 = 2.d0*t20*t10
      t76 = t24*t59
      t81 = t14*(t66-(t49+t1*t55+t68+t17*t69)*t3+t74*t12-t76*t61+t25*t64/2.d0)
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
      t102 = 2.d0*t36*t99*t12
      t103 = Qxy(1)
      t105 = t36*t10*t103
      t106 = -2.d0*t49*t3+4.d0*t44*t5*t12-2.d0*t4*t55-2.d0*t60*t61+t11*t64-t81-t84-t86+t88-t90-t93+t94+t96+t98-t102+t105
      t112 = t12*t45
      t115 = -t55-t91
      t118 = Q(4)
      t123 = t118+t14*(t118-t24*t3/2.d0)
      t126 = t123*t12
      t130 = t15+t29
      t151 = t123*t37
      t153 = -t55*t3*t123+2.d0*t5*t10*t126-2.d0*t5*t3*t130-2.d0*t1*t59*t123*t61+2.d0*t44*t130*t12+t44*t123*t64-t4*(t66+t81)-t91*t3*t123+t33*t10*t126-t33*t3*t130+t18*t10*t151
      t158 = t17*t10
      t163 = t18*t3
      t164 = Qy(4)
      t167 = t1*t30+t17*t33
      t173 = t14*(t164-t167*t3+t25*t37/2)
      t174 = t164+t173
      t178 = t17*t3
      t179 = Qxy(4)
      t187 = 2.d0*t167*t10
      t192 = t37*t12
      t197 = t14*(t179-(t5*t30+t1*t82+t18*t33+t17*t91)*t3+t187*t12/2.d0+t74*t37/2.d0-t76*t192+t25*t103/2.d0)
      t207 = t23*t10
      t209 = -t95*t3-t97*t3+t36*t87-2.d0*t178*t33+t207*t37-t173
      t237 = t23*t59
      t241 = -t55*t17*t3-2.d0*t5*t18*t3+2.d0*t95*t87-t1*t69*t3+2.d0*t97*t87-2.d0*t36*t59*t61+t36*t10*t64-2.d0*t163*t33+2.d0*t158*t33*t12-2.d0*t178*t91+2.d0*t158*t37*t18-2.d0*t237*t192+t207*t103-t197
      t257 = -2.d0*t17*t59*t151*t12+t158*t130*t37+t158*t123*t103-t163*t174+t158*t174*t12-t178*(t179+t197)-(t40*t5+t1*t106+t209*t18+t17*t241)*t3+t74*t45/2.d0+(t1*t40+t17*t209)*t10*t12-t76*t112+t25*t115/2.d0
	  t274 = Qyy(2)
      t282 = Qyy(3)
      t287 = t37**2.d0
      t291 = Qyy(1)
      t294 = -2.d0*t30*t3*t5+2.d0*t44*t5*t37-2.d0*t4*t82+2.d0*t44*t12*t30-2.d0*t60*t192+t11*t103-t197-t274*t17*t3-2.d0*t30*t33*t3+2.d0*t31*t38-t1*t282*t3+2.d0*t34*t38-2.d0*t36*t59*t287+t36*t10*t291
	  t299 = t10*t45
      t303 = t33**2.d0
      t314 = Qyy(4)
      t315 = t30**2.d0
      t327 = -t84-t90+t96-t86-t93+t98+t88+t94-t102+t105-2.d0*t303*t3+4.d0*t158*t33*t37-2.d0*t178*t282-2.d0*t237*t287+t207*t291-t14*(t314-(t315+t1*t274+t303+t17*t282)*t3+t187*t37-t76*t287+t25*t291/2.d0)
	  
	  QTT(2) = -2.d0*t40*t3*t5+2.d0*t44*t5*t45-2.d0*t4*t106+2.d0*t44*t12*t40-2.d0*t60*t112+t11*t115-t14*(t153+t257)-t294*t17*t3-t30*t209*t3+t31*t299-t40*t33*t3-t1*t327*t3+t34*t299+t40*t17*t38+t1*t209*t38-2.d0*t36*t99*t45+t36*t10*(-t82-t282)

     ! ***********************  QTT(3)

      t1 = Qx(2)
      t2 = t1**2.d0
      t3 = Q(1)
      t4 = 1.d0/t3
      t7 = Q(2)
      t8 = t3**2.d0
      t9 = 1.d0/t8
      t10 = t7*t9
      t11 = Qx(1)
      t15 = t7*t4
      t16 = Qxx(2)
      t19 = t7**2.d0
      t21 = 1.d0/t8/t3
      t22 = t19*t21
      t23 = t11**2.d0
      t26 = t19*t9
      t27 = Qxx(1)
      t29 = gm-1.d0
      t30 = Qxx(4)
      t32 = Qx(3)
      t33 = t32**2.d0
      t34 = Q(3)
      t35 = Qxx(3)
      t42 = t7*t1+t34*t32
      t43 = 2.d0*t42*t9
      t45 = t34**2.d0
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
      t81 = 2.d0*t77*t21*t72*t11
      t82 = Qxy(1)
      t84 = t77*t9*t82
      t85 = -2.d0*t2*t4+4.d0*t10*t1*t11-2.d0*t15*t16-2.d0*t22*t23+t26*t27-t29*(t30-(t2+t7*t16+t33+t34*t35)*t4+t43*t11-t47*t23+t49*t27/2.d0)-t56-t59+t62-t65-t68+t70+t74+t76-t81+t84
	  t91 = t34*t4
      t94 = t45*t9
      t96 = Qy(4)
      t99 = t7*t57+t34*t63
      t105 = t29*(t96-t99*t4+t49*t72/2.d0)
      t106 = -t71*t4-t75*t4+t77*t61-2.d0*t91*t63+t94*t72-t105
      t109 = -t1-t63
      t110 = t9*t109
      t115 = Qx(4)
      t121 = t29*(t115-t42*t4+t49*t11/2.d0)
      t125 = -2.d0*t15*t1+t26*t11-t121-t60*t4-t69*t4+t77*t73
      t147 = t34*t9
      t156 = t45*t21
      t157 = t72*t11
      t161 = Qxy(4)
      t169 = 2.d0*t99*t9
      t178 = t29*(t161-(t1*t57+t7*t54+t32*t63+t34*t66)*t4+t169*t11/2.d0+t43*t72/2.d0-t47*t157+t49*t82/2.d0)
	  t179 = -t16*t34*t4-2.d0*t1*t32*t4+2.d0*t71*t61-t7*t35*t4+2.d0*t75*t61-2.d0*t77*t21*t23+t77*t9*t27-2.d0*t32*t4*t63+2.d0*t147*t63*t11-2.d0*t91*t66+2.d0*t147*t72*t32-2.d0*t156*t157+t94*t82-t178
	  t200 = t63**2.d0
      t206 = Qyy(3)
      t209 = t72**2.d0
      t212 = Qyy(1)
      t214 = Qyy(4)
      t215 = t57**2.d0
      t216 = Qyy(2)
      t227 = t29*(t214-(t215+t7*t216+t200+t34*t206)*t4+t169*t72-t47*t209+t49*t212/2.d0)
      t228 = -t56-t65+t74-t59-t68+t76+t62+t70-t81+t84-2.d0*t200*t4+4.d0*t147*t63*t72-2.d0*t91*t206-2.d0*t156*t209+t94*t212-t227
      t234 = t72*t109
      t237 = -t54-t206
      t240 = Q(4)
      t245 = t240+t29*(t240-t46*t4/2.d0)
      t248 = t245*t72
      t251 = t96+t105
      t254 = t245*t11
      t264 = t57*t4
      t265 = t115+t121
      t273 = -t54*t4*t245+t1*t9*t248-t1*t4*t251+t57*t9*t254-2.d0*t7*t21*t254*t72+t10*t251*t11+t10*t245*t82-t264*t265+t10*t265*t72-t15*(t161+t178)-t206*t4*t245
      t321 = -2.d0*t264*t1+2.d0*t10*t1*t72-2.d0*t15*t54+2.d0*t10*t11*t57-2.d0*t22*t157+t26*t82-t178-t216*t34*t4-2.d0*t57*t63*t4+2.d0*t60*t73-t7*t206*t4+2.d0*t69*t73-2.d0*t77*t21*t209+t77*t9*t212
      t339 = 2.d0*t63*t9*t248-2.d0*t63*t4*t251-2.d0*t34*t21*t245*t209+2.d0*t147*t251*t72+t147*t245*t212-t91*(t214+t227)-(t125*t57+t7*t321+t106*t63+t34*t228)*t4+t169*t109/2.d0+(t7*t125+t34*t106)*t9*t72-t47*t234+t49*t237/2.d0
      QTT(3) = -t85*t34*t4-t1*t106*t4+t71*t110-t125*t32*t4-t7*t179*t4+t75*t110+t125*t34*t61+t7*t106*t61-2.d0*t77*t21*t11*t109+t77*t9*(-t16-t66)-2.d0*t4*t106*t63+2.d0*t147*t63*t109-2.d0*t91*t228+2.d0*t147*t72*t106-2.d0*t156*t234+t94*t237-t29*(t273+t339) 

	  ! ******************** QTT(4)

      t1 = Qx(2)
      t2 = t1**2.d0
      t3 = Q(1)
      t4 = 1.d0/t3
      t7 = Q(2)
      t8 = t3**2.d0
      t9 = 1.d0/t8
      t10 = t7*t9
      t11 = Qx(1)
      t15 = t7*t4
      t16 = Qxx(2)
      t19 = t7**2.d0
      t21 = 1.d0/t8/t3
      t22 = t19*t21
      t23 = t11**2.d0
      t26 = t19*t9
      t27 = Qxx(1)
      t29 = gm-1.d0
      t30 = Qxx(4)
      t32 = Qx(3)
      t33 = t32**2.d0
      t34 = Q(3)
      t35 = Qxx(3)
      t42 = t7*t1+t34*t32
      t43 = 2.d0*t42*t9
      t45 = t34**2.d0
      t46 = t19+t45
      t47 = t46*t21
      t49 = t46*t9
      t53 = t29*(t30-(t2+t7*t16+t33+t34*t35)*t4+t43*t11-t47*t23+t49*t27/2.d0)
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
      t81 = 2.d0*t77*t21*t72*t11
      t82 = Qxy(1)
      t84 = t77*t9*t82
      t85 = -2.d0*t2*t4+4.d0*t10*t1*t11-2.d0*t15*t16-2.d0*t22*t23+t26*t27-t53-t56-t59+t62-t65-t68+t70+t74+t76-t81+t84
      t87 = Q(4)
      t92 = t87+t29*(t87-t46*t4/2.d0)
      t94 = t1*t9
      t95 = -t1-t63
      t96 = t92*t95
      t98 = t1*t4
      t99 = t98*t92
      t100 = t92*t11
      t101 = t10*t100
      t102 = Qx(4)
      t108 = t29*(t102-t42*t4+t49*t11/2.d0)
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
      t126 = t29*(t117-t120*t4+t49*t72/2.d0)
      t127 = t117+t126
      t128 = t116*t127
      t135 = -2.d0*t15*t1+t26*t11-t108-t60*t4-t69*t4+t77*t73
      t142 = t45*t9
      t144 = -t71*t4-t75*t4+t77*t61-2.d0*t116*t63+t142*t72-t126
      t146 = t7*t135+t34*t144
      t153 = -t99+t101-t110-t112+t115-t128+t29*(-t99+t101-t110-t112+t115-t128-t146*t4+t49*t95/2.d0)
      t157 = t7*t21
      t163 = -t16-t66
      t171 = t16*t4*t92
      t173 = 2.d0*t94*t100
      t175 = 2.d0*t98*t109
      t178 = 2.d0*t157*t92*t23
      t181 = 2.d0*t10*t109*t11
      t183 = t10*t92*t27
      t185 = t15*(t30+t53)
      t187 = t66*t4*t92
      t188 = t63*t9
      t189 = t188*t100
      t190 = t111*t109
      t192 = t32*t9*t114
      t193 = t34*t21
      t194 = t114*t11
      t196 = 2.d0*t193*t194
      t197 = t109*t72
      t198 = t113*t197
      t199 = t92*t82
      t200 = t113*t199
      t201 = t32*t4
      t202 = t201*t127
      t203 = t127*t11
      t204 = t113*t203
      t205 = Qxy(4)
      t213 = 2.d0*t120*t9
      t218 = t72*t11
      t223 = t29*(t205-(t1*t57+t7*t54+t32*t63+t34*t66)*t4+t213*t11/2.d0+t43*t72/2.d0-t47*t218+t49*t82/2.d0)
      t224 = t205+t223
      t225 = t116*t224
      t226 = -t171+t173-t175-t178+t181+t183-t185-t187+t189-t190+t192
      t256 = t45*t21
      t260 = -t16*t34*t4-2.d0*t1*t32*t4+2.d0*t71*t61-t7*t35*t4+2.d0*t75*t61-2.d0*t77*t21*t23+t77*t9*t27-2.d0*t201*t63+2.d0*t113*t63*t11-2.d0*t116*t66+2.d0*t113*t72*t32-2.d0*t256*t218+t142*t82-t223
      t267 = 2*t146*t9
      t274 = -t196+t198+t200-t202+t204-t225-(t135*t1+t7*t85+t144*t32+t34*t260)*t4+t43*t95/2.d0+t267*t11/2.d0-t47*t11*t95+t49*t163/2.d0
      t277 = -t171+t173-t175-t178+t181+t183-t185-t187+t189-t190+t192-t196+t198+t200-t202+t204-t225+t29*(t226+t274)
      t279 = t63**2.d0
      t285 = Qyy(3)
      t288 = t72**2.d0
      t291 = Qyy(1)
      t293 = Qyy(4)
      t294 = t57**2.d0
      t295 = Qyy(2)
      t306 = t29*(t293-(t294+t7*t295+t279+t34*t285)*t4+t213*t72-t47*t288+t49*t291/2.d0)
      t307 = -t56-t65+t74-t59-t68+t76+t62+t70-t81+t84-2.d0*t279*t4+4.d0*t113*t63*t72-2.d0*t116*t285-2.d0*t256*t288+t142*t291-t306
      t319 = -t54-t285
      t327 = t54*t4*t92
      t328 = t94*t114
      t329 = t98*t127
      t331 = t57*t9*t100
      t333 = 2.d0*t157*t194
      t334 = t10*t203
      t335 = t10*t199
      t336 = t57*t4
      t337 = t336*t109
      t338 = t10*t197
      t339 = t15*t224
      t341 = t285*t4*t92
      t343 = 2.d0*t188*t114
      t345 = 2.d0*t111*t127
      t348 = 2.d0*t193*t92*t288
      t351 = 2.d0*t113*t127*t72
      t353 = t113*t92*t291
      t355 = t116*(t293+t306)
      t356 = -t327+t328-t329+t331-t333+t334+t335-t337+t338-t339-t341
      t387 = -2.d0*t336*t1+2.d0*t10*t1*t72-2.d0*t15*t54+2.d0*t10*t11*t57-2.d0*t22*t218+t26*t82-t223-t295*t34*t4-2.d0*t57*t63*t4+2.d0*t60*t73-t7*t285*t4+2.d0*t69*t73-2.d0*t77*t21*t288+t77*t9*t291
      t402 = t343-t345-t348+t351+t353-t355-(t135*t57+t7*t387+t144*t63+t34*t307)*t4+t213*t95/2.d0+t267*t72/2.d0-t47*t72*t95+t49*t319/2.d0
	  t405 = -t327+t328-t329+t331-t333+t334+t335-t337+t338-t339-t341+t343-t345-t348+t351+t353-t355+t29*(t356+t402)

      QTT(4) = -t85*t4*t92+t94*t96-t98*t153+t135*t9*t100-2.d0*t157*t100*t95+t10*t153*t11+t10*t92*t163-t135*t4*t109+t10*t109*t95-t15*t277-t307*t4*t92+t188*t96-t111*t153+t144*t9*t114-2.d0*t193*t114*t95+t113*t153*t72+t113*t92*t319-t144*t4*t127+t113*t127*t95-t116*t405



  END SUBROUTINE

 END MODULE ADER3_TITAREV
