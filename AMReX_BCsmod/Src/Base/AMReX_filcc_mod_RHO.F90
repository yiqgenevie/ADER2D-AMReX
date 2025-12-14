
module amrex_filcc_RHO_module

  use amrex_fort_module, only : amrex_real, amrex_spacedim
  use amrex_bc_types_module
  use amrex_constants_module

  implicit none
  
  double precision :: x_ramp = 1.D0/6.D0 
  double precision :: BIG_NUM = 1.D20 

#if !(defined(AMREX_USE_CUDA) && defined(AMREX_USE_GPU_PRAGMA) && defined(AMREX_GPU_PRAGMA_NO_HOST))
  interface amrex_filcc_RHO
     module procedure amrex_filcc_1_RHO
     module procedure amrex_filcc_n_RHO
  end interface amrex_filcc_RHO
#endif

  private
#if !(defined(AMREX_USE_CUDA) && defined(AMREX_USE_GPU_PRAGMA) && defined(AMREX_GPU_PRAGMA_NO_HOST))
  public :: amrex_filcc_RHO, amrex_fab_filcc_RHO, amrex_hoextraptocc_RHO
#endif
  public :: amrex_filccn_RHO
  public :: amrex_ext_dir_RHO
  public :: IntegrateState_RHO
  public :: DoubleMachReflectionfunc_RHO
#if (AMREX_SPACEDIM == 3)
  public :: amrex_hoextraptocc_3d_RHO
#endif
#if (AMREX_SPACEDIM == 2)
  public :: amrex_hoextraptocc_2d_RHO
#endif

#if !(defined(AMREX_USE_CUDA) && defined(AMREX_USE_GPU_PRAGMA) && defined(AMREX_GPU_PRAGMA_NO_HOST))
#ifndef AMREX_XSDK
  public :: filccn_RHO
#endif
#endif

contains

#if !(defined(AMREX_USE_CUDA) && defined(AMREX_USE_GPU_PRAGMA) && defined(AMREX_GPU_PRAGMA_NO_HOST))

  subroutine amrex_filcc_n_RHO(q,qlo,qhi,domlo,domhi,dx,xlo,bclo,bchi,time)
    integer, intent(in) :: qlo(4), qhi(4)
    integer, dimension(amrex_spacedim), intent(in) :: domlo, domhi
    real(amrex_real), intent(in) :: dx(amrex_spacedim), xlo(amrex_spacedim)
    integer, intent(in) :: bclo(amrex_spacedim,*), bchi(amrex_spacedim,*)
    real(amrex_real), intent(inout) :: q(qlo(1):qhi(1),qlo(2):qhi(2),qlo(3):qhi(3),qlo(4):qhi(4))
    integer :: i, bc(amrex_spacedim,2)
    double precision, intent(in) :: time 
    do i = qlo(4), qhi(4)
       bc(:,1) = bclo(:,i)
       bc(:,2) = bchi(:,i)
       call amrex_filccn_RHO(qlo(1:3), qhi(1:3), q(:,:,:,i), qlo(1:3), qhi(1:3), 1, &
            domlo, domhi, dx, xlo, bc, time); 
    end do
  end subroutine amrex_filcc_n_RHO

#if (AMREX_SPACEDIM == 3)

  subroutine amrex_filcc_1_RHO(q,qlo1,qlo2,qlo3,qhi1,qhi2,qhi3,domlo,domhi,dx,xlo,bc,time)
    integer, intent(in) :: qlo1,qlo2,qlo3,qhi1,qhi2,qhi3,domlo(amrex_spacedim),domhi(amrex_spacedim)
    real(amrex_real), intent(in) :: dx(amrex_spacedim), xlo(amrex_spacedim)
    integer, intent(in) :: bc(amrex_spacedim, 2)
    real(amrex_real), intent(inout) :: q(qlo1:qhi1,qlo2:qhi2,qlo3:qhi3)
    integer :: q_lo(3), q_hi(3)
    double precision, intent(in) :: time
    
    q_lo = [qlo1,qlo2,qlo3]
    q_hi = [qhi1,qhi2,qhi3]
    call amrex_filccn_RHO(q_lo, q_hi, q, q_lo, q_hi, 1, domlo, domhi, dx, xlo, bc,time);
  end subroutine amrex_filcc_1_RHO

#elif (AMREX_SPACEDIM == 2)

  subroutine amrex_filcc_1_RHO(q,qlo1,qlo2,qhi1,qhi2,domlo,domhi,dx,xlo,bc,time)
    integer, intent(in) :: qlo1,qlo2,qhi1,qhi2,domlo(amrex_spacedim),domhi(amrex_spacedim)
    real(amrex_real), intent(in) :: dx(amrex_spacedim), xlo(amrex_spacedim)
    integer, intent(in) :: bc(amrex_spacedim, 2)
    real(amrex_real), intent(inout) :: q(qlo1:qhi1,qlo2:qhi2)
    integer :: q_lo(3), q_hi(3)
    double precision, intent(in) :: time 
    q_lo = [qlo1,qlo2,0]
    q_hi = [qhi1,qhi2,0]
    call amrex_filccn_RHO(q_lo, q_hi, q, q_lo, q_hi, 1, domlo, domhi, dx, xlo, bc, time);
  end subroutine amrex_filcc_1_RHO

#else

  subroutine amrex_filcc_1_RHO(q,qlo1,qhi1,domlo,domhi,dx,xlo,bc,time)
    integer, intent(in) :: qlo1,qhi1,domlo(amrex_spacedim),domhi(amrex_spacedim)
    real(amrex_real), intent(in) :: dx(amrex_spacedim), xlo(amrex_spacedim)
    integer, intent(in) :: bc(amrex_spacedim, 2)
    real(amrex_real), intent(inout) :: q(qlo1:qhi1)
    integer :: q_lo(3), q_hi(3)
    double precision, intent(in) :: time
    q_lo = [qlo1,0,0]
    q_hi = [qhi1,0,0]
    call amrex_filccn_RHO(q_lo, q_hi, q, q_lo, q_hi, 1, domlo, domhi, dx, xlo, bc,time);
  end subroutine amrex_filcc_1_RHO

#endif

  subroutine amrex_fab_filcc_RHO (q, qlo, qhi, nq, domlo, domhi, dx, xlo, bc, time) &
       bind(c, name='amrex_fab_filcc_RHO')

    implicit none

    integer, intent(in) :: qlo(3), qhi(3), nq
    integer, dimension(amrex_spacedim), intent(in) :: domlo, domhi
    real(amrex_real), intent(in) :: dx(amrex_spacedim), xlo(amrex_spacedim)
    integer, intent(in) :: bc(amrex_spacedim,2,nq)
    real(amrex_real), intent(inout) :: q(qlo(1):qhi(1),qlo(2):qhi(2),qlo(3):qhi(3),nq)
    double precision, intent(in) :: time 

    integer :: lo(3), hi(3)

    lo = qlo
    hi = qhi

    call amrex_filccn_RHO(lo, hi, q, qlo, qhi, nq, domlo, domhi, dx, xlo, bc,time)

  end subroutine amrex_fab_filcc_RHO

#ifndef AMREX_XSDK
  subroutine filccn_RHO(lo, hi, q, q_lo, q_hi, ncomp, domlo, domhi, dx, xlo, bc,time)
    implicit none
    integer,          intent(in   ) :: lo(3), hi(3)
    integer,          intent(in   ) :: q_lo(3), q_hi(3)
    integer,          intent(in   ) :: ncomp
    integer,          intent(in   ) :: domlo(amrex_spacedim), domhi(amrex_spacedim)
    real(amrex_real), intent(in   ) :: xlo(amrex_spacedim), dx(amrex_spacedim)
    real(amrex_real), intent(inout) :: q(q_lo(1):q_hi(1),q_lo(2):q_hi(2),q_lo(3):q_hi(3),ncomp)
    integer,          intent(in   ) :: bc(amrex_spacedim,2,ncomp)
    double precision, intent(in) :: time
    
    call amrex_filccn_RHO(lo, hi, q, q_lo, q_hi, ncomp, domlo, domhi, dx, xlo, bc,time)
  end subroutine filccn_RHO
#endif

 !! main FILCCN FUNCTIONS 
  
  
  subroutine amrex_filccn_RHO(lo, hi, q, q_lo, q_hi, ncomp, domlo, domhi, dx, xlo, bc, time)

    implicit none

    integer,          intent(in   ) :: lo(3), hi(3)
    integer,          intent(in   ) :: q_lo(3), q_hi(3)
    integer,          intent(in   ) :: ncomp
    integer,          intent(in   ) :: domlo(amrex_spacedim), domhi(amrex_spacedim)
    real(amrex_real), intent(in   ) :: xlo(amrex_spacedim), dx(amrex_spacedim)
    real(amrex_real), intent(inout) :: q(q_lo(1):q_hi(1),q_lo(2):q_hi(2),q_lo(3):q_hi(3),ncomp)
    integer,          intent(in   ) :: bc(amrex_spacedim,2,ncomp)
    double precision, intent(in   ) :: time 
    
    double precision :: qread, x, y, dxx, dyy, qwall  
    
    integer :: is, ie, ilo, ihi, imin, imax
#if AMREX_SPACEDIM >= 2
    integer :: js, je, jlo, jhi, jmin, jmax
#endif
#if AMREX_SPACEDIM == 3
    integer :: ks, ke, klo, khi, kmin, kmax
#endif
    integer :: i, j, k, n

    is = max(q_lo(1), domlo(1))
    ie = min(q_hi(1), domhi(1))
    ilo = domlo(1)
    ihi = domhi(1)

#if AMREX_SPACEDIM >= 2
    js = max(q_lo(2), domlo(2))
    je = min(q_hi(2), domhi(2))
    jlo = domlo(2)
    jhi = domhi(2)
#endif

#if AMREX_SPACEDIM == 3
    ks = max(q_lo(3), domlo(3))
    ke = min(q_hi(3), domhi(3))
    klo = domlo(3)
    khi = domhi(3)
#endif

	dxx = dx(1)
    dyy = dx(2) 
        
    do n = 1, ncomp

       if (lo(1) < ilo) then
          imin = lo(1)
          imax = ilo-1
          !!! left boundary 
          if (bc(1,1,n) .eq. amrex_bc_ext_dir) then             
             
             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   y = xlo(2) + (j - lo(2) + 0.5)*dyy ;
                   !PRINT*, "y = ", y, "ylo", xlo(2), "j = ", j
                   do i = imin, imax
					  x = xlo(1) + (i - lo(1) + 0.5)*dxx ;
                      call amrex_ext_dir_RHO(qread,1,x,y,time,dxx,dyy,BIG_NUM) 
                      !PRINT*, "x = ", x , "y = ", y, " Density = ", qread 
                      q(i,j,k,n) = qread 
                   end do
                end do
             end do
            

          else if (bc(1,1,n) .eq. amrex_bc_foextrap) then
             
             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = q(ilo,j,k,n)
                   end do
                end do
             end do
             
          else if (bc(1,1,n) .eq. amrex_bc_hoextrap) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax

                      if (i < ilo - 1) then
                         q(i,j,k,n) = q(ilo,j,k,n)
                      else if (i == ilo - 1) then
                         if (ilo+2 <= ie) then
                            q(i,j,k,n) = eighth * (15*q(ilo,j,k,n) - 10*q(ilo+1,j,k,n) + 3*q(ilo+2,j,k,n))
                         else
                            q(i,j,k,n) = half * (3*q(ilo,j,k,n) - q(ilo+1,j,k,n))
                         end if
                      end if

                   end do
                end do
             end do

          else if (bc(1,1,n) .eq. amrex_bc_hoextrapcc) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = 2*q(ilo,j,k,n) - q(ilo+1,j,k,n)
                   end do
                end do
             end do   

          else if (bc(1,1,n) .eq. amrex_bc_reflect_even) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = q(ilo+(ilo-i)-1,j,k,n)
                   end do
                end do
             end do

          else if (bc(1,1,n) .eq. amrex_bc_reflect_odd) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = -q(ilo+(ilo-i)-1,j,k,n)
                   end do
                end do
             end do
             
          end if

       end if
		
	   !! right boundary 
       if (hi(1) > ihi) then
          imin = ihi+1
          imax = hi(1)

          if (bc(1,2,n) .eq. amrex_bc_ext_dir) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      ! do nothing  
                   end do
                end do
             end do

          else if (bc(1,2,n) .eq. amrex_bc_foextrap) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = q(ihi,j,k,n)
                   end do
                end do
             end do
             
          else if (bc(1,2,n) .eq. amrex_bc_hoextrap) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax

                      if (i > ihi + 1) then
                         q(i,j,k,n) = q(ihi,j,k,n)
                      else if (i == ihi + 1) then
                         if (ihi-2 >= is) then
                            q(i,j,k,n) = eighth * (15*q(ihi,j,k,n) - 10*q(ihi-1,j,k,n) + 3*q(ihi-2,j,k,n))
                         else
                            q(i,j,k,n) = half * (3*q(ihi,j,k,n) - q(ihi-1,j,k,n))
                         end if
                      end if

                   end do
                end do
             end do

          else if (bc(1,2,n) .eq. amrex_bc_hoextrapcc) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = 2*q(ihi,j,k,n) - q(ihi-1,j,k,n)
                   end do
                end do
             end do

          else if (bc(1,2,n) .eq. amrex_bc_reflect_even) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = q(ihi-(i-ihi)+1,j,k,n)
                   end do
                end do
             end do
             
          else if (bc(1,2,n) .eq. amrex_bc_reflect_odd) then

             do k = lo(3), hi(3)
                do j = lo(2), hi(2)
                   do i = imin, imax
                      q(i,j,k,n) = -q(ihi-(i-ihi)+1,j,k,n)
                   end do
                end do
             end do
             
          end if

       end if

#if AMREX_SPACEDIM >= 2
	
	   !! bottom boundary 
       if (lo(2) < jlo) then
          jmin = lo(2)
          jmax = jlo-1

          if (bc(2,1,n) .eq. amrex_bc_ext_dir) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
				   y = xlo(2) + (j - lo(2) + 0.5)*dyy ;
                   do i = lo(1), hi(1)
                      
                      x = xlo(1) + (i - lo(1) + 0.5)*dxx ;
                                      
                      !reflect even 
				      qwall = q(i,jlo+(jlo-j)-1,k,n)
				      
				      !qwall = q(i,jlo,k,n)                   
                      call amrex_ext_dir_RHO(qread,4,x,y,time,dxx,dyy,qwall)                   
					  q(i,j,k,n) = qread 
					  !PRINT*, "x = ", x , "y = ", y, " Density = ", qread 
                   end do
                end do
             end do

          else if (bc(2,1,n) .eq. amrex_bc_foextrap) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = q(i,jlo,k,n)
                   end do
                end do
             end do
             
          else if (bc(2,1,n) .eq. amrex_bc_hoextrap) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)

                      if (j < jlo - 1) then
                         q(i,j,k,n) = q(i,jlo,k,n)
                      else if (j == jlo - 1) then
                         if (jlo+2 <= je) then
                            q(i,j,k,n) = eighth * (15*q(i,jlo,k,n) - 10*q(i,jlo+1,k,n) + 3*q(i,jlo+2,k,n))
                         else
                            q(i,j,k,n) = half * (3*q(i,jlo,k,n) - q(i,jlo+1,k,n))
                         end if
                      end if

                   end do
                end do
             end do

          else if (bc(2,1,n) .eq. amrex_bc_hoextrapcc) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = 2*q(i,jlo,k,n) - q(i,jlo+1,k,n)
                   end do
                end do
             end do

          else if (bc(2,1,n) .eq. amrex_bc_reflect_even) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = q(i,jlo+(jlo-j)-1,k,n)
                   end do
                end do
             end do

          else if (bc(2,1,n) .eq. amrex_bc_reflect_odd) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = -q(i,jlo+(jlo-j)-1,k,n)
                   end do
                end do
             end do
             
          end if

       end if
		
	   !! upper boundary 
       if (hi(2) > jhi) then
          jmin = jhi+1
          jmax = hi(2)

          if (bc(2,2,n) .eq. amrex_bc_ext_dir) then

              do k = lo(3), hi(3)
                do j = jmin, jmax
                    y = xlo(2) + (j - lo(2) + 0.5)*dyy ;
                   do i = lo(1), hi(1)
					  x = xlo(1) + (i - lo(1) + 0.5)*dxx ;
                      call amrex_ext_dir_RHO(qread,2,x,y,time,dxx,dyy,BIG_NUM)              
                      q(i,j,k,n) = qread 
                   end do
                end do
             end do

          else if (bc(2,2,n) .eq. amrex_bc_foextrap) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = q(i,jhi,k,n)
                   end do
                end do
             end do
             
          else if (bc(2,2,n) .eq. amrex_bc_hoextrap) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)

                      if (j > jhi + 1) then
                         q(i,j,k,n) = q(i,jhi,k,n)
                      else if (j == jhi + 1) then
                         if (jhi-2 >= js) then
                            q(i,j,k,n) = eighth * (15*q(i,jhi,k,n) - 10*q(i,jhi-1,k,n) + 3*q(i,jhi-2,k,n))
                         else
                            q(i,j,k,n) = half * (3*q(i,jhi,k,n) - q(i,jhi-1,k,n))
                         end if
                      end if
                      
                   end do
                end do
             end do

          else if (bc(2,2,n) .eq. amrex_bc_hoextrapcc) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = 2*q(i,jhi,k,n) - q(i,jhi-1,k,n)                      
                   end do
                end do
             end do

          else if (bc(2,2,n) .eq. amrex_bc_reflect_even) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = q(i,jhi-(j-jhi)+1,k,n)
                   end do
                end do
             end do
             
          else if (bc(2,2,n) .eq. amrex_bc_reflect_odd) then

             do k = lo(3), hi(3)
                do j = jmin, jmax
                   do i = lo(1), hi(1)
                      q(i,j,k,n) = -q(i,jhi-(j-jhi)+1,k,n)
                   end do
                end do
             end do
             
          end if

       end if
#endif

#if AMREX_SPACEDIM >= 2
       ! Now take care of the higher contributions

       !
       ! First correct the i-j edges and all corners
       !

       if (bc(1,1,n) .eq. amrex_bc_hoextrap .and. bc(2,1,n) .eq. amrex_bc_hoextrap) then

          if (lo(1) < ilo .and. lo(2) < jlo) then
             imin = lo(1)
             imax = min(hi(1),ilo-1)
             jmin = lo(2)
             jmax = min(hi(2),jlo-1)

             i = ilo-1
             j = jlo-1

             if (i.ge.imin .and. i.le.imax .and. j.ge.jmin .and. j.le.jmax) then

                do k = lo(3), hi(3)
                      
                   if (jlo+2 <= je) then
                      q(i,j,k,n) = half * eighth * (15*q(ilo-1,jlo,k,n) - 10*q(ilo-1,jlo+1,k,n) + 3*q(ilo-1,jlo+2,k,n))
                   else
                      q(i,j,k,n) = half * half * (3*q(ilo-1,jlo,k,n) - q(ilo-1,jlo+1,k,n))
                   end if
                   
                   if (ilo+2 <= ie) then
                      q(i,j,k,n) = q(ilo-1,jlo-1,k,n) + &
                           half * eighth * (15*q(ilo,jlo-1,k,n) - 10*q(ilo+1,jlo-1,k,n) + 3*q(ilo+2,jlo-1,k,n))
                   else
                      q(i,j,k,n) = q(ilo-1,jlo-1,k,n) + half * half * (3*q(ilo,jlo-1,k,n) - q(ilo+1,jlo-1,k,n))
                   end if                   
                end do
             end if
          end if
       end if

       !
       ! ****************************************************************************
       !

       if (bc(1,1,n) .eq. amrex_bc_hoextrap .and. bc(2,2,n) .eq. amrex_bc_hoextrap) then

          if (lo(1) < ilo .and. hi(2) > jhi) then
             imin = lo(1)
             imax = min(hi(1),ilo-1)
             jmin = max(lo(2),jhi+1)
             jmax = hi(2)

             i = ilo-1
             j = jhi+1

             if (i.ge.imin .and. i.le.imax .and. j.ge.jmin .and. j.le.jmax) then

                do k = lo(3), hi(3)

                   if (jhi-2 >= js) then
                      q(i,j,k,n) = half * eighth * (15*q(ilo-1,jhi,k,n) - 10*q(ilo-1,jhi-1,k,n) + 3*q(ilo-1,jhi-2,k,n))
                   else
                      q(i,j,k,n) = half * half * (3*q(ilo-1,jhi,k,n) - q(ilo-1,jhi-1,k,n))
                   end if
                   
                   if (ilo+2 <= ie) then
                      q(i,j,k,n) = q(ilo-1,jhi+1,k,n) + &
                           half * eighth * (15*q(ilo,jhi+1,k,n) - 10*q(ilo+1,jhi+1,k,n) + 3*q(ilo+2,jhi+1,k,n))
                   else
                      q(i,j,k,n) = q(ilo-1,jhi+1,k,n) + half * half * (3*q(ilo,jhi+1,k,n) - q(ilo+1,jhi+1,k,n))
                   end if
                end do
             end if
          end if
       end if

       !
       ! ****************************************************************************
       !

       if (bc(1,2,n) .eq. amrex_bc_hoextrap .and. bc(2,1,n) .eq. amrex_bc_hoextrap) then

          if (hi(1) > ihi .and. lo(2) < jlo) then
             imin = max(lo(1),ihi+1)
             imax = hi(1)
             jmin = lo(2)
             jmax = min(hi(2),jlo-1)

             i = ihi+1
             j = jlo-1

             if (i.ge.imin .and. i.le.imax .and. j.ge.jmin .and. j.le.jmax) then

                do k = lo(3), hi(3)

                   if (jlo+2 <= je) then
                      q(i,j,k,n) = half * eighth * (15*q(ihi+1,jlo,k,n) - 10*q(ihi+1,jlo+1,k,n) + 3*q(ihi+1,jlo+2,k,n))
                   else
                      q(i,j,k,n) = half * half * (3*q(ihi+1,jlo,k,n) - q(ihi+1,jlo+1,k,n))
                   end if
                   
                   if (ihi-2 >= is) then
                      q(i,j,k,n) = q(ihi+1,jlo-1,k,n) + &
                           half * eighth * (15*q(ihi,jlo-1,k,n) - 10*q(ihi-1,jlo-1,k,n) + 3*q(ihi-2,jlo-1,k,n))
                   else
                      q(i,j,k,n) = q(ihi+1,jlo-1,k,n) + half * half * (3*q(ihi,jlo-1,k,n) - q(ihi-1,jlo-1,k,n))
                   end if
                end do
             end if
          end if
       end if

       !
       ! ****************************************************************************
       !

       if (bc(1,2,n) .eq. amrex_bc_hoextrap .and. bc(2,2,n) .eq. amrex_bc_hoextrap) then

          if (hi(1) > ihi .and. hi(2) > jhi) then
             imin = max(lo(1),ihi+1)
             imax = hi(1)
             jmin = max(lo(2),jhi+1)
             jmax = hi(2)

             i = ihi+1
             j = jhi+1

             if (i.ge.imin .and. i.le.imax .and. j.ge.jmin .and. j.le.jmax) then

                do k = lo(3), hi(3)
                   
                   if (jhi-2 >= js) then
                      q(i,j,k,n) = half * eighth * (15*q(ihi+1,jhi,k,n) - 10*q(ihi+1,jhi-1,k,n) + 3*q(ihi+1,jhi-2,k,n))
                   else
                      q(i,j,k,n) = half * half * (3*q(ihi+1,jhi,k,n) - q(ihi+1,jhi-1,k,n))
                   end if
                   
                   if (ihi-2 >= is) then
                      q(i,j,k,n) = q(ihi+1,jhi+1,k,n) + &
                           half * eighth * (15*q(ihi,jhi+1,k,n) - 10*q(ihi-1,jhi+1,k,n) + 3*q(ihi-2,jhi+1,k,n))
                   else
                      q(i,j,k,n) = q(ihi+1,jhi+1,k,n) + half * half * (3*q(ihi,jhi+1,k,n) - q(ihi-1,jhi+1,k,n))
                   end if                   
                end do
             end if
          end if
       end if
#endif
    end do

  end subroutine amrex_filccn_RHO
  

! HERE ARE MY FUNCTIONS TO SET THE BOUNDARY CONDITIONS !
!                                                      !
!                                                      !
! The implementation is specific for the double Mach   !
! reflection test problem by Woodward & Colella        !
!                                                      !
!----------------------------------------------------- !

  subroutine amrex_ext_dir_RHO(qr, bnd_identif, x, y, time, dx, dy, Qw )
  
  implicit none

    integer,          intent(in)    :: bnd_identif
    double precision, intent(in)    :: x
    double precision, intent(in)    :: y
    double precision, intent(in)    :: time, dx, dy, Qw
    double precision, intent(inout) :: qr
        
    double precision rho_DMR ; 
            
    select case (bnd_identif)
	
	case (1)
		call IntegrateState_RHO(x, y, time, dx, dy, BIG_NUM, rho_DMR, 1)
	case (2)
		call IntegrateState_RHO(x, y, time, dx, dy, BIG_NUM, rho_DMR, 2)
	case (3)
		print*, "Should never enter here as right boundary is trans"
    case (4)
		call IntegrateState_RHO(x, y, time, dx, dy, Qw, rho_DMR, 2) ! was 2 before 31 December modification
      !PRINT*, "time= ", time, " x = ", x , " y = ", y, " Density = ", rho_DMR  
	end select 
			
	qr = rho_DMR
  
  end subroutine amrex_ext_dir_RHO
  
  subroutine IntegrateState_RHO(xc, yc, time, dx, dy, Qwall, RHO, PREPOST)
  
  implicit none

	integer,          intent(in)    :: PREPOST
    double precision, intent(in)    :: xc
    double precision, intent(in)    :: yc
    double precision, intent(in)    :: time, dx, dy, Qwall
	double precision, intent(inout) :: RHO
	
	double precision :: x, y, RHOCall
	double precision :: COORD_X(3), COORD_Y(3)
	double precision :: WEIGHT(3)
	
	integer :: l, ll
	
	COORD_X = (/dx/2.D0*(1.D0-dsqrt(3.D0/5.D0)),dx/2.D0, & 
	        &   dx/2.D0*(1.D0 + dsqrt(3.D0/5.D0))/)
	COORD_Y = (/dy/2.D0*(1.D0-dsqrt(3.D0/5.D0)),dy/2.D0, &
	        &   dy/2.D0*(1.D0 + dsqrt(3.D0/5.D0))/)
	WEIGHT = (/0.5D0*5.D0/9.D0, 0.5D0*8.D0/9.D0, 0.5D0*5.D0/9.D0/) 
	
	RHO = 0.D0 
	
	do l = 1, 3
		
		do ll = 1, 3	
			
			x = xc - dx/2.D0 + COORD_X(ll)
			y = yc - dy/2.D0 + COORD_Y(l)
			
			if( x .GE. x_ramp .AND. Qwall .NE. BIG_NUM) then 
				RHOCall = Qwall
		    else
				call DoubleMachReflectionfunc_RHO(xc,yc,time,RHOCall,PREPOST)	
			end if
					
			RHO = RHO + WEIGHT(l)*WEIGHT(ll)*RHOCall 			
			
		end do
		
	end do	 
  
  end subroutine IntegrateState_RHO
  
  
  subroutine DoubleMachReflectionfunc_RHO(x, y, time, RHO, PRE_POST)
  
  implicit none

    double precision, intent(in)    :: x
    double precision, intent(in)    :: y
    double precision, intent(in)    :: time
    integer,          intent(in)    :: PRE_POST
    double precision, intent(inout) :: RHO  
   
    double precision :: PI, ALPH, ys, xs
    double precision :: RHOPRE, RHOPOST
	
	PI = 4.D0*DATAN(1.D0)    
    ALPH = PI/3.D0   
    !ys = -10.D0*time/DSIN(ALPH) + DTAN(ALPH)*(x - x_ramp) 
	xs = 10*time/DSIN( ALPH ) + y/DTAN(ALPH) + x_ramp 
	
	RHOPRE  = 1.4D0 !(/1.4D0, 0.D0, 0.D0, 1.D0/) 
	RHOPOST = 8.D0  !(/8.D0, 4.125*DSQRT(3.D0), -4.125D0, 116.5D0/)   
    
    !RHOPRE  = 1.0D0 !(/1.0D0, 1.5D0*sqrt(1.4D0), 0.D0, 1.D0/) 
	!RHOPOST = 1.0D0
	
    if( PRE_POST .EQ. 0) then 
		RHO = RHOPRE    
    else if( PRE_POST .EQ. 1 ) then 
		RHO = RHOPOST
    else    
		!if( y .GT. ys ) then 
		if( x .LT. xs ) then
			RHO = RHOPOST		
		else		
			RHO = RHOPRE			
		end if		
	end if
   
  end subroutine DoubleMachReflectionfunc_RHO
  
  

! END OF MY FUNCTIONS TO SET THE BOUNDARY CONDITIONS  !
!                                                     !
!                                                     !
!                                                     !
!---------------------------------------------------- !
  
#endif










































!----------------------------------------------------------------------!
! hoextraptocc

  subroutine amrex_hoextraptocc_RHO (q, qlo, qhi, domlo, domhi, dx, xlo) &
       bind(c,name='amrex_hoextraptocc_RHO')
    integer, intent(in) :: qlo(3), qhi(3), domlo(*), domhi(*)
    real(amrex_real), intent(inout) :: q(qlo(1):qhi(1),qlo(2):qhi(2),qlo(3):qhi(3))
    real(amrex_real), intent(in) :: dx(*), xlo(*)

#if (AMREX_SPACEDIM == 3)
    call amrex_hoextraptocc_3d_RHO(q,qlo(1),qlo(2),qlo(3),qhi(1),qhi(2),qhi(3),domlo,domhi,dx,xlo)
#elif (AMREX_SPACEDIM == 2)
    call amrex_hoextraptocc_2d_RHO(q,qlo(1),qlo(2),qhi(1),qhi(2),domlo,domhi,dx,xlo)
#endif
  end subroutine amrex_hoextraptocc_RHO


#if (AMREX_SPACEDIM == 3)
subroutine amrex_hoextraptocc_3d_RHO(q,q_l1,q_l2,q_l3,q_h1,q_h2,q_h3,domlo,domhi,dx,xlo)

  use amrex_fort_module, only: rt => amrex_real
  use amrex_constants_module

  implicit none

  integer,  intent(in   ) :: q_l1, q_l2, q_l3, q_h1, q_h2, q_h3
  integer,  intent(in   ) :: domlo(3), domhi(3)
  real(rt), intent(in   ) :: xlo(3), dx(3)
  real(rt), intent(inout) :: q(q_l1:q_h1,q_l2:q_h2,q_l3:q_h3)

  integer :: nlft, nrgt, nbot, ntop, nup, ndwn
  integer :: ilo, ihi, jlo, jhi, klo, khi
  integer :: is,  ie,  js,  je,  ks,  ke
  integer :: i, j, k

  is = max(q_l1,domlo(1))
  ie = min(q_h1,domhi(1))
  js = max(q_l2,domlo(2))
  je = min(q_h2,domhi(2))
  ks = max(q_l3,domlo(3))
  ke = min(q_h3,domhi(3))

  nlft = max(0,domlo(1)-q_l1)
  nrgt = max(0,q_h1-domhi(1))
  nbot = max(0,domlo(2)-q_l2)
  ntop = max(0,q_h2-domhi(2))
  ndwn = max(0,domlo(3)-q_l3)
  nup  = max(0,q_h3-domhi(3))
  !
  !     First fill sides.
  !
  if (nlft .gt. 0) then
     ilo = domlo(1)

     do i = 2, nlft
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ilo-i,j,k) = q(ilo,j,k)
           end do
        end do
     end do
     if (ilo+2 .le. ie) then
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ilo-1,j,k) = 3*q(ilo,j,k) - 3*q(ilo+1,j,k) + &
                   q(ilo+2,j,k)
           end do
        end do
     else  
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ilo-1,j,k) = 2*q(ilo,j,k) - q(ilo+1,j,k)
           end do
        end do
     end if
  end if

  if (nrgt .gt. 0) then
     ihi = domhi(1)

     do i = 2, nrgt
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ihi+i,j,k) = q(ihi,j,k)
           end do
        end do
     end do
     if (ihi-2 .ge. is) then
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ihi+1,j,k) = 3*q(ihi,j,k) - 3*q(ihi-1,j,k) + &
                   q(ihi-2,j,k)
           end do
        end do
     else
        do k = q_l3,q_h3
           do j = q_l2,q_h2
              q(ihi+1,j,k) = 2*q(ihi,j,k) - q(ihi-1,j,k)
           end do
        end do
     end if
  end if

  if (nbot .gt. 0) then
     jlo = domlo(2)

     do j = 2, nbot
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jlo-j,k) = q(i,jlo,k)
           end do
        end do
     end do
     if (jlo+2 .le. je) then
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jlo-1,k) = 3*q(i,jlo,k) - 3*q(i,jlo+1,k) + &
                   q(i,jlo+2,k)
           end do
        end do
     else
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jlo-1,k) = 2*q(i,jlo,k) - q(i,jlo+1,k)
           end do
        end do
     end if
  end if

  if (ntop .gt. 0) then
     jhi = domhi(2)

     do j = 2, ntop
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jhi+j,k) = q(i,jhi,k)
           end do
        end do
     end do
     if (jhi-2 .ge. js) then
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jhi+1,k) = 3*q(i,jhi,k) - 3*q(i,jhi-1,k) + &
                   q(i,jhi-2,k)
           end do
        end do
     else
        do k = q_l3,q_h3
           do i = q_l1,q_h1
              q(i,jhi+1,k) = 2*q(i,jhi,k) - q(i,jhi-1,k)
           end do
        end do
     end if
  end if

  if (ndwn .gt. 0) then
     klo = domlo(3)

     do k = 2, ndwn
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,klo-k) = q(i,j,klo)
           end do
        end do
     end do
     if (klo+2 .le. ke) then
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,klo-1) = 3*q(i,j,klo) - 3*q(i,j,klo+1) + &
                   q(i,j,klo+2)
           end do
        end do
     else
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,klo-1) = 2*q(i,j,klo) - q(i,j,klo+1)
           end do
        end do
     end if
  end if

  if (nup .gt. 0) then
     khi = domhi(3)

     do k = 2, nup
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,khi+k) = q(i,j,khi)
           end do
        end do
     end do
     if (khi-2 .ge. ks) then
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,khi+1) = 3*q(i,j,khi) - 3*q(i,j,khi-1) + &
                   q(i,j,khi-2)
           end do
        end do
     else
        do j = q_l2,q_h2
           do i = q_l1,q_h1
              q(i,j,khi+1) = 2*q(i,j,khi) - q(i,j,khi-1)
           end do
        end do
     end if
  end if
  !
  !    First correct the i-j edges and all corners
  !
  if ((nlft .gt. 0) .and. (nbot .gt. 0)) then
     if (jlo+2 .le. je) then
        do k = q_l3,q_h3
           q(ilo-1,jlo-1,k) = half * &
                (3*q(ilo-1,jlo,k) - 3*q(ilo-1,jlo+1,k) + &
                q(ilo-1,jlo+2,k))
        end do
     else
        do k = q_l3,q_h3
           q(ilo-1,jlo-1,k) = half * &
                (2*q(ilo-1,jlo,k) - q(ilo-1,jlo+1,k))
        end do
     end if

     if (ilo+2 .le. ie) then
        do k = q_l3,q_h3
           q(ilo-1,jlo-1,k) = q(ilo-1,jlo-1,k) + half * &
                (3*q(ilo,jlo-1,k) - 3*q(ilo+1,jlo-1,k) + &
                q(ilo+2,jlo-1,k))
        end do
     else
        do k = q_l3,q_h3
           q(ilo-1,jlo-1,k) = q(ilo-1,jlo-1,k) + half * &
                (2*q(ilo,jlo-1,k) - q(ilo+1,jlo-1,k))
        end do
     end if

     if (ndwn .gt. 0) then
        if (klo+2 .le. ke) then
           q(ilo-1,jlo-1,klo-1) = &
                (3*q(ilo-1,jlo-1,klo) - 3*q(ilo-1,jlo-1,klo+1) + &
                q(ilo-1,jlo-1,klo+2))
        else
           q(ilo-1,jlo-1,klo-1) = &
                (2*q(ilo-1,jlo-1,klo) - q(ilo-1,jlo-1,klo+1))
        end if
     end if

     if (nup .gt. 0) then
        if (khi-2 .ge. ks) then
           q(ilo-1,jlo-1,khi+1) = &
                (3*q(ilo-1,jlo-1,khi) - 3*q(ilo-1,jlo-1,khi-1) + &
                q(ilo-1,jlo-1,khi-2))
        else
           q(ilo-1,jlo-1,khi+1) = &
                (2*q(ilo-1,jlo-1,khi) - q(ilo-1,jlo-1,khi-1))
        end if
     end if

  end if
  !
  ! ****************************************************************************
  !
  if ((nlft .gt. 0) .and. (ntop .gt. 0)) then
     if (jhi-2 .ge. js) then 
        do k = q_l3,q_h3
           q(ilo-1,jhi+1,k) = half * &
                (3*q(ilo-1,jhi,k) - 3*q(ilo-1,jhi-1,k) + &
                q(ilo-1,jhi-2,k))
        end do
     else
        do k = q_l3,q_h3
           q(ilo-1,jhi+1,k) = half * &
                (2*q(ilo-1,jhi,k) - q(ilo-1,jhi-1,k))
        end do
     end if

     if (ilo+2 .le. ie) then 
        do k = q_l3,q_h3
           q(ilo-1,jhi+1,k) = q(ilo-1,jhi+1,k) + half * &
                (3*q(ilo,jhi+1,k) - 3*q(ilo+1,jhi+1,k) + &
                q(ilo+2,jhi+1,k))
        end do
     else
        do k = q_l3,q_h3
           q(ilo-1,jhi+1,k) = q(ilo-1,jhi+1,k) + half * &
                (2*q(ilo,jhi+1,k) - q(ilo+1,jhi+1,k))
        end do
     end if

     if (ndwn .gt. 0) then
        if (klo+2 .le. ke) then
           q(ilo-1,jhi+1,klo-1) = &
                (3*q(ilo-1,jhi+1,klo) - 3*q(ilo-1,jhi+1,klo+1) + &
                q(ilo-1,jhi+1,klo+2))
        else
           q(ilo-1,jhi+1,klo-1) = &
                (2*q(ilo-1,jhi+1,klo) - q(ilo-1,jhi+1,klo+1))
        end if
     end if

     if (nup .gt. 0) then
        if (khi-2 .ge. ks) then
           q(ilo-1,jhi+1,khi+1) = &
                (3*q(ilo-1,jhi+1,khi) - 3*q(ilo-1,jhi+1,khi-1) + &
                q(ilo-1,jhi+1,khi-2))
        else
           q(ilo-1,jhi+1,khi+1) = &
                (2*q(ilo-1,jhi+1,khi) - q(ilo-1,jhi+1,khi-1))
        end if
     end if

  end if
  !
  ! ****************************************************************************
  !
  if ((nrgt .gt. 0) .and. (nbot .gt. 0)) then
     if (jlo+2 .le. je) then 
        do k = q_l3,q_h3
           q(ihi+1,jlo-1,k) = half * &
                (3*q(ihi+1,jlo,k) - 3*q(ihi+1,jlo+1,k) + &
                q(ihi+1,jlo+2,k))
        end do
     else
        do k = q_l3,q_h3
           q(ihi+1,jlo-1,k) = half * &
                (2*q(ihi+1,jlo,k) - q(ihi+1,jlo+1,k))
        end do
     end if

     if (ihi-2 .ge. is) then 
        do k = q_l3,q_h3
           q(ihi+1,jlo-1,k) = q(ihi+1,jlo-1,k) + half * &
                (3*q(ihi,jlo-1,k) - 3*q(ihi-1,jlo-1,k) + &
                q(ihi-2,jlo-1,k))
        end do
     else
        do k = q_l3,q_h3
           q(ihi+1,jlo-1,k) = q(ihi+1,jlo-1,k) + half * &
                (2*q(ihi,jlo-1,k) - q(ihi-1,jlo-1,k))
        end do
     end if

     if (ndwn .gt. 0) then
        if (klo+2 .le. ke) then
           q(ihi+1,jlo-1,klo-1) = &
                (3*q(ihi+1,jlo-1,klo) - 3*q(ihi+1,jlo-1,klo+1) + &
                q(ihi+1,jlo-1,klo+2))
        else
           q(ihi+1,jlo-1,klo-1) = &
                (2*q(ihi+1,jlo-1,klo) - q(ihi+1,jlo-1,klo+1))
        end if
     end if

     if (nup .gt. 0) then
        if (khi-2 .ge. ks) then
           q(ihi+1,jlo-1,khi+1) = &
                (3*q(ihi+1,jlo-1,khi) - 3*q(ihi+1,jlo-1,khi-1) + &
                q(ihi+1,jlo-1,khi-2))
        else
           q(ihi+1,jlo-1,khi+1) = &
                (2*q(ihi+1,jlo-1,khi) - q(ihi+1,jlo-1,khi-1))
        end if
     end if

  end if
  !
  ! ****************************************************************************
  !
  if ((nrgt .gt. 0) .and. (ntop .gt. 0)) then
     if (jhi-2 .ge. js) then
        do k = q_l3,q_h3
           q(ihi+1,jhi+1,k) = half * &
                (3*q(ihi+1,jhi,k) - 3*q(ihi+1,jhi-1,k) + &
                q(ihi+1,jhi-2,k))
        end do
     else
        do k = q_l3,q_h3
           q(ihi+1,jhi+1,k) = half * &
                (2*q(ihi+1,jhi,k) - q(ihi+1,jhi-1,k))
        end do
     end if

     if (ihi-2 .ge. is) then
        do k = q_l3,q_h3
           q(ihi+1,jhi+1,k) = q(ihi+1,jhi+1,k) + half * &
                (3*q(ihi,jhi+1,k) - 3*q(ihi-1,jhi+1,k) + &
                q(ihi-2,jhi+1,k))
        end do
     else
        do k = q_l3,q_h3
           q(ihi+1,jhi+1,k) = q(ihi+1,jhi+1,k) + half * &
                (2*q(ihi,jhi+1,k) - q(ihi-1,jhi+1,k))
        end do
     end if

     if (ndwn .gt. 0) then
        if (klo+2 .le. ke) then
           q(ihi+1,jhi+1,klo-1) = &
                (3*q(ihi+1,jhi+1,klo) - 3*q(ihi+1,jhi+1,klo+1) + &
                q(ihi+1,jhi+1,klo+2))
        else
           q(ihi+1,jhi+1,klo-1) = &
                (2*q(ihi+1,jhi+1,klo) - q(ihi+1,jhi+1,klo+1))
        end if
     end if

     if (nup .gt. 0) then
        if (khi-2 .ge. ks) then
           q(ihi+1,jhi+1,khi+1) = &
                (3*q(ihi+1,jhi+1,khi) - 3*q(ihi+1,jhi+1,khi-1) + &
                q(ihi+1,jhi+1,khi-2))
        else
           q(ihi+1,jhi+1,khi+1) = &
                (2*q(ihi+1,jhi+1,khi) - q(ihi+1,jhi+1,khi-1))
        end if
     end if

  end if
  !
  !    Next correct the i-k edges
  !
  if ((nlft .gt. 0) .and. (ndwn .gt. 0)) then
     if (klo+2 .le. ke) then
        do j = q_l2,q_h2
           q(ilo-1,j,klo-1) = half * &
                (3*q(ilo-1,j,klo) - 3*q(ilo-1,j,klo+1) + &
                q(ilo-1,j,klo+2))
        end do
     else
        do j = q_l2,q_h2
           q(ilo-1,j,klo-1) = half * &
                (2*q(ilo-1,j,klo) - q(ilo-1,j,klo+1))
        end do
     end if

     if (ilo+2 .le. ie) then
        do j = q_l2,q_h2
           q(ilo-1,j,klo-1) = q(ilo-1,j,klo-1) + half * &
                (3*q(ilo,j,klo-1) - 3*q(ilo+1,j,klo-1) + &
                q(ilo+2,j,klo-1))
        end do
     else
        do j = q_l2,q_h2
           q(ilo-1,j,klo-1) = q(ilo-1,j,klo-1) + half * &
                (2*q(ilo,j,klo-1) - q(ilo+1,j,klo-1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((nlft .gt. 0) .and. (nup .gt. 0)) then
     if (khi-2 .ge. ks) then
        do j = q_l2,q_h2
           q(ilo-1,j,khi+1) = half * &
                (3*q(ilo-1,j,khi) - 3*q(ilo-1,j,khi-1) + &
                q(ilo-1,j,khi-2))
        end do
     else
        do j = q_l2,q_h2
           q(ilo-1,j,khi+1) = half * &
                (2*q(ilo-1,j,khi) - q(ilo-1,j,khi-1))
        end do
     end if

     if (ilo+2 .le. ie) then
        do j = q_l2,q_h2
           q(ilo-1,j,khi+1) = q(ilo-1,j,khi+1) + half * &
                (3*q(ilo,j,khi+1) - 3*q(ilo+1,j,khi+1) + &
                q(ilo+2,j,khi+1))
        end do
     else
        do j = q_l2,q_h2
           q(ilo-1,j,khi+1) = q(ilo-1,j,khi+1) + half * &
                (2*q(ilo,j,khi+1) - q(ilo+1,j,khi+1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((nrgt .gt. 0) .and. (ndwn .gt. 0)) then
     if (klo+2 .le. ke) then
        do j = q_l2,q_h2
           q(ihi+1,j,klo-1) = half * &
                (3*q(ihi+1,j,klo) - 3*q(ihi+1,j,klo+1) + &
                q(ihi+1,j,klo+2))
        end do
     else
        do j = q_l2,q_h2
           q(ihi+1,j,klo-1) = half * &
                (2*q(ihi+1,j,klo) - q(ihi+1,j,klo+1))
        end do
     end if

     if (ihi-2 .ge. is) then
        do j = q_l2,q_h2
           q(ihi+1,j,klo-1) = q(ihi+1,j,klo-1) + half * &
                (3*q(ihi,j,klo-1) - 3*q(ihi-1,j,klo-1) + &
                q(ihi-2,j,klo-1))
        end do
     else
        do j = q_l2,q_h2
           q(ihi+1,j,klo-1) = q(ihi+1,j,klo-1) + half * &
                (2*q(ihi,j,klo-1) - q(ihi-1,j,klo-1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((nrgt .gt. 0) .and. (nup .gt. 0)) then
     if (khi-2 .ge. ks) then
        do j = q_l2,q_h2
           q(ihi+1,j,khi+1) = half * &
                (3*q(ihi+1,j,khi) - 3*q(ihi+1,j,khi-1) + &
                q(ihi+1,j,khi-2))
        end do
     else
        do j = q_l2,q_h2
           q(ihi+1,j,khi+1) = half * &
                (2*q(ihi+1,j,khi) - q(ihi+1,j,khi-1))
        end do
     end if
     if (ihi-2 .ge. is) then
        do j = q_l2,q_h2
           q(ihi+1,j,khi+1) = q(ihi+1,j,khi+1) + half * &
                (3*q(ihi,j,khi+1) - 3*q(ihi-1,j,khi+1) + &
                q(ihi-2,j,khi+1))
        end do
     else
        do j = q_l2,q_h2
           q(ihi+1,j,khi+1) = q(ihi+1,j,khi+1) + half * &
                (2*q(ihi,j,khi+1) - q(ihi-1,j,khi+1))
        end do
     end if
  end if
  !
  !    Next correct the j-k edges
  !
  if ((nbot .gt. 0) .and. (ndwn .gt. 0)) then
     if (klo+2 .le. ke) then
        do i = q_l1,q_h1
           q(i,jlo-1,klo-1) = half * &
                (3*q(i,jlo-1,klo) - 3*q(i,jlo-1,klo+1) + &
                q(i,jlo-1,klo+2))
        end do
     else
        do i = q_l1,q_h1
           q(i,jlo-1,klo-1) = half * &
                (2*q(i,jlo-1,klo) - q(i,jlo-1,klo+1))
        end do
     end if
     if (jlo+2 .le. je) then
        do i = q_l1,q_h1
           q(i,jlo-1,klo-1) = q(i,jlo-1,klo-1) + half * &
                (3*q(i,jlo,klo-1) - 3*q(i,jlo+1,klo-1) + &
                q(i,jlo+2,klo-1))
        end do
     else
        do i = q_l1,q_h1
           q(i,jlo-1,klo-1) = q(i,jlo-1,klo-1) + half * &
                (2*q(i,jlo,klo-1) - q(i,jlo+1,klo-1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((nbot .gt. 0) .and. (nup .gt. 0)) then
     if (khi-2 .ge. ks) then
        do i = q_l1,q_h1
           q(i,jlo-1,khi+1) = half * &
                (3*q(i,jlo-1,khi) - 3*q(i,jlo-1,khi-1) + &
                q(i,jlo-1,khi-2))
        end do
     else
        do i = q_l1,q_h1
           q(i,jlo-1,khi+1) = half * &
                (2*q(i,jlo-1,khi) - q(i,jlo-1,khi-1))
        end do
     end if

     if (jlo+2 .le. je) then
        do i = q_l1,q_h1
           q(i,jlo-1,khi+1) = q(i,jlo-1,khi+1) + half * &
                (3*q(i,jlo,khi+1) - 3*q(i,jlo+1,khi+1) + &
                q(i,jlo+2,khi+1))
        end do
     else
        do i = q_l1,q_h1
           q(i,jlo-1,khi+1) = q(i,jlo-1,khi+1) + half * &
                (2*q(i,jlo,khi+1) - q(i,jlo+1,khi+1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((ntop .gt. 0) .and. (ndwn .gt. 0)) then
     if (klo+2 .le. ke) then
        do i = q_l1,q_h1
           q(i,jhi+1,klo-1) = half * &
                (3*q(i,jhi+1,klo) - 3*q(i,jhi+1,klo+1) + &
                q(i,jhi+1,klo+2))
        end do
     else
        do i = q_l1,q_h1
           q(i,jhi+1,klo-1) = half * &
                (2*q(i,jhi+1,klo) - q(i,jhi+1,klo+1))
        end do
     end if
     if (jhi-2 .ge. js) then
        do i = q_l1,q_h1
           q(i,jhi+1,klo-1) = q(i,jhi+1,klo-1) + half * &
                (3*q(i,jhi,klo-1) - 3*q(i,jhi-1,klo-1) + &
                q(i,jhi-2,klo-1))
        end do
     else
        do i = q_l1,q_h1
           q(i,jhi+1,klo-1) = q(i,jhi+1,klo-1) + half * &
                (2*q(i,jhi,klo-1) - q(i,jhi-1,klo-1))
        end do
     end if
  end if
  !
  ! ****************************************************************************
  !
  if ((ntop .gt. 0) .and. (nup .gt. 0)) then
     if (khi-2 .ge. ks) then
        do i = q_l1,q_h1
           q(i,jhi+1,khi+1) = half * &
                (3*q(i,jhi+1,khi) - 3*q(i,jhi+1,khi-1) + &
                q(i,jhi+1,khi-2))
        end do
     else
        do i = q_l1,q_h1
           q(i,jhi+1,khi+1) = half * &
                (2*q(i,jhi+1,khi) - q(i,jhi+1,khi-1))
        end do
     end if
     if (jhi-2 .ge. js) then
        do i = q_l1,q_h1
           q(i,jhi+1,khi+1) = q(i,jhi+1,khi+1) + half * &
                (3*q(i,jhi,khi+1) - 3*q(i,jhi-1,khi+1) + &
                q(i,jhi-2,khi+1))
        end do
     else
        do i = q_l1,q_h1
           q(i,jhi+1,khi+1) = q(i,jhi+1,khi+1) + half * &
                (2*q(i,jhi,khi+1) - q(i,jhi-1,khi+1))
        end do
     end if
  end if

end subroutine amrex_hoextraptocc_3d_RHO
#endif

#if (AMREX_SPACEDIM == 2)
subroutine amrex_hoextraptocc_2d_RHO(q,q_l1,q_l2,q_h1,q_h2,domlo,domhi,dx,xlo)

  use amrex_fort_module
  use amrex_constants_module

  implicit none

  integer    q_l1, q_l2, q_h1, q_h2
  integer    domlo(2), domhi(2)
  real(amrex_real)     xlo(2), dx(2)
  real(amrex_real)     q(q_l1:q_h1,q_l2:q_h2)

  integer    nlft, nrgt, nbot, ntop
  integer    ilo, ihi, jlo, jhi
  integer    i, j
  integer    is, ie, js, je

  nlft = max(0,domlo(1)-q_l1)
  nrgt = max(0,q_h1-domhi(1))
  nbot = max(0,domlo(2)-q_l2)
  ntop = max(0,q_h2-domhi(2))

  is = max(q_l1,domlo(1))
  ie = min(q_h1,domhi(1))
  js = max(q_l2,domlo(2))
  je = min(q_h2,domhi(2))

  !
  !     Set these to invalid values, they shouldn't be used if not reset
  !
  ilo = -10
  jlo = -10
  ihi = 100000000
  jhi = 100000000

  !
  !     First fill sides.
  !
  if (nlft .gt. 0) then
     ilo = domlo(1)
     do i = 2, nlft
        do j = q_l2, q_h2
           q(ilo-i,j) = q(ilo,j) 
        end do
     end do
     if (ilo+2 .le. ie) then 
        do j = q_l2, q_h2
           q(ilo-1,j) = 3*q(ilo,j) - 3*q(ilo+1,j) + q(ilo+2,j)
        end do
     else 
        do j = q_l2, q_h2
           q(ilo-1,j) = 2*q(ilo,j) - q(ilo+1,j)
        end do
     end if
  end if

  if (nrgt .gt. 0) then
     ihi = domhi(1)
     do i = 2, nrgt
        do j = q_l2, q_h2
           q(ihi+i,j) = q(ihi,j)
        end do
     end do
     if (ihi-2 .ge. is) then
        do j = q_l2, q_h2
           q(ihi+1,j) = 3*q(ihi,j) - 3*q(ihi-1,j) + q(ihi-2,j)
        end do
     else
        do j = q_l2, q_h2
           q(ihi+1,j) = 2*q(ihi,j) - q(ihi-1,j)
        end do
     end if
  end if

  if (nbot .gt. 0) then
     jlo = domlo(2)
     do j = 2, nbot
        do i = q_l1, q_h1
           q(i,jlo-j) = q(i,jlo)
        end do
     end do
     if (jlo+2 .le. je) then
        do i = q_l1, q_h1
           q(i,jlo-1) = 3*q(i,jlo) - 3*q(i,jlo+1) + q(i,jlo+2)
        end do
     else
        do i = q_l1, q_h1
           q(i,jlo-1) = 2*q(i,jlo) - q(i,jlo+1)
        end do
     end if
  end if

  if (ntop .gt. 0) then
     jhi = domhi(2)
     do j = 2, ntop
        do i = q_l1, q_h1
           q(i,jhi+j) = q(i,jhi)
        end do
     end do
     if (jhi-2 .ge. js) then
        do i = q_l1, q_h1
           q(i,jhi+1) = 3*q(i,jhi) - 3*q(i,jhi-1) + q(i,jhi-2)
        end do
     else
        do i = q_l1, q_h1
           q(i,jhi+1) = 2*q(i,jhi) - q(i,jhi-1)
        end do
     end if
  end if

  if ((nlft .gt. 0) .and. (nbot .gt. 0)) then
     if (jlo+2 .le. je) then
        q(ilo-1,jlo-1) = half * &
             (3*q(ilo-1,jlo) - 3*q(ilo-1,jlo+1) + q(ilo-1,jlo+2))
     else
        q(ilo-1,jlo-1) = half * (2*q(ilo-1,jlo) - q(ilo-1,jlo+1))
     end if

     if (ilo+2 .le. ie) then 
        q(ilo-1,jlo-1) =  q(ilo-1,jlo-1) + half * &
             (3*q(ilo,jlo-1) - 3*q(ilo+1,jlo-1) + q(ilo+2,jlo-1)) 
     else
        q(ilo-1,jlo-1) =  q(ilo-1,jlo-1) + half * &
             (2*q(ilo,jlo-1) - q(ilo+1,jlo-1))
     end if
  end if

  if ((nlft .gt. 0) .and. (ntop .gt. 0)) then 
     if (jhi-2 .ge. js) then 
        q(ilo-1,jhi+1) = half * &
             (3*q(ilo-1,jhi) - 3*q(ilo-1,jhi-1) + q(ilo-1,jhi-2))
     else
        q(ilo-1,jhi+1) = half * (2*q(ilo-1,jhi) - q(ilo-1,jhi-1))
     end if

     if (ilo+2 .le. ie) then 
        q(ilo-1,jhi+1) = q(ilo-1,jhi+1) + half * &
             (3*q(ilo,jhi+1) - 3*q(ilo+1,jhi+1) + q(ilo+2,jhi+1))
     else
        q(ilo-1,jhi+1) = q(ilo-1,jhi+1) + half * &
             (2*q(ilo,jhi+1) - q(ilo+1,jhi+1))
     end if
  end if

  if ((nrgt .gt. 0) .and. (nbot .gt. 0)) then 
     if (jlo+2 .le. je) then 
        q(ihi+1,jlo-1) = half * &
             (3*q(ihi+1,jlo) - 3*q(ihi+1,jlo+1) + q(ihi+1,jlo+2))
     else
        q(ihi+1,jlo-1) = half * (2*q(ihi+1,jlo) - q(ihi+1,jlo+1))
     end if

     if (ihi-2 .ge. is) then 
        q(ihi+1,jlo-1) = q(ihi+1,jlo-1) + half * &
             (3*q(ihi,jlo-1) - 3*q(ihi-1,jlo-1) + q(ihi-2,jlo-1))
     else
        q(ihi+1,jlo-1) = q(ihi+1,jlo-1) + half * &
             (2*q(ihi,jlo-1) - q(ihi-1,jlo-1))
     end if
  end if

  if ((nrgt .gt. 0) .and. (ntop .gt. 0)) then 
     if (jhi-2 .ge. js) then 
        q(ihi+1,jhi+1) = half * &
             (3*q(ihi+1,jhi) - 3*q(ihi+1,jhi-1) + q(ihi+1,jhi-2))
     else
        q(ihi+1,jhi+1) = half * (2*q(ihi+1,jhi) - q(ihi+1,jhi-1))
     end if

     if (ihi-2 .ge. is) then 
        q(ihi+1,jhi+1) = q(ihi+1,jhi+1) + half * &
             (3*q(ihi,jhi+1) - 3*q(ihi-1,jhi+1) + q(ihi-2,jhi+1))
     else
        q(ihi+1,jhi+1) = q(ihi+1,jhi+1) + half * &
             (2*q(ihi,jhi+1) - q(ihi-1,jhi+1))
     end if
  end if

end subroutine amrex_hoextraptocc_2d_RHO
#endif

end module amrex_filcc_RHO_module
