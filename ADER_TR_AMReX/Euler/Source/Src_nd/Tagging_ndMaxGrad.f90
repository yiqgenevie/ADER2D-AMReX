
! ::: -----------------------------------------------------------
! ::: This routine will tag high error cells based on the state
! ::: 
! ::: INPUTS/OUTPUTS:
! ::: 
! ::: tag        <=  integer tag array
! ::: tag_lo,hi   => index extent of tag array
! ::: state       => state array
! ::: state_lo,hi => index extent of state array
! ::: set         => integer value to tag cell for refinement
! ::: clear       => integer value to untag cell
! ::: lo,hi       => work region we are allowed to change
! ::: dx          => cell size
! ::: problo      => phys loc of lower left corner of prob domain
! ::: time        => problem evolution time
! ::: level       => refinement level of this array
! ::: -----------------------------------------------------------

subroutine MAXGRAD(state,state_lo,state_hi, &
                   lo,hi,dx,level,grad_max,nVar) bind(C, name="MAXGRAD")

  use tagging_params_module, only :  phigrad, max_phierr_lev, max_phigrad_lev
    
  implicit none
  
  integer          :: lo(3),hi(3),nVar
  integer          :: state_lo(3),state_hi(3)
  double precision :: state(state_lo(1):state_hi(1), &
                            state_lo(2):state_hi(2), &
                            state_lo(3):state_hi(3), &
                            nVar)
  double precision :: dx(3)
  integer          :: level
  
  double precision :: d_rhox, d_rhoy, log_d_rho_mod, grad_max
  integer          :: i, j, k

  
  if (level .lt. max_phigrad_lev) then
    do k = lo(3), hi(3)
		do j = lo(2), hi(2)
		   do i = lo(1), hi(1)		   
			  d_rhox = (state(i+1,j,k,1)-state(i-1,j,k,1))/2.d0/dx(1)		  
			  d_rhoy = (state(i,j+1,k,1)-state(i,j-1,k,1))/2.d0/dx(2)
			  log_d_rho_mod = log(1.0 + dsqrt(d_rhox**2.d0 + &
			                & d_rhoy**2.d0))/state(i,j,k,1) 			  
			  grad_max = MAX( grad_max, log_d_rho_mod ) 		 
			enddo
		 enddo 
	enddo
   endif
  
end subroutine MAXGRAD

