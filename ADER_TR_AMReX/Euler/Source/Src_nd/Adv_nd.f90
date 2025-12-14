  subroutine phifillrho(phi,phi_lo,phi_hi,domlo,domhi,delta,xlo,time,bc) &
       bind(C, name="phifillrho")

    use amrex_fort_module, only : bl_spacedim, amrex_real
    use amrex_filcc_RHO_module, only : amrex_filccn_RHO

    implicit none

    integer      :: phi_lo(3),phi_hi(3)
    integer      :: bc(bl_spacedim,2)
    integer      :: domlo(3), domhi(3)
    integer      :: ns
    real(amrex_real) :: delta(3), xlo(3), time
    real(amrex_real) :: phi(phi_lo(1):phi_hi(1),phi_lo(2):phi_hi(2),phi_lo(3):phi_hi(3))
    
    call amrex_filccn_RHO(phi_lo, phi_hi, phi, phi_lo, phi_hi, 1, domlo, domhi, delta, xlo, bc, time )
  end subroutine phifillrho
  
  ! ------------------------------------------------------------------ !
  
  subroutine phifillmx(phi,phi_lo,phi_hi,domlo,domhi,delta,xlo,time,bc) &
       bind(C, name="phifillmx")

    use amrex_fort_module, only : bl_spacedim, amrex_real
    use amrex_filcc_MX_module, only : amrex_filccn_MX

    implicit none

    integer      :: phi_lo(3),phi_hi(3)
    integer      :: bc(bl_spacedim,2)
    integer      :: domlo(3), domhi(3)
    integer      :: ns
    real(amrex_real) :: delta(3), xlo(3), time
    real(amrex_real) :: phi(phi_lo(1):phi_hi(1),phi_lo(2):phi_hi(2),phi_lo(3):phi_hi(3))

    call amrex_filccn_MX(phi_lo, phi_hi, phi, phi_lo, phi_hi, 1, domlo, domhi, delta, xlo, bc, time)
  end subroutine phifillmx
  
  ! ------------------------------------------------------------------ !
  
  subroutine phifillmy(phi,phi_lo,phi_hi,domlo,domhi,delta,xlo,time,bc) &
       bind(C, name="phifillmy")

    use amrex_fort_module, only : bl_spacedim, amrex_real
    use amrex_filcc_MY_module, only : amrex_filccn_MY

    implicit none

    integer      :: phi_lo(3),phi_hi(3)
    integer      :: bc(bl_spacedim,2)
    integer      :: domlo(3), domhi(3)
    integer      :: ns
    real(amrex_real) :: delta(3), xlo(3), time
    real(amrex_real) :: phi(phi_lo(1):phi_hi(1),phi_lo(2):phi_hi(2),phi_lo(3):phi_hi(3))

    call amrex_filccn_MY(phi_lo, phi_hi, phi, phi_lo, phi_hi, 1, domlo, domhi, delta, xlo, bc, time)
  end subroutine phifillmy
  
  ! ------------------------------------------------------------------ !
  
  subroutine phifillE(phi,phi_lo,phi_hi,domlo,domhi,delta,xlo,time,bc) &
       bind(C, name="phifillE")

    use amrex_fort_module, only : bl_spacedim, amrex_real
    use amrex_filcc_E_module, only : amrex_filccn_E

    implicit none

    integer      :: phi_lo(3),phi_hi(3)
    integer      :: bc(bl_spacedim,2)
    integer      :: domlo(3), domhi(3)
    integer      :: ns
    real(amrex_real) :: delta(3), xlo(3), time
    real(amrex_real) :: phi(phi_lo(1):phi_hi(1),phi_lo(2):phi_hi(2),phi_lo(3):phi_hi(3))

    call amrex_filccn_E(phi_lo, phi_hi, phi, phi_lo, phi_hi, 1, domlo, domhi, delta, xlo, bc, time)
  end subroutine phifillE
  
  ! ------------------------------------------------------------------ !
  
 
  
  
  
  
