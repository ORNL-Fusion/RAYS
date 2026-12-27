 module dispersion_solvers_m
! N.B. Temporary hack (17-16-2026) !!! Use cold dispersion for general

! Contains routines to solve various forms of the plasma dispersion relation for various
! components of the wave refractive index vector, nvec.
!
! N.B. naming conventions for components of n
! nx, ny, nz are components in the lab Cartesian frame
! n1, n2, n3 are components in what might be called the Stix frame
!   n3 = parallel component of nvec parallel to B (AKA n-parallel)
!   n1 = component of nvec perpendicular to B (AKA n-perp). Typically the component
!        to be solved for (e.g. x or radial component)
!   n2 = transverse component of nvec i.e. perpendicular to both B and n1

!
! The particular model to be solved is specified by argument "dispersion_model"
! Presently one model is supported: cold, (warm coming real soon now)
!
! Presently four forms for this model are supported:
! 1) solve_n1_vs_n2_n3
!   n1 = component of nvec perpendicular to B to be solved for (e.g. x or radial component)
!
! 2) solve_nx_vs_ny_nz_by_bz
!   n1 = component of nvec perpendicular to B to be solved for (e.g. x or radial component)
!   n2 = transverse component of nvec i.e. perpendicular to both B and n1
!   n3 = parallel component of kvec (nvec)
!   Allows for magnetic field to have component in y -> transverse) direction.  Still
!   quadratic dispersion relation.
!
!3) solve_n_vs_theta
!   n = scalar refractive index
!   theta = angle between vector refractive index and B
!   This is essentially Appleton_Hartree
!
!4) solve_Booker_n1_vs_n2_n3 -> Booker quartic, electron dynamics only
!   n1 = component of nvec in the distinguished direction solved for,
!        e.g. typically the x direction or the direction of grad(n)
!   n2 = component of nvec in y direction = transverse component of nvec
!        <--> perpendicular to both B and x
!   n3 = component in z direction = x cross y <--> i.e. B direction if B is perpendicular
!        to grad(n).  Or, B lies in the n1-n3 plane
!
! The user also specifies which mode to select (wave_mode).
! Cold plasma presents 4 possibilites -> plus/minus in solution of quadratic, or
! fast/slow meaning smaller/larger magnitude of refractive index.
! For Booker there are 4 roots.  Haven't figured out how to sort them yet
! For warm plasma there will be other modes (e.g. Bernstein).  Haven't figured that out yet.
!
! N.B. The plasma magnetic and species quantities come in through argument 'eq' which
! is a derived type 'eq_point'

! N.B. refractive index convention
!   nperp_sq = square of perpendicular component of nvec = n1**2 +n2**2

! External procedures:
! disp_solve_cold_nxsq_vs_nz in disp_solve_cold_nxsq_vs_nz.f90
! solve_cold_nsq_vs_theta in disp_solve_cold_nsq_vs_theta.f90

!_________________________________________________________________________________________
! Working notes:
!_________________________________________________________________________________________

!_________________________________________________________________________________________
! Module data
!_________________________________________________________________________________________

    use constants_m, only : rkind

    implicit none

!_________________________________________________________________________________________
contains
!_________________________________________________________________________________________

  subroutine solve_n1_vs_n2_n3(eq, dispersion_model, wave_mode, k_sign, n2, n3, n1)

! N.B. n1 output is complex(KIND=rkind).  Calling program must account for that.

    use diagnostics_m, only : message, text_message
    use species_m, only : nspec
    use equilibrium_m, only : eq_point

    implicit none

! Derived type containing equilibrium data for a spatial point in the plasma
    type(eq_point(nspec=nspec)), intent(in) :: eq

!   Name of dispersion model (can be different from that used in ray tracing)
    character(len=20), intent(in) :: dispersion_model

!   fast, slow etc
    character(len=20), intent(in) :: wave_mode

! Use k_sign to change sign of n1 for dispersion relations that give n1 rather than |n|.
    integer, intent(in) :: k_sign

    real(KIND=rkind), intent(in) :: n2 ! n transverse
    real(KIND=rkind), intent(in) :: n3 ! n parallel
    complex(KIND=rkind), intent(out) :: n1

    complex(KIND=rkind) :: nperp_sq(4) !n perp square
    integer :: i_mode  ! plus mode -> 1, minus mode -> 2, fast mode -> 3, slow mode -> 3

   mode: select case (trim(wave_mode))

       case ('plus')
          i_mode = 1

       case ('minus')
          i_mode = 2

       case ('fast')
          i_mode = 3

       case ('slow')
          i_mode = 4

       case default
          write(0,*) 'solve_disp: improper wave_mode = ', trim(wave_mode)
          call text_message('solve_disp: improper wave_mode = ', trim(wave_mode),0)
          stop 1

    end select mode

    dispersion_relation: select case (trim(dispersion_model))

       case ('cold')
          ! Solve for n-perp squared
          call solve_cold_n1sq_vs_n3(eq, n3, nperp_sq)
          n1 = real(k_sign, kind=rkind) * sqrt(nperp_sq(i_mode)-n2**2)
!  write(*,*) 'dispersion_model = ',dispersion_model, 'k_sign = ', k_sign
!  write(*,*) 'wave_mode = ', wave_mode,' n2 = ',n2, ' n3 = ', n3, ' n1 = ', n1

! N.B. Temporary hack (7-16-2026) !!! Use cold dispersion for general
       case ('general')
          ! Solve for n-perp squared
          call solve_cold_n1sq_vs_n3(eq, n3, nperp_sq)
          n1 = real(k_sign, kind=rkind) * sqrt(nperp_sq(i_mode)-n2**2)
!  write(*,*) 'solve_n1_vs_n2_n3: n1 = ', n1, ' n3 = ', n3
       case default
          write(0,*) 'solve_disp: unimplemented dispersion_model =', trim(dispersion_model)
          call text_message('solve_disp: unimplemented dispersion_model ',trim(dispersion_model),0)
          stop 1

    end select dispersion_relation

    return
  end  subroutine solve_n1_vs_n2_n3

!****************************************************************************

  subroutine solve_nx_vs_ny_nz_by_bz(eq, dispersion_model, wave_mode, k_sign, ny, nz, nx)

! Convenience routine that resolves cartesian ny, nz into n2 and n3 (n transverse and n
! parallel) and calls subroutine above.

! N.B. This requires that the magnetic field be in the y-z plane. Otherwise n_parallel
!      has a component along nx, which would make dispersion relation 4th order instead of
!      bi-quadratic

! N.B. nx output is complex(KIND=rkind).  Calling program must account for that.

    use diagnostics_m, only : message, text_message
    use species_m, only : nspec
    use equilibrium_m, only : eq_point

    implicit none

! Derived type containing equilibrium data for a spatial point in the plasma
    type(eq_point(nspec=nspec)), intent(in) :: eq

!   Name of dispersion model (can be different from that used in ray tracing)
    character(len=20), intent(in) :: dispersion_model

!   fast, slow etc
    character(len=20), intent(in) :: wave_mode

    integer, intent(in) :: k_sign
    real(KIND=rkind), intent(in) :: ny, nz
    complex(KIND=rkind), intent(out) :: nx

    real(KIND=rkind) :: n2  ! n transverse
    real(KIND=rkind) :: n3  ! n parallel

    n2 = ny*eq%bunit(3) - nz*eq%bunit(2)
    n3 = ny*eq%bunit(2) + nz*eq%bunit(3)

    dispersion_relation: select case (trim(dispersion_model))

       case ('cold')
          ! Solve for x
          call solve_n1_vs_n2_n3(eq, dispersion_model, wave_mode, k_sign, n2, n3, nx)

       case ('general')
          ! Solve for nx
          call solve_n1_vs_n2_n3(eq, dispersion_model, wave_mode, k_sign, n2, n3, nx)

       case default
          write(0,*) 'solve_disp: unimplemented dispersion_model =', trim(dispersion_model)
          call text_message('solve_disp: unimplemented dispersion_model ',trim(dispersion_model),0)
          stop 1

    end select dispersion_relation

    return
  end  subroutine solve_nx_vs_ny_nz_by_bz
!****************************************************************************

  subroutine solve_n_vs_theta(eq, dispersion_model, wave_mode, theta, n_out)
! Appleton_Hartree-like solver, but includes ions
! N.B. n_out output is complex(KIND=rkind).  Calling program must account for that.
! N.B. k_sign is not applicable here because what is returned is |n|
! wave_mode = plus  -> O-mode
! wave_mode = minus -> X-mode
! wave_mode = fast
! wave_mode = slow


    use diagnostics_m, only : message, text_message
    use constants_m, only : zero
    use species_m, only : nspec
    use equilibrium_m, only : eq_point

    implicit none

! Derived type containing equilibrium data for a spatial point in the plasma
    type(eq_point(nspec=nspec)), intent(in) :: eq

!   Name of dispersion model (can be different from that used in ray tracing)
    character(len=20), intent(in) :: dispersion_model

!   fast, slow etc
    character(len=20), intent(in) :: wave_mode

    real(KIND=rkind), intent(in) :: theta ! Angle between vector n and B
    complex(KIND=rkind), intent(out) :: n_out

    real(KIND=rkind) :: nsq(4) ! N.B. n square, might be negative
    integer :: i_mode  ! plus mode -> 1, minus mode -> 2, fast mode -> 3, slow mode -> 3

   mode: select case (trim(wave_mode))

       case ('plus') ! -> O-mode
          i_mode = 1

       case ('minus') ! -> X-mode
          i_mode = 2

       case ('fast')
          i_mode = 3

       case ('slow')
          i_mode = 4

       case default
          write(0,*) 'solve_disp: improper wave_mode = ', trim(wave_mode)
          call text_message('solve_disp: improper wave_mode = ', trim(wave_mode),0)
          stop 1

    end select mode

    dispersion_relation: select case (trim(dispersion_model))

       case ('cold')
          ! Solve for n squared
          call solve_cold_nsq_vs_theta(eq,theta, nsq)
  write(*,*) 'solve_n_vs_theta: nsq = ', nsq, '  i_mode = ', i_mode
          n_out = sqrt(cmplx(nsq(i_mode), zero, rkind))
  write(*,*) 'solve_n_vs_theta: n_out = ', n_out

       case default
          write(0,*) 'solve_disp: unimplemented dispersion_model =', trim(dispersion_model)
          call text_message('solve_disp: unimplemented dispersion_model ',trim(dispersion_model),0)
          stop 1

    end select dispersion_relation

    return
  end  subroutine solve_n_vs_theta

!********************************************************************

    subroutine deallocate_dispersion_solvers_m
        return ! nothing to deallocate
    end subroutine deallocate_dispersion_solvers_m

end module dispersion_solvers_m
