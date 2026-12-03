! Electronic wavefunction propagation shared by Ehrenfest and surface hopping.
module mod_integ
   use mod_const, only: DP, imaginary_unit
   use mod_error, only: fatal_error
   implicit none
   private
   public :: electronic_wavefunction

   ! this is made so the Eh and SH modules can inherit from this module
   type :: electronic_wavefunction
      complex(DP), allocatable :: cel(:)
      ! Pairwise dynamical phase differences used in phase mode 1.
      real(DP), allocatable :: gama(:, :)
      real(DP) :: eshift = 0.0_DP
      procedure(integrator), pointer :: integrate_wf => null()
   contains
      procedure :: select_integrator
      procedure :: set_initialwf
      procedure :: set_energy_shift
      procedure :: get_elpop
      procedure :: get_coherence
      procedure :: check_popsum
      procedure :: write_phase_bin
      procedure :: read_phase_bin
      procedure :: write_wf
      procedure :: read_wf
   end type electronic_wavefunction

   abstract interface
      subroutine integrator(wf, phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
         import :: DP, electronic_wavefunction
         implicit none
         class(electronic_wavefunction), intent(inout) :: wf
         integer, intent(in) :: phase
         ! Interpolated potential energies and NAC-velocity dot products.
         real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
         real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :)
         real(DP), intent(in) :: dtp
      end subroutine integrator
   end interface

contains

   subroutine select_integrator(wf, method, dynamics)
      class(electronic_wavefunction), intent(inout) :: wf
      character(len=*), intent(in) :: method, dynamics

      select case (method)
      case ('butcher')
         wf%integrate_wf => butcherstep
      case ('rk4')
         wf%integrate_wf => rk4step
      case ('euler')
         wf%integrate_wf => eulerstep
      case default
         call fatal_error(__FILE__, __LINE__, &
            & 'Invalid '//dynamics//' integrator "'//trim(method)//'"')
      end select
   end subroutine select_integrator

   real(DP) function get_elpop(wf, state) result(el_pop)
      class(electronic_wavefunction), intent(in) :: wf
      integer, intent(in) :: state

      el_pop = real(conjg(wf%cel(state)) * wf%cel(state), kind=DP)
   end function get_elpop

   ! Real part of conjg(c_i)*c_j in the adiabatic representation.
   real(DP) function get_coherence(wf, phase, i, j) result(coherence)
      class(electronic_wavefunction), intent(in) :: wf
      integer, intent(in) :: phase, i, j
      complex(DP) :: density_element

      density_element = conjg(wf%cel(i)) * wf%cel(j)
      if (phase == 1) density_element = density_element * exp(imaginary_unit * wf%gama(i, j))
      coherence = real(density_element, kind=DP)
   end function get_coherence

   ! Evaluate the electronic wavefunction increment at an integrator stage.
   subroutine integstep(phase, k, en, y, dotprod, gam, dtp)
      integer, intent(in) :: phase
      complex(DP), intent(out) :: k(:)
      complex(DP), intent(in) :: y(:)
      real(DP), intent(in) :: en(:), dotprod(:, :), gam(:, :), dtp
      integer :: ist1, ist2, nstate

      nstate = size(y)
      ! In phase mode 1, the diagonal energy evolution is factored out.
      k = (0.0_DP, 0.0_DP)
      if (phase == 0) then
         k = -imaginary_unit * en * y
         do ist1 = 1, nstate
            do ist2 = 1, nstate
               if (ist1 /= ist2) k(ist1) = k(ist1) - y(ist2) * dotprod(ist1, ist2)
            end do
         end do
      else if (phase == 1) then
         do ist1 = 1, nstate
            do ist2 = 1, nstate
               if (ist1 /= ist2) then
                  k(ist1) = k(ist1) - y(ist2) * exp(imaginary_unit * gam(ist1, ist2)) * dotprod(ist1, ist2)
               end if
            end do
         end do
      end if

      k = dtp * k
   end subroutine integstep

   ! Integrate the phase (gama) of the electronic wavefunction over one step
   subroutine integ_gama(gama, en_array_int, en_array_newint, dtp)
      real(DP), intent(inout) :: gama(:, :)
      real(DP), intent(in) :: en_array_int(:)
      real(DP), intent(in) :: en_array_newint(:)
      real(DP), intent(in) :: dtp
      real(DP) :: g
      integer :: ist1, ist2

      do ist1 = 1, size(gama, 1)
         do ist2 = 1, size(gama, 2)
            if (ist1 /= ist2) then
               g = (en_array_int(ist1) + en_array_newint(ist1)) / 2
               g = g - (en_array_int(ist2) + en_array_newint(ist2)) / 2

               gama(ist1, ist2) = gama(ist1, ist2) + g * dtp
            end if
         end do
      end do

   end subroutine integ_gama

   subroutine eulerstep(wf, phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: phase
      real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
      real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :), dtp
      complex(DP) :: k1(size(wf%cel))

      call integstep(phase, k1, en_array_int + wf%eshift, wf%cel, dotproduct_int, wf%gama, dtp)
      wf%cel = wf%cel + k1
      call integ_gama(wf%gama, en_array_int, en_array_newint, dtp)
   end subroutine eulerstep

   subroutine rk4step(wf, phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: phase
      real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
      real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :), dtp
      real(DP), dimension(size(wf%cel), size(wf%cel)) :: dotprod2, gam0, gam1, gam2
      real(DP), dimension(size(wf%cel)) :: en0, en1, en2
      complex(DP), dimension(size(wf%cel)) :: k1, k2, k3, k4

      en0 = en_array_int + wf%eshift
      en1 = en_array_newint + wf%eshift
      en2 = (en0 + en1) / 2
      dotprod2 = (dotproduct_int + dotproduct_newint) / 2
      gam0 = wf%gama
      if (phase == 1) call integ_gama(wf%gama, en_array_int, en_array_newint, dtp)
      gam1 = wf%gama
      gam2 = (gam0 + gam1) / 2

      call integstep(phase, k1, en0, wf%cel, dotproduct_int, gam0, dtp)
      call integstep(phase, k2, en2, wf%cel + k1 / 2, dotprod2, gam2, dtp)
      call integstep(phase, k3, en2, wf%cel + k2 / 2, dotprod2, gam2, dtp)
      call integstep(phase, k4, en1, wf%cel + k3, dotproduct_newint, gam1, dtp)
      wf%cel = wf%cel + k1 / 6 + k2 / 3 + k3 / 3 + k4 / 6
   end subroutine rk4step

   subroutine butcherstep(wf, phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: phase
      real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
      real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :), dtp
      real(DP), dimension(size(wf%cel), size(wf%cel)) :: dotprod2, dotprod4, dotprod34
      real(DP), dimension(size(wf%cel), size(wf%cel)) :: gam0, gam1, gam2, gam4, gam34
      real(DP), dimension(size(wf%cel)) :: en0, en1, en2, en4, en34
      complex(DP), dimension(size(wf%cel)) :: k1, k2, k3, k4, k5, k6

      en0 = en_array_int + wf%eshift
      en1 = en_array_newint + wf%eshift
      en2 = (en0 + en1) / 2
      en4 = (en0 + en2) / 2
      en34 = (en2 + en1) / 2
      dotprod2 = (dotproduct_int + dotproduct_newint) / 2
      dotprod4 = (dotproduct_int + dotprod2) / 2
      dotprod34 = (dotprod2 + dotproduct_newint) / 2
      gam0 = wf%gama
      if (phase == 1) call integ_gama(wf%gama, en_array_int, en_array_newint, dtp)
      gam1 = wf%gama
      gam2 = (gam0 + gam1) / 2
      gam4 = (gam0 + gam2) / 2
      gam34 = (gam2 + gam1) / 2

      call integstep(phase, k1, en0, wf%cel, dotproduct_int, gam0, dtp)
      call integstep(phase, k2, en4, wf%cel + k1 / 4, dotprod4, gam4, dtp)
      call integstep(phase, k3, en4, wf%cel + k1 / 8 + k2 / 8, dotprod4, gam4, dtp)
      call integstep(phase, k4, en2, wf%cel - k2 / 2 + k3, dotprod2, gam2, dtp)
      call integstep(phase, k5, en34, wf%cel + 3 * k1 / 16 + 9 * k4 / 16, dotprod34, gam34, dtp)
      call integstep(phase, k6, en1, wf%cel - 3 * k1 / 7 + 2 * k2 / 7 + 12 * k3 / 7 - 12 * k4 / 7 + 8 * k5 / 7, &
                     & dotproduct_newint, gam1, dtp)
      wf%cel = wf%cel + 7 * k1 / 90 + 32 * k3 / 90 + 12 * k4 / 90 + 32 * k5 / 90 + 7 * k6 / 90
   end subroutine butcherstep

   subroutine write_phase_bin(wf, iunit)
      class(electronic_wavefunction), intent(in) :: wf
      integer, intent(in) :: iunit
      integer :: ist1

      do ist1 = 1, size(wf%gama, 1)
         write (iunit) wf%gama(ist1, :)
      end do
   end subroutine write_phase_bin

   subroutine read_phase_bin(wf, nstate, iunit)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: nstate, iunit
      integer :: ist1

      if (.not. allocated(wf%gama)) allocate (wf%gama(nstate, nstate))
      do ist1 = 1, nstate
         read (iunit) wf%gama(ist1, :)
      end do
   end subroutine read_phase_bin

   subroutine set_initialwf(wf, nstate, initial_state)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: nstate, initial_state

      allocate (wf%gama(nstate, nstate), source=0.0_DP)
      allocate (wf%cel(nstate))
      wf%cel = (0.0_DP, 0.0_DP)
      wf%cel(initial_state) = (1.0_DP, 0.0_DP)
   end subroutine set_initialwf

   subroutine set_energy_shift(wf, potential_energy)
      class(electronic_wavefunction), intent(inout) :: wf
      real(DP), intent(in) :: potential_energy

      wf%eshift = -potential_energy
   end subroutine set_energy_shift

   real(DP) function check_popsum(wf, popsumthr, source_file, source_line, error_message) result(popsum)
      use mod_files, only: stderr
      class(electronic_wavefunction), intent(in) :: wf
      real(DP), intent(in) :: popsumthr
      character(len=*), intent(in) :: source_file, error_message
      integer, intent(in) :: source_line
      integer :: ist1

      popsum = 0.0_DP
      do ist1 = 1, size(wf%cel)
         popsum = popsum + wf%get_elpop(ist1)
      end do

      if (abs(popsum - 1.0_DP) > popsumthr) then
         write (stderr, *) 'ERROR: Sum of electronic populations = ', popsum
         write (stderr, *) 'which differs from 1.0 by more than popsumthr = ', popsumthr
         write (stderr, *) 'Increase the number of substeps or use more accurate integrator.'
         call fatal_error(source_file, source_line, error_message)
      end if
   end function check_popsum

   subroutine write_wf(wf, outunit, nstate)
      class(electronic_wavefunction), intent(in) :: wf
      integer, intent(in) :: outunit, nstate
      integer :: ist1

      do ist1 = 1, nstate
         write (outunit, *) real(wf%cel(ist1), kind=DP), aimag(wf%cel(ist1))
      end do
   end subroutine write_wf

   subroutine read_wf(wf, inunit, nstate)
      class(electronic_wavefunction), intent(inout) :: wf
      integer, intent(in) :: inunit, nstate
      integer :: ist1, status
      real(DP) :: coefficient_re, coefficient_im

      if (.not. allocated(wf%cel)) allocate (wf%cel(nstate))
      if (.not. allocated(wf%gama)) allocate (wf%gama(nstate, nstate), source=0.0_DP)
      do ist1 = 1, nstate
         ! Older ifx versions reject complex array element parts in a READ list.
         read (inunit, *, iostat=status) coefficient_re, coefficient_im
         if (status /= 0) call fatal_error(__FILE__, __LINE__, 'Could not read Ehrenfest wavefunction coefficients')
         wf%cel(ist1) = cmplx(coefficient_re, coefficient_im, kind=DP)
      end do
   end subroutine read_wf

end module mod_integ
