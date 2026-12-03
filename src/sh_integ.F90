! Electronic wavefunction propagation, hopping probabilities and restart I/O for surface hopping.
module mod_sh_integ
   use mod_integ, only: electronic_wavefunction
   use mod_const, only: DP
   use mod_error, only: fatal_error
   implicit none
   private
   public :: sh_set_initialwf, sh_set_energy_shift
   public :: sh_select_integrator, sh_integrate_wf
   public :: sh_decoherence_correction, check_popsum, sh_TFS_transmat

   ! Restart functionality
   public :: sh_write_phase_bin, sh_read_phase_bin
   public :: sh_write_wf, sh_read_wf, sh_debug_wf
   public :: get_elpop

   ! Input parameters
   public :: correct_decoherence
   ! NOTE: To exactly replicate older data, switch this to .false.
   ! See the comment in subroutine sh_decoherence_correction() for explanation.
   logical :: correct_decoherence = .true.

   public :: nstate, phase, popsumthr

   integer :: nstate = 1, phase = 0
   real(DP) :: popsumthr = 0.001_DP
   type(electronic_wavefunction) :: wf

contains

   subroutine sh_set_initialwf(initial_state)
      integer, intent(in) :: initial_state

      call wf%set_initialwf(nstate, initial_state)
   end subroutine sh_set_initialwf

   subroutine sh_set_energy_shift(potential_energy)
      real(DP), intent(in) :: potential_energy

      call wf%set_energy_shift(potential_energy)
   end subroutine sh_set_energy_shift

   subroutine sh_select_integrator(integrator)
      character(len=*), intent(in) :: integrator

      call wf%select_integrator(integrator, 'Surface Hopping')
   end subroutine sh_select_integrator

   subroutine sh_integrate_wf(en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
      real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
      real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :)
      real(DP), intent(in) :: dtp

      call wf%integrate_wf(phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
   end subroutine sh_integrate_wf

   real(DP) function get_elpop(state) result(el_pop)
      integer, intent(in) :: state

      el_pop = wf%get_elpop(state)
   end function get_elpop

   real(DP) function check_popsum() result(popsum)
      popsum = wf%check_popsum(popsumthr, __FILE__, __LINE__, &
                              & 'Inaccurate SH integration')
   end function check_popsum

   subroutine sh_write_phase_bin(iunit)
      integer, intent(in) :: iunit

      call wf%write_phase_bin(iunit)
   end subroutine sh_write_phase_bin

   subroutine sh_read_phase_bin(iunit)
      integer, intent(in) :: iunit

      call wf%read_phase_bin(nstate, iunit)
   end subroutine sh_read_phase_bin

   ! Calculates transitions matrix according to the Tully's fewest switches algorithm
   subroutine sh_TFS_transmat(dotproduct_int, dotproduct_newint, ist, pop0, t, dtp)
      ! Interpolated dotproducts between velocities and NA couplings
      real(DP), intent(in), dimension(:, :) :: dotproduct_int, dotproduct_newint
      ! Index of current state
      integer, intent(in) :: ist
      ! Population of the current state
      real(DP), intent(in) :: pop0
      ! Electronic time step
      real(DP), intent(in) :: dtp
      ! OUTPUT: Transition probability matrix
      real(DP), intent(out) :: t(:, :)
      integer :: ist2

      t = 0.00D0

      do ist2 = 1, nstate
         t(ist, ist2) = wf%get_coherence(phase, ist, ist2) * &
                       & (dotproduct_int(ist, ist2) + dotproduct_newint(ist, ist2))
         t(ist, ist2) = t(ist, ist2) * dtp / (pop0 + 1D-20)
      end do

      do ist2 = 1, nstate
         if (t(ist, ist2) > 1.0_DP) then
            call fatal_error(__FILE__, __LINE__, &
               & 'ERROR: Hopping probability greater than 1.')
         end if
         if (t(ist, ist2) < 0.0D0) t(ist, ist2) = 0.0D0
      end do

   end subroutine sh_TFS_transmat

   ! Simple decoherence correction per Grannuci, Persico (2007)
   ! "Critical appraisal of the fewest switches algorithm for surface hopping"
   ! https://doi.org/10.1063/1.2715585
   subroutine sh_decoherence_correction(potential_energies, alpha, kinetic_energy, current_state, dtp)
      real(DP), intent(in) :: potential_energies(:)
      real(DP), intent(in) :: alpha, kinetic_energy, dtp
      integer, intent(in) :: current_state
      integer :: ist1
      real(DP) :: delta_e, tau, scaling_factor, renormalization_factor, sum_norm

      do ist1 = 1, nstate
         if (ist1 == current_state) cycle

         delta_e = abs(potential_energies(ist1) - potential_energies(current_state))
         tau = (1.0D0 + alpha / kinetic_energy) / delta_e
         scaling_factor = dexp(-dtp / tau)

         ! WARNING: The Eq. 17 in the Persico paper is wrong,
         ! the scaling factor should be damping populations, NOT the WF coefficients.
         ! In previous ABIN versions (and in some other SH packages), this was incorrect.
         ! To reproduce older data, the user can set correct_decoherence=.false. in namelist sh.
         if (correct_decoherence) then
            scaling_factor = dsqrt(scaling_factor)
         end if

         wf%cel(ist1) = wf%cel(ist1) * scaling_factor
      end do

      ! Renormalize the current state
      sum_norm = 1.0D0
      do ist1 = 1, nstate
         if (ist1 /= current_state) then
            sum_norm = sum_norm - get_elpop(ist1)
         end if
      end do

      renormalization_factor = sum_norm / (get_elpop(current_state) + 1.0D-7)

      ! Following should never happen as we check for popsumthr later in this subroutine
      if (renormalization_factor < 0.0D0) then
         write (*, *) 'renormalization_factor=', renormalization_factor, ' but should be > 0'
         write (*, *) 'This usually means inaccurate integration of electronic SE.'
         write (*, *) 'Increase number of substeps or use more accurate integrator.'
         call fatal_error(__FILE__, __LINE__, 'Invalid decoherence renormalization.')
      end if

      renormalization_factor = dsqrt(renormalization_factor)

      wf%cel(current_state) = wf%cel(current_state) * renormalization_factor

   end subroutine sh_decoherence_correction

   ! Surface hopping restart files store the real and imaginary parts in two columns.
   subroutine sh_write_wf(outunit)
      integer, intent(in) :: outunit
      integer :: ist1

      do ist1 = 1, nstate
         write (outunit, *) real(wf%cel(ist1), kind=2 * DP), aimag(wf%cel(ist1))
      end do
   end subroutine sh_write_wf

   subroutine sh_read_wf(inunit)
      integer, intent(in) :: inunit
      real(2*DP) :: coefficient_re, coefficient_im
      integer :: ist1

      if (.not. allocated(wf%cel)) allocate (wf%cel(nstate))
      if (.not. allocated(wf%gama)) allocate (wf%gama(nstate, nstate), source=0.0_DP)

      do ist1 = 1, nstate
         read (inunit, *) coefficient_re, coefficient_im
         wf%cel(ist1) = cmplx(coefficient_re, coefficient_im, kind=2 * DP)
      end do
   end subroutine sh_read_wf

   ! This prints detailed debug info about WF during integration
   subroutine sh_debug_wf(ist, stepfs, t)
      use mod_files, only: UBKL, UWFCOEF, UPHASE
      integer, intent(in) :: ist ! current electronic state
      real(DP), intent(in) :: stepfs
      real(DP), intent(in) :: t(:, :)
      integer :: ist1, ist2
      character(len=500) :: formt

      write (formt, '(A7,I3,A7)') '(F15.4,', nstate, 'E20.10)'
      write (UBKL, fmt=formt) stepfs, (t(ist, ist1), ist1=1, nstate)

      write (UWFCOEF, fmt=formt, advance="no") stepfs, real(wf%cel, kind=2 * DP)
      write (formt, '(A1,I3,A7)') '(', nstate, 'E20.10)'
      write (UWFCOEF, fmt=formt, advance="no") aimag(wf%cel)
      write (UWFCOEF, *) ''

      if (phase == 1) then
         write (UPHASE, '(F15.2,E20.10)', advance="no") stepfs, wf%gama(2, 1)
         do ist1 = 3, nstate
            write (formt, '(A1,I3,A7)') '(', ist1 - 1, 'E20.10)'
            write (UPHASE, fmt=formt, advance="no") (wf%gama(ist1, ist2), ist2=1, ist1 - 1)
         end do
         write (UPHASE, *) ''
      end if

   end subroutine sh_debug_wf

end module mod_sh_integ
