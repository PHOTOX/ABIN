! Electronic wavefunction propagation and restart I/O for Ehrenfest dynamics.
module mod_eh_integ
   use mod_integ, only: electronic_wavefunction
   use mod_const, only: DP
   use mod_error, only: fatal_error
   implicit none
   private
   public :: eh_set_initialwf, eh_set_energy_shift
   public :: eh_select_integrator, eh_integrate_wf
   public :: check_popsum

   ! Restart functionality
   public :: eh_write_phase_bin, eh_read_phase_bin
   public :: eh_write_wf, eh_read_wf
   public :: eh_write_propagator, eh_read_propagator
   public :: get_coherence, get_elpop

   public :: nstate, phase, popsumthr

   integer :: nstate = 1, phase = 0
   real(DP) :: popsumthr = 0.001_DP
   type(electronic_wavefunction) :: wf

contains

   subroutine eh_set_initialwf(initial_state)
      integer, intent(in) :: initial_state

      call wf%set_initialwf(nstate, initial_state)
   end subroutine eh_set_initialwf

   subroutine eh_set_energy_shift(potential_energy)
      real(DP), intent(in) :: potential_energy

      call wf%set_energy_shift(potential_energy)
   end subroutine eh_set_energy_shift

   subroutine eh_select_integrator(integrator)
      character(len=*), intent(in) :: integrator

      call wf%select_integrator(integrator, 'Ehrenfest')
   end subroutine eh_select_integrator

   subroutine eh_integrate_wf(en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
      real(DP), intent(in) :: en_array_int(:), en_array_newint(:)
      real(DP), intent(in) :: dotproduct_int(:, :), dotproduct_newint(:, :)
      real(DP), intent(in) :: dtp

      call wf%integrate_wf(phase, en_array_int, en_array_newint, dotproduct_int, dotproduct_newint, dtp)
   end subroutine eh_integrate_wf

   real(DP) function get_elpop(state) result(el_pop)
      integer, intent(in) :: state

      el_pop = wf%get_elpop(state)
   end function get_elpop

   real(DP) function check_popsum() result(popsum)
      popsum = wf%check_popsum(popsumthr, __FILE__, __LINE__, &
                              & 'Inaccurate Ehrenfest integration led to unphysical populations')
   end function check_popsum

   subroutine eh_write_phase_bin(iunit)
      integer, intent(in) :: iunit

      call wf%write_phase_bin(iunit)
   end subroutine eh_write_phase_bin

   subroutine eh_read_phase_bin(iunit)
      integer, intent(in) :: iunit

      call wf%read_phase_bin(nstate, iunit)
   end subroutine eh_read_phase_bin

   real(DP) function get_coherence(i, j) result(coherence)
      integer, intent(in) :: i, j

      coherence = wf%get_coherence(phase, i, j)
   end function get_coherence

   subroutine eh_write_wf(outunit)
      integer, intent(in) :: outunit
      integer :: ist1

      do ist1 = 1, nstate
         write (outunit, *) wf%cel(ist1)
      end do
   end subroutine eh_write_wf

   subroutine eh_read_wf(inunit)
      integer, intent(in) :: inunit
      integer :: ist1, status

      if (.not. allocated(wf%cel)) allocate (wf%cel(nstate))
      if (.not. allocated(wf%gama)) allocate (wf%gama(nstate, nstate), source=0.0_DP)
      do ist1 = 1, nstate
         read (inunit, *, iostat=status) wf%cel(ist1)
         if (status /= 0) call fatal_error(__FILE__, __LINE__, 'Could not read Ehrenfest wavefunction coefficients')
      end do
   end subroutine eh_read_wf

   subroutine eh_write_propagator(unit)
      integer, intent(in) :: unit

      call eh_write_wf(unit)
      write (unit, '(3ES25.16E3)') wf%eshift, wf%gama
   end subroutine eh_write_propagator

   subroutine eh_read_propagator(unit)
      integer, intent(in) :: unit
      integer :: status

      call eh_read_wf(unit)
      read (unit, *, iostat=status) wf%eshift, wf%gama
      if (status /= 0) call fatal_error(__FILE__, __LINE__, 'Could not read Ehrenfest energy shift and phases from restart.xyz')
   end subroutine eh_read_propagator

end module mod_eh_integ
