! Tully's two-state simple avoided crossing model in atomic units.
! Is there for benchmarking nonadiabatic dynamics methods.
! originall publication https://doi.org/10.1063/1.459170
module mod_potentials_tully
   use mod_const, only: DP
   implicit none
   private
   public :: tully_init, evaluate_tully

   real(DP), parameter :: A = 0.01_DP, B = 1.6_DP, C = 0.005_DP
contains
   subroutine tully_init(natom, nwalk, ipimd, nstate)
      use mod_error, only: fatal_error
      integer, intent(in) :: natom, nwalk, ipimd, nstate

      if (natom /= 1) &
         call fatal_error(__FILE__, __LINE__, &
                          'Tully model requires one particle moving along x.')
      if (nwalk /= 1) &
         call fatal_error(__FILE__, __LINE__, &
                          'Tully model requires one walker.')
      if (ipimd /= 2 .and. ipimd /= 6) &
         call fatal_error(__FILE__, __LINE__, &
                          'Tully model requires SH or Ehrenfest dynamics.')
      if (nstate /= 2) &
         call fatal_error(__FILE__, __LINE__, &
                          'Tully model requires two electronic states.')
   end subroutine tully_init

   subroutine evaluate_tully(x, energies, state_fx, state_fy, state_fz, nacx, nacy, nacz)
      real(DP), intent(in) :: x
      real(DP), intent(out) :: energies(:)
      real(DP), intent(out) :: state_fx(:, :, :), state_fy(:, :, :), state_fz(:, :, :)
      real(DP), intent(out) :: nacx(:, :, :), nacy(:, :, :), nacz(:, :, :)
      real(DP) :: decay, diagonal, coupling, d_diagonal, d_coupling, half_gap, d_half_gap

      ! Diabatic Hamiltonian [[diagonal, coupling], [coupling, -diagonal]].
      decay = exp(-B * abs(x))
      diagonal = sign(A, x) * (1.0_DP - decay)
      coupling = C * exp(-x**2)
      ! Derivative of the first diabatic diagonal element with respect to x (hartree/bohr).
      d_diagonal = A * B * decay
      d_coupling = -2.0_DP * x * coupling

      ! The two energies are symmetric around zero
      half_gap = sqrt(diagonal**2 + coupling**2)
      energies = [-half_gap, half_gap]
      !derivative of the gap is the force
      d_half_gap = (diagonal * d_diagonal + coupling * d_coupling) / half_gap
      state_fx(1, 1, :) = [d_half_gap, -d_half_gap]
      state_fy = 0.0_DP
      state_fz = 0.0_DP

      ! d_12 = <1|d/dx|2>, with a continuous phase and positive d_12 at x = 0.
      nacx = 0.0_DP
      nacy = 0.0_DP
      nacz = 0.0_DP
      ! Projecting the differentiated eigenvalue equation gives d_12 = <1|dH/dx|2> / (E_2 - E_1).
      ! The projected derivative is the numerator divided by half_gap. E_2 - E_1 = 2*half_gap.
      nacx(1, 1, 2) = (coupling * d_diagonal - diagonal * d_coupling) / (2.0_DP * half_gap**2)
      ! Differentiating <1|2> = 0 for real adiabatic states gives d_21 + d_12 = 0.
      nacx(1, 2, 1) = -nacx(1, 1, 2)
   end subroutine evaluate_tully
end module mod_potentials_tully
