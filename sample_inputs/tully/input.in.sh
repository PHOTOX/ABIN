! Tully's two-state simple avoided crossing with fewest-switches surface hopping.
! Run from a fresh copy of this directory with abin on your PATH.
! abin -i input.in.sh -x mini.xyz -v velocities.xyz

&general
 pot='_tully_', mdtype='sh',
 dime=1, nwalk=1, xyz_units='bohr',
 irandom=123, dt=1.0, nstep=1300, nwrite=10, nwritex=10,
/

&thermostat
 therm='none', scaleveloc=0,
/

&system
 massnames='X', masses=1.097159819300143, ! 2000 electron masses in unified atomic mass units
/

&sh
 nstate=2, istate_init=1, substep=20,
 couplings='analytic', velocity_rescaling='nac',
 decoh_alpha=0.0,
/
