#!/usr/bin/env python3
"""Compare five ABIN steps with the analytic short-time Tully I solution."""

import math
from pathlib import Path
import subprocess
import sys
import tempfile


A, B, C = 0.01, 1.6, 0.005
MASS, VELOCITY = 2000.0, 0.0075
DT, STEPS = 0.5, 5
POPULATION_TOL = 2e-7  # Truncation of the analytic series and integration error.
SH_PRINT_TOL = 5e-6  # Half a unit in the last decimal printed in SH pop.dat.


def short_time_solution(time, mode):
    """Return x through order t^3 and the upper-state population through t^4."""
    # At x=0 the force vanishes. The slope along the SH trajectory is the
    # curvature of the half-gap. The Ehrenfest coherence cancels the (A*B)^2/C term.
    force_slope = -2 * C
    if mode == 'sh':
        force_slope += (A * B)**2 / C
    jerk = VELOCITY * force_slope / MASS
    position = VELOCITY * time + jerk * time**3 / 6

    # On the outgoing x>=0 branch let q=V_11/V_12. The Taylor coefficients
    # of q give d_12 and its derivatives using d_12 = (d/dx) atan(q) / 2.
    q1 = A * B / C
    q2 = -B * q1 / 2
    q3 = q1 * (1 + B**2 / 6)
    sigma0 = VELOCITY * q1 / 2
    sigma1 = VELOCITY**2 * q2
    sigma2 = VELOCITY**3 * (3 * q3 - q1**3) + jerk * q1 / 2

    # Expand the electronic equation from c=(1,0) in the gauge E_1=0.
    # With sigma=v*d_12 and gap E_2-E_1, |c_2|^2 through t^4 depends on
    # the initial gap 2*C, sigma0, and the first two time derivatives of sigma.
    quartic = (sigma1**2 / 4 + sigma0 * sigma2 / 3 - sigma0**4 / 3
               - (2 * C * sigma0)**2 / 12)
    population = sigma0**2 * time**2 + sigma0 * sigma1 * time**3 + quartic * time**4
    return position, population


def check_close(actual, expected, tolerance, label):
    if not math.isclose(actual, expected, abs_tol=tolerance, rel_tol=0):
        raise AssertionError(f'{label}. Expected {expected:.12g}, got {actual:.12g}')


def table(path):
    return [[float(value) for value in line.split()] for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith('#')]


def run_case(abin, mode):
    with tempfile.TemporaryDirectory(prefix=f'abin-tully-{mode}-') as name:
        work = Path(name)
        (work / 'input.in').write_text(f'''&general
 pot='_tully_', mdtype='{mode}', xyz_units='bohr', dime=1,
 irandom=123, dt={DT}, nstep={STEPS}, nwrite=1,
/
&thermostat
 therm='none', scaleveloc=0,
/
&system
 massnames='X', masses={MASS / 1822.888484264545:.16g},
/
&eh
 nstate=2, istate_init=1, substep=20,
/
&sh
 nstate=2, istate_init=1, substep=20, nohop=1, decoh_alpha=0.0,
/
''')
        (work / 'mini.xyz').write_text('1\nTully crossing at x=0 bohr\nX 0 0 0\n')
        (work / 'velocities.in').write_text(f'1\nAtomic units\nX {VELOCITY} 0 0\n')
        result = subprocess.run([abin, '-x', 'mini.xyz', '-v', 'velocities.in'], cwd=work,
                                capture_output=True, text=True, timeout=30)
        if result.returncode != 0:
            raise RuntimeError(f'{mode} exited with status {result.returncode}\n'
                               + result.stdout[-3000:] + result.stderr)

        populations = table(work / 'pop.dat')
        energies = table(work / 'PES.dat')
        assert len(populations) == len(energies) == STEPS, mode
        print_tolerance = SH_PRINT_TOL if mode == 'sh' else 0
        for step, (_, _, lower_pop, upper_pop, norm) in enumerate(populations, start=1):
            _, expected_pop = short_time_solution(step * DT, mode)
            for value, expected in zip((lower_pop, upper_pop), (1 - expected_pop, expected_pop)):
                check_close(value, expected, POPULATION_TOL + print_tolerance,
                            f'{mode} population at step {step}')
            check_close(norm, 1, 2e-7, f'{mode} norm at step {step}')

        restart = [line.strip() for line in (work / 'restart.xyz').read_text().splitlines()]
        final_step, final_time = restart[0].split()
        assert int(final_step) == STEPS and float(final_time) == STEPS * DT, mode
        x = float(restart[2].split()[0])
        expected_x, expected_pop = short_time_solution(STEPS * DT, mode)
        check_close(x, expected_x, 5e-8, f'{mode} final position')
        half_gap = math.hypot(-A * math.expm1(-B * x), C * math.exp(-x*x))
        _, lower_energy, upper_energy = energies[-1]
        for actual, expected in zip((lower_energy, upper_energy), (-half_gap, half_gap)):
            check_close(actual, expected, 1e-12, f'{mode} final adiabatic energy')

        # The restart stores both coefficients at higher precision than SH pop.dat.
        header = 'Electronic state for Ehrenfest' if mode == 'ehrenfest' else 'Coefficients for SH'
        start = restart.index(header) + 2
        final_populations = [sum(float(value.replace('D', 'E'))**2 for value in line.split())
                             for line in restart[start:start+2]]
        for actual, expected in zip(final_populations, (1 - expected_pop, expected_pop)):
            check_close(actual, expected, POPULATION_TOL, f'{mode} final population')
        return [row[3] for row in populations], final_populations[1]


def main():
    abin = Path(sys.argv[1]).resolve()
    ehrenfest, ehrenfest_final = run_case(abin, 'ehrenfest')
    sh, sh_final = run_case(abin, 'sh')
    for step, (eh_pop, sh_pop) in enumerate(zip(ehrenfest, sh), start=1):
        check_close(eh_pop, sh_pop, SH_PRINT_TOL + POPULATION_TOL,
                    f'Ehrenfest versus SH population at step {step}')
    check_close(ehrenfest_final, sh_final, POPULATION_TOL, 'Ehrenfest versus SH final population')
    print('Ehrenfest and surface hopping agree with the Tully short-time solution.')


if __name__ == '__main__':
    main()
