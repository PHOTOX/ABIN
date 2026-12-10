#!/usr/bin/env python3
"""Compare ABIN trajectories with the continuous Tully I equations."""

import math
from pathlib import Path
import subprocess
import sys
import tempfile


A, B, C = 0.01, 1.6, 0.005
MASS, VELOCITY = 2000.0, 0.0075
DT, STEPS = 0.125, 50
REFERENCE_DT = 0.025  # Maximum RK4 step for the independent reference.
POPULATION_TOL = 2e-7  # ABIN integration error.
SH_PRINT_TOL = 5e-6  # Half a unit in the last decimal printed in SH pop.dat.


def diabatic_elements(x):
    """Return the diagonal and off-diagonal elements of the Tully I Hamiltonian."""
    diagonal = math.copysign(-A * math.expm1(-B * abs(x)), x)
    coupling = C * math.exp(-x**2)
    return diagonal, coupling


def reference_trajectory(mode):
    """Integrate the nuclear and diabatic Bloch equations with RK4."""
    def derivative(state):
        x, v, sx, sy, sz = state
        diagonal, coupling = diabatic_elements(x)
        d_diagonal = A * B * math.exp(-B * abs(x))
        d_coupling = -2 * x * coupling
        if mode == 'ehrenfest':
            # The force is -<dH/dx> in the propagated electronic state.
            force = -d_coupling * sx - d_diagonal * sz
        else:
            # With hops disabled, the particle follows the lower eigenvalue.
            force = (diagonal * d_diagonal + coupling * d_coupling) / math.hypot(diagonal, coupling)

        # H = coupling * sigma_x + diagonal * sigma_z. The Bloch vector
        # obeys ds/dt = 2 * (coupling, 0, diagonal) cross s.
        return (v, force / MASS, -2 * diagonal * sy,
                2 * (diagonal * sx - coupling * sz), 2 * coupling * sy)

    # At x=0 the lower eigenstate of H = C * sigma_x has s=(-1, 0, 0).
    state = (0.0, VELOCITY, -1.0, 0.0, 0.0)
    substeps = math.ceil(DT / REFERENCE_DT)
    h = DT / substeps
    for _ in range(STEPS):
        for _ in range(substeps):
            k1 = derivative(state)
            k2 = derivative(tuple(y + h * k / 2 for y, k in zip(state, k1)))
            k3 = derivative(tuple(y + h * k / 2 for y, k in zip(state, k2)))
            k4 = derivative(tuple(y + h * k for y, k in zip(state, k3)))
            state = tuple(y + h * (a + 2 * b + 2 * c + d) / 6
                          for y, a, b, c, d in zip(state, k1, k2, k3, k4))

        x, _, sx, _, sz = state
        diagonal, coupling = diabatic_elements(x)
        # The upper-state projector is (I + H / half_gap) / 2.
        upper_population = (1 + (coupling * sx + diagonal * sz) / math.hypot(diagonal, coupling)) / 2
        yield x, upper_population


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
        reference = list(reference_trajectory(mode))
        for step, (row, (_, expected_pop)) in enumerate(zip(populations, reference), start=1):
            _, _, lower_pop, upper_pop, norm = row
            for value, expected in zip((lower_pop, upper_pop), (1 - expected_pop, expected_pop)):
                check_close(value, expected, POPULATION_TOL + print_tolerance,
                            f'{mode} population at step {step}')
            check_close(norm, 1, 2e-7, f'{mode} norm at step {step}')

        restart = [line.strip() for line in (work / 'restart.xyz').read_text().splitlines()]
        final_step, final_time = restart[0].split()
        assert int(final_step) == STEPS and float(final_time) == STEPS * DT, mode
        x = float(restart[2].split()[0])
        expected_x, expected_pop = reference[-1]
        check_close(x, expected_x, 5e-8, f'{mode} final position')
        half_gap = math.hypot(*diabatic_elements(x))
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


def main():
    abin = Path(sys.argv[1]).resolve()
    for mode in ('ehrenfest', 'sh'):
        run_case(abin, mode)
    print('Ehrenfest and surface hopping match their respective Tully I reference trajectories.')


if __name__ == '__main__':
    main()
