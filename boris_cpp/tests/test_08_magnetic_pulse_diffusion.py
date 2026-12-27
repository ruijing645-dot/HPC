import math
import os
import sys
from pathlib import Path

module_dir = os.environ.get("BORIS_MODULE_DIR")
if module_dir is None:
    for parent in (Path.cwd(), *Path.cwd().parents):
        candidate = parent / "build"
        if list(candidate.glob("boris_cpp*.so")):
            module_dir = str(candidate)
            break
sys.path.insert(0, module_dir or "../build")

import boris_cpp as boris


def close_relative(actual, expected, tolerance):
    relative_error = abs(actual - expected) / abs(expected)
    assert relative_error < tolerance, (actual, expected, relative_error)


# A localized periodic Gaussian pulse is decomposed into Fourier modes by diffusion.
cell_count = 32
particles_per_cell = 16
length = 1.0
steps = 100
dt = 2.0e-4
initial_peak = 1.0e-2
pulse_center = 0.5 * length
pulse_width = 0.1 * length
resistivity = 0.2
ion_mass = 1.0e6  # Suppress particle feedback so the field diffusion is easy to isolate.

grid = boris.YeeGrid(
    boris.Vec3(0, 0, 0), boris.Vec3(length, 0, 0), (cell_count, 1, 1)
)
dx = length / cell_count
wave_number = 2.0 * math.pi / length

state = boris.SimulationState()
state.electric = boris.YeeField(grid.size())
state.magnetic = boris.YeeField(grid.size())
initial_by = []
for i in range(cell_count):
    x = (i + 0.5) * dx
    periodic_distance = abs(x - pulse_center)
    periodic_distance = min(periodic_distance, length - periodic_distance)
    initial_by.append(initial_peak * math.exp(-0.5 * (periodic_distance / pulse_width) ** 2))
state.magnetic.y = initial_by
state.particles = [
    boris.Particle(
        boris.Vec3((cell + (particle + 0.5) / particles_per_cell) * dx, 0, 0),
        boris.Vec3(0, 0, 0),
        1.0,
        ion_mass,
    )
    for cell in range(cell_count)
    for particle in range(particles_per_cell)
]

constants = boris.SimulationConstants(0.0, resistivity, 0.0)
result = boris.run_simulation(grid, state, steps, dt, constants)

# Under uniform density N and negligible ion motion, this implementation's
# curl(B)/N + eta*curl(B) terms give D = 1/N + eta. Each Fourier mode decays
# as exp(-D*k^2*t); compare the pulse's fundamental mode with that prediction.
density = particles_per_cell
diffusion_coefficient = 1.0 / density + resistivity
elapsed_time = steps * dt
mode_shape = [
    math.cos(wave_number * ((i + 0.5) * dx - pulse_center))
    for i in range(cell_count)
]
initial_mode_amplitude = (2.0 / cell_count) * sum(
    initial_by[i] * mode_shape[i] for i in range(cell_count)
)
expected_amplitude = initial_mode_amplitude * math.exp(
    -diffusion_coefficient * wave_number**2 * elapsed_time
)
final_by = result.final_state.magnetic.y
measured_amplitude = (2.0 / cell_count) * sum(
    final_by[i] * mode_shape[i]
    for i in range(cell_count)
)

def pulse_variance(values):
    weights = [max(value, 0.0) for value in values]
    total_weight = sum(weights)
    return sum(
        weights[i] * min(abs((i + 0.5) * dx - pulse_center),
                         length - abs((i + 0.5) * dx - pulse_center)) ** 2
        for i in range(cell_count)
    ) / total_weight

assert 0.0 < measured_amplitude < initial_mode_amplitude
close_relative(measured_amplitude, expected_amplitude, tolerance=0.02)
assert max(final_by) < max(initial_by)
assert pulse_variance(final_by) > pulse_variance(initial_by)
assert len(result.energy_history) == steps + 1
print(
    "Localized magnetic-pulse diffusion passed: "
    f"measured amplitude={measured_amplitude:.8g}, "
    f"diffusion prediction={expected_amplitude:.8g}, "
    f"relative error={abs(measured_amplitude - expected_amplitude) / expected_amplitude:.3%}"
)
