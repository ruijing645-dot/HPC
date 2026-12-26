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


def close(actual, expected, tolerance=1e-12):
    assert abs(actual - expected) < tolerance, (actual, expected)


grid = boris.YeeGrid(boris.Vec3(0, 0, 0), boris.Vec3(4, 0, 0), (4, 1, 1))
count = grid.size()
dx = grid.spacing().x


def field(x=0.0, y=0.0, z=0.0):
    result = boris.YeeField(count)
    result.x = [float(x)] * count
    result.y = [float(y)] * count
    result.z = [float(z)] * count
    return result


# 1D CIC uses two x points, independent of each Yee component's x offset.
point = boris.Vec3(1.25, 2.5, -7)
for offset_x in (0.0, 0.5):
    weights = boris.cic_weights_at(grid, point, offset_x)
    assert len(weights) == 2
    close(sum(item.weight for item in weights), 1.0)

# A field component is interpolated on its own staggered x lattice.
electric_staggered = field()
magnetic_staggered = field()
electric_x = [10 * i for i in range(count)]  # Ex at i+1/2
electric_staggered.x = electric_x
magnetic_staggered.x = [100 + 10 * i for i in range(count)]  # Bx at i
magnetic_staggered.y = [200 + 10 * i for i in range(count)]  # By at i+1/2
magnetic_staggered.z = [300 + 10 * i for i in range(count)]  # Bz at i+1/2
close(boris.interpolate_electric_cic(
    grid, electric_staggered, boris.Vec3(1.5, 2.5, -7)).x, 10.0)
sample_node = boris.interpolate_magnetic_cic(
    grid, magnetic_staggered, boris.Vec3(1.0, 2.5, -7))
close(sample_node.x, 110.0)
close(sample_node.y, 205.0)
close(sample_node.z, 305.0)

# Yee curl(E): By=-dEz/dx at half-cell locations; Bz=+dEy/dx.
electric = field()
electric_y = [0.0] * count
electric_z = [math.sin(2 * math.pi * i / count) for i in range(count)]
electric.y = electric_y
electric.z = electric_z
curl_e = boris.curl_electric_to_magnetic(grid, electric)
i = 1
expected_by = -(electric_z[(i + 1) % count] - electric_z[i]) / dx
close(curl_e.y[i], expected_by)

electric.y = [math.cos(2 * math.pi * i / count) for i in range(count)]
curl_e = boris.curl_electric_to_magnetic(grid, electric)
expected_bz = (electric.y[(i + 1) % count] - electric.y[i]) / dx
close(curl_e.z[i], expected_bz)

# Yee curl(B) puts the transverse components back on node locations.
magnetic = field()
magnetic_z = [math.sin(2 * math.pi * (i + 0.5) / count) for i in range(count)]
magnetic_y = [math.cos(2 * math.pi * (i + 0.5) / count) for i in range(count)]
magnetic.y = magnetic_y
magnetic.z = magnetic_z
curl_b = boris.curl_magnetic_to_electric(grid, magnetic)
expected_ey = -(magnetic_z[i] - magnetic_z[(i - 1) % count]) / dx
expected_ez = (magnetic_y[i] - magnetic_y[(i - 1) % count]) / dx
close(curl_b.y[i], expected_ey)
close(curl_b.z[i], expected_ez)

# Faraday uses the same staggered curl(E) and preserves the parallel Bx field.
magnetic_zero = field()
magnetic_zero.x = [0.25] * count
magnetic_next = boris.faraday(grid, magnetic_zero, electric, 0.1)
close(magnetic_next.x[i], 0.25)
close(magnetic_next.y[i], -0.1 * curl_e.y[i])
close(magnetic_next.z[i], -0.1 * curl_e.z[i])

# The predictors evolve all velocity components, while particle y and z stay fixed.
input_data = boris.PredictionInput()
input_data.electric = field(0.0, 0.2, 0.2)
input_data.magnetic = field()
input_data.particles = [
    boris.Particle(boris.Vec3(float(i), 3.5, -2.0), boris.Vec3(0, 0, 0), 1.0, 1.0)
    for i in range(count)
]
first = boris.predict_first(grid, input_data, 0.1)
second = boris.predict_second(grid, input_data, first, 0.1)
assert len(first.density_next) == count
assert len(second.density_next) == count
for density in first.density_next:
    close(density, 1.0)
for particle in first.particles_next + second.particles_next:
    close(particle.velocity.y, 0.01)
    close(particle.velocity.z, 0.01)
    close(particle.position.y, 3.5)
    close(particle.position.z, -2.0)

correction_input = boris.CorrectionInput()
correction_input.magnetic = input_data.magnetic
correction_input.electric_half = second.electric_half
correction_input.density = second.density_next
correction_input.bulk_velocity = second.bulk_velocity_next
correction_input.electron_pressure_gradient = field()
corrected = boris.correct_fields(grid, correction_input, 0.1, 0.0, 0.0)
for values in (corrected.magnetic.x, corrected.magnetic.y, corrected.magnetic.z,
               corrected.electric.x, corrected.electric.y, corrected.electric.z):
    for value in values:
        close(value, 0.0)

print("1D3V Yee staggering, CIC, curl/Faraday, predictors, and correction passed.")
