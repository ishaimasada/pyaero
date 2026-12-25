### Example (FPT values) ###
from pyaero.propulsion.thermal import RotorMesh, ThermalDisk2D
import numpy

# Inputs
radii = numpy.array([15.26169324, 23.06403337, 31.71304588, 40.36205839, 49.01107091, 57.66008342, 62.418721]) / 1e3
widths = numpy.array([14.04421223, 4.99349768, 4.36931047, 3.12093605, 3.12093605, 6.2418721]) / 1e3
num_vertical = 3 
num_horizontal = 8 
Ppack = 400
Tpack = 300
Tgas = 1027
h_gas = 1964
omega = 5027
cp = 1146
k = 11.4
relax=1.9
tol=1e-6
max_iter=20000

# Results
rotormesh = RotorMesh(widths, radii, num_vertical, num_horizontal)
disk = ThermalDisk2D(rotormesh, Tpack, Ppack, Tgas, h_gas, omega, cp, k, relax, tol, max_iter)
disk.plot_solution()
# print(disk.get_temperature_at_radius(radii))
