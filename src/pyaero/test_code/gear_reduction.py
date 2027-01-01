### Reduction Gearbox for High Speed Shaft Power ###
import json, os

from pyaero.propulsion.gearbox import Gearbox

filepath = os.path.abspath(__file__)
directory = os.path.dirname(filepath)
os.chdir(directory)

# Load parameters from the JSON file
with open("gear_reduction_parameters.json", "r") as file:
    parameters = json.load(file)

gearbox = Gearbox.from_parameters(parameters)
results = gearbox.calculate()

print(results["mode"])
print(f"Ratio: {results['overall_ratio']:.3f}:1")
print(f"Output: {results['actual_output_rpm']:.1f} rpm")
if results["structural_analysis"] is not None:
    print("Preliminary tooth-root stress estimates:")
    print(json.dumps(results["structural_analysis"], indent=2))