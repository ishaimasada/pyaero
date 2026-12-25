### Material and Gas Properties for Design/Analysis Functions ###

### Raw Data (Coefficients and stuff) ###
import numpy, json, os
filepath = os.path.abspath(__file__)
directory = os.path.dirname(filepath)
with open(directory + "\data\props.json", "r") as file:
    raw_data = json.load(file)["species"]


def get_specie_data(chemical_formula):
    if chemical_formula not in raw_data:
        raise ValueError("did not find chemical formula in database. must provide valid data before accessing properties.")
    return raw_data[chemical_formula]


### For Solid Materials (e.g. rotordynamics) ###
class Material:
    # For Rotordynamic analyses
    def __init__(self, youngs_modulus, shear_modulus, density, poisson_ratio):
        self.E = youngs_modulus
        self.G = shear_modulus
        self.rho = density
        self.nu = poisson_ratio


### Chemistry Model(s) ###
class Gas:
    atomic_weights = {
        "H":  1.0080,
        "C":  12.011,
        "N":  14.007,
        "O":  15.999,
        "S":  32.06,
        "Ar": 39.95,
        "He": 4.0026,
        "F":  18.998,
        "Cl": 35.45,
    } # g/mol

    def __init__(self, specie_data, chemical_formula):
        self.chemical_formula = chemical_formula
        self.specie_data = specie_data
        self.MW = self.get_MW()

    def get_MW(self) -> float:
        MW = 0.0
        for element, count in self.specie_data["composition"].items():
            if element not in self.atomic_weights:
                raise ValueError(f"Unknown element: {element}")
            MW += self.atomic_weights[element] * count
        return MW

    def get_coefficents9(self, T):
        temperatures = numpy.array(list(map(int, self.specie_data["thermo"]["temperature_ranges_K"])))
        if T < temperatures[0] or T > temperatures[-1]:
            raise ValueError("Temperature outside of this specie's valid temperature ranges")
        for idx in range(1, len(temperatures)):
            lower = temperatures[idx - 1]
            current = temperatures[idx]
            if T >= lower and T < current:
                return self.specie_data["thermo"]["data"][idx - 1]
        if T == temperatures[-1]:
            return self.specie_data["thermo"]["data"][len(temperatures)]

    def R(self):
        return 1000 * 8.31446261815324 / self.MW

    def get_cp9(self, T):
        R = self.R()
        a = self.get_coefficents9(T)
        cp = R * (a[0]/T**2 + a[1]/T + a[2] + a[3]*T + a[4]*T**2 + a[5]*T**3 + a[6]*T**4)
        return cp

    def get_h9(self, T):
        R = self.R()
        a = self.get_coefficents9(T)
        h = R*T * (-a[0]/T**2 + a[1]*numpy.log(T)/T + a[2] + a[3]*T/2 + a[4]*T**2/3 + a[5]*T**3/4 + a[6]*T**4/5 + a[7]/T)
        return h

    def get_s9(self, T):
        R = self.R()
        a = self.get_coefficents9(T)
        s = R * (-a[0]/(2*T**2) - a[1]/T + a[2]*numpy.log(T) + a[3]*T + a[4]*T**2/2 + a[5]*T**3/3 + a[6]*T**4/4 + a[8])
        return s

