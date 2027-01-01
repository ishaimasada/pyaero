### Module for Cycle Analysis and Preliminary Component Design ###

#NOTE: Axial Turbomachinery classes assume radially-constant work distribution (dht/dr = 0) and Free Vortex Design (dVax/dr = 0)

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import pandas, numpy, json, copy, os
from scipy.optimize import fsolve

filepath = os.path.abspath(__file__)
directory = os.path.dirname(filepath)

from pyaero.aerodynamics.compressible import normal_shock, rayleigh, bisection, isentropic, get_Tt_Ttstar 
from pyaero.aerodynamics.atmosphere import Ambient, atmosphere


class Station:
    ### Correlations for combustion products from Walsh and Fletcher ###
    A = {"A0" : 992.313, "A1" : 236.688, "A2" : -1852.148, "A3" : 6083.152, "A4" : -8893.933, "A5" : 7097.112, "A6" : -3234.725, "A7" : 794.571, "A8" : -81.873, "A9" : 422.178, "A10" : 1.053}
    B = {"B0" : -718.874, "B1": 8747.481, "B2": -15863.157, "B3": 17254.096, "B4": -10233.795, "B5": 3081.778, "B6": -361.112, "B7": -3.919, "B8": 55.593, "B9": 1.6079}
    C = {"C0": 1.0001, "C1": 0.9248, "C2": -2.2078}
    REFH0 = 422.2202178
    Tref = 288.15
    Pref = 101325

    column_names = [
                    "Station",
                    "W [kg/sec]", 
                    "Tt [K]",
                    "Pt [kPa]",
                    "ht [kJ/kg]",
                    "Wc [kg/sec]", 
                    "Wf [kg/sec]", 
                    "FAR",
                    "M",
                    "Ts [K]",
                    "hs [kJ/kg]",
                    "Ps [kPa]",
                    "V [m/sec]",
                    "rho [kg/m^3]",
                    "Area [m^2]"
                   ]

    def __init__(self, W, Tt, Pt, FAR=None, M=None, idx=None):
        self.W = W
        self.Tt = Tt
        self.Pt = Pt
        self.Wc = self.get_Wc(self.W, self.Tt, self.Pt)
        self.M = M
        self.idx = idx

        if FAR != None: 
            self.FAR = FAR
            self.Wa = self.W / (1 + FAR)
            self.Wf = FAR * self.Wa
        else:
            self.FAR = 0
            self.Wf = 0
        if self.M != None: 
            self.set_statics(self.M)
        self.ht = self.get_ht(self.Tt, self.FAR)

    def __str__(self):
        return f"Station {self.idx}\nW = {self.W}\nWc = {self.Wc}\nCorrected W = {self.Wc}\nTt = {self.Tt}\nPt = {self.Pt/1000}\nM = {self.M}"

    @property
    def rhot(self): return self.get_rhot()

    @rhot.setter
    def rhot(self, value): self._rhot = value

    def get_rhot(self):
        return self.Pt / (self.R * self.Tt)

    @property
    def Wc(self): return self.get_Wc(self.W, self.Tt, self.Pt)

    @Wc.setter
    def Wc(self, value): self._Wc = value

    def get_Wc(self, W, T, P): return W * numpy.sqrt(T / self.Tref) / (P / self.Pref)

    @property
    def R(self): return self.get_R(self.FAR)

    @R.setter
    def R(self, value): self._R = value

    def get_R(self, FAR): return 287.05 - 0.0099 * FAR + 0.0000001 * FAR**2 # Formula 3.22 for Kerosene

    @property
    def gamma(self): return self.get_gamma()

    @gamma.setter
    def gamma(self, value): self._gamma = value

    def get_gamma(self): return self.cp / (self.cp - self.R)

    @property
    def FAR(self): return self.get_FAR()

    @FAR.setter
    def FAR(self, value): self._FAR = value

    def get_FAR(self): return self.Wf / (self.W - self.Wf)

    @property
    def cp(self): return self.get_cp(self.Tt, self.FAR)

    @cp.setter
    def cp(self, value): self._cp = value

    def get_cp(self, T, FAR):
        TZ = T/1000
        cp = (
                self.A["A0"] + self.A["A1"] * TZ + (self.A["A2"] * TZ**2) + (self.A["A3"] * TZ**3) +
                (self.A["A4"] * TZ**4) + (self.A["A5"] * TZ**5) + (self.A["A6"] * TZ**6) +
                (self.A["A7"] * TZ**7) + (self.A["A8"] * TZ**8) + (self.B["B0"] + self.B["B1"] * TZ +
                (self.B["B2"] * TZ**2) + (self.B["B3"] * TZ**3) + (self.B["B4"] * TZ**4) +
                (self.B["B5"] * TZ**5) + (self.B["B6"] * TZ**6) + (self.B["B7"] * TZ**7)) * (FAR / (1 + FAR))
                ) # Formula 3.24
        return cp

    @property
    def ht(self): return self.get_ht(self.Tt, self.FAR)

    @ht.setter
    def ht(self, value): self._ht = value

    def get_ht(self, T, FAR):
        """ Formula 3.27 """
        TZ = T/1000
        ht = (
              self.A["A0"] * TZ + self.A["A1"] * TZ**2 / 2 + (self.A["A2"] * TZ**3) / 3 + 
              (self.A["A3"] * TZ**4) / 4 + (self.A["A4"] * TZ**5) / 5 + (self.A["A5"] * TZ**6) / 6 +
              (self.A["A6"] * TZ**7) / 7 + (self.A["A7"] * TZ**8) / 8 + (self.A["A8"] * TZ**9) / 9 +
              self.A["A9"] + (self.B["B0"] * TZ + self.B["B1"] * TZ**2 / 2 + (self.B["B2"] * TZ**3) / 3 +
              (self.B["B3"] * TZ**4) / 4 + (self.B["B4"] * TZ**5) / 5 + (self.B["B5"] * TZ**6) / 6 +
              (self.B["B6"] * TZ**7) / 7 + (self.B["B7"] * TZ**8) / 8 + self.B["B8"]) * (FAR / (1 + FAR))
            ) - self.REFH0
        return ht*1000

        
    def set_statics(self, M):
        [_, Tt_T, Pt_P, _, _] = isentropic(M, self.gamma, lookup_key="M")
        self.M = M
        self.T = (1 / Tt_T) * self.Tt
        self.h = self.T * self.cp
        self.P = (1 / Pt_P) * self.Pt
        self.V = self.M * numpy.sqrt(self.gamma * self.R * self.T)
        self.rho = self.P / (self.R * self.T)
        if self.V == 0:
            self.area = numpy.inf
        else:
            self.area = self.W / (self.rho * self.V)


    def T_from_H(self, h, FAR, Thi, Tlo):
        """ Finding temperature from enthalpy polynomial using the Bisection Method """
        h_lo = self.get_ht(Tlo, FAR)
        h_hi = self.get_ht(Thi, FAR)
        if not (h_lo <= h <= h_hi or h_hi <= h <= h_lo): raise ValueError("Bisection bounds do not bracket the solution")
        # Initial calculation of hmid to prevent uninitialized use
        Tmid = (Thi + Tlo) / 2
        hmid = self.get_ht(Tmid, FAR)
        error = abs(hmid - h) / h
        iterations = 0
        # Perform bisection
        while error > 0.001:
            Tmid = (Thi + Tlo) / 2
            hmid = self.get_ht(Tmid, FAR)
            if hmid < h: Tlo = Tmid
            elif hmid > h: Thi = Tmid
            iterations += 1
            T = Tmid
            error = abs(hmid - h) / h
        return T

    def get_properties(self):
        if self.M != None: station_data = [self.idx, self.W, self.Tt, self.Pt/1000, self.ht/1000, self.Wc, self.Wf, self.FAR, self.M, self.T, self.h/1000, self.P/1000, self.V, self.rho, self.area]
        else: station_data = [self.idx, self.W, self.Tt, self.Pt/1000, self.ht/1000, self.Wc, self.Wf, self.FAR, None, None, None, None, None, None, None]
        return station_data

    @staticmethod
    def Pr(cp, mu, k):
        return cp * mu / k


class Inlet:
    def __init__(self, cycle_parameters=None, component_parameters=None):
        if cycle_parameters != None:
            # CYCLE ANALYSIS
            self.cycle_parameters = cycle_parameters
            self.Pt_recovery = cycle_parameters["total pressure recovery"]
            engine = cycle_parameters["engine"]
            freestream = engine.ambient

            if hasattr(engine, "diameter"):
                M_exit = cycle_parameters["exit M"]
                D2 = engine.diameter * 2.54 / 100 # in to m
                [_, Tt_T, Pt_P, rhot_rho, _] = isentropic(M_exit, freestream.gamma, lookup_key="M")
                T2 = (1/Tt_T) * freestream.Tt
                a2 = numpy.sqrt(freestream.gamma * freestream.R * T2)
                V2 = M_exit * a2
                A2 = numpy.pi * (D2 / 2)**2
                rho2 = freestream.rhot * (1/rhot_rho)
                W2 = V2 * rho2 * A2
            elif hasattr(engine, "W"):
                W2 = engine.W

            FAR = 0
            self.freestream = Station(W2, freestream.Tt, freestream.Pt, FAR, M=freestream.Minf, idx=0) # Station 0
            self.inlet = Station(W2, freestream.Tt, freestream.Pt, FAR, idx=1) # Station 1
            if "M inlet" in cycle_parameters:
                M_inlet = cycle_parameters["inlet M"]
                self.inlet.set_statics(M_inlet)
            
            # Check if it's a BypassEngine
            if isinstance(engine, BypassEngine):
                bypass_W = W2*engine.B / (engine.B+1)
                root_W = W2 - bypass_W
                self.bypass_exit = Station(bypass_W, freestream.Tt, freestream.Pt, FAR, idx=1.2)
                self.root_exit = Station(root_W, freestream.Tt, freestream.Pt, FAR, idx=2)
                if "root M exit" in cycle_parameters and "bypass M exit" in cycle_parameters:
                    Mroot_exit = cycle_parameters["root exit M"]
                    Mbypass_exit = cycle_parameters["bypass exit M"]
                    self.root_exit.set_statics(Mroot_exit)
                    self.bypass_exit.set_statics(Mbypass_exit)
            else:
                self.exit = Station(W2, freestream.Tt, freestream.Pt*self.Pt_recovery, FAR, idx=2) # Station 1
                if "M exit" in cycle_parameters:
                    M_exit = cycle_parameters["exit M"]
                    self.exit.set_statics(M_exit)

        if component_parameters != None: 
            # COMPONENT DESIGN
            self.design_component(component_parameters)

    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        W0 = self.component_parameters["freestream"]["W"]
        Tt0 = self.component_parameters["freestream"]["Tt"]
        Pt0 = self.component_parameters["freestream"]["Pt"]
        gamma0 = self.component_parameters["freestream"]["gamma"]
        R0 = self.component_parameters["freestream"]["R"]
        cp0 = self.component_parameters["freestream"]["cp"]
        M0 = self.component_parameters["freestream"]["M"]
        M1 = self.component_parameters["M1"]
        Mth = self.component_parameters["Mth"]
        M_exit = self.component_parameters["M exit"]
        
        """ NOTE: N/R comes from a figure in Farohki. The user must read this value off of the graph based on the pressure coefficients """
        self.N_R = self.component_parameters["N/R"]
        self.CD = self.component_parameters["CD"]
        self.Zth = self.component_parameters["Zth"]
        self.freestream = Station(W0, Tt0, Pt0, M=M0, idx=0)
        self.inlet = Station(W0, Tt0, Pt0, M=M1, idx=1)
        self.throat = Station(W0, Tt0, Pt0, M=Mth, idx=1.2)
        self.exit = Station(W0, Tt0, Pt0, M=M_exit, idx=2)
        self.MFR = self.freestream.area / self.inlet.area
        self.AR =  self.exit.area / self.inlet.area
        self.CPR = (self.exit.P - self.inlet.P) / (self.inlet.Pt - self.inlet.P)
        self.CPR_ideal = 1 - (1 / self.AR**2)
        self.radii = self.solve_radii()
        self.N = self.radii[0] * self.N_R
        self.z_coords = self.solve_z_coords()

    def solve_radii(self):
        r1 = numpy.sqrt(self.inlet.area / numpy.pi)
        rth = numpy.sqrt(self.throat.area / numpy.pi)
        r2 = numpy.sqrt(self.exit.area / numpy.pi)
        return [r1, rth, r2]
    
    def solve_z_coords(self):
        z1 = 0
        zth = z1 + self.Zth
        z2 = zth + self.N
        return [z1, zth, z2]
    
    def plot_contour(self):
        plt.figure()
        plt.plot(self.z_coords, self.radii)
        plt.xlabel("Axial Distance [m]")
        plt.ylabel("Radius [m]")
        plt.title("Inlet Contour")
        plt.grid()
        plt.xlim([0, 0.1])
        plt.ylim([0, 0.1])
        #plt.legend()
        plt.show()

    def get_results(self):
        return list(zip(self.radii, self.z_coords))


class Compressor:
    def __init__(self, upstream:Station, cycle_parameters=None, component_parameters=None, tip_upstream=None):
        # CYCLE ANALYSIS
        if cycle_parameters != None:
            self.engine = cycle_parameters["engine"]
            self.e_t = cycle_parameters["e"]
            if "fan" in cycle_parameters:
                # Fan
                self.is_fan = True
                self.cooling = 0
                self.packing = 0
                self.B = self.engine.B
                self.rootPR = cycle_parameters["root PR"]
                self.tipPR = cycle_parameters["tip PR"]
                self.root_inlet = copy.deepcopy(upstream)
                self.tip_inlet = copy.deepcopy(tip_upstream)
                self.root_inlet.idx = "2"
                self.tip_inlet.idx = "1.2"
                self.root_exit = self.solve_exit(self.root_inlet, "2.05", self.rootPR, 0, 0)
                self.tip_exit = self.solve_exit(self.tip_inlet, "1.3", self.tipPR, 0, 0)
                root_delta_ht = self.root_exit.ht - self.root_inlet.ht
                tip_delta_ht = self.tip_exit.ht - self.tip_inlet.ht
                self.delta_ht = root_delta_ht + tip_delta_ht
                self.power = (self.root_inlet.W*root_delta_ht) + (self.tip_inlet.W*tip_delta_ht)
                if "root M exit" in cycle_parameters and "tip M exit" in cycle_parameters:
                    Mroot_exit = cycle_parameters["root exit M"]
                    Mtip_exit = cycle_parameters["tip exit M"]
                    self.root_exit.set_statics(Mroot_exit)
                    self.tip_exit.set_statics(Mtip_exit)
            else:
                # Compressor
                inlet_idx = cycle_parameters["inlet idx"]
                exit_idx = cycle_parameters["exit idx"]
                self.cooling = cycle_parameters["cooling"]
                self.packing = cycle_parameters["packing"]
                self.PR = cycle_parameters["PR"]
                self.inlet = upstream
                self.inlet.idx = inlet_idx
                self.exit = self.solve_exit(self.inlet, exit_idx, self.PR, self.cooling, self.packing)
                self.delta_ht =  (self.exit.cp*self.exit.Tt) - (self.inlet.cp*self.inlet.Tt)
                self.power = self.inlet.W * self.delta_ht
                if "M exit" in cycle_parameters:
                    M_exit = cycle_parameters["exit M"]
                    self.exit.set_statics(M_exit)

        # COMPONENT DESIGN
        if component_parameters != None:
            self.design_component(component_parameters)

    def solve_exit(self, inlet, exit_idx, PR, cooling, packing, M_exit=None):
        exit = copy.deepcopy(inlet)
        exit.idx = exit_idx
        exit.W = inlet.W * (1 - cooling - packing)
        exit.Pt = inlet.Pt * PR
        exit.Tt = inlet.Tt * (PR)**((inlet.gamma - 1) / (inlet.gamma*self.e_t))
        if M_exit is not None:
            exit.set_statics(M_exit)
        return exit

    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        flow = component_parameters["flow"]
        self.log_path = component_parameters["log path"]
        self.toggle_solution = self.component_parameters["toggle solution"]
        self.PR = self.component_parameters["specification"]["PR"]
        self.power = self.component_parameters["specification"]["power"]
        self.e_t = self.component_parameters["specification"]["polytropic efficiency"]
        self.rpm = self.component_parameters["rpm"]
        self.omega = self.rpm * ((2*numpy.pi/60))
        self.delta_ht = self.power / self.component_parameters["specification"]["W"]
        self.stages = list()
        open(self.log_path, "w").close()
        match flow:
            case "axial":
                self.num_radii = self.component_parameters["number of radii"]
                self.U1t = self.component_parameters["U1t"]
                self.average_dTt = self.component_parameters["average dTt"]
                # Estimate number of stages
                inlet_Tt = self.component_parameters["specification"]["Tt"]
                inlet_gamma = self.component_parameters["specification"]["gamma"]
                e = self.component_parameters["specification"]["polytropic efficiency"]
                TR = self.PR**((inlet_gamma - 1)/(e*inlet_gamma))
                dTt = inlet_Tt * (TR - 1)
                self.estimated_num_stages = numpy.ceil(dTt / self.average_dTt)
                # Ensure odd number of radii (must have a "mid-radius")
                if self.num_radii % 2 == 0 or self.num_radii < 3: raise ValueError("Number of radii per blade must be odd and greater than 3.")
                self.solve_axial()
            case "radial":
                self.integration = self.component_parameters["integration"]
                self.solve_radial()


    def solve_axial(self):
        if self.toggle_solution:
            # Handle stage inlets
            for idx, parameters in enumerate(self.component_parameters["stages"]):
                if idx == 0:
                    W = self.component_parameters["specification"]["W"]
                    Tt = self.component_parameters["specification"]["Tt"]
                    Pt = self.component_parameters["specification"]["Pt"]
                    FAR = self.component_parameters["specification"]["FAR"]
                    M = self.component_parameters["specification"]["M"]
                    parameters["upstream"] = Station(W, Tt, Pt, FAR=FAR, M=M)
                else:
                    # Subsequent stages
                    parameters["upstream"] = self.stages[idx - 1].stations[3]
                self.stages.append(AxialStage(idx, "compressor", self))


    def solve_radial(self):
        if self.toggle_solution:
            # Handle stage inlets
            for idx, parameters in enumerate(self.component_parameters["stages"]):
                if idx == 0:
                    W = self.component_parameters["specification"]["W"]
                    Tt = self.component_parameters["specification"]["Tt"]
                    Pt = self.component_parameters["specification"]["Pt"]
                    FAR = self.component_parameters["specification"]["FAR"]
                    M = self.component_parameters["specification"]["M"]
                    parameters["upstream"] = Station(W, Tt, Pt, FAR=FAR, M=M)
                else:
                    # Subsequent stages
                    parameters["upstream"] = self.stages[idx - 1].stations[3]
                self.stages.append(RadialStage(idx, "compressor", self))


    # Cycle method for performing preliminary component design ("specification" portion of the component design parameters)
    # Only call this after performing cycle analysis, NOT component design
    # NOTE: Missing the RPM / Nmech (% design point)
    def get_specification(self):
        specification = {
                "PR": self.PR,
                "power": self.power,
                "polytropic efficiency": self.e_t,
                "W": self.inlet.W,
                "Wc": self.inlet.Wc,
                "Tt": self.inlet.Tt,
                "Pt": self.inlet.Pt,
                "R": self.inlet.R,
                "gamma": self.inlet.gamma,
                "Cp": self.inlet.cp,
                "FAR": self.inlet.FAR
        },
        return specification

    # Report Component Design Results (plots and data)
    def get_axial_results(self, flags):
        if flags["plots"]:
            # Velocity Triangles
            plt_idx = 1
            for stage in self.stages:
                for radius_idx in range(stage.num_radii):
                    for station_idx in range(3):
                        stage.stations[station_idx+1].triangles[radius_idx].plot_triangle(stage.num_radii+1, 3, plt_idx)
                        plt_idx += 1
                plt.savefig(f"Stage {stage.idx+1} Velocity Triangles.png")
                plt.clf()
            # Meridional View
            self.r_coords = numpy.array([])
            self.z_coords = numpy.array([])
            for stage_idx, stage in enumerate(self.stages):
                r_coords, z_coords = stage.get_meridional_coordinates()
                if stage.idx > 0:
                    # All axial coordinates of each blade start at 0 --> must shift each new blade row by stage axial spacing and the last axial position of the previous stage's rotor
                    previous_rotor_z, _ = self.stages[stage_idx - 1].rotor.get_axial_coords()
                    z_coords = [z + previous_rotor_z[-2] + stage.stator.axial_spacing for z in z_coords]
                self.r_coords = numpy.append(self.r_coords, r_coords)
                self.z_coords = numpy.append(self.z_coords, z_coords)
            
            plt.scatter(self.r_coords, self.z_coords)
            plt.savefig("Meridional View.png")
            plt.clf()
            
            # Blade Sections
            # NOTE: doing blade sections only makes sense if a 2D Euler solver was used to interate the curvature of each upper surface, lower surface, and camberline of each section at every radius --> skip for now
            '''
            plt.savefig("Blade Sections.png")
            plt.clf()
            '''
        if flags["data"]:
            velocity_keys = ["V", "Vax", "Vu", "W", "Wu", "U", "Mabs", "Mrel", "alpha", "beta", "T", "P", "reaction"]
            thermo_keys = ["mdot", "Tt", "T", "Pt", "P"]
            checks_keys = ["rotor diffusion", "stator diffusion", "rotor dehaller", "stator dehaller"]
            single_geometry_keys = ["rh", "rm", "rt", "area", "stator NOB", "stator solidity", "stator h", "stator H/T", "stator cm", "rotor NOB", "rotor solidity", "rotor h", "rotor H/T", "rotor cm", "axial spacing"]
            radius_geometry_keys = ["stator cax", "stator stagger", "rotor cax", "rotor stagger"]
            raw_aero = {radius_idx: {key: list() for key in velocity_keys} for radius_idx in range(self.num_radii)}
            thermo = {key: list() for key in thermo_keys}
            if "material" in self.component_parameters:
                single_geometry_keys.extend(["Wr", "hr", "Wdr", "Wd", "r_r", "bore radius"])
            geometry = {
                "radius": {radius_idx: {key: list() for key in radius_geometry_keys} for radius_idx in range(self.num_radii)},
                "single": {key: list() for key in single_geometry_keys}}
            checks = {radius_idx: {key: list() for key in checks_keys} for radius_idx in range(self.num_radii)}
            performance = {radius_idx: dict() for radius_idx in range(len(self.stages))}
            for stage in self.stages:
                # Stage Data
                stage_aerodynamics, stage_thermo, stage_geometry, stage_performance, stage_checks = stage.aerodynamics, stage.thermo, stage.geometry, stage.performance, stage.checks
                # Thermodynamics
                thermo["mdot"].extend(stage_thermo["mdot"])
                thermo["Tt"].extend(stage_thermo["Tt"])
                thermo["T"].extend(stage_thermo["T"])
                thermo["Pt"].extend(stage_thermo["Pt"])
                thermo["P"].extend(stage_thermo["P"])
                # Geometry
                geometry["single"]["rh"].extend(stage_geometry["single"]["rh"])
                geometry["single"]["rm"].extend(stage_geometry["single"]["rm"])
                geometry["single"]["rt"].extend(stage_geometry["single"]["rt"])
                geometry["single"]["area"].extend(stage_geometry["single"]["area"])
                geometry["single"]["stator NOB"].extend(stage_geometry["single"]["stator NOB"])
                geometry["single"]["stator cm"].extend(stage_geometry["single"]["stator cm"])
                geometry["single"]["stator solidity"].extend(stage_geometry["single"]["stator solidity"])
                geometry["single"]["stator h"].extend(stage_geometry["single"]["stator h"])
                geometry["single"]["stator H/T"].extend(stage_geometry["single"]["stator H/T"])
                geometry["single"]["rotor NOB"].extend(stage_geometry["single"]["rotor NOB"])
                geometry["single"]["rotor cm"].extend(stage_geometry["single"]["rotor cm"])
                geometry["single"]["rotor solidity"].extend(stage_geometry["single"]["rotor solidity"])
                geometry["single"]["rotor h"].extend(stage_geometry["single"]["rotor h"])
                geometry["single"]["rotor H/T"].extend(stage_geometry["single"]["rotor H/T"])
                geometry["single"]["axial spacing"].extend(stage_geometry["single"]["axial spacing"])
                performance[stage.idx] = stage_performance
                if "material" in self.component_parameters:
                    geometry["single"]["Wr"].extend(numpy.full(3, stage.Wr))
                    geometry["single"]["hr"].extend(numpy.full(3, stage.hr))
                    geometry["single"]["Wdr"].extend(numpy.full(3, stage.Wdr))
                    geometry["single"]["Wd"].extend(numpy.full(3, stage.Wd))
                    geometry["single"]["r_r"].extend(numpy.full(3, stage.r_r))
                    geometry["single"]["bore radius"].extend(numpy.full(3, stage.bore_radius))
                # Velocities
                for radius_idx in range(self.num_radii):
                    raw_aero[radius_idx]["V"].extend(stage_aerodynamics[radius_idx]["V"])
                    raw_aero[radius_idx]["Vax"].extend(stage_aerodynamics[radius_idx]["Vax"])
                    raw_aero[radius_idx]["Vu"].extend(stage_aerodynamics[radius_idx]["Vu"])
                    raw_aero[radius_idx]["W"].extend(stage_aerodynamics[radius_idx]["W"])
                    raw_aero[radius_idx]["Wu"].extend(stage_aerodynamics[radius_idx]["Wu"])
                    raw_aero[radius_idx]["U"].extend(stage_aerodynamics[radius_idx]["U"])
                    raw_aero[radius_idx]["Mabs"].extend(stage_aerodynamics[radius_idx]["Mabs"])
                    raw_aero[radius_idx]["Mrel"].extend(stage_aerodynamics[radius_idx]["Mrel"])
                    raw_aero[radius_idx]["alpha"].extend(stage_aerodynamics[radius_idx]["alpha"])
                    raw_aero[radius_idx]["beta"].extend(stage_aerodynamics[radius_idx]["beta"])
                    raw_aero[radius_idx]["T"].extend(stage_aerodynamics[radius_idx]["T"])
                    raw_aero[radius_idx]["P"].extend(stage_aerodynamics[radius_idx]["P"])
                    raw_aero[radius_idx]["reaction"].extend(stage_aerodynamics[radius_idx]["reaction"])
                    checks[radius_idx]["rotor diffusion"].append(stage_checks[radius_idx]["rotor diffusion"])
                    checks[radius_idx]["stator diffusion"].append(stage_checks[radius_idx]["stator diffusion"])
                    checks[radius_idx]["rotor dehaller"].append(stage_checks[radius_idx]["rotor dehaller"])
                    checks[radius_idx]["stator dehaller"].append(stage_checks[radius_idx]["stator dehaller"])
                    geometry["radius"][radius_idx]["stator stagger"].extend(stage_geometry["radius"][radius_idx]["stator stagger"])
                    geometry["radius"][radius_idx]["stator cax"].extend(stage_geometry["radius"][radius_idx]["stator cax"])
                    geometry["radius"][radius_idx]["rotor cax"].extend(stage_geometry["radius"][radius_idx]["rotor cax"])
                    geometry["radius"][radius_idx]["rotor stagger"].extend(stage_geometry["radius"][radius_idx]["rotor stagger"])
            thermo = pandas.DataFrame(thermo).T
            single_geometry = pandas.DataFrame(geometry["single"]).T
            performance = pandas.DataFrame(performance)
            structured_aero = pandas.DataFrame([])
            with pandas.ExcelWriter("compressor.xlsx") as writer:
                # Write all station data for each radius (table of all properties for each radius)
                structured_aero.to_excel(writer, sheet_name="aerodynamics")
                # Separate aero data with blank lines
                start_row = 0
                for radius_idx in range(self.num_radii):
                    radius_data = pandas.DataFrame(raw_aero[radius_idx]).T
                    radius_data.insert(0, f"radius {radius_idx}", velocity_keys)
                    radius_data.to_excel(writer, sheet_name="aerodynamics", startrow=start_row, index=False)
                    start_row += len(radius_data) + 3
                # Separate checks data with blank lines
                start_row = 0
                for radius_idx in range(self.num_radii):
                    radius_data = pandas.DataFrame(checks[radius_idx]).T
                    radius_data.insert(0, f"radius {radius_idx}", checks_keys)
                    header = [f"Stage {idx+1}" for idx in range(len(self.stages))]
                    header.insert(0, f"Radius {radius_idx+1}")
                    radius_data.to_excel(writer, sheet_name="checks", header=header, startrow=start_row, index=False)
                    start_row += len(radius_data) + 3
                thermo.to_excel(writer, sheet_name="thermo", index=True)
                performance.to_excel(writer, sheet_name="performance", header=[f"Stage {idx}" for idx in range(len(self.stages))], index=True)
                single_geometry.to_excel(writer, sheet_name="geometry", index=True)
                # Separate geometry data with blank lines
                start_row = len(single_geometry) + 3
                for radius_idx in range(self.num_radii):
                    radius_data = pandas.DataFrame(geometry["radius"][radius_idx]).T
                    radius_data.insert(0, f"radius {radius_idx}", radius_geometry_keys)
                    radius_data.to_excel(writer, sheet_name="geometry", startrow=start_row, index=False)
                    start_row += len(radius_data) + 3


    def get_radial_results(self):
        match self.integration.lower():
            # case "cfturbo":
            #     Outputs (CFTurbo)
            #     print(self.compressor.PR)
            #     print(s0.W)
            #     print(D2)
            #     print(self.b2)
            #     isentropic_power = W * cp * Tt * (self.compressor.PR**((gamma - 1)/(gamma)) - 1)
            #     eta_tt = (self.compressor.PR**((gamma-1)/gamma) - 1) / (self.compressor.PR**((gamma-1)/(gamma*self.compressor.e_t)) - 1) 
            #     Dh1 = Rh1 * 2
            #     Dc1 = Rc1 * 2
            #     Uc1 = Rc1 * self.compressor.omega
            #     diameter_ratio = (Rc1 * 2) / D2
            # case "compal":
            #     Outputs (Compal)
            #     print(self.compressor.PR)
            #     print(s0.W, s0.Tt, s0.Pt)
            #     print(self.compressor.rpm)
            #     print(self.exit_channel_type)
            #     print(self.diffuser_type)
            #     print(self.beta_blade)
            #     print(self.diffuser_Ptloss)
            case "bladegen":
                z_coords = numpy.array([-self.stages[0].L, -self.stages[0].L, -self.stages[0].b2, 0])
                r_coords, _ = self.stages[0].get_meridional_coordinates()
                return r_coords, z_coords

    def write_log(self, message):
        with open(self.log_path, "a") as f:
            f.write(message + "\n")

class Burner:
    def __init__(self, upstream:Station, cycle_parameters=None, component_parameters=None):
        # CYCLE ANALYSIS
        if cycle_parameters != None:
            self.Ptloss_b = cycle_parameters["total pressure loss"]
            self.eta_b = cycle_parameters["efficiency"]
            self.engine = cycle_parameters["engine"]
            self.LHV = self.engine.LHV
            self.solve_exit(upstream)
            if "M exit" in cycle_parameters:
                M_exit = cycle_parameters["exit M"]
                self.exit.set_statics(M_exit)

        # COMPONENT DESIGN
        if component_parameters != None:
            self.design_component(component_parameters)
    
    # For Cycle Analaysis (not component design)
    def solve_exit(self, upstream, M_exit=None):
        self.inlet = upstream
        self.exit = copy.deepcopy(self.inlet)
        self.exit.idx = 4
        # Handle different choices for user input parameters
        if "TET" in self.engine.parameters:
            TET = self.engine.TET
            FAR = Burner.get_FAR(TET, self.inlet.Tt, self.inlet.FAR, self.LHV, self.eta_b, self)
            self.exit.Wf = self.inlet.W * FAR
        elif "mdotf" in self.engine.parameters:
            self.exit.Wf = self.engine.Wf
            FAR = self.exit.Wf / self.inlet.W
            exit_ht = self.inlet.ht + (FAR * self.eta_b * self.LHV)
            TET = self.exit.T_from_H(exit_ht, FAR, 1800, 100)
            self.engine.TET = TET
        self.exit.W = self.inlet.W * (1 + self.exit.FAR)
        self.exit.Pt = self.inlet.Pt * (1 - self.Ptloss_b)
        self.exit.Tt = TET
        if M_exit is not None:
            self.exit.set_statics(M_exit)

    # Cycle method
    @staticmethod
    def get_FAR(T2, T1, FAR1, LHV, eta, burner_object):
        FAR = FAR1
        h1 = burner_object.inlet.get_ht(T1, FAR1)
        tolerance = 0.00001
        error = tolerance + 0.1
        while error > tolerance:
            h2 = burner_object.exit.get_ht(T2, FAR)
            FARnew = FAR1 + ((1 + FAR) * h2 - (1 + FAR1) * h1) / (LHV * eta)
            error = (abs(FAR - FARnew) / FARnew) 
            FAR = FARnew
        return FARnew
    
    # Component Design method
    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        self.machine = component_parameters["machine"]
        self.secondary = component_parameters["secondary"]
        self.FAR_stoichiometric = 1 / 15
        match self.machine.lower():
            case "annular":
                self.K_OTDF = -0.05
                self.solve_annular()
            case "canannular":
                self.K_OTDF = -0.07
                self.solve_canannular()
            case "can":
                self.K_OTDF = -0.07
                self.solve_can()
    

    # Component Design method
    def solve_annular(self):
        # Design Parameters
        self.omega_cold = self.component_parameters["omega cold"]
        self.K_hot = self.component_parameters["K hot"]
        self.Kh = self.component_parameters["dynamic pressure ratio"]
        self.liner_area_frac = self.component_parameters["liner area fraction"]
        self.casing_r_outer = self.component_parameters["r tip"]
        self.length = self.component_parameters["combustor length"]
        self.LHV = self.component_parameters["LHV"]
        self.Pt_loss = self.component_parameters["Pt loss"]
        Tt_in = self.component_parameters["inlet Tt"]
        Pt_in = self.component_parameters["inlet Pt"]
        Tt_exit = self.component_parameters["exit Tt"]
        Pt_exit = self.component_parameters["exit Pt"]
        W = self.component_parameters["W"]
        Wf = self.component_parameters["Wf"]
        phi_PRZ = self.component_parameters["phi PRZ"]
        num_holes_PRZ = self.component_parameters["PRZ number of holes"]
        num_holes_DIL = self.component_parameters["DIL number of holes"]
        diameter_PRZ = self.component_parameters["PRZ diameter"]
        if self.secondary == True:
            if "phi SEC" not in self.component_parameters or "SEC number of holes" not in self.component_parameters or "SEC diameter" not in self.component_parameters:
                raise ValueError("Secondary zone parameters are missing. Please provide phi SEC, SEC number of holes, and SEC diameter.")
            else:
                phi_SEC = self.component_parameters["phi SEC"]
                num_holes_SEC = self.component_parameters["SEC number of holes"]
                diameter_SEC = self.component_parameters["SEC diameter"]
                zone_args = [phi_PRZ, num_holes_PRZ, diameter_PRZ, num_holes_DIL, phi_SEC, num_holes_SEC, diameter_SEC]
        else:
            zone_args = [phi_PRZ, num_holes_PRZ, diameter_PRZ, num_holes_DIL]
        # Aero-Thermal
        self.inlet = Station(W, Tt_in, Pt_in)
        self.exit = copy.deepcopy(self.inlet)
        self.exit.W += Wf
        self.exit.Wf = Wf
        self.exit.Tt = Tt_exit
        self.exit.Pt = Pt_exit
        self.TR = self.exit.Tt / self.inlet.Tt
        self.omega_hot = self.K_hot * (self.TR - 1)
        self.omega_ref = self.omega_cold + self.omega_hot
        self.calculate_ref_quantities(self.omega_ref, self.Pt_loss)
        self.Pt_loss_check = self.omega_ref * (self.inlet.R/2) * (self.inlet.W * numpy.sqrt(self.inlet.Tt) / (self.Aref * self.inlet.Pt))**2
        # Zone distribution (mass flows & hole sizing)
        self.zones = self.solve_zones(*zone_args)
        # Geometry
        self.Aliner = self.liner_area_frac * self.Aref
        self.casing_r_inner = numpy.sqrt(self.casing_r_outer**2 - self.Aref / numpy.pi)
        self.dl = self.casing_r_outer - self.casing_r_inner
        self.liner_r_outer = numpy.sqrt(self.Aliner / (2 * numpy.pi)) + (self.casing_r_inner + self.dl/2)
        self.liner_r_inner = self.liner_r_outer - numpy.sqrt(self.Aliner / (2 * numpy.pi))
        self.volume = self.Aref * self.length
        # Performance
        self.solve_performance(self.dl)
        # Check Results 
        self.check_design()


    def solve_can(self):
        # Design Parameters
        self.num_cans = self.component_parameters["number of cans"]
        self.omega_cold = self.component_parameters["omega cold"]
        self.K_hot = self.component_parameters["K hot"]
        self.Kh = self.component_parameters["dynamic pressure ratio"]
        self.liner_area_frac = self.component_parameters["liner area fraction"]
        self.length = self.component_parameters["combustor length"]
        self.LHV = self.component_parameters["LHV"]
        self.Pt_loss = self.component_parameters["Pt loss"]
        M_in = self.component_parameters["inlet M"]
        Tt_in = self.component_parameters["inlet Tt"]
        Pt_in = self.component_parameters["inlet Pt"]
        Tt_exit = self.component_parameters["exit Tt"]
        Pt_exit = self.component_parameters["exit Pt"]
        M_exit = self.component_parameters["exit M"]
        W = self.component_parameters["W"] / self.num_cans
        Wf = self.component_parameters["Wf"] / self.num_cans
        phi_PRZ = self.component_parameters["phi PRZ"]
        num_holes_PRZ = self.component_parameters["PRZ number of holes"]
        num_holes_DIL = self.component_parameters["DIL number of holes"]
        diameter_PRZ = self.component_parameters["PRZ diameter"]
        if self.secondary == True:
            if "phi SEC" not in self.component_parameters or "SEC number of holes" not in self.component_parameters or "SEC diameter" not in self.component_parameters:
                raise ValueError("Secondary zone parameters are missing. Please provide phi SEC, SEC number of holes, and SEC diameter.")
            else:
                phi_SEC = self.component_parameters["phi SEC"]
                num_holes_SEC = self.component_parameters["SEC number of holes"]
                diameter_SEC = self.component_parameters["SEC diameter"]
                zone_args = [phi_PRZ, num_holes_PRZ, diameter_PRZ, num_holes_DIL, phi_SEC, num_holes_SEC, diameter_SEC]
        else:
            zone_args = [phi_PRZ, num_holes_PRZ, diameter_PRZ, num_holes_DIL]
        # Aero-Thermal
        self.inlet = Station(W, Tt_in, Pt_in, M=M_in)
        self.exit = copy.deepcopy(self.inlet)
        self.exit.W += Wf
        self.exit.Wf = Wf
        self.exit.Tt = Tt_exit
        self.exit.Pt = Pt_exit
        self.exit.set_statics(M_exit)
        self.TR = self.exit.Tt / self.inlet.Tt
        self.omega_hot = self.K_hot * (self.TR - 1)
        self.omega_ref = self.omega_cold + self.omega_hot
        self.calculate_ref_quantities(self.omega_ref, self.Pt_loss)
        self.Pt_loss_check = self.omega_ref * (self.inlet.R/2) * (self.inlet.W * numpy.sqrt(self.inlet.Tt) / (self.Aref * self.inlet.Pt))**2
        # Zone distribution (mass flows & hole sizing)
        self.zones = self.solve_zones(*zone_args)
        # Geometry
        self.AR = self.Aref / self.inlet.area
        self.Aliner = self.liner_area_frac * self.Aref
        self.inlet_r = numpy.sqrt(self.inlet.area / numpy.pi)
        self.exit_r = numpy.sqrt(self.exit.area / numpy.pi)
        self.casing_r = numpy.sqrt(self.Aref / numpy.pi)
        self.liner_r = numpy.sqrt(self.Aliner / numpy.pi)
        self.volume = self.Aref * self.length
        # Performance
        self.solve_performance(self.liner_r*2)
        # Check Results 
        self.check_design()


    def solve_canannular(self):
        pass


    def calculate_ref_quantities(self, omega_ref, Pt_loss):
        self.Aref = (self.inlet.W/self.inlet.Pt) * numpy.sqrt((omega_ref * self.inlet.R * self.inlet.Tt) / (2 * Pt_loss)) 
        if self.machine.lower() == "annular":
            if numpy.pi * self.casing_r_outer**2 <= self.Aref:
                # Check if tip radius causes area to be smaller than reference area
                raise ValueError(f"Tip radius is too small. Increase tip radius so that area is less than reference area ({self.Aref}m^2)")
        rhot3 = self.inlet.Pt/(self.inlet.R*self.inlet.Tt)
        self.Vref = self.inlet.W / (rhot3 * self.Aref)
        self.q_ref = 0.5 * rhot3 * self.Vref**2
        self.Mref = self.Vref / numpy.sqrt(self.inlet.gamma * self.inlet.R * self.inlet.Tt)


    def solve_zones(self, phi_PRZ, num_holes_PRZ, diameter_PRZ, num_holes_DIL, phi_SEC=None, num_holes_SEC=None, diameter_SEC=None):
        self.FAR_overall = self.exit.Wf / self.inlet.W
        self.phi_overall = self.FAR_overall / self.FAR_stoichiometric
        primary = dict()
        dilution = dict()
        zones = dict()
        primary["phi"] = phi_PRZ
        primary["Wa"] = self.exit.Wf / (primary["phi"] * self.FAR_stoichiometric)
        primary["added air"] = primary["Wa"]
        primary["Wa/W"] = (primary["Wa"] / self.inlet.W) * 100
        primary["num holes"] = num_holes_PRZ
        zones["primary"] = primary
        if phi_SEC is not None:
            secondary = dict()
            secondary["num holes"] = num_holes_SEC
            secondary["phi"] = phi_SEC
            secondary["Wa"] = self.exit.Wf / (secondary["phi"] * self.FAR_stoichiometric)
            secondary["added air"] = secondary["Wa"] - primary["Wa"]
            secondary["relative addition"] = (secondary["added air"] / self.inlet.W) * 100
            dilution["added air"] = self.inlet.W - secondary["Wa"]
            dilution["Wa"] = dilution["added air"] + secondary["Wa"]
            zones["secondary"] = secondary
        else:
            dilution["added air"] = self.inlet.W - primary["Wa"]
            dilution["Wa"] = dilution["added air"] + primary["Wa"]
        dilution["num holes"] = num_holes_DIL
        dilution["phi"] = self.exit.Wf / dilution["Wa"] / self.FAR_stoichiometric
        dilution["relative addition"] = (dilution["added air"] / self.inlet.W) * 100
        zones["dilution"] = dilution
        # Hole Diameters (Lefebvre Chapter 4)
        self.Vjet = numpy.sqrt(2 * self.Kh * self.inlet.R * self.inlet.Tt)
        self.Aheff = self.Aref / numpy.sqrt(self.omega_cold)
        self.alphas = numpy.array([zones[zone_key]["Wa"]/self.inlet.W/zones[zone_key]["num holes"] for zone_key in zones])
        self.CD = 1.65 * (self.Kh - 1) / numpy.sqrt(4*self.Kh**2 - self.Kh*(2 - self.alphas)**2)
        PRZ_area = (1/4) * numpy.pi * diameter_PRZ**2 * num_holes_PRZ
        if diameter_SEC is not None:
            SEC_area = (1/4) * numpy.pi * diameter_SEC**2 * num_holes_SEC
            DIL_area = (self.Aheff - (self.CD[0]*PRZ_area + self.CD[1]*SEC_area)) / self.CD[2]
            zones["secondary"]["Dh"] = diameter_SEC
        else:
            DIL_area = (self.Aheff - self.CD[0]*PRZ_area) / self.CD[1]
        zones["primary"]["Dh"] = diameter_PRZ
        zones["dilution"]["Dh"] = numpy.sqrt(DIL_area * 4 / numpy.pi / zones["dilution"]["num holes"])
        return zones

    def solve_performance(self, D1):
        self.tau_res = self.length / self.Vref * 1000
        self.OTDF = self.get_OTDF(self.length, D1)
        self.loading = self.get_loading()
        self.intensity = self.get_intensity(self.volume)
        self.eta_comb = self.combustion_efficiency(self.loading)

    def get_OTDF(self, length, D1):
        return 1 - numpy.exp(1 / (self.K_OTDF * (length / D1) * self.omega_cold))

    def get_loading(self):
        # Walsh & Fletcher (F5.7.2)
        return self.inlet.W / (self.volume * ((self.inlet.Pt/101325)**1.8) * 10**(0.00145 * (self.inlet.Tt - 400)))

    def get_intensity(self, volume):
        # Walsh & Fletcher (F5.7.3)
        return (self.exit.Wf * self.LHV * 1e-6) / (volume * (self.inlet.Pt/101325))

    def combustion_efficiency(self, loading):
        # Walsh & Fletcher (F5.7.8)
        return (-5.46974e-10 * loading**5) + (3.97923e-8 * loading**4) - (8.73718e-6 * loading**3) + (3.00007e-4 * loading**2) - (4.568246e-3 * loading) + 99.7

    def sensitivity(self, r_min, r_max, L_min, L_max, num_divisions):
        r_tip_vec = numpy.linspace(r_min, r_max, num_divisions)
        Lcomb_vec = numpy.linspace(L_min, L_max, num_divisions)
        [r_tip, combustor_length] = numpy.meshgrid(r_tip_vec, Lcomb_vec)
        feasible = numpy.full((num_divisions, num_divisions), False)
        r = r_tip.copy()
        r[numpy.pi * r**2 < self.Aref] = numpy.nan
        r_hub = numpy.sqrt(r**2 - self.Aref/numpy.pi)
        OTDF = self.get_OTDF(combustor_length, (r - r_hub))
        theta_i = self.get_intensity(self.Aref * combustor_length)
        feasible[(OTDF >= 0.1) & (OTDF <= 0.25) & (theta_i <= 60)] = True
        # OTDF
        fig, axes = plt.subplots(1, 3, layout="compressed", figsize=(15, 5))
        otdf_contour = axes[0].contourf(r_tip, combustor_length, OTDF, levels=30)
        axes[0].set_title("OTDF") 
        axes[0].set_box_aspect(1)
        fig.colorbar(otdf_contour)
        # Intensity Parameter
        theta_i_contour = axes[1].contourf(r_tip, combustor_length, theta_i, levels=30)
        axes[1].set_title("Intensity Parameter") 
        axes[1].set_box_aspect(1)
        fig.colorbar(theta_i_contour)
        # Feasibility
        feasibility_contour = axes[2].contourf(r_tip, combustor_length, feasible, levels=30)
        axes[2].set_title("Feasibility") 
        axes[2].set_box_aspect(1)
        fig.colorbar(feasibility_contour)
        plt.show()

    def check_design(self):
        all_pass = True
        if self.OTDF > 0.25:
            print(f'FLAG: OTDF = {self.OTDF:.4f} exceeds 0.25. Increase Lcomb or adjust liner sizing.\n')
            all_pass = False
        if self.intensity > 60:
            print(f'FLAG: theta_i = {self.intensity:.2f} MW/(m^3*atm) exceeds 60 SLS limit. Increase volume.\n')
            all_pass = False
        if self.loading > 10:
            print(f'FLAG: theta_L = {self.loading:.4f} exceeds 10 kg/(s*atm^1.8*m^3) SLS stability limit.\n')
            all_pass = False
        if self.tau_res < 3:
            print(f'FLAG: Residence time = {self.tau_res:.3f} ms is below 3 ms minimum. Increase Lcomb.\n')
            all_pass = False
        if self.eta_comb < 95:
            print(f'FLAG: Combustion efficiency = {self.eta_comb:.2f} %% below 95%%. Reduce loading or increase volume.\n')
            all_pass = False
        if self.zones["primary"]["phi"] < 0.8 or self.zones["primary"]["phi"] > 1.3:
            print(f'FLAG: phi_PRZ = {self.zones["primary"]["phi"]:.4f} outside stable ignition range 0.8-1.3.\n')
            all_pass = False
        if all_pass == False:
            raise ValueError("One or more checks failed. Check log.")

    
    def get_results(self):
        results = {
            "thermo": {
                "Inlet Tt": self.inlet.Tt,
                "Exit Tt": self.exit.Tt,
                "Inlet Pt": self.inlet.Pt,
                "Exit Pt": self.exit.Pt,
                "Inlet Mass Flow": self.inlet.W,
                "Fuel Mass Flow": self.exit.Wf,
                "overall FAR": self.FAR_overall,
                "overall phi": self.phi_overall,
                "TR": self.TR,
                "omega cold": self.omega_cold,
                "omega hot": self.omega_hot,
                "omega ref": self.omega_ref,
                "dPt/Pt (target)": self.Pt_loss,
                "dPt/Pt (check from Aref)": self.Pt_loss_check,
                "Vref":  self.Vref,
                "qref":  self.q_ref,
                "Mref": self.Mref,
                "zones": self.zones,
                "OTDF": self.OTDF,
                "Residence time": self.tau_res,
                "intensity": self.intensity,
                "loading": self.loading,
                "Combustion efficiency": self.eta_comb
            },
        }
        match self.machine.lower():
            case "annular":
                results["geometry"] = {
                    "Aref": self.Aref,
                    "Aliner": self.Aliner,
                    "casing outer radius": self.casing_r_outer,
                    "casing inner radius": self.casing_r_inner,
                    "liner outer radius": self.liner_r_outer,
                    "liner inner radius": self.liner_r_inner,
                    "combustor length": self.length,
                    "dl": self.dl,
                    "Volume": self.volume
                }
            case "can":
                results["geometry"] = {
                    "Aref": self.Aref,
                    "Aliner": self.Aliner,
                    "combustor length": self.length,
                    "radii": [self.inlet_r, self.liner_r, self.casing_r, self.exit_r],
                    "Volume": self.volume
                }
        return results


class Turbine:
    def __init__(self, upstream, compressor=None, cycle_parameters=None, component_parameters=None):
        if cycle_parameters != None:
            # CYCLE ANALYSIS
            self.cycle_parameters = cycle_parameters
            self.engine = self.cycle_parameters["engine"]
            self.upstream = upstream
            self.compressor = compressor
            self.e_t = self.cycle_parameters["e"]
            self.mdot_cool = self.compressor.cooling
            self.eta_m = self.cycle_parameters["mechanical efficiency"]
            self.power = abs(self.compressor.power) / self.eta_m
            self.exit_idx = self.cycle_parameters["exit idx"]
            if "M exit" in cycle_parameters:
                M_exit = cycle_parameters["exit M"]
                self.exit.set_statics(M_exit)
            self.cycle_parameters = self.cycle_parameters
            self.solve_exit()
        elif component_parameters != None:
            # COMPONENT DESIGN
            self.design_component(component_parameters)

    # Turbine Cycle Analysis (design-point)
    def solve_exit(self, upstream=None, M_exit=None):
        if upstream != None:
            self.inlet = upstream
        else:
            self.inlet = self.upstream
        self.exit = copy.deepcopy(self.inlet)
        self.exit.idx = self.exit_idx
        self.exit.W = self.inlet.W + self.mdot_cool
        exit_ht = (self.inlet.ht * self.inlet.W - (self.power/self.eta_m)) / self.exit.W
        self.exit.Tt = self.inlet.T_from_H(exit_ht, self.exit.FAR, self.engine.TET, 100)
        self.ER = (self.exit.Tt  / self.inlet.Tt)**(-self.inlet.gamma / ((self.inlet.gamma - 1)*self.e_t))
        self.exit.Pt = self.inlet.Pt / self.ER
        if M_exit is not None:
            self.exit.set_statics(M_exit)

    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        self.flags = self.component_parameters["flags"]
        flow = self.component_parameters["flow"]
        self.material = self.component_parameters["material"]
        self.rpm = self.component_parameters["rpm"] # Must ensure this matches the compressor rpm at each operating condition
        self.omega = self.rpm * 2 * numpy.pi / 60
        self.num_radii = self.component_parameters["number of radii"]
        self.log_path = component_parameters["log path"]
        self.specification = self.component_parameters["specification"]
        self.ER = self.specification["ER"]
        self.power = self.specification["power"]
        self.delta_ht = self.power / self.specification["W"] * 1000
        self.stages = list()
        open(self.log_path, "w").close()
        match flow:
            case "axial":
                self.solve_axial()
            case "radial": 
                self.solve_radial()

    def solve_axial(self):
        # Aerothermal Analysis
        for idx, parameters in enumerate(self.component_parameters["stages"]):
            # Handle the upstream station of each stage
            if idx == 0:
                # First Stage
                W = self.specification["W"]
                Wc = self.specification["ER"]
                Tt = self.specification["Tt"]
                Pt = self.specification["Pt"]
                R = self.specification["R"]
                gamma = self.specification["gamma"]
                Cp = self.specification["Cp"]
                FAR = self.specification["FAR"]
                parameters["upstream"] = Station(W, Tt, Pt, FAR=FAR)
            else:
                # Subsequent stages
                parameters["upstream"] = self.stages[idx - 1].stations[3]
            stage = AxialStage(idx, "turbine", self)
            # Structural Analysis
            if self.component_parameters["flags"]["solve structural"] == True:
                if "material" not in self.component_parameters:
                    raise ValueError("Need to specify material to perform structural analysis.")
                self.material = self.component_parameters["material"]
                stage.solve_structural()
            self.stages.append(stage)

    def solve_radial(self):
        return


    # Cycle method for performing preliminary component design ("specification" portion of the component design parameters)
    # Only call this after performing cycle analysis, NOT component design
    # NOTE: Missing the RPM / Nmech (% design point)
    def get_specification(self):
        specification = {
                "ER": self.ER,
                "power": self.power,
                "polytropic efficiency": self.e_t,
                "W": self.inlet.W,
                "Wc": self.inlet.Wc,
                "Tt": self.inlet.Tt,
                "Pt": self.inlet.Pt,
                "R": self.inlet.R,
                "gamma": self.inlet.gamma,
                "Cp": self.inlet.cp,
                "FAR": self.inlet.FAR
        }
        return specification


    # Report Component Design Results (plots and data)
    def get_results(self):
        if self.flags["plots"]:
            # Velocity Triangles
            plt_idx = 1
            for stage in self.stages:
                for radius_idx in range(stage.num_radii):
                    for station_idx in range(3):
                        stage.stations[station_idx+1].triangles[radius_idx].plot_triangle(stage.num_radii+1, 3, plt_idx)
                        plt_idx += 1
                plt.savefig(f"Stage {stage.idx+1} Velocity Triangles.png")
                plt.clf()
            # Meridional View
            self.r_coords = numpy.array([])
            self.z_coords = numpy.array([])
            for stage_idx, stage in enumerate(self.stages):
                r_coords, z_coords = stage.get_meridional_coordinates()
                if stage.idx > 0:
                    # All axial coordinates of each blade start at 0 --> must shift each new blade row by stage axial spacing and the last axial position of the previous stage's rotor
                    previous_rotor_z, _ = self.stages[stage_idx - 1].rotor.get_axial_coords()
                    z_coords = [z + previous_rotor_z[-2] + stage.stator.axial_spacing for z in z_coords]
                self.r_coords = numpy.append(self.r_coords, r_coords)
                self.z_coords = numpy.append(self.z_coords, z_coords)
            
            plt.scatter(self.r_coords, self.z_coords)
            plt.savefig("Meridional View.png")
            plt.clf()
            
            # Blade Sections
            # NOTE: doing blade sections only makes sense if a 2D Euler solver was used to interate the curvature of each upper surface, lower surface, and camberline of each section at every radius --> skip for now
            '''
            plt.savefig("Blade Sections.png")
            plt.clf()
            '''
        if self.flags["data"]:
            velocity_keys = ["V", "Vax", "Vu", "W", "Wu", "U", "Mabs", "Mrel", "alpha", "beta", "T", "P", "reaction"]
            thermo_keys = ["mdot", "Tt", "T", "Pt", "P"]
            single_geometry_keys = ["rh", "rm", "rt", "area", "stator NOB", "stator solidity", "stator h", "stator H/T", "stator cm", "rotor NOB", "rotor solidity", "rotor h", "rotor H/T", "rotor cm", "axial spacing"]
            radius_geometry_keys = ["stator cax", "stator stagger", "rotor cax", "rotor stagger"]
            if "material" in self.component_parameters:
                pass
            geometry = {
                "radius": {radius_idx: {key: list() for key in radius_geometry_keys} for radius_idx in range(self.num_radii)},
                "single": {key: list() for key in single_geometry_keys}}
            raw_velocities = {radius_idx: {key: list() for key in velocity_keys} for radius_idx in range(self.num_radii)}
            thermo = {key: list() for key in thermo_keys}
            performance = {radius_idx: dict() for radius_idx in range(len(self.stages))}
            for stage in self.stages:
                # Stage Data
                stage_velocities, stage_thermo, stage_geometry, stage_performance = stage.get_data()
                # Thermodynamics
                thermo["mdot"].extend(stage_thermo["mdot"])
                thermo["Tt"].extend(stage_thermo["Tt"])
                thermo["T"].extend(stage_thermo["T"])
                thermo["Pt"].extend(stage_thermo["Pt"])
                thermo["P"].extend(stage_thermo["P"])
                # Geometry
                geometry["single"]["rh"].extend(stage_geometry["single"]["rh"])
                geometry["single"]["rm"].extend(stage_geometry["single"]["rm"])
                geometry["single"]["rt"].extend(stage_geometry["single"]["rt"])
                geometry["single"]["area"].extend(stage_geometry["single"]["area"])
                geometry["single"]["stator NOB"].extend(stage_geometry["single"]["stator NOB"])
                geometry["single"]["stator cm"].extend(stage_geometry["single"]["stator cm"])
                geometry["single"]["stator solidity"].extend(stage_geometry["single"]["stator solidity"])
                geometry["single"]["stator h"].extend(stage_geometry["single"]["stator h"])
                geometry["single"]["stator H/T"].extend(stage_geometry["single"]["stator H/T"])
                geometry["single"]["rotor NOB"].extend(stage_geometry["single"]["rotor NOB"])
                geometry["single"]["rotor cm"].extend(stage_geometry["single"]["rotor cm"])
                geometry["single"]["rotor solidity"].extend(stage_geometry["single"]["rotor solidity"])
                geometry["single"]["rotor h"].extend(stage_geometry["single"]["rotor h"])
                geometry["single"]["rotor H/T"].extend(stage_geometry["single"]["rotor H/T"])
                geometry["single"]["axial spacing"].extend(stage_geometry["single"]["axial spacing"])
                performance[stage.idx] = stage_performance
                if "material" in self.component_parameters:
                    pass
                # Velocities
                for radius_idx in range(stage.num_radii):
                    raw_velocities[radius_idx]["V"].extend(stage_velocities[radius_idx]["V"])
                    raw_velocities[radius_idx]["Vax"].extend(stage_velocities[radius_idx]["Vax"])
                    raw_velocities[radius_idx]["Vu"].extend(stage_velocities[radius_idx]["Vu"])
                    raw_velocities[radius_idx]["W"].extend(stage_velocities[radius_idx]["W"])
                    raw_velocities[radius_idx]["Wu"].extend(stage_velocities[radius_idx]["Wu"])
                    raw_velocities[radius_idx]["U"].extend(stage_velocities[radius_idx]["U"])
                    raw_velocities[radius_idx]["Mabs"].extend(stage_velocities[radius_idx]["Mabs"])
                    raw_velocities[radius_idx]["Mrel"].extend(stage_velocities[radius_idx]["Mrel"])
                    raw_velocities[radius_idx]["alpha"].extend(stage_velocities[radius_idx]["alpha"])
                    raw_velocities[radius_idx]["beta"].extend(stage_velocities[radius_idx]["beta"])
                    raw_velocities[radius_idx]["T"].extend(stage_velocities[radius_idx]["T"])
                    raw_velocities[radius_idx]["P"].extend(stage_velocities[radius_idx]["P"])
                    raw_velocities[radius_idx]["reaction"].extend(stage_velocities[radius_idx]["reaction"])
                    geometry["radius"][radius_idx]["stator stagger"].extend(stage_geometry["radius"][radius_idx]["stator stagger"])
                    geometry["radius"][radius_idx]["stator cax"].extend(stage_geometry["radius"][radius_idx]["stator cax"])
                    geometry["radius"][radius_idx]["rotor cax"].extend(stage_geometry["radius"][radius_idx]["rotor cax"])
                    geometry["radius"][radius_idx]["rotor stagger"].extend(stage_geometry["radius"][radius_idx]["rotor stagger"])
            thermo = pandas.DataFrame(thermo).T
            single_geometry = pandas.DataFrame(geometry["single"]).T
            performance = pandas.DataFrame(performance)
            structured_aero = pandas.DataFrame([])
            with pandas.ExcelWriter("turbine.xlsx") as writer:
                # Write all station data for each radius (table of all properties for each radius)
                structured_aero.to_excel(writer, sheet_name="velocities")
                start_row = 0
                for radius_idx in range(self.num_radii):
                    radius_data = pandas.DataFrame(raw_velocities[radius_idx]).T
                    radius_data.insert(0, f"radius {radius_idx}", velocity_keys)
                    radius_data.to_excel(writer, sheet_name="velocities", startrow=start_row, index=False)
                    start_row += len(radius_data) + 2
                thermo.to_excel(writer, sheet_name="thermo", index=True)
                performance.to_excel(writer, sheet_name="performance", header=[f"Stage {idx}" for idx in range(len(self.stages))], index=True)
                single_geometry.to_excel(writer, sheet_name="geometry", index=True)
                # Separate geometry data with blank lines
                start_row = len(single_geometry) + 3
                for radius_idx in range(self.num_radii):
                    radius_data = pandas.DataFrame(geometry["radius"][radius_idx]).T
                    radius_data.insert(0, f"radius {radius_idx}", radius_geometry_keys)
                    radius_data.to_excel(writer, sheet_name="geometry", startrow=start_row, index=False)
                    start_row += len(radius_data) + 3

    def write_log(self, message):
        with open(self.log_path, "a") as f:
            f.write(message + "\n")

# Velocity Triangle for axial turbomachines
class VelocityTriangle:
    def __init__(self, label, radius, omega, Vu, Vm, alpha, flow:str="axial", station=None, Mabs=None, Mrel=None):
        self.label = label
        self.radius = radius
        self.omega = omega
        self.U = self.radius * self.omega
        self.alpha = alpha
        self.Vu = Vu

        # Absolute & Relative Velocities
        match flow:
            case "axial":
                self.Vr = 0
                self.Vax = Vm
                self.V = numpy.sqrt(self.Vu**2 + self.Vax**2)
                self.Wax = self.Vax
                self.Wu = self.Vu - self.U
                if self.Wu == 0:
                    self.W = 0
                else:
                    self.W = numpy.sqrt(self.Wu**2 + self.Vax**2)
                self.beta = numpy.atan(self.Wu / self.Wax)
            case "radial":
                self.Vax = 0
                self.Vr = Vm
                self.V = numpy.sqrt(self.Vu**2 + self.Vr**2)
                self.Wr = self.Vr
                self.Wu = self.Vu - self.U
                if self.Wu == 0:
                    self.W = 0
                else:
                    self.W = numpy.sqrt(self.Wu**2 + self.Wr**2)
                self.beta = numpy.atan(self.Wu / self.Wr)

        # Mach Numbers
        self.Mabs = Mabs
        self.Mrel = Mrel

        self.set_station(station)

    @property
    def Mabs(self): return self.get_Mabs()

    @Mabs.setter
    def Mabs(self, value): self._Mabs = value

    def get_Mabs(self): 
        if self.station is None: return None
        else:
            return self.V / numpy.sqrt(self.station.gamma * self.station.R * self.station.T)

    @property
    def Mrel(self): return self.get_Mrel()

    @Mrel.setter
    def Mrel(self, value): self._Mrel = value

    def get_Mrel(self): 
        if self.station is None: return None
        else:
            return self.W / numpy.sqrt(self.station.gamma * self.station.R * self.station.T)

    
    def plot_triangle(self, num_rows, num_columns, plt_idx):
        # Absolute Velocities
        plt.subplot(num_rows, num_columns, plt_idx)
        plt.arrow(0, 0, self.Vax, 0, width=2, fc="blue") # Vax
        plt.arrow(0, 0, self.Vax, self.Vu, width=2, fc='red') # V
        plt.arrow(self.Vax, 0, 0, self.Vu, width=1.5, linestyle='--', fc='red') # Vu
        
        # Relative Velocities
        plt.arrow(0, 0, self.Vax, self.Wu, width=2, fc='blue') # W
        plt.arrow(self.Vax, 0, 0, self.Wu, width=1.5, linestyle='--', fc='blue') # Wu
        
        # Wheel Velocity
        plt.arrow(self.Vax, self.Wu, 0, self.U, width=2.5, fc="brown")
   
        plt.title("Velocity Triangle", fontsize=12)
        plt.xlabel('Axial Velocity [m/s]')
        plt.ylabel('Tangential Velocity [m/s]')
        plt.legend(loc="best")

    def set_station(self, station):
        self.station = station
        if station is not None:
            self.T = self.station.Tt - self.V**2/self.station.cp
            self.P = self.station.Pt * (self.T / self.station.Tt)**(self.station.gamma/(self.station.gamma - 1))


# Stations for axial turbomachines (adds radii and velocity triangles to the engine-flow stations)
class AxialStation(Station):
    def __init__(self, idx, W, Tt, Pt, omega, mid:VelocityTriangle, num_radii=None, FAR=None, M=None):
        self.idx = idx
        self.mid = mid
        self.omega = omega
        self.num_radii = num_radii
        self.triangles = list()
        super().__init__(W, Tt, Pt, FAR=FAR, M=M, idx=idx)
        self.mid.set_station(self)
        

    def set_statics(self, M=None):
        if M is not None:
            self.M = M
        [_, Tt_T, Pt_P, _, _] = isentropic(self.M, self.gamma, lookup_key="M")
        self.T = (1 / Tt_T) * self.Tt
        self.h = self.T * self.cp
        self.P = (1 / Pt_P) * self.Pt
        self.V = self.M * numpy.sqrt(self.gamma * self.R * self.T)
        self.rho = self.P / (self.R * self.T)
        self.area = self.W / (self.rho * self.mid.Vax) # Calculate area based on the axial velocity since the velocity has a tangential component
        self.rhub = self.mid.radius - self.area/(4*numpy.pi*self.mid.radius)
        self.rtip = self.mid.radius + self.area/(4*numpy.pi*self.mid.radius)
        
    
    # Solve velocity triangles at every radius along the blade
    def define_velocity_triangles(self, num_radii=None):
        self.triangles.clear()
        if num_radii is not None:
            self.num_radii = num_radii
        self.radii = list(numpy.linspace(self.rhub, self.rtip, self.num_radii, endpoint=True, dtype=float))
        for idx, radius in enumerate(self.radii):
            Vu = (self.mid.Vu * self.mid.radius) / radius # Free Vortex Equation
            alpha = numpy.atan(Vu / self.mid.Vax)
            label = f"{idx+1} / {num_radii}"
            self.triangles.append(VelocityTriangle(label, radius, self.omega, Vu, self.mid.Vax, alpha, station=self, flow="axial"))

            
    def plot_triangles(self):
        for triangle in self.triangles: 
            triangle.plot_triangle


# General axial-stage object to be used for turbines & compressors (handles stage calculations, not be used outside of component classes)
class AxialStage:
    def __init__(self, idx, machine, component):
        self.idx = idx
        self.machine = machine
        self.component = component
        self.component_parameters = self.component.component_parameters
        match self.machine.lower():
            case "turbine":
                # AXIAL TURBINE
                self.stage_parameters = self.component_parameters["stages"][idx]
                self.solve_turbine()
            case "compressor": 
                # AXIAL COMPRESSOR
                self.stage_parameters = self.component_parameters["stages"][idx]
                self.solve_compressor()

    def solve_turbine(self):
        # Load in stage parameters
        self.aerodynamics = self.stage_parameters["aerodynamics"]
        self.geometry = self.stage_parameters["geometry"]
        self.upstream = self.stage_parameters["upstream"]
        self.num_radii = self.component_parameters["number of radii"]
        self.omega = self.component.rpm * (2*numpy.pi / 60)
        self.efficiency = self.component_parameters["specification"]["polytropic efficiency"]
        self.phi = self.aerodynamics["flow coefficient"]
        self.psi = self.aerodynamics["loading coefficient"]
        loss_coefficient = self.aerodynamics["loss coefficient"]
        M2m = self.aerodynamics["M2m"]
        U3m = self.aerodynamics["U3m"]
        Vu1m = self.aerodynamics["Vu1m"]
        Vax2_Vax1 = self.aerodynamics["Vax climb stator"]
        Vax3_Vax2 = self.aerodynamics["Vax climb rotor"]
        Rm2_Rm1 = self.geometry["rm climb rate stator"]
        Rm3_Rm2 = self.geometry["rm climb rate rotor"]
        AR_stator = self.geometry["AR stator"]
        AR_rotor = self.geometry["AR rotor"]
        zweiffel = self.geometry["Zweiffel"]

        # Check for cooling parameters
        if "cooling" in self.stage_parameters:
            self.cooling = self.stage_parameters["cooling"]

        # Ensure odd number of radii (must have a "mid-radius")
        if self.num_radii % 2 == 0 or self.num_radii < 3: raise ValueError("Number of radii per blade must be odd and greater than 3.")

        # Radii & Axial Velocities
        Rm3 = U3m / self.omega
        Rm2 = Rm3 / Rm3_Rm2
        Vax3 = U3m * self.phi
        Vax2 = Vax3 / Vax3_Vax2
        if self.idx == 0:
            # First Stage
            Rm1 = Rm2 / Rm2_Rm1
            Vax1 = Vax2 / Vax2_Vax1
        else:
            # Subsequent Stages
            Rm1 = self.upstream.radii[-1]
            Vax1 = self.upstream.mid.Vax

        # Meanline and Radial Calculations (Velocity Triangles)
        # Station 1
        W1 = self.upstream.W
        Tt1 = self.upstream.Tt
        Pt1 = self.upstream.Pt
        alpha1 = numpy.atan(Vu1m / Vax1)
        mid1 = VelocityTriangle("station 1 mid", Rm1, 0, Vu1m, Vax1, alpha1, flow="axial")
        s1 = AxialStation(1, W1, Tt1, Pt1, 0, mid=mid1, num_radii=self.num_radii)
        s1.T = s1.Tt - s1.mid.V**2/(2*s1.cp)
        s1.M = numpy.sqrt((2/(s1.gamma - 1)) * ((s1.Tt/s1.T) - 1))
        s1.set_statics()
        s1.define_velocity_triangles(self.num_radii)

        # Station 2
        s2 = copy.deepcopy(s1)
        s2.idx = 2
        s2.omega = self.omega
        s2.Pt = s1.Pt - loss_coefficient*(s1.Pt - s1.P)
        T2 = s2.Tt / (1 + (s2.gamma - 1)/2 * M2m**2)
        V2 = M2m * numpy.sqrt(s2.gamma * s2.R * T2)
        alpha2 = numpy.acos(Vax2 / V2)
        Vu2 = V2 * numpy.sin(alpha2)
        s2.mid = VelocityTriangle("station 2 mid", Rm2, self.omega, Vu2, Vax2, alpha2, flow="axial")
        s2.mid.set_station(s2)
        s2.set_statics(M2m)
        s2.define_velocity_triangles()

        # Station 3
        s3 = copy.deepcopy(s2)
        s3.idx = 3
        s3.omega = self.omega
        self.design_delta_ht = self.psi * (Rm3*self.omega)**2
        s3.Tt = s2.Tt - self.design_delta_ht/s2.cp
        s3.Pt = s2.Pt * (s3.Tt/s2.Tt)**(s3.gamma/(self.efficiency*(s3.gamma - 1)))
        Vu3 = (Rm2*self.omega*Vu2 - self.design_delta_ht) / (Rm3*self.omega) # Euler Turbine Equation
        alpha3 = numpy.atan(Vu3/Vax3)
        s3.mid = VelocityTriangle("station 3 mid", Rm3, self.omega, Vu3, Vax3, alpha3, flow="axial")
        s3.mid.set_station(s3)
        s3.T = s3.Tt - s3.mid.V**2/(2*s3.cp)
        s3.M = numpy.sqrt((2/(s3.gamma - 1)) * ((s3.Tt/s3.T) - 1))
        s3.set_statics()
        s3.define_velocity_triangles()

        # Store stations in dictionary object
        self.stations = {1: s1, 2: s2, 3: s3}

        # Blade Geometry & Cooling
        self.stator = BladeGeometry(machine="turbine", flow="axial", stage=self, blade="stator", parameters={"AR": AR_stator, "zweiffel": zweiffel})
        self.rotor = BladeGeometry(machine="turbine", flow="axial", stage=self, blade="rotor", parameters={"AR": AR_rotor, "zweiffel": zweiffel})
        self.axial_spacing = 1.5 * self.stator.cax[0]

        if "cooling" in self.stage_parameters:
            self.total_mdot_cool = self.stator.mdot_cool + self.rotor.mdot_cool # Total Stage Cooling

        # Degrees of Reaction (DoR)
        self.DoRs = list()
        for radius_idx in range(self.num_radii):
            self.DoRs.append(self.get_DoR(radius_idx, machine="turbine"))

        # Deflections
        self.rotor_deflections = list()
        self.stator_deflections = list()
        for radius_idx in range(self.component.num_radii):
            self.stator_deflections.append(self.get_deflection("stator", radius_idx, self.stations[1], self.stations[2]))
            self.rotor_deflections.append(self.get_deflection("rotor", radius_idx, self.stations[2], self.stations[3]))

        # Performance 
        self.power = self.stations[1].W * (self.stations[3].ht - self.stations[1].ht)
        self.AN2 = self.stations[3].area * self.component.rpm**2 / 1e6
        self.delta_ht = (self.stations[1].ht - self.stations[3].ht) / 1000
        self.ER = self.stations[1].Pt / self.stations[3].Pt
        self.running_ER = numpy.prod(numpy.append(numpy.array([stage.ER for stage in self.component.stages]), self.ER))
        self.work_split = self.delta_ht / (self.component.delta_ht/1000)
        self.running_work_split = numpy.prod(numpy.append(numpy.array([stage.work_split for stage in self.component.stages]), self.work_split))
        self.capacity = self.upstream.W * numpy.sqrt(self.upstream.Tt / Station.Tref) / (self.upstream.Pt / Station.Pref)

        # Check Results
        valid_design = True
        self.aerodynamics, self.thermo, self.geometry, self.performance = self.get_data()
        betas = list()
        for key in self.aerodynamics:
            betas.extend(self.aerodynamics[key]["beta"])
        if any(DoR < 0 for DoR in self.DoRs):
            print("Design Error. Check log")
            self.component.write_log(f"Stage {self.idx}: One or more Degree of Reactions are negative")
        if any(deflection > (130*numpy.pi/180) for deflection in self.stator_deflections):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Stator Deflections are greater than 130 degrees")
        if any(deflection > (130*numpy.pi/180) for deflection in self.rotor_deflections):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Rotor Deflections are greater than 130 degrees")
        if any(abs(beta) > 72 for beta in betas):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Relative Flow Angles (Beta) are greater than 72 degrees")
        if self.stations[3].triangles[-1].Mrel > 1.4:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Rotor tip Relative Mach Number exceeds 1.4")
        if self.idx == 0 and self.AN2 > 20:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: AN^2 exceeds 20E6")
        if self.idx > 0 and self.AN2 > 40:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: AN^2 exceeds 40E6")
        if valid_design == False:
            print("Design Error. Check log")

    
    def solve_compressor(self):
        # Load in stage parameters
        self.num_radii = self.component_parameters["number of radii"]
        efficiency = self.component_parameters["specification"]["polytropic efficiency"]
        dTt = self.stage_parameters["dTt"]
        upstream = self.stage_parameters["upstream"]
        loss_coefficient = self.stage_parameters["aerodynamics"]["loss coefficient"]
        alpha3m = numpy.deg2rad(self.stage_parameters["aerodynamics"]["exit alpha"])
        Vax2_Vax1 = self.stage_parameters["aerodynamics"]["Vax climb rotor"]
        Vax3_Vax2 = self.stage_parameters["aerodynamics"]["Vax climb stator"]
        blade_loss = self.stage_parameters["aerodynamics"]["blade loss"]
        Rm2_Rm1 = self.stage_parameters["geometry"]["rm climb rate stator"]
        Rm3_Rm2 = self.stage_parameters["geometry"]["rm climb rate rotor"]
        solidity_rotor = self.stage_parameters["geometry"]["stator solidity"]
        solidity_stator = self.stage_parameters["geometry"]["rotor solidity"]
        NOB_stator = self.stage_parameters["geometry"]["stator NOB"]
        NOB_rotor = self.stage_parameters["geometry"]["rotor NOB"]
        self.delta_ht = dTt * upstream.cp

        # Radii & Axial Velocities
        if self.idx == 0:
            # First Stage
            alpha1 = self.component_parameters["specification"]["alpha"]
            area1 = upstream.area
            Rt1 = self.component.U1t / self.component.omega
            Rh1 = numpy.sqrt(Rt1**2 - (area1/numpy.pi))
            W1 = upstream.W
            Vax1 = upstream.V
            Rm1 = (Rt1 - Rh1) / 2 + Rh1
        else:
            # Subsequent Stages
            Rm1 = upstream.mid.radius
            Vax1 = upstream.mid.Vax
            alpha1 = upstream.mid.alpha
        Rm2 = Rm2_Rm1 * Rm1
        Rm3 = Rm3_Rm2 * Rm2
        Vax2 = Vax2_Vax1 * Vax1
        Vax3 = Vax3_Vax2 * Vax2
        
        # Meanline and Radial Calculations (Velocity Triangles)
        # Station 1
        W1 = upstream.W
        Tt1 = upstream.Tt
        Pt1 = upstream.Pt
        Vu1m = upstream.V * alpha1
        mid1 = VelocityTriangle("station 1 mid", Rm1, self.component.omega, Vu1m, Vax1, alpha1, flow="axial")
        s1 = AxialStation(1, W1, Tt1, Pt1, self.component.omega, mid=mid1, num_radii=self.component.num_radii)
        s1.T = s1.Tt - s1.mid.V**2/(2*s1.cp)
        s1.M = numpy.sqrt((2/(s1.gamma - 1)) * ((s1.Tt/s1.T) - 1))
        s1.set_statics()
        s1.define_velocity_triangles(self.component.num_radii)

        # Station 2
        s2 = copy.deepcopy(s1)
        s2.idx = 2
        Vu2 = (self.delta_ht - Rm1*self.component.omega*s1.mid.Vu) / (Rm3*self.component.omega) # Euler Turbine Equation
        alpha2 = numpy.atan(Vu2/Vax2)
        s2.mid = VelocityTriangle("station 2 mid", Rm2, self.component.omega, Vu2, Vax2, alpha2, flow="axial")
        s2.Tt = s1.Tt + dTt
        s2.T = s2.Tt - s2.mid.V**2/(2*s2.cp)
        Ttrel1 = s1.T + (s1.mid.W**2 / (2 * s1.cp))
        Ttrel2 = s2.T + (s2.mid.W**2 / (2 * s2.cp))
        Ptrel1 = s1.P * (Ttrel1 / s1.T)**(s1.gamma/(s1.gamma-1))
        Ptrel2_ideal = Ptrel1 * (Ttrel2 / Ttrel1)**(s2.gamma/(s2.gamma-1))
        Ptrel2 = Ptrel2_ideal - blade_loss * (Ptrel1 - s1.P)
        s2.P = Ptrel2 * (s2.T / Ttrel2)**(s2.gamma/(s2.gamma-1))
        s2.Pt = s1.Pt * (s2.Tt / s1.Tt)**(s2.gamma/(efficiency*(s2.gamma-1)))
        self.PR = s2.Pt / s1.Pt
        s2.mid.set_station(s2)
        s2.M = numpy.sqrt((2/(s2.gamma - 1)) * ((s2.Tt / s2.T) - 1))
        s2.set_statics()
        s2.define_velocity_triangles()

        # Station 3
        s3 = copy.deepcopy(s2)
        s3.idx = 3
        s3.Pt = s2.Pt - loss_coefficient*(s2.Pt - s2.P)
        Vu3 = numpy.tan(alpha3m) * Vax3
        V3 = Vax3 / numpy.cos(alpha3m) 
        M3m = V3 / numpy.sqrt(s2.gamma * s2.R * s2.T)
        s3.mid = VelocityTriangle("station 3 mid", Rm3, self.component.omega, Vu3, Vax3, alpha3m, flow="axial")
        s3.mid.set_station(s3)
        s3.set_statics(M3m)
        s3.define_velocity_triangles()

        # Store stations in dictionary object
        self.stations = {1: s1, 2: s2, 3: s3}

        # Blade Geometries
        self.rotor = BladeGeometry(machine="compressor", flow="axial", stage=self, blade="rotor", parameters={"solidity": solidity_rotor, "NOB": NOB_rotor})
        self.stator = BladeGeometry(machine="compressor", flow="axial", stage=self, blade="stator", parameters={"solidity": solidity_stator, "NOB": NOB_stator})
        self.axial_spacing = 0.25 * self.rotor.cax[0]

        # Degrees of Reaction (DoR)
        self.DoRs = list()
        for radius_idx in range(self.component.num_radii):
            self.DoRs.append(self.get_DoR(radius_idx, machine="compressor"))

        # Deflections
        self.rotor_deflections = list()
        self.stator_deflections = list()
        for radius_idx in range(self.component.num_radii):
            self.rotor_deflections.append(self.get_deflection("rotor", radius_idx, self.stations[1], self.stations[2]))
            self.stator_deflections.append(self.get_deflection("stator", radius_idx, self.stations[2], self.stations[3]))

        # DeHaller Numbers
        self.rotor_dehallers = list()
        self.stator_dehallers = list()
        for radius_idx in range(self.component.num_radii):
            self.rotor_dehallers.append(self.get_dehaller(radius_idx, "rotor"))
            self.stator_dehallers.append(self.get_dehaller(radius_idx, "stator"))

        # Diffusion Numbers
        self.rotor_diffusions = list()
        self.stator_diffusions = list()
        for radius_idx in range(self.component.num_radii):
            self.rotor_diffusions.append(self.get_diffusion(radius_idx, "rotor"))
            self.stator_diffusions.append(self.get_diffusion(radius_idx, "stator"))

        # Performance Parameters
        self.phi = self.stations[2].mid.Vax / self.stations[2].mid.U
        self.psi = self.delta_ht / self.stations[2].mid.U**2 
        self.power = self.stations[1].W * (self.stations[3].ht - self.stations[1].ht)
        self.AN2 = self.stations[3].area * self.component.rpm**2 / 1e6
        self.PR = self.stations[3].Pt / self.stations[1].Pt
        self.running_PR = numpy.prod(numpy.append(numpy.array([stage.PR for stage in self.component.stages]), self.PR))
        self.work_split = self.delta_ht / self.component.delta_ht
        self.running_work_split = numpy.sum(numpy.append(numpy.array([stage.work_split for stage in self.component.stages]), self.work_split))
        self.capacity = upstream.W * numpy.sqrt(upstream.Tt / Station.Tref) / (upstream.Pt / Station.Pref)

        # Check Results
        valid_design = True
        self.aerodynamics, self.thermo, self.geometry, self.performance, self.checks = self.get_data()
        alphas = list()
        betas = list()
        for key in self.aerodynamics:
            alphas.extend(self.aerodynamics[key]["alpha"])
            betas.extend(self.aerodynamics[key]["beta"])
        if any(abs(alpha) > 68 for alpha in alphas):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Absolute Flow Angle (Alpha) magnitudes exceed 68 degrees")
        if any(abs(beta) > 68 for beta in betas):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Relative Flow Angle (Beta) magnitudes exceed 68 degrees")
        if self.psi < 0.2 or self.psi > 0.65:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Loading Coefficient out of bounds (0.2 to 0.65)")
        if self.phi < 0.4 or self.phi > 0.6:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Flow Coefficient out of bounds (0.4 to 0.6)")
        if any(DoR < 0 or DoR > 1 for DoR in self.DoRs):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Degree of Reactions are not between 0 and 1")
        if any(deflection > (130*numpy.pi/180) for deflection in self.rotor_deflections):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Rotor Deflections are greater than 130 degrees")
        if any(deflection > (130*numpy.pi/180) for deflection in self.stator_deflections):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Stator Deflections are greater than 130 degrees")
        if any(dehaller_num < 0.72 for dehaller_num in self.rotor_dehallers):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Rotor DeHaller Numbers are below 0.72 (raise Vax climb)")
        if any(dehaller_num < 0.72 for dehaller_num in self.stator_dehallers):
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: One or more Stator DeHaller Numbers are below 0.72 (raise Vax climb)")
        if numpy.mean(self.rotor_diffusions) >= 0.45:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Average Rotor Diffusion Number is above 0.45")
        if numpy.mean(self.stator_diffusions) >= 0.45:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Average Stator Diffusion Number is above 0.45")
        if self.stations[2].triangles[-1].Mrel > 1.4:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: Rotor tip Relative Mach Number exceeds 1.4")
        if self.idx == 0 and self.AN2 > 20:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: AN^2 exceeds 20E6")
        if self.idx > 0 and self.AN2 > 40:
            valid_design = False
            self.component.write_log(f"Stage {self.idx}: AN^2 exceeds 40E6")
        if valid_design == False:
            print("Design Error. Check log")


    def solve_structural(self):
        # Read material properties
        self.material = self.component_parameters["material"]
        self.design_stress = self.material["design stress"] * 10**6 # Pa
        self.density = self.material["density"]
        self.k = self.material["conductivity"]
        self.nu = self.material["poisson ratio"]
        self.Ah = self.component_parameters["stages"][self.idx]["geometry"]["root area"] * 10**-6 
        rel_web_thicknesses = self.component_parameters["stages"][self.idx]["geometry"]["web relative thicknesses"]
        rel_bore_width = self.component_parameters["stages"][self.idx]["geometry"]["relative bore width"]
        rel_bore_thickness = self.component_parameters["stages"][self.idx]["geometry"]["relative bore thickness"]
        rel_shaft_radius = self.component_parameters["stages"][self.idx]["geometry"]["relative shaft radius"]
        match self.machine.lower():
            case "turbine":
                s_in = self.stations[2]
                Pref = self.component_parameters["stages"][self.idx]["packing"]["pressure"]
                Tref = self.component_parameters["stages"][self.idx]["packing"]["temperature"]
            case "compressor":
                s_in = self.stations[1]
                Pref = s_in.Pt
                Tref = s_in.Tt
        # Blade time til failure
        self.centrifugal_stress = (self.AN2 * 10**6) * (self.density * numpy.pi / 3600) * ( 1 + self.rotor.taper_ratio) # Blade Root
        self.blade_life = self.time_til_fracture(self.centrifugal_stress/1e6, s_in.Tt)
        # Disk Life
        Wr = 1.1 * self.rotor.cax[0]
        self.hr = copy.deepcopy(Wr)
        r_r = s_in.rhub - self.hr
        self.rim_stress = (self.centrifugal_stress * self.rotor.NOB * self.Ah) / (2 * numpy.pi * s_in.rhub * Wr)
        bore_thickness = rel_bore_thickness * Wr
        bore_width = rel_bore_width * Wr
        shaft_radius = rel_shaft_radius * r_r
        bore_radius = shaft_radius - bore_thickness
        if shaft_radius < bore_thickness:
            raise ValueError("Bore radius negative. Increase shaft radius and/or decrease bore thickness.")
        web_thicknesses = numpy.array(rel_web_thicknesses) * Wr
        web_radii = numpy.array([(r_r - shaft_radius)/len(web_thicknesses) * idx + shaft_radius for idx in range(len(web_thicknesses))])
        self.inner_radii = numpy.array([bore_radius] + web_radii.tolist() + [r_r])
        self.widths = numpy.array([bore_width] + web_thicknesses.tolist() + [Wr])
        # Thermal Analysis
        E, alpha, theta, self.Tm = self.thermal_analysis(Tref, Pref, self.inner_radii, s_in)
        # Ring Element Method
        self.ring_element_method(self.inner_radii, self.widths, E, alpha, theta)
        self.disk_t_rupture = self.time_til_fracture(self.sigma_vm/1e6, self.Tm) # hours
        self.disk_life = self.disk_t_rupture.min() # the disk fails where it is weakest
        # Checks
        self.critical_stress = self.sigma_vm[self.disk_t_rupture.argmin()]
        self.pass_fails = self.check_disk_yield(self.Tm, self.sigma_vm)


    def thermal_analysis(self, Tref, Pref, inner_radii, s_in):
        from pyaero.propulsion.thermal import RotorMesh, ThermalDisk2D

        match self.machine.lower():
            # Thermal Analysis
            case "turbine":
                h_rim = self.rotor.convection_coefficient
                radii = numpy.concatenate((numpy.array(inner_radii), numpy.array([s_in.rhub])))
                rotormesh = RotorMesh(self.widths, radii, min_div=3, num_horizontal=8)
                disk = ThermalDisk2D(rotormesh, Tref, Pref, s_in.Tt, h_rim, self.omega, s_in.cp, self.k, relax=1.9, tol=1e-6, max_iter=20000)
                # Hollow Cylinder Approximation (LOW FIDELITY)
                # Ti = Tref - (Tref - s_in.Tt) * numpy.log(inner_radii / inner_radii[0]) / (numpy.log(inner_radii[-1] / inner_radii[0]) + self.k / (h_rim * inner_radii[0]))
                Ti = disk.get_temperature_at_radius(inner_radii)
                Tm = numpy.array([(Ti[idx+1]-Ti[idx])/2 + Ti[idx] for idx in range(len(Ti)-1)] + [Ti[-1]])
            case "compressor":
                Tm = numpy.full(len(inner_radii), Tref)
        theta = Tm - Ti[0]
        E = self.disk_E(theta) * 10**9
        alpha = self.disk_alpha(theta)
        return E, alpha, theta, Tm


    def ring_element_method(self, inner_radii, widths, E, alpha, theta):
        self.sigma_h = numpy.array(list())
        self.sigma_r = numpy.array(list())
        tolerance = 1e-6
        max_iterations = 20
        sigma_bore = 1e8
        sigma_bore_prev = None
        err_prev = None
        ### Iterate to find stress distribution ###
        for _ in range(max_iterations):
            sigma_h = [sigma_bore]
            sigma_r = [0.0]
            for idx in range(len(inner_radii) - 1):
                sigma_hi = sigma_h[-1]
                sigma_ri = sigma_r[-1]
                Si = sigma_hi + sigma_ri
                Di = sigma_hi - sigma_ri
                So = Si - (1+self.nu)*(self.density*self.omega**2)/2 * (inner_radii[idx+1]**2 - inner_radii[idx]**2)
                Do = Di*(inner_radii[idx]**2/inner_radii[idx+1]**2) - (1-self.nu)*(self.density*self.omega**2)/4 * (inner_radii[idx]**4/inner_radii[idx+1]**2 - inner_radii[idx+1]**2)
                sigma_ho = (So + Do) / 2
                sigma_ro = (So - Do) / 2
                delta_sigma_r = sigma_ro * (widths[idx]/widths[idx+1] - 1)
                delta_sigma_h = ((sigma_ho - self.nu*sigma_ro)*(E[idx+1]/E[idx] - 1) + E[idx+1]*(alpha[idx]*theta[idx] - alpha[idx+1]*theta[idx+1]) + self.nu*delta_sigma_r)
                sigma_h.append(sigma_ho + delta_sigma_h)
                sigma_r.append(sigma_ro + delta_sigma_r)
            err = (sigma_r[-1] - self.rim_stress) / abs(self.rim_stress)
            # Secant Method Update of Bore Stress
            if abs(err) < tolerance:
                break
            if err_prev is None:
                new_bore = 1.1 * sigma_bore
            else:
                new_bore = sigma_bore - err * (sigma_bore - sigma_bore_prev) / (err - err_prev)
            sigma_bore_prev = sigma_bore
            err_prev = err
            sigma_bore = new_bore
        else:
            raise RuntimeError(f"Disk solve did not converge (error {err:.2e})")
        ### Iteration End ###
        self.sigma_h = numpy.array(sigma_h)
        self.sigma_r = numpy.array(sigma_r)
        self.tau = self.get_torsional_stress(inner_radii, widths)
        self.sigma_vm = self.von_Mises(self.sigma_h, self.sigma_r, self.tau) 

    def time_til_fracture(self, stress, temperature):
        match self.material["name"]:
            case "CMSX-4":
                y = self.material["y"]
                x = self.material["x"]
                LMP = lambda stress: numpy.polyval(numpy.polyfit(x, y, 3), stress) 
                t = 10**(LMP*(1000/temperature) - 20) # hrs
            case "Inconel 718":
                # Source: https://www.tms.org/Superalloys/10.7449/1991/Superalloys_1991_519_536.pdf
                t = 10**(161.73 - 193.662*numpy.log10(stress) + 88.117*numpy.log10(stress)**2 - 12.807*numpy.log10(stress)**3 - 0.01052*temperature*numpy.log10(stress))
        return t

    def disk_E(self, T):
        match self.material["name"]:
            case "CMSX-4":
                # Source: https://doi.org/10.3390/cryst11020152
                s11 = (7.90e-3 + 2.58e-6 * T + 2.10e-6 * numpy.exp(6.71e-6 * T))
                return 1 / s11  # GPa
            case "Inconel 718":
                # Source: https://www.engineersedge.com/materials/inconel_718_modulus_of_elasticity_table_13562.htm
                return 208.0 - 0.073 * (T - 273.15) 


    def disk_alpha(self, T):
        match self.material["name"]:
            case "CMSX-4":
                # Source (ResearchGate): https://doi.org/10.3103/S0025654423601301
                return 1.11e-5 + 3.38e-4 * 2.54e-3 * numpy.exp(2.54e-3 * T)
            case "Inconel 718":
                # Source: https://doi.org/10.1088/1742-6596/1382/1/012175
                return (10.747 + 0.01 * T - 4.2e-6 * T**2)* 1e-6


    def get_torsional_stress(self, r, Wd):
        Q = abs(self.power) / self.omega
        return Q / (2*numpy.pi * r**2 * Wd)

    def von_Mises(self, sigma_h, sigma_r, tau):
        return numpy.sqrt(sigma_h**2 - sigma_h*sigma_r + sigma_r**2 + 3*tau**2)

    def check_disk_yield(self, T, sigma_vm):
        match self.material["name"]:
            case "Inconel 718":
                # Source: https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-718.pdf
                raw_T = numpy.array([294.3, 588.7, 810.9, 922.0, 977.6, 1033.2, 1088.7])  # K
                raw_stress = numpy.array([1124., 1076., 1020., 965., 931., 800., 690.]) * 1e6  # Pa
            case _:
                raise NotImplementedError(f"No yield strength data for material '{self.material['name']}'.")
        T = numpy.asarray(T)
        if T.min() < raw_T[0] or T.max() > raw_T[-1]:
            raise ValueError(f"Temperature outside data range for {self.material['name']} ({raw_T[0]:.0f}-{raw_T[-1]:.0f} K).")
        allowable_stresses = numpy.interp(T, raw_T, raw_stress)
        pass_fails = numpy.where(sigma_vm < allowable_stresses, 1, 0)
        return pass_fails


    def plot_stresses(self):
        r = self.inner_radii * 1000
        _, ax = plt.subplots(2, 1, figsize=(8, 13))
        ax[0].plot(r, self.sigma_h/1e6, "s-", label=r"$\sigma_h$ (Hoop)")
        ax[0].plot(r, self.sigma_r/1e6, "s-", label=r"$\sigma_r$ (Radial)")
        ax[0].plot(r, self.tau/1e6, "s-", label=r"$\tau$ (Torsional)")
        ax[0].plot(r, self.sigma_vm/1e6, "s-", label=r"$\sigma_vm$ (Von Mises)")
        ax[0].plot(self.inner_radii[self.disk_t_rupture.argmin()] * 1000, self.critical_stress/1e6, "*-", label=r"Critical Stress (lowest time to fracture)", markersize=10)
        ax[0].axhline(0, color="k", lw=0.5)
        ax[0].set_xlabel("Radius (mm)")
        ax[0].set_ylabel("Stress (MPa)")
        ax[0].set_title("Disk Stress Distribution")
        ax[0].legend()
        ax[0].grid(alpha=0.3)
        # Temperature Distribution
        ax[1].plot(r, self.Tm, "s-", label=r"Mid-Element Temperature", markersize=10)
        ax[1].axhline(0, color="k", lw=0.5)
        ax[1].set_xlabel("Radius (mm)")
        ax[1].set_ylabel("Temperature (K)")
        ax[1].set_title("Disk Temperature Distribution")
        ax[1].legend()
        ax[1].grid(alpha=0.3)
        # Disk Elements
        _, element_ax = plt.subplots(figsize=(6,6))
        for idx in range(len(self.inner_radii)):
            if idx == len(self.inner_radii) - 1:
                element_ax.add_patch(patches.Rectangle((self.inner_radii[idx]*1e3,-self.widths[idx]/2*1e3), self.hr*1e3, self.widths[idx]*1e3, linewidth=2, fill=False))
                break
            element_ax.add_patch(patches.Rectangle((self.inner_radii[idx]*1e3,-self.widths[idx]/2*1e3), (self.inner_radii[idx+1]-self.inner_radii[idx])*1e3, self.widths[idx]*1e3, linewidth=2, fill=False))
        element_ax.set_xlabel("r (mm)")
        element_ax.set_ylabel("z (mm)")
        element_ax.set_title("Ring Elements")
        element_ax.grid(alpha=0.3)
        element_ax.set_xlim(0, self.inner_radii[-1]*1e3*1.2)
        element_ax.set_ylim(-max(self.widths)/2*1e3*1.2, max(self.widths)/2*1e3*1.2)
        element_ax.set_aspect("equal")
        plt.show()

    
    def get_DoR(self, radius_idx, machine):
        ht1 = self.stations[1].ht
        ht2 = self.stations[2].ht
        ht3 = self.stations[3].ht
        h2 = ht2 - self.stations[2].triangles[radius_idx].V**2/2
        match machine.lower():
            case "turbine":
                h3 = ht3 - self.stations[3].triangles[radius_idx].V**2/2
                reaction = (h2 - h3) / abs(ht3 - ht1)
            case "compressor":
                h1 = ht1 - self.stations[1].triangles[radius_idx].V**2/2
                reaction = (h2 - h1) / abs(ht3 - ht1)
        return reaction

    def get_deflection(self, blade:str, radius_idx, station_inlet, station_exit):
        tri_in = station_inlet.triangles[radius_idx]
        tri_exit = station_exit.triangles[radius_idx]
        match blade.lower():
            case "rotor":
                deflection = tri_exit.beta - tri_in.beta
            case "stator":
                deflection = tri_exit.alpha - tri_in.alpha
        return deflection

    def get_dehaller(self, radius_idx, blade:str):
        match blade:
            case "rotor":
                tri_in = self.stations[1].triangles[radius_idx]
                tri_exit = self.stations[2].triangles[radius_idx]
                dehaller = tri_exit.W / tri_in.W
            case "stator":
                tri_in = self.stations[2].triangles[radius_idx]
                tri_exit = self.stations[3].triangles[radius_idx]
                dehaller = tri_exit.V / tri_in.V
        return dehaller


    def get_diffusion(self, radius_idx, blade:str):
        match blade:
            case "rotor":
                tri_in = self.stations[1].triangles[radius_idx]
                tri_exit = self.stations[2].triangles[radius_idx]
                diffusion = 1 - (tri_exit.W / tri_in.W) + (abs(tri_exit.Wu - tri_in.Wu)/(2 * tri_in.W * self.rotor.solidity))
            case "stator":
                tri_in = self.stations[2].triangles[radius_idx]
                tri_exit = self.stations[3].triangles[radius_idx]
                diffusion = 1 - (tri_exit.V / tri_in.V) + (abs(tri_exit.Vu - tri_in.Vu)/(2 * tri_in.V * self.stator.solidity))
        return diffusion

    def get_meridional_coordinates(self):
        # Radial Coordinates
        r_coords = self.stations[1].radii + self.stations[2].radii + self.stations[2].radii + self.stations[3].radii
        # Axial Coordinates
        stator_z = self.stator.get_axial_coords()
        rotor_z = [z + self.stator.axial_spacing for z in self.rotor.get_axial_coords()]
        z_coords = stator_z + rotor_z
        return r_coords, z_coords


    def get_data(self):
        aerodynamics = {radius_idx: {key: list() for key in ["V", "Vax", "Vu", "W", "Wu", "U", "Mabs", "Mrel", "alpha", "beta", "T", "P", "reaction"]} for radius_idx in range(self.num_radii)}
        thermo = {key: list() for key in ["mdot", "Tt", "T", "Pt", "P"]}
        geometry = {
            "radius": {
                radius_idx: {key: list() for key in ["stator cax", "stator stagger", "rotor cax", "rotor stagger"]} for radius_idx in range(self.num_radii)
            },
            "single": {key: list() for key in ["rh", "rm", "rt", "area", "stator NOB", "stator solidity", "stator h", "stator H/T", "stator cm", "rotor NOB", "rotor solidity", "rotor h", "rotor H/T", "rotor cm", "axial spacing"]}
        }
        performance = {
            "power (kW)": self.power/1000, 
            "self work split": self.work_split, 
            "running work split": self.running_work_split,
            "AN2": self.AN2, 
            "delta ht": self.delta_ht, 
            "capacity": self.capacity,
            "loading coefficient": self.psi,
            "flow coefficient": self.phi,
            "RPM": self.component.rpm
            }
        match self.machine:
            case "compressor":
                performance["self PR"] = self.PR
                performance["running PR"] = self.running_PR
            case "turbine":
                performance["self ER"] = self.ER
                performance["running ER"] = self.running_ER
        for station in self.stations.values():
            thermo["mdot"].append(station.W)
            thermo["Tt"].append(station.Tt)
            thermo["Pt"].append(station.Pt/10**3)
            thermo["T"].append(station.mid.T)
            thermo["P"].append(station.mid.P/10**3)
            geometry["single"]["rm"].append(station.mid.radius)
            geometry["single"]["rt"].append(station.radii[-1])
            geometry["single"]["rh"].append(station.radii[0])
            geometry["single"]["area"].append(station.area)
            geometry["single"]["stator NOB"].append(self.stator.NOB)
            geometry["single"]["stator solidity"].append(self.stator.solidity)
            geometry["single"]["stator h"].append(self.stator.h)
            geometry["single"]["stator H/T"].append(self.stator.HT_ratio)
            geometry["single"]["stator cm"].append(self.stator.chord)
            geometry["single"]["rotor cm"].append(self.rotor.chord)
            geometry["single"]["rotor NOB"].append(self.rotor.NOB)
            geometry["single"]["rotor solidity"].append(self.rotor.solidity)
            geometry["single"]["rotor h"].append(self.rotor.h)
            geometry["single"]["rotor H/T"].append(self.rotor.HT_ratio)
            geometry["single"]["axial spacing"].append(self.axial_spacing)
            for radius_idx in range(self.num_radii):
                aerodynamics[radius_idx]["V"].append(station.triangles[radius_idx].V)
                aerodynamics[radius_idx]["Vax"].append(station.triangles[radius_idx].Vax)
                aerodynamics[radius_idx]["Vu"].append(station.triangles[radius_idx].Vu)
                aerodynamics[radius_idx]["W"].append(station.triangles[radius_idx].W)
                aerodynamics[radius_idx]["Wu"].append(station.triangles[radius_idx].Wu)
                aerodynamics[radius_idx]["U"].append(station.triangles[radius_idx].U)
                aerodynamics[radius_idx]["Mabs"].append(station.triangles[radius_idx].Mabs)
                aerodynamics[radius_idx]["Mrel"].append(station.triangles[radius_idx].Mrel)
                aerodynamics[radius_idx]["alpha"].append(numpy.rad2deg(station.triangles[radius_idx].alpha))
                aerodynamics[radius_idx]["beta"].append(numpy.rad2deg(station.triangles[radius_idx].beta))
                aerodynamics[radius_idx]["T"].append(station.triangles[radius_idx].T)
                aerodynamics[radius_idx]["P"].append(station.triangles[radius_idx].P/10**3)
                aerodynamics[radius_idx]["reaction"].append(self.DoRs[radius_idx])
                geometry["radius"][radius_idx]["stator cax"].append(self.stator.cax[radius_idx])
                geometry["radius"][radius_idx]["stator stagger"].append(numpy.rad2deg(self.stator.stagger[radius_idx]))
                geometry["radius"][radius_idx]["rotor cax"].append(self.rotor.cax[radius_idx])
                geometry["radius"][radius_idx]["rotor stagger"].append(numpy.rad2deg(self.rotor.stagger[radius_idx]))
        if self.machine == "compressor":
            checks = {radius_idx: {key: list() for key in ["rotor dehaller", "stator dehaller", "rotor diffusion", "stator diffusion"]} for radius_idx in range(self.num_radii)}
            for radius_idx in range(self.num_radii):
                checks[radius_idx]["rotor diffusion"] = self.rotor_diffusions[radius_idx]
                checks[radius_idx]["stator diffusion"] = self.stator_diffusions[radius_idx]
                checks[radius_idx]["rotor dehaller"] = self.rotor_dehallers[radius_idx]
                checks[radius_idx]["stator dehaller"] = self.stator_dehallers[radius_idx]
            return aerodynamics, thermo, geometry, performance, checks
        return aerodynamics, thermo, geometry, performance


class RadialStation(Station):
    def __init__(self, idx, W, Tt, Pt, triangle:VelocityTriangle=None, FAR=None, M=None):
        super().__init__(W, Tt, Pt, FAR=FAR, M=M, idx=idx)
        self.triangle = triangle
    

class BladeGeometry:
    def __init__(self, machine, flow, stage, blade:str, parameters:dict=None):
        self.machine = machine
        self.flow = flow
        self.stage = stage
        self.blade = blade
        self.parameters = parameters
        if self.parameters is not None:
            match machine:
                case "turbine":
                    match flow:
                        case "axial":
                            match self.blade.lower():
                                case "stator":
                                    # AXIAL TURBINE STATOR 
                                    self.axial_stator(self.stage.stations[1], self.stage.stations[2])
                                    self.solve_cooling(self.stage.stations[1], self.stage.stations[2], blade="stator")
                                case "rotor":
                                    # AXIAL TURBINE ROTOR 
                                    self.axial_rotor(self.stage.stations[2], self.stage.stations[3])
                                    self.solve_cooling(self.stage.stations[1], self.stage.stations[2], blade="rotor")
                        case "radial":
                            pass
                case "compressor":
                    match flow:
                        case "axial":
                            match self.blade.lower():
                                case "rotor":
                                    # AXIAL COMPRESSOR ROTOR 
                                    self.axial_rotor(self.stage.stations[1], self.stage.stations[2])
                                case "stator":
                                    # AXIAL COMPRESSOR STATOR 
                                    self.axial_stator(self.stage.stations[2], self.stage.stations[3])
                        case "radial":
                            match self.blade.lower():
                                case "rotor":
                                    # RADIAL COMPRESSOR ROTOR 
                                    self.radial_rotor()
                                case "stator":
                                    # RADIAL COMPRESSOR STATOR 
                                    self.radial_stator()


    def axial_stator(self, station_inlet, station_outlet):
        s_in = station_inlet
        s_out = station_outlet
        S_rh_avg = (s_in.rhub + s_out.rhub) / 2
        S_rt_avg = (s_in.rtip + s_out.rtip) / 2
        self.HT_ratio = S_rh_avg / S_rt_avg
        self.h = S_rt_avg - S_rh_avg
        match self.machine:
            case "turbine":
                self.AR = self.parameters["AR"]
                self.zweiffel = self.parameters["zweiffel"]
                self.chord = self.h / self.AR
                self.solidity = (2/self.zweiffel) * numpy.cos(s_out.mid.alpha)**2 * (numpy.tan(s_out.mid.alpha) - numpy.tan(s_in.mid.alpha))
                self.pitch = self.chord / self.solidity
                self.NOB = numpy.ceil((2 * numpy.pi * s_in.mid.radius) / self.pitch)
                self.os = numpy.cos(s_out.mid.alpha)
                self.opening = self.os * self.pitch
            case "compressor":
                self.solidity = self.parameters["solidity"]
                self.NOB = self.parameters["NOB"]
                self.pitch = (2 * numpy.pi * s_in.mid.radius) / self.NOB
                self.chord = self.pitch * self.solidity
                self.AR = self.h / self.chord
                self.zweiffel = (2/self.solidity) * numpy.cos(s_out.mid.alpha)**2 * (numpy.tan(s_out.mid.alpha) - numpy.tan(s_in.mid.alpha))
        self.stagger = self.get_stagger_angles(s_in, s_out, blade="stator") #[(s1.triangles[radius_idx].beta + s2.triangles[radius_idx].beta) / 2 for radius_idx in range(self.stage.component.num_radii)]
        self.cax = self.get_cax()
        self.deflections = self.get_deflections(s_in, s_out)
        self.taper_ratio = self.cax[-1] / self.cax[0]
    
    def axial_rotor(self, station_inlet, station_outlet):
        s_in = station_inlet
        s_out = station_outlet
        rh_avg = (s_in.rhub + s_out.rhub) / 2
        rt_avg = (s_in.rtip + s_out.rtip) / 2
        self.HT_ratio = rh_avg / rt_avg
        self.h = rt_avg - rh_avg
        match self.machine:
            case "turbine":
                s1 = self.stage.stations[1]
                self.AR = self.parameters["AR"]
                self.zweiffel = self.parameters["zweiffel"]
                self.solidity = (2/self.zweiffel) * numpy.cos(s_out.mid.beta)**2 * (numpy.tan(s_in.mid.beta) - numpy.tan(s_out.mid.beta))
                self.chord = self.h / self.AR
                self.pitch = self.chord / self.solidity
                self.NOB = numpy.ceil((2 * numpy.pi * s1.mid.radius) / self.pitch)
                self.os = numpy.cos(s_in.mid.beta)
                self.opening = self.os * self.pitch
            case "compressor":
                self.solidity = self.parameters["solidity"]
                self.NOB = self.parameters["NOB"]
                self.pitch = (2 * numpy.pi * s_in.mid.radius) / self.NOB
                self.chord = self.pitch * self.solidity
                self.zweiffel = (2/self.solidity) * numpy.cos(s_out.mid.beta)**2 * (numpy.tan(s_out.mid.beta) - numpy.tan(s_in.mid.beta))
                self.AR = self.h / self.chord
        self.stagger = self.get_stagger_angles(s_in, s_out, blade="rotor") #[(s1.triangles[radius_idx].beta + s2.triangles[radius_idx].beta) / 2 for radius_idx in range(self.stage.component.num_radii)]
        self.cax = self.get_cax()
        self.deflections = self.get_deflections(s_in, s_out)
        self.taper_ratio = self.cax[-1] / self.cax[0]
        

    def solve_cooling(self, s1, s2, blade):
        if "cooling" in self.stage.stage_parameters:
            CDT = self.stage.cooling["CDT"]
            cp_coolant = self.stage.cooling["cp coolant"]
            metal_TtMax = self.stage.cooling["metal TtMax"]
            cooling_efficiency = self.stage.cooling["cooling efficiency"]
            match blade:
                case "stator":
                    TDF = self.stage.cooling["OTDF"]
                    # Peak gas temperature 
                    T_peak = TDF * (s1.Tt - CDT) + s1.Tt
                    # Corrected temperature
                    T_peak_corrected = T_peak - 0.15 * (s2.mid.V)**2 / (2 * cp_coolant)
                    mu = 1.458e-6 * T_peak_corrected**(3/2) / (T_peak_corrected + 110.4)
                    Re = (s1.rho * s1.mid.V * self.chord) / mu
                case "rotor":
                    TDF = self.stage.cooling["RTDF"]
                    # Peak gas temperature
                    T_peak = TDF * (s1.Tt - CDT) + s1.Tt
                    # Corrected temperature 
                    T_peak_corrected = T_peak - 0.15 * (s2.mid.W)**2 / (2 * cp_coolant)
                    mu = 1.458e-6 * T_peak_corrected**(3/2) / (T_peak_corrected + 110.4)
                    Re = (s2.rho * s2.mid.W * self.chord) / mu
            # Required cooling effectiveness
            eps_req_S = (T_peak_corrected - metal_TtMax) / (T_peak_corrected - CDT)
            # Non-dimensional coolant parameter
            K_cool = eps_req_S / (cooling_efficiency * (1 - eps_req_S))
            # Convection Coefficient
            Area = 2 * self.chord * self.h * self.NOB
            k = 0.000053983 * T_peak_corrected + 0.013568
            Nu = 0.488 * Re**0.592
            self.convection_coefficient = Nu * k / self.chord
            # Required Coolant Flow
            self.mdot_cool = K_cool * self.convection_coefficient * Area / cp_coolant
        else:
            # Uncooled turbine
            T_peak = s1.Tt
            match blade:
                case "stator":
                    # Corrected temperature
                    T_peak_corrected = T_peak - 0.15 * (s2.mid.V)**2 / (2 * s2.cp)
                    mu = 1.458e-6 * T_peak_corrected**(3/2) / (T_peak_corrected + 110.4)
                    Re = (s1.rho * s1.mid.V * self.chord) / mu
                case "rotor":
                    # Corrected temperature 
                    T_peak_corrected = T_peak - 0.15 * (s2.mid.W)**2 / (2 * s2.cp)
                    mu = 1.458e-6 * T_peak_corrected**(3/2) / (T_peak_corrected + 110.4)
                    Re = (s2.rho * s2.mid.W * self.chord) / mu
            # Convection Coefficient
            k = 0.000053983 * T_peak_corrected + 0.013568
            Nu = 0.488 * Re**0.592
            self.convection_coefficient = Nu * k / self.chord


    def get_stagger_angles(self, station_inlet, station_outlet, blade:str):
        s_in = station_inlet
        s_out = station_outlet
        match blade:
            case "stator":
                return [(s_in.triangles[radius_idx].alpha + s_out.triangles[radius_idx].alpha) / 2 for radius_idx in range(self.stage.component.num_radii)]
            case "rotor":
                return [(s_in.triangles[radius_idx].beta + s_out.triangles[radius_idx].beta) / 2 for radius_idx in range(self.stage.component.num_radii)]

    def get_cax(self):
        return [self.chord * numpy.cos(self.stagger[radius_idx]) for radius_idx in range(self.stage.component.num_radii)]

    def get_deflections(self, station_inlet, station_outlet):
        s_in = station_inlet
        s_out = station_outlet
        return [s_out.triangles[radius_idx].beta - s_in.triangles[radius_idx].beta for radius_idx in range(self.stage.component.num_radii)]

    def get_axial_coords(self):
        # This is for an axial blade (needs revision to distinguish between axial and radial blades)
        z_coords = []
        for idx in range(self.stage.num_radii * 2):
            if idx == 0:
                # Hub Leading Edge (Corner)
                z_coords.append(0)
            elif idx < self.stage.num_radii:
                # Leading Edge
                z_coords.append((self.cax[0] - self.cax[idx]) /  2)
            else:
                # Trailing Edge
                # Formula: leading Edge z-coordinate + axial chord length (leading edge coordinate from a radius index is the number of radii minus the given radius index)
                radius_idx = (2*self.stage.num_radii) - 1 - idx
                z_coords.append(z_coords[radius_idx] + self.cax[radius_idx])
        return z_coords

    def radial_rotor(self):
        pass

    def radial_stator(self):
        pass


# General axial-stage object to be used for turbines & compressors (handles stage calculations, not be used outside of component classes)
class RadialStage:
    def __init__(self, idx, machine, component):
        self.idx = idx
        match machine.lower():
            case "turbine":
                # RADIAL TURBINE
                self.turbine = component
                self.turbine_parameters = self.turbine.component_parameters
                self.stage_parameters = self.turbine.component_parameters["stages"][idx]
                self.solve_turbine()
            case "compressor": 
                # RADIAL COMPRESSOR
                self.compressor = component
                self.compressor_parameters = self.compressor.component_parameters
                self.stage_parameters = self.compressor.component_parameters["stages"][idx]
                self.solve_compressor()
    
    def solve_turbine(self):
        return
    
    def solve_compressor(self):
        W = self.compressor_parameters["specification"]["W"]
        Wc = self.compressor_parameters["specification"]["Wc"]
        Tt = self.compressor_parameters["specification"]["Tt"]
        Pt = self.compressor_parameters["specification"]["Pt"]
        R = self.compressor_parameters["specification"]["R"]
        gamma = self.compressor_parameters["specification"]["gamma"]
        cp = self.compressor_parameters["specification"]["Cp"]
        FAR = self.compressor_parameters["specification"]["FAR"]
        M = self.compressor_parameters["specification"]["M"]
        self.diffuser_type = self.compressor_parameters["diffuser type"]
        self.exit_channel_type = self.compressor_parameters["exit channel type"]
        self.slip_model = self.compressor_parameters["slip model"]
        self.psi = self.stage_parameters["aerodynamics"]["loading coefficient"]
        self.beta_blade = numpy.deg2rad(self.stage_parameters["aerodynamics"]["exit beta"])
        self.blockage_model = self.stage_parameters["aerodynamics"]["blockage model"]
        self.diffuser_Ptloss = self.stage_parameters["aerodynamics"]["diffuser Pt loss"]
        self.L = self.stage_parameters["geometry"]["impeller height"]
        self.impeller_NOB = self.stage_parameters["geometry"]["impeller NOB"]
        self.diffuser_NOB = self.stage_parameters["geometry"]["diffuser NOB"]
        self.nu_h1 = self.stage_parameters["geometry"]["hub diameter ratio"]
        self.nu_c1 = self.stage_parameters["geometry"]["casing diameter ratio"]
        self.width_ratio = self.stage_parameters["geometry"]["exit width ratio"]
        self.t2 = self.stage_parameters["geometry"]["trailing blade hub thickness"]
        self.diffuser_width = self.stage_parameters["geometry"]["diffuser width"]
        self.U2 = numpy.sqrt(self.compressor.delta_ht / self.psi)
        self.R2 = self.U2 / self.compressor.omega

        # Inducer (Station 1)
        D2 = self.R2 * 2
        s0 = Station(W, Tt, Pt, FAR=FAR, M=M) # Exit of inlet (psuedo station "0")
        [_, _, _, _, A0_Astar] = isentropic(s0.M, s0.gamma)
        Rh1 = (1/2) * self.nu_h1 * D2
        Rc1 = (1/2) * self.nu_c1 * D2
        R1_mid = Rh1 + (Rc1 - Rh1)/2
        Astar = (1/A0_Astar) * s0.area
        A1 = numpy.pi * (Rc1**2 - Rh1**2)
        if A1 < Astar:
            raise ValueError("Impeller inlet area cannot be smaller than critical area --> increase diameter ratios.")
        A1_Astar = A1 * A0_Astar / s0.area
        [M1, Tt_T, Pt_P, _, _] = isentropic(A1_Astar, s0.gamma, lookup_key="area ratio")
        rho1 = (s0.Pt / Pt_P) / (R * (s0.Tt * Tt_T))
        Vax1 = s0.W / (rho1 * A1)
        mid1 = VelocityTriangle("inlet mid radius", R1_mid, self.compressor.omega, Vu=0, Vm=Vax1, alpha=0, flow="axial")
        s1 = AxialStation(1, W, Tt, Pt, self.compressor.omega, mid=mid1, num_radii=3, FAR=FAR, M=M1)
        s1.define_velocity_triangles()

        # Impeller (Station 2)
        s2 = RadialStation(2, W, Tt, Pt, FAR=FAR)
        s2.Tt = s2.T_from_H(s1.ht+self.compressor.delta_ht, s2.FAR, 1800, 0)
        s2.Pt = self.compressor.PR * s1.Pt
        self.b2 = self.width_ratio * D2
        A_effective = self.calculate_blockage()
        Vu2 = self.compressor.delta_ht / self.U2
        Vu2_real = self.calculate_slip(Vu2, self.beta_blade)
        Vr2 = self.iterate_radial_velocity(A_effective, 100, Vu2_real, s2)
        Wu2 = Vu2 - self.U2
        beta_tangential = abs(numpy.atan(Vr2 / Wu2)) # FROM TANGENTIAL DIRECTION --> this is CFTurbo's convention for alpha and beta
        beta_radial = abs(numpy.atan(Wu2 / Vr2)) # FROM RADIAL (or Meridional) DIRECTION --> this is standard convention for alpha and beta
        alpha_tangential = numpy.atan(Vr2 / Vu2_real)
        alpha_radial = numpy.atan(Vu2_real / Vr2)
        triangle2 = VelocityTriangle("impeller exit", self.R2, self.compressor.omega, Vu=Vu2, Vm=Vr2, alpha=alpha_radial, flow="radial") # this was made using the radial alpha 
        s2.triangle = triangle2

        rho2 = s2.W / (A_effective * Vr2)
        rhot2 = s2.Pt / (R * s2.Tt)
        P2 = s2.Pt * (rho2 / rhot2)**(s2.gamma)

        # Diffuser (Station 3)
        s3 = copy.deepcopy(s2)
        s3.idx = 3
        s3.Pt = s2.Pt * (1 - self.diffuser_Ptloss)
        match self.diffuser_type:
            case "vaneless":
                R3 = self.R2 + self.diffuser_width
                A3 = 2 * numpy.pi * R3 * self.b2
                Vr3 = Vr2 * self.R2 / R3
                Vu3 = Vu2 * self.R2 / R3
                alpha3 = numpy.atan(Vr3/Vu3)
                triangle3 = VelocityTriangle("diffuser exit", R3, 0, Vu=Vu3, Vm=Vr3, alpha=alpha3, flow="radial")
                s3.triangle = triangle3
            case "vaned":
                pass
            case "both":
                # Assumes a vaneless diffuser and then a vaned diffuser
                pass
        
        # Exit Channel (Station 4)
        match self.exit_channel_type:
            case "return channel":
                pass
            case "volute":
                pass

        self.stations = {1: s1, 2: s2, 3: s3}
        self.impeller = BladeGeometry(machine="compressor", flow="radial", stage=self, blade="rotor", parameters=self.stage_parameters["geometry"])
        self.diffuser = BladeGeometry(machine="compressor", flow="radial", stage=self, blade="stator", parameters=self.stage_parameters["geometry"])

    def calculate_blockage(self):
        match self.blockage_model:
            case "tangential":
                effective_area = self.b2 * (2*numpy.pi*self.R2 -  (self.impeller_NOB*self.t2/numpy.sin(self.beta_blade))) 
        return effective_area

    def iterate_radial_velocity(self, A, Vr_guess, Vu, station):
        tolerance = 0.0001
        W, ht, Tt, Pt, gamma, FAR, R = station.W, station.ht, station.Tt, station.Pt, station.gamma, station.FAR, station.R
        V = numpy.sqrt(Vr_guess**2 + Vu**2)
        h = ht - V**2/2
        T = station.T_from_H(h, FAR, 1800, 0)
        P = Pt * (T/Tt)**(gamma / (gamma - 1))
        rho = P / (R*T)
        Vr_new = W / (rho * A)
        error = abs(Vr_new - Vr_guess)
        while error >= tolerance:
            Vr_guess = copy.deepcopy(Vr_new)
            V = numpy.sqrt(Vr_guess**2 + Vu**2)
            h = ht - V**2/2
            T = station.T_from_H(h, FAR, 1800, 0)
            P = Pt * (T/Tt)**(gamma / (gamma - 1))
            rho = P / (R*T)
            Vr_new = W / (rho * A)
            error = abs(Vr_new - Vr_guess)
        return Vr_new
    
    def calculate_slip(self, *args):
        match self.slip_model:
            case "radial":
                Vu_real = self.radial_slip(args)
            case "Aungier-Wiesner":
                Vu_real = self.aungier_wiesner_slip(*args)
        return Vu_real
    
    def radial_slip(self, Vu_ideal):
        epsilon = 1 - (1.98 / self.impeller_NOB)
        Vu_real = Vu_ideal * epsilon
        return Vu_real

    def aungier_wiesner_slip(self, Vu_ideal, beta_blade):
        outflow_coefficient = 1 - numpy.sqrt(numpy.sin(beta_blade) / (self.impeller_NOB**0.7))
        Vu_real = Vu_ideal - (1 - outflow_coefficient)*self.U2
        return Vu_real

    def get_meridional_coordinates(self):
        # Currently only for the impeller (for BladeGen integration)
        r_coords = list()
        z_coords = list()
        # Radial Coordinates
        r_coords.extend(self.stations[1].radii + [self.stations[2].triangle.radius, self.stations[2].triangle.radius])
        # Axial Coordinates
        z_coords.extend([0, 0, self.L, self.L + self.b2])
        return r_coords, z_coords


class Mixer:
    def __init__(self, hot_inlet:Station, cold_inlet:Station, component_parameters=None): 
        # CYCLE ANALYSIS
        # NOTE The hot stream Mach Number is chosen, but the cold stream Mach Number can equivalently be chosen
        # Hot Stream (static properties)
        hot_inlet.T = hot_inlet.Tt * (1 + (hot_inlet.gamma - 1)/2 * hot_inlet.M**2)**(-1)
        hot_inlet.P = hot_inlet.Pt * (1 + (hot_inlet.gamma - 1)/2 * hot_inlet.M**2)**(-hot_inlet.gamma / (hot_inlet.gamma - 1))
        hot_inlet.rho = hot_inlet.P / (hot_inlet.R*hot_inlet.T)
        hot_inlet.V = hot_inlet.M * numpy.sqrt(hot_inlet.gamma * hot_inlet.R * hot_inlet.T)
        hot_inlet.area = hot_inlet.W / (hot_inlet.rho*hot_inlet.V)
        self.hot_inlet = hot_inlet
        momentum_hot = hot_inlet.W*hot_inlet.V + hot_inlet.area*hot_inlet.P

        # Cold Stream (static properties)
        cold_inlet.P = hot_inlet.P
        cold_inlet.M = numpy.sqrt(2 / (cold_inlet.gamma - 1) * ((cold_inlet.Pt/cold_inlet.P)**((cold_inlet.gamma - 1)/cold_inlet.gamma) - 1))
        cold_inlet.T = cold_inlet.Tt * (1 + (cold_inlet.gamma - 1)/2 * cold_inlet.M**2)**(-1)
        cold_inlet.rho = cold_inlet.P / (cold_inlet.R*cold_inlet.T)
        cold_inlet.V = cold_inlet.M * numpy.sqrt(cold_inlet.gamma * cold_inlet.R * cold_inlet.T)
        cold_inlet.area = cold_inlet.W / (cold_inlet.rho*cold_inlet.V)
        self.cold_inlet = cold_inlet
        momentum_cold = cold_inlet.W*cold_inlet.V + cold_inlet.area*cold_inlet.P

        # Design Parameter (hot stream Mach Number) Restriction
        if cold_inlet.P > cold_inlet.Pt: raise ValueError("Static pressure is larger than the total pressure (not physically possible). A larger Mhot must be chosen.")

        # Mixer Exit
        idx = "6"
        W = hot_inlet.W + cold_inlet.W
        Wf = hot_inlet.Wf
        A = hot_inlet.area + cold_inlet.area
        Tt = (hot_inlet.W*hot_inlet.Tt + cold_inlet.W*cold_inlet.Tt) / W
        FAR = Wf / (W - Wf)
        R = hot_inlet.get_R(FAR)
        Cp = hot_inlet.get_cp(Tt, FAR)
        gamma = Cp / (Cp - R)
        K = (momentum_hot + momentum_cold)**2 * (gamma / (W**2 * Tt * R))
        M = numpy.sqrt(((2*gamma - K) + numpy.sqrt((K - 2*gamma)**2 + 4*(((gamma-1)/2)*K-gamma**2))) / (2*((gamma-1)/2*K-gamma**2)))
        T = Tt * (1 + (gamma - 1)/2 * M**2)**(-1)
        P = (W*numpy.sqrt(R*T)/(A*M*numpy.sqrt(gamma)))
        Pt = P * (Tt/T)**(gamma / (gamma - 1))
        self.exit = Station(W, Tt, Pt, FAR=FAR, idx=idx, M=M)

        # COMPONENT DESIGN
        if component_parameters != None: pass


class Afterburner:
    def __init__(self, upstream:Station=None, cycle_parameters=None, component_parameters=None):
        if cycle_parameters != None:
            # CYCLE ANALYSIS
            engine = cycle_parameters["engine"]
            self.toggle = cycle_parameters["toggle"]
            self.Ttmax = cycle_parameters["AET"]
            self.pi_ab_on = cycle_parameters["pi_hot"]
            self.pi_ab_off = cycle_parameters["pi_cold"]
            self.eta = cycle_parameters["efficiency"]
            self.LHV = engine.LHV
            self.solve_exit(upstream)

        if component_parameters != None: 
            # COMPONENT DESIGN
            self.design_component(component_parameters)

    def solve_exit(self, upstream=None):
        if upstream != None:
            self.inlet = upstream
        else:
            self.inlet = self.upstream
        self.exit = copy.deepcopy(self.inlet)
        self.exit.idx = "7"
        # Handle different engine modes (afterburner on or off)
        match self.toggle: 
            case False:
                self.exit.Pt = self.inlet.Pt * self.pi_ab_off # Afterburner off
            case True: # Afterburner on
                self.exit.Pt = self.inlet.Pt * self.pi_ab_on
                Tt_Ttstar1 = get_Tt_Ttstar(self.inlet.M, self.inlet.gamma)
                Tt_Ttstar2 = self.Ttmax * (Tt_Ttstar1) / self.inlet.Tt
                Ttstar = 1 / Tt_Ttstar1 * self.inlet.Tt
                # Check if the afteburner chokes before reaching the given total temperature (Rayleigh Flow)
                if Tt_Ttstar2 > 1:
                    print(f"Given Afterburner Exit Temperature exceeds maximum allowed amount {Ttstar}.\n"
                        "This value has been set as the exit total temperatue and a lower value is recommended to be chosen.\n\n")
                    self.exit.Tt = Ttstar
                    self.exit.M = 1
                elif Tt_Ttstar2 <= 1:
                    self.exit.Tt = self.Ttmax
                    self.exit.M = bisection(get_Tt_Ttstar, Tt_Ttstar2, 1, 0, "increasing", self.inlet.gamma)
                FAR = Burner.get_FAR(self.exit.Tt, self.inlet.Tt, self.inlet.FAR, self.LHV, self.eta, self) 
                self.exit.Wf = (self.inlet.W - self.inlet.Wf) * FAR
                self.exit.W = self.inlet.W + self.exit.Wf
                self.exit.set_statics(self.exit.M)

    def design_component(self, component_parameters):
        # "Dry Mode": no fuel is added --> exit gamma is the same as inlet gamma
        # "Wet Mode": fuel is added --> exit gamma is not the same as inlet gamma (Tt increases from heat)
        self.component_parameters = component_parameters
        match self.component_parameters["flameholder geometry"].lower():
            case "vee gutter":
                self.solve_vee_gutter()
            case "can":
                self.solve_can()
            case "assymetric":
                self.solve_assymetric()
            case "rdc":
                self.solve_rdc()


    def solve_vee_gutter(self):
        # Equations from Farohki 
        # Design Parameters
        self.N = self.component_parameters["num rings"]
        self.CD = self.component_parameters["drag coefficient"]
        self.eta = self.component_parameters["efficiency"]
        self.LHV = self.component_parameters["lower heating value"]
        self.height = self.component_parameters["height"]
        self.d = self.component_parameters["base thickness"]
        self.di = self.component_parameters["inner diameter"]
        self.alpha = self.component_parameters["half angle"]
        W = self.component_parameters["inlet"]["W"]
        Tt = self.component_parameters["inlet"]["Tt"]
        Pt = self.component_parameters["inlet"]["Pt"] * 1e3 # Pa
        FAR = self.component_parameters["inlet"]["FAR"]
        M = self.component_parameters["inlet"]["M"]
        exit_Tt = self.component_parameters["Tt exit"]
        # Pressure losses
        self.inlet = Station(W, Tt, Pt, FAR=FAR, M=M)
        self.exit = copy.deepcopy(self.inlet)
        self.exit.Tt = exit_Tt
        self.exit.FAR = Burner.get_FAR(self.exit.Tt, self.inlet.Tt, self.inlet.FAR, self.LHV, self.eta, self) 
        q = self.exit.FAR * self.LHV * self.eta
        Adry = self.get_A(0)
        Awet = self.get_A(q)
        self.Me_off = self.get_Me(Adry, self.inlet.gamma)
        self.Me_on = self.get_Me(Awet, self.exit.gamma)
        self.PR_dry = self.get_loss(self.inlet.M, self.Me_off, self.inlet.gamma, self.inlet.gamma)
        self.PR_wet = self.get_loss(self.inlet.M, self.Me_on, self.inlet.gamma, self.exit.gamma)

    def solve_assymetric(self):
        pass
    def solve_can(self):
        pass

    def solve_rdc(self):
        # Design Parameters
        self.eta = self.component_parameters["efficiency"]
        self.LHV = self.component_parameters["lower heating value"]
        W = self.component_parameters["inlet"]["W"]
        Tt = self.component_parameters["inlet"]["Tt"]
        Pt = self.component_parameters["inlet"]["Pt"] * 1e3 # Pa
        FAR = self.component_parameters["inlet"]["FAR"]
        M = self.component_parameters["inlet"]["M"]
        exit_Tt = self.component_parameters["Tt exit"]
        # Total Temperature & Heat Release
        self.inlet = Station(W, Tt, Pt, FAR=FAR, M=M)
        self.exit = copy.deepcopy(self.inlet)
        self.exit.Tt = exit_Tt
        self.exit.FAR = Burner.get_FAR(self.exit.Tt, self.inlet.Tt, self.inlet.FAR, self.LHV, self.eta, self) 
        q = self.exit.FAR * self.LHV * self.eta / (1 + self.exit.FAR)
        # Chapmann-Jouguet (CJ) Theory
        constant_gamma_CJ_state = self.solve_CJ(q, constant_gamma=True)
        variable_gamma_CJ_state = self.solve_CJ(q, constant_gamma=False)
        # Zeldovich - von Neumann - Doring Theory (ZND)


    # Vee-Gutter Method
    def get_Me(self, A, gamma):
        return numpy.sqrt(((2*(gamma - 1) - gamma*A**2 + numpy.sqrt((gamma*A**2 - 2*gamma + 2)**2 + 2*((gamma - 1)**2)*(A**2 - 2)))) / ((gamma - 1)*(A**2 - 2)))

    # Vee-Gutter Method
    def get_A(self, q):
        Mi = self.inlet.M
        gamma_i = self.inlet.gamma
        return ((1 + gamma_i*Mi**2*(1-self.CD/2)) / (gamma_i*Mi)) * numpy.sqrt(((gamma_i - 1)/(1 + (gamma_i - 1)/2*Mi**2)) * (1 / (1 + (q/self.inlet.ht))))

    # Vee-Gutter Method 
    def get_loss(self, Mi, Me, gamma_i, gamma_e):
        return (1 + gamma_i*Mi**2*(1 - self.CD/2)*((1 + (gamma_e - 1)/2*Me**2)**(gamma_e/(gamma_e-1)))) / ((1 + gamma_e*Me**2)*((1 + (gamma_i - 1)/2*Mi**2)**(gamma_i/(gamma_i-1))))

    def get_exit(self, toggle:str):
        if not hasattr(self, "inlet") or not hasattr(self, "PR_dry") or not hasattr(self, "PR_wet") or not hasattr(self, "Me_on") or not hasattr(self, "Me_off"):
            raise ValueError("need to define inlet and pressure loss attributes before applying to exit state.")
        match toggle.lower():
            case "off":
                exit = copy.deepcopy(self.exit)
                exit.set_statics(self.Me_off)
                exit.Pt = self.inlet.Pt * self.PR_dry
            case "on":
                exit = copy.deepcopy(self.exit)
                exit.set_statics(self.Me_on)
                exit.Pt = self.inlet.Pt * self.PR_wet
        return exit

    def solve_CJ(self, q, constant_gamma=True):
        match constant_gamma:
            case True:
                # CJ Exit (constant gamma)
                a1 = numpy.sqrt(self.inlet.gamma * self.inlet.R * self.inlet.T)
                heat_release_parameter = (self.inlet.gamma**2 - 1)*q / (2 * a1**2)
                MCJ = numpy.sqrt(1 + heat_release_parameter) + numpy.sqrt(heat_release_parameter)
                D = MCJ*a1 # CJ Velocity
                P2 = self.inlet.P * ((1 + self.inlet.gamma*MCJ**2) / (1 + self.inlet.gamma))
                rho2 = self.inlet.rho * ((1 + self.inlet.gamma)*MCJ**2 / (1 + self.inlet.gamma*MCJ**2))
                T2 = self.inlet.T * (P2/self.inlet.P) / (rho2/self.inlet.rho)
            case False:
                # CJ Exit (variable gamma)
                B = self.inlet.gamma*(self.exit.gamma**2 - 1)*(1/(self.inlet.gamma-1) + q/a1**2) - self.exit.gamma**2
                MCJ = numpy.sqrt((B + numpy.sqrt(B**2 - self.exit.gamma**2)) / self.inlet.gamma)
                D = MCJ*a1 # CJ Velocity
                P2 = self.inlet.P * ((1 + self.inlet.gamma*MCJ**2) / (1 + self.exit.gamma))
                rho2 = self.inlet.rho * ((1 + self.exit.gamma)*self.inlet.gamma*MCJ**2 / (self.exit.gamma*(1 + self.inlet.gamma*MCJ**2)))
                T2 = (P2/(rho2*self.exit.R))
        a2 = D * (self.inlet.rho / rho2)
        u2 = D - a2
        return [MCJ, D, P2, rho2, T2, a2, u2]

    def solve_znd(self, q):
        [MCJ, _, _, _, _, _, _] = self.solve_CJ(q, constant_gamma=True)
        # von Neumann state (post normal shock)
        _, PvN_P1, rhovN_rho1, TvN_T1, PtvN_Pt1, _, MvN = normal_shock(MCJ, self.inlet.gamma, lookup_key="M")
        PvN = PvN_P1 * self.inlet.P
        PtvN = PtvN_Pt1 * self.inlet.Pt
        rhovN = rhovN_rho1 * self.inlet.rho
        TvN = TvN_T1 * self.inlet.T
        TtvN = self.inlet.Tt
        # Rayleigh Flow Heat Addition to a sonic state
        _, P1_Pstar, Pt1_Ptstar, T1_Tstar, Tt1_Ttstar, rho1_rhostar = rayleigh(parameter=MCJ, gamma=self.inlet.gamma, lookup_key="M")
        Pstar = self.inlet.P / P1_Pstar
        Ptstar = self.inlet.Pt / Pt1_Ptstar
        Ttstar = self.inlet.Tt / Tt1_Ttstar
        Tstar = self.inlet.T / T1_Tstar
        rhostar = self.inlet.rho / rho1_rhostar
        # Chemistry Model (one-step)


class Nozzle:
    def __init__(self, upstream:Station, cycle_parameters=None, offdesign_parameter=None, component_parameters=None):
        if cycle_parameters != None:
            # CYCLE ANALYSIS
            self.cycle_parameters = cycle_parameters
            self.geometry = self.cycle_parameters["C/CD"]
            self.engine = self.cycle_parameters["engine"]
            self.Pback = self.engine.ambient.P
            self.CD = self.cycle_parameters["discharge coefficient"]
            self.CV = self.cycle_parameters["velocity coefficient"]
            self.solve_exit(upstream)
            
        # COMPONENT DESIGN
        if component_parameters != None:
            self.design_component(component_parameters)

    # Cycle method
    def solve_exit(self, upstream):
        # Handle Converging or Converging-Diverging nozzle geometries
        match self.geometry:
            case "C": 
                self.solve_converging(upstream)
            case "CD": 
                self.solve_CD(upstream)

    # Cycle method
    def solve_converging(self, upstream):
        self.inlet = upstream
        gamma = self.inlet.gamma
        self.critical_NPR = (1 + ((gamma-1) / 2))**(gamma / (gamma-1))
        self.NPR = self.inlet.Pt / self.Pback
        self.exit = copy.deepcopy(self.inlet)
        self.exit.idx = 8 
        if self.NPR >= self.critical_NPR:
            # Choked
            self.choked = True
            self.exit.M = 1
        else:
            # Unchoked
            self.choked = False
            self.exit.P = self.Pback
            self.exit.T = self.exit.Tt * (1/self.NPR)**((gamma - 1) / gamma)
            self.exit.V = numpy.sqrt(2 * self.inlet.cp * (self.exit.Tt - self.exit.T))
            self.exit.M = self.exit.V / numpy.sqrt(gamma * self.inlet.R * self.exit.T)
        self.exit.set_statics(self.exit.M)

    # Cycle method
    def solve_CD(self, upstream):
        # This function forces the throat to always be choked (CHECK THIS)
        self.inlet = upstream
        gamma = self.inlet.gamma
        self.NPR = self.inlet.Pt / self.Pback
        self.NPRcrit = ((gamma + 1) / 2)**(gamma / (gamma - 1))
        self.exit = copy.deepcopy(self.inlet)
        self.throat = copy.deepcopy(self.inlet)
        self.throat.idx = 8
        self.exit.idx = 9
        if self.NPR >= self.NPRcrit:
            # Choked Throat
            self.choked = True
            self.throat.M = 1
        else:                                        
            # Unchoked Throat
            self.choked = False
            self.throat.M = numpy.sqrt( (2/(gamma-1)) * ((self.NPR)**((gamma-1)/gamma) - 1) )
        self.throat.set_statics(self.throat.M)
        # Exit 
        self.exit.P = self.Pback # (Enforcing Perfectly Expanded Flow for Optimimum Design Point Cycle)
        self.exit.M = numpy.sqrt((2/(gamma - 1)) * ((self.exit.Pt/self.exit.P)**((gamma-1)/gamma) - 1))
        self.exit.set_statics(self.exit.M)

    # Cycle method for performing preliminary component design ("specification" portion of the component design parameters)
    # Only call this after performing cycle analysis, NOT component design
    def get_specification(self):
        specification = {
            "W": self.inlet.W,
            "Pt": self.inlet.Pt / 1000,
            "Tt": self.inlet.Tt,
            "FAR": self.inlet.FAR,
            "M": self.inlet.M
        }
        return specification

    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        self.type = self.component_parameters["type"]
        self.geometry = self.component_parameters["geometry"]
        W = self.component_parameters["W"]
        Pt = self.component_parameters["Pt"] # Pa
        Tt = self.component_parameters["Tt"] # K
        FAR = self.component_parameters["FAR"]
        M = self.component_parameters["Min"]
        self.Pback = self.component_parameters["Pback"] # Pa
        self.inlet = Station(W, Tt, Pt, FAR=FAR, M=M)
        match self.geometry:
            case "C": 
                self.solve_converging(self.inlet)
                self.alpha = numpy.deg2rad(self.component_parameters["half angle"])
                self.r_inlet = numpy.sqrt(self.inlet.area / numpy.pi)
                self.r_exit = numpy.sqrt(self.exit.area / numpy.pi)
                self.length = (self.r_inlet - self.r_exit) / numpy.tan(self.alpha)
                self.r_coords = [self.r_inlet, self.r_exit]
                self.z_coords = [0, self.length]
                match self.type:
                    case "conical":
                        self.CA = (1 + numpy.cos(self.alpha)) / 2
                    case "rectangular":
                        self.CA = numpy.sin(self.alpha) / self.alpha
            case "CD": 
                self.solve_CD(self.inlet)
                self.C_alpha = numpy.deg2rad(self.component_parameters["converging half angle"])
                self.CD_alpha = numpy.deg2rad(self.component_parameters["diverging half angle"])
                self.r_inlet = numpy.sqrt(self.inlet.area / numpy.pi)
                self.r_th = numpy.sqrt(self.throat.area / numpy.pi)
                self.r_exit = numpy.sqrt(self.exit.area / numpy.pi)
                self.converging_length = (self.r_inlet - self.r_th) / numpy.tan(self.C_alpha)
                self.diverging_length = (self.r_exit - self.r_th) / numpy.tan(self.CD_alpha)
                self.total_length = self.converging_length + self.diverging_length
                self.r_coords = [self.r_inlet, self.r_th, self.r_exit]
                self.z_coords = [0, self.converging_length, self.total_length]
                match self.type:
                    case "conical":
                        self.CA = (1 + numpy.cos(self.CD_alpha)) / 2
                    case "rectangular":
                        self.CA = numpy.sin(self.CD_alpha) / self.CD_alpha

    def get_results(self):
        return list(zip(self.r_coords, self.z_coords))

    # Off-Design Residual
    def choked_Wc(self, A8):
        gamma = self.inlet.gamma
        return A8 * self.inlet.Pt / numpy.sqrt(self.inlet.Tt) * numpy.sqrt(2 * gamma / (self.inlet.R * (gamma - 1)) * ((1/self.NPR)**(2 / gamma) - (1/self.NPR)**((gamma + 1) / gamma)))

    # Off-Design Residual
    def unchoked_Wc(self, A8):
        gamma = self.inlet.gamma
        return A8 * self.inlet.Pt / numpy.sqrt(self.inlet.Tt) * numpy.sqrt(gamma / self.inlet.R) * (2 / (gamma + 1)) ** ((gamma + 1) / (2 * (gamma - 1)))


class Recuperator:
    # Source: https://doi.org/10.1063/1.555744
    POWERS = numpy.array([1.0, 0.5, 0.0, -1.0, -2.0, -3.0, -4.0])
    A_COEFFS = numpy.array([0.128517, 2.60661, -1.00000, -0.709661, 0.662534, -0.197846, 0.00770147])
    B_COEFFS = numpy.array([0.465601, 1.26469, -0.511425, 0.274600])
    C_COEFFS = numpy.array([0.239503, 0.00649768, 1.00000, -1.92615, 2.00383, -1.07553, 0.229414])
    D_COEFFS = numpy.array([0.402287, 0.356603, -0.163159, 0.138079, -0.0201725])

    def __init__(self, cold_inlet:Station, cycle_parameters=None, component_parameters=None):
        if cycle_parameters != None:
            # CYCLE ANALYSIS
            self.cycle_parameters = cycle_parameters
            self.engine = cycle_parameters["engine"]
            self.Mexit_cold = cycle_parameters["cold exit M"]
            self.Mexit_hot = cycle_parameters["hot exit M"]
            self.pi_cold = cycle_parameters["pi_cold"]
            self.pi_hot = cycle_parameters["pi_hot"]
            self.delta_ht = cycle_parameters["delta_ht"] * 10**3 # kJ/kg to J/kg

            self.cold_inlet = copy.deepcopy(cold_inlet)
            self.cold_inlet.idx = "3.06"
            self.cold_exit = copy.deepcopy(self.cold_inlet)
            self.cold_exit.idx = "3.07"
            self.cold_exit.Tt = self.cold_exit.T_from_H(self.cold_inlet.ht+self.delta_ht, self.cold_exit.FAR, 1800, self.cold_inlet.Tt)
            self.cold_exit.Pt *= self.pi_cold
            self.cold_exit.M = self.Mexit_cold
            self.cold_exit.set_statics(self.cold_exit.M)
    
        if component_parameters is not None:
            # COMPONENT DESIGN
            self.design_component(component_parameters)

    def pass_hot_stream(self, hot_upstream):
        self.hot_inlet = hot_upstream
        self.hot_inlet.idx = "6.07"
        self.hot_exit = copy.deepcopy(self.hot_inlet)
        self.hot_exit.idx = "6.08"
        hot_enthalpy_drop = (self.cold_exit.W/self.hot_exit.W)*self.delta_ht
        self.hot_exit.Tt = self.cold_exit.T_from_H(self.hot_inlet.ht-hot_enthalpy_drop, self.hot_exit.FAR, self.hot_inlet.Tt, 0)
        self.hot_exit.Pt *= self.pi_hot
        self.hot_exit.M = self.Mexit_hot
        self.hot_exit.set_statics(self.hot_exit.M)
        return self.hot_exit

    def design_component(self, component_parameters):
        self.component_parameters = component_parameters
        match self.component_parameters["geometry"].lower():
            case "shell and tube":
                self.solve_shell_tube()
            case "concentric tube":
                self.solve_concentric()
            case "plate fin":
                self.solve_plate_fin()
            case "primary surface":
                self.solve_primary_surface()
            case _:
                raise ValueError("No Valid Geometry Chosen. Choose from available geometries.")

    def solve_concentric(self):
        # Design Parameters
        self.L = self.component_parameters["length"]
        self.Ds = self.component_parameters["outer tube inner diameter"]
        self.Do = 2 * self.component_parameters["inner tube outer radius"] 
        self.Di = self.Do - 2 * self.component_parameters["inner tube thickness"]
        self.kw = self.component_parameters["material"]["thermal conductivity"]
        self.num_tubes = self.component_parameters["number of tubes"]
        cold_flow = self.component_parameters["cold"]
        hot_flow = self.component_parameters["hot"]
        self.cold_inlet = Station(cold_flow["W"] / self.num_tubes, cold_flow["Tt"], cold_flow["Pt"])
        self.hot_inlet = Station(hot_flow["W"] / self.num_tubes, hot_flow["Tt"], hot_flow["Pt"])
        self.cold_exit = copy.deepcopy(self.cold_inlet)
        self.hot_exit = copy.deepcopy(self.hot_inlet)
        tolerance = 1e-3
        iterations = 100
        # Geometry Checks
        if self.Di <= 0: raise ValueError(f"Inner tube thickness leaves Di = {self.Di:.4f} m.")
        if self.Ds <= self.Do: raise ValueError(f"Shell inner diameter {self.Ds} m must exceed inner tube outer diameter {self.Do} m.")
        # Flow Areas
        self.A_c = numpy.pi * self.Di**2 / 4 
        self.A_h = numpy.pi * (self.Ds**2 - self.Do**2) / 4
        # Hydraulic Diameter
        self.Dh_c = self.Di
        self.Dh_h = self.Ds - self.Do
        # Iterate to solve for cold and hot exit Tt
        for _ in range(iterations):
            Tc_mean = (self.cold_inlet.Tt + self.cold_exit.Tt) / 2
            Th_mean = (self.hot_inlet.Tt + self.hot_exit.Tt) / 2
            cp_mean_c = (self.cold_inlet.cp + self.cold_exit.cp) / 2
            cp_mean_h = (self.hot_inlet.cp + self.hot_exit.cp) / 2
            h_c, Re_c, rho_c = self.get_h(Tc_mean, self.cold_inlet, cp_mean_c, self.Dh_c, self.A_c)
            h_h, Re_h, rho_h = self.get_h(Th_mean, self.hot_inlet, cp_mean_h, self.Dh_h, self.A_h)
            UA = 1.0 / (1 / (h_c*numpy.pi*self.Di* self.L) + numpy.log(self.Do/self.Di) / (2*numpy.pi*self.kw*self.L) + 1 / (h_h*numpy.pi*self.Do*self.L))
            Cc = self.cold_inlet.W*cp_mean_c
            Ch = self.hot_inlet.W*cp_mean_h
            Cmin = min(Cc, Ch) 
            Cmax = max(Cc, Ch) 
            NTU = UA / Cmin
            Cr = Cmin / Cmax
            effectiveness = self.eps_counterflow(NTU, Cr)
            Q = effectiveness * Cmin * (self.hot_inlet.Tt - self.cold_inlet.Tt)
            Tc_new = self.cold_inlet.Tt + Q/Cc
            Th_new = self.hot_inlet.Tt - Q/Ch
            done = abs(Tc_new - self.cold_exit.Tt) < tolerance and abs(Th_new - self.hot_exit.Tt) < tolerance
            self.cold_exit.Tt = Tc_new
            self.hot_exit.Tt = Th_new
            if done:
                break
        else:
            raise RuntimeError(f"Concentric tube solution did not converge in {iterations} iterations.")
        # Results
        self.NTU = NTU
        self.UA = UA
        self.Re_c = Re_c
        self.Re_h = Re_h
        self.effectiveness = effectiveness
        self.Q = Q * self.num_tubes
        self.delta_ht = Q / self.cold_inlet.W
        V_c = self.cold_inlet.W / (rho_c * self.A_c)
        V_h = self.hot_inlet.W / (rho_h * self.A_h)
        self.dP_c = self.friction_factor(Re_c) * self.L / self.Dh_c * rho_c * V_c**2 / 2
        self.dP_h = self.friction_factor(Re_h) * self.L / self.Dh_h * rho_h * V_h**2 / 2
        self.cold_exit.Pt -= self.dP_c
        self.hot_exit.Pt -= self.dP_h
        self.pi_cold = self.cold_exit.Pt / self.cold_inlet.Pt
        self.pi_hot = self.hot_exit.Pt / self.hot_inlet.Pt


    def solve_shell_tube(self):
        pass
    def solve_plate_fin(self):
        pass
    def solve_primary_surface(self):
        pass

    def _temperature_term(self, T, coeffs):
        Tr = numpy.asarray(T) / 132.5
        return numpy.sum(coeffs * Tr[..., None] ** self.POWERS, axis=-1)

    def _density_term(self, rho, coeffs):
        rho_r = numpy.asarray(rho) / 314.3
        n = numpy.arange(1, len(coeffs) + 1)
        return numpy.sum(coeffs * rho_r[..., None] ** n, axis=-1)

    def get_mu(self, T, rho):
        return 6.16090e-6 * (self._temperature_term(T, self.A_COEFFS) + self._density_term(rho, self.B_COEFFS))

    def get_k(self, T, rho):
        return 25.9778e-3 * (self._temperature_term(T, self.C_COEFFS) + self._density_term(rho, self.D_COEFFS))

    def friction_factor(self, Re):
        return 64.0 / Re if Re < 2300 else (0.790 * numpy.log(Re) - 1.64) ** -2
 
    def get_Nu(self, Re, Pr):
        if Re < 2300:
            return 3.66
        f = self.friction_factor(Re)
        return (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * numpy.sqrt(f / 8) * (Pr**(2 / 3) - 1))

    def get_h(self, Tt, station:Station, cp, Dh, area):
        rho = station.Pt/(station.R*Tt)
        mu = self.get_mu(Tt, rho)
        Re = self.hot_inlet.W * Dh / (area * mu)
        k = self.get_k(Tt, rho)
        Pr = Station.Pr(cp,mu,k)
        Nu = self.get_Nu(Re, Pr)
        h = Nu * k / Dh
        return h, Re, rho

    def eps_counterflow(self, NTU, Cr):
        if abs(1 - Cr) < 1e-9:
            return NTU / (1 + NTU)
        e = numpy.exp(-NTU * (1 - Cr))
        return (1 - e) / (1 - Cr * e)

    def get_results(self):
        results = {
            "cold pressure ratio": self.pi_cold,
            "hot pressure ratio": self.pi_hot,
            "effectiveness": self.effectiveness,
            "delta ht": self.delta_ht,
            "number of tubes": self.num_tubes,
            "cold": {
                "thermo": {
                    "mass flow": self.cold_inlet.W,
                    "inlet Tt": self.cold_inlet.Tt, 
                    "exit Tt": self.cold_exit.Tt,
                    "inlet Pt": self.cold_inlet.Pt,
                    "exit Pt": self.cold_exit.Pt
                },
                "geometry": {
                    "hydraulic diameter": self.Dh_c,
                    "flow area": self.A_c
                }
            },
            "hot": {
                "thermo": {
                    "mass flow": self.hot_inlet.W,
                    "inlet Tt": self.hot_inlet.Tt, 
                    "exit Tt": self.hot_exit.Tt,
                    "inlet Pt": self.hot_inlet.Pt,
                    "exit Pt": self.hot_exit.Pt
                },
                "geometry": {
                    "hydraulic diameter": self.Dh_h,
                    "flow area": self.A_h
                }
            }
        }
        return results


class Map:
    def __init__(self, map_data:dict, beta_d=5):
        self.data = map_data
        self.beta_d = beta_d
        # To interpolate between speeds as well as beta
        pairs = sorted((float(speed_key), speed_key) for speed_key in map_data)
        self.speeds = numpy.array([pair[0] for pair in pairs])
        self._keys = [pair[1] for pair in pairs]
        self.Wc_scale_factor = self.PR_scale_factor = self.e_scale_factor = 1 # Defaults

    def get_raw_state(self, N, beta):
        v = numpy.array([[numpy.interp(beta, self.data[key]["beta"], self.data[key][parameter]) for parameter in ("Wc", "PR", "e")] for key in self._keys])
        return tuple(numpy.interp(N, self.speeds, v[:, i]) for i in range(3))

    def scale_map(self, design_Wc, design_PR, design_e):
        Wc, PR, e = self.get_raw_state(1.0, self.beta_d)
        self.Wc_scale_factor = design_Wc / Wc
        self.PR_scale_factor = (design_PR-1) / (PR-1)
        self.e_scale_factor = design_e / e

    def get_scaled_state(self, N, beta):
        Wc, PR, e = self.get_raw_state(N, beta)
        return self.Wc_scale_factor * Wc, 1 + self.PR_scale_factor*(PR-1), self.e_scale_factor * e

### Turbojet Core ###
class Engine:
    def __init__(self, parameters):
        self.set_design_point(parameters)

    @property
    def components(self): return self._components

    @components.setter
    def components(self, value): self._components = value

    def set_design_point(self, parameters):
        # Handle user errors in engine parameters
        if "log path" in parameters:
            self.log_path = parameters["log path"]
        else:
            self.log_path = "engine_log.txt"
        if "mdot" in parameters and "diameter" in parameters:
            raise ValueError("Error. Cannot have two sizing parameters. Must choose either inlet mass flow or fan face diameter.")
        else:
            if "mdot" in parameters: 
                self.W = parameters["mdot"] # kg/sec
            elif "diameter" in parameters: 
                self.diameter = parameters["diameter"] # inches
        if "TET" in parameters and "mdotf" in parameters:
            raise ValueError("Error. Cannot have two burner parameters. Must choose either TET or fuel mass flow rate.")
        else:
            if "TET" in parameters: 
                self.TET = parameters["TET"] # K
            if "mdotf" in parameters: 
                self.Wf = parameters["mdotf"] # kg/sec
        self.spools = parameters["spools"]
        self.LHV = parameters["LHV"]
        self.Minf = parameters["Minf"]
        self.altitude = parameters["altitude"]
        self.ambient = Ambient(self.altitude, Minf=self.Minf)
        self.parameters = parameters
        # Include the engine object in each set of component parameters
        for component_name in parameters:
            if isinstance(parameters[component_name], dict):
                parameters[component_name]["engine"] = self
            elif isinstance(parameters[component_name], list):
                for component_parameters in parameters[component_name]:
                    component_parameters["engine"] = self
        self.components = []
        # Inlet
        self.inlet = Inlet(parameters["intake"])
        self.components.append(self.inlet)
        # Compressors
        self.compressors = []
        for idx, compressor_parameters in enumerate(parameters["compressors"]):
            compressor = Compressor(self.components[idx].exit, compressor_parameters)
            self.components.append(compressor)
            self.compressors.append(compressor)
        # Burner
        self.burner = Burner(self.components[-1].exit, parameters["burner"])
        self.components.append(self.burner)
        # Turbines
        self.turbines = []
        for idx, turbine_parameters in enumerate(parameters["turbines"]):
            turbine = Turbine(self.components[idx + len(self.compressors) + 1].exit, self.compressors[len(self.compressors)-1-idx], turbine_parameters)
            self.components.append(turbine)
            self.turbines.append(turbine)
        # Afterburner
        if "afterburner" in parameters: 
            self.afterburner = Afterburner(self.components[-1].exit, parameters["afterburner"])
            self.components.append(self.afterburner)
        # Nozzle
        # if "exhaust" in parameters:
        self.exhaust = Nozzle(self.components[-1].exit, parameters["exhaust"])
        self.components.append(self.exhaust)
        # Recuperator
        if "recuperator" in parameters: 
            self.add_recuperator(parameters["recuperator"])

    # Add a recuperator to the engine
    def add_recuperator(self, parameters):
        for idx, component in enumerate(self.components):
            if isinstance(component, Burner): 
                insert_idx = idx
                recuperator = Recuperator(self.components[idx - 1].exit, parameters)
                component.solve_exit(recuperator.cold_exit)
            elif isinstance(component, Turbine):
                component.solve_exit(self.components[idx-1].exit)
            elif not isinstance(component, Turbine) and isinstance(self.components[idx - 1], Turbine):
                component.solve_exit(recuperator.pass_hot_stream(self.components[idx-1].exit))
            elif idx > 2:
                component.solve_exit(self.components[idx - 1].exit)
        self.components.insert(insert_idx, recuperator)
        self.recuperator = recuperator


    def calculate_residuals(self, iterators:list, operating_condition:dict, throttle_setting:dict): 
        # Design Parameters
        altitude = operating_condition["altitude"]
        Mach = operating_condition["Mach"]
        beta = iterators[0]
        off_parameters = copy.deepcopy(self.parameters)
        off_parameters["altitude"] = altitude
        off_parameters["Minf"] = Mach
        off_parameters["beta"] = beta
        if "TET" in throttle_setting:
            TET = throttle_setting["TET"]
            N = iterators[1]
        elif "N" in throttle_setting:
            N = throttle_setting["N"]
            TET = iterators[1]
        else:
            raise ValueError("Must input either TET or N for throttle setting.")
        off_parameters["TET"] = TET
        # Update off-design parameters with Compressor Map Values
        Wc, PRc, ec = self.compressor_map.get_scaled_state(N, beta)
        ambient = Ambient(altitude, Minf=Mach)
        W = Wc * (ambient.Pt*self.inlet.Pt_recovery)/Station.Pref / numpy.sqrt(ambient.Tt/Station.Tref)
        off_parameters["mdot"] = W
        off_parameters["compressors"][0]["PR"] = PRc
        off_parameters["compressors"][0]["e"] = ec
        # Design Point Reference Values
        A8 = self.exhaust.exit.area # converging nozzle for now
        capacity = self.turbines[0].inlet.Wc
        # Off-Design
        off_design = Engine(off_parameters)
        # Residuals
        mass_flow = capacity * (off_design.turbines[0].inlet.Pt/Station.Pref) / numpy.sqrt(off_design.turbines[0].inlet.Tt/Station.Tref)
        if off_design.exhaust.choked == True:
            nozzle_Wc = off_design.exhaust.choked_Wc(A8)
        else:
            nozzle_Wc = off_design.exhaust.unchoked_Wc(A8)
        nozzle_flow = nozzle_Wc * (off_design.exhaust.inlet.Pt/Station.Pref) / numpy.sqrt(off_design.exhaust.inlet.Tt/Station.Tref)
        turbine_residual = (off_design.exhaust.inlet.W - mass_flow) / mass_flow
        nozzle_residual = (nozzle_flow - mass_flow) / mass_flow
        return numpy.array([turbine_residual, nozzle_residual]), off_design


    def solve_offdesign_point(self, operating_condition, throttle_setting, map=None, iterators=None):
        tolerance = 1e-6
        if map is None:
            with open(directory + "\data\compressor_map.json", "r") as file:
                map_data = json.load(file)
                self.compressor_map = Map(map_data)
        else:
            self.compressor_map = map
        self.compressor_map.scale_map(self.inlet.exit.Wc, self.compressors[0].PR, self.compressors[0].e_t)
        if iterators is None:
            # Default states
            if "TET" in throttle_setting:
                iterators = [self.compressor_map.beta_d, 1]
            elif "N" in throttle_setting:
                iterators = [self.compressor_map.beta_d, self.burner.exit.Tt]
        solution, _, converged, message = fsolve(lambda x: self.calculate_residuals(x, operating_condition, throttle_setting)[0], iterators, full_output=True, xtol=1e-10)
        residuals, off_design = self.calculate_residuals(solution, operating_condition, throttle_setting)
        if converged != 1 or numpy.max(abs(residuals)) > tolerance:
            raise RuntimeError(f"No convergence {list(throttle_setting.values())[0]:.4f}: {message}")
        return off_design.solve_performance()


    # Retrieve flow properties at every station
    def get_station_data(self): 
        raw_data = list()
        if "recuperator" in self.parameters:
            for component in self.components:
                if isinstance(component, Inlet):
                    raw_data.append(component.freestream.get_properties())
                    raw_data.append(component.inlet.get_properties())
                    raw_data.append(component.exit.get_properties())
                elif isinstance(component, Recuperator):
                    raw_data.append(component.cold_exit.get_properties())
                elif isinstance(component, Turbine):
                    raw_data.append(component.exit.get_properties())
                    raw_data.append(self.recuperator.pass_hot_stream(component.exit).get_properties())
                elif isinstance(component, Nozzle) and component.geometry=="CD":
                    raw_data.append(component.throat.get_properties())
                    raw_data.append(component.exit.get_properties())
                else:
                    raw_data.append(component.exit.get_properties())
        else:
            for component in self.components:
                if isinstance(component, Inlet):
                    raw_data.append(component.freestream.get_properties())
                    raw_data.append(component.inlet.get_properties())
                    raw_data.append(component.exit.get_properties())
                elif isinstance(component, Nozzle) and component.geometry=="CD":
                    raw_data.append(component.throat.get_properties())
                    raw_data.append(component.exit.get_properties())
                else:
                    raw_data.append(component.exit.get_properties())
        rounded_data = numpy.round(numpy.array(raw_data, dtype=float), 6).tolist()
        station_data = pandas.DataFrame(rounded_data, columns=Station.column_names)
        return station_data


    # Retrieve flow properties at every station
    def solve_performance(self, filename=None): 
        # Performance Parameters
        station_data = self.get_station_data()
        W = station_data["W [kg/sec]"].values
        V = station_data["V [m/sec]"].values
        P = station_data["Ps [kPa]"].values
        A = station_data["Area [m^2]"].values
        if hasattr(self, "afterburner"):
            Wf = self.afterburner.exit.Wf
        else:
            Wf = self.burner.exit.Wf
        pressure_thrust = A[-1] * ((P[-1]*1000) - self.ambient.P)
        pressure_power = pressure_thrust * V[-1]
        # Thrust
        thrust = V[-1]*W[-1] - V[0]*W[0] + A[-1] * ((P[-1]*1000) - self.ambient.P)
        # Specific Thrust
        T_ma = thrust / W[0]
        # Thrust Specific Fuel Consumption (TSFC)
        TSFC = (Wf / thrust) * 10**6
        # Propulsive Efficiency
        eta_p = thrust*V[0] / (0.5*W[-1]*V[-1]**2 - 0.5*W[0]*V[0]**2 + pressure_power) 
        # Thermal Efficiency
        eta_th = (0.5*W[-1]*V[-1]**2 - 0.5*W[0]*V[0]**2) / (Wf*self.LHV) 
        # Overall Efficiency
        eta_o = eta_p * eta_th 
        performance = pandas.DataFrame({
                                         "Specific Thrust [m/sec]": T_ma,
                                         "TSFC [g/(sec*kN)]": TSFC,
                                         "Thrust [N]": thrust,
                                         "Propulsive Efficiency": eta_p,
                                         "Thermal Efficiency": eta_th,
                                         "Overall Efficiency": eta_o
                                        }, index=[0])
        if filename is not None:
            with pandas.ExcelWriter(filename) as writer:
                station_data.to_excel(writer, sheet_name="cycle", index=False)
                performance.to_excel(writer, sheet_name="performance", index=False)
        else:
            return performance


    @staticmethod
    def format_axes(ax, title, ylabel):
        ax.set_title(title, fontsize=14, weight='bold')
        ax.set_ylabel(ylabel, fontsize=12)
        ax.legend(frameon=False, loc="best")
        # Grid control
        ax.minorticks_on()
        ax.grid(True, which='major', linestyle='--', linewidth=0.7, alpha=0.7)
        ax.grid(True, which='minor', linestyle=':', linewidth=0.5, alpha=0.5)
        # Clean spines
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)


    # Plot the temperatures and pressures throughout the whole engine
    def plot_thermo(self):
        station_data = self.get_station_data()
        Tt = station_data["Tt [K]"]
        Ts = station_data["Ts [K]"]
        Pt = station_data["Pt [kPa]"]
        Ps = station_data["Ps [kPa]"]
        stations = station_data["Station"]
        marker = "o"
        size = 4
        color = "white"
        edge = 1.5
        width = 1
        plt.close("all")
        plt.style.use('seaborn-v0_8-whitegrid')
        fig, axes = plt.subplots(2, 1, figsize=(7, 7), dpi=120, sharex=True)
        # Temperatures
        axes[0].plot(stations, Tt, marker=marker, markersize=size, markerfacecolor=color, markeredgewidth=edge, linewidth=width, label="Total Temperature")
        axes[0].plot(stations, Ts, marker=marker, markersize=size, markerfacecolor=color, markeredgewidth=edge, linewidth=width, label="Static Temperature")
        Engine.format_axes(axes[0], "Temperature", "Temperature [K]")
        # Pressures
        axes[1].plot(stations, Pt, marker=marker, markersize=size, markerfacecolor=color, markeredgewidth=edge, linewidth=width, label="Total Pressure")
        axes[1].plot(stations, Ps, marker=marker, markersize=size, markerfacecolor=color, markeredgewidth=edge, linewidth=width, label="Static Pressure")
        Engine.format_axes(axes[1], "Pressure", "Pressure [kPa]")
        axes[1].set_xlabel("Station", fontsize=11)
        plt.tight_layout()
        plt.show()


    def get_specifications(self):
        specifications = dict()
        for component in self.components:
            if isinstance(component, Compressor):
                specifications["compressor"] = component.get_specification()
            elif isinstance(component, Turbine):
                specifications["turbine"] = component.get_specification()
            elif isinstance(component, Nozzle):
                specifications["nozzle"] = component.get_specification()
        return specifications

    def write_log(self, message):
        with open(self.log_path, "a") as f:
            f.write(message + "\n")

    ### FLIGHT PERFORMANCE ###
    @staticmethod
    def Cdo_correlation(Cdo):
        if Cdo > 0.8: return 0.02 + ((Cdo - 0.8)*0.286) + (0.02*(0.2**2))
        else: return 0.02 + (0.02*(0.2**2))

    @staticmethod
    def excess_power(thrust_loading, wing_loading, n, beta, num_points, K1, K2):
        # thrust_loading = 0.45
        # wing_loading = 45 * 47.88
        # n = 1
        # beta = 1
        # num_points = 100
        M = numpy.linspace(0.000001, 1, num_points)
        altitude = numpy.linspace(0, 60000, num_points) * 0.3048
        ambient = list(map(atmosphere, list(altitude)))
        temperature, pressure, rho, a = zip(*ambient)
        temperature, pressure = numpy.meshgrid(temperature, pressure)
        Tref, Pref, _, _ = atmosphere(0)
        rho, a = numpy.meshgrid(rho, a)
        temperature = temperature.T
        rho = rho.T
        M, altitude = numpy.meshgrid(M, altitude)
        gamma = 1.4
        Cdo = numpy.vectorize(Engine.Cdo_correlation)(copy.deepcopy(M))
        Pt_Ps = (1 + ((gamma - 1)/2) * M**2)**(gamma / (gamma - 1))
        alpha = Pt_Ps * pressure / Pref
        V = M * a
        q = (1/2)* rho * V**2
        Ps = V * ((alpha/beta)*thrust_loading - K1*wing_loading*(n**2)*beta/q - K2*n - (Cdo/(beta*wing_loading/q)))
        TSFC = (0.9 + 0.3 * M) * numpy.vectorize(numpy.sqrt)(temperature/Tref) 
        fs = Ps / alpha / TSFC
        fig, ax = plt.subplots()
        contour = ax.contourf(M, altitude/0.3048, fs)
        cbar = fig.colorbar(contour, ax=ax)
        # plt.show()

    @staticmethod
    def get_thrust_loading(M, altitude, beta, wing_loading, n, K1, K2, CDR, VS, acceleration):
        temperature, pressure, rho, a = atmosphere(altitude)
        Tref, Pref, _, _ = atmosphere(0)
        gamma = 1.4
        Cdo = numpy.vectorize(Engine.Cdo_correlation)(copy.deepcopy(M))
        Pt_Ps = (1 + ((gamma - 1)/2) * M**2)**(gamma / (gamma - 1))
        alpha = Pt_Ps * pressure / Pref
        V = M * a
        q = (1/2)* rho * V**2
        g = 9.8
        thrust_loading = (beta/alpha) * ((q/beta/wing_loading) * (K1 * (n*beta*wing_loading/q)**2 + K2*(n*beta*wing_loading/q) + Cdo + CDR) + (VS/V) * (acceleration/g))
        return thrust_loading

    def constraint(self, data):
        for idx, row in data.iterrows():
            M = row["M"]
            altitude = row["altitude"] * 0.3048 # m
            beta = row["beta"]
            n = row["n"]
            VS = row["VS"]
            K1 = row["K1"]
            K2 = row["K2"]
            CDR = row["CDR"]
            acceleration = row["acceleration"]
            sample_wing_loadings = numpy.linspace(20, 120, 200) * 47.88
            thrust_loadings = numpy.vectorize(Engine.get_thrust_loading)(M, altitude, beta, sample_wing_loadings, n, K1, K2, CDR, VS, acceleration)
            plt.scatter(sample_wing_loadings, thrust_loadings)
        plt.show()

    def mission(self, data):
        Tref, Pref, _, _ = atmosphere(0)
        gamma = 1.4
        for idx, row in data.iterrows():
            M = row["M"]
            altitude = row["altitude"] * 0.3048 # m
            beta = row["beta"]
            n = row["n"]
            VS = row["VS"]
            K1 = row["K1"]
            K2 = row["K2"]
            CDR = row["CDR"]
            acceleration = row["acceleration"]
            wing_loading = row["wing loading"]
            temperature, pressure, rho, a = atmosphere(altitude)
            Pt_Ps = (1 + ((gamma - 1)/2) * M**2)**(gamma / (gamma - 1))
            alpha = Pt_Ps * pressure / Pref
            TSFC = (0.9 + 0.3 * M)*numpy.sqrt(temperature/Tref)
            thrust_loading = Engine.get_thrust_loading(M, altitude, beta, wing_loading, n, K1, K2, CDR, VS, acceleration)

    def optimize(self, performance_parameter): pass
    def sensitivity_study(self): pass


### TurboFans and Variable-Bypass Ramjets ###
class BypassEngine(Engine):
    def __init__(self, engine_parameters):
        self.spools = engine_parameters["spools"]
        self.B = engine_parameters["bypass ratio"]
        self.mixed = engine_parameters["mixed"]
        self.is_fan = engine_parameters["fan"]
        self.TET = engine_parameters["TET"]
        self.LHV = engine_parameters["LHV"]
        self.Minf = engine_parameters["Minf"]
        self.altitude = engine_parameters["altitude"]
        self.ambient = Ambient(self.altitude, Minf=self.Minf)

        # Handle user errors in engine parameters
        if "mdot" in engine_parameters and "diameter" in engine_parameters:
            raise ValueError("Error. Cannot have two sizing parameters. Must choose either inlet mass flow or fan face diameter.")
        else:
            if "mdot" in engine_parameters: self.W = engine_parameters["mdot"] # kg/sec
            elif "diameter" in engine_parameters: self.diameter = engine_parameters["diameter"] # inches


    def set_components(self, parameters):
        self.parameters = parameters

        # Include the engine object in each set of component parameters
        for component_name in parameters:
            if isinstance(parameters[component_name], dict):
                parameters[component_name]["engine"] = self
            elif isinstance(parameters[component_name], list):
                for component_parameters in parameters[component_name]:
                    component_parameters["engine"] = self
        self.components = []

        # Inlet
        self.inlet = Inlet(parameters["intake"])
        self.components.append(self.inlet)

        # Compressors
        self.compressors = []
        for idx, compressor_parameters in enumerate(parameters["compressors"]):
            if idx == 0: 
                if self.is_fan:
                    compressor_parameters["fan"] = True
                    compressor = Compressor(self.inlet.root_exit, compressor_parameters, tip_upstream=self.inlet.bypass_exit)
                    self.components.append(compressor)
                    self.compressors.append(compressor)
                    continue
                else:
                    inlet = self.inlet.root_exit
            elif idx == 1 and hasattr(self.compressors[idx-1], "is_fan"): 
                inlet = self.compressors[idx-1].root_exit
            else:
                inlet = self.compressors[idx-1].exit
            compressor = Compressor(inlet, compressor_parameters)
            self.components.append(compressor)
            self.compressors.append(compressor)

        # Burner
        self.burner = Burner(self.components[-1].exit, parameters["burner"])
        self.components.append(self.burner)

        # Turbines
        self.turbines = []
        for idx, turbine_parameters in enumerate(parameters["turbines"]):
            turbine = Turbine(self.components[idx + len(self.compressors) + 1].exit, self.compressors[len(self.compressors) - 1 - idx], turbine_parameters)
            self.components.append(turbine)
            self.turbines.append(turbine)

        # Mixer & Nozzle(s)
        match self.mixed:
            case True:
                # Mixer
                if self.is_fan:
                    self.mixer = Mixer(self.turbines[-1].exit, self.compressors[0].tip_exit)
                else:
                    self.mixer = Mixer(self.turbines[-1].exit, self.inlet.bypass_exit)
                self.exhaust = Nozzle(self.mixer.exit, parameters["exhaust"])
                self.components.append(self.mixer)
                self.components.append(self.exhaust)
            case False:
                # Cold Nozzle
                if self.is_fan:
                    self.cold_nozzle = Nozzle(self.compressors[0].tip_exit, parameters["cold nozzle"])
                else:
                    self.cold_nozzle = Nozzle(self.inlet.bypass_exit, parameters["cold nozzle"])
                self.components.insert(2, self.cold_nozzle)
                self.exhaust = Nozzle(self.turbines[-1].exit, parameters["nozzle"])
                self.components.append(self.exhaust)

        # Check for an afterburner in the user input parameters
        # if "afterburner" in parameters: self.add_afterburner(parameters["afterburner"])

    # Retrieve flow properties at every station
    def get_station_data(self): 
        raw_data = list()
        
        for component in self.components:
            if isinstance(component, Inlet):
                raw_data.append(component.freestream.get_properties())
                raw_data.append(component.inlet.get_properties())
                raw_data.append(component.bypass_exit.get_properties())
                raw_data.append(component.root_exit.get_properties())
            elif isinstance(component, Compressor):
                if hasattr(component, "is_fan"):
                    raw_data.append(component.root_exit.get_properties())
                    raw_data.insert(-2, component.tip_exit.get_properties())
                else:
                    raw_data.append(component.exit.get_properties())
            else:
                raw_data.append(component.exit.get_properties())
                    
        rounded_data = numpy.round(numpy.array(raw_data, dtype=float), 6).tolist()
        station_data = pandas.DataFrame(rounded_data, columns=Station.column_names)
        return station_data

