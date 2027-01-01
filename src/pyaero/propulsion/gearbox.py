### Module for Gearbox Design ###

import numpy as np


class GearPair:
    def __init__(
        self, z1=None, z2=None, mn=None, b=None, beta=15.0, alpha_n=20.0,
        ha_c=1.0, c_c=0.25, *, geometry_type=None, parameters=None,
    ):
        if parameters is not None:
            if any(value is not None for value in (z1, z2, mn, b)) or geometry_type is not None:
                raise ValueError("Pass either parameters or cylindrical gear arguments, not both.")
            self.parameters = dict(parameters)
        else:
            if any(value is None for value in (z1, z2, mn, b)):
                raise ValueError("z1, z2, module, and face width are required.")
            selected_type = geometry_type or (
                "spur" if np.isclose(beta, 0.0) else "helical"
            )
            if selected_type not in ("spur", "helical"):
                raise ValueError(
                    "Use parameters=... to construct bevel or worm gear pairs."
                )
            if selected_type == "spur":
                beta = 0.0
            self.parameters = {
                "type": selected_type,
                "members": {
                    "driver_teeth": z1,
                    "driven_teeth": z2,
                },
                "geometry": {
                    "normal_module_mm": mn,
                    "face_width_mm": b,
                    "helix_angle_deg": beta,
                    "normal_pressure_angle_deg": alpha_n,
                    "addendum_coefficient": ha_c,
                    "clearance_coefficient": c_c,
                },
            }

        self.geometry_type = str(self.parameters["type"]).lower()
        self._load_geometry_parameters()
        self.geometry = self._calculate_geometry()

    @classmethod
    def from_parameters(cls, parameters):
        """Create a gear pair from one stage dictionary loaded from JSON."""
        return cls(parameters=parameters)

    def _load_geometry_parameters(self):
        members = self.parameters["members"]
        geometry = self.parameters["geometry"]

        match self.geometry_type:
            case "spur" | "helical":
                self.z1 = int(members["driver_teeth"])
                self.z2 = int(members["driven_teeth"])
                module = geometry.get(
                    "normal_module_mm",
                    geometry.get("module_mm"),
                )
                self.mn = float(module)
                self.b = float(geometry["face_width_mm"])
                self.beta = (
                    0.0
                    if self.geometry_type == "spur"
                    else float(geometry.get("helix_angle_deg", 15.0))
                )
                self.alpha_n = float(
                    geometry.get(
                        "normal_pressure_angle_deg",
                        geometry.get("pressure_angle_deg", 20.0),
                    )
                )
                self.ha_c = float(geometry.get("addendum_coefficient", 1.0))
                self.c_c = float(geometry.get("clearance_coefficient", 0.25))
                if self.mn <= 0 or self.b <= 0:
                    raise ValueError("Module and face width must be positive.")
            case "bevel":
                self.z1 = int(members["driver_teeth"])
                self.z2 = int(members["driven_teeth"])
                self.b = float(geometry["face_width_mm"])
            case "worm":
                self.z1 = int(members["worm_starts"])
                self.z2 = int(members["wheel_teeth"])
                self.b = float(geometry["face_width_mm"])
            case _:
                raise ValueError(f"Unsupported gear geometry: {self.geometry_type}")

        if self.z1 <= 0 or self.z2 <= 0:
            raise ValueError("Gear member counts must be positive.")

    @property
    def ratio(self):
        """Driven speed divided by input speed."""
        return self.z2 / self.z1

    @property
    def pitch_diameters(self):
        self._require_cylindrical_geometry()
        return self.geometry["d"]

    @property
    def center_distance(self):
        self._require_cylindrical_geometry()
        return self.geometry["a"]

    def _calculate_geometry(self):
        match self.geometry_type:
            case "spur" | "helical":
                return self._calculate_cylindrical_geometry()
            case "bevel":
                return self._calculate_bevel_geometry()
            case "worm":
                return self._calculate_worm_geometry()
            case _:
                raise ValueError(f"Unsupported gear geometry: {self.geometry_type}")

    def _calculate_bevel_geometry(self):
        pass

    def _calculate_worm_geometry(self):
        pass

    def _require_cylindrical_geometry(self):
        if self.geometry_type not in ("spur", "helical"):
            raise NotImplementedError(
                f"This operation is not implemented for {self.geometry_type} gears."
            )

    def _calculate_cylindrical_geometry(self):
        beta_r = np.radians(self.beta)
        alpha_n_r = np.radians(self.alpha_n)

        mt = self.mn / np.cos(beta_r)
        alpha_t_r = np.arctan(np.tan(alpha_n_r) / np.cos(beta_r))
        beta_b_r = np.arcsin(
            np.sin(beta_r) * np.cos(alpha_n_r)
        )

        d = [z * mt for z in (self.z1, self.z2)]
        da = [
            pitch_diameter + 2 * self.ha_c * self.mn
            for pitch_diameter in d
        ]
        df = [
            pitch_diameter - 2 * (self.ha_c + self.c_c) * self.mn
            for pitch_diameter in d
        ]
        db = [
            pitch_diameter * np.cos(alpha_t_r)
            for pitch_diameter in d
        ]

        center_distance = sum(d) / 2
        contact_length = (
            sum(
                0.5 * np.sqrt(da[i] ** 2 - db[i] ** 2)
                for i in range(2)
            )
            - center_distance * np.sin(alpha_t_r)
        )

        transverse_ratio = (
            contact_length
            / (np.pi * mt * np.cos(alpha_t_r))
        )
        overlap_ratio = (
            self.b * np.sin(beta_r)
            / (np.pi * self.mn)
        )

        alpha_t_degrees = np.degrees(alpha_t_r)
        beta_b_degrees = np.degrees(beta_b_r)

        minimum_teeth = (
            2 * self.ha_c * np.cos(beta_r)
            / np.sin(alpha_t_r) ** 2
        )

        return {
            "geometry_type": self.geometry_type,
            "z": (self.z1, self.z2),
            "ratio": self.z2 / self.z1,
            "mn": self.mn,
            "mt": mt,
            "b": self.b,
            "beta": self.beta,
            "alpha_t": alpha_t_degrees,
            "beta_b": beta_b_degrees,
            "d": d,
            "da": da,
            "df": df,
            "db": db,
            "a": center_distance,
            "eps_alpha": transverse_ratio,
            "eps_beta": overlap_ratio,
            "eps_gamma": transverse_ratio + overlap_ratio,
            "z_min": minimum_teeth,
            "undercut": min(self.z1, self.z2) < minimum_teeth,
        }

    def operating_loads(self, input_rpm, power):
        if input_rpm <= 0:
            raise ValueError("Input RPM must be positive.")

        if power < 0:
            raise ValueError("Power cannot be negative.")

        match self.geometry_type:
            case "spur" | "helical":
                return self._cylindrical_loads(input_rpm, power)
            case "bevel":
                return self._bevel_loads(input_rpm, power)
            case "worm":
                return self._worm_loads(input_rpm, power)
            case _:
                raise ValueError(f"Unsupported gear geometry: {self.geometry_type}")

    def _cylindrical_loads(self, input_rpm, power):
        torque = power / (2 * np.pi * input_rpm / 60)
        pitch_diameter = self.geometry["d"][0]

        tangential_force = 2000 * torque / pitch_diameter
        alpha_t_r = np.radians(self.geometry["alpha_t"])
        beta_r = np.radians(self.beta)

        return {
            "n_in": float(input_rpm),
            "n_out": float(input_rpm / self.ratio),
            "torque_in": float(torque),
            "v": float(
                np.pi * pitch_diameter * input_rpm / 60000
            ),
            "mesh_frequency": float(
                self.z1 * input_rpm / 60
            ),
            "Ft": float(tangential_force),
            "Fr": float(
                tangential_force * np.tan(alpha_t_r)
            ),
            "Fa": float(
                tangential_force * np.tan(beta_r)
            ),
        }

    def _bevel_loads(self, input_rpm, power):
        raise NotImplementedError("Bevel-gear load equations have not been added.")

    def _worm_loads(self, input_rpm, power):
        raise NotImplementedError("Worm-gear load equations have not been added.")

    def calculate_stresses(self, loads, method="agma", **factors):
        """Dispatch stress calculations to the supported gear geometry."""
        match self.geometry_type:
            case "spur" | "helical":
                match method:
                    case "lewis":
                        return self.lewis_stress(loads, **factors)
                    case "agma":
                        return self.agma_check(loads, **factors)
                    case _:
                        raise ValueError(f"Unsupported cylindrical stress method: {method}")
            case "bevel":
                return self._bevel_stresses(loads, method=method, **factors)
            case "worm":
                return self._worm_stresses(loads, method=method, **factors)
            case _:
                raise ValueError(f"Unsupported gear geometry: {self.geometry_type}")

    def lewis_stress(self, loads, Y):
        """Return preliminary Lewis/Barth bending stress in MPa."""
        self._require_cylindrical_geometry()
        Ft = loads["Ft"]
        v = loads["v"]
        if Ft < 0 or v < 0 or Y <= 0:
            raise ValueError("Load and speed must be nonnegative and Y must be positive.")
        Kv = np.sqrt((5.56 + np.sqrt(v)) / 5.56)  # shaved or ground teeth
        return float(Kv * Ft / (self.b * self.mn * Y))

    def solve_structural(self, loads):
        """Estimate Lewis/Barth tooth-root stress without material rating."""
        self._require_cylindrical_geometry()
        beta = np.radians(self.beta)
        members = {}

        for name, teeth in (("pinion", self.z1), ("gear", self.z2)):
            virtual_teeth = teeth / np.cos(beta) ** 3
            form_factor = np.pi * (0.154 - 0.912 / virtual_teeth)
            members[name] = {
                "teeth": teeth,
                "lewis_form_factor": float(form_factor),
                "bending_stress_MPa": self.lewis_stress(
                    loads,
                    Y=form_factor,
                ),
            }

        return {
            "method": "approximate Lewis/Barth",
            "members": members,
        }

    def _dynamic_factor(self, v, Qv):
        """Return SI AGMA dynamic factor and upper speed limit (m/s)."""
        if v < 0 or not 5 <= Qv <= 12:
            raise ValueError("Speed must be nonnegative and Qv must be from 5 to 12.")
        B = 0.25 * (12 - Qv) ** (2 / 3)
        A = 50 + 56 * (1 - B)
        Kv = ((A + np.sqrt(200 * v)) / A) ** B
        v_max = (A + Qv - 3) ** 2 / 200
        return float(Kv), float(v_max)

    def _load_distribution(self, b, d, crowned=False):
        """Estimate AGMA KH for commercial enclosed gears (dimensions mm)."""
        if b <= 0 or d <= 0 or b > 17 * 25.4:
            raise ValueError("Dimensions must be positive and b must not exceed 17 in.")
        face_in = b / 25.4
        diameter_in = d / 25.4
        ratio = face_in / (10 * diameter_in)
        Cpf = (
            ratio - 0.025
            if face_in <= 1
            else ratio - 0.0375 + 0.000492 * face_in
        )
        Cma = 0.0675 + 0.0128 * face_in - 0.926e-4 * face_in**2
        return float(1 + (0.8 if crowned else 1.0) * (Cpf + Cma))

    def _pitting_geometry_factor(self):
        alpha_t = np.radians(self.geometry["alpha_t"])
        ratio = self.ratio
        spur_factor = (
            np.cos(alpha_t) * np.sin(alpha_t) / 2
            * ratio / (ratio + 1)
        )
        if self.geometry_type == "spur":
            return float(spur_factor)

        path_length = (
            self.geometry["eps_alpha"]
            * np.pi
            * self.geometry["mt"]
            * np.cos(alpha_t)
        )
        if path_length <= 0:
            raise ValueError("The pair must have a positive path of contact.")
        mN = (
            np.pi * self.mn * np.cos(np.radians(self.alpha_n))
            / (0.95 * path_length)
        )
        if mN <= 0:
            raise ValueError("The normal contact factor must be positive.")
        return float(spur_factor / mN)

    def _cycle_factors(self, cycles):
        """Return candidate AGMA bending/contact cycle factors for N >= 1e7."""
        if cycles < 1e7:
            raise ValueError("These cycle-factor fits are only specified for N >= 1e7.")
        return (
            float(1.3558 * cycles**-0.0178),
            float(1.4488 * cycles**-0.023),
        )

    def agma_check(
        self, loads, YJ, hours=10000, Qv=11, Ko=1.25, Ks=1.0, KB=1.0,
        ZE=191.0, St=450.0, Sc=1550.0, Ytheta=1.0, YZ=1.0, ZR=1.0, ZW=1.0,
    ):
        """Estimate pinion AGMA bending/contact stresses and safety factors.

        Dimensions are mm, force N, speed m/s, life hours, and stress/strength
        MPa. Chart- and material-dependent factors are caller inputs.
        Preliminary estimate only; not a standards-compliance determination.
        """
        self._require_cylindrical_geometry()
        factors = (YJ, Ko, Ks, KB, ZE, St, Sc, Ytheta, YZ, ZR, ZW, hours)
        if any(value <= 0 for value in factors):
            raise ValueError("AGMA factors, strengths, and service life must be positive.")
        Ft = loads["Ft"]
        rpm = loads["n_in"]
        v = loads["v"]
        if Ft < 0 or rpm <= 0 or v < 0:
            raise ValueError("Load and speed values are invalid.")

        Kv, v_max = self._dynamic_factor(v, Qv)
        KH = self._load_distribution(self.b, self.geometry["d"][0])
        ZI = self._pitting_geometry_factor()
        K = Ft * Ko * Kv * Ks * KH
        sigma_F = K * KB / (self.b * self.geometry["mt"] * YJ)
        sigma_H = ZE * np.sqrt(
            K * ZR / (self.geometry["d"][0] * self.b * ZI)
        )
        YN, ZN = self._cycle_factors(60 * rpm * hours)
        SF = np.inf if sigma_F == 0 else St * YN / (Ytheta * YZ) / sigma_F
        SH = np.inf if sigma_H == 0 else Sc * ZN * ZW / (Ytheta * YZ) / sigma_H
        return {
            "Kv": Kv,
            "KH": KH,
            "ZI": ZI,
            "sigma_F": float(sigma_F),
            "sigma_H": float(sigma_H),
            "SF": float(SF),
            "SH": float(SH),
            "Kv_out_of_range": v > v_max,
            "v": float(v),
            "v_max": v_max,
        }

    def _bevel_stresses(self, loads, method, **factors):
        raise NotImplementedError("Bevel-gear stress equations have not been added.")

    def _worm_stresses(self, loads, method, **factors):
        raise NotImplementedError("Worm-gear stress equations have not been added.")

    def involute_profile(self, n=50):
        self._require_cylindrical_geometry()
        base_radius = (
            self.mn
            * self.z1
            * np.cos(np.radians(self.alpha_n))
            / 2
        )
        tip_radius = self.mn * (self.z1 / 2 + self.ha_c)

        roll_angles = np.linspace(
            0,
            np.sqrt((tip_radius / base_radius) ** 2 - 1),
            n,
        )

        x = base_radius * (
            np.cos(roll_angles)
            + roll_angles * np.sin(roll_angles)
        )
        y = base_radius * (
            np.sin(roll_angles)
            - roll_angles * np.cos(roll_angles)
        )

        return np.column_stack((x, y))

    def tooth_outline(self, n=50):
        self._require_cylindrical_geometry()
        flank = self.involute_profile(n=n)
        alpha_r = np.radians(self.alpha_n)

        half_angle = (
            np.pi / (2 * self.z1)
            + np.tan(alpha_r)
            - alpha_r
        )

        radii = np.hypot(flank[:, 0], flank[:, 1])
        angles = (
            np.arctan2(flank[:, 1], flank[:, 0])
            - half_angle
        )

        radii = np.concatenate((radii, radii[::-1]))
        angles = np.concatenate((angles, -angles[::-1]))

        return np.column_stack((
            radii * np.cos(angles),
            radii * np.sin(angles),
        ))

    def validate_geometry(self):
        match self.geometry_type:
            case "spur" | "helical":
                return {
                    "geometry_type": self.geometry_type,
                    "undercut": self.geometry["undercut"],
                    "eps_gamma": self.geometry["eps_gamma"],
                    "implemented": True,
                }
            case "bevel" | "worm":
                return {
                    "geometry_type": self.geometry_type,
                    "implemented": False,
                }
            case _:
                raise ValueError(f"Unsupported gear geometry: {self.geometry_type}")


class Gearbox:
    def __init__(
        self, stages, input_rpm, efficiency_per_stage=0.985,
        target_output_rpm=None, input_power=None,
        structural_analysis_enabled=False,
    ):
        if not stages:
            raise ValueError("A gearbox requires at least one gear pair.")

        if input_rpm <= 0:
            raise ValueError("Input RPM must be positive.")

        if not 0 < efficiency_per_stage <= 1:
            raise ValueError(
                "Efficiency per stage must be between zero and one."
            )

        self.stages = list(stages)
        self.input_rpm = float(input_rpm)
        self.efficiency_per_stage = float(efficiency_per_stage)
        self.input_power = None if input_power is None else float(input_power)
        if self.input_power is not None and self.input_power < 0:
            raise ValueError("Power cannot be negative.")
        if not isinstance(structural_analysis_enabled, bool):
            raise TypeError("structural_analysis_enabled must be a bool.")
        self.structural_analysis_enabled = structural_analysis_enabled
        self.structural_results = None

        self.target_output_rpm = (
            None
            if target_output_rpm is None
            else float(target_output_rpm)
        )

    @classmethod
    def from_parameters(cls, parameters):
        """Create a gearbox from a decoded JSON-style parameter dictionary."""
        input_parameters = parameters["input"]
        flags = parameters.get("flags", {})
        stages = [
            GearPair.from_parameters(stage_parameters)
            for stage_parameters in parameters["stages"]
        ]
        return cls(
            stages=stages,
            input_rpm=input_parameters["rpm"],
            efficiency_per_stage=parameters.get("efficiency_per_stage", 0.985),
            target_output_rpm=parameters.get("target_output_rpm"),
            input_power=input_parameters["power_W"],
            structural_analysis_enabled=flags.get("solve structural", False),
        )

    @property
    def overall_ratio(self):
        return float(np.prod([
            stage.ratio
            for stage in self.stages
        ]))

    @property
    def output_rpm(self):
        return self.input_rpm / self.overall_ratio

    @property
    def mode(self):
        if self.overall_ratio > 1:
            return "reduction"
        if self.overall_ratio < 1:
            return "overdrive"
        return "direct drive"

    def calculate(self, power=None):
        if power is None:
            if self.input_power is None:
                raise ValueError("Power must be supplied or loaded from parameters.")
            power = self.input_power
        if power < 0:
            raise ValueError("Power cannot be negative.")

        rpm = self.input_rpm
        remaining_power = float(power)
        stage_results = []

        for stage_number, stage in enumerate(self.stages, start=1):
            loads = stage.operating_loads(rpm, remaining_power)
            stage_results.append({
                "stage": stage_number,
                "geometry": stage.geometry,
                "loads": loads,
            })

            rpm = float(loads["n_out"])
            remaining_power *= self.efficiency_per_stage

        self.structural_results = (
            self.solve_structural(stage_results)
            if self.structural_analysis_enabled
            else None
        )

        target_error_rpm = None
        if self.target_output_rpm is not None:
            target_error_rpm = rpm - self.target_output_rpm

        return {
            "mode": self.mode,
            "overall_ratio": self.overall_ratio,
            "actual_output_rpm": rpm,
            "target_output_rpm": self.target_output_rpm,
            "target_error_rpm": target_error_rpm,
            "efficiency": (
                self.efficiency_per_stage ** len(self.stages)
            ),
            "output_power": remaining_power,
            "stages": stage_results,
            "structural_analysis": self.structural_results,
        }

    def solve_structural(self, stage_results):
        """Run and store preliminary structural estimates for each stage."""
        self.structural_results = [
            {
                "stage": stage_number,
                "geometry_type": pair.geometry_type,
                **pair.solve_structural(stage_result["loads"]),
            }
            for stage_number, (pair, stage_result) in enumerate(
                zip(self.stages, stage_results),
                start=1,
            )
        ]
        return self.structural_results

    def validate_geometry(self):
        stage_reports = [
            stage.validate_geometry()
            for stage in self.stages
        ]
        return {
            "mode": self.mode,
            "overall_ratio": self.overall_ratio,
            "output_rpm": self.output_rpm,
            "undercut": [
                report.get("undercut")
                for report in stage_reports
            ],
            "stage_contact_ratios": [
                report.get("eps_gamma")
                for report in stage_reports
            ],
            "stages": stage_reports,
        }

