### Module for Gearbox Design ###

"""Basic geometry for external spur/helical gear pairs (no profile shift).
Units: mm, N, N*m, rpm, W. Angles are passed in degrees.
"""
"""Spur/helical theory as covered in Shigley ch. 13 (written from general knowledge).
k = 1 for full-depth teeth, 0.8 for stub teeth. Angles in degrees.
"""
"""Spur/helical gear stresses (Lewis and AGMA, SI), topics of Shigley ch. 14.
Written from general knowledge. Units: N, mm, MPa, m/s.
"""
"""Bevel and worm gears, topics of Shigley ch. 15. Written from general knowledge.
YJ and ZI for bevel gears come from AGMA charts, so they are inputs.
"""
import numpy as np

def involute_profile(module, teeth, pressure_angle=20.0, addendum=1.0, n=50):
    r_base = module * teeth * np.cos(np.radians(pressure_angle)) / 2
    r_tip = module * (teeth / 2 + addendum)
    t = np.linspace(0, np.sqrt((r_tip / r_base)**2 - 1), n)  # roll angle, rad
    x = r_base * (np.cos(t) + t * np.sin(t))
    y = r_base * (np.sin(t) - t * np.cos(t))
    return np.column_stack((x, y))

def tooth_outline(module, teeth, pressure_angle=20.0, addendum=1.0, n=50):
    flank = involute_profile(module, teeth, pressure_angle, addendum, n)
    a = np.radians(pressure_angle)
    half = np.pi / (2 * teeth) + np.tan(a) - a   # half-angle at base circle

    r = np.hypot(flank[:, 0], flank[:, 1])
    th = np.arctan2(flank[:, 1], flank[:, 0]) - half  # lower flank

    r = np.concatenate((r, r[::-1]))
    th = np.concatenate((th, -th[::-1]))              # mirror about x-axis
    return np.column_stack((r * np.cos(th), r * np.sin(th)))

def gear_pair(z1, z2, mn, b, beta=15.0, alpha_n=20.0, ha_c=1.0, c_c=0.25):
    beta_r, an = np.radians(beta), np.radians(alpha_n)
    mt = mn / np.cos(beta_r)
    at = np.arctan(np.tan(an) / np.cos(beta_r))
    beta_b = np.arcsin(np.sin(beta_r) * np.cos(an))
    d = [z * mt for z in (z1, z2)]
    da = [x + 2 * ha_c * mn for x in d]
    df = [x - 2 * (ha_c + c_c) * mn for x in d]
    db = [x * np.cos(at) for x in d]
    a = sum(d) / 2

    # length of path of contact
    g = sum(0.5 * np.sqrt(da[i]**2 - db[i]**2) for i in range(2)) - a * np.sin(at)
    eps_a = g / (np.pi * mt * np.cos(at))
    eps_b = b * np.sin(beta_r) / (np.pi * mn)

    # minimum teeth to avoid undercut
    z_min = 2 * ha_c * np.cos(beta_r) / np.sin(at)**2

    return dict(
        z=(z1, z2), ratio=z2 / z1, mn=mn, mt=mt, b=b, beta=beta,
        alpha_t=np.degrees(at), beta_b=np.degrees(beta_b),
        d=d, da=da, df=df, db=db, a=a,
        eps_alpha=eps_a, eps_beta=eps_b, eps_gamma=eps_a + eps_b,
        z_min=z_min, undercut=np.minimum(z1, z2) < z_min,
    )


def operating_loads(g, n_in, power):
    """Speeds, torque and tooth forces for the pinion as driver."""
    torque = power / (2 * np.pi * n_in / 60)
    d1 = g["d"][0]
    ft = 2000 * torque / d1
    beta, at = np.radians(g["beta"]), np.radians(g["alpha_t"])
    return dict(
        n_in=n_in, n_out=n_in / g["ratio"], torque_in=torque,
        v=np.pi * d1 * n_in / 60000,
        f_mesh=g["z"][0] * n_in / 60,
        Ft=ft, Fr=ft * np.tan(at), Fa=ft * np.tan(beta),
    )


def gear_train(stages, n_in, power, efficiency=0.985):
    """stages: list of gear_pair() keyword dicts; efficiency is per stage."""
    results = []
    for s in stages:
        g = gear_pair(**s)
        loads = operating_loads(g, n_in, power)
        results.append((g, loads))
        n_in, power = loads["n_out"], power * efficiency
    return results


def _fmt(v):
    if isinstance(v, (list, tuple)):
        return ", ".join(_fmt(x) for x in v)
    return f"{v:.3f}" if isinstance(v, float) else str(v)


def transverse_angle(phi_n=20.0, psi=0.0):
    return np.arctan(np.tan(np.radians(phi_n)) / np.cos(np.radians(psi)))


def min_pinion_teeth(m, phi_n=20.0, psi=0.0, k=1.0):
    """Smallest pinion that avoids interference with a gear of ratio m."""
    s2 = np.sin(transverse_angle(phi_n, psi))**2
    return np.ceil(2 * k * np.cos(np.radians(psi)) / ((1 + 2 * m) * s2)
                   * (m + np.sqrt(m**2 + (1 + 2 * m) * s2))).astype(int)


def max_gear_teeth(n_p, phi_n=20.0, psi=0.0, k=1.0):
    """Largest gear that runs with n_p pinion teeth without interference."""
    s2 = np.sin(transverse_angle(phi_n, psi))**2
    c = np.cos(np.radians(psi))
    den = 4 * k * c - 2 * n_p * s2
    n_max = np.floor((n_p**2 * s2 - 4 * k**2 * c**2) / np.where(den > 0, den, 1))
    return np.where(den > 0, n_max, np.inf)


def virtual_teeth(n, psi):
    return n / np.cos(np.radians(psi))**3


def train_value(stages):
    """Magnitude of e = driving teeth / driven teeth, for (N_p, N_g) pairs."""
    pairs = np.asarray(stages, dtype=float)
    return np.prod(pairs[:, 0] / pairs[:, 1])


def planetary_speed(e, n_arm, n_first):
    """Last-gear speed from e = (n_L - n_A) / (n_F - n_A); e is signed."""
    return n_arm + e * (n_first - n_arm)



def lewis_stress(Ft, b, m, Y, v):
    """Lewis bending with Barth factor for cut/milled profile (preliminary only)."""
    return (6.1 + v) / 6.1 * Ft / (b * m * Y)


def dynamic_factor(v, Qv):
    """Returns (Kv, highest pitch line velocity the curve covers)."""
    B = 0.25 * (12 - Qv)**(2 / 3)
    A = 50 + 56 * (1 - B)
    return ((A + np.sqrt(200 * v)) / A)**B, (A + Qv - 3)**2 / 200


def load_distribution(b, d, crowned=False):
    """KH for commercial range b <= 432 mm, precision enclosed gears."""
    r = np.maximum(b / (10 * d), 0.05)
    Cpf = np.where(b <= 25.4, r - 0.025, r - 0.0375 + 0.000492 * b)
    F = b / 25.4
    Cma = 0.0675 + 0.0128 * F - 0.926e-4 * F**2
    return 1 + (0.8 if crowned else 1.0) * (Cpf + Cma)


def pitting_geometry_factor(g, phi_n=20.0):
    """ZI for an external helical pair (beta > 0)."""
    at = np.radians(g["alpha_t"])
    Z = g["eps_alpha"] * np.pi * g["mt"] * np.cos(at)
    mN = np.pi * g["mn"] * np.cos(np.radians(phi_n)) / (0.95 * Z)
    mG = g["ratio"]
    return np.cos(at) * np.sin(at) / (2 * mN) * mG / (mG + 1)


def cycle_factors(N):
    """(YN, ZN), valid for N >= 1e7."""
    return 1.3558 * N**-0.0178, 1.4488 * N**-0.023


def agma_check(g, loads, YJ, hours=10000, Qv=11, Ko=1.25, Ks=1.0, KB=1.0,
               ZE=191.0, St=450.0, Sc=1550.0, Ytheta=1.0, YZ=1.0, ZR=1.0, ZW=1.0):
    """Pinion bending and contact stress with safety factors."""
    Kv, v_max = dynamic_factor(loads["v"], Qv)
    KH = load_distribution(g["b"], g["d"][0])
    ZI = pitting_geometry_factor(g)
    K = loads["Ft"] * Ko * Kv * Ks * KH
    sigma_F = K * KB / (g["b"] * g["mt"] * YJ)
    sigma_H = ZE * np.sqrt(K * ZR / (g["d"][0] * g["b"] * ZI))
    YN, ZN = cycle_factors(60 * loads["n_in"] * hours)
    return dict(
        Kv=Kv, KH=KH, ZI=ZI, sigma_F=sigma_F, sigma_H=sigma_H,
        SF=St * YN / (Ytheta * YZ) / sigma_F,
        SH=Sc * ZN * ZW / (Ytheta * YZ) / sigma_H,
        Kv_out_of_range=loads["v"] > v_max, v=loads["v"], v_max=v_max,
    )


# ---------- straight bevel (SI: N, mm, MPa, m/s), 90 degree shafts ----------
def bevel_geometry(Np, Ng, met, b):
    gamma = np.arctan(Np / Ng)
    d = met * Np
    return dict(d=d, gamma=np.degrees(gamma), Gamma=90 - np.degrees(gamma),
                d_mean=d - b * np.sin(gamma), cone_dist=d / (2 * np.sin(gamma)))


def bevel_stresses(Np, Ng, met, b, torque_Nm, rpm, YJ, ZI, Qv=8, KA=1.25,
                   Kmb=1.10, ZE=190.0, Zxc=1.5):
    g = bevel_geometry(Np, Ng, met, b)
    Ft = 2000 * torque_Nm / g["d"]          # at outer pitch diameter
    v = np.pi * g["d"] * rpm / 60000
    B = 0.25 * (12 - Qv)**(2 / 3)
    A = 50 + 56 * (1 - B)
    Kv = ((A + np.sqrt(200 * v)) / A)**B
    KHb = Kmb + 5.6e-6 * b**2
    Yx = np.where(met < 1.6, 0.5, 0.4867 + 0.008339 * met)
    Zx = np.clip(0.00492 * b + 0.4375, 0.5, 1.0)
    sF = Ft * KA * Kv * Yx * KHb / (b * met * YJ)
    sH = ZE * np.sqrt(Ft * KA * Kv * KHb * Zx * Zxc / (b * g["d"] * ZI))
    return dict(Ft=Ft, v=v, sigma_F=sF, sigma_H=sH)


# ---------- worm gearing (AGMA load rating uses inch, lbf, ft/min) ----------
def friction_coefficient(Vs):
    return np.select(
        [Vs == 0, Vs <= 10],
        [0.15, 0.124 * np.exp(-0.074 * Vs**0.645)],
        default=0.103 * np.exp(-0.110 * Vs**0.450) + 0.012)


def worm_analysis(Nw, Ng, px, dm_worm, face, rpm, phi_n=20.0):
    """px = axial pitch (in), dm_worm = worm mean diameter (in)."""
    mG = Ng / Nw
    D = Ng * px / np.pi
    lead = Nw * px
    lam = np.arctan(lead / (np.pi * dm_worm))
    Vs = np.pi * dm_worm * rpm / (12 * np.cos(lam))
    f = friction_coefficient(Vs)
    cn = np.cos(np.radians(phi_n))
    eff = (cn - f * np.tan(lam)) / (cn + f / np.tan(lam))
    Fe = np.minimum(face, 0.67 * dm_worm)
    Cs = np.where(D <= 2.5, 1000.0, 1189.636 - 476.545 * np.log10(D))  # chill-cast bronze
    # np.select evaluates every branch, so guard the roots and powers
    Cm = np.select(
        [mG <= 20, mG <= 76],
        [0.02 * np.sqrt(np.maximum(-mG**2 + 40 * mG - 76, 0)) + 0.46,
         0.0107 * np.sqrt(np.maximum(-mG**2 + 56 * mG + 5145, 0))],
        default=1.1483 - 0.00658 * mG)
    V = np.maximum(Vs, 1e-9)
    Cv = np.select(
        [Vs <= 700, Vs <= 3000],
        [0.659 * np.exp(-0.0011 * Vs), 13.31 * V**-0.571],
        default=65.52 * V**-0.774)
    return dict(ratio=mG, D_gear=D, lead_angle=np.degrees(lam), Vs=Vs, f=f,
                efficiency=eff, W_allow_lbf=Cs * D**0.8 * Fe * Cm * Cv)


# Gear Geometry
if __name__ == "__main__":
    stages = [
        dict(z1=23, z2=91, mn=1.5, b=25),
        dict(z1=29, z2=88, mn=2.0, b=35),
    ]
    results = gear_train(stages, n_in=48000, power=99000)
    total = 1
    for i, (g, l) in enumerate(results, 1):
        total *= g["ratio"]
        print(f"\n--- Stage {i} ---")
        for k, v in {**g, **l}.items():
            print(f"{k:12s} {_fmt(v)}")
    print(f"\nOverall ratio: {total:.3f}")


    pairs = [(23, 91), (29, 88)]
    for n_p, n_g in pairs:
        print(f"{n_p}/{n_g}: min pinion {min_pinion_teeth(n_g / n_p, psi=15)}, "
              f"max gear {max_gear_teeth(n_p, psi=15)}, "
              f"virtual {virtual_teeth(n_p, 15):.1f}, "
              f"hunting {np.gcd(n_p, n_g) == 1}")
    print(f"train value {train_value(pairs):.5f}")
    stages = [dict(z1=23, z2=91, mn=1.5, b=25), dict(z1=29, z2=88, mn=2.0, b=35)]
    for _, l in gear_train(stages, 48000, 99000):
        print({k: round(float(l[k]), 1) for k in ("Ft", "Fr", "Fa")})

    g = gear_pair(z1=23, z2=91, mn=1.5, b=25)
    r = agma_check(g, operating_loads(g, 48000, 99000), YJ=0.45)
    for k, v in r.items():
        print(k, round(v, 3) if isinstance(v, float) else v)

    print({k: float(v) for k, v in bevel_stresses(20, 40, met=4, b=25, torque_Nm=50, rpm=1500, YJ=0.23, ZI=0.08).items()})
    print({k: float(v) for k, v in worm_analysis(2, 40, px=0.5, dm_worm=1.5, face=1.0, rpm=1750).items()})
