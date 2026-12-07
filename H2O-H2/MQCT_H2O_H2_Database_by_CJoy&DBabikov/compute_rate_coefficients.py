"""
compute_rate_coefficients.py
============================
State-to-state rate coefficients k(T) from MQCT cross sections sigma(U), using the
symmetrized "Method 3" of

    Mandal, B. & Babikov, D. 2023, A&A 678, A51, Sec. 2.3, Eqs. (17)-(19)

Folders (paths relative to the folder of this program)
-----
    MQCT_Cross_Sections/<system>/U*.txt      input: unzip the U*.zip files in this folder
    MQCT_Rate_Coefficients/                  output:
        Energy_Levels/<tag>_energies.txt
        State_to_State_Rates/<tag>_sts_rates.txt
        Effective_Rates/<tag>_effective_rates.txt
        Thermal_Rates/<tag>_thermal_rates.txt
<system> / <tag>: para_H2O-para_H2 / pH2O-pH2, para_H2O-ortho_H2 / pH2O-oH2,
ortho_H2O-para_H2 / oH2O-pH2, ortho_H2O-ortho_H2 / oH2O-oH2.


Input
-----
One text file per collision energy U, one header line, one row per
transition, whitespace separated. 

Requires numpy and scipy.
"""

import os
import sys
import glob
import argparse
import numpy as np
from scipy.interpolate import interp1d
from scipy.integrate import quad


# =====================================================================================
# >>> ADAPT 1: masses of the two collision partners (atomic mass units)
# =====================================================================================
MASS_TARGET = 18.010565        # H2O
MASS_COLLIDER = 2.015650       # H2


# =====================================================================================
# >>> ADAPT 2: temperatures (K) at which rates are written
# =====================================================================================
TEMPERATURES = [30., 40., 50., 60., 80., 100., 150., 200., 250., 300., 400., 500., 800., 1000., 1200., 1500.,
                1750., 2000., 2250., 2500.]   # 30-2500 K, 20 temperatures 


# =====================================================================================
# >>> ADAPT 3: input and output locations (relative to the folder of this program)
# One file per collision energy U (MQCT output), one row per transition.
# =====================================================================================
HERE = os.path.dirname(os.path.abspath(__file__))
SYSTEMS = {"para_H2O-para_H2": "pH2O-pH2", "para_H2O-ortho_H2": "pH2O-oH2",
           "ortho_H2O-para_H2": "oH2O-pH2", "ortho_H2O-ortho_H2": "oH2O-oH2"}   # input folder -> output tag
XS_DIR = os.path.join(HERE, "MQCT_Cross_Sections")
OUT_DIR = os.environ.get("M3_OUT_DIR", os.path.join(HERE, "MQCT_Rate_Coefficients"))
SUBDIRS = {"energies": "Energy_Levels", "sts": "State_to_State_Rates",          # output sub-folders
           "effective": "Effective_Rates", "thermal": "Thermal_Rates"}
N_HEADER_LINES = 1             # lines to skip at the top of each U file


def data_glob(system):
    return os.environ.get("M3_DATA_GLOB", os.path.join(XS_DIR, system, "U*.txt"))


# =====================================================================================
# >>> ADAPT 4: column layout of the input files (0-based index after line.split())
#
# H2O + H2 header, for reference:
#   0 j_i  1 ka_i  2 kc_i  3 j_f  4 ka_f  5 kc_f  6 H2_i(j)  7 H2_f(j)
#   8 E_i_H2O  9 E_i_H2  10 E_f_H2O  11 E_f_H2  12 U  13 sigmaU_qu  14 sigmaU_ex
#   15-18 (sigma(E) columns, not used)  19 Tot_DeltaE
# =====================================================================================
COL_TARGET_I = [0, 1, 2]       # quantum numbers of the target, initial state
COL_TARGET_F = [3, 4, 5]       # quantum numbers of the target, final state
COL_COLLIDER_I = [6]           # quantum numbers of the collider, initial state
COL_COLLIDER_F = [7]           # quantum numbers of the collider, final state
QN_NAMES_TARGET = ["J", "Ka", "Kc"]   # names of the quantum numbers in <tag>_energies.txt
QN_NAMES_COLLIDER = ["J"]
COL_E_TARGET_I = 8             # target energy (cm^-1), initial (for the level numbers)
COL_E_TARGET_F = 10            # target energy (cm^-1), final
COL_E_COLLIDER_I = 9           # collider energy (cm^-1), initial (needed for 'thermal')
COL_E_COLLIDER_F = 11          # collider energy (cm^-1), final
COL_U = 12                     # Billing effective energy U (cm^-1)
COL_SIG_QU = 13                # sigma(U) in the energy-DOWN direction (Angstrom^2)
COL_SIG_EX = 14                # sigma(U) in the energy-UP direction (Angstrom^2)
COL_DE = 19                    # total dE = E_final - E_initial (cm^-1), target + collider

# >>> ADAPT 4b: sign convention of COL_DE. +1 if the file stores E_final - E_initial
# (as in our H2O + H2 files, where 1_11 -> 0_00 has dE = -37.158), -1 if E_initial - E_final.
DE_SIGN = +1


# =====================================================================================
# >>> ADAPT 5: degeneracies of target and collider states (from their quantum numbers)
# =====================================================================================
def target_degeneracy(qn):
    return 2 * qn[0] + 1


def collider_degeneracy(qn):
    return 2 * qn[0] + 1

# =====================================================================================
# Numerical options 
# =====================================================================================
A_LOW = 1.0                # exponent of the sub-threshold ramp (1 = linear onset)
SYMMETRIZE = "arithmetic"  # "arithmetic" (paper) 
DESPIKE = False            #
U_MAX = 15000.0            # upper integration limit (cm^-1); keep >> 10 kT at the
                           # highest temperature and >= the largest computed U
SIGMA_FLOOR = 1e-25        # sigma values below this, and nan, are treated as "not computed"


# =====================================================================================
# Physical constants
# =====================================================================================
KB_WN = 0.695034800        # Boltzmann constant, cm^-1 / K
_KB_SI = 1.380649e-23      # J / K
_AMU = 1.66053906660e-27   # kg
MU = MASS_TARGET * MASS_COLLIDER / (MASS_TARGET + MASS_COLLIDER) * _AMU
SPEED_PREF = np.sqrt(8.0 * _KB_SI / (np.pi * MU)) * 100.0 * 1.0e-16


# =====================================================================================
# Reading the MQCT data
# =====================================================================================
def print_column_check(path):
    """Print the header name at every configured column, so the layout can be verified."""
    with open(path) as f:
        hdr = f.readline().split()
    cols = {"target_i": COL_TARGET_I, "target_f": COL_TARGET_F,
            "collider_i": COL_COLLIDER_I, "collider_f": COL_COLLIDER_F,
            "E_collider_i": [COL_E_COLLIDER_I], "E_collider_f": [COL_E_COLLIDER_F],
            "U": [COL_U], "sigma_qu (down)": [COL_SIG_QU], "sigma_ex (up)": [COL_SIG_EX],
            "dE": [COL_DE]}
    print(f"Column check on {os.path.basename(path)}:")
    for name, idx in cols.items():
        found = [hdr[i] if i < len(hdr) else "<missing>" for i in idx]
        print(f"  {name:16s} -> columns {idx} = {found}")


def read_data(files, collider_i=None):
    """
    Collect sigma(U) for every transition over all U files.
    Returns {key: record}, key = (target_i, collider_i, target_f, collider_f) as int tuples.
    """
    raw = {}
    for path in files:
        with open(path) as f:
            for _ in range(N_HEADER_LINES):
                f.readline()
            for line in f:
                c = line.split()
                if not c:
                    continue
                ti = tuple(int(c[i]) for i in COL_TARGET_I)
                ci = tuple(int(c[i]) for i in COL_COLLIDER_I)
                tf = tuple(int(c[i]) for i in COL_TARGET_F)
                cf = tuple(int(c[i]) for i in COL_COLLIDER_F)
                if collider_i is not None and ci[0] != collider_i:
                    continue
                if (ti, ci) == (tf, cf):            # fully elastic: no rate to compute
                    continue
                key = (ti, ci, tf, cf)
                rec = raw.setdefault(key, {"dE": DE_SIGN * float(c[COL_DE]), "rows": []})
                rec["rows"].append((float(c[COL_U]), float(c[COL_SIG_QU]), float(c[COL_SIG_EX])))

    data = {}
    for key, rec in raw.items():
        rows = np.array(rec["rows"])
        U = np.unique(rows[:, 0])
        s_qu = np.array([rows[rows[:, 0] == u, 1].mean() for u in U])
        s_ex = np.array([rows[rows[:, 0] == u, 2].mean() for u in U])
        ti, ci, tf, cf = key
        data[key] = {"U": U, "s_qu": s_qu, "s_ex": s_ex, "dE": rec["dE"],
                     "g_i": target_degeneracy(ti) * collider_degeneracy(ci),
                     "g_f": target_degeneracy(tf) * collider_degeneracy(cf)}
    return data


def read_energies(files):
    """{quantum numbers: energy in cm^-1} of the target and of the collider levels, from the data."""
    E_t, E_c = {}, {}
    for path in files:
        with open(path) as f:
            for _ in range(N_HEADER_LINES):
                f.readline()
            for line in f:
                c = line.split()
                if c:
                    E_t[tuple(int(c[i]) for i in COL_TARGET_I)] = float(c[COL_E_TARGET_I])
                    E_t[tuple(int(c[i]) for i in COL_TARGET_F)] = float(c[COL_E_TARGET_F])
                    E_c[tuple(int(c[i]) for i in COL_COLLIDER_I)] = float(c[COL_E_COLLIDER_I])
                    E_c[tuple(int(c[i]) for i in COL_COLLIDER_F)] = float(c[COL_E_COLLIDER_F])
    return E_t, E_c


# =====================================================================================
# sigma(U) as a continuous function
# =====================================================================================
def despike(s, other, fac=100.0):
    s = s.copy()
    nz = np.where(s > SIGMA_FLOOR)[0]
    bad = []
    for n, i in enumerate(nz):
        nb = [s[nz[m]] for m in (n - 1, n + 1) if 0 <= m < len(nz)]
        if nb and s[i] > fac * max(nb) and s[i] > fac * other[i]:
            bad.append(i)
    s[bad] = other[bad]
    return s


def build_sigma_func(U, s, U0):
    """
    sigma(U) from the computed points (U, s) of one direction; 
      U0 < U < U1             :  s1 * ((U - U0)/(U1 - U0))^A_LOW
      U1 <= U <= U[-2]        : cubic (or linear) interpolation of log10 sigma vs log10 U
      U > U[-2]               : a * exp(-U/b) through the last two points
    """
    ok = s > SIGMA_FLOOR
    Uf, Sf = U[ok], s[ok]
    if len(Uf) < 2:
        return lambda u: 0.0
    try:
        b = (Uf[-1] - Uf[-2]) / np.log(Sf[-2] / Sf[-1])
        a = Sf[-1] * np.exp(Uf[-1] / b)
    except (FloatingPointError, ZeroDivisionError):
        a, b = Sf[-1], 500.0
    if not np.isfinite(a * b) or b == 0:
        a, b = Sf[-1], 500.0
    interp = interp1d(np.log10(Uf), np.log10(Sf),
                      kind="cubic" if len(Uf) >= 4 else "linear", fill_value="extrapolate")
    U1, S1 = Uf[0], Sf[0]
    hold = Uf[-1] < U[-1] and Sf[-1] > Sf[-2]

    def fn(u):
        if u <= U0:
            return 0.0
        if u < U1:
            return S1 * ((u - U0) / (U1 - U0)) ** A_LOW
        if u <= Uf[-2]:
            return 10.0 ** interp(np.log10(u))
        if hold and u > Uf[-1]:
            return Sf[-1]
        return a * np.exp(-u / b)
    return fn


# =====================================================================================
# Method 3 rate coefficients
# =====================================================================================
def method3_rates(rec, T):
    """
    Return (k_{i->f}, k_{f->i}) in cm^3 s^-1 at temperature T for one transition record.
    """
    dE, g_i, g_f, U = rec["dE"], rec["g_i"], rec["g_f"], rec["U"]
    U0 = abs(dE) / 4.0
    kT = KB_WN * T

    # sigma_qu belongs to the energy-down direction, sigma_ex to the energy-up direction
    s_if, s_fi = (rec["s_qu"], rec["s_ex"]) if dE <= 0 else (rec["s_ex"], rec["s_qu"])
    if DESPIKE:
        s_if, s_fi = despike(s_if, s_fi), despike(s_fi, s_if)
    f_if = build_sigma_func(U, s_if, U0)
    f_fi = build_sigma_func(U, s_fi, U0)

    if SYMMETRIZE == "geometric":
        S = lambda u: np.sqrt(g_i * f_if(u) * g_f * f_fi(u))
    else:
        S = lambda u: 0.5 * (g_i * f_if(u) + g_f * f_fi(u))

    shift = abs(dE) / (2.0 * kT)   
                                   

    def F(u):                                              
        eps = abs(dE) / (4.0 * u)
        return S(u) * u * (1.0 - eps**2) * np.exp(-u / kT * (1.0 + eps**2) + shift)

    pts = sorted({u for u in U if U0 < u < U_MAX} |
                 {U0 + kT * m for m in (0.1, 1, 3, 10, 30) if U0 + kT * m < U_MAX})
    integral, _ = quad(F, U0, U_MAX, points=pts, limit=1000, epsabs=0.0, epsrel=1e-8)

    common = SPEED_PREF * np.sqrt(T) / kT**2 * integral
    k_if = common * np.exp(-(dE + abs(dE)) / (2.0 * kT)) / g_i   
    k_fi = common * np.exp(+(dE - abs(dE)) / (2.0 * kT)) / g_f   
    return k_if, k_fi


# =====================================================================================
# Output helpers
# =====================================================================================
def fmt_qn(qn):
    return "".join(f"{q:5d}" for q in qn)


def qn_header():
    n_t, n_c = len(COL_TARGET_I), len(COL_COLLIDER_I)
    names = ([f"t{i+1}_i" for i in range(n_t)] + [f"c{i+1}_i" for i in range(n_c)] +
             [f"t{i+1}_f" for i in range(n_t)] + [f"c{i+1}_f" for i in range(n_c)])
    return "".join(f"{n:>5s}" for n in names)


# =====================================================================================
# Step 1: state-to-state rates
# =====================================================================================
def run_sts(args):
    files = sorted(glob.glob(data_glob(args.system)))
    if not files:
        sys.exit(f"No files match {data_glob(args.system)} (unzip the U*.zip files in {os.path.join(XS_DIR, args.system)})")
    print_column_check(files[0])
    print(f"reduced mass = {MU / _AMU:.6f} amu")

    data = read_data(files, args.collider_i)
    keys = sorted(data)[: args.max_transitions] if args.max_transitions else sorted(data)
    chunk = os.environ.get("M3_CHUNK")                     # "k/n": every n-th transition from k (parallel jobs)
    if chunk:
        kk, nn = map(int, chunk.split("/"))
        keys = keys[kk::nn]
    print(f"{len(keys)} transitions (both directions written) x {len(TEMPERATURES)} temperatures")

    work = work_dir(args.system)
    os.makedirs(work, exist_ok=True)
    tag = "" if args.collider_i is None else f"_c{args.collider_i}"
    if chunk:
        tag += f"_k{kk:02d}"
    out = os.path.join(work, f"rates_sts_qn{tag}.txt")
    n_bad = 0
    with open(out, "w") as f:
        f.write("# Method 3 state-to-state rate coefficients (cm^3 s^-1)\n")
        f.write("# t = target, c = collider quantum numbers; i = initial, f = final\n")
        f.write(qn_header() + "".join(f"{'T_' + format(T, 'g'):>17s}" for T in TEMPERATURES) + "\n")
        for key in keys:
            ti, ci, tf, cf = key
            k = np.array([method3_rates(data[key], T) for T in TEMPERATURES])  # (nT, 2)
            if not np.all(np.isfinite(k)) or np.any(k < 0):
                n_bad += 1                                  # written as nan, not hidden as 0
                k[~np.isfinite(k) | (k < 0)] = np.nan
            f.write(fmt_qn(ti + ci + tf + cf) + "".join(f"{x:17.9E}" for x in k[:, 0]) + "\n")
            f.write(fmt_qn(tf + cf + ti + ci) + "".join(f"{x:17.9E}" for x in k[:, 1]) + "\n")
    print(f"wrote {out}" + (f"  ({n_bad} transitions with invalid values written as nan)" if n_bad else ""))


def work_dir(system):
    """step-1 results (quantum-number labels, both directions); read by step 2"""
    return os.path.join(OUT_DIR, f"work_{SYSTEMS[system]}")


# =====================================================================================
# Step 2: BASECOL-style files with level numbers, in the sub-folders of OUT_DIR
#   Energy_Levels/<tag>_energies.txt               level numbers (energy order of the levels in the
#                                                  cross-section files) and energies
#   State_to_State_Rates/<tag>_sts_rates.txt       IS FS IS_H2 FS_H2 k(T): state-to-state, H2O de-excitation direction
#                               (IS > FS, any H2 j -> j'); for H2O-elastic rows the H2 de-excitation
#   Effective_Rates/<tag>_effective_rates.txt     IS FS IS_H2 k(T): k_eff = sum over final collider level
#   Thermal_Rates/<tag>_thermal_rates.txt         IS FS k(T): k_th = sum over c_i of w(c_i) k_eff(c_i) / Z,
#                               w(c) = g_c exp(-E_c / kT), Z = sum of w over the collider levels in the data;
#                               where k_eff is missing or zero for a collider level, the k_eff of the nearest
#                               lower collider level is used
# Reverse rates follow from detailed balance with the energies.
# =====================================================================================
K_FLOOR = 1e-99                    # smaller rates are written as 0


def fmt_basecol(x):
    """0.82034412E-08 style, as in BASECOL; |x| < K_FLOOR -> 0"""
    if not np.isfinite(x):
        return "nan"
    if abs(x) < K_FLOOR:
        return "0.00000000E+00"
    e = int(np.floor(np.log10(abs(x)))) + 1
    m = x / 10.0 ** e
    if round(abs(m), 8) >= 1.0:
        m, e = m / 10, e + 1
    return f"{m:.8f}E{e:+03d}"


def write_rates(path, rows):
    """BASECOL layout: temperature line, '#', blank line, then one row per transition"""
    with open(path, "w", newline="") as f:
        f.write("$$temperatures = " + " ;  ".join(f"{t:g}" for t in TEMPERATURES) + "\r\n#\r\n\r\n")
        for lab, k in rows:
            f.write("".join(f"{x:{w}d}" for x, w in zip(lab, (3, 6, 4, 3))) + "  "
                    + "".join(f"{fmt_basecol(x):>17s}" for x in k) + "\r\n")


def read_energy_file(path, n_t, n_c):
    """level numbers from an existing <tag>_energies.txt: ({target qn: level}, {collider qn: level})"""
    it, ic, block = {}, {}, None
    for line in open(path):
        if line.startswith("#TARGET"):
            block = it
        elif line.startswith("#COLLIDER"):
            block = ic
        else:
            c = line.split()
            if block is not None and c and c[0].isdigit():
                n = n_t if block is it else n_c
                block[tuple(int(x) for x in c[2:2 + n])] = int(c[0])
    return it, ic


def run_final(args):
    n_t, n_c = len(COL_TARGET_I), len(COL_COLLIDER_I)
    name = SYSTEMS[args.system]
    sp_t, sp_c = args.system.split("-")
    sts_files = sorted(glob.glob(os.path.join(work_dir(args.system), "rates_sts_qn*.txt")))
    if not sts_files:
        sys.exit(f"No rates_sts_qn*.txt in {work_dir(args.system)}: run step 1 (sts) first")
    rates = {}
    for path in sts_files:
        with open(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip() or not line.split()[0].lstrip("-").isdigit():
                    continue
                c = line.split()
                q = tuple(int(x) for x in c[: 2 * (n_t + n_c)])
                rates[q] = np.array([float(x) for x in c[2 * (n_t + n_c):]])
    E_t, E_c = read_energies(sorted(glob.glob(data_glob(args.system))))

    # level numbers: taken from <tag>_energies.txt if it exists (e.g. the deposited one), otherwise
    # the energy order of the levels in the data, and that file is written
    os.makedirs(OUT_DIR, exist_ok=True)
    for sub in SUBDIRS.values():
        os.makedirs(os.path.join(OUT_DIR, sub), exist_ok=True)
    out_en = os.path.join(OUT_DIR, SUBDIRS["energies"], f"{name}_energies.txt")
    lev_t = sorted(E_t, key=lambda q: E_t[q])            # all target levels in the cross-section files
    lev_c = sorted(E_c, key=lambda c: E_c[c])
    if os.path.exists(out_en):
        it, ic = read_energy_file(out_en, n_t, n_c)
        miss = [q for q in lev_t if q not in it] + [q for q in lev_c if q not in ic]
        if miss:
            sys.exit(f"{out_en} lacks levels {miss[:5]}...: move it away to number the levels from the data")
        print(f"level numbers read from {out_en}")
    else:
        it = {q: n + 1 for n, q in enumerate(lev_t)}
        ic = {q: n + 1 for n, q in enumerate(lev_c)}
        L = ["#TARGET", "", f"Energy level of {sp_t}", " ",
             f"{'Level':>8s}{'Energy':>25s}" + "".join(f"{x:>15s}" for x in QN_NAMES_TARGET)]
        L += [f"{it[q]:8d}{E_t[q]:25.10f}" + "".join(f"{x:15d}" for x in q) for q in lev_t]
        L += ["", "#COLLIDER", "", f"Energy level of {sp_c}", " ",
              f"{'Level':>8s}{'Energy':>25s}" + "".join(f"{x:>15s}" for x in QN_NAMES_COLLIDER)]
        L += [f"{ic[q]:8d}{E_c[q]:25.10f}" + "".join(f"{x:15d}" for x in q) for q in lev_c]
        open(out_en, "w").write("\n".join(L) + "\n")
        print(f"wrote {out_en}")

    # state-to-state, de-excitation direction, level numbers
    sts = []
    for q, k in rates.items():
        a, b = it[q[:n_t]], it[q[n_t + n_c:2 * n_t + n_c]]
        ca, cb = ic[q[n_t:n_t + n_c]], ic[q[2 * n_t + n_c:]]
        if a > b or (a == b and ca > cb):
            sts.append(((a, b, ca, cb), k))
    sts.sort(key=lambda r: r[0])

    # effective: sum over final collider level (H2O de-excitation rows only; H2O-elastic rows skipped)
    eff = {}
    for (a, b, ca, cb), k in sts:
        if a > b:
            eff[(a, b, ca)] = eff.get((a, b, ca), 0.0) + np.nan_to_num(k)

    # thermal: Boltzmann average over initial collider level, carrying the lower collider level's rate
    T = np.array(TEMPERATURES)
    w = {ic[c]: collider_degeneracy(c) * np.exp(-E_c[c] / (KB_WN * T)) for c in lev_c}
    c_order = sorted(w)                                   # collider level numbers, low to high
    Z = sum(w.values())
    print(f"collider levels in the data: {lev_c}")
    print(f"Boltzmann weight of the highest collider level at T_max: {w[c_order[-1]][-1] / Z[-1]:.2e}"
          " (should be small; otherwise the data lack collider levels for the highest T)")
    thermal, carried = {}, 0
    for (a, b) in sorted({(a, b) for (a, b, _) in eff}):
        last, tot = np.zeros(len(T)), np.zeros(len(T))
        for n in c_order:
            k = eff.get((a, b, n), np.zeros(len(T)))
            carried += int(np.any((k <= 0) & (last > 0)))
            use = np.where(k > 0, k, last)
            last = use
            tot += w[n] * use
        thermal[(a, b)] = tot / Z

    out_sts = os.path.join(OUT_DIR, SUBDIRS["sts"], f"{name}_sts_rates.txt")
    out_eff = os.path.join(OUT_DIR, SUBDIRS["effective"], f"{name}_effective_rates.txt")
    out_th = os.path.join(OUT_DIR, SUBDIRS["thermal"], f"{name}_thermal_rates.txt")
    write_rates(out_sts, sts)
    write_rates(out_eff, sorted(eff.items()))
    write_rates(out_th, sorted(thermal.items()))
    print(f"{len(lev_t)} target levels, {len(lev_c)} collider levels; {len(sts)} state-to-state, {len(eff)} effective, "
          f"{len(thermal)} thermal rows")
    print("wrote " + ", ".join([out_sts, out_eff, out_th]))
    if carried:
        print(f"note: in {carried} (transition, collider level) cases k_eff was missing or zero at some T "
              "and the rate of the lower collider level was used in the thermal average")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Method 3 rate coefficients from MQCT sigma(U).")
    sub = ap.add_subparsers(dest="step", required=True)
    p1 = sub.add_parser("sts", help="state-to-state rates")
    p1.add_argument("--system", required=True, choices=sorted(SYSTEMS))
    p1.add_argument("--collider_i", type=int, default=None,
                    help="only this initial collider level (first quantum number); lets you split jobs")
    p1.add_argument("--max_transitions", type=int, default=None, help="for quick tests")
    p2 = sub.add_parser("final", help="level-numbered state-to-state, effective and thermal rates from step 1")
    p2.add_argument("--system", required=True, choices=sorted(SYSTEMS))
    args = ap.parse_args(argv)
    run_sts(args) if args.step == "sts" else run_final(args)


if __name__ == "__main__":
    main()
