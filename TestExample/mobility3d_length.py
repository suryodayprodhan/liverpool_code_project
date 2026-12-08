"""
Persistence-length sweep for 3D diffusivity.

Sweeps the persistence length P for different V_inter values. The P grid is
L/2 (L = one SRU length), then P_second, then P_more_points further values
evenly spaced up to P_end. P and V_inter are post-processing parameters, so
the pipeline runs once and the curve is evaluated analytically (see the
comment above the sweep).

The single pipeline run:
    1. Writes an input file with 'mobility_3d' as property.
    2. Adds V_inter and P to the optional input section of that file.
    3. Runs polymer_intra_chain_mobility.py in the parent directory.
    4. Parses its output for D_contour ('Average D_1D = ...', printed by
       diffusivity3d.average_D_contour), D_3D ('D_3D = ...', printed by
       diffusivity3d.main) and mu_3D ('3D mobility = ...', printed by
       polymer_intra_chain_mobility.py).
    5. Computes the escape rate from the eigenstates left in Output_Folder
       with escape_rate.main (same fixed seed as the main program, so the
       value is identical to the one used inside diffusivity3d.main).

Outputs:
    mu3d_vs_persistence.png   - mu_3D vs P for different V_inter, with the
                                rigid-chain and Gaussian-chain (P = L/2) limits
    d3d_sweep_results.dat     - all numeric results

IMPORTANT: Run this after executing f2py compilation script and loading
Intel API environment.
"""

# ============================================================
# USER PARAMETERS - edit these
# ============================================================

# Inter-chain coupling (eV). The curve meets the Gaussian-chain line at
# P = L/2 only when P/ell << 1, where ell = sqrt(D_contour/k_esc) is the
# escape length; since k_esc ∝ V_inter^2, P/ell ∝ V_inter, so the small
# values show the approach to the Gaussian limit. sru_length does not
# change P/ell (D_contour ∝ L^2 at zero field, so ell ∝ L like P).
V_inter_list = [0.001, 0.01, 0.03]

# Persistence length grid: L/2, then P_second, then P_more_points more
# values evenly spaced up to P_end (L/2 is set from sru_length below)
P_second = 50.0                                       # Angstrom
P_end = 2000.0                                        # Angstrom
P_more_points = 5                                     # points after P_second

import os
import re
import sys
import subprocess
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import time

# ============================================================
# PATHS
# ============================================================

script_dir  = os.path.dirname(os.path.abspath(__file__))
parent_dir  = os.path.dirname(script_dir)
main_script = os.path.join(parent_dir, 'polymer_intra_chain_mobility.py')
output_folder = os.path.join(parent_dir, 'Output_Folder') + '/'

# Add parent dir to path so we can import escape_rate
sys.path.insert(0, parent_dir)
import escape_rate
import diffusivity3d

t0 = time.time()

# ============================================================
# INPUT FILE TEMPLATE
# ============================================================

template = [
    "# Main Input",   # 0
    "",               # 1
    "25",             # 2  n_chain
    "mobility_3d ll",  # 3  property
    "600",            # 4  n_site
    "pbc",            # 5  obc_or_pbc
    "0.0",            # 6  alpha
    "0.11",           # 7  beta
    "0.10",           # 8  sigma_alpha_static
    "0.01",            # 9  sigma_beta_static
    "marcus",         # 10 rate_equation_type
    "0.01",           # 11 sigma_alpha_dynamic
    "0.01",           # 12 sigma_beta_dynamic
    "0.11",            # 13 lambda
    "300.0",          # 14 T
    "0.0",            # 15 field
    "10.0",           # 16 sru_length
    "h",              # 17 carrier
    ""                # 18 blank line before the optional input section
]

# Extract constants from template for escape_rate calls
n_chain_tmpl = int(template[2])
n_site_tmpl  = int(template[4])
T_tmpl       = float(template[14])
carrier_tmpl = template[17].strip()
sru_tmpl     = float(template[16])
lambda_tmpl  = float(template[13])

# ============================================================
# SWEEP PARAMETERS
# ============================================================

P_gaussian = 0.5 * sru_tmpl                      # Angstrom, L/2 (L = one SRU)
P_values = np.round(np.concatenate((
    [P_gaussian],
    np.linspace(P_second, P_end, P_more_points + 1))), 2)

# Einstein relation, Angstrom^2/s -> cm^2/(V.s), as used in diffusivity3d
einstein = (diffusivity3d.q / (diffusivity3d.kB * T_tmpl)) * 1e-16

# Lines printed by the main program:
#   diffusivity3d.average_D_contour:  "  Average D_1D = <D> ± <std> Å²/s"
#   diffusivity3d.main:               "  D_3D          = <D> cm²/s"
#   polymer_intra_chain_mobility:     "3D mobility = <mu> cm^2/(V.s)"
D_CONTOUR_RE = re.compile(r"Average D_1D\s*=\s*([0-9.eE+-]+)")
D3D_RE = re.compile(r"D_3D\s*=\s*([0-9.eE+-]+)")
MU3D_RE = re.compile(r"3D mobility\s*=\s*([0-9.eE+-]+)")


def run_case(V_inter, P):
    """
    Write the input file (with V_inter and P in its optional section),
    run the main program, and return (D_3D, mu_3D, D_contour).
    D_contour (Angstrom^2/s), D_3D (cm^2/s) and mu_3D (cm^2/(V.s)) are
    parsed from the program's output. D_3D falls back to the Einstein
    relation mu_3D kB T / q if its line is missing; D_contour is None if
    its line could not be found.
    """
    lines = list(template) + [
        f"V_inter = {V_inter}",
        f"P = {P}",
        "",                    # input file must end with a blank line
    ]

    input_path = os.path.join(script_dir, 'input_3d.txt')
    with open(input_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')

    env = os.environ.copy()

    label = f"V={V_inter}, P={P}"
    print(f"    Running: {label}")

    env['PYTHONUNBUFFERED'] = '1'          # keep the streamed output live

    proc = subprocess.Popen([sys.executable, main_script, input_path],
                            cwd=parent_dir, env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding='utf-8', errors='replace')

    D_contour = None
    D_3D = None
    mu_3D = None
    for line in proc.stdout:
        print(line, end='')
        match = D_CONTOUR_RE.search(line)
        if match:
            D_contour = float(match.group(1))     # Angstrom^2/s
        match = D3D_RE.search(line)
        if match:
            D_3D = float(match.group(1))          # cm^2/s
        match = MU3D_RE.search(line)
        if match:
            mu_3D = float(match.group(1))         # cm^2/(V.s)
    proc.wait()
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, proc.args)

    if mu_3D is None:
        # polymer_intra_chain_mobility prints '3D mobility = ...' only when
        # diffusivity3d.main succeeds (index_3d == 0).
        raise RuntimeError(f"3D mobility not found in program output ({label})")
    if D_3D is None:
        D_3D = mu_3D * diffusivity3d.kB * T_tmpl / diffusivity3d.q
    return D_3D, mu_3D, D_contour


def get_escape_rate(V_inter):
    """
    Compute escape rate from the eigenstate files already on disk
    (written by the most recent run), with the same arguments that
    diffusivity3d.main passes to escape_rate.main.
    """
    return escape_rate.main(
        n_chain_tmpl, n_site_tmpl, T_tmpl, carrier_tmpl, lambda_tmpl,
        output_folder, V_inter, verbose=False)


marker_cycle = ['o-', 's-', '^-', 'D-', 'v-', 'p-', '*-', 'x-']

# ============================================================
# SWEEP: mu_3D vs persistence length P
# ============================================================

print("\n" + "=" * 60)
print("SWEEP: mu_3D vs persistence length P")
print("=" * 60)

# P never enters the simulation: the main program hands it straight to
# diffusivity3d.Calculate_D3D, while the Hamiltonian, the hopping rates, the
# master equation and the escape rate never see it. V_inter likewise enters
# only as the V^2 prefactor of k_esc. This sweep is therefore pure
# post-processing of a single disordered ensemble, so the pipeline is run ONCE
# and the curve is evaluated analytically. Re-running it per point would redraw
# the disorder every time and scatter the curve by the sampling error of the
# ensemble (of order CV/sqrt(n_chain)) without adding any information.

print("P and V_inter are post-processing parameters "
      "-> running the pipeline once.")

# The P and V passed here only fill in the program's own D_3D, which is
# discarded; all that is taken from the run is D_contour.
_, _, D_contour = run_case(V_inter_list[0], P_values[0])

if D_contour is None or D_contour <= 0.0:
    sys.exit("Could not obtain a positive D_contour from the run; "
             "the persistence-length curve cannot be built.")

k_esc_of_V = {V: get_escape_rate(V) for V in V_inter_list}

print(f"\n  D_contour = {D_contour:.4e} Å²/s")
for V in V_inter_list:
    print(f"  k_esc(V_inter = {V} eV) = {k_esc_of_V[V]:.4e} s⁻¹")

results_P = {V: {} for V in V_inter_list}
ell_of_V = {}

for V in V_inter_list:
    print(f"\n=== V_inter = {V} eV ===")
    k = k_esc_of_V[V]
    if k <= 0.0:
        sys.exit(f"Escape rate for V_inter = {V} eV is not positive.")
    # Escape length: contour distance travelled before escape (independent
    # of P). P/ell sets how close the curve at P = L/2 is to the Gaussian
    # line: exact / Gaussian ≈ 1 / (1 + P/ell).
    L_chain = n_site_tmpl * sru_tmpl                   # Angstrom
    ell = np.sqrt(D_contour / k)                       # Angstrom
    ell_of_V[V] = ell
    print(f"  Escape length ell = {ell:.2f} Å, "
          f"P/ell at P = L/2 = {P_gaussian / ell:.4f}")
    # Same validity check as diffusivity3d.main
    if ell > 0.3 * L_chain:
        print(f"  WARNING: average escape length ell = {ell:.1f} Å "
              f"> 0.3 × chain length L_chain = {L_chain:.1f} Å")
        print("           Charge reaches chain ends before escaping; "
              "infinite-chain WLC overestimates D_3D")
    # Evaluated on the tabulated P grid: these are the plotted points and the
    # rows written to the results file. Calculate_D3D returns Angstrom^2/s.
    table = np.array([diffusivity3d.Calculate_D3D(D_contour, P, k)
                      for P in P_values])
    results_P[V]['D'] = table * 1e-16                  # cm^2/s
    results_P[V]['mu'] = table * einstein              # cm^2/(V.s)
    for P, mu in zip(P_values, results_P[V]['mu']):
        print(f"      P={P:.1f} Å: mu_3D={mu:.4e} cm²/(V·s)")

# ------------------------------------------------------------
# LIMITING CASES (Carbone eqs 14, 15)
#
#   Rigid chain:    D_3D = D_contour / 3
#                   independent of both P and V_inter -> a single line.
#   Gaussian chain: D_3D = (P/3) sqrt(D_contour k_esc)
#                   evaluated at P = L/2, where L is the length of one SRU.
#                   It depends on V_inter through k_esc ∝ V_inter^2
#                   -> one line per V_inter.
#
# Both are built from the same single-ensemble D_contour and k_esc used for
# the curve itself, so the lines and the curve are mutually consistent.
# ------------------------------------------------------------

D_rigid = diffusivity3d.rigidrod_D3D(D_contour)
mu_rigid = D_rigid * einstein
mu_gaussian = {}

print("\nLimiting cases:")
print(f"  Rigid chain:    D_3D = {D_rigid * 1e-16:.4e} cm²/s, "
      f"mu_3D = {mu_rigid:.4e} cm²/(V·s)")
for V in V_inter_list:
    D_gauss = diffusivity3d.gaussian_D3D(D_contour, P_gaussian, k_esc_of_V[V])
    mu_gaussian[V] = D_gauss * einstein
    print(f"  Gaussian chain (V_inter = {V} eV, P = L/2 = {P_gaussian:.1f} Å): "
          f"D_3D = {D_gauss * 1e-16:.4e} cm²/s, "
          f"mu_3D = {mu_gaussian[V]:.4e} cm²/(V·s)")
    print(f"      ell = {ell_of_V[V]:.2f} Å, P/ell = {P_gaussian / ell_of_V[V]:.4f}, "
          f"curve/Gaussian at P = L/2 = {results_P[V]['mu'][0] / mu_gaussian[V]:.4f}")


# Plot: mu_3D vs P
plt.figure(figsize=(7, 5))
colors = {}
for i, V in enumerate(V_inter_list):
    marker = marker_cycle[i % len(marker_cycle)]
    line, = plt.plot(P_values, results_P[V]['mu'], marker,
                     label=f'V_inter = {V} eV', markersize=7, linewidth=1.5)
    colors[V] = line.get_color()

# Limiting cases, drawn after the curves so they group at the end of the legend.
# Each Gaussian line is coloured to match the V_inter curve it belongs to; only
# the first carries the legend label.
for i, V in enumerate(V_inter_list):
    plt.axhline(mu_gaussian[V], linestyle=':', linewidth=1.5, color=colors[V],
                label='Gaussian Chain' if i == 0 else '_nolegend_')
plt.axhline(mu_rigid, linestyle='--', linewidth=1.5, color='k',
            label='Rigid Chain')
plt.xlabel('Persistence length P /Å', fontsize=18 )
plt.ylabel(r'$\mu_{3D}$ /cm$^2$V$^{-1}$s$^{-1}$', fontsize=18 )
plt.title('3D Mobility vs Persistence Length', fontsize=18 )
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
out_path = os.path.join(script_dir, 'mu3d_vs_persistence.png')
plt.savefig(out_path, dpi=200)
plt.close()
print(f"Saved plot: {out_path}")


# ============================================================
# SAVE ALL NUMERIC RESULTS
# ============================================================

results_dat = os.path.join(script_dir, 'd3d_sweep_results.dat')
with open(results_dat, 'w') as f:
    f.write("# === Sweep: vs persistence length ===\n")
    f.write("# V_inter(eV)  P(Angstrom)  D_3D(cm^2/s)  mu_3D(cm^2/Vs)\n")
    f.write(f"# Computed analytically from one ensemble: "
            f"D_contour = {D_contour:.10e} A^2/s\n")
    f.write(f"# Rigid chain limit (P- and V-independent): "
            f"mu_3D = {mu_rigid:.10e} cm^2/Vs\n")
    for V in V_inter_list:
        f.write(f"# Gaussian chain limit at P = L/2 = {P_gaussian:.1f} "
                f"Angstrom, V_inter = {V} eV: "
                f"mu_3D = {mu_gaussian[V]:.10e} cm^2/Vs, "
                f"k_esc = {k_esc_of_V[V]:.10e} s^-1, "
                f"ell = {ell_of_V[V]:.6e} Angstrom, "
                f"P/ell = {P_gaussian / ell_of_V[V]:.6e}, "
                f"curve/Gaussian = {results_P[V]['mu'][0] / mu_gaussian[V]:.6f}\n")
    for V in V_inter_list:
        for P, D, mu in zip(P_values, results_P[V]['D'], results_P[V]['mu']):
            f.write(f"{V}  {P}  {D:.10e}  {mu:.10e}\n")

print(f"\nNumeric results saved to {results_dat}")
print(f"\nSweep complete. Time: {time.time() - t0:.1f} s")
