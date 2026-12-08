"""
3D charge diffusivity based on eqs 8 and 13 of Carbone & Troisi, J. Phys. Chem. Lett. 5, 2637 (2014), with the inter-chain
escape rate k_esc and assumed values of persistent length P and inter monomer coupling V_inter.

The charge diffuses along the chain contour with D_contour (as per diffusivity.py,
averaged over chains) and hops to an uncorrelated chain at rate k_esc = 1/tau2:

    D_3D = (1/(6 tau2)) Integral_0^inf <R^2(t)> (1/tau2) exp(-t/tau2) dt

    <R^2(t)> = 2 P^2 [ (2/sqrt(pi)) z - 1 + erfcx(z) ],   z = sqrt(D_contour t) / P

erfcx(z) = exp(z^2)(1 - erf(z)) is used instead of evaluating exp(z^2) and erf(z) separately, which avoids overflow at large z.

Limiting cases (eqs 14, 15):

    Rigid rod       (sqrt(D_contour tau2) << P):  D_3D = D_contour / 3
    Gaussian chain  (sqrt(D_contour tau2) >> P):  D_3D = (P/3) sqrt(D_contour k_esc)

mu_3D = D_3D* q / (kB T)   (Einstein relation).
The chain is assumed infinitely long; a warning is printed when the RMS escape
length sqrt(D_contour tau2) exceeds 0.3 x chain length. Zero external field.
"""


import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx

import diffusivity
import escape_rate



#################################################################
kB = 8.617333262e-5      # eV/K   (Boltzmann constant)
q = 1.0                  # elementary charge (eV per volt units)
#################################################################

##########################FUNCTIONS########################################
def rsq_wlc(t, D_contour, P):

    z = np.sqrt(D_contour * np.asarray(t, dtype=float)) / P
    return 2.0 * P**2 * ((2.0 / np.sqrt(np.pi)) * z - 1.0 + erfcx(z))


def Calculate_D3D(D_contour, P, k_esc):
    tau2 = 1.0 / k_esc
    QUAD_LIMIT = 200
    REL_TOL = 1.0e-10
    def integrand(u):
        return rsq_wlc(u * tau2, D_contour, P) * np.exp(-u)
    integral, _ = quad(integrand, 0.0, np.inf,
                       limit=QUAD_LIMIT, epsrel=REL_TOL)
    return integral / (6.0 * tau2)

######################LIMITING CASES#####################################

def rigidrod_D3D(D_contour):
    return D_contour / 3.0


def gaussian_D3D(D_contour, P, k_esc):
    return (P / 3.0) * np.sqrt(D_contour * k_esc)

##########################################################################


def average_D_contour(n_chain, n_site, sru_length, carrier, T, output_folder):

    D_list = []

    for ichain in range(1, n_chain + 1):

        eigenvalues, eigenvectors, rates, co_ords = diffusivity.read_and_sort( ichain, n_site, carrier, output_folder)

        nc = diffusivity.initial_state(eigenvalues, n_site, carrier)

        msd_arr, dt = diffusivity.master_equation(
            eigenvectors, rates, nc, n_site, sru_length,
            n_steps=diffusivity.N_STEPS)

        D_cm2 = diffusivity.calculate_msd(
            msd_arr, dt, T, n_steps=diffusivity.N_STEPS)

        D_contour = D_cm2 * 1e16     # convert cm^2/s -> Angstrom^2/s
        D_list.append(D_contour)


    D_avg = np.mean(D_list)
    D_std = np.std(D_list)

    print(f"  Average D_1D = {D_avg:.4e} ± {D_std:.4e} Å²/s")

    return D_avg

#####################################################################################

#######################EXECUTE#######################################

def main(n_chain, n_site, sru_length, carrier, T,
         lambda_0, output_folder, V_inter, P):


    try:
        D_contour = average_D_contour(n_chain, n_site, sru_length, carrier, T, output_folder)

        k_esc = escape_rate.main( n_chain, n_site, T, carrier, lambda_0, output_folder, V_inter)

        tau2 = 1.0 / k_esc

        D_3D = Calculate_D3D(D_contour, P, k_esc)          # Angstrom^2/s
        D_3D_cm2 = D_3D * 1e-16                            # cm^2/s

        # Mobility via Einstein relation
        mu_3D = D_3D * (q / (kB * T)) * 1e-16              # cm^2/(V.s)

    except Exception as err:
        print(f"  ERROR in 3D diffusivity: {err}", flush=True)
        return 0.0, 0.0, 1, {}                             # failed

    # Validity check: contour distance travelled before escape vs chain length
    L_chain = n_site * sru_length                      # Angstrom
    ell = np.sqrt(D_contour * tau2)                    # Angstrom


    print(f"  D_3D          = {D_3D_cm2:.6e} cm²/s")
    print(f"  mu_3D         = {mu_3D:.6e} cm²/(V·s)")

    if ell > 0.3 * L_chain:
        print(f"  WARNING: average escape length ell = {ell:.1f} Å "
              f"> 0.3 × chain length L_chain = {L_chain:.1f} Å")
        print("           Charge reaches chain ends before escaping; "
              "infinite-chain WLC overestimates D_3D")


    # Values returned for analysis (written to file by the main program)
    #   r2_esc: mean squared 3D displacement during one stay on a chain,
    #           <R^2>_esc = Integral <R^2(t)> k_esc exp(-k_esc t) dt = 6 D_3D tau2
    results = {
        'D1D':    D_contour * 1e-16,         # cm^2/s   (chain-averaged contour diffusivity)
        'k_esc':  k_esc,                     # s^-1
        'r2_esc': 6.0 * D_3D * tau2,         # Angstrom^2
        'l':      ell,                       # Angstrom (contour distance before escape)
        'D_3D':   D_3D_cm2,                  # cm^2/s
        'mu_3D':  mu_3D,                     # cm^2/(V.s)
    }

    return D_3D_cm2, mu_3D, 0, results                     # success

################################################################################################