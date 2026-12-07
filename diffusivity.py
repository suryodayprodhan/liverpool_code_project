import numpy as np
import scipy.sparse as sp

kB = 8.617333262e-5      # eV/K   (Boltzmann constant)
q = 1.0                  # elementary charge (eV per volt units)


#####################################SETUP#######################################################################
def read_and_sort(ichain, n_site, carrier, folder_path):

    eigenvalues = np.loadtxt(f"{folder_path}localized_state_energy_{ichain}.out")
    eigenvectors = np.loadtxt(f"{folder_path}localized_state_coefficient_{ichain}.out")
    rates = np.loadtxt(f"{folder_path}localized_state_hopping_rate_{ichain}.out").reshape(n_site, n_site)
    ll_data = np.loadtxt(f"{folder_path}localized_state_ll_{ichain}.out")
    co_ords = ll_data[:, 0]

    # Un-reverse hole rate matrix from static_disordered_hamiltonian to match eigenstate ordering
    if carrier == 'h':
        rates = rates[::-1, ::-1]

    #Sort all values as per index of SRU with chain center as 0
    sort_idx = np.argsort(co_ords)
    co_ords = co_ords[sort_idx]
    eigenvalues = eigenvalues[sort_idx]
    eigenvectors = eigenvectors[sort_idx]
    rates = rates[np.ix_(sort_idx, sort_idx)]

    return eigenvalues, eigenvectors, rates, co_ords


def initial_state(eigenvalues, n_site, carrier):

    # locate the site near chain center with lowest energy as state to be occupied fully initially, P=1 at t=0
    mid = n_site // 2
    half_range = n_site // 20
    lo = max(0, mid - half_range)
    hi = min(n_site, mid + half_range)

    if carrier == 'e':
        nc = lo + np.argmin(eigenvalues[lo:hi])
    elif carrier == 'h':
        nc = lo + np.argmax(eigenvalues[lo:hi])
    
    return nc
################################################################################################

##########################################CALCULATE#############################################
N_STEPS = 10000          # number of time steps for the master equation)
DT_FRACTION = 0.25        # timestep as fraction of inverse fastest total rate
FIT_FRACTION = 3 / 4     # fit diffusivity from this fraction of the run onward
END_PROB_WARN = 1e-4     # warn if occupancy of either end site exceeds this
                         # at the end of the run (charge reached chain ends)

def master_equation(eigenvectors, rates, nc, n_site, sru_length,
                        n_steps=N_STEPS, ichain=None):

    # Master equation needs k[i,j] = rate FROM state j TO state i, so transpose.
    k = np.ascontiguousarray(rates.T)
    k_out = np.sum(k, axis=0)          # total outgoing rate from each state

    # Time step from fastest total outgoing rate
    max_out = np.max(k_out)
    dt = DT_FRACTION / max_out

    # Per-eigenstate weight for the MSD measured from the start state.
    # eigenvectors[alpha, site]. Measuring from x0 (the centre of state nc)
    # rather than the chain centre removes the 2 x0 <dx> cross term, which
    # made the slope (and D) negative when nc sits off-centre.
    x = np.arange(n_site) * sru_length                     # Angstrom
    x0 = (eigenvectors[nc] ** 2) @ x                       # <x> of state nc
    w = (eigenvectors ** 2) @ ((x - x0) ** 2)              # length n_site

    # Initial conditions
    P = np.zeros(n_site)
    P[nc] = 1.0

    msd = np.zeros(n_steps)
    msd[0] = w @ P

    for t in range(1, n_steps):
        P = P + dt * (k @ P - k_out * P)
        msd[t] = w @ P

    p_left = (eigenvectors[:, 0] ** 2) @ P              # first site
    p_right = (eigenvectors[:, -1] ** 2) @ P            # last site    
    if max(p_left, p_right) > END_PROB_WARN:
        print(f"WARNING (chain {ichain}): end-site occupancy exceeds "
              f"{END_PROB_WARN:.0e} after {n_steps} steps (left {p_left:.2e}, "
              f"right {p_right:.2e}). The charge is highly delocalised and has "
              f"reached the chain ends, so the MSD is affected by the finite "
              f"chain and the diffusivity/mobility may be inaccurate. "
              f"Try increasing the chain length (n_site).")

    return msd, dt

def calculate_msd(msd, dt, T, n_steps=N_STEPS):
    #Slope of <x^2> vs t, at high values of t, leads to diffusivity

    leave = int(n_steps * FIT_FRACTION)
    times = np.arange(n_steps) * dt
    slope, _ = np.polyfit(times[leave:], msd[leave:], 1)
                             
    D_cm2 = slope * 0.5 * 1e-16      #1E-16 for Angstrom^2 / s to cm^2 / s

    return D_cm2

#################################################################################################

#####################################EXECUTE###############################################

def main(ichain, n_site, sru_length, carrier, T, output_folder):

    try:
        eigenvalues, eigenvectors, rates, co_ords = read_and_sort(ichain, n_site, carrier, output_folder)

        nc = initial_state(eigenvalues, n_site, carrier)

        msd, dt = master_equation( eigenvectors, rates, nc, n_site, sru_length, n_steps=N_STEPS,
            ichain=ichain)

        D_cm2 = calculate_msd(msd, dt, T, n_steps=N_STEPS)
        mobility= D_cm2* (q/(kB*T))

        print(f"Diffusivity {D_cm2:.6e} cm^2/s")
        print(f"Mobility {mobility:.10f} cm^2/(V.s)")

        return mobility, 0

    except Exception as e:
        print(f"Error in diffusivity.main: {e}", flush=True)
        return 0.0, 1

#################################################################################################
