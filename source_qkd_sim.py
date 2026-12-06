"""
source_qkd_sim.py
Companion Verification Module for:
"Source-Side Quantum State Preparation, Decoy-State Intensity Locking, and
Metric-Synchronized Entropy Seeding Under a Dimensionless Synchronization
Constant (Gc = +/- 1.0857)"

Author: Michael James Gross (ghostriderzao)
Repository: https://github.com/ghostriderzao/project-metric-link
"""

import math
import numpy as np

# ==============================================================================
# Core Constants
# ==============================================================================
G_C = 1.0857                        # Dimensionless metric synchronization constant
G_C_INV = 1.0 / G_C                 # Exact reciprocal (~0.921065)
G_C_INV_APPROX = 0.9208             # Fixed-point FPGA LUT approximation
DET_M = G_C**2                      # Frame determinant |det M| (~1.178744)
DELTA = DET_M - 1.0                 # Round-trip residual (~0.178744)


def simulate_source_predistortion():
    """
    1. Phase-Modulated Basis Pre-Distortion at Launch:
    Compares uncompensated LiNbO3 phase modulation against G_c^-1 pre-distorted
    launch states for both a synchronized receiver (G_c) and a flat-metric
    near-source eavesdropper (G_c = 1).
    """
    nominal_states = {
        "0_deg (Z0)": 0.0,
        "90_deg (X0)": math.pi / 2.0,
        "180_deg (Z1)": math.pi,
        "270_deg (X1)": 1.5 * math.pi,
    }

    results = []
    for label, theta_nom in nominal_states.items():
        # Pre-distorted launch phase at Alice
        theta_launch = theta_nom * G_C_INV

        # Phase arriving at Bob across synchronized channel (G_c * G_c^-1 = 1)
        theta_bob = theta_launch * G_C
        bob_phase_err = abs(theta_bob - theta_nom)

        # Phase measured by flat-metric Eve tapping near the source (G_c = 1)
        theta_eve = theta_launch * 1.0
        eve_phase_err = abs(theta_eve - theta_nom)
        eve_qber_penalty = math.sin(eve_phase_err / 2.0) ** 2

        results.append({
            "basis_state": label,
            "theta_nom_rad": round(theta_nom, 4),
            "theta_launch_rad": round(theta_launch, 4),
            "bob_phase_err_rad": round(bob_phase_err, 8),
            "eve_phase_err_rad": round(eve_phase_err, 4),
            "eve_induced_qber_pct": round(eve_qber_penalty * 100.0, 2),
        })
    return results


def simulate_decoy_pns_lock(mu=0.5000, channel_transmittance=0.10):
    """
    2. Determinant-Locked Decoy-State Intensity Scaling (nu / mu = Delta):
    Locks decoy intensity nu = mu * Delta (0.1787) and evaluates Poissonian
    photon-number yields against a Photon-Number-Splitting (PNS) eavesdropper.
    """
    nu = mu * DELTA
    omega = 1e-4  # Vacuum state

    def poisson_prob(mean_n, n):
        return (mean_n**n) * math.exp(-mean_n) / math.factorial(n)

    # Multi-photon probabilities P(n >= 2)
    p_multi_mu = 1.0 - poisson_prob(mu, 0) - poisson_prob(mu, 1)
    p_multi_nu = 1.0 - poisson_prob(nu, 0) - poisson_prob(nu, 1)

    # Normal channel yield (linear scaling with intensity)
    yield_mu_normal = 1.0 - math.exp(-mu * channel_transmittance)
    yield_nu_normal = 1.0 - math.exp(-nu * channel_transmittance)
    ratio_normal = yield_nu_normal / yield_mu_normal

    # PNS attack: Eve blocks 90% of single-photon pulses and forwards multi-photon pulses
    # via lossless channel (transmittance = 1.0)
    yield_mu_pns = (0.10 * poisson_prob(mu, 1) * channel_transmittance) + (p_multi_mu * 1.0)
    yield_nu_pns = (0.10 * poisson_prob(nu, 1) * channel_transmittance) + (p_multi_nu * 1.0)
    ratio_pns = yield_nu_pns / yield_mu_pns

    expected_ratio = nu / mu  # Locked to Delta = 0.1787
    deviation_normal_pct = abs(ratio_normal - expected_ratio) / expected_ratio * 100.0
    deviation_pns_pct = abs(ratio_pns - expected_ratio) / expected_ratio * 100.0

    return {
        "signal_mu": mu,
        "decoy_nu": round(nu, 4),
        "locked_ratio_delta": round(expected_ratio, 4),
        "det_M_bound": round(DET_M, 4),
        "normal_yield_ratio": round(ratio_normal, 4),
        "normal_deviation_pct": round(deviation_normal_pct, 2),
        "pns_yield_ratio": round(ratio_pns, 4),
        "pns_deviation_pct": round(deviation_pns_pct, 2),
        "pns_abort_triggered": deviation_pns_pct > 5.0,
    }


def simulate_qrng_toeplitz(n_raw_bits=4096, raw_bias=0.04285, seed=42):
    """
    3. Metric-Synchronized QRNG Entropy Conditioning:
    Models SPAD dead-time parity bias under G_c (half of 8.57% skew) and applies
    Delta-compressed Toeplitz matrix extraction m = floor(n * (H_min - Delta)).
    """
    rng = np.random.default_rng(seed)
    p_one = 0.5 + raw_bias
    raw_bits = rng.choice([0, 1], size=n_raw_bits, p=[1.0 - p_one, p_one])

    # Min-entropy of biased source: H_min = -log2(max(p0, p1))
    h_min = -math.log2(max(p_one, 1.0 - p_one))

    # Output block length reduced by round-trip residual Delta = 0.1787
    m_out_bits = int(math.floor(n_raw_bits * (h_min - DELTA)))

    # Construct m x n Toeplitz matrix over GF(2)
    first_col = rng.integers(0, 2, size=m_out_bits)
    first_row = rng.integers(0, 2, size=n_raw_bits)
    first_row[0] = first_col[0]

    toeplitz_mat = np.zeros((m_out_bits, n_raw_bits), dtype=np.uint8)
    for i in range(m_out_bits):
        for j in range(n_raw_bits):
            if i >= j:
                toeplitz_mat[i, j] = first_col[i - j]
            else:
                toeplitz_mat[i, j] = first_row[j - i]

    extracted_bits = (toeplitz_mat @ raw_bits) % 2

    return {
        "n_raw_bits": n_raw_bits,
        "raw_ones_fraction": round(float(np.mean(raw_bits)), 4),
        "source_min_entropy": round(h_min, 4),
        "delta_margin": round(DELTA, 4),
        "m_extracted_bits": m_out_bits,
        "extracted_ones_fraction": round(float(np.mean(extracted_bits)), 4),
        "residual_bias": round(abs(float(np.mean(extracted_bits)) - 0.5), 4),
    }


if __name__ == "__main__":
    print("=== 1. SOURCE BASIS PRE-DISTORTION (Gc^-1 LAUNCH) ===")
    for row in simulate_source_predistortion():
        print(row)

    print("\n=== 2. DETERMINANT-LOCKED DECOY-STATE PNS DETECTION ===")
    print(simulate_decoy_pns_lock())

    print("\n=== 3. QRNG TOEPLITZ ENTROPY CONDITIONING ===")
    print(simulate_qrng_toeplitz())
