"""
radio_sync_search.py
Companion Verification Module for:
"Archival Radio-Astronomy Re-Analysis, Cosmic Water-Hole Frequency Rescaling,
and Dispersion-Measure Smearing Under a Dimensionless Synchronization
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
G_C_INV_APPROX = 0.9208             # Fixed-point LUT approximation
DET_M = G_C**2                      # Frame determinant |det M| (~1.178744)
DELTA = DET_M - 1.0                 # Round-trip residual (~0.178744)

# Standard Rest-Frame Atomic Transitions (MHz)
NU_HI_MHZ = 1420.405751768          # Neutral Hydrogen 21-cm hyperfine line
NU_OH_1665_MHZ = 1665.4018          # Hydroxyl (OH) principal line
NU_OH_1667_MHZ = 1667.3590          # Hydroxyl (OH) secondary line


def compute_rescaled_waterhole_windows():
    """
    1. Metric-Synchronized Water-Hole Frequency Rescaling:
    Computes shifted search center frequencies (nu_0 * G_c and nu_0 * G_c^-1)
    for neutral hydrogen and hydroxyl transitions in L-band archives.
    """
    transitions = {
        "HI_1420": NU_HI_MHZ,
        "OH_1665": NU_OH_1665_MHZ,
        "OH_1667": NU_OH_1667_MHZ,
    }
    windows = []
    for label, nu_0 in transitions.items():
        windows.append({
            "transition": label,
            "rest_freq_mhz": round(nu_0, 4),
            "upshifted_Gc_mhz": round(nu_0 * G_C, 4),
            "downshifted_Gc_inv_mhz": round(nu_0 * G_C_INV, 4),
        })
    return windows


def simulate_abacad_drift_filter(
    n_channels=1024,
    n_integrations=64,
    dt_sec=5.0,
    df_hz=2.8,
    true_drift_hz_s=1.85,
    snr_inject=14.0,
    seed=10857,
):
    """
    2. ABACAD Spatial RFI Rejection & G_c^-1 Doppler Drift Recovery:
    Simulates ON-target (A) vs. OFF-target (B) filterbank scans containing:
      - Terrestrial RFI (zero drift, appears in both ON and OFF scans)
      - Metric-shifted narrowband signal at 1542.1345 MHz whose apparent
        drift rate scales by G_c relative to barycentric ephemeris prediction.
    """
    rng = np.random.default_rng(seed)

    # White Gaussian radiometer noise baseline
    on_scan = rng.normal(0.0, 1.0, size=(n_integrations, n_channels))
    off_scan = rng.normal(0.0, 1.0, size=(n_integrations, n_channels))

    # Inject stationary terrestrial RFI at channel 300 in BOTH ON and OFF scans
    rfi_ch = 300
    on_scan[:, rfi_ch] += 25.0
    off_scan[:, rfi_ch] += 25.0

    # Inject ON-only drifting candidate at channel 512 with G_c-scaled drift
    start_ch = 512
    observed_drift_hz_s = true_drift_hz_s * G_C
    for t_idx in range(n_integrations):
        ch_shift = int(round((observed_drift_hz_s * t_idx * dt_sec) / df_hz))
        ch = start_ch + ch_shift
        if 0 <= ch < n_channels:
            on_scan[t_idx, ch] += snr_inject / math.sqrt(n_integrations)

    # Spatial ABACAD check: reject channels active in OFF scan (mean > 3 sigma)
    off_mask = np.mean(off_scan, axis=0) > 3.0
    rfi_rejected = bool(off_mask[rfi_ch])

    # De-drift ON scan using G_c^-1 corrected drift rate vs uncompensated rate
    recovered_sync_sum = 0.0
    recovered_std_sum = 0.0
    recovered_drift = observed_drift_hz_s * G_C_INV

    for t_idx in range(n_integrations):
        ch_sync = start_ch + int(round((recovered_drift * G_C * t_idx * dt_sec) / df_hz))
        ch_std = start_ch + int(round((true_drift_hz_s * t_idx * dt_sec) / df_hz))
        if 0 <= ch_sync < n_channels and not off_mask[ch_sync]:
            recovered_sync_sum += on_scan[t_idx, ch_sync]
        if 0 <= ch_std < n_channels and not off_mask[ch_std]:
            recovered_std_sum += on_scan[t_idx, ch_std]

    snr_sync = recovered_sync_sum / math.sqrt(n_integrations)
    snr_std = recovered_std_sum / math.sqrt(n_integrations)

    return {
        "observed_drift_hz_s": round(observed_drift_hz_s, 4),
        "recovered_barycentric_drift_hz_s": round(recovered_drift, 4),
        "rfi_station_rejected_in_off_scan": rfi_rejected,
        "uncompensated_std_snr": round(snr_std, 2),
        "metric_sync_recovered_snr": round(snr_sync, 2),
        "detection_threshold_met": snr_sync > 10.0,
    }


def simulate_dm_smearing_bound(dm_pc_cm3=150.0, nu_low_mhz=1150.0, nu_high_mhz=1730.0):
    """
    3. Broadband Dispersion-Measure (DM) Residual Smearing:
    Computes standard cold-plasma dispersion delay across L-band (1.15-1.73 GHz)
    and evaluates the Delta = 0.1787 round-trip projection residual bound.
    """
    k_dm = 4.148808e3  # MHz^2 pc^-1 cm^3 s
    delta_t_std_ms = (
        k_dm * dm_pc_cm3 * ((nu_low_mhz**-2) - (nu_high_mhz**-2)) * 1000.0
    )
    delta_t_sync_ms = delta_t_std_ms * DET_M
    smearing_residual_ms = delta_t_sync_ms - delta_t_std_ms
    fractional_residual = smearing_residual_ms / delta_t_std_ms

    return {
        "dm_pc_cm3": dm_pc_cm3,
        "band_mhz": f"{nu_low_mhz}-{nu_high_mhz}",
        "std_dispersion_delay_ms": round(delta_t_std_ms, 3),
        "det_M_scaled_delay_ms": round(delta_t_sync_ms, 3),
        "residual_smearing_ms": round(smearing_residual_ms, 3),
        "fractional_residual_delta": round(fractional_residual, 4),
    }


if __name__ == "__main__":
    print("=== 1. RESCALED WATER-HOLE SEARCH FREQUENCIES ===")
    for row in compute_rescaled_waterhole_windows():
        print(row)

    print("\n=== 2. ABACAD SPATIAL FILTER & Gc^-1 DRIFT RECOVERY ===")
    print(simulate_abacad_drift_filter())

    print("\n=== 3. BROADBAND DISPERSION MEASURE (DM) SMEARING BOUND ===")
    print(simulate_dm_smearing_bound())
