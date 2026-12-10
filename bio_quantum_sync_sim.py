"""
bio_quantum_sync_sim.py
=======================
Cross-Domain Phase Synchronization in Bio-Quantum Neural Interfaces
Under a Dimensionless Metric Synchronization Constant (G_c = +/-1.0857)

Author: Michel James Gross
Repository: https://github.com/ghostriderzao/project-metric-link
License: CC BY 4.0 / MIT

Description:
    Simulates coupled clock-domain synchronization across:
      1. Biological action potentials (1-2 ms width, 10-100 Hz firing rate)
      2. Nitrogen-vacancy (NV) diamond ODMR fluorescence readout with shot noise
         and +/-1.5 C thermal zero-field splitting drift (-74 kHz/K)
      3. Continuous latent-state decoder trajectories on a normalized unit
         hypersphere (||h_t||_2 = 1)

    Compares phase-lock RMSE, spike-peak phase lag, convergence latency, and
    effective latent trajectory spread between:
      - Unscaled baseline (G = 1.0000, Delta = 0.0000)
      - Temporal Primacy synchronized loop (G_c = 1.0857, G_c^-1 = 0.9208,
        |det M| = 1.1787, Delta = 0.1787)
      - Parameter sweep G in [0.80, 1.30]
"""

import numpy as np


# Temporal Primacy Metric Synchronization Constants
G_C = 1.0857
G_C_INV = 0.9208
DET_M_ABS = 1.1787
DELTA = 0.1787  # |det M| - 1


def generate_neural_spike_train(
    duration_s: float = 2.0,
    fs_hz: float = 10000.0,
    mean_rate_hz: float = 40.0,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Synthesizes a Hodgkin-Huxley-style action-potential current trace (in pA/nT
    normalized units) with refractory period and Poisson inter-spike jitter.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration_s, 1.0 / fs_hz)
    signal = np.zeros_like(t)

    # Generate spike times with 3 ms absolute refractory period
    spike_times = []
    curr_t = 0.02
    while curr_t < duration_s - 0.01:
        isi = max(0.003, rng.exponential(1.0 / mean_rate_hz))
        spike_times.append(curr_t)
        curr_t += isi

    # Biphasic action-potential waveform (~1.5 ms depolarization + hyperpolarization)
    for ts in spike_times:
        dt = t - ts
        mask = (dt >= -0.001) & (dt <= 0.005)
        tau = dt[mask]
        ap_wave = (
            np.exp(-((tau - 0.0006) ** 2) / (2.0 * (0.00035 ** 2)))
            - 0.28 * np.exp(-((tau - 0.0020) ** 2) / (2.0 * (0.00075 ** 2)))
        )
        signal[mask] += ap_wave

    # Normalize reference ground truth to unit peak amplitude
    signal /= np.max(np.abs(signal)) + 1e-12
    return t, signal


def simulate_nv_odmr_readout(
    t: np.ndarray,
    bio_signal: np.ndarray,
    thermal_drift_c: float = 1.5,
    seed: int = 10857,
) -> np.ndarray:
    """
    Models NV-diamond continuous-wave ODMR normalized contrast readout:
      - Zero-field splitting D ~ 2.87 GHz with -74 kHz/K thermal drift
      - Lorentzian linewidth gamma ~ 1.2 MHz
      - Spin-projection photon shot noise + slow baseline drift
      - Sliding-window whitening (W_0)
    """
    rng = np.random.default_rng(seed)
    n = len(t)

    # Slow +/-1.5 C sinusoidal + random-walk thermal drift
    temp_profile = thermal_drift_c * np.sin(2.0 * np.pi * 0.6 * t)
    freq_shift_khz = -74.0 * temp_profile  # -74 kHz/K NV ZFS shift

    # Lorentzian slope sensitivity degradation under thermal detuning
    gamma_khz = 1200.0
    detuning_factor = 1.0 / (1.0 + (freq_shift_khz / gamma_khz) ** 2)

    # Introduce 1-sample quantum-to-digital bin clock skew + spin shot noise
    raw_odmr = np.roll(bio_signal, 1) * detuning_factor
    raw_odmr[0] = 0.0
    shot_noise = rng.normal(0.0, 0.14, size=n)
    baseline_drift = 0.20 * np.sin(2.0 * np.pi * 1.1 * t)
    noisy_readout = raw_odmr + shot_noise + baseline_drift

    # Sliding-window baseline whitening (W_0 = 250 samples = 25 ms at 10 kHz)
    w0 = 250
    whitened = np.zeros_like(noisy_readout)
    for i in range(n):
        start = max(0, i - w0)
        window = noisy_readout[start : i + 1]
        mu = np.mean(window)
        sigma = np.std(window) + 1e-6
        whitened[i] = (noisy_readout[i] - mu) / sigma

    # Rescale whitened readout to match nominal spike amplitude scale
    whitened /= np.percentile(np.abs(whitened), 99.5) + 1e-12
    return whitened


def run_latent_sync_decoder(
    sensor_stream: np.ndarray,
    gain_g: float,
    damping_delta: float,
    latent_dim: int = 16,
    seed: int = 7,
) -> tuple[np.ndarray, float, int]:
    """
    Propagates continuous latent state h_t on the unit hypersphere ||h_t||_2 = 1:
        h_{t+1} = (1 - Delta) * F_theta(h_t, G^-1 * s_t) + Delta * h_t
    with integration aperture scaled by tau_int = G * tau_ref.
    """
    rng = np.random.default_rng(seed)
    n = len(sensor_stream)

    # Fixed orthogonal projection weights on R^d
    w_in = rng.normal(0.0, 1.0 / np.sqrt(latent_dim), size=latent_dim)
    w_rec, _ = np.linalg.qr(rng.normal(0.0, 1.0, size=(latent_dim, latent_dim)))
    w_out = w_in / (np.linalg.norm(w_in) ** 2 + 1e-12)

    h = np.zeros(latent_dim)
    h[0] = 1.0  # Start on unit hypersphere

    decoded = np.zeros(n)
    trajectory = np.zeros((n, latent_dim))

    # Effective integration step ratio tau_int / tau_ref = G
    alpha_int = min(1.0, 1.0 / gain_g) if gain_g >= 1.0 else gain_g
    g_inv = 1.0 / gain_g

    for i in range(n):
        # Integration aperture scaling
        s_prev = sensor_stream[i - 1] if i > 0 else sensor_stream[i]
        s_eff = alpha_int * sensor_stream[i] + (1.0 - alpha_int) * s_prev

        # Forward sensor scaling by G^-1 and continuous transition on hypersphere
        drive = np.tanh(0.65 * (w_rec @ h) + 0.85 * (g_inv * s_eff) * w_in)
        drive /= np.linalg.norm(drive) + 1e-12

        # Coupled metric synchronization update (Eq. 2)
        h_next = (1.0 - damping_delta) * drive + damping_delta * h
        h_next /= np.linalg.norm(h_next) + 1e-12
        h = h_next

        trajectory[i] = h
        decoded[i] = float(np.dot(w_out, h))

    # Normalize decoded readout amplitude for direct phase/RMSE comparison
    decoded /= np.percentile(np.abs(decoded), 99.5) + 1e-12

    # Compute effective trajectory volume proxy (trace of covariance on sphere)
    cov_eigvals = np.linalg.eigvalsh(np.cov(trajectory.T))
    effective_spread = float(np.sum(np.maximum(cov_eigvals, 0.0)))

    # Convergence cycles until running error stabilizes within 5% of final RMSE
    err_sq = (decoded - sensor_stream) ** 2
    running_rmse = np.sqrt(np.cumsum(err_sq) / (np.arange(n) + 1))
    final_rmse = running_rmse[-1]
    conv_idx = int(np.argmax(np.abs(running_rmse - final_rmse) <= 0.05 * final_rmse))

    return decoded, effective_spread, conv_idx


def compute_phase_lag_samples(ref: np.ndarray, est: np.ndarray, max_lag: int = 20) -> int:
    """Computes cross-correlation peak lag in samples."""
    lags = np.arange(-max_lag, max_lag + 1)
    corrs = [
        np.corrcoef(ref[max_lag:-max_lag], np.roll(est, -lag)[max_lag:-max_lag])[0, 1]
        for lag in lags
    ]
    return int(lags[int(np.argmax(corrs))])


def main() -> None:
    print("=" * 72)
    print("BIO-QUANTUM NEURAL INTERFACE PHASE SYNCHRONIZATION VERIFICATION")
    print(f"G_c = {G_C:.4f} | G_c^-1 = {G_C_INV:.4f} | |det M| = {DET_M_ABS:.4f} | Delta = {DELTA:.4f}")
    print("=" * 72)

    fs_hz = 10000.0
    t, bio_truth = generate_neural_spike_train(duration_s=2.0, fs_hz=fs_hz, mean_rate_hz=40.0)
    odmr_stream = simulate_nv_odmr_readout(t, bio_truth, thermal_drift_c=1.5)

    # 1. Baseline Unity Filter (G = 1.0000, Delta = 0.0000)
    dec_base, spread_base, conv_base = run_latent_sync_decoder(
        odmr_stream, gain_g=1.0000, damping_delta=0.0000
    )
    rmse_base = float(np.sqrt(np.mean((dec_base - bio_truth) ** 2)))
    lag_base = compute_phase_lag_samples(bio_truth, dec_base)

    # 2. Temporal Primacy Synchronized Filter (G_c = 1.0857, Delta = 0.1787)
    dec_sync, spread_sync, conv_sync = run_latent_sync_decoder(
        odmr_stream, gain_g=G_C, damping_delta=DELTA
    )
    rmse_sync = float(np.sqrt(np.mean((dec_sync - bio_truth) ** 2)))
    lag_sync = compute_phase_lag_samples(bio_truth, dec_sync)

    # 3. Reciprocal Mode Check (G_c^-1 = 0.9208, Delta = 0.1787)
    dec_inv, spread_inv, conv_inv = run_latent_sync_decoder(
        odmr_stream, gain_g=G_C_INV, damping_delta=DELTA
    )
    rmse_inv = float(np.sqrt(np.mean((dec_inv - bio_truth) ** 2)))
    lag_inv = compute_phase_lag_samples(bio_truth, dec_inv)

    print("\n[1] DIRECT BENCHMARK COMPARISON (10 kHz Sampling, +/-1.5 C Thermal Drift)")
    print(f"{'Mode':<32} {'RMSE':>10} {'Lag (ms)':>10} {'Conv Cycles':>13} {'Manifold Spread':>17}")
    print("-" * 86)
    print(f"{'Unscaled Unity (G=1.0000)':<32} {rmse_base:10.5f} {lag_base * 0.1:10.2f} {conv_base:13d} {spread_base:17.5f}")
    print(f"{'Metric Sync (G_c=1.0857)':<32} {rmse_sync:10.5f} {lag_sync * 0.1:10.2f} {conv_sync:13d} {spread_sync:17.5f}")
    print(f"{'Reciprocal (G_c^-1=0.9208)':<32} {rmse_inv:10.5f} {lag_inv * 0.1:10.2f} {conv_inv:13d} {spread_inv:17.5f}")

    rmse_reduction = ((rmse_base - rmse_sync) / rmse_base) * 100.0
    spread_compression = ((spread_base - spread_sync) / spread_base) * 100.0
    print("\n[2] SYNCHRONIZATION DELTA SUMMARY")
    print(f"  Round-Trip Scaling Norm (G_c * G_c^-1) : {G_C * G_C_INV:.6f}")
    print(f"  Phase-Lock RMSE Change vs Unity        : {rmse_reduction:+.2f}%")
    print(f"  Latent Manifold Volume Compression     : {spread_compression:+.2f}%")

    # 4. Falsification Sweep across G in [0.80, 1.30]
    print("\n[3] GAIN SWEEP FALSIFICATION CURVE (G in [0.80, 1.30], Delta = 0.1787)")
    sweep_vals = [0.80, 0.85, 0.9208, 1.0000, 1.0857, 1.15, 1.25, 1.30]
    for g_val in sweep_vals:
        dec_g, spread_g, _ = run_latent_sync_decoder(
            odmr_stream, gain_g=g_val, damping_delta=DELTA
        )
        rmse_g = float(np.sqrt(np.mean((dec_g - bio_truth) ** 2)))
        tag = ""
        if np.isclose(g_val, G_C):
            tag = " <-- G_c"
        elif np.isclose(g_val, G_C_INV):
            tag = " <-- G_c^-1"
        elif np.isclose(g_val, 1.0):
            tag = " <-- Unity"
        print(f"  G = {g_val:6.4f} | RMSE = {rmse_g:.5f} | Manifold Spread = {spread_g:.5f}{tag}")


if __name__ == "__main__":
    main()
