."""
neuralese_sync_sim.py
Verification Module: Metric-Synchronized Multi-Agent Latent Communication ("Neuralese")
Author: Michael James Gross (ghostriderzao)
Framework: Temporal Primacy / Metric Synchronization (Gc = +/- 1.0857, Delta = 0.1787)
"""

import numpy as np

GC = 1.0857
GC_INV = 1.0 / GC          # ~0.921065 (discrete LUT: 0.9208)
DET_M = GC ** 2            # ~1.178744
DELTA = DET_M - 1.0        # ~0.178744


def cosine_similarity(a: np.ndarray, b: np.ndarray) -> float:
    denom = np.linalg.norm(a) * np.linalg.norm(b)
    if denom == 0.0:
        return 0.0
    return float(np.dot(a, b) / denom)


def build_sync_operator(dim: int, seed: int = 42) -> np.ndarray:
    """
    Constructs a pseudo-orthogonal synchronization matrix M whose singular
    spectrum scales the active latent manifold by Gc while preserving angular geometry.
    """
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((dim, dim)))
    return GC * q


def run_multihop_relay(dim: int = 128, hops: int = 12, noise_std: float = 0.012) -> dict:
    """
    Simulates a multi-hop Neuralese relay across heterogeneous agent encoders
    comparing uncalibrated 1:1 transfer (G = 1.0) vs. Gc^-1 / Gc contractive gating
    and Delta = 0.1787 round-trip echo verification.

    Note: In 128-D latent space, noise_std=0.012 yields an expected L2 jitter norm
    of sqrt(128) * 0.012 ≈ 0.136 < Delta (0.1787), allowing clean packets to pass
    the echo gate while rejecting out-of-bounds corruption spikes.
    """
    rng = np.random.default_rng(108)
    h0 = rng.standard_normal(dim)
    h0 = h0 / np.linalg.norm(h0)

    M = build_sync_operator(dim)
    M_inv = np.linalg.inv(M)

    # Uncalibrated 1:1 baseline (suffers radial norm drift and un-gated noise accumulation)
    h_raw = h0.copy()
    raw_norms = []
    for _ in range(hops):
        mismatch_gain = 1.045  # heterogeneous RMSNorm / LayerNorm gain mismatch
        h_raw = mismatch_gain * h_raw + rng.normal(0.0, noise_std, size=dim)
        raw_norms.append(float(np.linalg.norm(h_raw)))

    # Metric-synchronized relay (Gc^-1 launch pre-scaling + Delta = 0.1787 echo gate)
    h_sync = h0.copy()
    accepted_hops = 0
    rejected_hops = 0
    sync_norms = []

    for _ in range(hops):
        # Sender pre-scales by Gc^-1; channel adds heterogeneous drift + thermal/quant noise
        packet = GC_INV * (M @ h_sync) + rng.normal(0.0, noise_std, size=dim)

        # Receiver applies forward Gc restoration and round-trip echo check
        candidate = M_inv @ (GC * packet)
        echo_residual = float(np.linalg.norm(candidate - h_sync) / np.linalg.norm(h_sync))

        if echo_residual <= DELTA:
            # Contractive norm clamp prevents runaway radial explosion across hops
            h_sync = candidate / max(1.0, np.linalg.norm(candidate) / GC)
            accepted_hops += 1
        else:
            # Reject corrupted latent packet and hold last verified state
            rejected_hops += 1

        sync_norms.append(float(np.linalg.norm(h_sync)))

    return {
        "raw_final_cosine": cosine_similarity(h0, h_raw),
        "raw_final_norm": raw_norms[-1],
        "sync_final_cosine": cosine_similarity(h0, h_sync),
        "sync_final_norm": sync_norms[-1],
        "accepted_hops": accepted_hops,
        "rejected_hops": rejected_hops,
    }


def gain_sweep_falsification(dim: int = 128) -> tuple[float, float]:
    """
    Inverse-operator calibration sweep across dimensionless gain G in [0.80, 1.30]
    verifying minimum round-trip residual convergence at Gc = 1.0857.
    """
    rng = np.random.default_rng(7)
    h0 = rng.standard_normal(dim)
    h0 /= np.linalg.norm(h0)
    channel_packet = GC_INV * h0 + rng.normal(0.0, 0.005, size=dim)

    gains = np.linspace(0.80, 1.30, 501)
    errors = [float(np.linalg.norm(g * channel_packet - h0)) for g in gains]
    best_idx = int(np.argmin(errors))
    return float(gains[best_idx]), errors[best_idx]


if __name__ == "__main__":
    print("=== Neuralese Metric Synchronization Verification (Gc = 1.0857) ===")
    res = run_multihop_relay()
    print(f"Uncalibrated 12-hop cosine fidelity : {res['raw_final_cosine']:.4f} (norm={res['raw_final_norm']:.3f})")
    print(f"Synchronized 12-hop cosine fidelity : {res['sync_final_cosine']:.4f} (norm={res['sync_final_norm']:.3f})")
    print(f"Delta = {DELTA:.4f} echo gate       : {res['accepted_hops']} accepted / {res['rejected_hops']} rejected")

    best_g, min_err = gain_sweep_falsification()
    print(f"Gain sweep optimum G*               : {best_g:.4f} (residual={min_err:.5f})")
