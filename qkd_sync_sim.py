"""
qkd_sync_sim.py
Companion simulation for Metric-Synchronized QKD & Hybrid CNSA 2.0 Key Derivation.

Author: Gross, Michael James (GitHub: ghostriderzao)
Repository: https://github.com/ghostriderzao/project-metric-link
License: MIT
"""

import hashlib
import math
import secrets
from dataclasses import dataclass
from typing import Tuple

# Core Temporal Primacy / Metric Synchronization Constants
G_C = 1.0857
G_C_INV = 0.9208          # Nominal reciprocal (exact 1 / 1.0857 = 0.92106475...)
DET_M = -1.1787           # Matrix determinant det(M)
DELTA_NOMINAL = 0.1787    # Residual |G_c|^2 - 1


@dataclass
class QKDChannelResult:
    mode: str
    raw_bits: int
    sifted_bits: int
    qber_raw: float
    qber_effective: float
    delta_observed: float
    intrusion_detected: bool
    secret_key_fraction: float
    final_key_bits: int


def binary_entropy(p: float) -> float:
    """Binary Shannon entropy H_2(p)."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def shor_preskill_key_rate(qber: float) -> float:
    """Asymptotic BB84 secret key fraction r = 1 - 2*H_2(QBER)."""
    if qber >= 0.11:
        return 0.0
    return max(0.0, 1.0 - 2.0 * binary_entropy(qber))


def simulate_bb84_link(
    n_pulses: int = 20000,
    fiber_km: float = 100.0,
    gc_locked: bool = True,
    eve_intercept_prob: float = 0.0,
    time_shift_ps: float = 0.0,
    delta_tolerance: float = 0.005,
) -> QKDChannelResult:
    """
    Simulates a BB84 optical channel comparing standard PLL gating vs.
    G_c = 1.0857 metric-locked gating with Delta = 0.1787 residual audit.
    """
    rng = secrets.SystemRandom()

    base_channel_qber = 0.012 + (0.00035 * fiber_km)
    metric_drift_qber = 0.0 if gc_locked else 0.032

    jitter = rng.gauss(0.0, 0.0008)
    attack_delta_shift = (time_shift_ps * 0.00025) + (eve_intercept_prob * 0.045)
    delta_obs = DELTA_NOMINAL + jitter + attack_delta_shift

    sifted = 0
    errors = 0

    for _ in range(n_pulses):
        alice_bit = rng.randint(0, 1)
        alice_basis = rng.randint(0, 1)
        bob_basis = rng.randint(0, 1)

        transmitted_bit = alice_bit
        if rng.random() < eve_intercept_prob:
            eve_basis = rng.randint(0, 1)
            if eve_basis != alice_basis:
                transmitted_bit = rng.randint(0, 1)

        total_err_prob = base_channel_qber + metric_drift_qber
        if rng.random() < total_err_prob:
            transmitted_bit ^= 1

        if alice_basis == bob_basis:
            sifted += 1
            if transmitted_bit != alice_bit:
                errors += 1

    qber_raw = errors / sifted if sifted > 0 else 1.0
    qber_eff = qber_raw

    delta_violation = gc_locked and (abs(delta_obs - DELTA_NOMINAL) > delta_tolerance)
    intrusion = (qber_eff >= 0.11) or delta_violation

    key_frac = 0.0 if intrusion else shor_preskill_key_rate(qber_eff)
    final_bits = int(sifted * key_frac)

    return QKDChannelResult(
        mode="G_c-Locked (1.0857)" if gc_locked else "Standard PLL",
        raw_bits=n_pulses,
        sifted_bits=sifted,
        qber_raw=round(qber_raw, 5),
        qber_effective=round(qber_eff, 5),
        delta_observed=round(delta_obs, 5),
        intrusion_detected=intrusion,
        secret_key_fraction=round(key_frac, 5),
        final_key_bits=final_bits,
    )


def hybrid_cnsa2_kdf(
    ml_kem_1024_secret: bytes,
    qkd_result: QKDChannelResult,
    qkd_key_bytes: bytes,
    session_id: str,
) -> Tuple[str, str]:
    """
    CNSA 2.0 + G_c-QKD Hybrid Key Derivation Function (SHA-384).
    Fails over cleanly to ML-KEM-1024 only if QKD detects a Delta/QBER violation.
    """
    hasher = hashlib.sha384()
    hasher.update(ml_kem_1024_secret)
    hasher.update(session_id.encode("utf-8"))

    if not qkd_result.intrusion_detected and qkd_result.final_key_bits >= 256:
        hasher.update(qkd_key_bytes)
        mode_used = "HYBRID (ML-KEM-1024 + G_c-QKD + SHA-384)"
    else:
        mode_used = "FAILOVER (CNSA 2.0 ML-KEM-1024 + SHA-384 ONLY)"

    return mode_used, hasher.hexdigest()


if __name__ == "__main__":
    print("=== Metric-Synchronized QKD & CNSA 2.0 Hybrid Simulation ===")
    print(f"Parameters: |G_c|={G_C}, G_c^-1={G_C_INV}, det(M)={DET_M}, Delta={DELTA_NOMINAL}\n")

    std_clean = simulate_bb84_link(fiber_km=100.0, gc_locked=False)
    gc_clean = simulate_bb84_link(fiber_km=100.0, gc_locked=True)
    gc_attack = simulate_bb84_link(fiber_km=100.0, gc_locked=True, time_shift_ps=60.0)

    for res in (std_clean, gc_clean, gc_attack):
        print(
            f"[{res.mode}] Sifted={res.sifted_bits} | QBER={res.qber_effective:.4f} | "
            f"Delta={res.delta_observed:.5f} | Intrusion={res.intrusion_detected} | "
            f"KeyRate={res.secret_key_fraction:.4f} | FinalBits={res.final_key_bits}"
        )

    pqc_secret = secrets.token_bytes(32)
    qkd_secret = secrets.token_bytes(32)

    print("\n--- Hybrid CNSA 2.0 KDF Output ---")
    for label, sim_res in [("Clean Link", gc_clean), ("Time-Shift Attack", gc_attack)]:
        kdf_mode, session_key = hybrid_cnsa2_kdf(pqc_secret, sim_res, qkd_secret, "NSS-LINK-01")
        print(f"{label}: {kdf_mode}\n  SHA-384 Session Key: {session_key[:48]}...")
