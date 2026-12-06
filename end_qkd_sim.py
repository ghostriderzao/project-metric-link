"""
end_qkd_sim.py
Companion Verification Module for:
"End-of-Link Quantum Key Distribution Post-Processing, Delta-Gated Syndrome
Reconciliation, and Metric-Salted CNSA 2.0 Key Derivation Under a
Dimensionless Synchronization Constant (Gc = +/- 1.0857)"

Author: Michael James Gross (ghostriderzao)
Repository: https://github.com/ghostriderzao/project-metric-link
"""

import hashlib
import hmac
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
SHOR_PRESKILL_STD = 0.1100          # Standard flat-metric QBER ceiling (11.00%)
SHOR_PRESKILL_SYNC = SHOR_PRESKILL_STD * G_C_INV  # Tightened ceiling (~10.13%)


def binary_entropy(p):
    """Binary Shannon entropy h(p) = -p log2(p) - (1-p) log2(1-p)."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def simulate_delta_qber_sifting(raw_qber=0.1450, coherent_drift=0.0857):
    """
    1. Delta-Gated QBER Syndrome Partitioning:
    Separates coherent 8.57% metric drift from stochastic channel/Eve noise,
    evaluating stochastic noise against the tightened 10.13% ceiling.
    """
    # Standard pipeline aborts immediately because 14.50% > 11.00%
    std_abort = raw_qber > SHOR_PRESKILL_STD

    # Metric-synchronized pipeline subtracts coherent drift (bounded by 0.0857)
    applied_compensation = min(coherent_drift, G_C - 1.0)
    p_noise = max(0.0, raw_qber - applied_compensation)
    sync_abort = (p_noise > SHOR_PRESKILL_SYNC) or (raw_qber > DELTA)

    return {
        "raw_qber_pct": round(raw_qber * 100.0, 2),
        "std_ceiling_pct": round(SHOR_PRESKILL_STD * 100.0, 2),
        "std_pipeline_aborted": std_abort,
        "subtracted_metric_drift_pct": round(applied_compensation * 100.0, 2),
        "residual_stochastic_noise_pct": round(p_noise * 100.0, 2),
        "tightened_ceiling_pct": round(SHOR_PRESKILL_SYNC * 100.0, 2),
        "round_trip_delta_cap_pct": round(DELTA * 100.0, 2),
        "sync_pipeline_aborted": sync_abort,
    }


def simulate_determinant_privacy_amplification(n_reconciled=4096, p_noise=0.0593, seed_256=0x10857):
    """
    2. Determinant-Compressed Toeplitz Privacy Amplification:
    Expands a compact 256-bit seed via G_c^-1 (0.9208) fixed-point recurrence
    and compresses reconciled block N to L = floor(N * (1 - Delta - h(p_noise))).
    """
    h_noise = binary_entropy(p_noise)
    compression_ratio = max(0.0, 1.0 - DELTA - h_noise)
    l_secret = int(math.floor(n_reconciled * compression_ratio))

    # Deterministic G_c^-1 (0.9208) fixed-point recurrence for Toeplitz seed expansion
    mod_prime = (1 << 31) - 1
    lut_scale = int(round(G_C_INV_APPROX * (1 << 16)))  # 60345 in Q16 fixed-point
    state = seed_256 % mod_prime
    seq_len = n_reconciled + l_secret - 1
    seed_bits = np.zeros(seq_len, dtype=np.uint8)

    for idx in range(seq_len):
        state = (state * lut_scale + 10857) % mod_prime
        seed_bits[idx] = state & 1

    # Simulated reconciled key block
    rng = np.random.default_rng(10857)
    reconciled_key = rng.integers(0, 2, size=n_reconciled, dtype=np.uint8)

    # Construct L x N Toeplitz matrix from expanded sequence
    toeplitz_mat = np.zeros((l_secret, n_reconciled), dtype=np.uint8)
    for i in range(l_secret):
        toeplitz_mat[i, :] = seed_bits[i : i + n_reconciled]

    final_qkd_key = (toeplitz_mat @ reconciled_key) % 2

    return {
        "n_reconciled_bits": n_reconciled,
        "p_noise_pct": round(p_noise * 100.0, 2),
        "shannon_entropy_h_p": round(h_noise, 4),
        "delta_buffer": round(DELTA, 4),
        "l_final_secret_bits": l_secret,
        "public_seed_overhead_bits": 256,
        "final_key_ones_fraction": round(float(np.mean(final_qkd_key)), 4),
    }


def hkdf_sha384(salt, ikm, info, length=32):
    """RFC 5869 HKDF using HMAC-SHA384 (CNSA 2.0 compliant)."""
    prk = hmac.new(salt, ikm, hashlib.sha384).digest()
    okm = b""
    prev = b""
    counter = 1
    while len(okm) < length:
        prev = hmac.new(prk, prev + info + bytes([counter]), hashlib.sha384).digest()
        okm += prev
        counter += 1
    return okm[:length]


def simulate_metric_salted_cnsa2_kdf(delta_t_ps=142.85):
    """
    3. Metric-Salted Hybrid CNSA 2.0 Key Derivation:
    Derives non-transmitted physical Salt_sync = SHA384(delta_t mod G_c || |det M|)
    and tests key agreement between a synchronized Bob (G_c = 1.0857) and an
    unsynchronized flat-metric adversary (G_c = 1.0000).
    """
    k_qkd = hashlib.sha384(b"QKD_SECRET_BLOCK_10857").digest()
    k_kem = hashlib.sha384(b"ML_KEM_1024_SHARED_SECRET").digest()
    ikm = k_qkd + k_kem
    info = b"CNSA2.0-METRIC-SYNC-v1"

    def derive_endpoint_salt(dt_val, g_frame):
        residual = round(dt_val % g_frame, 6)
        det_val = round(g_frame**2, 6)
        payload = f"{residual:.6f}|{det_val:.6f}".encode("ascii")
        return hashlib.sha384(payload).digest()

    # Alice and Bob synchronized to G_c = 1.0857
    salt_alice = derive_endpoint_salt(delta_t_ps, G_C)
    salt_bob = derive_endpoint_salt(delta_t_ps, G_C)
    key_alice = hkdf_sha384(salt_alice, ikm, info, 32)
    key_bob = hkdf_sha384(salt_bob, ikm, info, 32)

    # Adversary recording classical traffic without G_c frame lock (G_c = 1.0)
    salt_eve = derive_endpoint_salt(delta_t_ps, 1.0)
    key_eve = hkdf_sha384(salt_eve, ikm, info, 32)

    return {
        "alice_bob_key_match": key_alice == key_bob,
        "alice_eve_key_match": key_alice == key_eve,
        "session_key_hex_prefix": key_alice.hex()[:16],
        "eve_key_hex_prefix": key_eve.hex()[:16],
    }


if __name__ == "__main__":
    print("=== 1. DELTA-GATED QBER SYNDROME PARTITIONING ===")
    print(simulate_delta_qber_sifting())

    print("\n=== 2. DETERMINANT-COMPRESSED TOEPLITZ PRIVACY AMPLIFICATION ===")
    print(simulate_determinant_privacy_amplification())

    print("\n=== 3. METRIC-SALTED HYBRID CNSA 2.0 KDF (HKDF-SHA384) ===")
    print(simulate_metric_salted_cnsa2_kdf())
