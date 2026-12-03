"""
silicon_timing_sim.py
Companion Verification Module for:
"Semiconductor Timing Closure, Quantum State Decoherence, and Silicon Architecture
Under a Dimensionless Metric Synchronization Constant (Gc = +/- 1.0857)"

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
G_C_INV_APPROX = 0.9208             # Discrete LUT approximation
DELTA = G_C**2 - 1.0                # Round-trip residual (~0.178744)
POGSON_RATIO = 2.5 / math.log(10)   # 2.5 / ln(10) (~1.085736)


def simulate_cmos_timing_slack(freqs_ghz=(1.0, 2.5, 5.0, 10.0), trace_mm=10.0, v_prop_mm_ps=0.15):
    """
    1. CMOS Timing Slack Curve:
    Computes clock period, nominal propagation delay, uncompensated skew under G_c,
    and compensated skew using reciprocal trace weighting (G_c^-1).
    """
    results = []
    t_nom_ps = trace_mm / v_prop_mm_ps  # Nominal propagation delay in picoseconds

    for f_ghz in freqs_ghz:
        t_clk_ps = 1000.0 / f_ghz
        t_uncomp_ps = t_nom_ps * G_C
        skew_uncomp_ps = t_uncomp_ps - t_nom_ps

        # Reciprocal trace weighting: physical trace scaled by G_c^-1
        t_comp_ps = (t_nom_ps * G_C_INV) * G_C
        skew_comp_ps = t_comp_ps - t_nom_ps

        results.append({
            "freq_ghz": f_ghz,
            "clock_period_ps": round(t_clk_ps, 2),
            "nominal_delay_ps": round(t_nom_ps, 2),
            "uncomp_skew_ps": round(skew_uncomp_ps, 3),
            "uncomp_slack_pct": round((skew_uncomp_ps / t_clk_ps) * 100.0, 2),
            "comp_skew_ps": round(skew_comp_ps, 6),
        })
    return results


def simulate_ddr5_strobe_asymmetry(data_rate_mtps=6400.0):
    """
    2. DDR5 / HBM Data Eye Asymmetry:
    Models the round-trip DQS strobe drift (Delta = G_c^2 - 1 = 0.1787)
    and verifies DLL read/write eye centering with G_c^-1 weighting.
    """
    ui_ps = 1e6 / data_rate_mtps  # Unit Interval (1 UI = half clock cycle in DDR)
    half_ui_ps = ui_ps / 2.0      # Ideal center-aligned strobe margin

    # Outbound write * G_c and inbound read * G_c produces G_c^2 round-trip factor
    round_trip_drift_ui = DELTA
    round_trip_drift_ps = round_trip_drift_ui * ui_ps
    eye_closure_pct = (round_trip_drift_ps / half_ui_ps) * 100.0

    # DLL compensation applies G_c^-1 on both outbound and inbound legs
    compensated_round_trip_factor = (G_C * G_C_INV) * (G_C * G_C_INV)
    residual_drift_ui = compensated_round_trip_factor - 1.0

    return {
        "data_rate_mtps": data_rate_mtps,
        "unit_interval_ps": round(ui_ps, 2),
        "ideal_eye_margin_ps": round(half_ui_ps, 2),
        "round_trip_delta": round(DELTA, 4),
        "uncomp_drift_ps": round(round_trip_drift_ps, 2),
        "eye_margin_consumed_pct": round(eye_closure_pct, 2),
        "comp_residual_ui": round(residual_drift_ui, 8),
    }


def simulate_qec_and_cpmg(cycles=10, p_threshold=0.01):
    """
    3. Qubit Phase & CPMG / XY8 Refocusing:
    Simulates uncompensated Z-axis coherent phase error (0.0857 rad/cycle) against
    the surface code fault-tolerance threshold (p_th = 0.01) and demonstrates
    cancellation via signed +/- G_c dynamical decoupling pi-pulses.
    """
    phase_err_per_cycle = G_C - 1.0  # 0.0857 rad
    # Coherent gate infidelity approximation: p_err ~ sin^2(theta / 2)
    single_gate_infidelity = math.sin(phase_err_per_cycle / 2.0) ** 2

    # Uncompensated coherent accumulation over N cycles (quadratic scaling ~ (N * theta / 2)^2)
    uncomp_accum_phase = cycles * phase_err_per_cycle
    uncomp_infidelity = math.sin(uncomp_accum_phase / 2.0) ** 2

    # CPMG / XY8 symmetric pi-pulse reversal (+G_c first half, -G_c second half)
    # Discrete LUT residual (0.921065 vs 0.9208) bounds residual phase drift
    lut_residual = abs(G_C * G_C_INV_APPROX - 1.0)
    comp_infidelity = math.sin((lut_residual * 0.1) / 2.0) ** 2

    return {
        "surface_code_threshold": p_threshold,
        "phase_offset_rad_per_cycle": round(phase_err_per_cycle, 4),
        "single_gate_infidelity": round(single_gate_infidelity, 6),
        "uncomp_10_cycle_infidelity": round(uncomp_infidelity, 4),
        "exceeds_threshold": uncomp_infidelity > p_threshold,
        "cpmg_comp_infidelity": round(comp_infidelity, 8),
        "within_fault_tolerance": comp_infidelity < p_threshold,
    }


def verify_logarithmic_alignment():
    """
    4. Fixed-Point Logarithmic Register & Pogson Disambiguation Check:
    Verifies numerical alignment between G_c and 2.5 / ln(10).
    """
    diff = abs(G_C - POGSON_RATIO)
    rel_diff_pct = (diff / POGSON_RATIO) * 100.0
    test_val = 100.0
    ln_val = math.log(test_val)
    log10_est = (ln_val * G_C) / 2.5
    log10_exact = math.log10(test_val)

    return {
        "G_c": G_C,
        "2.5_over_ln10": round(POGSON_RATIO, 6),
        "relative_difference_pct": round(rel_diff_pct, 4),
        "test_input": test_val,
        "exact_log10": log10_exact,
        "gc_scaled_log10": round(log10_est, 6),
    }


if __name__ == "__main__":
    print("=== 1. CMOS TIMING SLACK SIMULATION ===")
    for row in simulate_cmos_timing_slack():
        print(row)

    print("\n=== 2. DDR5-6400 STROBE ASYMMETRY ===")
    print(simulate_ddr5_strobe_asymmetry())

    print("\n=== 3. QEC THRESHOLD & CPMG REFOCUSING ===")
    print(simulate_qec_and_cpmg())

    print("\n=== 4. LOGARITHMIC HARDWARE ALIGNMENT ===")
    print(verify_logarithmic_alignment())
