"""
euclid_dr1_pipeline.py
Euclid DR1-Foundation TAP/ADQL Extraction, Section 15.2/15.3 Filtering,
and ECLIPSE Single-Lens & Double-Source-Plane Lens (DSPL) Ratio Audit
Repository: ghostriderzao/project-metric-link
Archive DOI: https://doi.org/10.5281/zenodo.24182514
Constants: G_c = ±1.0857, |det M| = 1.1787, delta = 0.1787
"""

from pathlib import Path
import numpy as np
import pandas as pd
from astroquery.esa.euclid import Euclid

# Metric Synchronization Constants
G_C = 1.0857
DET_M = 1.1787
DELTA = 0.1787


def resolve_dr1_table_names() -> tuple[str, str, str]:
    """
    Queries ESA Euclid TAP metadata to resolve the active DR1-Foundation
    Wide Survey MER, Spectroscopic, and Photometric redshift table names.
    """
    tables = Euclid.load_tables(only_names=True)
    dr1_tables = [t for t in tables if "dr1" in t.lower()]

    def _pick(keywords: list[str], fallback: str) -> str:
        matches = [t for t in dr1_tables if all(k in t.lower() for k in keywords)]
        wide_matches = [t for t in matches if "wide" in t.lower()]
        if wide_matches:
            return sorted(wide_matches, key=len)[0]
        if matches:
            return sorted(matches, key=len)[0]
        return fallback

    mer_table = _pick(["mer", "catalogue"], "dr1.euclid_dr1_mer_catalogue_wide_survey")
    spe_table = _pick(["spectro", "galaxy"], "dr1.euclid_dr1_spectro_z_spe_galaxy_candidates")
    phz_table = _pick(["phz", "photo_z"], "dr1.euclid_dr1_phz_photo_z")
    return mer_table, spe_table, phz_table


def build_section15_filtered_adql(
    mer_table: str,
    spe_table: str,
    phz_table: str,
    object_ids: list[int] | None = None,
    limit: int = 10000,
) -> str:
    """
    Constructs an ADQL query incorporating Euclid DR1-Foundation Explanatory
    Supplement Section 15.2 and 15.3 quality controls:
    - Section 15.2.1 (Slitless Spectroscopy): spe_rank = 0, spe_z_prob >= 0.95
    - Section 15.3.2 / 15.3.4 (T-PHOT & Worst-PSF bugs): Selects A-PHOT aperture
      fluxes over T-PHOT
    - Section 15.3.7 (Duplicate tile-edge sources): Filters spurious_flag = 0
      and deduplicates on object_id in post-processing
    - PHZ precision: Filters 90% credible interval width < 0.10 * (1 + z)
    """
    top_clause = "" if object_ids else f"TOP {limit}"
    id_filter = ""
    if object_ids:
        id_csv = ", ".join(str(int(oid)) for oid in object_ids)
        id_filter = f"AND mer.object_id IN ({id_csv})"

    return f"""
    SELECT {top_clause}
        mer.object_id,
        mer.ra,
        mer.dec,
        mer.vis_det,
        mer.spurious_flag,
        mer.flux_vis_1fwhm_aper,
        mer.fluxerr_vis_1fwhm_aper,
        mer.flux_y_1fwhm_aper,
        mer.flux_j_1fwhm_aper,
        mer.flux_h_1fwhm_aper,
        mer.kron_radius,
        spe.spe_z,
        spe.spe_z_prob,
        phz.phz_median,
        phz.phz_90_int1,
        phz.phz_90_int2
    FROM {mer_table} AS mer
    LEFT JOIN {spe_table} AS spe
        ON mer.object_id = spe.object_id
        AND spe.spe_rank = 0
    LEFT JOIN {phz_table} AS phz
        ON mer.object_id = phz.object_id
    WHERE
        mer.vis_det = 1
        AND mer.spurious_flag = 0
        AND mer.flux_vis_1fwhm_aper > 0
        {id_filter}
        AND (
            (spe.spe_z IS NOT NULL AND spe.spe_z_prob >= 0.95)
            OR (
                phz.phz_median IS NOT NULL
                AND (phz.phz_90_int2 - phz.phz_90_int1) / (1.0 + phz.phz_median) < 0.10
            )
        )
    """


def fetch_and_clean_dr1_tap(
    object_ids: list[int] | None = None,
    limit: int = 10000,
    batch_size: int = 1000,
) -> pd.DataFrame:
    """
    Executes batched Section 15.2/15.3 ADQL queries against the ESA Euclid Science Archive
    and enforces Section 15.3.7 deduplication and Section 15.2.1 blue-grism flags.
    """
    mer_table, spe_table, phz_table = resolve_dr1_table_names()
    frames = []

    if object_ids:
        unique_ids = list(dict.fromkeys(int(oid) for oid in object_ids))
        for start in range(0, len(unique_ids), batch_size):
            batch = unique_ids[start : start + batch_size]
            query = build_section15_filtered_adql(
                mer_table=mer_table,
                spe_table=spe_table,
                phz_table=phz_table,
                object_ids=batch,
            )
            job = Euclid.launch_job_async(query)
            frames.append(job.get_results().to_pandas())
    else:
        query = build_section15_filtered_adql(
            mer_table=mer_table,
            spe_table=spe_table,
            phz_table=phz_table,
            limit=limit,
        )
        job = Euclid.launch_job_async(query)
        frames.append(job.get_results().to_pandas())

    df = pd.concat(frames, ignore_index
