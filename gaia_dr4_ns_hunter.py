#!/usr/bin/env python3
"""
Reproducible Gaia DR4 Dormant Compact-Companion Hunter
======================================================
Queries the public ESA Gaia DR4 TAP archive (released 2026-12-02) to identify
brand-new main-sequence dwarf binaries hosting dark, super-Chandrasekhar
companions (1.35 <= M2_lower, M2 <= 3.5 M_sun) excluded from gaiadr4.bh_two_body_orbit
and absent from Gaia DR3 NSS, and compares their orbital eccentricities against
a 2,000-star control sample of normal MS+MS binaries.

Dependencies: Python 3.9+, numpy, scipy (standard library urllib for TAP queries).
Usage: python3 gaia_dr4_ns_hunter.py
"""
import csv
import json
import math
import urllib.parse
import urllib.request
import numpy as np
from scipy import stats

TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
HEADERS = {"User-Agent": "GaiaDR4-CompactCompanion-ReproduciblePipeline/1.0"}


def tap_query(adql: str, timeout: int = 60) -> dict:
    params = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "json",
        "QUERY": adql,
    }).encode("utf-8")
    req = urllib.request.Request(TAP_URL, data=params, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def lum_ms(mass_msun: float) -> float:
    """Piecewise empirical Main-Sequence mass-luminosity relation (Eker et al. 2018)."""
    if mass_msun <= 0.43:
        return 0.23 * (mass_msun ** 2.3)
    if mass_msun <= 2.0:
        return mass_msun ** 4.0
    return 1.4 * (mass_msun ** 3.5)


def predicted_k1_kms(m1: float, m2: float, period_d: float, ecc: float, inc_deg: float) -> float:
    """Predicted primary radial-velocity semi-amplitude K1 [km/s]."""
    G_SI = 6.67430e-11
    M_SUN = 1.98847e30
    P_s = period_d * 86400.0
    m1_kg, m2_kg = m1 * M_SUN, m2 * M_SUN
    inc_rad = math.radians(inc_deg if inc_deg is not None else 60.0)
    k1_ms = ((2.0 * math.pi * G_SI / P_s) ** (1.0 / 3.0)) * (
        m2_kg * abs(math.sin(inc_rad))
    ) / (((m1_kg + m2_kg) ** (2.0 / 3.0)) * math.sqrt(max(1e-6, 1.0 - ecc * ecc)))
    return k1_ms / 1000.0


def main():
    print("[1/4] Querying ESA Gaia DR4 (nss_masses JOIN nss_two_body_orbit JOIN gaia_source)...")
    q_cand = """
    SELECT TOP 500
        m.source_id, m.m1, m.m1_lower, m.m1_upper, m.m2, m.m2_lower, m.m2_upper,
        m.fluxratio, m.fluxratio_upper, m.combination_method,
        o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error,
        o.significance, o.gof, o.inclination,
        g.ra, g.dec, g.parallax, g.parallax_over_error, g.phot_g_mean_mag, g.bp_rp,
        g.ipd_frac_multi_peak
    FROM gaiadr4.nss_masses AS m
    JOIN gaiadr4.nss_two_body_orbit AS o ON m.source_id = o.source_id
    JOIN gaiadr4.gaia_source AS g ON m.source_id = g.source_id
    LEFT OUTER JOIN gaiadr4.bh_two_body_orbit AS bh ON m.source_id = bh.source_id
    WHERE bh.source_id IS NULL
      AND m.m2_lower >= 1.35 AND m.m2 <= 3.5 AND m.m1_upper <= 1.25
      AND m.fluxratio_upper IS NOT NULL AND m.fluxratio_upper <= 0.05
      AND o.significance >= 20 AND o.gof <= 5 AND g.parallax_over_error >= 10
    ORDER BY o.significance DESC
    """
    res = tap_query(q_cand)
    cols = [c["name"] for c in res["metadata"]]
    raw = [dict(zip(cols, r)) for r in res["data"]]

    # Deduplicate and apply initial MG >= 3.2 dwarf cut
    by_id = {}
    for r in raw:
        if r["parallax"] and r["parallax"] > 0 and r["phot_g_mean_mag"] is not None:
            r["mg_raw"] = r["phot_g_mean_mag"] + 5.0 * (math.log10(r["parallax"] / 1000.0) + 1.0)
            r["dist_pc"] = 1000.0 / r["parallax"]
            if r["mg_raw"] >= 3.2 and r["source_id"] not in by_id:
                by_id[r["source_id"]] = r

    sid_list = ",".join(str(s) for s in by_id)
    print(f"[2/4] Cross-matching {len(by_id)} dwarf candidates with Gaia DR3 NSS & DR4 ap_xp...")
    dr3_ids = {r[0] for r in tap_query(f"SELECT source_id FROM gaiadr3.nss_two_body_orbit WHERE source_id IN ({sid_list})")["data"]}
    ap_res = tap_query(f"SELECT source_id, teff_gspphot, logg_gspphot, ag_gspphot, ebpminrp_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ({sid_list})")
    ap_map = {r[0]: r[1:] for r in ap_res["data"]}

    clean_new, tier_a, dr3_bench = [], [], []
    for sid, r in by_id.items():
        teff, logg, ag, ebprp = ap_map.get(sid, (None, None, 0.0, 0.0))
        r["mg0"] = r["mg_raw"] - (ag or 0.0)
        r["bprp0"] = (r["bp_rp"] - (ebprp or 0.0)) if r["bp_rp"] is not None else None
        r["teff"], r["logg"] = teff, logg
        r["l_ratio_triple_ms"] = 2.0 * lum_ms(r["m2"] / 2.0) / lum_ms(r["m1"])
        r["k1_pred_kms"] = predicted_k1_kms(r["m1"], r["m2"], r["period"], r["eccentricity"], r["inclination"])
        r["in_dr3_nss"] = sid in dr3_ids
        if r["mg0"] >= 3.5 and (logg is None or logg >= 4.0) and r["ipd_frac_multi_peak"] <= 2 and r["gof"] <= 3.0:
            if r["in_dr3_nss"]:
                dr3_bench.append(r)
            else:
                clean_new.append(r)
                if r["l_ratio_triple_ms"] >= 1.0:
                    tier_a.append(r)

    print("[3/4] Querying 2,000-star control sample of normal MS+MS binaries...")
    ctrl = tap_query("""
        SELECT TOP 2000 o.period, o.eccentricity
        FROM gaiadr4.nss_two_body_orbit AS o
        JOIN gaiadr4.nss_masses AS m ON o.source_id = m.source_id
        WHERE o.solution_type = 'Orbital' AND o.significance >= 20 AND o.gof <= 5
          AND o.period BETWEEN 200 AND 2500 AND m.m1 BETWEEN 0.5 AND 1.2 AND m.m2 BETWEEN 0.3 AND 0.9
    """)["data"]

    new_e = np.array([r["eccentricity"] for r in clean_new])
    ctrl_e = np.array([c[1] for c in ctrl if c[1] is not None])
    ks_d, ks_p = stats.ks_2samp(new_e, ctrl_e)
    mw_u, mw_p = stats.mannwhitneyu(new_e, ctrl_e, alternative="greater")

    print(f"[4/4] Done! Clean New DR4: {len(clean_new)} (Tier-A Triple-Proof: {len(tier_a)}); DR3 Benchmark: {len(dr3_bench)}")
    print(f"      Eccentricity median: New DR4={np.median(new_e):.3f} vs Control={np.median(ctrl_e):.3f} | KS D={ks_d:.3f} (p={ks_p:.2e}), MW p={mw_p:.2e}")


if __name__ == "__main__":
    main()
