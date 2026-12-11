-- Control: the official Gaia DR4 black-hole candidate table (positives and refuted negatives).
-- Run: scripts/gaia_tap.sh data/<date>/control_bh_two_body_orbit.csv "$(cat queries/00_control_bh_catalog.sql)"
SELECT gaia_black_hole_name, confidence_level, refute_reason, source_id, parallax, parallax_error,
       period, eccentricity, m1, m2, m2_lower, m2_upper, phot_g_mean_mag, solution_type, notes
FROM gaiadr4.bh_two_body_orbit
ORDER BY parallax DESC
