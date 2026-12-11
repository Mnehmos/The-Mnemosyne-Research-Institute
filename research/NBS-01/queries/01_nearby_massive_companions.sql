-- Q1 (pre-filter only): stars within 200 pc whose NSS mass table gives a companion
-- heavier than 3 Msun and heavier than the primary. A hit is NOT a black-hole claim.
SELECT m.source_id, g.ra, g.dec, g.parallax, g.parallax_error, 1000.0/g.parallax AS distance_pc,
       g.phot_g_mean_mag, g.bp_rp, g.ruwe, m.m1, m.m2, m.m2_lower, m.m2_upper, m.fluxratio,
       m.combination_method, m.flag
FROM gaiadr4.nss_masses AS m
JOIN gaiadr4.gaia_source AS g ON m.source_id = g.source_id
WHERE g.parallax > 5 AND g.parallax/g.parallax_error > 10
  AND m.m2_lower > 3 AND m.m2_lower > m.m1
ORDER BY g.parallax DESC
