-- Follow-up of the Q1 hits (2026-12-11). Substitute the source_id lists from Q1.
-- (a) SB1 orbits behind SB1_M1 masses
SELECT o.source_id, o.solution_type, o.period, o.eccentricity, o.semi_amplitude_primary, o.semi_amplitude_primary_error,
       o.mass_function, o.significance, o.gof, o.flags, o.rv_n_good_obs_primary, o.bootstrap_probability,
       o.n_significant_periods, o.highest_peaks_ratio, g.phot_g_mean_mag, g.grvs_mag, g.rv_expected_sig_to_noise,
       g.rvs_spec_sig_to_noise, g.radial_velocity_error, g.rv_nb_transits, g.vbroad, g.teff, g.logg
FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON o.source_id=g.source_id
WHERE o.source_id IN (/* SB1_M1 ids */);
-- (b) resolved pairs behind PAIR_M1 masses
SELECT p.source_id, p.source_id_secondary, p.solution_type, p.separation, p.separation_au, p.total_mass_from_separation_au,
       p.fractional_mass_from_acceleration, p.primary_inv_companion_mass_low_lim, p.secondary_inv_companion_mass_low_lim,
       p.curvature_relative_motion_significance, p.physical_flags, p.gof_with_astrometric_jitter,
       s.phot_g_mean_mag AS g2, s.bp_rp AS bp_rp2, s.parallax AS plx2
FROM gaiadr4.nss_resolved_pair AS p LEFT JOIN gaiadr4.gaia_source AS s ON s.source_id=p.source_id_secondary
WHERE p.source_id IN (/* PAIR_M1 ids */);
-- (c) history of 484349582303865088: DR3 astrometry, then the DR3 and DR4 inner orbits
SELECT source_id, phot_g_mean_mag, bp_rp, parallax, parallax_error, ruwe, non_single_star FROM gaiadr3.gaia_source WHERE source_id=484349582303865088;
SELECT source_id, nss_solution_type, period, eccentricity, semi_amplitude_primary, semi_amplitude_secondary, significance, goodness_of_fit FROM gaiadr3.nss_two_body_orbit WHERE source_id=484349582303865088;
SELECT source_id, solution_type, period, eccentricity, semi_amplitude_primary, semi_amplitude_secondary, significance, gof FROM gaiadr4.nss_two_body_orbit WHERE source_id=484349582303865088;
