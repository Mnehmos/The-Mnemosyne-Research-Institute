SELECT p.source_id, p.source_id_secondary, p.parallax, p.parallax_error, p.separation, p.separation_au,
 p.total_mass_from_separation_au, p.fractional_mass_from_acceleration, p.curvature_relative_motion_significance,
 p.radius_vector_acceleration_angle, p.accelerations_angle, p.astrometric_jitter, p.gof_without_astrometric_jitter,
 p.acceleration_ra_primary, p.acceleration_dec_primary, p.acceleration_ra_primary_error, p.acceleration_dec_primary_error,
 p.acceleration_ra_diff, p.acceleration_dec_diff, p.acceleration_ra_diff_error, p.acceleration_dec_diff_error,
 g1.phot_g_mean_mag AS g1, g2.phot_g_mean_mag AS g2, g1.ruwe AS ruwe1, g2.ruwe AS ruwe2, g2.ipd_frac_multi_peak AS ipd2
FROM gaiadr4.nss_resolved_pair AS p
JOIN gaiadr4.gaia_source AS g1 ON g1.source_id = p.source_id
JOIN gaiadr4.gaia_source AS g2 ON g2.source_id = p.source_id_secondary
WHERE p.solution_type = 'ResolvedPairAcceleration' AND p.parallax > 10 AND p.curvature_relative_motion_significance > 10
