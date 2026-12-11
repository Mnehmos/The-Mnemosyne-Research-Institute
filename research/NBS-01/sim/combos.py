"""Channel combinations for companion-hosting BHs (conditional on a companion): union (OR) raises
completeness; coincidence (AND) is what suppresses channel-specific false positives."""
import numpy as np, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import pop_sim as ps
ea, eo = ps.eff_table(sys.argv[1])
print("| R (pc) | astrom | RVS | HGCA | astrom OR RVS OR HGCA | astrom AND RVS | astrom AND HGCA | >=2 channels |")
print("|---|---|---|---|---|---|---|---|")
for R in [10, 15, 25, 50, 100, 200]:
    pop = ps.draw(R, 60000, "fiducial"); B = ps.channel_binary(pop, ea, eo)
    a = B['e_any']; r = B['e_rv']; h = B['e_pma']
    n2 = a*r + a*h + r*h - 2*a*r*h          # P(at least two), independent given the system
    print(f"| {R} | {a.mean():.3f} | {r.mean():.3f} | {h.mean():.3f} | {(1-(1-a)*(1-r)*(1-h)).mean():.3f} | {(a*r).mean():.3f} | {(a*h).mean():.3f} | {n2.mean():.3f} |")
