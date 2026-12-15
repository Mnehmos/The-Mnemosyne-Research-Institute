from pathlib import Path
import json
C=json.load(open('coherent_results.json'))
p=Path('README.md')
text=p.read_text()
head='### Full finite-mode stress'
if head in text:text=text.split(head)[0]
m=[x['energy_refined'] for x in C]
def mx(key):return max(o[key] for o in m)
R=json.load(open('resonance_results.json'))
lines=[head,'','The first-order ODE was also solved with both finite-boundary incoming channels, using conserved-current seeds and Wronskian matching. The full signed stress matrix is independent of the proof comparator. Its spectral window extends to \(1.9k\); the spatial gate is the same for all \(k\). The following are minimum eigenvalues in that finite quadrature, not a route to a sharp continuum constant.','','| Angular \(k\) | Below-barrier width \(D\) | Outgoing minimum / energy norm | Ingoing minimum / energy norm |','|---:|---:|---:|---:|']
for a in m:
 d={v['sign']:v for v in a['rays']}
 lines.append(f"| {a['k']} | {a['D']:.3f} | {d[1]['min']:+.4e} | {d[-1]['min']:+.4e} |")
lines.extend(['',f"The ODE physical flux error was at most {mx('flux_error'):.2e} and Wronskian drift at most {mx('wronskian_relative_drift'):.2e}. At fixed energy sampling, the time-grid and outgoing-boundary changes in the minimum were at most {max(x['time_diff'] for x in C):.2e} and {max(x['boundary_diff'] for x in C):.2e}, respectively. The separate energy mesh change was at most {max(x['energy_diff'] for x in C):.2e}; it tests this sampled matrix only. At \(k=256\) the energy-mesh change is comparable to the reported minimum, so even its sign is not certified. A rejected implementation with a colliding variable name is retained.",'',f"The out-of-scope crossing was checked at five sizes from \(k=2^{{16}}\) to \(2^{{40}}\) by bisection in the independently coded six-boost symbol. The largest relative shift of its detuning from the leading formula was {max(abs(r['relative_corrected_shift']) for r in R):.2e}. This confirms the numerical sign bracket; the persistence argument above is analytical.",''])
p.write_text(text.rstrip()+'\n\n'+'\n'.join(lines)+'\n')
