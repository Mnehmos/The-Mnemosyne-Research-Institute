import json
from pathlib import Path
rows=json.loads(Path("audit.json").read_text())
table=['| Run | Past start $T$ | Initial edge $R$ | Jordan trapping delay | Einstein trapping delay | Safety-stop delay |',
       '|:---|---:|---:|---:|---:|---:|']
def fmt(x,n=6):return 'not reached' if x is None else f'{x:.{n}f}'
for z in rows:
    table.append(f"| {z['tag']} | {z['T']:g} | {z['initR']:.4f} | {fmt(z['delta'])} | {fmt(z['EF_delta'])} | {fmt(z['stop_delta'])} |")
r={z['tag']:z for z in rows}
assert {'b0','b1','b2','b4','b8','bz2','bg4','q4','q8'} <= r.keys()
allscale=max(abs(z['baryon']-.15) for z in rows)
dz=abs(r['bz2']['delta']-r['b2']['delta'])
basic=f"""The surface clock removes arbitrary translations of the starting time. The empty-scalar control at $T=2$ moves the trap delay by {dz:.6f} in magnitude but does not reverse shrinkage. Matching the baryon mass of .15 has quadrature discrepancies at most {allscale:.2e}. The Einstein-frame exterior mass at initialization is a separate output; it is not forced to equal .15. The exact GR control has maximum radius/velocity error {r['bg4']['GR_max_exact']:.2e} on the reported run."""
checks=[]
for t in [4,8]:
    u,v=r[f'b{t}'],r[f'q{t}']
    checks.append(f"At $T={t}$ the common-floor stop delay changes by {abs(u['stop_delta']-v['stop_delta']):.2e} with refinement, with refined terminal Hamiltonian residual {v['H_stop']:.2e} outside the innermost diagnostic cutoff and maximum tracked affine budget mismatch {v['optical_error']:.2e}.")
for t in [4,8,16]:
    key='q16' if t==16 else f'qdeep{t}'
    if key not in r:continue
    w=r[key]; n=w.get('near_stop')
    if not n:continue
    text=f"The smaller-floor $T={t}$ run ends at delay {w['stop_delta']:.6f}. The thinnest sampled shell has physical radius {n['R']:.5f}, encloses baryon mass {n['Mb']:.5f}, and has $D_E={n['D_E']:.3g}$. "
    if w['delta'] is None:text+=f"No Jordan trap was seen by this stop. The smallest sampled outgoing slope was {n['min_outgoing']:.4f} on the terminal slice. "
    else:text+=f"A Jordan trap was reached at {w['delta']:.6f}, at physical radius {w['R']:.5f}; Hamiltonian residual at the event was {w['H_trap']:.2e}. "
    text+=f"Terminal Hamiltonian residual was {w['H_stop']:.2e}."
    if t==16:text+=" This is an exploratory single-resolution check, not a convergence result."
    checks.append(text)
if 'qdeep4fine' in r:
    u,v=r['qdeep4'],r['qdeep4fine']
    checks.append(f"Refining the smaller-floor $T=4$ run changes the Jordan trapping delay by {abs(u['delta']-v['delta']):.2e}; the fine Hamiltonian residual at the trap is {v['H_trap']:.2e}.")
last="""No run has a sampled anti-trapped sphere. A shrinking radial metric and rising local density in the older-start families warn that a pressureless model may be reaching its useful limit. A numerical cutoff before trapping is not an escape or proof of a caustic; a claim of either fate would need controlled evolution past those slices or an independent characteristic argument."""
body=Path("body.md").read_text()
Path("README.md").write_text(body.replace("<!-- TABLE -->","\n".join(table)+"\n\n"+basic+"\n\n"+"\n\n".join(checks)+"\n\n"+last))
