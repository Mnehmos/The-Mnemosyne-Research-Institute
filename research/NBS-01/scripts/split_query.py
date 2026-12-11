# usage: python3 split_query.py out.csv NCHUNK "SELECT ... WHERE <cond> AND {RANGE}"
# Splits by source_id (HEALPix-ordered) ranges; a chunk that hits the 60 s anonymous limit is halved recursively.
import sys, subprocess
out, n, tmpl = sys.argv[1], int(sys.argv[2]), sys.argv[3]
START = int(sys.argv[4]) if len(sys.argv) > 4 else 0   # resume: skip ranges ending before START
MAX = 6917528997577384320
hdr = [None]; rows = [0]; f = open(out, 'w')
def run(a, b, depth=0):
    q = tmpl.replace('{RANGE}', f'source_id BETWEEN {a} AND {b}')
    r = subprocess.run(['./tap_async.sh', 'chunk.csv', q], capture_output=True, text=True)
    if r.returncode != 0:
        if ('Maximum execution time' in r.stdout or 'ABORTED' in r.stdout) and depth < 14 and b - a > 1:
            m = (a + b) // 2; run(a, m, depth+1); run(m+1, b, depth+1); return
        r = subprocess.run(['./tap_async.sh', 'chunk.csv', q], capture_output=True, text=True)
        if r.returncode != 0: sys.exit(f'range {a}-{b} failed: {r.stdout[-300:]}')
    L = open('chunk.csv').read().splitlines()
    if hdr[0] is None: hdr[0] = L[0]; f.write(L[0]+'\n')
    f.write(''.join(l+'\n' for l in L[1:])); rows[0] += len(L)-1; f.flush()
step = MAX // n + 1
for k in range(n):
    a, b = k*step, min((k+1)*step-1, MAX)
    if b < START: continue
    run(max(a, START), b)
print(out, 'rows', rows[0])
