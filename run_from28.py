# Walk the flip graph from the verified rank-28 scheme in best_28.txt (plateau moves; any verified rank < 28 is a drop).
# Usage: python3 -I run_from28.py SEED FLIPS   (run from this folder; prints best and writes drop27_SEED.txt if < 28)
import ast, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import search

seed = int(sys.argv[1]); flips = int(sys.argv[2])
start = [tuple(t) for t in ast.literal_eval(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'best_28.txt')).read())]
T = search.target()
assert search.verify(start, T), 'start scheme does not verify'
print('start rank', len(start), 'verified', True, flush=True)
t0 = time.time()
best, bt = search.walk(T, seed, flips, start=start)
ok = search.verify(bt, T)
print('seed', seed, 'best rank', best, 'verified', ok, 'secs', round(time.time() - t0, 1), flush=True)
if best < 28 and ok:
    open('drop%d_seed%d.txt' % (best, seed), 'w').write(repr(bt))
