# Stranger check: re-verifies best_28.txt (a rank-28 GF(2) decomposition) against the
# target tensor built in search.py (same folder). Prints the rank and True if the sum matches.
# Run from any directory:  python3 -I /path/to/verify_28.py
import ast, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import search
terms = ast.literal_eval(open(os.path.join(here, 'best_28.txt')).read())
T = search.target()
ok = search.verify(terms, T)
print('rank', len(terms), 'verified', ok)
