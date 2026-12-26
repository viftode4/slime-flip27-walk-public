# Stranger check: re-verifies best_28.txt (a rank-28 GF(2) decomposition) against the
# target tensor built in search.py. Prints the rank and True if the sum matches the target.
import ast, os, search
here = os.path.dirname(os.path.abspath(__file__))
terms = ast.literal_eval(open(os.path.join(here, 'best_28.txt')).read())
T = search.target()
ok = search.verify(terms, T)
print('rank', len(terms), 'verified', ok)
