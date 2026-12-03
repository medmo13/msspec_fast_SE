"""Compare two scans written by run_example.py. Usage: python compare.py a.csv b.csv
Prints the largest difference divided by the peak of b (the agreement measure of the article) and the relative L2 difference of the
scans after each is divided by its maximum."""
import sys, csv, numpy as np
r = lambda p: np.array([[float(x) for x in row] for row in list(csv.reader(open(p)))[1:]])
a, b = r(sys.argv[1]), r(sys.argv[2]); assert np.allclose(a[:, 0], b[:, 0]), 'different theta grids'
print(f'max|a-b|/peak(b) = {np.abs(a[:,1]-b[:,1]).max()/np.abs(b[:,1]).max():.3e}')
pa, pb = a[:, 1]/a[:, 1].max(), b[:, 1]/b[:, 1].max(); print(f'relative L2 of peak-normalised scans = {np.linalg.norm(pa-pb)/np.linalg.norm(pb):.3e}')
