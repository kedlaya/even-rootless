"""
Separate unresolved genera according to whether or not they admit an overlattice.

Expects as input a CSV with columns: rank, discriminant, matrix. Normally this should be produced by
verify_certificates.sage.

Outputs another CSV with columns: rank, determinant, matrix
Outputs another CSV with columns: rank, determinant, matrix
"""
import csv
import sys
from pathlib import Path
from sage.quadratic_forms.genera.genus import genera
import itertools
from collections import defaultdict

def matrix_from_upper_triangular(matrix_upper):
    n = len(matrix_upper)
    if not is_square(8*n+1):
        print(matrix_upper)
        raise ValueError('input has wrong length')
    d = ZZ(sqrt(8*n + 1) - 1) // 2
    m = Matrix(QQ, d, d)
    c = 0
    for i in range(d):
        for j in range(i, d):
            m[i, j] = matrix_upper[c]
            m[j, i] = matrix_upper[c]
            c += 1
    return(m)

def cogenus(m):
   """
   Given the Gram matrix of a definite lattice, return the genus of the complement under a Niemeier embedding.
   """
   n = m.nrows()
   disc = IntegralLattice(-m).genus().discriminant_form()
   return disc.genus([24-n, 0])

def list_to_count_list(l):
   count = defaultdict(int)
   for i in sorted(l):
       count[i] += 1
   return dict(count)

def flatten_matrix(K):
    n = K.nrows()
    return [K[i,j] for i in range(n) for j in range(i,n)]

def main(filename='data/cert_failures.csv', out1='data/overlattices-coroot.csv', out2='data/overlattices-noncoroot.csv',  out3='data/nonoverlattices.csv'):
    # Read genera.
    with open(filename, newline='') as f:
        genera = []
        for row in csv.DictReader(f):
            rank = ZZ(row['rank'])
            determinant = QQ(row['determinant'])
            gram_matrix = matrix_from_upper_triangular(sage_eval(row['matrix']))
            genera.append((rank,determinant,gram_matrix))
    print("Genera loaded")
    overlattices = []
    nonoverlattices = []
    for (rank, det, g) in genera:
        lat = IntegralLattice(g)
        lat1 = lat.maximal_overlattice()
        lat2 = cogenus(lat1.gram_matrix())
        if lat1 == lat:
            nonoverlattices.append((rank, det, g, lat2))
        else:
            quo = lat1.quotient(lat)
            overlattices.append((rank, det, g, lat2, quo.invariants()))
    print("Genera without overlattices: ", list_to_count_list([(rank, det) for (rank, det, _, _) in nonoverlattices]))
    with open(out3, "w", newline='') as f:
        w = csv.writer(f)
        w.writerow(["rank","determinant","comatrix", "matrix"])
        for (rank, det, g, cog) in nonoverlattices:
            w.writerow([rank, det, flatten_matrix(cog.representative()), flatten_matrix(g)])
        f.flush()

    # For each overlattice, identify a root lattice contained in some element of the cogenus.
    root_complements = []
    root_failures = []
    root_lattice_types = [("A1",), ("A2",), ("A3",), ("A1", "A1", "A1"), ("A4",), ("D4",), ("A3", "A1"),
        ("A5",), ("D5",), ("D4", "A1"), ("A2", "A1", "A1", "A1"), ("A6",), ("D6",), ("E6",), ("D4", "A2"),   
        ("A7",), ("D7",), ("E7",), ("A2", "A2", "A1", "A1", "A1"), ("A8",), ("D8",), ("E8",), ("E8", "A1"), 
        ("E7", "A2"), ("D5", "A2", "A2"), ("E8", "A2"), ("E6", "A4"), ("E6", "D5"), ("E6", "E6"),
        ("E8", "A3", "A2"), ("E8", "A5"), ("E8", "A4", "A2"), ("E8", "D4", "A2"), ("E8", "E6"),
        ("E8", "E7"), ("E8", "E8")]
    root_lattices = dict([(s, IntegralLattice(s).genus()) for s in root_lattice_types])
    for (rank, det, g, cog, quo) in overlattices:
        s = [s for s, h in root_lattices.items() if h == cog]
        if s:
            root_complements.append((rank, det, g, cog, quo, s[0]))
        else:
            root_failures.append((rank, det, g, cog, quo))
    # Write to file all cases where the cogenus contains a root lattice.
    with open(out1, "w", newline='') as f:
        w = csv.writer(f)
        w.writerow(["rank","determinant","invariants","roots","comatrix"])
        for (rank, det, _, cog, quo, s) in root_complements:
            w.writerow([rank, det, quo, s, flatten_matrix(cog.representative())])
        f.flush()
    # Write to file all cases where the cogenus does not contain a root lattice.
    with open(out2, "w", newline='') as f:
        w = csv.writer(f)
        w.writerow(["rank","determinant","invariants","comatrix","overmatrix"])
        for (rank, det, g, cog, quo) in root_failures:
            lat = IntegralLattice(g)
            lat1 = lat.maximal_overlattice()
            w.writerow([rank, det, quo, flatten_matrix(cog.representative()), flatten_matrix(lat1.gram_matrix())])
        f.flush()

if __name__ == '__main__':
    main(*sys.argv[1:])
