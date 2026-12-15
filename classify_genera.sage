"""
Classify genera for which we do not have a certificate for the nonexistence of a
rootless class.

Expects as input one or more CSVs with columns: corank, determinant, matrix, status

Outputs another CSV with columns: rank, determinant, matrix
"""

import csv, re
from pathlib import Path
from sage.quadratic_forms.genera.genus import genera
from collections import defaultdict

RANK_MINIMUM = 0 # Set to 0 for full functionality

def matrix_from_upper_triangular(matrix_upper):
    n = len(matrix_upper)
    if not is_square(8*n+1):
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
    
def roots_of_gram(gram_matrix):
    Q = QuadraticForm(gram_matrix)
    vecs = Q.short_primitive_vector_list_up_to_length(2, True)
    if not vecs:
        return []
    return list(vecs[1])

def flatten_matrix(K):
    n = K.nrows()
    return [K[i,j] for i in range(n) for j in range(i,n)]

def list_to_count_list(l):
   count = defaultdict(int)
   for i in sorted(l):
       count[i] += 1
   return dict(count)

def cogenus(m):
   """
   Given the Gram matrix of a definite lattice, return the genus of the complement under a Niemeier embedding.
   """
   n = m.nrows()
   disc = IntegralLattice(-m).genus().discriminant_form()
   return disc.genus([24-n, 0])

def main(out='data/cert_failures.csv'):
    # Read certificates.
    certificates = defaultdict(list)
    for file in Path('data/').iterdir():
        if file.is_file() and re.match("certificates-(.*).csv", file.name):
            with open(file, newline="") as f:
                for row in csv.DictReader(f):
                    corank = ZZ(row['corank'])
                    determinant = QQ(row['determinant'])
                    gram_matrix = matrix_from_upper_triangular(eval(row['matrix']))
                    status = row['status']
                    t = (corank, determinant)
                    certificates[t].append((gram_matrix, status))
            print(f"Certificates loaded from {file.name}")

    det_ranges = {8: (256, 256, 512), 9: (512, 512, 768), 
            10: (370, 768, 960), 11: (400, 972, 1024), 
            12: (410, 729, 1024), 13: (406, 972, 1024), 14: (370, 768, 960), 15: (318, 512, 768), 
            16: (256, 256, 512), 17: (194, 256, 384), 18: (135, 192, 243), 19: (86, 128, 160),
            20: (50, 64, 80), 21: (26, 32, 36), 22: (12, 12, 15), 23: (4, 4, 6)}

    # Match genera to certificates.
    rootless = []
    failures = []
    for rank in det_ranges:
        if rank < RANK_MINIMUM:
            continue
        print(f"Checking genera for rank {rank}")
        for det in range(det_ranges[rank][0], det_ranges[rank][2]):
            gens = genera([rank, 0], det, even=True)
            if not gens: # Skip disallowed values
                continue
            genera_symbols = set()
            corank = 24 - rank
            queue = set(str(g.local_symbols()) for g in gens)
            assert len(queue) == len(gens) # Local symbols uniquely determine genera
            if (corank, det) in certificates:
                for (gram_matrix, status) in certificates[(corank, det)]:
                    g = cogenus(gram_matrix)
                    symb = str(g.local_symbols())
                    try: 
                        queue.remove(symb)
                        genera_symbols.add(symb)
                        if not roots_of_gram(gram_matrix):
                            rootless.append((rank, det, g))
                            print(f"Rootless lattice found for rank {rank} determinant {det}")
                        elif status == 'fail':
                            failures.append((rank, det, g))
                    except ValueError:
                        if symb in genera_symbols:
                            raise RuntimeError(f"Duplicated genus for rank {rank} determinant {det}")
                        print(f"Unmatched certificate rank {rank} determinant {det}")
            if queue:
                print(f"Unmatched genera rank {rank} determinant {det}")
                for g in gens:
                    if str(g.local_symbols()) in queue:
                        failures.append((rank, det, g))
    print("Genera matched to certificates")

    # Sort out the genera containing rootless lattices. Check that:
    # -- every rootless lattice has the extremal determinant;
    # -- there is exactly one per rank.
    l = [(rank, det) for (rank, det, _) in rootless if det != det_ranges[rank][1]]
    if l:
        print("Unexpected rootless cases: ", l)
    for rank in det_ranges:
        c = sum(1 for (r, _, _) in rootless if r == rank) 
        if c > 1:
            print(f"Multiple rootless lattices in rank {rank}")
        elif c == 0:
            print(f"Missing a rootless lattice in rank {rank}")

    with open(out, "w", newline='') as f:
        w = csv.writer(f)
        w.writerow(["rank", "determinant","matrix"])
        for (rank, det, g) in rootless + failures:
            w.writerow([rank, det, flatten_matrix(g.representative())])
        f.flush()

if __name__ == '__main__':
    main()
