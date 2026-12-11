"""
Verifier for certificates for nonexistence of Niemeier embeddings with rootless
orthogonal complement.

Expects as input one or more CSVs with columns: corank, determinant, matrix, status

Outputs another CSV with columns: rank, determinant, matrix
"""

import csv, itertools, re, sys
from pathlib import Path
from sage.quadratic_forms.genera.genus import genera
from collections import defaultdict

E8_EDGES = [(5,1), (1,2), (2,3), (2,4), (4,6), (6,7), (7,8)]
RANK_MINIMUM = 0 # Set to 0 for full functionality

@cached_function
def fixed_T(n):
    m = 0
    edges = []
    for m in range(0, n, 8):
        edges += [(a+m, b+m) for (a, b) in E8_EDGES if a+m <= n and b+m <= n]
    T = 2 * identity_matrix(ZZ, n)
    for a, b in edges:
        T[a-1, b-1] = -1
        T[b-1, a-1] = -1
    return T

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
    
def roots_of_gram(gram_matrix):
    Q = QuadraticForm(gram_matrix)
    vecs = Q.short_primitive_vector_list_up_to_length(2, True)
    if not vecs:
        return []
    return list(vecs[1])

def verify_certificate(gram_matrix, roots, T=None):
    # Check symmetry.
    if not gram_matrix.is_symmetric():
        return False

    # Check positive definiteness.
    if not gram_matrix.is_positive_definite():
        return False

    # If T is provided, check that it is symmetric positive definite with even diagonal entries.
    d = gram_matrix.dimensions()[0]
    if T is None:
        T = fixed_T(d)
    else:
        if any(T[i, i] % 2 for i in range(d)) or not T.is_symmetric() or not T.is_positive_definite():
            return False

    # Check trace of matrix times T.
    tr = (T * gram_matrix).trace()
    if tr > 24:
        return False

    # If trace is 24, check that there is a good root.
    if tr == 24:
        for r in roots:
            v = gram_matrix * r
            e = (v.row() * T * v.column())[0,0]
            if e > 2:
                break
        else:
            return False

    return True

def verify_certificate_relaxed(gram_matrix, roots, T):
    # Check symmetry.
    if not gram_matrix.is_symmetric():
        return False

    # Check positive definiteness.
    if not gram_matrix.is_positive_definite():
        return False
        
    # Check T.
    d = gram_matrix.dimensions()[0]
    Mi = gram_matrix.inverse()
    D = gram_matrix.det()
    V = matrix(ZZ, pari(matrix(ZZ, D * Mi)).qfminim(2 * D)[2]) # enforce y^T (D M^-1) y <= 2D
    for col in V.columns():
        y = vector(ZZ, col) 
        nrm = y * Mi * y
        if nrm == 0 or nrm > 2: 
            continue
        if y * gram_matrix * y < 2:
            return False

    # Check trace of matrix times T.
    tr = (T * gram_matrix).trace()
    if tr > 24:
        return False

    # If trace is 24, check that there is a good root.
    if tr == 24:
        for r in roots:
            v = gram_matrix * r
            e = (v.row() * T * v.column())[0,0]
            if e > 2:
                break
        else:
            return False

    return True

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
                    gram_matrix = matrix_from_upper_triangular(sage_eval(row['matrix']))
                    status = row['status']
                    t = (corank, determinant)
                    if status != '' and status != 'fail':
                        status = matrix_from_upper_triangular(sage_eval(status))
                    certificates[t].append((gram_matrix, status))
            print(f"Certificates loaded from {file.name}")

    # Tabulate genera that need to be checked.
    det_ranges = {8: (256, 256, 512), 9: (512, 512, 768), 
            10: (370, 768, 972), 11: (400, 972, 1024), 
            12: (410, 729, 1024), 13: (406, 972, 1024), 14: (370, 768, 972), 15: (318, 512, 768), 
            16: (256, 256, 512), 17: (194, 256, 384), 18: (135, 192, 243), 19: (86, 128, 160),
            20: (50, 64, 80), 21: (26, 32, 36), 22: (12, 12, 15), 23: (4, 4, 6)}
    det_ranges = {rank: det_ranges[rank] for rank in det_ranges if rank >= RANK_MINIMUM}
    genera_queue = {(rank, det): genera([rank, 0], det, even=True) for rank in det_ranges for det in range(det_ranges[rank][0], det_ranges[rank][2])}
    print("Genera tabulated")

    # Match genera to certificates.
    genera_certs = {}
    for (rank, det) in genera_queue:
        if not genera_queue[(rank, det)]: # Skip disallowed values
            continue
        genera_certs[(rank, det)] = []
        corank = 24 - rank
        if (corank, det) in certificates:
            for (gram_matrix, status) in certificates[(corank, det)]:
                g = cogenus(gram_matrix)
                try: 
                    genera_queue[(rank, det)].remove(g)
                    genera_certs[(rank, det)].append((g, gram_matrix, status))
                except ValueError:
                    if any (g1 == g for (g1, _, _) in genera_certs[(rank, det)]):
                        raise RuntimeError(f"Duplicated genus for rank {rank} determinant {det}")
                    print(f"Unmatched certificate rank {rank} determinant {det}")
        if len(genera_queue[(rank, det)]) > 0:
            print(f"Unmatched genera rank {rank} determinant {det}")
            for g in genera_queue[(rank, det)]:
                genera_certs[(rank, det)].append((g, None, None))
    del genera_queue
    print("Genera matched to certificates")

    # Check individual certificates.
    certificates_need_relaxed1 = []
    certificates_need_relaxed2 = []
    rootless = []
    failures = []
    for (rank, det), l in genera_certs.items():
        for (g, gram_matrix, status) in l:
            if gram_matrix is None:
                failures.append((rank, det, g))
                continue
            roots = roots_of_gram(gram_matrix)
            if not roots:
                rootless.append((rank, det, g))
                print(f"Rootless lattice found for rank {rank} determinant {det}")
            elif status == '':
                if not verify_certificate(gram_matrix, roots):
                      raise RuntimeError(f"Failed to verify certificate for rank {rank} determinant {det}")
            elif status == 'fail':
                failures.append((rank, det, g))
            else:
                if all(status[i,j] in ZZ for i in range(24-rank) for j in range(24-rank)) and status.is_positive_definite():
                    if verify_certificate(gram_matrix, roots, status):
                        certificates_need_relaxed1.append((rank, det, g))
                    else:
                        s = f"Failed to verify certificate for rank {rank} determinant {det}"
                        raise RuntimeError(s)
                else:
                    if verify_certificate_relaxed(gram_matrix, roots, status):
                        certificates_need_relaxed2.append((rank, det, gram_matrix))
                    else:
                        s = f"Failed to verify certificate for rank {rank} determinant {det}"
                        raise RuntimeError(s)
    print("Certificates verified")
    print("First relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det, _) in certificates_need_relaxed1 if 24-rank < 8))))
    print("Second relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det, _) in certificates_need_relaxed2 if 24-rank < 8))))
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
        w.writerow(["rank","determinant","matrix"])
        for (rank, det, g) in rootless + failures:
            w.writerow([rank, det, flatten_matrix(g.representative())])
        f.flush()

if __name__ == '__main__':
    main()
