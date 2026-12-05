"""
Verifier for certificates for nonexistence of Niemeier embeddings with rootless
orthogonal complement.

Expects as input a CSV with columns: rank, discriminant, matrix, status
"""

import csv
import sys
from pathlib import Path
from sage.quadratic_forms.genera.genus import genera
import itertools
from collections import defaultdict

E8_EDGES = [(5,1), (1,2), (2,3), (2,4), (4,6), (6,7), (7,8)]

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

def main(filename):
    # Read certificates.
    with open(filename, newline='') as f:
        certificates = defaultdict(list)
        for row in csv.DictReader(f):
            corank = ZZ(row['corank'])
            determinant = QQ(row['determinant'])
            gram_matrix = matrix_from_upper_triangular(sage_eval(row['matrix']))
            status = row['status']
            t = (corank, determinant)
            if status != '' and status != 'fail':
                status = matrix_from_upper_triangular(sage_eval(status))
            certificates[t].append((gram_matrix, status))
    print("Certificates loaded")

    # Tabulate genera that need to be checked.
    det_ranges = {12: (410, 729, 1024), 13: (406, 972, 1024), 14: (370, 768, 972), 15: (318, 512, 768), 
           16: (256, 256, 512), 17: (194, 256, 384), 18: (135, 192, 243), 19: (86, 128, 160),
           20: (50, 64, 80), 21: (26, 32, 36), 22: (12, 12, 15), 23: (4, 4, 6)}
    det_ranges = {rank: det_ranges[rank] for rank in det_ranges if rank >= 17}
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
                disc = IntegralLattice(-gram_matrix).genus().discriminant_form()
                g = disc.genus([rank, 0])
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
                    print(gram_matrix)
                    if verify_certificate_relaxed(gram_matrix, roots, status):
                        certificates_need_relaxed2.append((rank, det, gram_matrix))
                    else:
                        s = f"Failed to verify certificate for rank {rank} determinant {det}"
                        raise RuntimeError(s)
    print("Certificates verified")
    print("First relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det, _) in certificates_need_relaxed1 if 24-rank < 8))))
    print("Second relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det, _) in certificates_need_relaxed2 if 24-rank < 8))))
    print("Failures", list_to_count_list([(rank, det) for (rank, det, _) in failures]))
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
    # Triage the remaining failures.
    failures_cyc = defaultdict(list)
    failures_misc = []
    for (rank, det, g) in failures:
        lat = IntegralLattice(g.representative())
        lat1 = lat.maximal_overlattice()
        m = sqrt(det // lat1.gram_matrix().det())
        for n in range(6, 1, -1):
            if m % n == 0:
                failures_cyc[n].append((rank, det, g))
                break
        else:
            failures_misc.append((rank, det, g))
    for (rank, det, g) in failures_cyc[6]:
        # Index 6 overlattice has at most 36*rank roots.
        if (rank == 15 and det < 36*20) or (rank == 19 and det < 36*6):
            continue
        raise RuntimeError("Untrapped failure (cyclic sublattice of index 6)")
    for (rank, det, g) in failures_cyc[5]:
        # Index 5 overlattice has at most 25*rank roots.
        if rank == 16 and det < 25*23:
            continue
        raise RuntimeError("Untrapped failure (cyclic sublattice of index 5)")
    for (rank, det, g) in failures_cyc[3]:
        # Index 3 overlattice has at most 9*rank roots.
        if rank == 19 and det < 9*14:
            continue
        # Special handling for an overlattice of rank 18, det 24.
        if rank == 18 and det == 9*24:
            continue
        raise RuntimeError("Untrapped failure (cyclic sublattice of index 3)")
    failures_cyc_updated = defaultdict(list)
    for i in [2, 4]:
        for (rank, det, g) in failures_cyc[i]:
            lat = IntegralLattice(g.representative())
            lat1 = lat.maximal_overlattice()
            m = sqrt(det // lat1.gram_matrix().det())
            m0 = m // (2 ^ m.valuation(2))
            for b in lat1.basis():
                b *= m0
                if b not in lat:
                    while 2 * b not in lat:
                        b *= 2
                    assert b not in lat
                    lat2 = lat.overlattice([b])
                    break            
            disc2 = lat2.discriminant_group(2)
            # Index 2 overlattice has at most 20 roots if rank + l_2 <= 19.
            c = rank + len(disc2.invariants())
            rank20 = {12: 123, 13: 130, 14:127, 15:116, 16:99, 17:78, 18:56, 19:38}
            if c <= 19 and (rank in rank20 and det < 4 * rank20[rank]):
                continue
            # Index 2 overlattice has at most 204 roots if rank + l_2 <= 21.
            rank24 = {12: 103, 13: 110, 14:108, 15:98, 16:84, 17:68, 18:51, 19:32}
            if c <= 21 and (rank in rank24 and det < 4 * rank24[rank]):
                continue
            # Index 4 overlattice has at most max(60, 4*rank) roots.
            #rank60 = {15: 36, 16: 31, 17: 22, 18: 15, 19: 10 }
            #if rank in rank60 and det < 4 * rank60[rank]:
            #    continue
            # Special handling.
            failures_cyc_updated[i].append((rank, det, g))
    print("Failures (cyclic 4): ", [(rank, det) for (rank, det, _) in failures_cyc_updated[4]])
    print("Failures (cyclic 2): ", [(rank, det) for (rank, det, _) in failures_cyc_updated[2]])
    print("Failures (misc): ", [(rank, det) for (rank, det, _) in failures_misc])
    return(0)
    for (rank, det, g) in failures:        
#        disc = lat.discriminant_group()
#        disc1 = lat1.discriminant_group()
        m = sqrt(det // lat1.gram_matrix().det())
        print(rank, det, m)
        continue
        if m % 6 == 0: # Use a cyclic overlattice of index 6
            d = (rank == 5 and det < 36*8) or (rank == 7 and det < 36*14) or (rank == 8 and det < 36*16) or (rank == 9 and det < 36*36)
            if d:
                print(rank, det, m, "index 6 simple")
            else:
                print(rank, det, m, "index 6 unresolved")
        elif m % 5 == 0: # Use a cyclic overlattice of index 5
            d = (rank == 8 and det < 25*23)
            if d:
                print(rank, det, m, "index 5 simple")
            else:
                print(rank, det, m, "index 5 unresolved")
        elif m % 2 == 0: # Use a cyclic overlattice of index 2
            m0 = m // (2 ^ m.valuation(2))
            for b in lat1.basis():
                b *= m0
                if b not in lat:
                    while 2 * b not in lat:
                        b *= 2
                    assert b not in lat
                    lat2 = lat.overlattice([b])
                    break            
            disc2 = lat2.discriminant_group(2)
            c = (24-rank) + len(disc2.invariants())
            d = (rank == 5 and det < 4*38) or (rank == 6 and det < 4*56) or (rank == 7 and det < 4*76) or (rank == 8 and det < 4*99) or (rank == 9 and det < 4*116)
            d1 = (rank == 5 and det < 4*32) or (rank == 6 and det < 4*51) or (rank == 7 and det < 4*68) or (rank == 8 and det < 4*84) or (rank == 9 and det < 4*98)
            if (c <= 19 and d) or (c <= 21 and d1):
                print(rank, det, m, "index 2 simple", c)
            elif (c <= 21 and (rank, det//4) in [(6, 60), (7, 72), (7, 80)]) or (rank, det//4) == (5, 24):
                print(rank, det, m, disc.invariants(), "index 2 complex")
            else:
                print(rank, det, m, disc.invariants(), disc1.invariants(), lat2.genus().local_symbols(), "index 2 unresolved", c)
        elif m % 3 == 0: # Use a cyclic overlattice of index 3
            d = (rank == 5 and det < 9*14) or (rank == 6 and det < 9*23) or (rank == 7 and det < 9*32) or (rank == 8 and det < 9*43) or (rank == 9 and det < 9*52)
            d1 = (rank == 7 and det < 81*6)
            if d or (d1 and m == 81 and not any(i % 9 == 0 for i in disc.invariants())):
                print(rank, det, m, "index 3 simple")
            elif rank == 6 and det // 9 == 24:
                print(rank, det, m, "index 3 complex")
            else:
                print(rank, det, m, disc.invariants(), disc1.invariants(), lat1.genus().local_symbols(), "index 3 unresolved")
        else:
            print(rank, det, m, "other", flatten_matrix(gram_matrix))

if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'certificates.csv')
