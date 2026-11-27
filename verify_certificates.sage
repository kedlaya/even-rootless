"""
Verifier for certificates for nonexistence of Niemeier embeddings with rootless
orthogonal complement.

Expects as input a CSV with columns: rank, discriminant, matrix, status
"""

import csv
import sys
from pathlib import Path
from sage.quadratic_forms.genera.genus import genera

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
    m = Matrix(ZZ, d, d)
    c = 0
    for i in range(d):
        for j in range(i, d):
            m[i, j] = matrix_upper[c]
            m[j, i] = matrix_upper[c]
            c += 1
    return(m)
    
def verify_certificate(gram_matrix):
    # Check symmetry.
    if not gram_matrix.is_symmetric():
        return False

    # Check positive definiteness.
    if not gram_matrix.is_positive_definite():
        return False
        
    # Check that there exists at least one root.
    Q = QuadraticForm(gram_matrix)
    vecs = Q.short_primitive_vector_list_up_to_length(2, True)
    if not vecs:
        return False
    roots = list(vecs[1])

    # Check trace of matrix times T.
    d = gram_matrix.dimensions()[0]
    T = fixed_T(d)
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

def main(filename):
    with open(filename, newline='') as f:
        certificates = {}
        for row in csv.DictReader(f):
            rank = ZZ(row['corank'])
            determinant = QQ(row['determinant'])
            gram_matrix = matrix_from_upper_triangular(sage_eval(row['matrix']))
            status = row['status']
            t = (rank, determinant)
            if t not in certificates:
                certificates[t] = []
            certificates[t].append((gram_matrix, status))
    for t in certificates:
        (rank, determinant) = t
        l = [g for g in genera([rank, 0], determinant, even=True)]
        l2 = [Genus(gram_matrix) for gram_matrix, _ in certificates[t]]
        if not (all(i in l2 for i in l) and all(i in l for i in l2)):
            print(f'Failed to verify genera for rank {rank} determinant {determinant}')
        else:
            c = sum(1 for gram_matrix, status in certificates[t] if status == 'fail')
            if c:
                print(f'Skipping {c} certificate(s) for rank {rank} determinant {determinant}')
            c = sum(1 for gram_matrix, status in certificates[t] if status != 'fail' and not verify_certificate(gram_matrix))
            if c:
                print(f'Failed to verify {c} certificate(s) for rank {rank} determinant {determinant}')
            else:
                print(f'Verified rank {rank} determinant {determinant}')

if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'certificates.csv')
