"""
Verify certificates for nonexistence of Niemeier embeddings with rootless orthogonal complement.

Expects as input one or more CSVs with columns: corank, determinant, matrix, status

No output generated.
"""

import csv, re
from pathlib import Path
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
    # Check T.
    d = gram_matrix.nrows()
    Mi = gram_matrix.inverse()
    D = gram_matrix.det()
    V = matrix(ZZ, pari(matrix(ZZ, D * Mi)).qfminim(2 * D)[2]) # enforce y^T (D M^-1) y <= 2D
    for col in V.columns():
        y = vector(ZZ, col)
        nrm = y * Mi * y
        assert nrm <= 2
        n = lcm(QQ(t).denominator() for t in Mi * y)
        if (nrm == 0) or (n == 1 and nrm < 2) or (n > 1 and 2 - nrm < 4 / n^2):
            continue
        if y * T * y < 2:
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

def verify_certificate_relaxed2(gram_matrix, roots, T):
    # Check trace of matrix times T.
    tr = (T * gram_matrix).trace()
    if tr > 24:
        return False

    # Check summation condition on T.
    d = gram_matrix.nrows()
    Mi = gram_matrix.inverse()
    D = gram_matrix.det()
    V = matrix(ZZ, pari(matrix(ZZ, D * Mi)).qfminim(2 * D)[2]) # enforce y^T (D M^-1) y <= 2D
    s = sum(2 - ((gram_matrix * r).row() * T * (gram_matrix * r).column())[0, 0] for r in roots)
    for col in V.columns():
        y = vector(ZZ, col) 
        nrm = y * Mi * y
        assert nrm <= 2
        n = lcm(QQ(t).denominator() for t in Mi * y)
        if (nrm == 0) or (n == 1 and nrm < 2) or (n > 1 and 2 - nrm < 4 / n^2):
            continue
        if y * T * y > 2:
            s += (2 - y * T * y) * floor(2 / nrm)

    return s < 4 * (24 - tr)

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

    # Check individual certificates.
    certificates_need_relaxed1 = []
    certificates_need_relaxed2 = []
    certificates_need_relaxed3 = []
    for t in certificates:
        for (gram_matrix, status) in certificates[t]:
            corank = gram_matrix.nrows()
            rank = 24 - corank
            roots = roots_of_gram(gram_matrix)
            det = gram_matrix.det()
            if status == '':
                if not verify_certificate(gram_matrix, roots):
                    s = f"Failed to verify certificate for rank {rank} determinant {det}, matrix {gram_matrix}"
                    raise RuntimeError(s)
            elif status == 'fail':
                print(f"Skipped failure for rank {rank} determinant {det}")
            else:
                if all(status[i,j] in ZZ for i in range(corank) for j in range(corank)) and all (status[i,i] % 2 == 0 for i in range(corank)) and status.is_positive_definite() and verify_certificate(gram_matrix, roots, status):
                    certificates_need_relaxed1.append((rank, det))
                elif verify_certificate_relaxed(gram_matrix, roots, status):
                    certificates_need_relaxed2.append((rank, det))
                elif verify_certificate_relaxed2(gram_matrix, roots, status):
                    certificates_need_relaxed3.append((rank, det))
                else:
                    s = f"Failed to verify certificate for rank {rank} determinant {det}, matrix {gram_matrix}"
                    raise RuntimeError(s)
    print("Certificates verified")
    print("First relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det) in certificates_need_relaxed1 if 24-rank < 8))))
    print("Second relaxation applied in these cases (corank < 8): ", sorted(list(set((rank, det) for (rank, det) in certificates_need_relaxed2 if 24-rank < 8))))
    print("Third relaxation applied in these cases: ", sorted(list(set(certificates_need_relaxed3))))

if __name__ == '__main__':
    main()
