# Verify that in cases where the target lattice admits a cyclic overlattice whose complementary genus
# does not contain a root lattice, the genus of the overlattice contains no lattice compatible with
# the constraints imposed by the rootless property of the sublattice.

using Oscar, DefLatDB, CSV

function matrix_from_upper_triangular(n, m)
    ans = zeros(ZZ, n, n)
    c = 1
    for i in 1:n
        for j in i:n
            ans[i, j] = m[c]
            ans[j, i] = m[c]
            c += 1
        end
    end
    matrix(ZZ, ans)
end

db = definite_lattice_database()

file = CSV.File("data/overlattices-noncoroot.csv")
genera = []
for row in file
    rk = row.rank
    s = strip(row.overmatrix, ['[', ']', ','])
    overmatrix = [ZZ(i) for i in split(s, ",")]
    mat = matrix_from_upper_triangular(rk, overmatrix)
    if row.invariants == "(2,)"
        diagrams = [(:A, 1)]
    elseif row.invariants == "(3,)"
        diagrams = [(:A, 1), (:A, 2)]
    elseif row.invariants == "(4,)"
        diagrams = [(:A, 1), (:A, 2), (:A, 3)]
    elseif row.invariants == "(10,)"
        diagrams = [(:A, 1), (:A, 2), (:A, 3), (:A, 4), (:D, 4), (:A, 5), (:D, 5), (:A, 6), (:D, 6), (:A, 7), (:A, 8), (:A, 9)]
    elseif row.invariants == "(2, 2)"
        diagrams = [(:A, 1), (:A, 2), (:A, 3), (:D, 4)]
    else
        println("panic ", row.invariants)
    end
    lat = integer_lattice(gram=mat)
    g = genus(lat)
    if !(g in genera)
        push!(genera, g)
        if haskey(db, g)
            reps = db[g]
            for lat1 in reps
                roots = root_lattice_recognition(lat1)[1]
                if all(i in diagrams for i in roots)
                    println("panic ")
                end
             end
        else
            println("missing genus: rank ", rk, " determinant: ", row.determinant)
        end
    end
end 

