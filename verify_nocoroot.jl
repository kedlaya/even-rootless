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
            println("checked genus: rank ", rk, " determinant: ", row.determinant)
        elseif rk == 18 && row.determinant == 240
            # Read lattices from file and verify genera and automorphism group orders.
            file1 = CSV.File("data/rank18_det60.csv")
            lats = []
            for row1 in file1
                s1 = strip(row1.matrix,  ['[', ']', ','])
                mat1 = [ZZ(i) for i in split(s1, ",")]
                lat = integer_lattice(gram=matrix_from_upper_triangular(rk, mat1))
                @assert genus(lat) == g
                @assert automorphism_group_order(lat) == row1.order
                push!(lats, (row1.order, root_lattice_recognition(lat), lat))
            end
            # Hash by automorphism group order and roots, then check pairwise nonisomorphism.
            by_order = Dict()
            for (order, roots, lat) in lats
                if haskey(by_order, (order, roots))
                    push!(by_order[(order, roots)], lat)
                else
                    by_order[(order, roots)] = [lat]
                end
            end
            for t in values(by_order)
                for i in 1:length(t)
                    for j in 1:i-1
                        @assert !is_isomorphic(t[i], t[j])
                    end
                end
            end
            # Check mass formula.
            @assert mass(g) == sum(1/QQ(ord) for (ord, _, _) in lats)
            # Check roots.
            for (_, roots, _) in lats
                if all(i in diagrams for i in roots)
                    println("panic ")
                end
             end
            println("checked genus manually: rank ", rk, " determinant: ", row.determinant)
        else
            println("missing genus: rank ", rk, " determinant: ", row.determinant)
        end
    end
end 

