# Verify that in cases where the target lattice admits a cyclic overlattice whose complementary genus
# does not contain a root lattice, the genus of the overlattice contains no lattice compatible with
# the constraints imposed by the rootless property of the sublattice.

using CSV, Oscar, DefLatDB

function matrix_from_upper_triangular(n, m)
    ans = zeros(ZZ, n, n)
    c = 0
    for i in 1:n
        for j in i:n
            ans[i, j] = ans[j, i] = m[c += 1]
        end
    end
    matrix(ZZ, ans)
end

function matrix_from_str(rk, s)
    sstrip = strip(s, ['[', ']', ','])
    entries = [ZZ(i) for i in split(sstrip, ",")]
    matrix_from_upper_triangular(rk, entries)
end

db = definite_lattice_database()

diagrams_by_invariants = Dict(
       "(2,)" => [(:A, 1)],
       "(3,)" => [(:A, 1), (:A, 2)],
       "(4,)" => [(:A, i) for i in 1:3],
       "(10,)" => [[(:A, i) for i in 1:9]; [(:D, i) for i in 4:6]],
       "(2, 2)" => [[(:A, 1) for i in 1:3]; [(:D, 4)]] 
)

file = CSV.File("data/overlattices-noncoroot.csv")
genera = []
for row in file
    rk = row.rank
    diagrams = diagrams_by_invariants[row.invariants]
    lat = integer_lattice(gram=matrix_from_str(rk, row.overmatrix))
    g = genus(lat)
    if !(g in genera)
        push!(genera, g)
        if haskey(db, g)
            for lat1 in db[g]
                roots = root_lattice_recognition(lat1)[1]
                @assert !all(i in diagrams for i in roots)
             end
            println("checked genus: rank ", rk, " determinant: ", row.determinant)
        elseif rk == 18 && row.determinant == 240
            # Read lattices from file and verify genera and automorphism group orders.
            # This confirms in particular that the lattices are even, definite,
            # and have the indicated determinant.
            file1 = CSV.File("data/rank18_det60.csv")
            lats = []
            for row1 in file1
                lat = integer_lattice(gram=matrix_from_str(rk,row1.matrix))
                @assert genus(lat) == g
                @assert automorphism_group_order(lat) == row1.order
                push!(lats, (row1.order, root_lattice_recognition(lat)[1], lat))
            end
            # Hash by automorphism group order and roots, and check pairwise nonisomorphism.
            by_order = Dict()
            for (order, roots, lat) in lats
                if haskey(by_order, (order, roots))
                    for lat1 in by_order[(order, roots)]
                        @assert !is_isometric(lat, lat1)
                    end
                    push!(by_order[(order, roots)], lat)
                else
                    by_order[(order, roots)] = [lat]
                end
            end
            # Check mass formula.
            @assert mass(g) == sum(1/QQ(ord) for (ord, _, _) in lats)
            # Check roots.
            for (_, roots, _) in lats
                @assert !all(i in diagrams for i in roots)
            end
            println("checked genus manually: rank ", rk, " determinant: ", row.determinant)
        else
            println("missing genus: rank ", rk, " determinant: ", row.determinant)
        end
    end
end 

