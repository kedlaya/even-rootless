# Verify the nonexistence of rootless lattices in specified ranges using DefLatDB.

using Oscar, DefLatDB, CSV

ranges = Dict(1 => (4, 6), 2 => (12, 15), 3 => (32, 36), 
  4 => (64, 80), 5 => (128, 160), 6 => (192, 243), 7 => (256, 384))
 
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

file = CSV.File("data/nonoverlattices.csv")
genera = []

for row in file
    rk = row.rank
    if rk == 8
        println("Direct enumeration: rank ", rk, " det ", row.determinant)
        s = strip(row.matrix, ['[', ']', ','])
        matrix = [ZZ(i) for i in split(s, ",")]
        mat = matrix_from_upper_triangular(rk, matrix)
        lat = integer_lattice(gram=mat)
        g = genus(lat)
        if haskey(db, g)
            lats = db[g]
        else 
            lats = representatives(g)
        end
        for lat in lats
            @assert length(short_vectors(lat, 2, 2)) > 0
        end  
    end
end 

for rk in 1:7
    for det in (ranges[rk][1]+1):(ranges[rk][2]-1)
        println(rk, " ", det)
        gens = integer_genera((rk, 0), det, even=true)
        for g in gens
            if haskey(db, g)
                lats = db[g]
            else 
                lats = representatives(g)
            end
            for lat in lats
                @assert length(short_vectors(lat, 2, 2)) > 0
            end
        end
    end
end
