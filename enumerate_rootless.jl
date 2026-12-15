# Verify the nonexistence of rootless lattices in specified ranges.
# Uses DefLatDB coverage when available.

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

ranges = Dict(1 => (4, 6), 2 => (12, 15), 3 => (32, 36), 
  4 => (64, 80), 5 => (128, 160), 6 => (192, 243), 7 => (256, 384)))
 
file = CSV.File("data/nonoverlattices.csv")
for row in file
    rk = row.rank
    if rk == 8
        println("Direct enumeration: rank ", rk, " det ", row.determinant)
        g = genus(integer_lattice(gram=matrix_from_str(rk, row.matrix)))
        for lat in (haskey(db, g) ? db[g] : representatives(g))
            @assert length(short_vectors(lat, 2, 2)) > 0
        end  
    end
end 

for rk in 1:7
    for det in (ranges[rk][1]+1):(ranges[rk][2]-1)
        println("Direct enumeration: rank ", rk, " ", det)
        for g in integer_genera((rk, 0), det, even=true)
            for lat in (haskey(db, g) ? db[g] : representatives(g))
                @assert length(short_vectors(lat, 2, 2)) > 0
            end
        end
    end
end
