# Verify that in cases where the target lattice admits a cyclic overlattice whose complementary genus
# contains a root lattice, the genus of the overlattice contains no lattice compatible with
# the constraints imposed by the rootless property of the sublattice.

using Oscar, CSV

function repair_rootsys(sys)
    ans = []
    for roots in sys
        if roots == (:A, 0) || roots == (:D, 0) || roots == (:D, 1)
        elseif roots == (:D, 2)
            push!(ans, (:A, 1))
            push!(ans, (:A, 1))
        elseif roots == (:D, 3)
            push!(ans, (:A, 3))
        else
            push!(ans, roots)
        end
    end
    return ans
end
    
function complements(sys1, sys2)
    ans = []
    if sys1 == sys2
        push!(ans, [])
    elseif sys1[1] == :A && sys2[1] == :A && sys1[2] > sys2[2]
        push!(ans, [(:A, sys1[2] - sys2[2] - 1)])
    elseif sys1 == (:D, 4)
        if sys2 == (:A, 1)
            push!(ans, [(:A, 1), (:A, 1), (:A, 1)])
        elseif sys2 == (:A, 2) || sys2 == (:A, 3)
            push!(ans, [])
        end
    elseif sys1[1] == :D
        if sys2[1] == :A
            if sys2[2] == 1
                push!(ans, [(:A, 1), (:D, sys1[2] - 2)])
            elseif sys2[2] == 3
                push!(ans, [(:D, sys1[2] - 3)])
                push!(ans, [(:D, sys1[2] - 4)])
            elseif sys1[2] > sys2[2]
                push!(ans, [(:D, sys1[2] - sys2[2] - 1)])
            end
        elseif sys2[1] == :D && sys1[2] > sys2[2]
            push!(ans, [(:D, sys1[2] - sys2[2])])
        end
    elseif sys1 == (:E, 6)
        if sys2 == (:A, 1)
            push!(ans, [(:A, 5)])
        elseif sys2 == (:A, 2)
            push!(ans, [(:A, 2), (:A, 2)])
        elseif sys2 == (:A, 3)
            push!(ans, [(:A, 1), (:A, 1)])
        elseif sys2 == (:A, 4) || sys2 == (:A, 5)
            push!(ans, [(:A, 1)])
        elseif sys2 == (:D, 4) || sys2 == (:D, 5)
            push!(ans, [])
        end
    elseif sys1 == (:E, 7)
        if sys2 == (:A, 1)
            push!(ans, [(:D, 6)])
        elseif sys2 == (:A, 2)
            push!(ans, [(:A, 5)])
        elseif sys2 == (:A, 3)
            push!(ans, [(:A, 1), (:A, 3)])
        elseif sys2 == (:A, 4)
            push!(ans, [(:A, 2)])
        elseif sys2 == (:A, 5)
            push!(ans, [(:A, 2)])
            push!(ans, [(:A, 1)])
        elseif sys2 == (:A, 6) || sys2 == (:E, 6)
            push!(ans, [])
        elseif sys2 == (:D, 4)
            push!(ans, [(:A, 1), (:A, 1), (:A, 1)])
        elseif sys2 == (:D, 5) || sys2 == (:D, 6)
            push!(ans, [(:A, 1)])
        end
    elseif sys1 == (:E, 8)
        if sys2 == (:A, 1)
            push!(ans, [(:E, 7)])
        elseif sys2 == (:A, 2)
            push!(ans, [(:E, 6)])
        elseif sys2 == (:A, 3)
            push!(ans, [(:D, 5)])
        elseif sys2 == (:A, 4)
            push!(ans, [(:A, 4)])
        elseif sys2 == (:A, 5)
            push!(ans, [(:A, 1), (:A, 2)])
        elseif sys2 == (:A, 6)
            push!(ans, [(:A, 1)])
        elseif sys2 == (:A, 7)
            push!(ans, [(:A, 1)])
            push!(ans, [])
        elseif sys2 == (:D, 4)
            push!(ans, [(:D, 4)])
        elseif sys2 == (:D, 5)
            push!(ans, [(:A, 3)])
        elseif sys2 == (:D, 6)
            push!(ans, [(:A, 1), (:A, 1)])
        elseif sys2 == (:D, 7)
            push!(ans, [])
        elseif sys2 == (:E, 6)
            push!(ans, [(:A, 2)])
        elseif sys2 == (:E, 7)
            push!(ans, [(:A, 1)])
        end
    end
    return [repair_rootsys(sys) for sys in ans]
end

niemeier_roots = [repeat([(:A, 1)], 24), repeat([(:A, 2)], 12), repeat([(:A, 3)], 8), repeat([(:A, 4)], 6), 
    repeat([(:D, 4)], 6), [[(:D, 4)]; repeat([(:A, 5)], 4)], repeat([(:A, 6)], 4), 
    [repeat([(:D, 5)], 2); repeat([(:A, 7)], 2)], repeat([(:A, 8)], 3), repeat([(:D, 6)], 4), 
    [[(:D, 6)]; repeat([(:A, 9)], 2)], repeat([(:E, 6)], 4), [(:E, 6), (:D, 7), (:A, 11)], 
    repeat([(:A, 12)], 2), repeat([(:D, 8)], 3), [(:D, 9), (:A, 15)], [repeat([(:E, 7)], 2); [(:D, 10)]], 
    [(:E, 7), (:A, 17)], repeat([(:D, 12)], 2), [(:A, 24)], repeat([(:E, 8)], 3), [(:E, 8), (:D, 16)], [(:D, 24)]]

function remove_once(sys, root)
    ans = []
    for i in 1:length(sys)
        for sys1 in complements(sys[i], root)
            push!(ans, [[sys[j] for j in 1:length(sys) if i != j]; sys1])
        end
    end
    return unique(ans)
end

function remove_all(sys1, sys2)
    if length(sys2) == 0
        return [sys1]
    else
        ans = []
        rest = sys2[2:length(sys2)]
        for sys3 in remove_once(sys1, sys2[1])
            append!(ans, remove_all(sys3, rest))
        end
        return unique(ans)
    end
end

function parse_rootstr(s)
    m = match(r"([ADE])(.*)$", s)
    if !isnothing(m)
        if m.captures[1] == "A"
            return (:A, parse(Int, m.captures[2]))
        elseif m.captures[1] == "D"
            return (:D, parse(Int, m.captures[2]))
        elseif m.captures[1] == "E"
            return (:E, parse(Int, m.captures[2]))
        end
    else
        println("panic1 ", s)
    end
end

file = CSV.File("data/overlattices-coroot.csv")
cases = unique([(row.invariants, row.roots) for row in file])
for (invariants, sroots) in cases
    if invariants == "(2,)"
        diagrams = [(:A, 1)]
    elseif invariants == "(3,)"
        diagrams = [(:A, i) for i in 1:2]
    elseif invariants == "(4,)"
        diagrams = [(:A, i) for i in 1:3]
    elseif invariants == "(6,)"
        diagrams = [[(:A, i) for i in 1:5]; [(:D, 4)]]
    elseif invariants == "(2, 2)"
        diagrams = [[(:A, i) for i in 1:3]; [(:D, 4)]]
    elseif invariants == "(2, 6)"
        diagrams = [[(:A, i) for i in 1:11]; [(:D, i) for i in 4:8]; [(:E, 6)]]
    elseif invariants == "(2, 2, 2)"
        diagrams = [[(:A, i) for i in 1:7]; [(:D, i) for i in 4:8]]
    elseif invariants == "(2, 2, 4)"
        diagrams = [[(:A, i) for i in 1:15]; [(:D, i) for i in 4:12]; [(:E, i) for i in 6:7]]
    elseif invariants == "(2, 2, 2, 2)"
        diagrams = [[(:A, i) for i in 1:15]; [(:D, i) for i in 4:16]; [(:E, i) for i in 6:8]]
    elseif invariants == "(3, 3)"
        diagrams = [[(:A, i) for i in 1:8]; [(:D, i) for i in 4:5]; [(:E, 6)]]
    elseif invariants == "(3, 6)"
        diagrams = [[(:A, i) for i in 1:17]; [(:D, i) for i in 4:10]; [(:E, i) for i in 6:7]]
    else
        println("panic2 ", invariants)
    end
    s = strip(sroots, ['(', ')', ','])
    ssplit = split(s, ",")
    rootstrs = [String(strip(t, [''', ' '])) for t in ssplit]
    roots = [parse_rootstr(t) for t in rootstrs]
    for sys in niemeier_roots
        for t in remove_all(sys, roots)
            if all(s in diagrams for s in t)
                println(roots, ' ', invariants, ' ', t, ' ', sys)
            end
        end
    end
end
