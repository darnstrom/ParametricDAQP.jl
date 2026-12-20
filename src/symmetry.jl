## Symmetry of the solution, used to build smaller trees, and to only compute half of the solution in stagewise.jl
#
# Often (e.g., for MPC with symmetric bounds) the solution only changes sign when the parameter does, relative to the
# center θc of the parameter set and the solution zc at θc without constraints: z(2θc-θ) = 2zc - z(θ).
# The tree then only has to contain half of the parameter set, since other parameters can be mirrored.

# The solution is symmetric if each constraint g'y ≤ c, where y = (x,θ) and the unconstrained solution is x = 0, has a
# mirrored constraint -g'y ≤ c. Constraints without a mirrored one have to be inactive for all feasible y.
# Returns the index of the mirrored constraint for each constraint (0 if there is none, or if it is already the mirror
# of a copy of the constraint, which then gives the same regions), or nothing if the solution is not symmetric.
# (prob and Θ are normalized such that the center of the parameter set is the origin)
function mirrored_constraints(prob::Union{MPLDP,MPVI}, Θ; tol=1e-9)
    X = prob isa MPLDP ? prob.M : prob.A
    (isempty(Θ.ub) || size(X,1) != size(prob.d,2)) && return nothing
    nx, nth = size(X,2), size(prob.d,1)-1
    G = [[X'; -prob.d[1:nth,:]] [zeros(nx,size(Θ.A,2)); Θ.A]]
    c = [prob.d[end,:]; Θ.b]
    is_equality = in(prob.eq_ids).(eachindex(c))
    s = [max(norm(g),1e-12) for g in eachcol(G)]
    G, c = G./s', c./s
    # Is constraint j constraint i with g multiplied by sg, and c by sc?
    same(i,j,sg,sc) = is_equality[i] == is_equality[j] && abs(c[j]-sc*c[i]) ≤ tol*max(1,abs(c[i])) &&
        all(abs(G[l,j]-sg*G[l,i]) ≤ tol for l in axes(G,1))
    mirror = zeros(Int,length(c))
    for i in eachindex(c)
        mirror[i] > 0 && continue
        j = findfirst(j -> mirror[j] == 0 && same(i,j,-1,1), eachindex(c))
        isnothing(j) || ((mirror[i], mirror[j]) = (j, i); continue)
        any(j -> same(i,j,-1,1) || (is_equality[i] && same(i,j,1,-1)), eachindex(c)) && continue
        (!is_equality[i] && is_never_active(G,c,is_equality,i,nx)) || return nothing
    end
    return [j ≤ size(prob.d,2) ? j : 0 for j in mirror[axes(prob.d,2)]]
end
mirrored_constraints(prob::MPQP, Θ) = nothing # (the solution might not be unique)

function is_never_active(G, c, is_equality, i, nx)
    box = [zeros(nx,size(G,1)-nx); I(size(G,1)-nx)]
    A = [G -G[:,is_equality] box -box]
    y, exitflag = solve_lp(-G[:,i], A, [c; -c[is_equality]; ones(2*size(box,2))])
    return exitflag == 1 && dot(G[:,i],y) < c[i]-1e-6
end

# The regions that are needed in the tree, k (0 if mirroring is not used, otherwise the regions are limited to θₖ ≥ 0),
# and the center of the symmetry for the parameters and the outputs.
function mirror_reduction(sol, symmetry; verbose=1)
    unused = (sol.CRs, 0, zeros(0), zeros(0))
    symmetry == true && !sol.symmetric && verbose > 0 && @warn "The solution is not symmetric"
    (symmetry == false || !sol.symmetric || length(sol.CRs) ≤ 1) && return unused
    out_center = sol.problem.HinvF[end,:]
    out_center[abs.(out_center) .< 1e-12] .= 0.0 # (rounding errors)
    symmetry == :auto && !(iszero(sol.translation) && iszero(out_center)) && return unused
    halves = [limit_regions(sol.CRs,k) for k in eachindex(sol.translation)]
    k = argmin(length.(halves))
    return halves[k], k, sol.translation, out_center
end

# The nonempty intersections of the regions (shrunk by eps) and θₖ ≥ 0
function limit_regions(CRs, k; eps=1e-8+1e-12)
    nth = size(CRs[1].Ath,1)
    ws = setup_daqp_workspace(nth, maximum(length(cr.bth) for cr in CRs)+1)
    half = CriticalRegion[]
    for cr in CRs
        A, b = [cr.Ath -((1:nth) .== k)], [cr.bth;0.0]
        ws.A[:,eachindex(b)] = A; ws.b[eachindex(b)] = b.-eps
        is_nonempty(ws,length(b)) && push!(half,CriticalRegion(cr.AS,A,b,cr.z,cr.lam,copy(daqp_point(ws.p,nth))))
    end
    DAQPBase.free_c_workspace(ws.p)
    return half
end

# The region and its feedback when the parameters and outputs are mirrored (relative to center, and to out_center)
function mirror_region(cr::CriticalRegion, out_center)
    z = copy(cr.z)
    isempty(z) || (z[end,:] = 2*out_center - z[end,:])
    return CriticalRegion(cr.AS,-cr.Ath,cr.bth,z,cr.lam,-cr.th)
end

# The mirrored active set (nothing if some constraint does not have a mirrored one)
mirror_AS(AS, mirror) = any(i -> mirror[i] == 0, AS) ? nothing : sort(mirror[AS])

# Add the mirrored regions to CRs, where at most one region from each mirrored pair is in CRs
function add_mirrored_regions(CRs, mirror, prob, opts)
    out_center, new_CRs = prob.HinvF[end,:], CriticalRegion[]
    for cr in CRs
        AS = mirror_AS(cr.AS,mirror)
        (isnothing(AS) || AS == cr.AS) && continue
        new = mirror_region(cr,out_center)
        new.AS = AS
        if !isempty(cr.lam)
            order = sortperm(mirror[cr.AS])
            new.lam = cr.lam[:,order]
            new.lam[1:end-1,:] .*= -1
            # The multipliers are for constraints that are not normalized
            opts.store_AS && (new.lam .*= (prob.norm_factors[cr.AS[order]]./prob.norm_factors[AS])')
        end
        push!(new_CRs,new)
    end
    return [CRs;new_CRs]
end
