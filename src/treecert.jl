## Certification of binary search trees

# Inverse of denormalize for the halfplanes (hps=true) and feedbacks (hps=false) of a tree
function normalize_tree_data(F::AbstractMatrix,scaling,translation;hps=false)
    Fn = copy(F)
    if hps
        Fn[end,:] -= (translation'*F[1:end-1,:])[:]
    else
        Fn[end,:] += (translation'*F[1:end-1,:])[:]
    end
    Fn[1:end-1,:] ./= scaling
    return Fn
end

"""
    cert = certify_tree(bst, sol; eps=1e-6, tol=1e-5, verbose=1)

Compute the worst-case error ‖z_tree(θ) - z*(θ)‖∞ of the binary search tree `bst` over the critical
regions in `sol`. The tree is traversed from the root while keeping track of the regions that
intersect the cell of each node (the cells are the parameter sets defined by the halfplanes on the
path from the root). At each leaf, the error is maximized over the intersection of the leaf cell and
each region by solving LPs (for outputs that are saturated in a region, the error is the distance of
the unclipped feedback to the limit). Intersections that do not contain a ball of radius `eps` are
ignored, so the error is certified up to slivers of width `eps`, where the error is small since the
solution is continuous.

Returns `(max_error, certified, n_leaves, n_pairs, worst)`, where `certified = max_error ≤ tol` and
`worst = (leaf, region, output, θ, center, radius)` attains the maximum error (at the parameter θ);
`center` and `radius` describe the largest ball (in normalized parameters) in the intersection of the
leaf cell and the region.
"""
function certify_tree(bst::BinarySearchTree, sol::Solution; eps=1e-6, tol=1e-5, verbose=1)
    CRs = sol.CRs
    nth = size(bst.halfplanes,1)-1
    isempty(CRs) && return (max_error=0.0, certified=true, n_leaves=0, n_pairs=0, worst=nothing)
    hps = normalize_tree_data(bst.halfplanes,sol.scaling,sol.translation;hps=true)
    fbs = [normalize_tree_data(f,sol.scaling,sol.translation) for f in bst.feedbacks]
    nout = size(fbs[1],2)
    lims = isempty(bst.clipping) ? [fill(-Inf,nout) fill(Inf,nout)] : bst.clipping
    lims = [ifelse(abs(l) ≥ 1e29, sign(l)*Inf, l) for l in lims]

    # Normalized region constraints
    regA = [cr.Ath ./ norm.(eachcol(cr.Ath))' for cr in CRs]
    regb = [cr.bth ./ norm.(eachcol(cr.Ath)) for cr in CRs]
    nc_max = bst.depth + maximum(length(b) for b in regb) + 2
    ws = setup_daqp_workspace(nth, nc_max)

    function feasible(pathA, pathb, r, a, b)
        mp, mr = size(pathA,2), length(regb[r])
        ws.A[:,1] .= a; ws.b[1] = b - eps
        ws.A[:,2:1+mp] .= pathA; ws.b[2:1+mp] .= pathb .- eps
        ws.A[:,2+mp:1+mp+mr] .= regA[r]; ws.b[2+mp:1+mp+mr] .= regb[r] .- eps
        return isfeasible(ws.p, 1+mp+mr, 0)
    end
    function lp_min(c, pathA, pathb, r) # min c'θ over the cell ∩ region
        A = Matrix([pathA regA[r]]')
        bu = [pathb; regb[r]]
        x,_,exitflag,_ = DAQPBase.linprog(c, A, bu, fill(-1e30,length(bu)), zeros(Cint,length(bu)))
        exitflag == 1 || return Inf # (empty intersection)
        last_x[] = x[1:nth]
        return dot(c,x)
    end

    last_x = Ref(zeros(nth))
    worst_cell = nothing
    max_error, worst = 0.0, nothing
    n_leaves, n_pairs = 0, 0
    N = length(bst.hp_list)
    root = isempty(bst.hp_list) ? N+1 : 1
    stack = [(root, zeros(nth,0), zeros(0), collect(1:length(CRs)))]
    while !isempty(stack)
        id, pathA, pathb, regs = pop!(stack)
        if id > N # Leaf
            n_leaves += 1
            F = fbs[id-N]
            for r in regs, k in 1:nout
                n_pairs += 1
                f, g = F[:,k], CRs[r].z[:,k]
                is_const = norm(g[1:end-1],Inf) ≤ 1e-9
                if is_const && g[end] ≥ lims[k,2] - 1e-9     # saturated at upper limit: clamp(f'θ) = upper?
                    err = max(0.0, g[end] - (lp_min(f[1:end-1],pathA,pathb,r) + f[end]))
                elseif is_const && g[end] ≤ lims[k,1] + 1e-9 # saturated at lower limit
                    err = max(0.0, -lp_min(-f[1:end-1],pathA,pathb,r) + f[end] - g[end])
                else
                    d = f - g
                    norm(d,Inf) == 0 && continue
                    emax = -lp_min(-d[1:end-1],pathA,pathb,r) + d[end]
                    xmax = last_x[]
                    emin = lp_min(d[1:end-1],pathA,pathb,r) + d[end]
                    emax ≥ -emin && (last_x[] = xmax)
                    err = max(emax, -emin, 0.0)
                end
                isinf(err) && (err = 0.0) # empty intersection
                if err > max_error
                    max_error, worst = err, (leaf=id-N, region=r, output=k, θ=copy(last_x[]))
                    worst_cell = (pathA, pathb)
                end
            end
            continue
        end
        h = bst.hp_list[id]
        a, b = hps[1:nth,h], hps[end,h]
        na = norm(a); a, b = a/na, b/na
        below = [r for r in regs if feasible(pathA,pathb,r,a,b)]
        above = [r for r in regs if feasible(pathA,pathb,r,-a,-b)]
        push!(stack, (bst.children[2id], [pathA a], [pathb; b], below))
        push!(stack, (bst.children[2id-1], [pathA -a], [pathb; -b], above))
    end
    DAQPBase.free_c_workspace(ws.p)
    if !isnothing(worst)
        # Chebyshev ball of the intersection of the leaf cell and the region with the largest error
        pathA, pathb = worst_cell
        A = [pathA regA[worst.region]]; b = [pathb; regb[worst.region]]
        Ac = [A' ones(size(A,2)); zeros(1,nth) 1.0]
        x,_,exitflag,_ = DAQPBase.linprog([zeros(nth);-1.0],Ac,[b;1.0],fill(-1e30,length(b)+1),zeros(Cint,length(b)+1))
        center, radius = exitflag == 1 ? (x[1:nth], x[end]) : (fill(NaN,nth), NaN)
        worst = (leaf=worst.leaf, region=worst.region, output=worst.output,
                 θ=denormalize(worst.θ,sol.scaling,sol.translation),
                 center=denormalize(center,sol.scaling,sol.translation), radius=radius)
    end
    certified = max_error ≤ tol
    verbose > 0 && !certified && @warn "Binary search tree not certified: max error $max_error at $worst"
    return (max_error=max_error, certified=certified, n_leaves=n_leaves, n_pairs=n_pairs, worst=worst)
end
