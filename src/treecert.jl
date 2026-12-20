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

# Data used when certifying a tree (normalized halfplanes hps, feedbacks fbs, and regions regA'θ ≤ regb).
# A node is (id, pathA, pathb, regs), where pathA'θ ≤ pathb is the cell and regs the regions that intersect it.
# NOTE: the functions below are run in parallel => they should not be closures that share variables
struct TreeCertData
    bst::BinarySearchTree
    CRs::Vector{CriticalRegion}
    hps::Matrix{Float64}
    fbs::Vector{Matrix{Float64}}
    lims::Matrix{Float64}
    regA::Vector{Matrix{Float64}}
    regb::Vector{Vector{Float64}}
    eps::Float64
    tol::Float64
end

# Does region r have points with a'θ ≤ b in the cell? (everything shrunk by eps)
function cell_intersects(data::TreeCertData, ws, pathA, pathb, r, a, b)
    mp, mr = size(pathA,2), length(data.regb[r])
    ws.A[:,1] .= a; ws.b[1] = b - data.eps
    ws.A[:,2:1+mp] .= pathA; ws.b[2:1+mp] .= pathb .- data.eps
    ws.A[:,2+mp:1+mp+mr] .= data.regA[r]; ws.b[2+mp:1+mp+mr] .= data.regb[r] .- data.eps
    return is_nonempty(ws, 1+mp+mr)
end

# min c'θ over the intersection of the cell and region r, and a minimizer
function cell_min(data::TreeCertData, c, pathA, pathb, r)
    x,exitflag = solve_lp(c, [pathA data.regA[r]], [pathb; data.regb[r]])
    exitflag == 1 || return Inf, zeros(length(c)) # (empty intersection)
    return dot(c,x), x[1:length(c)]
end

# Center and radius of the largest ball in the intersection of the cell and region r
function cell_ball(data::TreeCertData, pathA, pathb, r)
    return largest_ball([pathA data.regA[r]], [pathb; data.regb[r]])
end

# The two children of an internal node
function split_node(data::TreeCertData, (id, pathA, pathb, regs), ws)
    h = data.bst.hp_list[id]
    na = norm(view(data.hps,1:size(data.hps,1)-1,h))
    a, b = data.hps[1:end-1,h]/na, data.hps[end,h]/na
    below = [r for r in regs if cell_intersects(data,ws,pathA,pathb,r,a,b)]
    above = [r for r in regs if cell_intersects(data,ws,pathA,pathb,r,-a,-b)]
    return (data.bst.children[2id], [pathA a], [pathb; b], below),
           (data.bst.children[2id-1], [pathA -a], [pathb; -b], above)
end

# Largest error in a leaf
function leaf_error(data::TreeCertData, (id, pathA, pathb, regs))
    fid = id-length(data.bst.hp_list)
    F, lims = data.fbs[fid], data.lims
    max_error, worst = 0.0, nothing
    for r in regs, k in 1:size(F,2)
        f, g = F[:,k], data.CRs[r].z[:,k]
        # (the feedback in a small region can be inexact => deviations from the limits are included in the error)
        dev = norm(g[1:end-1],1) .+ abs.(lims[k,:] .- g[end])
        if dev[2] ≤ data.tol     # saturated at upper limit: clamp(f'θ) = upper?
            v, θ = cell_min(data,f[1:end-1],pathA,pathb,r)
            err = max(0.0, lims[k,2] - (v + f[end])) + dev[2]
        elseif dev[1] ≤ data.tol # saturated at lower limit
            v, θ = cell_min(data,-f[1:end-1],pathA,pathb,r)
            err = max(0.0, -v + f[end] - lims[k,1]) + dev[1]
        else
            d = f - g
            norm(d,Inf) == 0 && continue
            vmax, θmax = cell_min(data,-d[1:end-1],pathA,pathb,r)
            vmin, θmin = cell_min(data,d[1:end-1],pathA,pathb,r)
            emax, emin = -vmax + d[end], vmin + d[end]
            err, θ = emax ≥ -emin ? (max(emax,0.0), θmax) : (max(-emin,0.0), θmin)
        end
        isinf(err) && (err = 0.0) # empty intersection
        if err > max_error
            # cell_intersects can be inconclusive => make sure that errors are not from ignored slivers
            err > data.tol && last(cell_ball(data,pathA,pathb,r)) < data.eps && continue
            max_error, worst = err, (leaf=fid, region=r, output=k, θ=θ, pathA=pathA, pathb=pathb)
        end
    end
    return max_error, worst, length(regs)*size(F,2)
end

# Largest error in the subtree from a node
function certify_subtree(data::TreeCertData, root, ws)
    max_error, worst, n_leaves, n_pairs = 0.0, nothing, 0, 0
    stack = [root]
    while !isempty(stack)
        node = pop!(stack)
        if node[1] > length(data.bst.hp_list)
            err, w, np = leaf_error(data,node)
            n_leaves += 1; n_pairs += np
            err > max_error && ((max_error, worst) = (err, w))
        else
            append!(stack, split_node(data,node,ws))
        end
    end
    return max_error, worst, n_leaves, n_pairs
end

"""
    cert = certify_tree(bst, sol; eps=1e-8, tol=1e-6, verbose=1)

Compute the worst-case error ‖z_tree(θ) - z*(θ)‖∞ of the binary search tree `bst` over the critical
regions in `sol`. The tree is traversed from the root while keeping track of the regions that
intersect the cell of each node (the cells are the parameter sets defined by the halfplanes on the
path from the root). At each leaf, the error is maximized over the intersection of the leaf cell and
each region by solving LPs (for outputs that are saturated in a region, the error is the distance of
the unclipped feedback to the limit).

Intersections that do not contain a ball of radius `eps` (in parameters normalized to [-1,1]) are
ignored. Nothing is certified in these slivers, and the error in them can be large. `eps` should not be
smaller than the gap that is used when the tree is built (1e-8). `tol` is in the units of the outputs.

Returns `(max_error, certified, n_leaves, n_pairs, worst)`, where `certified = max_error ≤ tol` and
`worst = (leaf, region, output, θ, center, radius)` attains the maximum error (at the parameter θ);
`center` and `radius` describe the largest ball (in normalized parameters) in the intersection of the
leaf cell and the region.
"""
function certify_tree(bst::BinarySearchTree, sol::Solution; eps=1e-8, tol=1e-6, verbose=1)
    CRs = sol.CRs
    nth = size(bst.halfplanes,1)-1
    is_mirrored = bst.mirror_id > 0 # (θ and the mirrored θ use the same cell => also compare with mirrored regions)
    is_mirrored && (CRs = [CRs; mirror_region.(CRs,Ref(bst.out_center))])
    isempty(CRs) && return (max_error=0.0, certified=true, n_leaves=0, n_pairs=0, worst=nothing)
    hps = normalize_tree_data(bst.halfplanes,sol.scaling,sol.translation;hps=true)
    fbs = [normalize_tree_data(f,sol.scaling,sol.translation) for f in bst.feedbacks]
    nout = size(fbs[1],2)
    lims = isempty(bst.clipping) ? [fill(-Inf,nout) fill(Inf,nout)] : bst.clipping
    lims = [ifelse(abs(l) ≥ 1e29, sign(l)*Inf, l) for l in lims]

    # Normalized region constraints
    regA = [cr.Ath ./ norm.(eachcol(cr.Ath))' for cr in CRs]
    regb = [cr.bth ./ norm.(eachcol(cr.Ath)) for cr in CRs]
    nc_max = bst.depth + maximum(length(b) for b in regb) + 3
    N = length(bst.hp_list)

    data = TreeCertData(bst, CRs, hps, fbs, lims, regA, regb, eps, tol)

    nt = Threads.nthreads()
    wss = [setup_daqp_workspace(nth, nc_max) for _ in 1:nt]
    # Split the first levels of the tree into subtrees that are certified in parallel
    root = is_mirrored ? (-Float64.((1:nth) .== bst.mirror_id)[:,:], zeros(1)) : (zeros(nth,0), zeros(0))
    nodes = [(1, root..., collect(1:length(CRs)))]
    while nt > 1 && length(nodes) < 8nt && any(n->n[1] ≤ N, nodes)
        nodes = reduce(vcat, [n[1] > N ? [n] : collect(split_node(data,n,wss[1])) for n in nodes])
    end
    results = Vector{Any}(undef,length(nodes))
    pool = Channel{Int}(nt); foreach(k->put!(pool,k), 1:nt)
    Threads.@threads for i in eachindex(nodes)
        k = take!(pool)
        results[i] = certify_subtree(data, nodes[i], wss[k])
        put!(pool,k)
    end
    foreach(ws->DAQPBase.free_c_workspace(ws.p), wss)
    max_error, worst = results[argmax(first.(results))]
    n_leaves, n_pairs = sum(r[3] for r in results), sum(r[4] for r in results)

    if !isnothing(worst)
        # Chebyshev ball of the intersection of the leaf cell and the region with the largest error
        center, radius = cell_ball(data, worst.pathA, worst.pathb, worst.region)
        s = worst.region > length(sol.CRs) ? -1 : 1 # (mirrored region)
        worst = (leaf=worst.leaf, region=mod1(worst.region,length(sol.CRs)), output=worst.output,
                 θ=denormalize(s*worst.θ,sol.scaling,sol.translation),
                 center=denormalize(s*center,sol.scaling,sol.translation), radius=radius)
    end
    certified = max_error ≤ tol
    verbose > 0 && !certified && @warn "Binary search tree not certified: max error $max_error at $worst"
    return (max_error=max_error, certified=certified, n_leaves=n_leaves, n_pairs=n_pairs, worst=worst)
end
