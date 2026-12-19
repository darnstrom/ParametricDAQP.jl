struct BinarySearchTree
    halfplanes::Matrix{Float64}
    feedbacks::Vector{Matrix{Float64}}
    hp_list::Vector{Int}  # Halfplane of each internal node
    children::Vector{Int} # Children of internal node i: children[2i-1] if above the halfplane, otherwise children[2i]
                          # (child c > length(hp_list) is a leaf with feedback c-length(hp_list))
    depth::Int
    duals::Vector{Matrix{Float64}}
    clipping::Matrix{Float64}
end

# Collect the unique halfplanes a'θ ≤ b that are facets of the regions. reg2hp[i][h] is the sign with which
# halfplane h appears in region i. Two facets give the same halfplane if [a;b] are equal up to sign and tol.
# (tol should be small: different halfplanes can be close, while copies only differ by rounding errors.)
# Candidates are found by sorting on |sum([a;b])|, which is independent of the sign and differs
# by at most length([a;b])*tol for equal halfplanes.
function get_halfplanes(CRs; tol=1e-8)
    nreg = length(CRs)
    nreg == 0 && return nothing
    dim = size(CRs[1].Ath, 1) + 1

    # Collect facets (except for the bounds on θ)
    facets, facet2reg = Vector{Float64}[], Int[]
    for (reg_id, cr) in enumerate(CRs), i in 1:size(cr.Ath, 2)
        a, b = view(cr.Ath, :, i), cr.bth[i]
        nnz = count(x->abs(x) > tol, a)
        (nnz == 0 || (nnz == 1 && abs(b-1) ≤ tol)) && continue
        push!(facets, [a; b])
        push!(facet2reg, reg_id)
    end

    # Group the facets by comparing with the representatives that are within the window
    key = [abs(sum(f)) for f in facets]
    rep = collect(1:length(facets)) # representative of each facet
    active = Int[]
    for i in sortperm(key)
        filter!(r -> key[i]-key[r] ≤ dim*tol, active)
        k = findfirst(active) do r
            f,g = facets[i],facets[r]
            all(abs(f[l]-g[l]) ≤ tol for l in 1:dim) || all(abs(f[l]+g[l]) ≤ tol for l in 1:dim)
        end
        isnothing(k) ? push!(active, i) : (rep[i] = active[k])
    end

    # Number the halfplanes in order of first appearance
    hp_ids = zeros(Int, length(facets)) # (indexed by representative)
    hps = Vector{Float64}[]
    reg2hp = [Dict{Int, Int}() for _ in 1:nreg]
    for (i,f) in enumerate(facets)
        if hp_ids[rep[i]] == 0
            push!(hps, f .* sign(f[findfirst(x->abs(x) > tol, f)]))
            hp_ids[rep[i]] = length(hps)
        end
        h = hp_ids[rep[i]]
        reg2hp[facet2reg[i]][h] = @views dot(f[1:end-1], hps[h][1:end-1]) > 0 ? 1 : -1
    end
    return hcat(hps...), reg2hp
end


# Remove halfplanes that have regions on both sides that all have the same feedback.
# Halfplanes with regions on only one side are kept: they are normally on the boundary of the feasible set,
# but can also be a copy of another halfplane that was not recognized as such (and are then needed).
function separating_halfplanes(hps, reg2hp, fb_ids)
    nh = size(hps,2)
    fbs_of_hp, signs_of_hp = [Set{Int}() for _ in 1:nh], [Set{Int}() for _ in 1:nh]
    for (i,r2h) in enumerate(reg2hp), (h,sgn) in r2h
        push!(fbs_of_hp[h], fb_ids[i])
        push!(signs_of_hp[h], sgn)
    end
    keep = findall(h -> length(fbs_of_hp[h]) ≥ 2 || length(signs_of_hp[h]) == 1, 1:nh)
    old2new = Dict(h => k for (k,h) in enumerate(keep))
    new_reg2hp = [Dict(old2new[h] => sgn for (h,sgn) in r2h if haskey(old2new,h)) for r2h in reg2hp]
    return hps[:,keep], new_reg2hp
end

function merge_saturated(fbs, fb_ids, lims; tol=1e-5)
    key2id = Dict{Vector{Int},Int}()
    new_fbs, old2new = Matrix{Float64}[], zeros(Int,length(fbs))
    for (k,f) in enumerate(fbs)
        if is_saturated(f, lims; tol)
            key = [abs(f[end,j]-lims[j,2]) ≤ tol ? 1 : -1 for j in 1:size(f,2)]
            old2new[k] = get!(key2id, key) do
                fsat = zeros(size(f)); fsat[end,:] = [key[j] == 1 ? lims[j,2] : lims[j,1] for j in 1:size(f,2)]
                push!(new_fbs, fsat)
                length(new_fbs)
            end
        else
            push!(new_fbs, f)
            old2new[k] = length(new_fbs)
        end
    end
    return new_fbs, old2new[fb_ids]
end

# Group the regions by feedback: two feedbacks are the same if ‖z_i-z_j‖∞ ≤ tol (with transitivity).
# (Rounding to a grid with spacing tol would split identical feedbacks that lie close to a grid line.)
# Candidates are found by sorting on sum(z), which differs by at most length(z)*tol for equal feedbacks.
function get_feedbacks(CRs; tol=1e-5)
    isempty(CRs) && return nothing
    n = length(CRs)
    s = [sum(cr.z) for cr in CRs]
    order = sortperm(s)
    window = length(CRs[1].z)*tol

    parent = collect(1:n)
    find(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    for (k,i) in enumerate(order)
        for l in k-1:-1:1
            j = order[l]
            s[i]-s[j] > window && break
            norm(CRs[i].z-CRs[j].z,Inf) ≤ tol && (parent[find(i)] = find(j))
        end
    end

    # Number the feedbacks in order of first appearance, represented by the first region
    root2id = Dict{Int,Int}()
    Z = Matrix{Float64}[]
    ids = Vector{Int}(undef,n)
    for i in 1:n
        ids[i] = get!(root2id, find(i)) do
            push!(Z, CRs[i].z)
            length(Z)
        end
    end
    return Z, ids
end

# Bounding box and Chebyshev center of each region (2n_θ+1 LPs per region), used to decide
# classifications without solving LPs
function region_boxes(CRs)
    nth = size(CRs[1].Ath,1)
    boxes = Vector{NTuple{2,Vector{Float64}}}(undef,length(CRs))
    centers = Vector{Vector{Float64}}(undef,length(CRs))
    radii = zeros(length(CRs))
    c = zeros(nth)
    for (i,cr) in enumerate(CRs)
        lo, hi = fill(-Inf,nth), fill(Inf,nth)
        A, bu = Matrix(cr.Ath'), cr.bth
        bl, sense = fill(-1e30,length(bu)+1), zeros(Cint,length(bu)+1)
        for d in 1:nth, s in (1,-1)
            c .= 0; c[d] = s
            x,_,exitflag,_ = DAQPBase.linprog(c,A,bu,bl[1:end-1],sense[1:end-1])
            exitflag == 1 || continue
            s == 1 ? (lo[d] = x[d]) : (hi[d] = x[d])
        end
        boxes[i] = (lo,hi)
        # Chebyshev center: max r s.t. Aθ + r‖aᵢ‖ ≤ b, r ≤ 1
        Ac = [A [norm(view(A,k,:)) for k in 1:size(A,1)]; zeros(1,nth) 1.0]
        x,_,exitflag,_ = DAQPBase.linprog([zeros(nth);-1.0],Ac,[bu;1.0],bl,sense)
        centers[i], radii[i] = exitflag == 1 ? (x[1:nth], x[end]) : (zeros(0), 0.0)
    end
    return (boxes=boxes, centers=centers, radii=radii)
end

# Classify the regions w.r.t. the halfplanes a'θ ≤ b (each region shrunk by eps_gap):
#   nregs[j][i]: region i has points with a'θ ≥ b + eps_gap
#   pregs[j][i]: region i has points with a'θ ≤ b - eps_gap
# Each case is decided by an LP, unless it can be decided beforehand by
#   - the bounding box of the region (infeasible, with a margin since the box is computed by LPs),
#   - the Chebyshev center of the region, the point stored in the region, or a point found by an
#     LP for the parent node (feasible).
#   - the classification of the full regions, if given in full_class=(nregs,pregs) (infeasible: a set that
#     is proven to be empty remains empty when branches are added).
# The regions are classified in parallel, with one workspace in wss per thread.
function classify_regions(CRs,hps, reg2hp, wss; reg_ids = nothing, hp_ids = nothing, branches = nothing, verbose=1,
        boxes = nothing, witnesses = nothing, collect_witnesses = false,
        full_class = nothing, min_parallel_work = 5000)
    wss isa AbstractVector || (wss = [wss])
    eps_gap=1e-8+1e-12
    reg_ids = isnothing(reg_ids) ?  (1:length(CRs)) : findall(reg_ids)
    isnothing(hp_ids) && (hp_ids = 1:size(hps,2))
    nth, nh = size(hps,1)-1, length(hp_ids)
    nR = length(CRs)
    # Results for the regions in reg_ids (Bool instead of bits => no data races between threads)
    pos = zeros(Int,nR); pos[reg_ids] = 1:length(reg_ids)
    nmat, pmat = zeros(Bool,nh,length(reg_ids)), zeros(Bool,nh,length(reg_ids))
    # Points that show that a region has points on a side of a halfplane (and within the branches)
    wn = collect_witnesses ? fill(NaN,nth,nh,length(reg_ids)) : nothing
    wp = collect_witnesses ? fill(NaN,nth,nh,length(reg_ids)) : nothing

    # If the workspace cannot fit all branches, only the most recent ones are used (gives a conservative classification)
    nbr = isnothing(branches) ? 0 : min(length(branches), size(wss[1].A,2)-1-maximum(length(CRs[i].bth) for i in reg_ids;init=0))
    nw = (length(reg_ids)*nh ≥ min_parallel_work) ? length(wss) : 1
    for ws in wss[1:nw], i = 1:nbr
        (hid,hsign) = branches[end-nbr+i]
        @views ws.A[:,1+i] .= hsign.*hps[1:nth,hid]
        ws.b[1+i] = hsign*hps[end,hid]-eps_gap
    end

    prog = Progress(length(reg_ids); enabled = (verbose >= 2), desc="Presplitting")
    if nw == 1
        for i in reg_ids
            classify_region!(nmat,pmat,i,wss[1],CRs,hps,reg2hp,hp_ids,nbr,branches,boxes,eps_gap,
                             witnesses,wn,wp,pos[i],full_class)
            next!(prog)
        end
    else
        chunks = collect(Iterators.partition(reg_ids, max(1,cld(length(reg_ids),8nw))))
        pool = Channel{Int}(nw); foreach(k->put!(pool,k), 1:nw)
        Threads.@threads :dynamic for chunk in chunks
            k = take!(pool)
            for i in chunk
                classify_region!(nmat,pmat,i,wss[k],CRs,hps,reg2hp,hp_ids,nbr,branches,boxes,eps_gap,
                                 witnesses,wn,wp,pos[i],full_class)
                next!(prog)
            end
            put!(pool,k)
        end
    end
    finish!(prog)
    nregs, pregs = [falses(nR) for _ in 1:nh], [falses(nR) for _ in 1:nh]
    for j in 1:nh
        nregs[j][reg_ids] = view(nmat,j,:)
        pregs[j][reg_ids] = view(pmat,j,:)
    end
    collect_witnesses || return nregs, pregs
    return nregs, pregs, (wn=wn, wp=wp, pos=pos)
end

function classify_region!(nmat,pmat,i,ws,CRs,hps,reg2hp,hp_ids,nbr,branches,boxes,eps_gap,
                          witnesses=nothing,wn=nothing,wp=nothing,k=0,full_class=nothing)
    box_tol = 1e-6
    nth = size(hps,1)-1
    mi = length(CRs[i].bth)
    ws.A[:,1+nbr+1:1+nbr+mi] = CRs[i].Ath
    ws.b[1+nbr+1:1+nbr+mi] = CRs[i].bth .-eps_gap
    m = 1+nbr+mi

    # Points inside the region (shrunk) and the branches decide feasible cases without LPs.
    # (Without branches, the point of the region is used as in earlier versions)
    th = CRs[i].th
    th_inside = !isnothing(branches) && is_inside(th,ws,m)
    ct = isnothing(boxes) ? th : boxes.centers[i]
    ct_inside = !isnothing(boxes) && boxes.radii[i] > eps_gap && is_inside(ct,ws,m)
    w = isnothing(witnesses) ? th : get(witnesses,i,th)
    w_inside = !isnothing(witnesses) && haskey(witnesses,i) && is_inside(w,ws,m;tol=1e-10)

    for (j,hj) in enumerate(hp_ids)
        # First check if the hp is a facet of the region
        asign = get(reg2hp[i], hj, nothing)
        if !isnothing(asign) # hp is a facet of the region
            if asign == 1
                pmat[j,k] = true
            else
                nmat[j,k] = true
            end
            continue
        end
        a, b = view(hps,1:nth,hj), hps[end,hj]

        # Cases that are infeasible
        neg_possible, pos_possible = true, true
        if !isnothing(full_class) && hj ≤ length(full_class[1]) # (cuts are not classified beforehand)
            neg_possible, pos_possible = full_class[1][hj][i], full_class[2][hj][i]
        end
        if !isnothing(boxes) && (neg_possible || pos_possible)
            lo,hi = boxes.boxes[i]
            amax, amin = 0.0, 0.0
            for d in 1:nth
                amax += max(a[d]*lo[d],a[d]*hi[d])
                amin += min(a[d]*lo[d],a[d]*hi[d])
            end
            amax < b + eps_gap - box_tol && (neg_possible = false)
            amin > b - eps_gap + box_tol && (pos_possible = false)
        end

        # Cases that are feasible
        slack = length(th) == nth ? dot(a,th)-b : NaN
        slack_ct = ct_inside ? dot(a,ct)-b : NaN
        slack_w = w_inside ? dot(a,w)-b : NaN
        neg_pt = (isnothing(branches) ? (slack > eps_gap ? th : nothing) : (th_inside && slack ≥ eps_gap ? th : nothing))
        isnothing(neg_pt) && slack_ct ≥ eps_gap && (neg_pt = ct)
        isnothing(neg_pt) && slack_w ≥ eps_gap && (neg_pt = w)
        pos_pt = (isnothing(branches) ? (slack < -eps_gap ? th : nothing) : (th_inside && slack ≤ -eps_gap ? th : nothing))
        isnothing(pos_pt) && slack_ct ≤ -eps_gap && (pos_pt = ct)
        isnothing(pos_pt) && slack_w ≤ -eps_gap && (pos_pt = w)

        # Negative
        if neg_possible
            @views ws.A[:,1] .= .-a
            ws.b[1] = -b-eps_gap
            if !isnothing(neg_pt) || is_nonempty(ws, m)
                nmat[j,k] = true
                isnothing(wn) || (wn[:,j,k] .= isnothing(neg_pt) ? daqp_point(ws.p,nth) : neg_pt)
            end
        end
        # Positive
        if pos_possible
            @views ws.A[:,1] .= a
            ws.b[1] = b-eps_gap
            if !isnothing(pos_pt) || is_nonempty(ws, m)
                pmat[j,k] = true
                isnothing(wp) || (wp[:,j,k] .= isnothing(pos_pt) ? daqp_point(ws.p,nth) : pos_pt)
            end
        end
    end
end

function daqp_point(p,n)
    dws = unsafe_load(Ptr{DAQPBase.Workspace}(p))
    return unsafe_wrap(Vector{Float64}, dws.u, n, own=false)
end

function is_inside(p,ws,m;tol=0.0)
    length(p) == size(ws.A,1) || return false
    for k in 2:m
        dot(view(ws.A,:,k),p) ≤ ws.b[k] + tol || return false
    end
    return true
end

# The n candidates with the lowest value of the criteria (or all that attain the minimum if n = 0)
function best_candidates(criteria,splits,ids,n)
    n == 0 && return reduce_candidates(criteria,splits,ids)
    vals = [criteria(s) for s in splits]
    best = partialsortperm(vals,1:min(n,length(vals)))
    return vals[best[1]],splits[best],ids[best]
end

function reduce_candidates(criteria,splits,ids)
    vals = [criteria(s) for s in splits]
    min_val = minimum(vals)
    min_ids = collect(Iterators.take(findall(==(min_val), vals), 20))
    return min_val,splits[min_ids],ids[min_ids]
end

# The halfplanes in hp_ids that have regions in reg_ids on both sides, with different feedbacks.
# Since the solution is continuous, only these are needed to separate the feedbacks in a node.
# (All of hp_ids is returned if there are no such halfplanes, which could happen due to numerics.)
function locally_separating(hp_ids, reg2hp, reg_ids, fb_ids)
    neg, pos = Dict{Int,Int}(), Dict{Int,Int}() # first feedback on each side of the halfplanes
    several = Set{Int}()                        # halfplanes with several feedbacks on one side
    for i in findall(reg_ids), (h,sgn) in reg2hp[i]
        get!(sgn == 1 ? pos : neg, h, fb_ids[i]) == fb_ids[i] || push!(several, h)
    end
    sep_ids = filter(h -> haskey(neg,h) && haskey(pos,h) && (neg[h] != pos[h] || h in several), hp_ids)
    return isempty(sep_ids) ? hp_ids : sep_ids
end

function get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions,ws,hp_ids_bit;balancing_level=0,boxes=nothing,
        witnesses=nothing, facet_regs=reg_ids, forced=0, fb_ids=nothing, n_candidates=20)
    no_wits = (Dict{Int,Vector{Float64}}(), Dict{Int,Vector{Float64}}())
    if forced > 0 # Split with a given halfplane
        nr,pr,wits = classify_regions(CRs,hps,reg2hp,ws;reg_ids,hp_ids=[forced],branches,verbose=0,
                                      boxes, witnesses, collect_witnesses=true, full_class=(nregs,pregs))
        wneg = Dict(i => wits.wn[:,1,wits.pos[i]] for i in findall(nr[1]) if !isnan(wits.wn[1,1,wits.pos[i]]))
        wpos = Dict(i => wits.wp[:,1,wits.pos[i]] for i in findall(pr[1]) if !isnan(wits.wp[1,1,wits.pos[i]]))
        return forced, (nr[1],pr[1]), (wneg,wpos)
    end
    fill!(hp_ids_bit,false)
    for i in findall(facet_regs) # (candidate halfplanes are the facets of these regions)
        for hp in reg2hp[i]
            hp_ids_bit[first(hp)] = true
        end
    end
    for b in branches
        hp_ids_bit[first(b)] = false
    end
    hp_ids = findall(hp_ids_bit)
    isnothing(fb_ids) || (hp_ids = locally_separating(hp_ids, reg2hp, reg_ids, fb_ids))

    splits = [(reg_ids .* nregs[i], reg_ids .* pregs[i]) for i in hp_ids]
    isempty(splits) && return hp_ids, (falses(0),falses(0)), no_wits

    # Use heuristic to find candidates
    if(length(branches) >= balancing_level || length(branches) == 0)
        min_val,splits,hp_ids = best_candidates(criterions[1],splits,hp_ids,length(branches) == 0 ? 0 : n_candidates)
    else
        min_val = Inf
    end
    if length(branches) > 0 && min_val > 1# Compute the actual split
        nr,pr,wits = classify_regions(CRs,hps,reg2hp,ws;reg_ids,hp_ids,branches,verbose=0,
                                      boxes, witnesses, collect_witnesses=true, full_class=(nregs,pregs))
        splits = tuple.(nr,pr)
        cls_hp_ids = hp_ids
        for c in criterions
            min_val,splits,hp_ids = reduce_candidates(c,splits,hp_ids)
            length(splits) == 1 && break
        end
        # Points in the regions of the two children (used in the classification of the children)
        j = findfirst(==(hp_ids[1]),cls_hp_ids)
        new_nregs, new_pregs = splits[1]
        wneg = Dict(i => wits.wn[:,j,wits.pos[i]] for i in findall(new_nregs) if !isnan(wits.wn[1,j,wits.pos[i]]))
        wpos = Dict(i => wits.wp[:,j,wits.pos[i]] for i in findall(new_pregs) if !isnan(wits.wp[1,j,wits.pos[i]]))
        return hp_ids[1], splits[1], (wneg, wpos)
    end
    return hp_ids[1], splits[1], no_wits
end

# min c'θ subject to A'θ ≤ b. Uses a tighter tolerance than DAQPBase.linprog, since the feasible set can be thin
function solve_lp(c, A, b)
    m = length(b)
    d = DAQPBase.Model()
    DAQPBase.settings(d, Dict(:primal_tol=>1e-9))
    exitflag,_ = DAQPBase.setup(d, zeros(0,0), c, Matrix(A'), b, fill(-1e30,m), zeros(Cint,m))
    exitflag < 0 && return zeros(0), exitflag
    x,_,exitflag,_ = DAQPBase.solve(d)
    return x, exitflag
end

function set_sing_tol(p,tol)
    d_work = unsafe_load(Ptr{DAQPBase.Workspace}(p))
    unsafe_store!(Ptr{Cdouble}(d_work.settings+fieldoffset(DAQPBase.DAQPSettings,14)),tol)
end

# Is {θ : a_k'θ ≤ b_k, k = 1,...,m} nonempty for the first m constraints in the workspace ws?
# For thin sets, DAQP can incorrectly report that the set is empty. Therefore, it is only seen as empty if
# this is proven by the multipliers (Farkas' lemma), after trying different tolerances. If no solve is
# conclusive, the set is seen as nonempty: this can give superfluous nodes, but not incorrect trees.
function is_nonempty(ws, m)
    nonempty, conclusive = false, false
    for (k,sing_tol) in enumerate((1e-15,1e-9,1e-12,1e-16))
        k > 1 && set_sing_tol(ws.p,sing_tol)
        unsafe_store!(Ptr{Cint}(ws.p+fieldoffset(DAQPBase.Workspace,3)),m)
        unsafe_store!(Ptr{Cint}(ws.p+fieldoffset(DAQPBase.Workspace,4)),0)
        exitflag = ccall((:daqp_ldp,DAQPBase.libdaqp), Int32, (Ptr{Cvoid},), ws.p)
        nonempty = exitflag == 1
        conclusive = nonempty || (exitflag == -1 && is_infeasibility_proven(ws))
        DAQPBase.reset(ws.p) # Clean workspace for the next solve
        if conclusive
            k > 1 && set_sing_tol(ws.p,1e-15)
            return nonempty
        end
    end
    set_sing_tol(ws.p,1e-15)
    return true
end

# With λ ≥ 0, all points in the set satisfy 0 ≤ b'λ - θ'(Aλ) ≤ b'λ + ‖θ‖‖Aλ‖, where ‖θ‖ ≤ √n_θ since θ ∈ [-1,1]
# => the set is empty if the right-hand side is negative
function is_infeasibility_proven(ws)
    d_work = unsafe_load(Ptr{DAQPBase.Workspace}(ws.p))
    nth, bλ, Aλ2 = size(ws.A,1), 0.0, 0.0
    for k in 1:d_work.n_active
        λ = max(unsafe_load(d_work.lam_star,k),0.0) # (can be slightly negative due to rounding)
        bλ += λ*ws.b[unsafe_load(d_work.WS,k)+1]
    end
    for i in 1:nth
        v = 0.0
        for k in 1:d_work.n_active
            v += max(unsafe_load(d_work.lam_star,k),0.0)*ws.A[i,unsafe_load(d_work.WS,k)+1]
        end
        Aλ2 += v^2
    end
    return bλ + sqrt(nth*Aλ2) < 0
end

function setup_daqp_workspace(n_theta, nc_max = 250)
    p=DAQPBase.setup_c_workspace(n_theta);
    A = Array{Float64}(undef,n_theta,nc_max);
    b = Array{Float64}(undef,nc_max);
    bl =-1e30*ones(nc_max)
    sense = zeros(Cint,nc_max)

    DAQPBase.init_c_workspace_ldp(p,A,b,bl,sense;max_radius=n_theta/2)
    d_work = unsafe_load(Ptr{DAQPBase.Workspace}(p));
    set_sing_tol(p,1e-15)
    # Should be much smaller than the gap (1e-8) used in the classification of regions
    unsafe_store!(Ptr{Cdouble}(d_work.settings+fieldoffset(DAQPBase.DAQPSettings,1)),1e-9); # primal_tol
    return (p=p,A=A,b=b,bl=bl,sense=sense)
end

function remove_redundant_hps(hp_list,hps)
    new_hp_ids = sort(unique(hp_list))
    hp_old2new = Dict(id => k for (k,id) in enumerate(new_hp_ids))
    return hps[:,new_hp_ids], [hp_old2new[id] for id in hp_list]
end

function fold_tree(hp_list,jump_list)
    # Convert the tree into a DAG where identical subtrees are shared and leaves are folded into their parents.
    # Returns the halfplanes and children of the internal nodes (numbered in BFS order from the root),
    # and the root (a leaf if the root > number of internal nodes)
    N = length(hp_list)
    canon = zeros(Int,N) # > 0: internal node, < 0: -feedback id
    nodes = NTuple{3,Int}[] # (hp, child above, child below)
    node_map = Dict{NTuple{3,Int},Int}()
    for i in N:-1:1 # children are always stored after their parent
        if jump_list[i] == 0
            canon[i] = -hp_list[i]
            continue
        end
        l,r = canon[i+jump_list[i]], canon[i+jump_list[i]+1]
        if l == r # Both branches lead to identical subtrees -> node is superfluous
            canon[i] = l
            continue
        end
        canon[i] = get!(node_map,(hp_list[i],l,r)) do
            push!(nodes,(hp_list[i],l,r))
            length(nodes)
        end
    end
    canon[1] < 0 && return Int[], Int[], -canon[1]

    # Number the internal nodes in BFS order
    new_id = zeros(Int,length(nodes))
    queue = [canon[1]]
    new_id[canon[1]] = 1
    k = 1
    while k <= length(queue)
        for c in nodes[queue[k]][2:3]
            if c > 0 && new_id[c] == 0
                push!(queue,c)
                new_id[c] = length(queue)
            end
        end
        k += 1
    end
    Nint = length(queue)
    ref(c) = c > 0 ? new_id[c] : Nint-c
    new_hp_list = [nodes[c][1] for c in queue]
    children = zeros(Int,2*Nint)
    for (k,c) in enumerate(queue)
        children[2k-1], children[2k] = ref(nodes[c][2]), ref(nodes[c][3])
    end
    return new_hp_list, children, 1
end

function get_duals(CRs,sol)
    fbs_dual = Matrix{Float64}[]
    for cr in CRs
        lam = zeros(size(cr.lam,1),length(sol.problem.norm_factors))
        lam[:,cr.AS] = cr.lam
        push!(fbs_dual,lam)
    end
    return [denormalize(f,sol.scaling,sol.translation) for f in fbs_dual]
end

"""
    bst = build_tree(sol; clipping=:auto, verbose=1, ...)

Build a binary search tree for the explicit solution `sol`.

With `clipping=true`, the outputs of the tree are clipped to their limits online. A node then becomes
a leaf as soon as one feedback gives the solution in all of its regions after clipping, i.e., regions
that are saturated at a limit only have to be separated from other regions if the clipped feedback
would not reach the limit. This often gives much smaller trees, and the tree is still exact.
With `clipping=:auto` (default), clipping is used if the outputs have limits.

In each node, the `n_candidates` most promising halfplanes are compared exactly. A larger number often
gives slightly fewer nodes, but takes longer. With `n_candidates=0`, only halfplanes that are tied for
being the most promising are compared.

With `max_error > 0`, the outputs of the tree are allowed to differ by at most `max_error` (in the
units of the outputs) from the solution. This can reduce the number of nodes significantly.

With `certify=true` (default), the error of the tree is certified with [`certify_tree`](@ref), and a
warning is given if the tree does not give the solution in `sol` (up to `max_error`).
"""
function build_tree(sol::Solution; daqp_settings = nothing, verbose=1, max_reals=1e12,
        dual=false, clipping=:auto, balancing_level=0, hp_tol=1e-8, fb_tol=1e-5,
        certify=true, max_error=0.0, n_candidates=20)
    if sol.status != :Solved
        verbose > 0 && @warn "Cannot build binary search tree. Solution status: $(sol.status)"
        return nothing
    end
    if clipping == :auto
        lims = sol.problem.out_lims
        clipping = !dual && !isempty(sol.CRs) && !isempty(lims) &&
            size(lims,1) == size(sol.CRs[1].z,2) && any(abs.(lims) .< 1e29)
    end
    if dual && max_error > 0
        @warn "max_error is not supported when dual variables are included and is set to 0"
        max_error = 0.0
    end
    verbose > 0 && @info "Building binary search tree"

    CRs = sol.CRs
    lims = clipping ? sol.problem.out_lims : zeros(0,2)

    if(length(CRs) == 1) # Single region => can directly return
        zlims = clipping ? sol.problem.out_lims : zeros(0,2)
        dim = size(CRs[1].Ath, 1) + 1
        return BinarySearchTree(zeros(0,dim),[CRs[1].z],Int[],Int[],0,Matrix{Float64}[], zlims)
    end
    # Get halfplanes and feedbacks
    hps,reg2hp = get_halfplanes(CRs;tol=hp_tol)
    fbs, fb_ids = get_feedbacks(CRs;tol=fb_tol)

    # With clipping, feedbacks where all outputs are saturated are replaced by the exact limits, and
    # feedbacks that are saturated at the same limits are merged (they can otherwise differ slightly)
    clipping && ((fbs, fb_ids) = merge_saturated(fbs, fb_ids, lims; tol=fb_tol))

    # Only halfplanes that are facets of regions with different feedbacks are needed to separate the
    # feedbacks (a path between two regions with different feedbacks crosses such a facet)
    hps, reg2hp = separating_halfplanes(hps, reg2hp, fb_ids)

    nfbs,Nr = length(fbs),length(CRs)
    # With clipping, regions where all outputs are saturated do not need to be separated from regions
    # with other feedbacks, as long as the clipped feedback of the leaf gives the saturated value
    saturated_fb = clipping ? [is_saturated(f,lims) for f in fbs] : falses(nfbs)
    prim_ids = [saturated_fb[fb_ids[i]] ? 0 : fb_ids[i] for i in 1:Nr]
    unsat_regs = BitVector(prim_ids .> 0)
    # With clipping, only the facets of unsaturated regions are used for splitting as long as there
    # are several unsaturated feedbacks in a node (saturated regions are then rarely the reason to split)
    function facet_regions(reg_ids)
        clipping || return reg_ids
        length(unique(prim_ids[reg_ids .& unsat_regs])) ≥ 2 || return reg_ids
        return reg_ids .& unsat_regs
    end
    # Approximate number of real numbers
    n_reals = length(hps) + nfbs*length(fbs[1])
    dual && (n_reals += Nr*(sol.problem.n_theta+1)*length(sol.problem.norm_factors))
    if n_reals > max_reals
        verbose > 0 && @warn "Memory limit for real numbers (n_reals = $n_reals, max_reals = $max_reals) reached"
        return nothing
    end

    nc_max = max(250,2*maximum(length(cr.bth) for cr in CRs)+1)
    ws = [setup_daqp_workspace(sol.problem.n_theta, nc_max) for _ in 1:Threads.nthreads()]

    # Do initial classification
    boxes = region_boxes(CRs)
    nregs,pregs = classify_regions(CRs,hps,reg2hp,ws;verbose,boxes)

    function get_extream_fbs(splits::Tuple{BitVector,BitVector}, fb_ids, seen_buffer, extreama)
        s_left, s_right = splits

        l_count = count_unique_ids(s_left, fb_ids, seen_buffer)
        r_count = count_unique_ids(s_right, fb_ids, seen_buffer)
        return extreama(l_count, r_count)
    end

    function count_unique_ids(bits, fb_ids, seen_buffer)
        fill!(seen_buffer, false)
        @inbounds for i in findall(bits)
            fb_ids[i] > 0 && (seen_buffer[fb_ids[i]] = true)
        end
        return sum(seen_buffer)
    end

    # Buffers and criteria for each thread (nodes are split in parallel)
    function get_criterions()
        seen_buffer = [false for _ in 1:length(fbs)]
        main_criterion = (Nr == nfbs && !clipping) ? s->max(sum.(s)...) : s->get_extream_fbs(s,prim_ids,seen_buffer,max)
        clipping && return [main_criterion,
                            s->get_extream_fbs(s,fb_ids,seen_buffer,max),
                            s->sum(s[1] .& s[2]),
                            s->max(sum.(s)...)]
        return dual ? [x->max(sum.(x)...)] :  [main_criterion,
                                               s->sum(s[1] .& s[2]),
                                               s->max(sum.(s)...),
                                               s->get_extream_fbs(s,fb_ids,seen_buffer,min)]
    end
    nt = length(ws)
    criterions_t = [get_criterions() for _ in 1:nt]
    hp_ids_bit_t = [falses(size(hps,2)) for _ in 1:nt]

    get_fbid = s->Set{Int}(fb_ids[s])
    Nhp0 = size(hps,2) # (halfplanes after this are cuts for clipping)

    # Feedback that is compatible with all regions in a cell, or 0 if there is none.
    # Region i is compatible with feedback F if, for each output, its law equals that of F or
    #  - it is saturated at a limit that the output of F reaches in the intersection of the cell and region i
    #    (with clipping), or
    #  - the output of F differs by at most max_error in the intersection of the cell and region i.
    # If there is a single unsaturated feedback F and it is only incompatible since its output k does
    # not reach the limit of a saturated region, the halfplane "output k of F at the limit" is also
    # returned: it separates the part of the region where clipping F is exact.
    function compatible_feedback(regs, cell, wits)
        (clipping || max_error > 0) || return 0, nothing
        ids = findall(regs)
        cands = sort(unique(fb_ids[ids]), by = f->-count(==(f),view(fb_ids,ids)))
        nth, nz = size(hps,1)-1, size(fbs[1],2)
        Acell = reduce(hcat,[sgn*hps[1:nth,h] for (h,sgn) in cell]; init=zeros(nth,0))
        bcell = Float64[sgn*hps[end,h] for (h,sgn) in cell]
        function lp_min(c,i) # min c'θ over cell ∩ region i
            x,exitflag = solve_lp(c, [Acell CRs[i].Ath], [bcell; CRs[i].bth])
            return exitflag == 1 ? dot(c,x) : Inf
        end
        # Returns (is output k compatible?, cut)
        function compatible_output(F,i,k,tol)
            G = CRs[i].z
            norm(F[:,k]-G[:,k],Inf) ≤ fb_tol && return true, nothing
            if clipping && norm(G[1:end-1,k],Inf) ≤ fb_tol
                if abs(G[end,k]-lims[k,2]) ≤ fb_tol # upper limit
                    lp_min(F[1:end-1,k],i) + F[end,k] ≥ lims[k,2] - max(1e-8,tol) && return true, nothing
                    # cut: F_k'θ ≥ upper  <=>  -F_k'θ ≤ F_end - upper
                    return false, [-F[1:end-1,k]; F[end,k]-lims[k,2]]
                elseif abs(G[end,k]-lims[k,1]) ≤ fb_tol # lower limit
                    -lp_min(-F[1:end-1,k],i) + F[end,k] ≤ lims[k,1] + max(1e-8,tol) && return true, nothing
                    # cut: F_k'θ ≤ lower
                    return false, [F[1:end-1,k]; lims[k,1]-F[end,k]]
                end
            end
            tol > 0 || return false, nothing
            d = F[:,k]-G[:,k]
            return -lp_min(-d[1:end-1],i) + d[end] ≤ tol && lp_min(d[1:end-1],i) + d[end] ≥ -tol, nothing
        end
        function is_compatible(fid,tol)
            for i in ids, k in 1:nz
                fb_ids[i] == fid && continue
                ok, cut = compatible_output(fbs[fid],i,k,tol)
                ok || return false, cut
            end
            return true, nothing
        end

        if max_error > 0
            # Discard feedbacks with too large error at known points in the regions before solving LPs
            lo, hi = clipping ? (lims[:,1], lims[:,2]) : (fill(-Inf,nz), fill(Inf,nz))
            pts = [([wits[i];1.0], CRs[i].z'*[wits[i];1.0]) for i in ids if haskey(wits,i)]
            ncheck = 0
            for fid in cands
                all(norm(clamp.(fbs[fid]'*θ,lo,hi)-z,Inf) ≤ max_error for (θ,z) in pts) || continue
                first(is_compatible(fid,max_error)) && return fid, nothing
                (ncheck += 1) == 8 && break
            end
        end
        (!clipping || length(cands) > 4) && return 0, nothing
        single_unsat = length(unique(filter(>(0),prim_ids[ids]))) == 1
        for fid in cands
            ok, cut = is_compatible(fid,0.0)
            ok && return fid, nothing
            single_unsat && !saturated_fb[fid] && return 0, cut # (cut for the unsaturated feedback)
        end
        return 0, nothing
    end
    # compatible_feedback for the child on a given side (1: above, 2: below) of the split of a node
    function check_leaf(split, branches, side)
        hp_id, regs, wits = split
        (isempty(hp_id) || length(get_fbid(regs[side])) ≤ 1) && return 0, nothing
        return compatible_feedback(regs[side], branches ∪ [(hp_id, side == 1 ? -1 : 1)], wits[side])
    end
    # Start exploration
    hp_list, jump_list = Int[0],Int[0]
    depth = 0
    U = [(trues(length(CRs)),[],1,Dict{Int,Vector{Float64}}(),0)]
    while !isempty(U)
        # Split a batch of nodes in parallel (DFS order, since the final layout is determined in fold_tree)
        batch = [pop!(U) for _ in 1:min(length(U), 4nt)]
        splits = Vector{Any}(undef,length(batch))
        if length(batch) == 1 || nt == 1 # (the classification of a single node is parallelized instead)
            for (b,(reg_ids, branches, _, witnesses, forced)) in enumerate(batch)
                splits[b] = get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions_t[1],ws,
                                      hp_ids_bit_t[1]; balancing_level, boxes, witnesses,
                                      facet_regs=facet_regions(reg_ids), forced, fb_ids, n_candidates)
            end
        else
            pool = Channel{Int}(nt); foreach(k->put!(pool,k), 1:nt)
            Threads.@threads :dynamic for b in eachindex(batch)
                k = take!(pool)
                reg_ids, branches, _, witnesses, forced = batch[b]
                splits[b] = get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions_t[k],ws[k],
                                      hp_ids_bit_t[k]; balancing_level, boxes, witnesses,
                                      facet_regs=facet_regions(reg_ids), forced, fb_ids, n_candidates)
                put!(pool,k)
            end
        end
        # Check in parallel if one feedback can be used for all regions in the new nodes
        leaf_checks = Matrix{Any}(undef,2,length(batch))
        Threads.@threads :dynamic for k in eachindex(leaf_checks)
            side, b = mod1(k,2), cld(k,2)
            leaf_checks[k] = check_leaf(splits[b], batch[b][2], side)
        end
        for (b, ((reg_ids, branches, self_id, _), split)) in enumerate(zip(batch, splits))
            hp_id, (new_nregs, new_pregs), (wneg, wpos) = split
            depth = max(depth,length(branches))
            verbose >= 2 && length(U) % 50 == 0 && print_tree_build(U,jump_list,depth)
            if isempty(hp_id) # Should never happen, but might due to numerics
                jump_list[self_id] = 0 # pointing at root node -> leaf
                hp_list[self_id] = first(get_fbid(reg_ids))
                @debug "Superfluous branch -> might be due to bad numerics"
                continue
            end

            # Update tree for current node
            next_id = length(hp_list)+1
            hp_list[self_id] = hp_id
            jump_list[self_id] = next_id-self_id

            # Make room for the two new nodes that are spawned
            push!(hp_list,0,0)
            push!(jump_list,0,0)

            # Spawn new nodes
            for (side,(new_regs,new_regs_comp,next, hp_sign, wits)) in enumerate([(new_nregs,new_pregs,next_id,-1,wneg), (new_pregs,new_nregs,next_id+1,1,wpos)])
                fb_cands = get_fbid(new_regs)
                if length(fb_cands) == 0
                    @debug "Empty region -> Defaulting to leaf node"
                    @debug "" min_val findall(new_nregs) findall(new_pregs) findall(reg_ids) branches
                    jump_list[next] = 0 # pointing at root node -> leaf
                    # Try to pick region that "disappeared", otherwise pick first region in parent
                    reg_id  = isempty(fb_cands) ? findfirst(reg_ids) : findfirst(reg_ids .* .!new_regs_comp)
                    hp_list[next] = fb_ids[reg_id]
                elseif length(fb_cands) == 1
                    jump_list[next] = 0 # pointing at root node -> leaf
                    hp_list[next] = first(fb_cands)
                else
                    new_branches = branches ∪ [(hp_id,hp_sign)]
                    fid, cut = leaf_checks[side,b]
                    if fid > 0
                        jump_list[next] = 0 # pointing at root node -> leaf
                        hp_list[next] = fid
                        continue
                    end
                    forced = 0
                    if !isnothing(cut) && !any(b->first(b) > Nhp0, new_branches) # (one cut per path)
                        cut ./= norm(cut[1:end-1])
                        hps = [hps cut]; forced = size(hps,2)
                        foreach(bits->push!(bits,false), hp_ids_bit_t)
                    end
                    push!(U,(new_regs, new_branches, next, wits, forced))
                end
            end
        end
    end

    verbose >= 2 && println("")
    hp_list,children,root = fold_tree(hp_list,jump_list)
    isempty(hp_list) && (fbs = fbs[[root]]) # Root is a leaf
    # Remove superfluous HPs
    hps,hp_list= remove_redundant_hps(hp_list,hps)
    # Remove feedbacks that are not used in any leaf
    if !dual && !isempty(hp_list)
        N = length(hp_list)
        used = sort(unique(c-N for c in children if c > N))
        old2new = Dict(fid => k for (k,fid) in enumerate(used))
        children = [c > N ? N+old2new[c-N] : c for c in children]
        fbs = fbs[used]
    end

    # Denormalize
    hps = denormalize(hps,sol.scaling,sol.translation;hps=true)
    fbs = [denormalize(f,sol.scaling,sol.translation) for f in fbs]

    # Extract dual variables
    fbs_dual = dual ?  get_duals(CRs,sol) : Matrix{Float64}[] # XXX sparse representation makes C-code messy...

    # Cleanup
    foreach(w->DAQPBase.free_c_workspace(w.p), ws)

    zlims = clipping ? sol.problem.out_lims : zeros(0,2)
    bst = BinarySearchTree(hps,fbs,hp_list,children,depth, fbs_dual, zlims)
    if certify
        cert = certify_tree(bst, sol; tol=max_error+1e-6, verbose=0)
        cert.certified || @warn "The binary search tree does not give the correct solution everywhere" cert.max_error cert.worst
    end
    return bst
end

function evaluate(bst::BinarySearchTree,θ)
    N = length(bst.hp_list)
    id =  1 # start in root note
    while id <= N
        hid = bst.hp_list[id]
        below = bst.halfplanes[1:end-1,hid]'*θ  ≤ bst.halfplanes[end,hid]
        id = bst.children[2id-1+below]
    end
    fid = id-N
    z = bst.feedbacks[fid]'*[θ;1]
    if(!isempty(bst.clipping))
        z = clamp.(z,bst.clipping[:,1],bst.clipping[:,2])
    end
    return z
end
