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

function get_halfplanes(CRs; tol=1e-5)
    nreg = length(CRs)
    nreg == 0 && return nothing

    dim = size(CRs[1].Ath, 1) + 1

    hp_map = Dict{NTuple{dim, Int}, Int}()
    hps = Vector{Vector{Float64}}()
    reg2hp = [Dict{Int, Int}() for _ in 1:nreg]

    # Reusable scratch buffer
    grid_buffer = Vector{Int}(undef, dim)

    for (reg_id, cr) in enumerate(CRs)
        Ath,bth = cr.Ath,cr.bth
        for i in 1:size(Ath, 2)
            a = @view Ath[:, i]
            b = bth[i]

            # Box bound check
            b == 1 && count(!iszero, a) == 1 && continue

            nz_id = findfirst(!iszero, a)
            isnothing(nz_id) && continue
            asign = sign(a[nz_id])

            # Fill buffer
            for j in 1:(dim-1)
                grid_buffer[j] = Int(floor((a[j] * asign) / tol))
            end
            grid_buffer[end] = Int(floor((b * asign) / tol))

            key = Tuple(grid_buffer)

            # Check if it exists
            hp_idx = get(hp_map, key, 0)

            if hp_idx == 0
                hp_idx = length(hps) + 1
                hp_map[key] = hp_idx

                hcand = vcat(a, b) .* asign
                push!(hps, hcand)
            end

            reg2hp[reg_id][hp_idx] = Int(asign)
        end
    end

    return hcat(hps...), reg2hp
end


function get_feedbacks(CRs; tol=1e-5)
    isempty(CRs) && return nothing

    z_length = prod(size(CRs[1].z))

    z_map = Dict{NTuple{z_length, Int}, Int}()
    Z = Matrix{Float64}[]
    ids = Int[]
    sizehint!(ids, length(CRs)) # Pre-allocate space for ids

    for cr in CRs
        z_grid_tuple = ntuple(i -> Int(floor(cr.z[i] / tol)), z_length)
        id = get(z_map, z_grid_tuple, 0)

        if id == 0 # New unique mapping found
            push!(Z, cr.z)
            id = length(Z)
            z_map[z_grid_tuple] = id
        end

        push!(ids, id)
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
# (Infeasibility is otherwise only concluded by an LP for the case at hand: reusing infeasibility
# from the classification of the full regions inside branches propagates LP inaccuracies.)
# The regions are classified in parallel, with one workspace in wss per thread.
function classify_regions(CRs,hps, reg2hp, wss; reg_ids = nothing, hp_ids = nothing, branches = nothing, verbose=1,
        boxes = nothing, witnesses = nothing, collect_witnesses = false,
        min_parallel_work = 5000)
    wss isa AbstractVector || (wss = [wss])
    eps_gap=1e-6+1e-12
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
                             witnesses,wn,wp,pos[i])
            next!(prog)
        end
    else
        chunks = collect(Iterators.partition(reg_ids, max(1,cld(length(reg_ids),8nw))))
        pool = Channel{Int}(nw); foreach(k->put!(pool,k), 1:nw)
        Threads.@threads :dynamic for chunk in chunks
            k = take!(pool)
            for i in chunk
                classify_region!(nmat,pmat,i,wss[k],CRs,hps,reg2hp,hp_ids,nbr,branches,boxes,eps_gap,
                                 witnesses,wn,wp,pos[i])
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
                          witnesses=nothing,wn=nothing,wp=nothing,k=0)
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
        if !isnothing(boxes)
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
            if !isnothing(neg_pt) || isfeasible(ws.p, m, 0)
                nmat[j,k] = true
                isnothing(wn) || (wn[:,j,k] .= isnothing(neg_pt) ? daqp_point(ws.p,nth) : neg_pt)
            end
        end
        # Positive
        if pos_possible
            @views ws.A[:,1] .= a
            ws.b[1] = b-eps_gap
            if !isnothing(pos_pt) || isfeasible(ws.p, m, 0)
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

function reduce_candidates(criteria,splits,ids)
    vals = [criteria(s) for s in splits]
    min_val = minimum(vals)
    min_ids = collect(Iterators.take(findall(==(min_val), vals), 20))
    return min_val,splits[min_ids],ids[min_ids]
end

function get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions,ws,hp_ids_bit;balancing_level=0,boxes=nothing,
        witnesses=nothing)
    no_wits = (Dict{Int,Vector{Float64}}(), Dict{Int,Vector{Float64}}())
    fill!(hp_ids_bit,false)
    for i in findall(reg_ids)
        for hp in reg2hp[i]
            hp_ids_bit[first(hp)] = true
        end
    end
    for b in branches
        hp_ids_bit[first(b)] = false
    end
    hp_ids = findall(hp_ids_bit)

    splits = [(reg_ids .* nregs[i], reg_ids .* pregs[i]) for i in hp_ids]
    isempty(splits) && return hp_ids, (falses(0),falses(0)), no_wits

    # Use heuristic to find candidates
    if(length(branches) >= balancing_level || length(branches) == 0)
        min_val,splits,hp_ids = reduce_candidates(criterions[1],splits,hp_ids)
    else
        min_val = Inf
    end
    if length(branches) > 0 && min_val > 1# Compute the actual split
        nr,pr,wits = classify_regions(CRs,hps,reg2hp,ws;reg_ids,hp_ids,branches,verbose=0,
                                      boxes, witnesses, collect_witnesses=true)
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

function setup_daqp_workspace(n_theta, nc_max = 250)
    p=DAQPBase.setup_c_workspace(n_theta);
    A = Array{Float64}(undef,n_theta,nc_max);
    b = Array{Float64}(undef,nc_max);
    bl =-1e30*ones(nc_max)
    sense = zeros(Cint,nc_max)

    DAQPBase.init_c_workspace_ldp(p,A,b,bl,sense;max_radius=n_theta/2)
    d_work = unsafe_load(Ptr{DAQPBase.Workspace}(p));
    unsafe_store!(Ptr{Cdouble}(d_work.settings+fieldoffset(DAQPBase.DAQPSettings,14)),1e-9); # sing_tol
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

With `clipping=true`, regions where all outputs are saturated at their limits are removed before the
tree is built, and the outputs of the tree are clipped to the limits online. This often gives much
smaller trees, but it is not exact for every problem. With `clipping=:auto` (default), a clipped tree
is built if the outputs have limits, and it is kept only if `certify_tree` certifies it (worst-case
error ≤ `clip_tol`); otherwise a tree without clipping is built.
"""
function build_tree(sol::Solution; daqp_settings = nothing, verbose=1, max_reals=1e12,
        dual=false, clipping=:auto, balancing_level=0, hp_tol = 1e-5, fb_tol=1e-5, clip_tol=1e-5)
    if sol.status != :Solved
        verbose > 0 && @warn "Cannot build binary search tree. Solution status: $(sol.status)"
        return nothing
    end
    if clipping == :auto
        lims = sol.problem.out_lims
        has_lims = !isempty(lims) && size(lims,1) == size(sol.CRs[1].z,2) && any(abs.(lims) .< 1e29)
        if !dual && has_lims
            bst = build_tree(sol; daqp_settings, verbose, max_reals, dual, clipping=true,
                             balancing_level, hp_tol, fb_tol)
            isnothing(bst) && return nothing
            cert = certify_tree(bst, sol; tol=clip_tol, verbose=0)
            cert.certified && return bst
            verbose > 0 && @info "Clipping is not exact for this problem (max error $(cert.max_error)), building tree without clipping"
        end
        clipping = false
    end
    verbose > 0 && @info "Building binary search tree"

    CRs = clipping ? get_unsaturated(sol.CRs; out_lims=sol.problem.out_lims) : sol.CRs

    if(length(CRs) == 1) # Single region => can directly return
        zlims = clipping ? sol.problem.out_lims : zeros(0,2)
        dim = size(CRs[1].Ath, 1) + 1
        return BinarySearchTree(zeros(0,dim),[CRs[1].z],Int[],Int[],0,Matrix{Float64}[], zlims)
    end
    # Get halfplanes and feedbacks
    hps,reg2hp = get_halfplanes(CRs;tol=hp_tol)
    fbs, fb_ids = get_feedbacks(CRs;tol=fb_tol)

    nfbs,Nr = length(fbs),length(CRs)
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
            seen_buffer[fb_ids[i]] = true
        end
        return sum(seen_buffer)
    end

    # Buffers and criteria for each thread (nodes are split in parallel)
    function get_criterions()
        seen_buffer = [false for _ in 1:length(fbs)]
        main_criterion = (Nr == nfbs) ? s->max(sum.(s)...) : s->get_extream_fbs(s,fb_ids,seen_buffer,max)
        return dual ? [x->max(sum.(x)...)] :  [main_criterion,
                                               s->sum(s[1] .& s[2]),
                                               s->max(sum.(s)...),
                                               s->get_extream_fbs(s,fb_ids,seen_buffer,min)]
    end
    nt = length(ws)
    criterions_t = [get_criterions() for _ in 1:nt]
    hp_ids_bit_t = [falses(size(hps,2)) for _ in 1:nt]

    get_fbid = s->Set{Int}(fb_ids[s])
    # Start exploration
    hp_list, jump_list = Int[0],Int[0]
    depth = 0
    U = [(trues(length(CRs)),[],1,Dict{Int,Vector{Float64}}())]
    while !isempty(U)
        # Split a batch of nodes in parallel (DFS order, since the final layout is determined in fold_tree)
        batch = [pop!(U) for _ in 1:min(length(U), 4nt)]
        splits = Vector{Any}(undef,length(batch))
        if length(batch) == 1 || nt == 1 # (the classification of a single node is parallelized instead)
            for (b,(reg_ids, branches, _, witnesses)) in enumerate(batch)
                splits[b] = get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions_t[1],ws,
                                      hp_ids_bit_t[1]; balancing_level, boxes, witnesses)
            end
        else
            pool = Channel{Int}(nt); foreach(k->put!(pool,k), 1:nt)
            Threads.@threads :dynamic for b in eachindex(batch)
                k = take!(pool)
                reg_ids, branches, _, witnesses = batch[b]
                splits[b] = get_split(CRs,hps,reg2hp,reg_ids,pregs,nregs,branches,criterions_t[k],ws[k],
                                      hp_ids_bit_t[k]; balancing_level, boxes, witnesses)
                put!(pool,k)
            end
        end
        for ((reg_ids, branches, self_id, _), split) in zip(batch, splits)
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
            for (new_regs,new_regs_comp,next, hp_sign, wits) in [(new_nregs,new_pregs,next_id,-1,wneg), (new_pregs,new_nregs,next_id+1,1,wpos)]
                fb_cands = get_fbid(new_regs)
                if length(fb_cands) == 0
                    @debug "Empty region -> Defaulting to leaf node"
                    @debug "" min_val findall(new_nregs) findall(new_pregs) findall(reg_ids) branches
                    jump_list[next] = 0 # pointing at root node -> leaf
                    # Try to pick region that "disappeared", otherwise pick first region in parent
                    reg_id  = isempty(fb_cands) ? findfirst(reg_ids) : findfirst(reg_ids .* .!new_regs_comp)
                    hp_list[next] = fb_ids[reg_id]
                elseif length(fb_cands) > 1
                    push!(U,(new_regs,branches ∪ [(hp_id,hp_sign)], next, wits))
                else
                    jump_list[next] = 0 # pointing at root node -> leaf
                    hp_list[next] = first(fb_cands)
                end
            end
        end
    end

    verbose >= 2 && println("")
    hp_list,children,root = fold_tree(hp_list,jump_list)
    isempty(hp_list) && (fbs = fbs[[root]]) # Root is a leaf
    # Remove superfluous HPs
    hps,hp_list= remove_redundant_hps(hp_list,hps)

    # Denormalize
    hps = denormalize(hps,sol.scaling,sol.translation;hps=true)
    fbs = [denormalize(f,sol.scaling,sol.translation) for f in fbs]

    # Extract dual variables
    fbs_dual = dual ?  get_duals(CRs,sol) : Matrix{Float64}[] # XXX sparse representation makes C-code messy...

    # Cleanup
    foreach(w->DAQPBase.free_c_workspace(w.p), ws)

    zlims = clipping ? sol.problem.out_lims : zeros(0,2)
    return BinarySearchTree(hps,fbs,hp_list,children,depth, fbs_dual, zlims)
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
