## Compression of binary search trees (used in codegen)
#
# 1) Halfplanes from control laws. The solution is continuous => neighboring regions have the same output on the
#    hyperplane that separates them, so [a;-b] is proportional to the difference between two rows of the feedbacks
#    (also if the facet-to-facet property does not hold). Two indices can then be stored instead of [a;b].
#    Halfplanes for which no accurate pair is found are stored explicitly => continuity is not a requirement.
# 2) Implicit children. One of the children of a node is, when possible, stored directly after the node.

# Control laws are numbered as: (f-1)*nz+k for output k of feedback f, followed by the constant laws given by the
# lower limits and, finally, the upper limits of the outputs.
function get_law(id, fbs, lims)
    nz, nf = size(fbs[1],2), length(fbs)
    id <= nf*nz && return fbs[cld(id,nz)][:,mod1(id,nz)]
    law = zeros(size(fbs[1],1))
    law[end] = lims[id-nf*nz]
    return law
end

# For each halfplane a'θ ≤ b in hps, find laws (i,j) such that a'θ ≤ b ⇔ law_i'[θ;1] ≤ law_j'[θ;1] (0 if there are none).
# candidates[h] contains pairs of feedbacks in fbs0 that are on different sides of halfplane h, and fb_map maps
# these to the feedbacks in fbs (0 if a feedback is not used in the tree).
# Everything is normalized (‖a‖ = 1 and θ ∈ [-1,1]) => tol bounds how far the hyperplane is moved.
# Pairs with nearly equal laws are sensitive to rounding: the hyperplane is moved by, approximately, at most
# amps[h]*eps when the laws are stored with precision eps. The least sensitive pair is selected.
function find_law_pairs(hps, candidates, fbs0, fb_map, fbs, lims; tol=1e-8)
    nz, nf, nh = size(fbs0[1],2), length(fbs), size(hps,2)
    pairs, amps = zeros(Int,2,nh), fill(Inf,nh)
    function law_id(f,k)
        fb_map[f] > 0 && return (fb_map[f]-1)*nz+k
        (isempty(lims) || norm(view(fbs0[f],1:size(hps,1)-1,k),Inf) > tol) && return 0
        side = findfirst(l->abs(fbs0[f][end,k]-lims[k,l]) ≤ tol, 1:2)
        return isnothing(side) ? 0 : nf*nz+(side-1)*nz+k
    end
    for h in 1:nh
        a, b = view(hps,1:size(hps,1)-1,h), hps[end,h]
        for (f,g) in candidates[h], k in 1:nz
            i, j = law_id(f,k), law_id(g,k)
            (i == 0 || j == 0) && continue
            li, lj = get_law(i,fbs,lims), get_law(j,fbs,lims)
            d = li-lj
            s = dot(view(d,1:length(a)),a)/dot(a,a)
            abs(s) < 1e-12 && continue
            err = (sum(abs(d[l]-s*a[l]) for l in eachindex(a)) + abs(d[end]+s*b))/abs(s)
            amp = (sum(abs,li)+sum(abs,lj))/abs(s)
            (err ≤ tol && amp < amps[h]) || continue
            amps[h] = amp
            pairs[:,h] = s > 0 ? [i,j] : [j,i]
        end
    end
    return pairs, amps
end

# Pairs of feedbacks on different sides of the halfplanes in hp_ids
function neighboring_feedbacks(hp_ids, reg2hp, fb_ids)
    sides = Dict(h => (Set{Int}(),Set{Int}()) for h in hp_ids)
    for (i,r2h) in enumerate(reg2hp), (h,sgn) in r2h
        haskey(sides,h) && push!(sides[h][sgn == 1 ? 1 : 2], fb_ids[i])
    end
    return [[(f,g) for f in sides[h][1] for g in sides[h][2] if f != g] for h in hp_ids]
end

# For each internal node: 1/2 if children[2i-1]/children[2i] can be stored directly after the node, otherwise 0.
# A node can only be stored directly after one of its parents => maximum matching between nodes and children.
# Since nodes have at most two children, it is optimal to first match children that only have one available parent.
function match_children(children)
    N = length(children)÷2
    parents = [Int[] for _ in 1:N]
    for i in 1:N, c in children[2i-1:2i]
        c <= N && push!(parents[c],i)
    end
    succ, matched, navail = zeros(Int,N), falses(N), length.(parents)
    queue, next = findall(==(1),navail), 1
    while true
        if !isempty(queue)
            c = pop!(queue)
        else
            while next <= N && (matched[next] || navail[next] == 0)
                next += 1
            end
            next > N && break
            c = next
        end
        (matched[c] || navail[c] == 0) && continue
        p = parents[c][findfirst(i->succ[i] == 0,parents[c])]
        succ[p] = children[2p-1] == c ? 1 : 2
        matched[c] = true
        for s in children[2p-1:2p] # p is no longer available for its other child
            (s > N || s == c) && continue
            navail[s] -= 1
            navail[s] == 1 && !matched[s] && push!(queue,s)
        end
    end
    return succ
end

# Store the tree as a sequence of integers, where a node is given by [4*halfplane+s, children...] (zero indexed), with
#   s = 0: the child above the halfplane is directly after the node, s = 1: the child below the halfplane is
#   s = 2: both children are given (first above, then below)
# A child is the position of a node, or (number of integers in the sequence) + feedback for leaves.
function tree_sequence(hp_list, children)
    N = length(hp_list)
    succ = match_children(children)
    has_pred = falses(N)
    for i in 1:N
        succ[i] > 0 && (has_pred[children[2i-2+succ[i]]] = true)
    end
    # The root has no parent => it starts the first chain
    order, pos, len = Int[], zeros(Int,N), 0
    for start in findall(!,has_pred)
        i = start
        while true
            push!(order,i)
            pos[i] = len
            len += succ[i] == 0 ? 3 : 2
            succ[i] == 0 && break
            i = children[2i-2+succ[i]]
        end
    end
    ref(c) = c > N ? len+c-N-1 : pos[c]
    seq = Int[]
    for i in order
        push!(seq, 4*(hp_list[i]-1) + (succ[i] == 0 ? 2 : succ[i]-1))
        succ[i] == 1 || push!(seq, ref(children[2i-1]))
        succ[i] == 2 || push!(seq, ref(children[2i]))
    end
    return seq
end

# Data that is stored in the generated code (all indices, except in hp_list, start from zero). The tree is given by
# sequence, or by hp_list and bst.children if sequence is empty. The first length(laws)÷2 halfplanes are given by laws.
function tree_data(bst::BinarySearchTree, compress, float_type, int_max)
    feedbacks, hp_list = reduce(hcat,bst.feedbacks), bst.hp_list
    data = (laws=Int[], halfplanes=bst.halfplanes, feedbacks=feedbacks, hp_list=hp_list, sequence=Int[])
    (compress == false || isempty(hp_list)) && return data

    # Only use laws if rounding errors, approximately, move the halfplane by less than 1e-4 for θ ∈ [-1,1]
    # (unknown types might have low precision => always store the halfplanes)
    max_amp = get(Dict("float"=>1e3, "double"=>1e6), float_type, 0.0)
    nlaws = size(feedbacks,2)
    used = (bst.hp_amps .<= max_amp) .& (nlaws+length(bst.clipping) <= int_max)
    laws = bst.hp_laws[:,used]
    limits = sort(unique(filter(>(nlaws),laws))) # Limits are stored as additional laws
    for id in limits
        feedbacks = [feedbacks get_law(id,bst.feedbacks,bst.clipping)]
    end
    laws = [id > nlaws ? nlaws+searchsortedfirst(limits,id)-1 : id-1 for id in laws]

    hp_list = invperm([findall(used);findall(!,used)])[hp_list]
    sequence = tree_sequence(hp_list,bst.children)
    maximum(sequence) > int_max && empty!(sequence) # Not worth using a larger integer type
    compressed = (laws=vec(laws), halfplanes=bst.halfplanes[:,.!used], feedbacks=feedbacks, hp_list=hp_list, sequence=sequence)

    # The code for evaluating compressed trees is ~250 bytes larger
    bytes(d) = (float_type == "double" ? 8 : 4)*(length(d.halfplanes)+length(d.feedbacks)) +
        (int_max > typemax(UInt16) ? 4 : 2)*(length(d.laws)+(isempty(d.sequence) ? 3*length(hp_list) : length(d.sequence)))
    return (compress == true || bytes(compressed)+250 < bytes(data)) ? compressed : data
end
