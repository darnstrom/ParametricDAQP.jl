## Stage-wise exploration, used by mpsolve when the mpQP contains stage_ids, or when stages are detected and the
## problem is not small
#
# Let stage_ids[i] be the stage of constraint i, and partition the variables accordingly: z = (z₁,...,z_N).
# The k:th tail problem is the mpQP in (zₖ,...,z_N) that has (θ,z₁,...,zₖ₋₁) as parameters. From the principle of
# optimality, an optimal active set of tail problem k consists of constraints that enter at stage k ("head")
# and an optimal active set of tail problem k+1. The active sets are, hence, built from the last stage to the
# first by combining heads with the active sets from the previous tail, where each combination is tested
# as in mpsolve. This is the idea in
#   M. Mönnigmann, "On the structure of the set of active sets in constrained linear quadratic
#   regulation", Automatica, 2019, and
#   R. Mitze, M. Mönnigmann, "A dynamic programming approach to solving constrained linear-quadratic
#   optimal control problems", Automatica, 2020,
# but formulated directly in terms of the mpQP (no time invariance is, for example, required).
# For MPC, (θ,z₁,...,zₖ₋₁) only enters a tail problem through a few linear combinations (e.g. the state at stage k),
# so the parameters can be reduced with an SVD.
# If the solution is symmetric (see symmetry.jl), so are the tail problems, and an active set is optimal if and only if
# the mirrored one is. Only one active set from each such pair is then considered.

# Stages of the variables (the lowest stage of the constraints that they are part of), and stages of the
# constraints (the highest stage of the variables that are part of them, which might differ from stage_ids).
# Any stage_ids give a valid partition => it affects the efficiency, but not which regions that are optimal.
function get_stages(A, stage_ids)
    m,n = size(A)
    nz = [abs(A[i,j]) > 1e-10*norm(view(A,i,:),Inf) for i in 1:m, j in 1:n]
    var_stages = [minimum(stage_ids[view(nz,:,j)]; init=maximum(stage_ids)) for j in 1:n]
    levels = sort(unique(var_stages))
    var_stages = [searchsortedfirst(levels,s) for s in var_stages]
    return var_stages, [maximum(var_stages[view(nz,i,:)]; init=0) for i in 1:m]
end

# Detect the stages of the constraints A*z ≤ b. In MPC, variables of earlier stages are part of more constraints. The
# variables are, hence, sorted by the number of (general) constraints that they are part of, where variables that are part
# of the same constraints have the same stage. The stage of a constraint is the last stage of its variables.
# Also returns if the stages are nested, i.e., if most general constraints involve all variables up to their stage, as for state
# constraints in MPC. Otherwise, it might be much slower to use the stages.
function detect_stages(A)
    m,n = size(A)
    tol = [1e-10*maximum(abs,view(A,i,:);init=0.0) for i in 1:m]
    nz = [abs(A[i,j]) > tol[i] for i in 1:m, j in 1:n]
    general = findall(i -> count(view(nz,i,:)) > 1, 1:m)
    nzg = nz[general,:]
    counts, counts_all = vec(sum(nzg,dims=1)), vec(sum(nz,dims=1)) # (bounds are only used to separate variables)
    var_stages, stage, prev = zeros(Int,n), 0, 0
    for j in sortperm(collect(zip(counts,counts_all)), rev=true) # (stable => the given order is used for ties)
        same = prev > 0 && counts[j] > 0 && counts_all[j] == counts_all[prev] && view(nzg,:,j) == view(nzg,:,prev)
        same || (stage += 1)
        var_stages[j], prev = stage, j
    end
    stage_ids = [maximum(var_stages[view(nz,i,:)]; init=0) for i in 1:m]
    n_nested = count(i -> count(view(nz,i,:)) == count(≤(stage_ids[i]),var_stages), general)
    return stage_ids, !isempty(general) && 2*n_nested ≥ length(general)
end

# Upper bounds on slack variables at the optimum, where a slack s is only part of the objective through its
# square and only relaxes constraints: s = the largest violation ≤ the largest possible violation
function slack_bounds(qp, Θ, solve)
    m,n = size(qp.A)
    nth = size(qp.B,2)
    bounds = Dict{Int,Float64}()
    for j in 1:n
        a = view(qp.A,:,j)
        is_slack = all(≤(0),a) && any(<(0),a) && qp.f[j] == 0 && iszero(view(qp.F,j,:)) &&
            all(i -> i == j || qp.H[i,j] == 0, 1:n)
        is_slack || continue
        hard = findall(iszero,a)
        bounds[j] = maximum(findall(<(0),a)) do i
            c = [qp.B[i,:]; -qp.A[i,:]]
            c[nth+j] = 0
            -(solve(c,hard) + qp.b[i])/-a[i]
        end
        bounds[j] = max(bounds[j],0.0)
    end
    return bounds
end

# Minimize c'(θ,z) subject to (some of) the constraints and θ ∈ Θ
function lifted_lp(c, qp, Θ, rows, zlb, zub)
    nth, n, nc = size(qp.B,2), size(qp.A,2), size(Θ.A,2)
    d = DAQPBase.Model()
    DAQPBase.settings(d, Dict(:primal_tol=>1e-9))
    A = [I(nth+n); -qp.B[rows,:] qp.A[rows,:]; Θ.A' zeros(nc,n)]
    bu, bl = [Θ.ub; zub; qp.b[rows]; Θ.b], [Θ.lb; zlb; fill(-1e30,length(rows)+nc)]
    exitflag,_ = DAQPBase.setup(d, zeros(0,0), c, Matrix{Float64}(A), bu, bl, zeros(Cint,length(bu)))
    exitflag < 0 && return NaN
    x,_,exitflag,_ = DAQPBase.solve(d)
    return exitflag == 1 ? dot(c,x) : -Inf
end

# Select rows of K (with full column rank) that are a basis and that have small variations. The variation of a
# row v is given by the function lower_bound, which computes min v'p over the possible parameters p.
# Returns the indices of these rows together with all (distinct) normalized rows and their bounds.
function select_rows(K, lower_bound)
    r = size(K,2)
    norms = [norm(v) for v in eachrow(K)]
    K = K[norms .> 1e-6*maximum(norms),:]
    K = reduce(vcat, (v/(norm(v)*sign(v[argmax(abs.(v))])))' for v in eachrow(K)) # (opposite rows become copies)
    K = K[unique(i -> round.(K[i,:],digits=9), axes(K,1)),:]
    lb, ub = lower_bound.(eachrow(K)), .-lower_bound.(eachrow(-K))
    R, ids = copy(K), Int[] # R: the part of the rows that is orthogonal to the selected rows
    for _ in 1:r
        k = argmax([norm(view(R,i,:))/max(ub[i]-lb[i],1e-9) for i in axes(R,1)])
        push!(ids,k)
        e = R[k,:]/norm(R[k,:])
        R -= (R*e)*e'
    end
    return ids, K, lb, ub
end

# Tail problem: the variables in J are optimized, and the variables in P are parameters. The parameters (θ,z_P)
# are reduced to the linear combinations V'(θ,z_P) that the problem depends on, with bounds from LPs.
# Returns nothing if these are unbounded
function tail_problem(qp, Θ, J, P, rows, zlb, zub)
    nth, n, m = size(qp.B,2), size(qp.A,2), size(qp.A,1)
    F, B = [qp.F[J,:] qp.H[J,P]], [qp.B[rows,:] -qp.A[rows,P]]
    S = svd([F;B])
    V = S.V[:, findall(>(1e-9*max(S.S[1],1e-12)), S.S)]
    isempty(V) && return nothing
    c = zeros(nth+n)
    function lower_bound(v) # min v'(θ,z_P)
        c .= 0; c[1:nth] = v[1:nth]; c[nth.+P] = v[nth+1:end]
        return lifted_lp(c,qp,Θ,1:m,zlb,zub)
    end
    lb, ub = lower_bound.(eachcol(V)), .-lower_bound.(eachcol(-V))
    all(x -> abs(x) < 1e15, [lb;ub]) || return nothing

    # Use other linear combinations if these give a tighter box (more candidates can then be discarded directly)
    ids, K, lbK, ubK = select_rows([F;B]*V, v -> lower_bound(V*v))
    T, lbT, ubT = K[ids,:], lbK[ids], ubK[ids]
    if sum(log, max.(ubT-lbT,1e-9)) - log(abs(det(T))) < sum(log, max.(ub-lb,1e-9))
        V, K, lb, ub = V/T, K/T, lbT, ubT
    end
    margin(l,u) = 1e-6*max.(u-l,1e-3)
    tail = (H=qp.H[J,J], f=qp.f[J], F=F*V, A=qp.A[rows,J], b=qp.b[rows], B=B*V)

    # Also limit the parameters with the bounds on K*p that are tighter than what is given by the box
    mid, width = K*(lb+ub)/2, abs.(K)*(ub-lb)/2
    iu, il = findall(ubK .< mid+0.999*width), findall(lbK .> mid-0.999*width)
    δ, δK = margin(lb,ub), margin(lbK,ubK)
    return tail, (A=[K[iu,:]; -K[il,:]]', b=[(ubK+δK)[iu]; (δK-lbK)[il]], lb=lb-δ, ub=ub+δ)
end

# Sets with at most nmax linearly independent rows of A
function head_sets(A, nmax)
    rows = axes(A,1)
    heads, current = [Int[]], [Int[]]
    for k in 1:min(nmax,length(rows))
        current = [[s;i] for s in current for i in rows if isempty(s) || i > s[end]]
        filter!(s -> rank(view(A,s,:)) == k, current)
        append!(heads,current)
    end
    return heads
end

# X ← X/S for a small positive definite S (BLAS calls for many small matrices scale poorly with threads).
# Returns false if S is singular
function solve_posdef!(X, S; tol=1e-14)
    for k in axes(S,1)
        S[k,k] > tol || return false
        for j in axes(S,1)
            j == k && continue
            c = S[k,j]/S[k,k]
            @views S[:,j] .-= c.*S[:,k]
            @views X[:,j] .-= c.*X[:,k]
        end
    end
    X ./= view(S,diagind(S))'
    return true
end

# Find the heads h for which the active set tail ∪ h is optimal in a region. These regions are stored in ws.F, and the
# active sets in found, together with the constraints that they can be degenerate with (if At is given).
# The tail is only factorized once, and its multipliers are updated for each h to discard most candidates directly.
function test_heads!(found, ws, prob, tail, heads, hrows, opts, At, never_active)
    K, d, nth = prob.AHinvA, prob.d, prob.n_theta
    C = cholesky(Symmetric(K[tail,tail]), check=false)
    issuccess(C) || return # LICQ is violated
    KinvK, Λ0 = C\K[tail,hrows], d[:,tail]/C # (the multipliers are -Λ'[θ;1])
    S, dh = K[hrows,hrows] - K[hrows,tail]*KinvK, d[:,hrows] - d[:,tail]*KinvK
    can_be_optimal(Λ) = !any(i -> is_box_infeasible(Λ,i,-Λ[end,i];nth), axes(Λ,2))
    for h in heads
        Λh = dh[:,h]
        solve_posdef!(Λh,S[h,h]) && can_be_optimal(Λh) || continue
        can_be_optimal(Λ0 - Λh*KinvK[:,h]') || continue

        ws.AS .= false; ws.AS[tail] .= true; ws.AS[hrows[h]] .= true
        ws.IS .= .!ws.AS
        ws.nAS = length(tail)+length(h)
        region = first(isoptimal(ws,prob,opts))
        isnothing(region) && continue
        push!(ws.F, region)
        push!(found, (copy(ws.intAS), isnothing(At) ? Int[] : touching_rows(ws, At, never_active)))
    end
end

# Constraints that are linearly dependent on the active constraints and that are active somewhere in the region
# that was last tested. Such constraints can be active together with AS in the next problem (which has more
# variables), but since LICQ is violated in this problem they are not part of any of its active sets. If T is such
# a degenerate active set, the multipliers can be selected such that they are zero outside a linearly independent
# T₀ ⊆ T, which is hence optimal in this problem, and the constraints in T \ T₀ are among the ones returned here.
function touching_rows(ws, At, never_active)
    AS, IS = findall(ws.AS), findall(ws.IS)
    (isempty(AS) || isempty(IS)) && return Int[]
    U, s, _ = svd(At[:,AS])
    U = U[:, s .> 1e-10*s[1]]
    E = At[:,IS]
    E -= U*(U'*E)
    rows = Int[]
    for (k,row) in enumerate(IS)
        (never_active[row] || norm(view(E,:,k)) > 1e-9) && continue
        i = ws.m0+ws.nAS+k
        a, b = ws.Ath[:,i], ws.bth[i]
        if ws.sense[i] == 4 # (constant slack)
            b ≤ 1e-9 && push!(rows,row)
            continue
        end
        # Is there a point in the region (without constraint i) where a'θ ≥ b?
        ws.Ath[:,i] .= .-a; ws.bth[i] = -b+1e-9
        if !is_box_infeasible(ws.Ath,i,ws.bth[i])
            ccall((:daqp_deactivate_constraints,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace)
            ccall((:reset_daqp_workspace,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace)
            isfeasible(ws.DAQP_workspace, ws.m, 0) && push!(rows,row)
            ws.nLPs += 1
        end
        ws.Ath[:,i] .= a; ws.bth[i] = b
    end
    return rows
end

# All sets that are given by extending AS with at most nmax of the constraints in rows
function extend_tails(ASs, nmax)
    tails = Dict{Vector{Int},Int}() # tail => number of added constraints
    for (AS,rows) in ASs
        exts = [Int[]]
        for n in 0:min(nmax,length(rows))
            n > 0 && (exts = [[e;i] for e in exts for i in rows if isempty(e) || i > e[end]])
            for e in exts
                tail = sort!([AS;e])
                tails[tail] = min(n, get(tails,tail,n))
            end
        end
    end
    return tails
end

# Find the optimal active sets that are given by tails (from the previous tail problem) ∪ heads, where the heads
# contain constraints in hrows, and Jh are the variables that are added compared with the previous problem
# max_work limits the number of tested sets + the number of solved LPs
function solve_stage(prob, Θ, A, tails, hrows, Jh, never_active, opts, tlimit; is_last=false, max_work=typemax(Int),
                     mirror=zeros(Int,size(A,1)))
    heads = head_sets(A[hrows,Jh], length(Jh))
    At = is_last ? nothing : permutedims(A ./ norm.(eachrow(A))) # (normalized rows)
    # LICQ requires that (number of added constraints) + length(head) ≤ length(Jh)
    # Only one of two mirrored active sets is needed => also only one of two mirrored heads if the tail is its own mirror
    hmirror = [something(findfirst(==(mirror[i]),hrows),0) for i in hrows]
    is_first(AS,mirror) = (other = mirror_AS(AS,mirror); isnothing(other) || AS ≤ other)
    half = filter(h -> is_first(h,hmirror), heads)
    items = [(tail, mirror_AS(tail,mirror) == tail ? half : heads, n) for (tail,n) in tails
             if is_first(tail,mirror) || !haskey(tails,mirror_AS(tail,mirror))]
    items = [(tail, view(hs,1:searchsortedlast(length.(hs),length(Jh)-n))) for (tail,hs,n) in items]
    region_limit = any(>(0),mirror) ? cld(opts.region_limit,2) : opts.region_limit

    nExplored = sum(length(hs) for (_,hs) in items)
    nExplored > max_work && return CriticalRegion[], Tuple{Vector{Int},Vector{Int}}[], (nLPs=0, nExplored=0, status=:WorkLimitReached)

    found = [Tuple{Vector{Int},Vector{Int}}[] for _ in items]
    regions = [CriticalRegion[] for _ in items] # (stored per item => the order does not depend on the threads)
    wss = [setup_workspace(Θ, size(A,1); opts) for _ in 1:Threads.nthreads()]
    next, nCR, work = Threads.Atomic{Int}(1), Threads.Atomic{Int}(0), Threads.Atomic{Int}(nExplored)
    Threads.@threads for ws in wss
        while time_ns() ≤ tlimit && !(is_last && nCR[] > region_limit) && work[] ≤ max_work
            c = Threads.atomic_add!(next,1)
            c ≤ length(items) || break
            nLPs0 = ws.nLPs
            ws.F = regions[c]
            test_heads!(found[c], ws, prob, items[c]..., hrows, opts, At, never_active)
            Threads.atomic_add!(nCR, length(found[c]))
            Threads.atomic_add!(work, ws.nLPs-nLPs0)
        end
    end
    status = next[] > length(items) ? :Solved : time_ns() > tlimit ? :TimeLimitReached :
        work[] > max_work ? :WorkLimitReached : :RegionLimitReached

    CRs, nLPs = reduce(vcat, regions), sum(ws.nLPs for ws in wss)
    foreach(ws -> DAQPBase.free_c_workspace(ws.DAQP_workspace), wss)
    return CRs, reduce(vcat,found), (nLPs=nLPs, nExplored=nExplored, status=status)
end

# Number of subsets with at most k of n elements
n_subsets(n,k) = sum(prod((n-i+1)/i for i in 1:j; init=1.0) for j in 0:min(n,k))

# Use parameters in [-1,1], and scale the variables and the constraints, since the tolerances otherwise depend on the units.
# (Only active sets are given by the tail problems => nothing has to be scaled back)
function scale_qp(qp, Θ)
    center, width = (Θ.lb+Θ.ub)/2, (Θ.ub-Θ.lb)/2
    sx = [h > 0 ? 1/sqrt(h) : 1.0 for h in diag(qp.H)]
    A = qp.A.*sx'
    sr = [(s = norm(a); s > 0 ? 1/s : 1.0) for a in eachrow(A)]
    return (H=sx.*qp.H.*sx', f=sx.*(qp.f+qp.F*center), F=sx.*qp.F.*width',
            A=sr.*A, b=sr.*(qp.b+qp.B*center), B=sr.*qp.B.*width')
end

# Returns nothing if the stage-wise exploration is not applicable. The status is WorkLimitReached if the number of tested
# sets + the number of solved LPs exceeds max_work.
# (qp has fields H,f,F,A,b,B, and prob is the corresponding normalized problem with parameters in Θn)
function stagewise_explicit(qp, Θ, prob::MPLDP, Θn, stage_ids; opts=Settings(), t0=time_ns(), max_work=typemax(Int),
                            mirror=nothing)
    tlimit = t0 + opts.time_limit*1e9
    m,n = size(qp.A)
    length(stage_ids) == m || throw(ArgumentError("stage_ids should have one element per constraint ($m)"))
    qp, Θ = scale_qp(qp, Θ), Θn
    var_stages, con_stages = get_stages(qp.A, stage_ids)
    N = maximum(var_stages)
    (N == 1 || !isempty(prob.eq_ids) || any(==(0),con_stages)) && return nothing
    # The number of heads explodes if a stage has too many variables and constraints
    nheads(k) = n_subsets(count(==(k),con_stages), count(==(k),var_stages))
    any(k -> nheads(k) > 1e5, 1:N) && return nothing

    zlb, zub = fill(-1e30,n), fill(1e30,n)
    for (j,u) in slack_bounds(qp, Θ, (c,rows) -> lifted_lp(c,qp,Θ,rows,zlb,zub))
        zlb[j], zub[j] = 0.0, min(u,1e30)
    end

    # Constraints that are inactive for all feasible (θ,z) cannot be part of an optimal active set
    never_active = map(1:m) do i
        a = [qp.B[i,:]; -qp.A[i,:]]/norm(qp.A[i,:])
        lifted_lp(a,qp,Θ,1:m,zlb,zub) + qp.b[i]/norm(qp.A[i,:]) > 1e-5
    end

    # Only use the symmetry if it respects the stages (and the active sets are stored, to find the mirrored regions)
    if isnothing(mirror) || !opts.use_symmetry || !(opts.store_AS || opts.store_regions) ||
        any(i -> mirror[i] > 0 && con_stages[mirror[i]] != con_stages[i], 1:m)
        mirror = zeros(Int,m)
    end
    never_active .|= [j > 0 && never_active[j] for j in mirror]

    # Only the active sets are needed from the tails. Moreover, low-dimensional regions should be kept.
    # Such regions can be bounded by almost parallel half planes, which requires a low sing_tol. A primal_tol that is
    # too high results in many empty regions being kept, while one that is too low might discard low-dimensional ones.
    opts_tail = deepcopy(opts)
    opts_tail.verbose, opts_tail.lowdim_tol = 0, 0.0
    opts_tail.store_regions, opts_tail.store_points = false, false
    opts_tail.daqp_settings = merge(opts.daqp_settings, Dict(:sing_tol=>1e-18, :primal_tol=>1e-7))

    ASs, CRs = [(Int[],Int[])], CriticalRegion[] # (active set, constraints that can be degenerate)
    nLPs = nExplored = 0
    status = :Solved
    for k in N:-1:1
        rows, J = findall(≥(k),con_stages), findall(≥(k),var_stages)
        if k == 1
            probk, Θk, A, optsk = prob, Θn, qp.A, opts
        else
            tail = tail_problem(qp, Θ, J, findall(<(k),var_stages), rows, zlb, zub)
            isnothing(tail) && return nothing
            A, optsk = tail[1].A, opts_tail
            probk, Θk, _ = normalize_parameters(setup_mpp(tail[1]), tail[2])
            probk isa MPLDP || return nothing
        end
        pos = zeros(Int,m); pos[rows] = 1:length(rows)
        Jh = findall(==(k),var_stages[J])
        # (the number of extensions can explode if many constraints are degenerate)
        if sum(n_subsets(length(rs),length(Jh)) for (_,rs) in ASs; init=0.0) > max_work-nExplored-nLPs
            CRs, status = CriticalRegion[], :WorkLimitReached
            break
        end
        tails = extend_tails([(pos[AS],pos[rs]) for (AS,rs) in ASs], length(Jh))
        hrows = pos[findall(i -> con_stages[i] == k && !never_active[i], 1:m)]
        CRs, found, info = solve_stage(probk, Θk, A, tails, hrows, Jh, never_active[rows], optsk, tlimit;
                                       is_last=k==1, max_work=max_work-nExplored-nLPs,
                                       mirror=[j > 0 ? pos[j] : 0 for j in mirror[rows]])
        nLPs += info.nLPs; nExplored += info.nExplored
        ASs = [(rows[AS],rows[rs]) for (AS,rs) in found]
        opts.verbose > 0 && println("Stage $k: $(length(ASs)) active sets ($(size(Θk.A,1)) parameters)")
        status = info.status
        if status != :Solved
            k > 1 && (CRs = CriticalRegion[])
            break
        end
    end
    CRs = add_mirrored_regions(CRs,mirror,prob,opts)
    return CRs, (solve_time=(time_ns()-t0)/1e9, nCR=length(CRs), nLPs=nLPs, nExplored=nExplored, used_stages=true, status=status)
end

# The data of an mpQP (with a fixed order of the fields) where the parameters in fix_ids are fixed to fix_vals
function get_qp(mpQP, Θ, fix_ids, fix_vals)
    F = hasproperty(mpQP,:f_theta) ? mpQP.f_theta : mpQP.F
    B = hasproperty(mpQP,:W) ? mpQP.W : mpQP.B
    free_ids = setdiff(1:size(F,2),fix_ids)
    qp = (H=Matrix{Float64}((mpQP.H+mpQP.H')/2), f=vec(mpQP.f)+F[:,fix_ids]*fix_vals, F=F[:,free_ids],
          A=Matrix{Float64}(mpQP.A), b=vec(mpQP.b)+B[:,fix_ids]*fix_vals, B=B[:,free_ids])
    nth = length(free_ids)
    A, b = hasproperty(Θ,:A) ? (Θ.A, Θ.b) : (zeros(nth,0), zeros(0))
    return qp, (A=A, b=b, lb=Θ.lb, ub=Θ.ub)
end
