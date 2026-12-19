## Stage-wise exploration, used by mpsolve when the mpQP contains stage_ids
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
    return K[ids,:], lb[ids], ub[ids]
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
    T, lbT, ubT = select_rows([F;B]*V, v -> lower_bound(V*v))
    if sum(log, max.(ubT-lbT,1e-9)) - log(abs(det(T))) < sum(log, max.(ub-lb,1e-9))
        V, lb, ub = V/T, lbT, ubT
    end
    δ = 1e-6*max.(ub-lb,1e-3)
    tail = (H=qp.H[J,J], f=qp.f[J], F=F*V, A=qp.A[rows,J], b=qp.b[rows], B=B*V)
    return tail, (lb=lb-δ, ub=ub+δ)
end

# Sets with at most nmax constraints from rows (the rows that enter at the stage)
function head_sets(A, rows, nmax)
    heads, current = [Int[]], [Int[]]
    for k in 1:min(nmax,length(rows))
        current = [[s;i] for s in current for i in rows if isempty(s) || i > s[end]]
        filter!(s -> rank(view(A,s,:)) == k, current)
        append!(heads,current)
    end
    return heads
end

# Can a'θ + b ≤ 0 hold for some -1 ≤ θ ≤ 1? (where y = [a;b])
@inline function possibly_nonpositive(y, nth; tol=1e-6)
    n1, n2 = 0.0, 0.0
    @inbounds for l in 1:nth
        n1 += abs(y[l]); n2 += abs2(y[l])
    end
    return y[nth+1] - n1 ≤ tol*sqrt(n2) + 1e-12
end

# In-place solution of S X = Y for a positive definite S (with few rows). Returns false if S is singular
function solve_posdef!(S, Y, n; tol=1e-14)
    @inbounds for k in 1:n
        S[k,k] > tol || return false
        for i in k+1:n
            l = S[i,k]/S[k,k]
            for j in k+1:n; S[i,j] -= l*S[k,j]; end
            for j in axes(Y,2); Y[i,j] -= l*Y[k,j]; end
        end
    end
    @inbounds for k in n:-1:1, j in axes(Y,2)
        for i in k+1:n; Y[k,j] -= S[k,i]*Y[i,j]; end
        Y[k,j] /= S[k,k]
    end
    return true
end

# Find the heads h for which the active set AS = tail ∪ h is optimal in a region, and store these regions in ws.F.
# The constraints that each of these can be degenerate with are also found (unless At is empty), see touching_rows
# With K = AHinvA, the multipliers are -Y[θ;1] with Y = K[AS,AS]⁻¹d[AS], and the slacks are (d-K[:,AS]Y)[θ;1].
# These are computed for h = ∅, and are then updated for each h through the Schur complement S.
function test_heads!(found, ws, prob::MPLDP, tail, heads, hrows, opts, At)
    nth, nt, m = prob.n_theta, length(tail), length(prob.norm_factors)
    K, d = prob.AHinvA, prob.d
    C = cholesky(K[tail,tail], check=false)
    (!issuccess(C) || any(C.U[i,i] < 1e-7 for i in 1:nt)) && return # LICQ is violated
    Kh, Kth = view(K,:,hrows), K[tail,hrows]
    Y0, KinvK = C\permutedims(d[:,tail]), C\Kth
    S, dh = K[hrows,hrows] - Kth'*KinvK, d[:,hrows] - Y0'*Kth
    G = slack0 = zeros(0,0) # (only computed if needed for the slacks)

    nhmax = maximum(length,heads; init=0)
    Sh, Yh, y = zeros(nhmax,nhmax), zeros(nhmax,nth+1), zeros(nth+1)
    for h in heads
        nh = length(h)
        nt+nh ≤ prob.n || continue
        @inbounds for j in 1:nh
            for i in 1:nh; Sh[i,j] = S[h[i],h[j]]; end
            for l in 1:nth+1; Yh[j,l] = dh[l,h[j]]; end
        end
        solve_posdef!(Sh,Yh,nh) || continue # LICQ is violated
        all(possibly_nonpositive(view(Yh,i,:),nth) for i in 1:nh) || continue

        # Setup active set (sorted)
        AS = sort!([tail; hrows[h]])
        ws.AS .= false; ws.AS[AS] .= true
        ws.IS .= .!ws.AS
        ws.nAS, ws.intAS = nt+nh, AS
        # λ
        is_possible = true
        for i in 1:nt+nh
            if i ≤ nt
                @inbounds for l in 1:nth+1
                    y[l] = Y0[i,l]
                    for j in 1:nh; y[l] -= KinvK[i,h[j]]*Yh[j,l]; end
                end
                row = tail[i]
            else
                y .= view(Yh,i-nt,:)
                row = hrows[h[i-nt]]
            end
            (is_possible = possibly_nonpositive(y,nth)) || break
            k = ws.m0 + searchsortedfirst(AS,row)
            @inbounds for l in 1:nth; ws.Ath[l,k] = y[l]; end
            ws.bth[k] = -y[nth+1]
        end
        is_possible || continue
        # μ
        if isempty(G)
            Kt = K[:,tail]
            G, slack0 = Kh .- Kt*KinvK, d - (Kt*Y0)'
        end
        k = ws.m0+ws.nAS
        for i in 1:m
            ws.AS[i] && continue
            k += 1
            @inbounds for l in 1:nth+1
                y[l] = slack0[l,i]
                for j in 1:nh; y[l] -= G[i,h[j]]*Yh[j,l]; end
            end
            n1, n2 = 0.0, 0.0 # (slack ≥ 0)
            @inbounds for l in 1:nth; ws.Ath[l,k] = -y[l]; n1 += abs(y[l]); n2 += abs2(y[l]); end
            ws.bth[k] = y[nth+1]
            (is_possible = y[nth+1] + n1 ≥ -1e-6*sqrt(n2) - 1e-12) || break
        end
        is_possible || continue

        region = extract_if_feasible(ws, prob, opts)
        (isnothing(region) || isnothing(something(region))) && continue
        push!(ws.F, something(region))
        push!(found, (AS, isempty(At) ? Int[] : touching_rows(ws, At)))
    end
end

# Constraints that are linearly dependent on the active constraints and that are active somewhere in the region
# that was last tested. Such constraints can be active together with AS in the next problem (which has more
# variables), but since LICQ is violated in this problem they are not part of any of its active sets. If T is such
# a degenerate active set, the multipliers can be selected such that they are zero outside a linearly independent
# T₀ ⊆ T, which is hence optimal in this problem, and the constraints in T \ T₀ are among the ones returned here.
function touching_rows(ws, At)
    AS, IS = findall(ws.AS), findall(ws.IS)
    (isempty(AS) || isempty(IS)) && return Int[]
    U, s, _ = svd(At[:,AS])
    U = U[:, s .> 1e-10*s[1]]
    E = At[:,IS]
    E -= U*(U'*E)
    rows = Int[]
    for (k,row) in enumerate(IS)
        norm(view(E,:,k)) ≤ 1e-9 || continue
        i = ws.m0+ws.nAS+k
        a, b = ws.Ath[:,i], ws.bth[i]
        if ws.sense[i] == 4 # (constant slack)
            b ≤ 1e-9 && push!(rows,row)
            continue
        end
        # Is there a point in the region (without constraint i) where a'θ ≥ b?
        ws.Ath[:,i] .= .-a; ws.bth[i] = -b+1e-9
        ccall((:daqp_deactivate_constraints,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace)
        ccall((:reset_daqp_workspace,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace)
        isfeasible(ws.DAQP_workspace, ws.m, 0) && push!(rows,row)
        ws.nLPs += 1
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
function solve_stage(prob::MPLDP, Θ, A, tails, hrows, Jh, opts, tlimit; is_last=false)
    m, nt = length(prob.norm_factors), Threads.nthreads()
    wss = [setup_workspace(Θ, m; opts) for _ in 1:nt]
    pool = Channel{Int}(nt); foreach(i->put!(pool,i), 1:nt)
    heads = head_sets(A[hrows,Jh], 1:length(hrows), length(Jh))
    At = is_last ? zeros(0,0) : permutedims(A ./ [norm(a) for a in eachrow(A)]) # (normalized rows)

    # LICQ requires that (number of added constraints) + length(head) ≤ length(Jh)
    items = [(tail, view(heads,1:searchsortedlast(length.(heads),length(Jh)-n))) for (tail,n) in tails]
    found = [Tuple{Vector{Int},Vector{Int}}[] for _ in items]
    status, nCR = Threads.Atomic{Int}(0), Threads.Atomic{Int}(0) # (0: OK, 1: time limit, 2: region limit)
    Threads.@threads for c in eachindex(items)
        time_ns() > tlimit && (status[] = 1)
        is_last && nCR[] > opts.region_limit && (status[] = 2)
        status[] > 0 && continue
        w = take!(pool)
        test_heads!(found[c], wss[w], prob, items[c]..., hrows, opts, At)
        Threads.atomic_add!(nCR, length(found[c]))
        put!(pool, w)
    end

    CRs, nLPs = reduce(vcat, [ws.F for ws in wss]), sum(ws.nLPs for ws in wss)
    foreach(ws -> DAQPBase.free_c_workspace(ws.DAQP_workspace), wss)
    return CRs, reduce(vcat,found), (nLPs=nLPs, nExplored=sum(length(hs) for (_,hs) in items), status=(:Solved,:TimeLimitReached,:RegionLimitReached)[status[]+1])
end

# Returns nothing if the stage-wise exploration is not applicable
# (qp has fields H,f,F,A,b,B, and prob is the corresponding normalized problem with parameters in Θn)
function stagewise_explicit(qp, Θ, prob::MPLDP, Θn, stage_ids; opts=Settings())
    t0 = time_ns()
    tlimit = t0 + opts.time_limit*1e9
    m,n = size(qp.A)
    length(stage_ids) == m || throw(ArgumentError("stage_ids should have one element per constraint ($m)"))
    var_stages, con_stages = get_stages(qp.A, stage_ids)
    N = maximum(var_stages)
    (N == 1 || !isempty(prob.eq_ids) || any(==(0),con_stages)) && return nothing

    zlb, zub = fill(-1e30,n), fill(1e30,n)
    for (j,u) in slack_bounds(qp, Θ, (c,rows) -> lifted_lp(c,qp,Θ,rows,zlb,zub))
        zlb[j], zub[j] = 0.0, min(u,1e30)
    end

    # Only the active sets are needed from the tails. Moreover, low-dimensional regions should be kept.
    opts_tail = deepcopy(opts)
    opts_tail.verbose, opts_tail.lowdim_tol = 0, 0.0
    opts_tail.store_regions, opts_tail.store_points = false, false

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
        tails = extend_tails([(pos[AS],pos[rs]) for (AS,rs) in ASs], length(Jh))
        CRs, found, info = solve_stage(probk, Θk, A, tails, pos[findall(==(k),con_stages)], Jh, optsk, tlimit; is_last=k==1)
        nLPs += info.nLPs; nExplored += info.nExplored
        ASs = [(rows[AS],rows[rs]) for (AS,rs) in found]
        opts.verbose > 0 && println("Stage $k: $(length(ASs)) active sets ($(size(Θk.A,1)) parameters)")
        status = info.status
        if status != :Solved
            k > 1 && (CRs = CriticalRegion[])
            break
        end
    end
    return CRs, (solve_time=(time_ns()-t0)/1e9, nCR=length(CRs), nLPs=nLPs, nExplored=nExplored, status=status)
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
