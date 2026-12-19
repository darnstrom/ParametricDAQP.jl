## mpsolve 
# Compute the explicit solution to multi-parameteric QP
# If mpQP contains stage_ids (the stage of each constraint), the explicit solution is built stage by stage,
# which is often much faster for MPC problems. For MPC, the stage of a constraint should be the last control
# move that it depends on. (Other stage_ids give the same solution, but less efficiently.)
function mpsolve(mpQP,Θ;opts=nothing, AS0 = nothing)
    opts = Settings(opts)
    # Hande bounds 
    Δb = Θ.ub-Θ.lb 
    if any(Δb .< -opts.eps_zero) 
        opts.verbose > 0 && @error "Θ is empty"
        return nothing,:EmptyParameterRegion
    end


    # Check if some parameters are fixed
    fix_ids = findall(Δb .< opts.eps_zero) # ub[fix_ids] = lb[fix_ids]
    fix_vals = Θ.ub[fix_ids]
    if(!isempty(fix_ids))
        opts.verbose > 0 && @warn "θ$fix_ids fixed at $fix_vals"
        free_ids = setdiff(1:length(Θ.ub),fix_ids)
        if hasproperty(Θ,:A)
            Θ=(A=Θ.A[free_ids,:], b = Θ.b+Θ.A[fix_ids,:]'*fix_vals, 
               lb=Θ.lb[free_ids],ub=Θ.ub[free_ids])
        else
            Θ=(lb=Θ.lb[free_ids],ub=Θ.ub[free_ids])
        end
    end

    # Setup parametric problem and normalize
    prob =  setup_mpp(mpQP; fix_ids, fix_vals)
    Θ0 = Θ
    prob, Θ, tf = normalize_parameters(prob,Θ)
    if(isnothing(prob)) # Θ makes the problem trivially infeasible
        @warn "The parameter region of interest is empty"
        F,info = CriticalRegion[], (solve_time = 0, nCR = 0, nLPs = 0, nExplored = 0,status=:EmptyParameterRegion)
    end

    # Unconstrained case
    if(length(prob.norm_factors) == 0)
        if prob isa MPQP # unconstrained + singular => unbounded
            F,info = CriticalRegion[], (solve_time = 0, nCR = 0, nLPs = 0, nExplored = 0,status=:Unbounded)
        else
            nth = prob.n_theta
            if(!isempty(Θ.ub))
                A,b = [I(nth) -I(nth) Θ.A], [Θ.ub; -Θ.lb; Θ.b]
            else
                A,b =copy(Θ.A),copy(Θ.b)
            end
            F = CriticalRegion[CriticalRegion(Int[],A,b,prob.HinvF,zeros(nth+1,0),zeros(nth))]
            info = (solve_time = 0, nCR = 0, nLPs = 0, nExplored = 0, status=:Solved)
        end
        return Solution(prob,F,tf.scaling,tf.center,opts,info.status), info
    end

    # Exploit the stages of the constraints, if given
    if(isnothing(AS0) && hasproperty(mpQP,:stage_ids) && !isnothing(mpQP.stage_ids) &&
       hasproperty(mpQP,:b) && prob isa MPLDP)
        sol = stagewise_explicit(get_qp(mpQP,Θ0,fix_ids,fix_vals)..., prob, Θ, mpQP.stage_ids; opts)
        isnothing(sol) || return Solution(prob,sol[1],tf.scaling,tf.center,opts,sol[2].status), sol[2]
    end

    # Compute AS0 and start
    if(isnothing(AS0))
        AS0 = compute_AS0(prob,Θ)
    end
    if(isnothing(AS0))
        F,info = CriticalRegion[], (solve_time = 0, nCR = 0, nLPs = 0, nExplored = 0,status=:NoFeasibleParameter)
    else # Where the magic happens
        F,info = mpdaqp_explicit(prob,Θ,AS0;opts)
    end
    return Solution(prob,F,tf.scaling,tf.center,opts,info.status), info
end
## Method based on combinatorial adjacency 
function mpdaqp_explicit(prob,Θ,AS0;opts = Settings())
    time_limit = opts.time_limit*1e9;
    status = :Solved
    t0  = time_ns()
    m = length(prob.norm_factors);

    # Handle zero rows
    id_cands = findall(prob.norm_factors .> opts.eps_zero)
    if(length(id_cands) < m)
        id_zeros = findall(prob.norm_factors .≤ opts.eps_zero)
        opts.verbose >  0 && @warn "Rows $id_zeros in A are zero → seen as parameter constraints" 
        if hasproperty(Θ,:A)
            A = [Θ.A -prob.d[1:end-1,id_zeros]]
            b = [Θ.b; prob.d[end,id_zeros]]
        else
            A = -prob.d[1:end-1,id_zeros]
            b = prob.d[end,id_zeros]
        end
        Θ = (A= A, b = b,lb = Θ.lb, ub = Θ.ub) 
    end

    setdiff!(id_cands,prob.eq_ids) # equality constraints cannot be modified

    # Initialize
    ws=setup_workspace(Θ,m;opts);
    ws.is_equality[prob.eq_ids] .= true
    as0 = as2uint(AS0,eltype(ws.S))
    push!(ws.S,as0)
    push!(ws.explored,as0)
    j = 0

    ignore_masks = get_ignore_masks(prob,Θ,typeof(as0),id_cands,ws)

    # Start exploration 
    while(!isempty(ws.S) || !isempty(ws.Sdown) || !isempty(ws.Sup))

        # Check time limit 
        if(time_ns()-t0 > time_limit)
            status = :TimeLimitReached
            break
        end
        if(length(ws.F) > opts.region_limit)
            status = :RegionLimitReached
            break
        end

        while(length(ws.S) < opts.chunk_size && !isempty(ws.Sdown)) # First try to move down...
            explore_supersets(pop!(ws.Sdown),ws,id_cands,ws.S,ignore_masks)
        end
        while(length(ws.S) < opts.chunk_size && !isempty(ws.Sup)) # ... then try to move up
            explore_subsets(pop!(ws.Sup),ws,id_cands,ws.S)
        end

        opts.verbose>0 && print_ws(ws,(j+=1))

        # Process pending AS
        while(!isempty(ws.S))
            as = pop!(ws.S);
            region,up,down= isoptimal(as,ws,prob,opts)
            !isnothing(region) && push!(ws.F,region)
            up && push!(ws.Sup,as)
            down && push!(ws.Sdown,as)
        end

    end
    # Exploration completed, cleanup 
    DAQPBase.free_c_workspace(ws.DAQP_workspace)
    solve_time = (time_ns()-t0)/1e9
    opts.verbose>0 && print_final(ws)
    return ws.F, (solve_time = solve_time, nCR = length(ws.F), 
                  nLPs = ws.nLPs, nExplored = length(ws.explored),
                  status=status)
end
## Check if optimal
function isoptimal(as,ws,prob,opts)
    # Extract AS and IS for current candidate
    uint2as(as,ws)
    ws.nAS > prob.n  && return nothing,true,false # LICQ trivially broken

    # Compute λ
    up, down = compute_λ(ws,prob,opts)
    (up || down) && return nothing,up,down # Degeneracy
    # Most candidates can be discarded based on λ alone, without computing μ and solving an LP
    is_box_infeasible(ws,ws.m0+1:ws.m0+ws.nAS) && return nothing,false,false
    compute_μ(ws,prob)
    is_box_infeasible(ws,ws.m0+ws.nAS+1:ws.m0+length(ws.AS)) && return nothing,false,false

    region = extract_if_feasible(ws,prob,opts)
    isnothing(region) && return nothing,false,false
    return something(region),true,ws.nAS ≤ prob.n
end

# The critical region given by the λ and μ that are stored in the workspace. Returns nothing if it is empty,
# and Some(nothing) if it is nonempty but discarded (low-dimensional or low rank)
function extract_if_feasible(ws,prob,opts)
    # Reset feasibility workspace
    reset_workspace(ws) 
    # Solve primal+dual feasibility problem 
    normalize_model(ws;eps_zero=opts.eps_zero) || return nothing
    ws.nLPs+=1
    return isfeasible(ws.DAQP_workspace, ws.m, 0) ? Some(extract_CR(ws,prob)) : nothing
end

# Is one of the constraints a'θ ≤ b in ids violated for all -1 ≤ θ ≤ 1?
function is_box_infeasible(ws,ids;tol=1e-6)
    ws.has_box || return false
    nth = size(ws.Ath,1)
    @inbounds for i in ids
        j = i-ws.m0
        j ≤ ws.nAS && ws.is_equality[ws.intAS[j]] && continue
        n1, n2 = 0.0, 0.0
        for l in 1:nth
            n1 += abs(ws.Ath[l,i]); n2 += abs2(ws.Ath[l,i])
        end
        -n1 > ws.bth[i] + tol*sqrt(n2) + 1e-12 && return true
    end
    return false
end

function normalize_model(ws;eps_zero=1e-12)
    norm_factor=0.0;
    # Active constraints
    for i in (1+ws.m0: ws.m0+ws.nAS)
        j = i-ws.m0
        # Handle equalities
        if(ws.is_equality[ws.intAS[j]])
            ws.sense[i] = 4
            ws.norm_factors[j] = 1.0
            continue
        end
        norm_factor = norm(view(ws.Ath,:,i),2);
        ws.norm_factors[j] = norm_factor
        if(norm_factor>eps_zero)
            rdiv!(view(ws.Ath,:,i),norm_factor)
            ws.bth[i]/=norm_factor
            ws.sense[i] = 0
        else
            (ws.bth[i]<-eps_zero) && return false # trivially infeasible 
            ws.sense[i] = 4 
        end
    end
    # Deactive constraints
    for i in (1+ws.m0+ws.nAS: ws.m0+length(ws.AS))
        norm_factor = norm(view(ws.Ath,:,i),2);
        ws.norm_factors[i-ws.m0] = norm_factor
        if(norm_factor>eps_zero)
            rdiv!(view(ws.Ath,:,i),norm_factor)
            ws.bth[i]/=norm_factor
            ws.sense[i] = 0
        else
            (ws.bth[i]<-eps_zero) && return false # trivially infeasible 
            ws.sense[i] = 4 
        end
    end
    ws.m=length(ws.AS)+ws.m0;
    return true
end
## Compute multipliers and slacks
function compute_λ(ws,prob::Union{MPLDP,MPVI},opts)
    if(prob isa MPVI)
        luF = lu!(prob.AHinvA[ws.AS, ws.AS]', opts.pivot ? RowMaximum() : NoPivot(), check=false)
        !issuccess(luF) && return true, false # LICQ broken -> explore up, do not explore down
        U,L =  UpperTriangular(luF.L'), LowerTriangular(luF.U')
        p = opts.pivot ? luF.p : Int[]
    elseif(opts.factorization == :qr)
        if(ws.nAS <= 0)
            U,L = UpperTriangular(zeros(0,0)),LowerTriangular(zeros(0,0))
            p = Int[]
        else
            qrF = qr!(prob.M[ws.AS,:]',opts.pivot ? ColumnNorm() : NoPivot())
            U = UpperTriangular(qrF.R)
            any(abs(U[i,i]) <1e-12 for i in 1:ws.nAS) && return true,false
            L = U'
            p = opts.pivot ? qrF.p : Int[]
        end
    else
        resize!(ws.submatrix_buffer,ws.nAS^2)
        #AHinvA_AA = reshape(ws.submatrix_buffer,(ws.nAS,ws.nAS)) # Works for Julia > 1.10
        AHinvA_AA = reshape(view(ws.submatrix_buffer,1:ws.nAS^2),(ws.nAS,ws.nAS))
        @views AHinvA_AA .= prob.AHinvA[ws.AS,ws.AS]
        C = cholesky!(AHinvA_AA, opts.pivot ? RowMaximum() : NoPivot(), check=false)
        !issuccess(C) && return true, false
        U,L = C.U,C.U'
        # Cholesky can succeed for (numerically) singular matrices -> also check pivots
        any(abs(U[i,i]) < 1e-7 for i in 1:ws.nAS) && return true, false
        p = opts.pivot ? C.p : Int[]
    end

    # Pivot
    AS = findall(ws.AS)
    if opts.pivot
        ASpiv = (prob isa MPVI) ? Base.permute!(copy(AS),p) : Base.permute!(AS,p)
    else
        ASpiv = AS
    end
    ws.intAS = AS

    # Compute λ
    λTH = @view ws.Ath[:,ws.m0+1:ws.m0+ws.nAS]
    λC = @view ws.bth[ws.m0+1:ws.m0+ws.nAS]
    λTH .= @view prob.d[1:end-1,ASpiv]; rdiv!(rdiv!(λTH, U), L)
    λC .= -@view prob.d[end,ASpiv]; rdiv!(rdiv!(λC',U),L)
    return false,false
end

function compute_μ(ws,prob::Union{MPLDP,MPVI})
    AS = ws.intAS
    λTH = @view ws.Ath[:,ws.m0+1:ws.m0+ws.nAS]
    λC = @view ws.bth[ws.m0+1:ws.m0+ws.nAS]
    μTH = @view ws.Ath[:,ws.m0+ws.nAS+1:end]
    μC = @view ws.bth[ws.m0+ws.nAS+1:end]

    nIS = length(ws.AS)-ws.nAS 
    resize!(ws.submatrix_buffer,ws.nAS*nIS)
    #AHinvA_AI = reshape(ws.submatrix_buffer,(ws.nAS,nIS)) # Works for Julia > 1.10
    AHinvA_AI = reshape(view(ws.submatrix_buffer,1:ws.nAS*nIS),(ws.nAS,nIS))
    IS = findall(ws.IS)
    @views AHinvA_AI .= prob.AHinvA[AS,IS]

    μTH .= @view prob.d[1:end-1,IS]; mul!(μTH,λTH,AHinvA_AI,1,-1)
    μC .=  @view prob.d[end,IS]; mul!(μC',λC',AHinvA_AI,1,1)
    return
end

compute_μ(ws,prob::MPQP) = nothing # (μ is computed together with λ)
function compute_λ(ws,prob::MPQP,opts)
    ws.nAS < prob.rank_defficiency && return false,true  # Trivially degenerate

    Q,R = qr(prob.A[ws.AS,:]')
    if(size(R,1) < ws.nAS || any(abs(R[i,i]) <1e-12 for i in 1:ws.nAS))
        return true, false # LICQ broken -> explore up, do not explore down
    end
    R = UpperTriangular(R)
    Q *= 1.0 # (to get explicit representation of Q) TODO: do inplace with lmul!
    Y,Z = Q[:,1:ws.nAS], Q[:,ws.nAS+1:end]

    Hr = Z'*prob.H*Z
    C = cholesky(Hr,check=false)
    if(!issuccess(C))
        return false,true# do not explore up, explore down
    end
    ws.intAS = findall(ws.AS)
    Rh = UpperTriangular(C.factors)

    xy = prob.B[:,ws.AS]/R
    xz = -(xy*Y'*prob.H+prob.F)*Z; rdiv!(rdiv!(xz, Rh), adjoint(Rh))
    x = xy*Y'+xz*Z'
    rhs = (x*prob.H+prob.F)*Y

    λTH = @view ws.Ath[:,ws.m0+1:ws.m0+ws.nAS]
    λC = @view ws.bth[ws.m0+1:ws.m0+ws.nAS]
    λTH .= @view rhs[1:end-1,:]; rdiv!(λTH, adjoint(R))
    λC .= -@view rhs[end,:]; ldiv!(R, λC)

    μTH = @view ws.Ath[:,ws.m0+ws.nAS+1:end]
    μC = @view ws.bth[ws.m0+ws.nAS+1:end]
    AIt = prob.A[ws.IS,:]
    μTH .= @view prob.B[1:end-1,ws.IS]; mul!(μTH,view(x,1:prob.n_theta,:),AIt',1,-1)
    μC .=  @view prob.B[end,ws.IS]; mul!(μC,AIt,x[end,:],-1,1)

    ws.x = x # Save x for later

    return false,false
end
## Explore subsets 
function explore_subsets(as,ws,id_cands,S)
    UIntX = typeof(as)
    @inbounds for i in id_cands
        mask = UIntX(1)<<(i-1)
        as&mask ==  0 && continue
        as_new = as&~mask
        if as_new ∉ ws.explored
            push!(ws.explored,as_new) # Mark as explored
            push!(S,as_new)
        end
    end
end
## Explore supersets 
function explore_supersets(as,ws,id_cands,S,ignore_masks)
    UIntX = typeof(as)
    @inbounds for i in id_cands
        as&ignore_masks[i] != 0 && continue
        as_new = as|(UIntX(1)<<(i-1));
        if as_new ∉ ws.explored
            push!(ws.explored,as_new) # Mark as explored
            push!(S,as_new) # Put on stack
        end
    end
end
