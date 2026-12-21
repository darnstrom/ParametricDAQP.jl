## Setup MPLDP, MPQP or MPVI
function setup_mpp(mpp;normalize=true, fix_ids=Int[],fix_vals=zeros(0))
    # If already setup, just return
    typeof(mpp) <: Union{MPLDP,MPQP,MPVI} && return deepcopy(mpp)


    if hasproperty(mpp,:f_theta)
        f_theta = mpp.f_theta 
    elseif hasproperty(mpp,:F)
        f_theta = mpp.F
    end

    if hasproperty(mpp,:W)
        W = mpp.W
    elseif hasproperty(mpp,:B)
        W = mpp.B
    end
    is_singlesided = hasproperty(mpp,:b)

    # Dimensions
    n, nth = size(f_theta) 
    m = is_singlesided ? length(mpp.b) : length(mpp.bu)
    ms = m - size(mpp.A,1)

    if is_singlesided || ms == 0
        A = mpp.A
    else
        A =[I(n)[1:ms,:];mpp.A]
    end

    eq_ids = hasproperty(mpp,:eq_ids) && !isnothing(mpp.eq_ids) ? mpp.eq_ids : Int[]
    if hasproperty(mpp,:sense)
        eq_ids = eq_ids ∪ findall(mpp.sense.&DAQPBase.EQUALITY.!=0)
    elseif hasproperty(mpp,:senses)
        eq_ids = eq_ids ∪ findall(mpp.senses.&DAQPBase.EQUALITY.!=0)
    end

    bnd_tbl = (haskey(mpp,:bounds_table) && !isnothing(mpp.bounds_table)) ? mpp.bounds_table : collect(1:m)
    out_inds = haskey(mpp,:out_inds) && !isnothing(mpp.out_inds) ? mpp.out_inds : collect(1:n)

    ## TODO: handle double sided + simple bounds... 
    zlims = is_singlesided ? get_lims(A,mpp.b,W,out_inds) : zeros(0,0)

    free_ids = setdiff(1:nth,fix_ids)
    nth = length(free_ids) 

    if is_singlesided
        F = [f_theta[:,free_ids] mpp.f+f_theta[:,fix_ids]*fix_vals]
        B = [W[:,free_ids] mpp.b+W[:,fix_ids]*fix_vals]
    else
        b_offset = W[:,fix_ids]*fix_vals
        f_offset = f_theta[:,fix_ids]*fix_vals
        B = [W[:,free_ids] mpp.bu+b_offset mpp.bl+b_offset]
        F = [f_theta[:,free_ids] mpp.f+f_offset mpp.f+f_offset]
    end

    # If H not symmetric => MPVI
    if(!isapprox(mpp.H, mpp.H', rtol=1e-9))
        AHinv = A / mpp.H
        HinvAt = A / mpp.H'
        AHinvA = HinvAt*A'
        #AHinvA = A*AHinv'
        HinvF = Matrix(-(mpp.H\F)')
        d = Matrix((B-mpp.A*HinvF')')
        return MPVI(mpp.H, Matrix(F'), A, Matrix(B'),HinvAt[:,out_inds],AHinvA,HinvF[:,out_inds],d,
                    nth,n,bnd_tbl,ones(m),eq_ids,out_inds,zlims)
    end

    # H is symmetric -> Either MPQP or MPLDP
    H = (mpp.H+mpp.H')/2
    R = cholesky(H, check=false)
    if(!is_nonsingular(R,H)) # Cannot formulate as an LDP => return MPQP
        return MPQP(H,Matrix(F'),A,Matrix(B'),nth,n,bnd_tbl,ones(m),eq_ids,n-rank(H),out_inds,zlims)
    end

    # H is symmetric + positive definite => return MPLDP
    M = A/R.U
    V = (R.L)\F
    d = Matrix((B + M*V)')# Col. major...
    !is_singlesided && (V = V[:,1:end-1]) # Remove extra col

    norm_factors = ones(m)
    if(normalize)
        norm_factor = 0
        for i in 1:m
            norm_factor = norm(view(M,i,:),2) 
            if(norm_factor > 0)
                M[i,:]./=norm_factor
                d[:,i]./=norm_factor
            end
            norm_factors[i]= norm_factor
        end
    end

    MRt = M/R.L
    RinvV = -(R.U\V)'
    MRt = MRt[:,out_inds]
    RinvV = RinvV[:,out_inds]
    MM = M*M'
    M = M[ms+1:end,:] # Remove rows for simple constraints 
    return MPLDP(M*M', M, MRt, RinvV, d, nth, n, bnd_tbl, norm_factors, eq_ids,zlims, A, Matrix(B'))
end

# Is H = R'R nonsingular? (rounding errors can make the pivots positive for a singular H)
# If D is diagonal such that DHD has ones on the diagonal, λmin(DHD) ≥ 1/tr((DHD)⁻¹) = 1/‖(R.U*D)⁻¹‖²
is_nonsingular(R,H) = issuccess(R) && sum(abs2, sqrt.(diag(H)).*inv(R.U)) < 1e13

# The constraints A z ≤ B'*[θ;1] and Θ.A'*θ ≤ Θ.b as G*[θ;z̃] ≤ g, where z̃ is z scaled such that the elements in G are of
# similar size. (The tolerances in DAQP are otherwise too large for some units)
function lifted_constraints(prob, Θ)
    nth, n = size(prob.B,1)-1, size(prob.A,2)
    G = [-prob.B[1:nth,:]' prob.A]
    sr, sz = ones(size(G,1)), ones(nth+n)
    for _ in 1:10
        E = abs.(sr.*G.*sz')
        r, c = maximum(E,dims=2;init=0.0), maximum(E,dims=1;init=0.0)
        for i in eachindex(sr) r[i] > 0 && (sr[i] /= sqrt(r[i])) end
        for j in nth+1:nth+n c[j] > 0 && (sz[j] /= sqrt(c[j])) end
    end
    return [G.*sz'; Θ.A' zeros(size(Θ.A,2),n)], [prob.B[end,:]; Θ.b]
end
# A feasible θ in the box (nothing if there is none)
function feasible_parameter(prob, Θ, senses)
    G, g = lifted_constraints(prob,Θ)
    nb = length(Θ.ub)
    box = [I(nb) zeros(nb,size(G,2)-nb)]
    x,_,exitflag,_ = DAQPBase.quadprog(zeros(0,0),zeros(0),[G; box; -box],[g; Θ.ub; -Θ.lb],Float64[],[senses; zeros(Cint,2nb)])
    return exitflag == 1 ? x[1:prob.n_theta] : nothing
end

## Normalize parameters to -1 ≤ θ ≤ 1
function normalize_parameters(prob::Union{MPLDP,MPVI},Θ;eps_zero=1e-12)
    if(isempty(Θ.ub)) # assume already normalized
        return prob,Θ,(center=0,scaling = 1)
    end
    nth = length(Θ.lb);
    center = (Θ.lb+Θ.ub)/2;
    norm_factors = (Θ.ub-Θ.lb)/2;
    prob.d[end:end,:] += center'*prob.d[1:end-1,:];
    prob.HinvF[end:end,:] += center'*prob.HinvF[1:end-1,:];
    for i in 1:nth
        prob.d[i,:] *= norm_factors[i];
        prob.HinvF[i,:] *= norm_factors[i];
    end
    for X in (prob isa MPVI ? (prob.B,prob.F) : (prob.B,))
        X[end:end,:] += center'*X[1:end-1,:];
        X[1:end-1,:] .*= norm_factors;
    end

    Ath = haskey(Θ,:A) ? Θ.A : zeros(nth,0);
    bth = haskey(Θ,:b) ? Θ.b : zeros(0);
    A,b = normalize_region(Ath,bth,norm_factors,center)
    Θ =(A=A, b=b, lb=-ones(nth), ub=ones(nth));
    return prob, Θ,(center=center, scaling = 1 ./ norm_factors)
end
function normalize_parameters(prob::MPQP,Θ)
    if(isempty(Θ.ub)) # assume already normalized
        return prob,Θ,(center=0,scaling = 1)
    end
    nth = length(Θ.lb);
    center = (Θ.lb+Θ.ub)/2;
    norm_factors = (Θ.ub-Θ.lb)/2;
    prob.B[end:end,:] += center'*prob.B[1:end-1,:];
    prob.F[end:end,:] += center'*prob.F[1:end-1,:];
    for i in 1:nth
        prob.B[i,:] *= norm_factors[i];
        prob.F[i,:] *= norm_factors[i];
    end

    Ath = haskey(Θ,:A) ? Θ.A : zeros(nth,0);
    bth = haskey(Θ,:b) ? Θ.b : zeros(0);
    A,b = normalize_region(Ath,bth,norm_factors,center)
    Θ =(A=A,b=b, lb = -ones(nth), ub = ones(nth));
    return prob, Θ,(center=center, scaling = 1 ./ norm_factors)
end
function normalize_region(Ath,bth,norm_factors,center; eps_zero=1e-12)
    # Normalize A to box -1 ≤ θ ≤ 1
    A = norm_factors.*Ath
    b = bth-(center'*Ath)[:]

    # Normalize A (make half planes have norm = 1)
    is_nonzero = falses(length(b))
    for i in 1:length(b)
        norm_factor = norm(view(A,:,i),2);
        if(norm_factor>eps_zero)
            rdiv!(view(A,:,i),norm_factor)
            b[i]/=norm_factor
            is_nonzero[i] = true
        else
            (b[i]<-eps_zero) && return nothing,nothing,nothing # trivially infeasible
        end
    end
    return A[:,is_nonzero], b[is_nonzero]
end

## Denormalize parameters
function denormalize(v::AbstractVector,scaling,translation)
    return Diagonal(1 ./ scaling)*v+translation
end
function denormalize(A,b,scaling,translation)
    An = Diagonal(scaling)*A 
    bn = b+An'*translation
    return An,bn 
end
function denormalize(F::AbstractMatrix,scaling,translation;hps=false)
    Fn = Diagonal([scaling;1])*F 
    if hps
        Fn[end,:] += (translation'*Fn[1:end-1,:])[:]
    else
        Fn[end,:] -= (translation'*Fn[1:end-1,:])[:]
    end
    return Fn
end
function denormalize(cr::CriticalRegion,scaling,translation)
    if !isempty(cr.Ath)
        An,bn = denormalize(cr.Ath,cr.bth,scaling,translation)
    else 
        An,bn = zeros(0,0),zeros(0)
    end
    xn = !isempty(cr.z) ? denormalize(cr.z,scaling,translation) : cr.z 
    lamn = !isempty(cr.lam) ? denormalize(cr.lam,scaling,translation) : cr.lam
    thn = !isempty(cr.th) ? denormalize(cr.th,scaling,translation) : zeros(0)
    return CriticalRegion(cr.AS,An,bn,xn,lamn,thn)
end


## Reset workspace
function reset_workspace(ws) 
    ws.sense[1:ws.m].=0
    ws.m = ws.m0 
    p = ws.DAQP_workspace
    ccall((:reset_daqp_workspace,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),p);
end

## Setup workspace
# If ub/lb is not set, assume -1 ≤ θ ≤ 1 
function setup_workspace(Θ,n_constr;opts=Settings())::Workspace
    nth,n_general = size(Θ.A);
    m0 = isempty(Θ.ub) ? n_general : 2*nth+n_general;
    m_max = m0+n_constr
    A = Array{Float64}(undef,nth,m_max);
    b = Array{Float64}(undef,m_max);
    blower = fill(-1e30,m_max);
    # Setup Ath θ ≤ bth 
    if(!isempty(Θ.ub))
        A[:,1:nth] .= I(nth); 
        A[:,nth+1:2*nth] .= -I(nth); 
        b[1:nth] .= Θ.ub 
        b[nth+1:2*nth] .= -Θ.lb 
        A[:,2*nth+1:2*nth+n_general].=Θ.A;
        b[2*nth+1:2*nth+n_general].=Θ.b;
    else
        A[:,1:n_general].=Θ.A;
        b[1:n_general].=Θ.b;
    end

    UIntX = UInt
    if(n_constr <= 32)
        UIntX = UInt32
    elseif(n_constr <= 64)
        UIntX = UInt64
    elseif(n_constr <= 128)
        UIntX = UInt128
    elseif(n_constr <= 256)
        UIntX = UInt256
    elseif(n_constr <= 512)
        UIntX = UInt512
    elseif(n_constr <= 1024)
        UIntX = UInt1024
    else
        @error("Currently, 1024 is the maximum number of supported constraints")
    end
    # TODO: possible to use external package for larger UInt... 
    # 128 constraints is, however, probably above what is tractable anyways 

    #Create C workspace
    p=DAQPBase.setup_c_workspace(nth);
    # Set fval_bound to maximal radius for early termination
    # (the region is contained in a ball with this radius)
    max_radius =  isempty(Θ.ub) ? nth : nth*(maximum(Θ.ub)^2)/2;
    ws = Workspace{UIntX}(A,b,blower,zeros(Cint,m_max),0,m0,p,falses(0,0),0, 
                       UIntX[], UIntX[], UIntX[], CriticalRegion[],Set{UIntX}(),opts,
                       falses(n_constr),falses(n_constr),0, zeros(n_constr),zeros(0,0),Int[],
                       Float64[],[false for _ in 1:n_constr],
                       !isempty(Θ.ub) && all(==(1),Θ.ub) && all(==(-1),Θ.lb));

    sizehint!(ws.submatrix_buffer,Int(ceil(n_constr^2/4)))

    DAQPBase.init_c_workspace_ldp(p,ws.Ath,ws.bth,ws.bth_lower,ws.sense;max_radius)
    settings(ws.DAQP_workspace,opts.daqp_settings)

    return ws 
end
## convert AS to unsigned int 
function as2uint(AS::Vector{Int},UIntX)
    as = UIntX(0)
    for i in AS 
        as |= UIntX(1) << (i-1)
    end
    return as
end

## extract AS and IS from unsigned int
function uint2as(u, ws)
    ws.AS .= false
    ws.IS .= true
    @inbounds for i = 1:length(ws.AS)
        (u == 0) && break # the rest is inactive
        if(u&1==1)
            ws.AS[i] = true
            ws.IS[i] = false
        end
        u >>= 1
    end
    ws.nAS = sum(ws.AS)
end

## Extract Critical region 
function extract_CR(ws,prob)
    if(ws.opts.postcheck_rank) 
        islowrank(prob,ws) && return nothing
    end
    if(ws.opts.store_points)
        dws = unsafe_load(Ptr{DAQPBase.Workspace}(ws.DAQP_workspace))
        θ = copy(unsafe_wrap(Vector{Float64}, dws.u, dws.n, own=false))
    else
        θ = zeros(0)
    end
    if(ws.opts.lowdim_tol > 0)
        rhs_offset = ws.opts.lowdim_tol + 1e-6 # + 1e-6 to account for tolerance in DAQP
        ccall((:daqp_deactivate_constraints,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace);
        ccall((:reset_daqp_workspace,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),ws.DAQP_workspace);
        ws.bth[1:ws.m].-=rhs_offset; # Shrink region 
        is_feasible = isfeasible(ws.DAQP_workspace, ws.m, 0)
        ws.bth[1:ws.m].+=rhs_offset; # Restore rhs
        !is_feasible &&  return nothing
    end

    AS = ws.opts.store_AS || ws.opts.store_regions ? ws.intAS : Int64[]
    # Extract regions/solution
    if(ws.opts.store_regions)
        if(ws.opts.remove_redundant)
            ids = nonredundant_constraints(ws)
        else
            ids = findall(!=(DAQPBase.IMMUTABLE),ws.sense[1:ws.m]) # (constant, or multipliers of equality constraints)
        end
        Ath,bth = ws.Ath[:,ids],ws.bth[ids]
        x,λ = extract_solution(AS,prob,ws)
    else
        Ath,bth = zeros(prob.n_theta,0), zeros(0)
        x,λ = zeros(0,0),zeros(0,0);
    end

    return CriticalRegion(AS,Ath,bth,x,λ,θ)
end
## Constraints that are needed to describe the region
# As minrep in PolyDAQP, but DAQP can incorrectly report infeasibility for thin regions => constraints are only removed if
# they are proven to be redundant, after trying again with a lower tolerance
function nonredundant_constraints(ws)
    p, m = ws.DAQP_workspace, ws.m
    sing_tol = unsafe_load(Ptr{DAQPBase.DAQPSettings}(unsafe_load(Ptr{DAQPBase.Workspace}(p)).settings)).sing_tol
    deactivate() = ccall((:daqp_deactivate_constraints,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),p)
    deactivate()
    redundant = [ws.sense[i] == DAQPBase.IMMUTABLE for i in 1:m]
    decided = copy(redundant)
    for i in 1:m
        decided[i] && continue
        exitflag, proven = 0, false
        for tol in (sing_tol,min(sing_tol,1e-15))
            ws.sense[i] = DAQPBase.EQUALITY
            set_sing_tol(p,tol)
            ccall((:reset_daqp_workspace,DAQPBase.libdaqp),Cvoid,(Ptr{Cvoid},),p)
            ccall((:daqp_add_constraint,DAQPBase.libdaqp),Cint,(Ptr{Cvoid},Cint,Float64),p,i-1,1.0)
            exitflag = ccall((:daqp_ldp,DAQPBase.libdaqp),Int32,(Ptr{Cvoid},),p)
            proven = exitflag == -1 && is_infeasibility_proven(p,ws.Ath,ws.bth;eq=i)
            (exitflag != -1 || proven) && break
            deactivate()
        end
        set_sing_tol(p,sing_tol)
        redundant[i] = proven
        if exitflag == 1 # all active constraints are also nonredundant
            d_work = unsafe_load(Ptr{DAQPBase.Workspace}(p))
            decided[unsafe_wrap(Vector{Cint},d_work.WS,d_work.n_active).+1] .= true
        end
        deactivate()
        ws.sense[i] = proven ? DAQPBase.IMMUTABLE : 0 # (immutable => ignored henceforth)
    end
    ws.sense[1:m] .= 0
    ids = findall(!,redundant)
    is_copy(i,j) = abs(ws.bth[i]-ws.bth[j]) ≤ 1e-10 && norm(view(ws.Ath,:,i)-view(ws.Ath,:,j)) < 1e-10
    return [j for (k,j) in enumerate(ids) if !any(i -> is_copy(i,j), view(ids,1:k-1))]
end
## Check rank
islowrank(prob::Union{MPLDP,MPVI},ws) = rank(view(prob.AHinvA,ws.AS,ws.AS))<ws.nAS
islowrank(prob::MPQP,ws) = false # TODO
## Extract solution
function extract_solution(AS,prob::Union{MPLDP,MPVI},ws)
    λ = [ws.Ath[:,ws.m0+1:ws.m0+ws.nAS];-ws.bth[ws.m0+1:ws.m0+ws.nAS]']
    # Renormalize dual variable from half-plane normalization
    for i in 1:ws.nAS
        rmul!(view(λ,:,i),ws.norm_factors[i])
    end

    # Compute primal solution x[1:end-1,:]' θ + x[end,:]
    x = copy(prob.HinvF); mul!(x,λ,prob.HinvAt[ws.intAS,:],1,1)

    # Renormalize dual variable from LDP transform
    if ws.opts.store_dual && ws.opts.store_AS
        for (i,ASi) in enumerate(AS)
            rdiv!(view(λ,:,i),-prob.norm_factors[ASi])
        end
    end
    λ = ws.opts.store_dual ? λ : zeros(0,0)
    return x,λ
end
function extract_solution(AS,prob::MPQP,ws)
    if ws.opts.store_dual
        λ = [ws.Ath[:,ws.m0+1:ws.m0+ws.nAS];-ws.bth[ws.m0+1:ws.m0+ws.nAS]']
    else
        λ = zeros(0,0)
    end
    x = ws.x[:,prob.out_inds]
    return x,λ
end
## Compute AS0 
function compute_AS0(mpLDP::MPLDP,Θ)
    # Center in box is zero -> dtot = d[end,:]
    senses = zeros(Cint,size(mpLDP.d,2)+length(Θ.b));
    senses[mpLDP.eq_ids] .= DAQPBase.EQUALITY
    # (an empty Hessian might give zero multipliers when there are equality constraints)
    H, f = Matrix{Float64}(I,mpLDP.n,mpLDP.n), zeros(mpLDP.n)

    if(isempty(Θ.A) || all(Θ.b .>= 0)) # Check if origin is feasible
        _,_,exitflag,info= DAQPBase.quadprog(H,f,mpLDP.M,mpLDP.d[end,:],Float64[], senses);
        exitflag == 1 && return mpLDP.eq_ids ∪ findall(abs.(info.λ).> 0)
    end

    # Solve lifted feasibility problem in (x,θ)-space to find initial point 
    θ = feasible_parameter(mpLDP,Θ,senses)
    if isnothing(θ)
        @warn "There is no parameter that makes the problem feasible"
        return nothing
    end
    _,_,exitflag,info= DAQPBase.quadprog(H,f,mpLDP.M,mpLDP.d'*[θ;1],Float64[],senses);
    return mpLDP.eq_ids ∪ findall(abs.(info.λ).> 0)
end
function compute_AS0(mpp::Union{MPQP,MPVI},Θ)
    # Center in box is zero -> dtot = d[end,:]
    senses = zeros(Cint,size(mpp.B,2)+length(Θ.b));
    senses[mpp.eq_ids] .= DAQPBase.EQUALITY
    if(isempty(Θ.A) || all(Θ.b .>= 0)) # if origin is feasible
        if(mpp isa MPVI)
            bupper,blower = mpp.B[end,:], fill(-1e30,size(mpp.B,2));
            blower[mpp.eq_ids] = bupper[mpp.eq_ids];
            x,λ,exitflag,info = DAQPBase.avi(mpp.H,mpp.F[end,:],mpp.A,bupper,blower)
        else # MPLP
            d = DAQPBase.Model();
            DAQPBase.settings(d,Dict(:eps_prox=>1e-6)) # Since the Hessian is singular
            DAQPBase.setup(d,mpp.H,mpp.F[end,:],mpp.A,mpp.B[end,:],Float64[], senses);
            x,fval,exitflag,info = DAQPBase.solve(d);
        end
        exitflag == 1 && return findall(abs.(info.λ).> 0)
    end

    # Solve lifted feasibility problem in (x,θ)-space to find initial point 
    θ = feasible_parameter(mpp,Θ,senses)
    if isnothing(θ)
        @warn "There is no parameter that makes the problem feasible"
        return nothing
    end

    if(mpp isa MPVI)
        bupper,blower = mpp.B'*[θ;1],fill(-1e30,size(mpp.B,2));
        blower[mpp.eq_ids] = bupper[mpp.eq_ids];
        x,λ,exitflag,info = DAQPBase.avi(mpp.H,mpp.F'*[θ;1],mpp.A,bupper,blower)
    else # MPQP
        d = DAQPBase.Model();
        DAQPBase.settings(d,Dict(:eps_prox=>1e-6)) # Since the Hessian is singular
        DAQPBase.setup(d,mpp.H,mpp.F'*[θ;1],mpp.A,mpp.B'*[θ;1],Float64[],senses);
        x,fval,exitflag,info = DAQPBase.solve(d);
    end
    return findall(abs.(info.λ).> 0)
end
## Get CRs 
function get_critical_regions(sol::Solution)
    return [denormalize(cr,sol.scaling,sol.translation) for cr in sol.CRs]
end
# Are all outputs of the feedback f constant and at one of their limits?
function is_saturated(f, out_lims; tol=1e-5)
    norm(f[1:end-1,:],Inf) > tol && return false
    size(out_lims,1) == size(f,2) || return false
    return all(abs(f[end,k]-out_lims[k,1]) ≤ tol || abs(f[end,k]-out_lims[k,2]) ≤ tol for k in 1:size(f,2))
end
## Get limits of out variables
function get_lims(A,b,W,out_inds)
    zlims = [-1e30*ones(length(out_inds)) 1e30*ones(length(out_inds))]
    for (k,id) in enumerate(out_inds)
        for (i,a) = enumerate(eachrow(A))
            if(a[id] == 1) &&  sum(!=(0),a) == 1 && iszero(W[i,:])
                zlims[k,2] = min(b[i],zlims[k,2])
            elseif(a[id] == -1) &&  sum(!=(0),a) == 1 && iszero(W[i,:])
                zlims[k,1] = max(-b[i],zlims[k,1])
            end
        end
    end
    return zlims
end
## Do pre-pruning to determine infeasible pairs
function get_ignore_masks(mpp,Θ,UIntX,id_cands,ws)
    m = size(mpp.B,2)
    Alift,blift = lifted_constraints(mpp,Θ)
    senses = zeros(Cint,m+length(Θ.b));
    senses[mpp.eq_ids] .= DAQPBase.EQUALITY

    ignore_masks = zeros(UIntX,m)
    feas_ws = DAQPBase.Model()
    DAQPBase.setup(feas_ws,zeros(0,0),zeros(0),Alift,blift,Float64[],senses)
    for (i,j) in Iterators.product(id_cands,id_cands)
        if i==j || mpp.bounds_table[i] == j # if bounds_table is provided no need to solve feasibility problem
            ignore_masks[i] |= (UIntX(1) << (j-1))
            ignore_masks[j] |= (UIntX(1) << (i-1))
            continue
        end

        j >= i  && continue ## To avoid permutations and i == j
        senses[j] = senses[i] =  DAQPBase.EQUALITY
        DAQPBase.update(feas_ws,nothing,nothing,nothing,nothing,nothing,senses)
        # Solve lifted feasibility problem in (x,θ)-space (only the sense changes => reuse the workspace)
        exitflag = DAQPBase.solve(feas_ws)[3]
        ws.nLPs+=1
        if exitflag == -1 # (infeasible)
            ignore_masks[i] |= (UIntX(1) << (j-1))
            ignore_masks[j] |= (UIntX(1) << (i-1))
        end
        senses[j] = senses[i] = 0  # reset sense
    end
    return ignore_masks
end
