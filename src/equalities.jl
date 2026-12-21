## Elimination of equality constraints, used by mpsolve
# The equality constraints Aₑz = bₑ + Bₑθ are used to express some variables (the pivots) in the others (v):
#   z = Z*v + T*[θ;1].
# The remaining problem in v only has inequality constraints, which makes it smaller and enables the use of stages
# for, e.g., MPC problems where the states are variables (as formulated by CVXPY).

# Linearly independent columns of A, found by Gaussian elimination in the given order (nothing if A has dependent rows)
function independent_columns(A, order; tol=1e-9)
    R = A./maximum(abs,A,dims=2)
    pivots, r = Int[], 1
    for j in order
        r > size(R,1) && break
        k = r-1+argmax(abs.(view(R,r:size(R,1),j)))
        abs(R[k,j]) ≤ tol && continue
        R[[r,k],:] = R[[k,r],:]
        R[r+1:end,:] -= (R[r+1:end,j]/R[r,j])*R[r:r,:]
        push!(pivots,j); r += 1
    end
    return length(pivots) == size(A,1) ? pivots : nothing
end

# Returns the mpQP in v (with the inequality constraints ineq_ids of mpQP) together with Z, T and the data needed
# by expand_solution, or nothing if the equality constraints are linearly dependent.
function eliminate_equalities(mpQP, eq_ids)
    F = hasproperty(mpQP,:f_theta) ? mpQP.f_theta : mpQP.F
    B = hasproperty(mpQP,:W) ? mpQP.W : mpQP.B
    H, Ff, A, Bb = Matrix{Float64}(mpQP.H), [F vec(mpQP.f)], Matrix{Float64}(mpQP.A), [B vec(mpQP.b)]
    n = size(A,2)
    ineq_ids = setdiff(1:size(A,1),eq_ids)
    Ae, Ai = A[eq_ids,:], A[ineq_ids,:]

    # Choose the pivots that give the sparsest inequality constraints, trying the given and the reversed order
    # of the variables (e.g., to keep the control inputs in MPC, whether they are listed first or last)
    best = nothing
    for order in (1:n, n:-1:1)
        pivots = independent_columns(Ae,order)
        isnothing(pivots) && return nothing
        free = setdiff(1:n,pivots)
        LU = lu(Ae[:,pivots])
        Z, T = zeros(n,length(free)), zeros(n,size(Bb,2))
        Z[free,:] = I(length(free))
        Z[pivots,:] = -(LU\Ae[:,free])
        T[pivots,:] = LU\Bb[eq_ids,:]
        AZ = Ai*Z
        nnz = count(abs.(AZ) .> 1e-10*maximum(abs,AZ;init=1.0))
        (isnothing(best) || nnz < best.nnz) && (best = (;Z,T,nnz))
    end
    Z, T = best.Z, best.T

    Ffr = Z'*(H*T + Ff)
    Bbr = Bb[ineq_ids,:]-Ai*T
    red = (H=Z'*H*Z, f=Ffr[:,end], F=Ffr[:,1:end-1], A=Ai*Z, b=Bbr[:,end], B=Bbr[:,1:end-1])
    if(hasproperty(mpQP,:stage_ids) && !isnothing(mpQP.stage_ids))
        red = merge(red,(stage_ids=mpQP.stage_ids[ineq_ids],))
    end
    out_inds = hasproperty(mpQP,:out_inds) && !isnothing(mpQP.out_inds) ? mpQP.out_inds : 1:n
    return (mpQP=red, Z, T, eq_ids, ineq_ids, H, Ff, Ae, Ai, out_inds)
end

# Express the solution of the reduced problem in the original variables and constraints. The regions are in
# normalized parameters θn, with θ[free] = θn./scaling + center and θ[fix_ids] = fix_vals.
function expand_solution(sol, prob, elim, fix_ids, fix_vals, symmetric)
    nth, nf = size(elim.T,2)-1, length(sol.scaling)
    L = zeros(nth+1,nf+1) # [θ;1] = L*[θn;1]
    L[[setdiff(1:nth,fix_ids); nth+1],:] = [Diagonal(1 ./ sol.scaling) sol.translation; zeros(1,nf) 1]
    L[fix_ids,end] = fix_vals
    CRs = map(sol.CRs) do cr
        z = cr.z*elim.Z' + L'*elim.T' # (all variables, since the reduced problem has no out_inds)
        AS = [elim.eq_ids; elim.ineq_ids[cr.AS]]
        lam = cr.lam
        if sol.settings.store_dual # multipliers of the equality constraints from H z + f + Fθ + Aᵢ'λᵢ + Aₑ'λₑ = 0
            R = z*elim.H + L'*elim.Ff' + cr.lam*elim.Ai[cr.AS,:]
            lam = [-(elim.Ae'\R')' cr.lam]
        end
        p = sortperm(AS)
        CriticalRegion(AS[p], cr.Ath, cr.bth, z[:,elim.out_inds], isempty(lam) ? lam : lam[:,p], cr.th)
    end
    return Solution(prob, CRs, sol.scaling, sol.translation, sol.settings, sol.status, symmetric)
end
