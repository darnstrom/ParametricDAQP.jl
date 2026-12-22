using ParametricDAQP
using PolyDAQP
using Test
using LinearAlgebra
using DAQPBase
const DAQP = DAQPBase
using Random
global templib

Random.seed!(1234)
include("utils.jl")

@testset "ParametricDAQP.jl" begin
    n,m,nth = 5,20,6
    rel_tol = 1e-5

    opts = ParametricDAQP.Settings()
    opts.store_points=true
    opts.store_dual=true


    mpQP,Θ = generate_mpQP(n,m,nth)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);

    # Test for 10000 random points
    N = 10000
    ths = 2*rand(nth,N).-1;
    containment_inds = zeros(Int,N)
    errs_primal,errs_dual = zeros(N),zeros(N)
    for n = 1:N
        θ = ths[:,n]
        inds = pointlocation(θ,sol.CRs);
        containment_inds[n]=length(inds)
        AS = sol.CRs[inds[1]].AS
        xsol = sol.CRs[inds[1]].z'*[θ;1]
        λsol = sol.CRs[inds[1]].lam'*[θ;1]
        f = mpQP.f[:,1]+mpQP.F*θ
        b = mpQP.b[:,1]+mpQP.B*θ
        xref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(2m),mpQP.senses);
        @test xref ≈ xsol atol=1e-4 rtol=1e-4
        @test λsol ≈ info.λ[sol.CRs[inds[1]].AS] atol=1e-4 rtol=1e-4
    end
    @test ~any(containment_inds.==0) # No holes
    @test sum(containment_inds.>1) < 0.01*N # Not more than 1% overlap
end

@testset "Unsymmetric parameter region " begin
    n,m,nth = 3,10,4
    rel_tol = 1e-5

    opts = ParametricDAQP.Settings()
    opts.store_points=true
    opts.store_dual=true


    mpQP,Θ = generate_mpQP(n,m,nth)
    Θ.lb[:] = -(rand(nth).+2) # Make unsymmetric
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);

    # Test for 10000 random points
    N = 10000
    ths = 2*rand(nth,N).-1;
    containment_inds = zeros(Int,N)
    errs_primal,errs_dual = zeros(N),zeros(N)
    for n = 1:N
        θ = ths[:,n]
        CRs = ParametricDAQP.get_critical_regions(sol)
        inds = pointlocation(θ,CRs);
        containment_inds[n]=length(inds)
        AS = CRs[inds[1]].AS
        xsol = CRs[inds[1]].z'*[θ;1]
        λsol = CRs[inds[1]].lam'*[θ;1]
        f = mpQP.f[:,1]+mpQP.F*θ
        b = mpQP.b[:,1]+mpQP.B*θ
        xref,fval,exitflag,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(2m),mpQP.senses);
        @test xref ≈ xsol atol=1e-5 rtol=1e-5
        @test λsol ≈ info.λ[sol.CRs[inds[1]].AS] atol=1e-5 rtol=1e-5
    end
    @test ~any(containment_inds.==0) # No holes
    @test sum(containment_inds.>1) < 0.01*N # Not more than 1% overlap
end

# Example 2 in Ahmadi-Moshkenani 2018
@testset "Full-dim LICQ" begin
    n, nth = 4,2
    H = diagm(ones(n))
    f = zeros(n,1)
    F = zeros(n,nth)
    A = [[1 0;
         -1 0;
         0 1;
         0 -1;] -ones(4,1) 0.5*ones(4,1)]
    b = -ones(4,1)
    B = [1.0 0; -1 0; 0 -1; 1 1];
    mpQP = (H=H,f=f,F=F,
            A=A,b=b,B=B)
    Θ = (ub=2*ones(nth),lb=-2*ones(nth))

    opts = ParametricDAQP.Settings()
    opts.verbose=1;
    opts.postcheck_rank=true
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
end

# Non facet to facet
@testset "Violated Facet-to-facet" begin
    n, nth = 3,2
    H = diagm(ones(n))
    f = zeros(n,1)
    F = zeros(n,nth)
    A = [1 0 -1;
         -1 0 -1;
         0 1 -1;
         0 -1 -1;
         3/4 16/25 -1;
         -3/4 -16/25 -1]
    b = -ones(6);
    B = [1.0 0; -1 0; 0 -1; 0 1;1 0; -1 0]

    mpQP = (H=H,f=f,F=F,
            A=A,b=b,B=B)
    Θ = (ub=1.5*ones(nth),lb=-1.5*ones(nth))

    opts = Dict("store_points"=>true, "verbose"=>1, "lowdim_tol" => 0)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test length(sol.CRs) == 27
    # Remove lower dimensional regions
    opts = Dict("store_points"=>true, "verbose"=>1, "lowdim_tol"=>1e-9)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test length(sol.CRs) == 12
end


@testset "Lower-dimensional critical regions with SCS" begin
    n, nth = 2,1
    H = diagm(ones(n))
    f = zeros(n,1)
    F = zeros(n,nth)
    A = [0 -1.0;
         -1.0 0;
         0 -1;
         1 1;
         -1 0]
    b = [0;0;-1.0;3;-1]
    B = [[-0.5; -0.5; 0; 0; 0] zeros(5,0)]

    mpQP = (H=H,f=f,F=F,
            A=A,b=b,B=B)
    Θ = (ub=5*ones(nth),lb=1*ones(nth))

    opts = ParametricDAQP.Settings()
    opts.verbose=1;
    opts.store_points=true
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    # The solution is max(1,θ/2) for θ ≤ 3 (where the multipliers are constant for θ ≤ 2)
    CRs = ParametricDAQP.get_critical_regions(sol)
    for θ in (1.2,1.8,2.5)
        cr = CRs[findfirst(cr -> all(cr.Ath'*[θ] .≤ cr.bth), CRs)]
        @test cr.z'*[θ;1] ≈ fill(max(1,θ/2),2)
    end
end

@testset "Basic SISO Example from Bemporad et al. 2002" begin
    # Setup mpQP
    H =  [1.5064 0.4838; 0.4838 1.5258];
    f = zeros(2,1)
    F = [9.6652 5.2115; 7.0732 -7.0879];
    A = [1.0 0; -1 0; 0 1; 0 -1];
    B = zeros(4,2);
    b = 2*ones(4);
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Setup parameter region of interest
    ub,lb  = 1.5*ones(2), -1.5*ones(2)
    Θ = (ub=ub,lb=lb)

    # Solve mpQP over desired region
    opts = ParametricDAQP.Settings()
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    bst = ParametricDAQP.build_tree(sol)
    bst_clip = ParametricDAQP.build_tree(sol;clipping=true)

    # Compare bst with QP solution
    N = 1000
    ths = 1.5*(2*rand(2,N).-1);
    errs = zeros(N)
    errs_clip = zeros(N)
    for n = 1:N
        θ = ths[:,n]
        xbst = ParametricDAQP.evaluate(bst,θ)
        xbst_clip = ParametricDAQP.evaluate(bst_clip,θ)
        f = mpQP.f[:,1]+mpQP.F*θ
        b = mpQP.b[:,1]+mpQP.B*θ
        xref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b);
        errs[n] = norm(xref-xbst)

        errs_clip[n] = norm(xref-xbst_clip)
    end
    @test all(errs.< 1e-5)
    @test all(errs_clip.< 1e-5)
end

@testset "Zero rows in A" begin
    n,m,nth = 3,10,4
    tol = 1e-5

    opts = ParametricDAQP.Settings()


    mpQP,Θ = generate_mpQP(n,m,nth)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    Nref = length(sol.CRs)

    # Append some zero rows
    H = mpQP.H
    f = mpQP.f
    F = mpQP.F
    A = [mpQP.A;zeros(nth,n)]
    b = [mpQP.b;ones(nth)]
    B = [mpQP.B;-I(nth)]
    bounds_table = [mpQP.bounds_table;2m+1:2m+nth]
    senses = [mpQP.senses;zeros(Cint,nth)]
    mpQP = (H=H,f=f,F=F,
                A=A,b=b,B=B,bounds_table=bounds_table,senses=senses)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test Nref == length(sol.CRs)
end

@testset "Fixed parameters" begin
    n,m,nth = 3,10,4
    tol = 1e-5

    opts = ParametricDAQP.Settings()


    mpQP,Θ = generate_mpQP(n,m,nth)
    Θfix = (lb=[0;0;Θ.lb[3:4]],ub=[0;0;Θ.ub[3:4]])
    sol,info = ParametricDAQP.mpsolve(mpQP,Θfix;opts);
    Nref = length(sol.CRs)

    # Append some zero rows
    H = mpQP.H
    f = mpQP.f
    F = mpQP.F[:,3:4]
    A = mpQP.A
    b = mpQP.b
    B = mpQP.B[:,3:4]
    bounds_table = mpQP.bounds_table
    senses = mpQP.senses
    mpQP = (H=H,f=f,F=F,
                A=A,b=b,B=B,bounds_table=bounds_table,senses=senses)
    sol,info = ParametricDAQP.mpsolve(mpQP,(lb=Θ.lb[3:4], ub = Θ.ub[3:4]);opts);
    @test Nref == length(sol.CRs)
end

@testset "Equality constraint" begin
    n,m,nth = 3,10,4

    mpQP,Θ = generate_mpQP(n,m,nth)
    mpQP.senses[5] = DAQPBase.EQUALITY

    opts = ParametricDAQP.Settings()
    opts.store_dual=true
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    for cr in sol.CRs
        @test 5 ∈ cr.AS
    end
    # Test for 10000 random points
    N = 10000
    ths = 2*rand(nth,N).-1;
    containment_inds = zeros(Int,N)
    errs_primal,errs_dual = zeros(N),zeros(N)
    for n = 1:N
        θ = ths[:,n]
        inds = pointlocation(θ,sol.CRs);
        containment_inds[n]=length(inds)
        xsol = sol.CRs[inds[1]].z'*[θ;1]
        λsol = sol.CRs[inds[1]].lam'*[θ;1]
        f = mpQP.f[:,1]+mpQP.F*θ
        b = mpQP.b[:,1]+mpQP.B*θ
        xref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(2m),mpQP.senses);
        @test λsol ≈ info.λ[sol.CRs[inds[1]].AS] atol=1e-4 rtol=1e-4
        @test xref ≈ xsol atol=1e-4 rtol=1e-4
    end
    @test ~any(containment_inds.==0) # No holes
    @test sum(containment_inds.>1) < 0.01*N # Not more than 1% overlap
end

@testset "Primal degenerate LP" begin
    H =  zeros(4,4);
    f = [1.0;1.0;0;0]
    F = zeros(4,2)
    A = [-1.0 0 0 0;
         -1 0 -1 0;
         -1 0 0 0;
         -1 0 1 0;
         0 -1 -1 0;
         0 -1 -1 -1;
         0 -1 1 0;
         0 -1 1 1;
         0 0 1 0;
         0 0 -1 0;
         0 0 0 1;
         0 0 0 -1]
    B = [1.0 1;
         0 1;
         -1 -1;
         0 -1;
         1 2;
         0 1;
         -1 -2;
         0 -1;
         0 0;
         0 0;
         0 0;
         0 0]

    b = [zeros(8);ones(4)];
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Setup parameter region of interest
    ub,lb  = 2.5*ones(2), -2.5*ones(2)
    Θ = (ub=ub,lb=lb)

    # Solve mpQP over desired region
    opts = ParametricDAQP.Settings()
    opts.lowdim_tol = 1e-9
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
end

@testset "Dual degenerate LP" begin
    H =  zeros(2,2);
    f = [-2.0;-1-0]
    F = zeros(2,2)
    A = [1.0 3;
         2 1;
         1 0;
         -1 0;
         0 -1]
    B = [-2.0 1;
         1 -2;
         1 1;
         0 0;
         0 0;
        ]
    b = [9.0;8;4;0;0];

    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B, out_inds=[1])

    # Setup parameter region of interest
    ub,lb  = 10*ones(2), -10*ones(2)
    Θ = (ub=ub,lb=lb)

    opts = ParametricDAQP.Settings()
    opts.lowdim_tol = 1e-9
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
end

@testset "Numerically LICQ-violating active sets (triple integrator MPC)" begin
    # Condensed MPC with |u| ≤ 1 and |x_k| ≤ 1. Some active sets violate LICQ, but cholesky still succeeds,
    # which previously made the exploration blow up (~2.1M explored active sets)
    nx, N = 3, 8
    A = [1.0 1 0; 0 1 1; 0 0 1]; B = [0.0, 0, 1]
    Φ = reduce(vcat, [A^k for k in 1:N])
    Γ = zeros(nx*N, N)
    for k in 1:N, j in 1:k
        Γ[(k-1)*nx+1:k*nx, j] = A^(k-j)*B
    end
    G = [I(N); Γ]; E = [zeros(N,nx); Φ]; bb = ones(N + nx*N)
    mpQP = (H=Γ'Γ+I, f=zeros(N), F=Γ'Φ, A=[G; -G], b=[bb; bb], B=[-E; E])
    Θ = (lb=fill(-1.5,nx), ub=fill(1.5,nx))

    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0));
    @test info.status == :Solved
    @test info.nCR == 9
    @test info.nExplored < 5000

    # Compare with DAQP for random parameters
    CRs = ParametricDAQP.get_critical_regions(sol)
    nfail = 0
    for _ in 1:1000
        θ = Θ.lb + rand(nx).*(Θ.ub-Θ.lb)
        x,_,exitflag,_ = DAQP.quadprog(mpQP.H, mpQP.f+mpQP.F*θ, mpQP.A, mpQP.b+mpQP.B*θ)
        exitflag == 1 || continue
        i = findfirst(cr -> all(cr.Ath'*θ .≤ cr.bth .+ 1e-8), CRs)
        (isnothing(i) || norm(CRs[i].z'*[θ;1]-x) > 1e-6) && (nfail += 1)
    end
    @test nfail == 0
end

# Test settings
@testset "Settings" begin
    # Setup mpQP
    H =  [1.5064 0.4838; 0.4838 1.5258];
    f = zeros(2,1)
    F = [9.6652 5.2115; 7.0732 -7.0879];
    A = [1.0 0; -1 0; 0 1; 0 -1];
    B = zeros(4,2);
    b = 2*ones(4);
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Setup parameter region of interest
    ub,lb  = 1.5*ones(2), -1.5*ones(2)
    Θ = (ub=ub,lb=lb)

    # Solve mpQP over desired region
    opts = ParametricDAQP.Settings()
    opts.region_limit = 1;
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test sol.status == :RegionLimitReached
    opts.region_limit = 1e12;
    opts.time_limit = 0;
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test sol.status == :TimeLimitReached
    opts.region_limit = 1e12;
    opts.time_limit = 1e12;
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    @test sol.status == :Solved

    status = ParametricDAQP.codegen(sol; dir=tempname())
    @test status > 0
    status = ParametricDAQP.codegen(sol; dir=tempname(),max_reals = 1)
    @test status < 0
end


# Test settings
@testset "C-generated BST" begin
    # Setup mpQP
    H =  [1.5064 0.4838; 0.4838 1.5258];
    f = zeros(2,1)
    F = [9.6652 5.2115; 7.0732 -7.0879];
    A = [1.0 0; -1 0; 0 1; 0 -1];
    B = zeros(4,2);
    b = 2*ones(4);
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Get a reference point
    θ = [-0.75;0.5]
    f = mpQP.f[:,1]+mpQP.F*θ
    b = mpQP.b[:,1]+mpQP.B*θ
    zref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(4),zeros(Cint,4));
    λref = info.λ

    # Setup parameter region of interest
    ub,lb  = 1.5*ones(2), -1.5*ones(2)
    Θ = (ub=ub,lb=lb)

    opts = ParametricDAQP.Settings()
    opts.store_dual=true
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);

    srcdir = tempname()
    status = ParametricDAQP.codegen(sol; dir=srcdir, c_float_store="float", float_type="double")
    if(!isnothing(Sys.which("gcc")))
        testlib = "tree_test."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib pdaqp.c`; dir=srcdir))
        z = zeros(2)
        global templib = joinpath(srcdir,testlib)
        ccall(("pdaqp_evaluate", templib), Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}), θ,z)
        @test norm(z - zref)/norm(z) < 1e-6
    end
    srcdir = tempname()
    status = ParametricDAQP.codegen(sol; dir=srcdir,dual=true)
    if(!isnothing(Sys.which("gcc")))
        testlib = "tree_test."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib "pdaqp.c"`; dir=srcdir))
        z, λ = zeros(Cfloat, 2), zeros(Cfloat, 4)
        global templib = joinpath(srcdir,testlib)
        ccall(("pdaqp_evaluate", templib), Cvoid, (Ptr{Cfloat}, Ptr{Cfloat}, Ptr{Cfloat}), Cfloat.(θ),z,λ)
        @test norm(z - zref)/norm(z) < 1e-6
        @test norm(λ - λref)/norm(λ) < 1e-6
    end
end

@testset "BST" begin
    n,m,nth = 6,10,3
    mpQP,Θ = generate_mpQP(n,m,nth)
    opts = ParametricDAQP.Settings()
    opts.verbose = 0
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    bst = ParametricDAQP.build_tree(sol)
    N = length(bst.hp_list)
    @test length(bst.children) == 2N
    @test all(1 .<= bst.children .<= N+length(bst.feedbacks))
    for k = 1:1000
        θ = 2*rand(nth).-1
        z = evaluate_solution(sol,θ)
        isnothing(z) && continue
        @test norm(ParametricDAQP.evaluate(bst,θ) - z) < 1e-6
    end
end

@testset "Grouping of feedbacks" begin
    # Copies on different sides of a grid line (multiple of tol) are the same feedback
    Zs = [[1.0 0.5; 0.0 2.0], [0.3 0.5; 0.0 2.0], [1.0-1e-12 0.5+1e-12; -1e-12 2.0], [1.0+1e-12 0.5-1e-12; 1e-12 2.0]]
    fbs,ids = ParametricDAQP.get_feedbacks([(z=z,) for z in Zs])
    @test ids == [1,2,1,1]
    @test fbs == Zs[1:2]
    # Same sum, but different feedbacks
    _,ids = ParametricDAQP.get_feedbacks([(z=[1.0 2.0],), (z=[2.0 1.0],)])
    @test ids == [1,2]
end

@testset "Grouping of halfplanes" begin
    reg(facets...) = (Ath=hcat([f[1:2] for f in facets]...), bth=[f[3] for f in facets])
    # Copies that only differ by sign and rounding errors (also around zero) are the same halfplane
    CRs = [reg([0.0,1.0,0.5]), reg([-1e-13,-1.0,-0.5+1e-13]), reg([1e-13,1.0-1e-13,0.5-1e-13])]
    hps,reg2hp = ParametricDAQP.get_halfplanes(CRs)
    @test size(hps,2) == 1
    @test [r[1] for r in reg2hp] == [1,-1,1]
    # Halfplanes that are close, but different, are kept apart
    hps,reg2hp = ParametricDAQP.get_halfplanes([reg([0.6,0.8,0.512345]), reg([-0.6,-0.8,-0.512347])])
    @test size(hps,2) == 2
    # Bounds on the parameters are not included
    hps,reg2hp = ParametricDAQP.get_halfplanes([reg([1.0,0.0,1.0],[0.6,0.8,0.5],[1e-13,-1.0,1.0-1e-13])])
    @test size(hps,2) == 1
end

@testset "Thin sets" begin
    # {θ : |a'θ - b| ≤ w} for nearly parallel constraints is nonempty iff w ≥ 0
    ws = ParametricDAQP.setup_daqp_workspace(4,50)
    all_correct = true
    for k in 1:500, w in (1e-7,1e-6,-1e-7,-1e-6)
        a = normalize(randn(4)); θ = rand(4).-0.5
        R = randn(4,5); R ./= norm.(eachcol(R))'
        ws.A[:,1] = a;  ws.b[1] = a'*θ+w
        ws.A[:,2] = -a; ws.b[2] = -a'*θ+w
        ws.A[:,3:7] = R; ws.b[3:7] = R'*θ .+ 0.1
        all_correct &= ParametricDAQP.is_nonempty(ws,7) == (w > 0)
    end
    @test all_correct
    ParametricDAQP.DAQPBase.free_c_workspace(ws.p)
end

@testset "Bounds on linear functions over polytopes" begin
    # is_bounded_below should agree with the minimum from an LP (also if it is close to the threshold)
    nth = 3
    ws = ParametricDAQP.setup_daqp_workspace(nth,50)
    box, bbox = [I(nth) -I(nth)], ones(2nth)
    all_correct = true
    for k in 1:200
        A = randn(nth,6); A ./= norm.(eachcol(A))'
        b, c = A'*(rand(nth).-0.5) .+ 0.2*rand(), k == 1 ? zeros(nth) : 10.0^rand(-3:1)*randn(nth)
        x,exitflag = ParametricDAQP.solve_lp(c,[box A],[bbox;b])
        @test exitflag == 1
        for δ in (-1,-1e-6,-1e-8,1e-8,1e-6,1), point in (nothing,x)
            all_correct &= ParametricDAQP.is_bounded_below(ws,c,dot(c,x)+δ,box,bbox,A,b;point) == (δ < 0)
        end
    end
    @test all_correct
    # Always true for an empty set, and the LP is used if the workspace is too small
    Ae,be = [1.0 -1; 0 0; 0 0], [-0.1,-0.1]
    @test ParametricDAQP.is_bounded_below(ws,[0.0,1,0],0.5,box,bbox,Ae,be)
    small = merge(ws,(A=ws.A[:,1:5],b=ws.b[1:5]))
    @test ParametricDAQP.is_bounded_below(small,[0.0,1,0],-0.9,box,0.5*bbox,zeros(nth,0),zeros(0))
    @test !ParametricDAQP.is_bounded_below(small,[0.0,1,0],-0.1,box,0.5*bbox,zeros(nth,0),zeros(0))
    ParametricDAQP.DAQPBase.free_c_workspace(ws.p)
end

@testset "Infeasible pairs of constraints" begin
    # The pairs should be the same as when each feasibility problem is solved from scratch
    function reference(prob,Θ,ids)
        A,B = prob isa ParametricDAQP.MPLDP ? (prob.M,prob.d) : (prob.A,prob.B)
        Alift = [-B[1:end-1,:]' A; Θ.A' zeros(length(Θ.b),prob.n)]
        masks = zeros(UInt64,size(B,2))
        for i in ids, j in ids
            sense = zeros(Cint,size(Alift,1))
            sense[[prob.eq_ids;i;j]] .= DAQPBase.EQUALITY
            exitflag = DAQPBase.quadprog(zeros(0,0),zeros(0),Alift,[B[end,:];Θ.b],Float64[],sense)[3]
            (i == j || exitflag < 0) && (masks[i] |= UInt64(1) << (j-1))
        end
        return masks
    end
    n,m,nth = 4,8,2
    for k in 1:10, singular in (false,true), eq_ids in (Int[],[2])
        M,A = randn(n,n),randn(m,n)
        singular && (M[:,1] .= 0)
        # With opposite, identical, and parallel constraints
        mpQP = (H=M'*M+(singular ? 0 : 1)*I(n), f=randn(n), F=randn(n,nth), A=[A;-A;A[1:2,:];A[3:4,:]],
                b=[ones(2m+2);2*ones(2)], B=zeros(2m+4,nth), eq_ids=eq_ids)
        Θ = (ub=ones(nth),lb=-ones(nth),A=ones(nth,1),b=[0.5])
        prob = ParametricDAQP.setup_mpp(mpQP)
        prob,Θ,_ = ParametricDAQP.normalize_parameters(prob,Θ)
        ids = setdiff(1:2m+4,eq_ids)
        ws = ParametricDAQP.setup_workspace(Θ,2m+4)
        @test ParametricDAQP.get_ignore_masks(prob,Θ,UInt64,ids,ws) == reference(prob,Θ,ids)
        DAQPBase.free_c_workspace(ws.DAQP_workspace)
    end
end

@testset "BST with a single region" begin
    mpQP = (H=[1.0;;], f=[0.0], F=[-1.0;;], A=[1.0; -1.0;;], b=[1.0, 1.0], B=zeros(2,1))
    sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=[0.1],ub=[0.5]);opts=Dict(:verbose=>0))
    @test length(sol.CRs) == 1
    bst = ParametricDAQP.build_tree(sol;verbose=0)
    @test ParametricDAQP.evaluate(bst,[0.25]) ≈ [0.25]
end

@testset "BST certification" begin
    # Random mpQP
    n,m,nth = 6,10,3
    mpQP,Θ = generate_mpQP(n,m,nth)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0))
    bst = ParametricDAQP.build_tree(sol;verbose=0)
    cert = ParametricDAQP.certify_tree(bst,sol;verbose=0)
    @test cert.certified
    # A tree with swapped feedbacks should not be certified
    fbs = copy(bst.feedbacks); fbs[1],fbs[2] = fbs[2],fbs[1]
    bad = ParametricDAQP.BinarySearchTree(bst.halfplanes,fbs,bst.hp_list,bst.children,bst.depth,bst.duals,bst.clipping)
    @test !ParametricDAQP.certify_tree(bad,sol;verbose=0).certified

    # Triple integrator: close halfplanes, and copies of halfplanes that are close to the coordinate planes
    dt,N,nx = 0.2,10,3
    A,B = [1 dt dt^2/2; 0 1 dt; 0 0 1], [dt^3/6; dt^2/2; dt]
    Φ = vcat([A^k for k in 1:N]...)
    Γ = zeros(nx*N,N)
    for i in 1:N, j in 1:i
        Γ[(i-1)*nx+1:i*nx,j] = A^(i-j)*B
    end
    H = Γ'*Γ+0.1*I(N)
    mpQP = (H=(H+H')/2, f=zeros(N), F=Γ'*Φ, A=[I(N);-I(N);Γ;-Γ], b=[ones(2N);4*ones(2*nx*N)],
            B=[zeros(2N,nx);-Φ;Φ], out_inds=[1])
    Θ = (ub=3*ones(nx), lb=-3*ones(nx))
    sol,_ = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0))
    # Exact trees, and approximate trees (smaller, with an error that is below max_error)
    for clipping in (false,true)
        bst = ParametricDAQP.build_tree(sol;verbose=0,clipping)
        @test ParametricDAQP.certify_tree(bst,sol;verbose=0).certified
        @test isempty(bst.clipping) == !clipping
        bst_approx = ParametricDAQP.build_tree(sol;verbose=0,clipping,max_error=0.01)
        cert = ParametricDAQP.certify_tree(bst_approx,sol;verbose=0,tol=0.01+1e-6)
        @test cert.certified
        @test cert.max_error > 1e-6
        @test length(bst_approx.hp_list) < length(bst.hp_list)
        N = length(bst_approx.hp_list) # All feedbacks are used
        @test sort(unique(c-N for c in bst_approx.children if c > N)) == 1:length(bst_approx.feedbacks)
    end

    # Two connected masses: some nodes contain regions that cannot be separated by the halfplanes
    # (since some regions in the solution overlap in sets with a radius of about 1e-7)
    E = exp(0.3*[0 0 1 0 0 0; 0 0 0 1 0 0; -2 1 -0.2 0 1 0; 1 -2 0 -0.2 0 1; zeros(2,6)])
    sol2,_ = ParametricDAQP.mpsolve(generate_mpc(E[1:4,1:4],E[1:4,5:6],4,1.0),(lb=-ones(4),ub=ones(4));opts=Dict(:verbose=>0))
    for clipping in (false,true)
        bst = ParametricDAQP.build_tree(sol2;verbose=0,clipping)
        @test ParametricDAQP.certify_tree(bst,sol2;verbose=0,eps=1e-6).certified
    end

    # With certify=true, build_tree warns if the tree is not certified (here: an impossible feedback tolerance)
    @test_logs (:warn,r"does not give the correct solution") match_mode=:any ParametricDAQP.build_tree(sol;verbose=0,clipping=false,fb_tol=0.3,certify=true)
    @test_logs ParametricDAQP.build_tree(sol;verbose=0,clipping=false,certify=true)
end

@testset "Folding of BST" begin
    # The subtree A = (hp 2 -> feedbacks 1/2) appears under the root and under node (hp 3), and should be shared:
    #   root (hp 1) -> A, (hp 3 -> A, feedback 3)
    hp_list   = [1, 2, 3, 1, 2, 2, 3, 1, 2]
    jump_list = [1, 2, 3, 0, 0, 2, 0, 0, 0]
    hps, children, root = ParametricDAQP.fold_tree(hp_list, jump_list)
    @test root == 1
    @test hps == [1, 2, 3]
    @test children == [2, 3, 4, 5, 2, 6] # leaves are encoded as 3 + feedback id

    # A node with two identical subtrees is superfluous (here the root -> only A remains)
    hps, children, root = ParametricDAQP.fold_tree([1, 2, 2, 1, 2, 1, 2], [1, 2, 3, 0, 0, 0, 0])
    @test hps == [2] && children == [2, 3] && root == 1

    # Shared leaves: both children are leaves with the same feedback -> the tree collapses to a single leaf
    hps, children, root = ParametricDAQP.fold_tree([1, 7, 7], [1, 0, 0])
    @test isempty(hps) && isempty(children) && root == 7
end

@testset "Integer type in generated BST code" begin
    # Synthetic tree with more nodes than fit in an unsigned short (a chain of internal nodes)
    N = 70_000
    children = [isodd(k) ? N+1 : (k÷2 < N ? k÷2+1 : N+1) for k in 1:2N]
    bst = ParametricDAQP.BinarySearchTree(reshape([1.0, 0.0],2,1), [zeros(2,1)], ones(Int,N), children,
                                          N, Matrix{Float64}[], zeros(0,2))
    @test ParametricDAQP.evaluate(bst,[-1.0]) == zeros(1)

    srcdir = tempname()
    ParametricDAQP.codegen(bst; dir=srcdir)
    @test occursin("typedef unsigned int c_int;", read(joinpath(srcdir,"pdaqp.h"),String))

    @test_logs (:warn, r"do not fit in int_type") ParametricDAQP.codegen(bst; dir=tempname(), int_type="unsigned short")

    # A small tree still uses unsigned short
    small = ParametricDAQP.BinarySearchTree(reshape([1.0, 0.0],2,1), [zeros(2,1), reshape([0.0, 1.0],2,1)], [1], [2, 3],
                                            1, Matrix{Float64}[], zeros(0,2))
    @test ParametricDAQP.evaluate(small,[1.0]) == zeros(1)  # θ > 0: above the halfplane -> feedback 1
    @test ParametricDAQP.evaluate(small,[-1.0]) == [1.0]    # θ ≤ 0: below the halfplane -> feedback 2
    srcdir = tempname()
    ParametricDAQP.codegen(small; dir=srcdir)
    @test occursin("typedef unsigned short c_int;", read(joinpath(srcdir,"pdaqp.h"),String))
end

@testset "Implicit codegen with post transform" begin
    H = Float64[1 0; 0 1]
    f = zeros(2,1)
    F = zeros(2,1)
    A = Float64[1 1]
    bu = Float64[2; 2; 0]
    bl = Float64[0; 0; 0]
    B = Float64[0; 0; 1;;]
    senses = Cint[0, 0, DAQPBase.EQUALITY]
    mpQP = (H=H, f=f, F=F, A=A, bu=bu, bl=bl, B=B, senses=senses)

    reduced_mpQP = ParametricDAQP.preprocess_eliminate_equalities(mpQP)
    @test size(reduced_mpQP.H, 1) == 1
    @test size(reduced_mpQP.post_transform[1], 1) == 2

    srcdir = tempname()
    ParametricDAQP.codegen_implicit(reduced_mpQP; dir=srcdir, fname="implicit_test", src=true)
    @test isfile(joinpath(srcdir, "implicit_test.c"))

    if !isnothing(Sys.which("gcc"))
        testlib = "implicit_test." * Base.Libc.Libdl.dlext
        daqp_lib = DAQPBase.libdaqp
        daqp_libdir = dirname(daqp_lib)
        run(Cmd(`gcc -lm -fPIC -O3 -shared -o $testlib implicit_test.c $daqp_lib -Wl,-rpath,$daqp_libdir`; dir=srcdir))
        templib = joinpath(srcdir, testlib)
        libhandle = Base.Libc.Libdl.dlopen(templib)
        solve_ptr = Base.Libc.Libdl.dlsym(libhandle, :implicit_test_solve)

        for θ in ([0.0], [0.25], [1.0], [1.75])
            z = zeros(Cdouble, 2)
            exitflag = ccall(solve_ptr, Cint,
                             (Ptr{Cdouble}, Ptr{Cdouble}), Cdouble.(θ), z)
            fθ = mpQP.f[:,1] + mpQP.F * θ
            buθ = mpQP.bu + mpQP.B * θ
            blθ = mpQP.bl + mpQP.B * θ
            xref, _, exitflag_ref, _ = DAQP.quadprog(mpQP.H, fθ, mpQP.A, buθ, blθ, mpQP.senses)
            @test exitflag == DAQPBase.OPTIMAL
            @test exitflag_ref == DAQPBase.OPTIMAL
            @test norm(z - xref) < 1e-8
        end

        Base.Libc.Libdl.dlclose(libhandle)
    end
end
@testset "C-generated BST with store_transpose" begin
    # Setup mpQP
    H =  [1.5064 0.4838; 0.4838 1.5258];
    f = zeros(2,1)
    F = [9.6652 5.2115; 7.0732 -7.0879];
    A = [1.0 0; -1 0; 0 1; 0 -1];
    B = zeros(4,2);
    b = 2*ones(4);
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Get a reference point
    θ = [-0.75;0.5]
    f = mpQP.f[:,1]+mpQP.F*θ
    b = mpQP.b[:,1]+mpQP.B*θ
    zref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(4),zeros(Cint,4));

    # Setup parameter region of interest
    ub,lb  = 1.5*ones(2), -1.5*ones(2)
    Θ = (ub=ub,lb=lb)

    opts = ParametricDAQP.Settings()
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);

    srcdir = tempname()
    status = ParametricDAQP.codegen(sol; dir=srcdir, store_transpose=true, store_offset=true)
    @test status > 0
    if(!isnothing(Sys.which("gcc")))
        testlib = "tree_test."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib pdaqp.c`; dir=srcdir))
    end
end

@testset "Compressed BST in generated code" begin
    # Evaluate the generated code in the points given by the columns of X
    function evaluate_c(bst,X,::Type{T};kwargs...) where {T}
        srcdir = tempname()
        ParametricDAQP.codegen(bst;dir=srcdir,float_type=(T == Float32 ? "float" : "double"),kwargs...)
        testlib = "tree_test."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -fPIC -O3 -shared -o $testlib pdaqp.c`; dir=srcdir))
        z, λ = zeros(T,size(bst.feedbacks[1],2)), zeros(T,isempty(bst.duals) ? 0 : size(bst.duals[1],2))
        lib = Base.Libc.Libdl.dlopen(joinpath(srcdir,testlib))
        f = Base.Libc.Libdl.dlsym(lib,:pdaqp_evaluate)
        out = map(eachcol(X)) do x
            isempty(λ) ? ccall(f,Cvoid,(Ptr{T},Ptr{T}),T.(x),z) : ccall(f,Cvoid,(Ptr{T},Ptr{T},Ptr{T}),T.(x),z,λ)
            [z;λ]
        end
        Base.Libc.Libdl.dlclose(lib)
        return reduce(hcat,out), read(joinpath(srcdir,"pdaqp.c"),String)
    end
    # A problem for which the facet-to-facet property does not hold (with several outputs) and an MPC problem
    f2f = (H=diagm(ones(3)), f=zeros(3,1), F=zeros(3,2), b=-ones(6), B=[1.0 0; -1 0; 0 -1; 0 1;1 0; -1 0],
           A=[1 0 -1; -1 0 -1; 0 1 -1; 0 -1 -1; 3/4 16/25 -1; -3/4 -16/25 -1])
    N, Ad, Bd = 4, [1.0 1; 0 1], [0.5;1.0]
    Φ = reduce(vcat,[Ad^k for k in 1:N])
    Γ = reduce(vcat,[reduce(hcat,[k >= j ? Ad^(k-j)*Bd : zeros(2) for j in 1:N]) for k in 1:N])
    mpc = (H=Γ'*Γ+0.1*I(N), f=zeros(N), F=Γ'*Φ, A=[I(N);-I(N);Γ;-Γ], b=[ones(2N);3*ones(4N)],
           B=[zeros(2N,2);-Φ;Φ])
    for (mpQP,lim) in ((f2f,1.5),(mpc,3.0)), dual in (false,true), clipping in (dual ? (false,) : (false,true))
        mpQP === f2f && clipping && continue
        (mpQP === mpc && !dual) && (mpQP = (;mpQP...,out_inds=[1]))
        sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=-lim*ones(2),ub=lim*ones(2));
                                       opts=Dict(:verbose=>0,:lowdim_tol=>1e-9,:store_dual=>dual))
        bst = ParametricDAQP.build_tree(sol;verbose=0,clipping,dual)
        @test size(bst.hp_laws) == (2,size(bst.halfplanes,2))
        mpQP === f2f && @test all(>(0),bst.hp_laws)
        @test any(>(0),bst.hp_laws)
        # The laws give the same halfplanes
        for h in findall(>(0),bst.hp_laws[1,:])
            li,lj = [ParametricDAQP.get_law(i,bst.feedbacks,bst.clipping) for i in bst.hp_laws[:,h]]
            d, hp = li-lj, bst.halfplanes[:,h].*[ones(2);-1]
            @test norm(d/norm(d)-hp/norm(hp)) < 1e-7
        end
        if !isnothing(Sys.which("gcc"))
            # Random points in the interior of the regions (the leaf is ambiguous on the halfplanes)
            X = filter(θ->any(all(cr.Ath'*θ .<= cr.bth.-1e-4) for cr in sol.CRs), [2*rand(2).-1 for _ in 1:1000])
            X = reduce(hcat,[θ./sol.scaling+sol.translation for θ in X])
            zref = reduce(hcat,[ParametricDAQP.evaluate(bst,x) for x in eachcol(X)])
            for (T,tol) in ((Float32,1e-4),(Float64,1e-8))
                out_ref,_ = evaluate_c(bst,X,T;compress=false)
                out,src = evaluate_c(bst,X,T;compress=true,store_transpose=true,store_offset=true)
                @test occursin("pdaqp_tree",src) && occursin("pdaqp_hp_laws",src)
                @test norm(out[1:size(zref,1),:]-zref,Inf) < tol
                @test norm(out-out_ref,Inf) < tol
            end
            # Halfplanes are always stored for types with unknown precision
            out,src = evaluate_c(bst,X,Float64;compress=true,c_float_store="long double")
            @test !occursin("pdaqp_hp_laws",src) && occursin("pdaqp_tree",src)
            @test norm(out[1:size(zref,1),:]-zref,Inf) < 1e-8
        end
    end

    # Compression is not used for small trees by default
    small = ParametricDAQP.BinarySearchTree(reshape([1.0, 0.0],2,1), [zeros(2,1), ones(2,1)], [1], [2, 3],
                                            1, Matrix{Float64}[], zeros(0,2))
    @test isempty(ParametricDAQP.tree_data(small,:auto,"float",typemax(UInt16)).sequence)
    @test !isempty(ParametricDAQP.tree_data(small,true,"float",typemax(UInt16)).sequence)

    # The children are stored explicitly if a larger integer type otherwise would be needed
    for (N,implicit) in ((20_000,true),(40_000,false))
        children = [isodd(k) ? N+1 : (k÷2 < N ? k÷2+1 : N+2) for k in 1:2N]
        bst = ParametricDAQP.BinarySearchTree([ones(1,2);[0.0 1.0]], [zeros(2,1),ones(2,1)], 1 .+ (1:N).%2, children,
                                              N, Matrix{Float64}[], zeros(0,2))
        @test isempty(ParametricDAQP.tree_data(bst,:auto,"float",typemax(UInt16)).sequence) != implicit
    end
end

@testset "Unconstrained" begin
    n,nth = 10,5
    mpQP,Θ = generate_mpQP(n,0,nth)
    opts = ParametricDAQP.Settings()
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);
    bst = ParametricDAQP.build_tree(sol)
    th = randn(nth)
    zunc = (-mpQP.H\(mpQP.F*th +mpQP.f))
    @test length(sol.CRs) == 1
    @test norm(sol.CRs[1].z'*[th;1] - zunc) < 1e-6
    @test norm(ParametricDAQP.evaluate(bst,th) - zunc) < 1e-6
    for dual in [true,false]
        srcdir = tempname()
        status = ParametricDAQP.codegen(sol; dir=srcdir,dual=dual)
        if(!isnothing(Sys.which("gcc")))
            testlib = "tree_test."* Base.Libc.Libdl.dlext
            run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib "pdaqp.c"`; dir=srcdir))
            z, λ = zeros(Cfloat, n), zeros(Cfloat, 0)
            global templib = joinpath(srcdir,testlib)
            ccall(("pdaqp_evaluate", templib), Cvoid, (Ptr{Cfloat}, Ptr{Cfloat}, Ptr{Cfloat}), Cfloat.(th),z,λ)
            @test norm(z - zunc) < 4*eps(Float32)*norm(abs.(sol.CRs[1].z)'*abs.([th; 1]))
        end
    end
end

@testset "Clipping for C-generated BST" begin
    # Setup mpQP
    H =  [1.5064 0.4838; 0.4838 1.5258];
    f = zeros(2,1)
    F = [9.6652 5.2115; 7.0732 -7.0879];
    A = [1.0 0; -1 0; 0 1; 0 -1];
    B = zeros(4,2);
    b = [1.0;2;3;4]
    mpQP = (H=H,f=f,F=F,A=A,b=b,B=B)

    # Setup parameter region of interest
    ub,lb  = 1.5*ones(2), -1.5*ones(2)
    Θ = (ub=ub,lb=lb)

    opts = ParametricDAQP.Settings()
    opts.store_dual=true
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts);

    srcdir = tempname()
    bst = ParametricDAQP.build_tree(sol)
    status = ParametricDAQP.codegen(sol; dir=srcdir, clipping=true)
    if(!isnothing(Sys.which("gcc")))
        testlib = "tree_test."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib pdaqp.c`; dir=srcdir))
        z = zeros(Cfloat,2)
        global templib = joinpath(srcdir,testlib)
        for i = 1:25
            θ = 3*(rand(2).-0.5)
            f = mpQP.f[:,1]+mpQP.F*θ
            b = mpQP.b[:,1]+mpQP.B*θ
            zref,~,~,info= DAQP.quadprog(mpQP.H,f,mpQP.A,b,-1e30*ones(4),zeros(Cint,4));
            ccall(("pdaqp_evaluate", templib), Cvoid, (Ptr{Cfloat}, Ptr{Cfloat}), Cfloat.(θ),z)
            @test norm(z - zref)/norm(z) < 1e-6
            @test norm(ParametricDAQP.evaluate(bst,θ) - zref)/norm(zref) < 1e-6
        end
    end
end
@testset "Clipping with parameter-dependent bounds" begin
    # u ≤ 1 is a limit for the output u, but -u ≤ 1 + θ₁ is not
    mpQP = (H=[2.0 0.5; 0.5 1.0], f=zeros(2), F=[3.0 1.0; 1.0 -2.0], A=[1.0 0; -1 0; 1 1; -1 -1], b=[1.0;1;2;2],
            B=[0.0 0; 1 0; 0 0; 0 0], out_inds=[1])
    sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=-ones(2),ub=ones(2));opts=Dict(:verbose=>0))
    @test sol.problem.out_lims[1,2] == 1.0 && sol.problem.out_lims[1,1] ≤ -1e30
    bst = ParametricDAQP.build_tree(sol;verbose=0,clipping=true)
    for θ in [[1.0,0.55],[-1.0,0.0],[0.5,-0.5],[0.0,1.0]]
        zref,_,exitflag,_ = DAQP.quadprog(mpQP.H,mpQP.f+mpQP.F*θ,mpQP.A,mpQP.b+mpQP.B*θ,fill(-1e30,4))
        @test exitflag == 1
        @test ParametricDAQP.evaluate(bst,θ)[1] ≈ zref[1] atol=1e-8
    end
end

@testset "basic_mpVI.jl" begin
    # [ 1 1]     [-1]
    # [-1 1] x + [ 1] = 0
    # x2>=θ;  -1<=θ<=1
    # Solution: if θ >= 0 x*=[(1-θ); θ], else x* = [1;0]
    n = 2
    nth = 1
    H = [1. 1.; -1. 1.]
    G = zeros(n, nth) # Parametric part of the AVI affine mapping
    f = [-1.; 1.]
    A = [0. -1.]
    b = [0.]
    E = [-1.;;] # mapping from θ to constraints
    # Definition set for theta
    Ath = 0.1 * [1; -1;;]
    bth = 5 * [1; 1]
    mpVI = ParametricDAQP.MPVI(H, G, f, A, E, b)
    Θ = (A=Ath', b=bth, ub=5 * ones(nth), lb=-5 * ones(nth))
    opts = ParametricDAQP.Settings()
    tol = 10^(-5)
    sol, r = ParametricDAQP.mpsolve(mpVI, Θ; opts)
    θ = [10.] # Test parameter outside set Θ
    @test isnothing(evaluate_solution(sol, θ))
    θ = [0.1] # Test θ >= 0 =>  x*=[(1-θ); θ]
    x_sol = evaluate_solution(sol, θ)
    @test norm(x_sol - [1. - θ[1]; θ[1]]) < tol * 10
    x_ref, _ = DAQPBase.avi(mpVI.H, mpVI.F' * [θ; 1], mpVI.A, mpVI.B' * [θ; 1])
    @test norm(x_sol - x_ref) < tol * 10
    θ = [-0.1]# Test  θ < 0 =>  x*=[1; 0]
    x_sol = evaluate_solution(sol, θ)
    @test x_sol[1] == 1. && x_sol[2] == 0.
    x_ref, _ = DAQPBase.avi(mpVI.H, mpVI.F' * [θ; 1], mpVI.A, mpVI.B' * [θ; 1])
    @test norm(x_sol - x_ref) < tol * 10
end


@testset "mpVI_random_gen.jl" begin
    n, m, nth = 10, 10, 4
    opts = ParametricDAQP.Settings()
    opts.verbose = 1
    tol = 10^(-5)

    mpVI, Θ = generate_mpVI(n, m, nth)
    sol, r = ParametricDAQP.mpsolve(mpVI, Θ; opts)
    # Test for 1000 random points
    N = 1000
    θs = (2 * rand(nth, N)) .- 1
    errs = zeros(N)
    for n = 1:N
        θ = θs[:, n]
        xsol = evaluate_solution(sol, θ)
        # Compare with standard solution of VI
        xref, _ = DAQPBase.avi(mpVI.H, mpVI.F' * [θ; 1], mpVI.A, mpVI.B' * [θ; 1])
        errs[n] = norm(xsol - xref) / norm(xsol)
    end
    @test maximum(errs) < tol * 10
end



@testset "VI_unconstrained.jl" begin
    # [ 1 1]      [-1]
    # [-1 1] x +  [ 1] = 0
    # solution: [1;0]
    H = Float64[1 1; -1 1]
    f = Float64[-1; 1]
    A = zeros(0, 2)
    b = zeros(0)
    tol = 10^(-5)
    x, fval, exitflag, info = DAQPBase.avi(H, f, A, b)
    @test(norm(x - [1; 0]) <= tol * 10)
end

@testset "Elimination of equality constraints" begin
    # MPC with z = (u₀,...,u_{N-1},x₀,...,x_N), the dynamics as equality constraints and |u| ≤ 1, |x| ≤ 1
    function mpc(nx,N)
        Ad = exp([zeros(nx-1) I(nx-1); zeros(1,nx)]*0.8)
        Bd = [0.8^(nx-i+1)/factorial(nx-i+1) for i in 1:nx]
        nX = nx*(N+1)
        Aeq = [[zeros(nx,N); -kron(I(N),Bd)] I(nX)-kron(diagm(-1=>ones(N)),Ad)]
        Ain = kron([1;-1],[I(N) zeros(N,nX); zeros(nx*N,N+nx) I(nx*N)])
        A = [Aeq; Ain]
        b = [zeros(nX); ones(size(Ain,1))]
        B = [I(nx); zeros(size(A,1)-nx,nx)]
        H = diagm([fill(0.2,N); fill(2.0,nX)])
        return (H=H, f=zeros(N+nX), F=zeros(N+nX,nx), A=A, b=b, B=B, eq_ids=collect(1:nX), out_inds=1:2), (lb=-ones(nx),ub=ones(nx))
    end
    mpQP,Θ = mpc(3,5)
    opts = Dict(:store_dual=>true)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts)
    sol_ref,_ = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:eliminate_equalities=>false))
    @test Set(cr.AS for cr in sol.CRs) == Set(cr.AS for cr in sol_ref.CRs)
    m = length(mpQP.b)
    senses = zeros(Cint,m); senses[mpQP.eq_ids] .= DAQPBase.EQUALITY
    for θ in collect.(eachcol(2*rand(3,200).-1))
        bθ = mpQP.b+mpQP.B*θ
        x,_,exitflag,info_daqp = DAQPBase.quadprog(mpQP.H,mpQP.f,mpQP.A,bθ,[bθ[mpQP.eq_ids]; fill(-1e30,m-length(mpQP.eq_ids))],senses)
        exitflag == 1 || continue
        inds = pointlocation(θ,sol.CRs)
        @test !isempty(inds)
        isempty(inds) && continue
        cr = sol.CRs[inds[1]]
        @test isapprox(cr.z'*[θ;1], x[1:2], atol=1e-6)
        λ = zeros(m); λ[cr.AS] = cr.lam'*[θ;1]
        @test isapprox(λ, info_daqp.λ, atol=1e-6)
    end
    # Without the elimination, when inequality constraints are active at the initial parameter
    mpQP = merge(mpQP,(f=fill(10.0,length(mpQP.f)),))
    sol,_ = ParametricDAQP.mpsolve(mpQP,Θ)
    sol_ref,_ = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:eliminate_equalities=>false))
    @test Set(cr.AS for cr in sol.CRs) == Set(cr.AS for cr in sol_ref.CRs)
    # Stages can be used after the elimination
    mpQP,Θ = mpc(4,6)
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ)
    @test info.used_stages
end

@testset "VI.jl" begin
    # [ 1 1]     [-1]
    # [-1 1] x + [ 1] = 0
    # x2>=1
    # solution: [0;1]
    H = Float64[1 1; -1 1]
    f = Float64[-1; 1]
    A = Float64[0 -1]
    b = Float64[-1]
    tol = 10^(-5)
    x, fval, exitflag, info = DAQPBase.avi(H, f, A, b)
    @test(norm(x - [0; 1]) <= tol * 10)
end

@testset "Automatic detection of stages" begin
    nx,nu,N = 3,1,5
    # Supports for state constraints, where variables of earlier stages are part of more constraints
    Γ = [j ≤ (i+1)÷2 ? 1.0+i*j/10 : 0.0 for i in 1:2N, j in 1:N]
    A = [I(N);Γ]
    x_ids = repeat(1:N,inner=2) # stages of the state constraints
    ids,is_nested = ParametricDAQP.detect_stages(A)
    @test is_nested
    @test ids == [1:N;x_ids]
    # The order of the variables and the constraints should not matter
    p,r = randperm(N),randperm(3N)
    @test ParametricDAQP.detect_stages(A[r,p]) == (ids[r],true)
    # Slack variable in all state constraints (which gets its own stage after the first one)
    ids,is_nested = ParametricDAQP.detect_stages([A [zeros(N);-ones(2N)]])
    @test is_nested && ids == [1;3:N+1;x_ids.+1]
    # Two variables in each stage
    ids,is_nested = ParametricDAQP.detect_stages(kron(A,[1.0 1.0]))
    @test is_nested && ids == [1:N;x_ids]
    # No structure
    @test ParametricDAQP.detect_stages(randn(10,4)) == (ones(Int,10),true) # a single stage
    @test ParametricDAQP.detect_stages([I(3);-I(3)]) == ([1:3;1:3],false)
    @test ParametricDAQP.detect_stages([1.0 1 0 0; 0 1 1 0; 0 0 1 1; 1 0 0 1])[2] == false
    @test ParametricDAQP.detect_stages(zeros(2,3))[1] == [0,0]

    # MPC for which there are many explored candidates per region
    dt,N = 0.5,8
    A = exp([0 1 0;-1 0 0;1 0 0]*dt); B = [dt^2/2;dt;dt^3/6]
    Φ = reduce(vcat,[A^k for k in 1:N]); Γ = zeros(nx*N,N)
    for k in 1:N, j in 1:k
        Γ[(k-1)*nx+1:k*nx,j] = A^(k-j)*B
    end
    mpQP = (H=Γ'*Γ+0.1*I(N), f=zeros(N), F=Γ'*Φ, A=[I(N);Γ;-I(N);-Γ], b=repeat([ones(N);5*ones(nx*N)],2),
            B=[zeros(N,nx);-Φ;zeros(N,nx);Φ])
    Θ = (lb=-4*ones(nx),ub=4*ones(nx))
    active_sets(sol) = sort([sort(cr.AS) for cr in sol.CRs])
    sol_ref,info_ref = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0,:detect_stages=>false))
    sol,info = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0))
    @test active_sets(sol) == active_sets(sol_ref)
    @test info.status == :Solved
    @test info.used_stages && !info_ref.used_stages
    # The order of the regions does not depend on the threads
    @test all([cr.AS for cr in ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0))[1].CRs] == [cr.AS for cr in sol.CRs] for _ in 1:5)

    # Exploration continues as usual if the stages cannot be used
    prob = ParametricDAQP.setup_mpp(mpQP)
    prob,Θn,_ = ParametricDAQP.normalize_parameters(prob,Θ)
    AS0 = ParametricDAQP.compute_AS0(prob,Θn)
    opts = ParametricDAQP.Settings(Dict(:verbose=>0))
    for result in (nothing, (ParametricDAQP.CriticalRegion[],(status=:WorkLimitReached,)))
        CRs,info = ParametricDAQP.mpdaqp_explicit(prob,Θn,AS0;opts,stagewise=(;limits...)->result)
        @test (length(CRs),info.nExplored) == (length(sol_ref.CRs),info_ref.nExplored)
        @test info.status == :Solved && !info.used_stages
    end
    # Try again later if the first attempt required too much work
    works = Int[]
    stagewise(;t0,max_work) = (push!(works,max_work); (sol.CRs,(status=length(works) == 1 ? :WorkLimitReached : :Solved, nLPs=0, nExplored=0)))
    CRs,info = ParametricDAQP.mpdaqp_explicit(prob,Θn,AS0;opts,stagewise,stagewise_after=1000)
    @test length(works) == 2 && works[2] ≥ 10*works[1]
    @test CRs === sol.CRs && info.nExplored < info_ref.nExplored
    # Too little work
    qp,Θqp = ParametricDAQP.get_qp(mpQP,Θ,Int[],Float64[])
    CRs,info = ParametricDAQP.stagewise_explicit(qp,Θqp,prob,Θn,ParametricDAQP.detect_stages(mpQP.A)[1];opts,max_work=1000)
    @test isempty(CRs) && info.status == :WorkLimitReached
end

@testset "Stage-wise exploration (stage_ids)" begin
    as_set(sol) = Set(sort(Vector{Int}(cr.AS)) for cr in sol.CRs)
    solve(mpQP,Θ;kwargs...) = ParametricDAQP.mpsolve(mpQP,Θ;opts=Dict(:verbose=>0,kwargs...))
    # Condensed MPC with |u| ≤ 1 and |x| ≤ xmax (softened with a shared slack variable if soft = true).
    # The constraints are not ordered by stage
    function condensed_mpc(A,B,N;xmax,soft=false)
        nx,nu = size(B)
        Φ = reduce(vcat,[A^k for k in 1:N])
        Γ = reduce(vcat,[reduce(hcat,[k ≥ j ? A^(k-j)*B : zeros(nx,nu) for j in 1:N]) for k in 1:N])
        H, F = Γ'*Γ+0.1*I(nu*N), Γ'*Φ
        G = [I(nu*N); Γ]; E = [zeros(nu*N,nx); Φ]; b = [ones(nu*N); fill(xmax,nx*N)]
        A, b, B = [G;-G], [b;b], [-E;E]
        stage_ids = repeat([repeat(1:N,inner=nu); repeat(1:N,inner=nx)],2)
        if soft
            A = [A -repeat([zeros(nu*N);ones(nx*N)],2)]
            H, F = cat(H,1e4,dims=(1,2)), [F;zeros(1,nx)]
        end
        return (H=H, f=zeros(size(H,1)), F=Matrix(F), A=A, b=b, B=B, stage_ids=stage_ids)
    end
    A1, B1 = [1.0 1; 0 1], [0.5; 1.0;;]
    A2, B2 = [1.0 0.1 0 0; -0.2 0.9 0.1 0.05; 0 0 1 0.1; 0.1 0.05 -0.2 0.9], [0 0; 0.1 0; 0 0; 0 0.1]
    for (mpQP,nth) in [(condensed_mpc(A1,B1,6;xmax=3.0),2), (condensed_mpc(A1,B1,4;xmax=3.0,soft=true),2),
                       (condensed_mpc(A2,B2,3;xmax=4.0),4)] # (the last has degenerate tails)
        Θ = (lb=fill(-3.0,nth), ub=fill(3.0,nth))
        sol_ref,_ = solve(mpQP[(:H,:f,:F,:A,:b,:B)],Θ;detect_stages=false)
        sol,info = solve(mpQP,Θ)
        @test info.status == :Solved
        @test length(sol.CRs) == length(sol_ref.CRs)
        @test as_set(sol) == as_set(sol_ref)
        # The stage ids only affect the efficiency
        sol,_ = solve(merge(mpQP,(stage_ids=rand(1:3,length(mpQP.b)),)),Θ)
        @test as_set(sol) == as_set(sol_ref)
    end

    # Two masses connected with springs, which results in very thin regions in the tail problems
    Ac = [0.0 0 1 0; 0 0 0 1; -2 1 -0.2 0; 1 -2 0 -0.2]
    M = exp(0.2*[Ac [0;0;1;0]; zeros(1,5)])
    mpQP, Θ = condensed_mpc(M[1:4,1:4],M[1:4,5:5],5;xmax=1.0), (lb=-ones(4), ub=ones(4))
    @test as_set(solve(mpQP,Θ)[1]) == as_set(solve(mpQP[(:H,:f,:F,:A,:b,:B)],Θ;detect_stages=false)[1])

    mpQP, Θ = condensed_mpc(A1,B1,6;xmax=3.0), (lb=[-3.0,1.0], ub=[3.0,1.0]) # fixed parameter
    @test as_set(solve(mpQP,Θ)[1]) == as_set(solve(mpQP[(:H,:f,:F,:A,:b,:B)],Θ;detect_stages=false)[1])
    Θ = (lb=fill(-3.0,2), ub=fill(3.0,2))
    @test solve(mpQP,Θ;time_limit=0)[2].status == :TimeLimitReached
    Θ4 = (lb=fill(-3.0,4), ub=fill(3.0,4))
    @test solve(condensed_mpc(A2,B2,3;xmax=4.0),Θ4;region_limit=5)[2].status == :RegionLimitReached
    @test_throws ArgumentError solve(merge(mpQP,(stage_ids=[1,2],)),Θ)
end

@testset "Symmetric solutions" begin
    # MPC for two connected masses, with one input per mass or only one input
    Ac, Bc, h = [0.0 0 1 0; 0 0 0 1; -2 1 -0.2 0; 1 -2 0 -0.2], [0.0 0; 0 0; 1 0; 0 1], 0.3
    function mass_mpc(nu,N)
        E = exp(h*[Ac Bc[:,1:nu]; zeros(nu,4+nu)])
        return generate_mpc(E[1:4,1:4],E[1:4,5:end],N,1.0)
    end
    opts = Dict(:verbose=>0)
    box(c=zeros(4),w=ones(4)) = (lb=c-w, ub=c+w)
    # Move the center of the parameters and of z, and use other units for the parameters
    xc, zc, w = [0.3,-0.2,0.1,0.4], 0.7, [1.0,10,0.1,100]
    function shift(q)
        z, F, B = fill(zc,size(q.H,1)), q.F./w', q.B./w'
        return (;q..., F, B, f=q.f-F*xc-q.H*z, b=q.b+q.A*z-B*xc), box(xc,w)
    end
    function test_tree(bst,sol,q,Θ;tol=1e-6)
        # (some regions in the solution overlap in sets with a radius of about 1e-7)
        @test ParametricDAQP.certify_tree(bst,sol;verbose=0,eps=1e-6).certified
        for _ in 1:500
            θ = Θ.lb+(Θ.ub-Θ.lb).*rand(4)
            z,_,exitflag,_ = DAQP.quadprog(Matrix(q.H),q.f+q.F*θ,q.A,q.b+q.B*θ,fill(-1e30,length(q.b)),zeros(Cint,length(q.b)))
            exitflag == 1 && @test norm(ParametricDAQP.evaluate(bst,θ)-z[q.out_inds],Inf) < tol
        end
    end

    for nu in (1,2), shifted in (false,true), clipping in (false,true)
        q, Θ = shifted ? shift(mass_mpc(nu,3)) : (mass_mpc(nu,3), box())
        sol,_ = ParametricDAQP.mpsolve(q,Θ;opts)
        @test sol.symmetric
        full = ParametricDAQP.build_tree(sol;verbose=0,clipping,symmetry=false)
        bst = ParametricDAQP.build_tree(sol;verbose=0,clipping,symmetry=true)
        @test full.mirror_id == 0 && bst.mirror_id > 0
        @test length(bst.hp_list) < 0.7*length(full.hp_list)
        test_tree(bst,sol,q,Θ)
        test_tree(full,sol,q,Θ)
        # Wrong mirroring is detected
        bad = ParametricDAQP.BinarySearchTree((name == :out_center ? bst.out_center.+0.1 : getfield(bst,name)
                                               for name in fieldnames(ParametricDAQP.BinarySearchTree))...)
        @test !ParametricDAQP.certify_tree(bad,sol;verbose=0,eps=1e-6).certified
        # By default, mirroring is only used if it is relative to the origin...
        @test (ParametricDAQP.build_tree(sol;verbose=0).mirror_id > 0) == !shifted
        # ... since the feedbacks then can be modified
        if !shifted && !clipping
            K = randn(4,nu)
            foreach(f -> f[1:4,:] .-= K, bst.feedbacks)
            for _ in 1:100
                θ = 2*rand(4).-1
                @test norm(ParametricDAQP.evaluate(bst,θ)-ParametricDAQP.evaluate(full,θ)+K'*θ,Inf) < 1e-6 || !any(all(cr.Ath'*θ .<= cr.bth) for cr in sol.CRs)
            end
        end

        isnothing(Sys.which("gcc")) && continue
        for (T,type,tol,compress) in ((Cfloat,"float",1e-3,true),(Cdouble,"double",1e-6,false))
            dir = tempname()
            ParametricDAQP.codegen(sol;dir,float_type=type,clipping,compress)
            src = read(joinpath(dir,"pdaqp.c"),String)
            @test occursin("is_mirrored",src) && occursin("mirror_parameter",src) == shifted
            testlib = "tree_test."* Base.Libc.Libdl.dlext
            run(Cmd(`gcc -Wall -Werror -fPIC -O3 -shared -o $testlib pdaqp.c`; dir))
            lib = Base.Libc.Libdl.dlopen(joinpath(dir,testlib))
            evaluate_c = Base.Libc.Libdl.dlsym(lib,:pdaqp_evaluate)
            for _ in 1:300
                θn = 2*rand(4).-1
                any(all(cr.Ath'*θn .<= cr.bth.-1e-4) for cr in sol.CRs) || continue
                θ = θn./sol.scaling+sol.translation
                z, θc = zeros(T,nu), T.(θ)
                T == Cfloat ? ccall(evaluate_c,Cvoid,(Ptr{Cfloat},Ptr{Cfloat}),θc,z) : ccall(evaluate_c,Cvoid,(Ptr{Cdouble},Ptr{Cdouble}),θc,z)
                @test θc == T.(θ) # (the parameter is not modified)
                @test norm(z-ParametricDAQP.evaluate(full,θ),Inf) < tol
            end
            Base.Libc.Libdl.dlclose(lib)
        end
    end

    # Detection
    q = mass_mpc(1,3)
    is_symmetric(q,Θ=box()) = first(ParametricDAQP.mpsolve(q,Θ;opts)).symmetric
    add(q,a,b,B=zeros(1,4)) = (;q..., A=[q.A;a], b=[q.b;b], B=[q.B;B])
    @test is_symmetric(q)
    @test is_symmetric(add(q,[1.0 0 0],1.5))  # Can never be active
    @test !is_symmetric(add(q,[1.0 0 0],0.5))
    @test !is_symmetric(q,(lb=-ones(4),ub=[1,1,1,0.5]))
    @test !is_symmetric((;q...,f=[0.1,0,0]))
    @test is_symmetric(q,(;box()...,A=[ones(4) -ones(4)],b=ones(2)))
    @test !is_symmetric(q,(;box()...,A=ones(4,1),b=ones(1)))
    @test is_symmetric(q,(;box()...,A=ones(4,1),b=[4.1]))
    sense = [zeros(Cint,length(q.b));DAQP.EQUALITY]
    @test is_symmetric((;add(q,ones(1,3),0.0)...,senses=sense))
    @test !is_symmetric((;add(q,ones(1,3),0.1)...,senses=sense))

    # Cases where mirroring is not used
    sol,_ = ParametricDAQP.mpsolve(q,box();opts=Dict(:verbose=>0,:store_dual=>true))
    @test ParametricDAQP.build_tree(sol;verbose=0,dual=true).mirror_id == 0
    dir = tempname()
    ParametricDAQP.codegen(sol;dir,store_offset=true)
    @test !occursin("is_mirrored",read(joinpath(dir,"pdaqp.c"),String))
    asym,_ = ParametricDAQP.mpsolve(add(q,[1.0 0 0],0.5),box();opts)
    @test_logs (:warn,r"not symmetric") match_mode=:any ParametricDAQP.build_tree(asym;symmetry=true)
end

@testset "Stage-wise exploration with symmetry" begin
    opts(;kwargs...) = Dict(:verbose=>0,:store_dual=>true,kwargs...)
    function test_same(q,Θ;is_symmetric=true)
        full,info_full = ParametricDAQP.mpsolve(q,Θ;opts=opts(use_symmetry=false))
        sol,info = ParametricDAQP.mpsolve(q,Θ;opts=opts())
        @test sol.symmetric == is_symmetric
        @test is_symmetric ? info.nLPs < 0.6*info_full.nLPs : info.nLPs == info_full.nLPs
        @test info.nCR == info_full.nCR == length(sol.CRs)
        ref = Dict(cr.AS => cr for cr in full.CRs)
        @test Set(keys(ref)) == Set(cr.AS for cr in sol.CRs)
        for cr in sol.CRs
            cr0 = ref[cr.AS]
            @test norm(cr.z-cr0.z,Inf) < 1e-6 && norm(cr.lam-cr0.lam,Inf) < 1e-6*max(1,norm(cr0.lam,Inf))
            @test size(cr.Ath) == size(cr0.Ath) && all(cr0.Ath'*cr.th .<= cr0.bth.+1e-6) && all(cr.Ath'*cr.th .<= cr.bth.+1e-6)
        end
        return sol, info
    end
    for (nx,nu,N) in ((2,1,5),(3,1,4),(2,2,3))
        B = Matrix(1.0I,nx,nx)[:,end-nu+1:end].+0.3 # (all states are affected directly)
        q, stage_ids = generate_mpc(I(nx)+0.2*diagm(1=>ones(nx-1)),B,N,3.0), repeat([repeat(1:N,inner=nu);repeat(1:N,inner=nx)],2)
        q, Θ = (;q...,stage_ids), (lb=-3*ones(nx),ub=3*ones(nx))
        sol,info = test_same(q,Θ)
        bst = ParametricDAQP.build_tree(sol;verbose=0)
        @test bst.mirror_id > 0 && ParametricDAQP.certify_tree(bst,sol;verbose=0,eps=1e-6).certified

        # Other centers, scaled constraints, a copy of a constraint, and a constraint that is never active
        xc, z, m = randn(nx), fill(0.5,nu*N), length(q.b)
        rows, s = [1:m;1], 1 .+rand(m+1)
        A, b, B = s.*q.A[rows,:], s.*(q.b+q.A*z-q.B*xc)[rows], s.*q.B[rows,:]
        e1 = [1.0;zeros(nu*N-1)]'
        q2 = (;q..., f=q.f-q.F*xc-q.H*z, A=[A;e1], b=[b;2.0], B=[B;zeros(1,nx)], stage_ids=[q.stage_ids[rows];1])
        Θ2 = (lb=Θ.lb+xc,ub=Θ.ub+xc)
        sol2,_ = ParametricDAQP.mpsolve(q2,Θ2;opts=opts())
        full2,_ = ParametricDAQP.mpsolve(q2,Θ2;opts=opts(use_symmetry=false))
        # (The copy does not have a mirrored constraint of its own => there can be fewer copies of regions)
        ASs, ASs_full = [Set(cr.AS for cr in s.CRs) for s in (sol2,full2)]
        replace_copy(ASs) = Set(sort([i == m+1 ? 1 : Int(i) for i in AS]) for AS in ASs)
        @test sol2.symmetric && allunique(cr.AS for cr in sol2.CRs)
        @test ASs ⊆ ASs_full && replace_copy(ASs) == replace_copy(ASs_full)
        test_same((;q2...,A=q2.A[1:m,:],b=q2.b[1:m],B=q2.B[1:m,:],stage_ids=q2.stage_ids[1:m]),Θ2)

        # Not symmetric
        test_same((;q...,b=[0.9;q.b[2:end]]),Θ;is_symmetric=false)

        # Limits and settings
        for limit in (1,info.nCR÷2,info.nCR-1) # (each thread finishes what it has started before the limit is checked)
            i = ParametricDAQP.mpsolve(q,Θ;opts=opts(region_limit=limit))[2]
            @test i.status == :RegionLimitReached || (i.status == :Solved && i.nCR == info.nCR)
        end
        @test ParametricDAQP.mpsolve(q,Θ;opts=opts(region_limit=info.nCR))[2].status == :Solved
        for kw in ((:store_regions=>false,),(:store_regions=>false,:store_AS=>false),(:store_AS=>false,),(:store_points=>false,))
            @test ParametricDAQP.mpsolve(q,Θ;opts=opts(;kw...))[2].nCR == info.nCR
        end
    end
end

@testset "Trees and certificates for ill-conditioned problems" begin
    for (mpQP,Θ) in include("ill_conditioned.jl")
        sol,_ = ParametricDAQP.mpsolve(mpQP,Θ)
        bst = ParametricDAQP.build_tree(sol;clipping=true,verbose=0)
        @test ParametricDAQP.certify_tree(bst,sol;verbose=0).max_error < 1e-4
    end
end

@testset "Largest ball in thin sets" begin
    rng = MersenneTwister(1)
    for nth in (2,4,7), radius in (0.0,1e-12,1e-9,1e-5,1e-2), width in (1.0,1e-4,1e-7)
        # A simplex around a ball, where the normals are almost in a hyperplane if width is small
        V = randn(rng,nth,nth); V[end,:] *= width
        A = [V -V*(0.1 .+ rand(rng,nth))]
        A ./= norm.(eachcol(A))'
        center = 0.5*(2*rand(rng,nth).-1)
        b = Float64.(big.(A)'*center .+ radius)
        # Redundant constraints
        A2 = randn(rng,nth,10); A2 ./= norm.(eachcol(A2))'
        A, b = [A2 A], [A2'*center .+ radius .+ rand(rng,10); b]
        c,r = ParametricDAQP.largest_ball_exact([A I(nth) -I(nth)],[b;ones(2nth)])
        @test r ≈ radius atol=1e-14
        @test all(A'*c .+ r .≤ b .+ 1e-14)
    end
end

@testset "Needed halfplanes are kept" begin
    # MPC of a triple integrator, with bounds on the input and the states
    N, Ad, Bd = 5, [1 0.1 0.005; 0 1 0.1; 0 0 1], [1.7e-4; 0.005; 0.1]
    Φ = reduce(vcat, Ad^k for k in 1:N)
    Γ = reduce(vcat, reduce(hcat, i ≥ j ? Ad^(i-j)*Bd : zeros(3) for j in 1:N) for i in 1:N)
    mpQP = (H=Γ'*Γ+I, f=zeros(N), F=Γ'*Φ, A=[I(N);-I(N);Γ;-Γ], b=[ones(2N);fill(4.0,6N)], B=[zeros(2N,3);-Φ;Φ], out_inds=[1])
    sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=fill(-4.0,3),ub=fill(4.0,3)))
    bst = ParametricDAQP.build_tree(sol;clipping=false,verbose=0)
    @test ParametricDAQP.certify_tree(bst,sol;verbose=0).certified
end

@testset "Badly scaled and singular Hessians" begin
    rng = MersenneTwister(1)
    n,m,nth = 3,8,2
    Θ = (lb=-ones(nth),ub=ones(nth))
    is_covered(sol) = all(!isempty(pointlocation(2*rand(rng,nth).-1,ParametricDAQP.get_critical_regions(sol))) for _ in 1:200)
    for scale in (1,1e-4,1e-8), k in 1:5
        M,A,B = randn(rng,n,n),randn(rng,m,n),0.2*randn(rng,m,nth)
        mpQP = (H=scale*(M*M'+0.1*I), f=randn(rng,n), F=randn(rng,n,nth), A=[A;I(n);-I(n)],
                b=[rand(rng,m).+0.1+vec(sum(abs,B,dims=2));3*ones(2n)], B=[B;zeros(2n,nth)])
        @test is_covered(ParametricDAQP.mpsolve(mpQP,Θ)[1])
    end
    for (n,nth) in ((3,2),(4,3),(6,2)), k in 1:5 # (singular)
        M,A,B = randn(rng,n,n-1),randn(rng,m,n),0.2*randn(rng,m,nth)
        mpQP = (H=M*M', f=randn(rng,n), F=randn(rng,n,nth), A=[A;I(n);-I(n)],
                b=[rand(rng,m).+0.1+vec(sum(abs,B,dims=2));5*ones(2n)], B=[B;zeros(2n,nth)])
        sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=-ones(nth),ub=ones(nth)))
        CRs = ParametricDAQP.get_critical_regions(sol)
        @test all(!isempty(pointlocation(2*rand(rng,nth).-1,CRs)) for _ in 1:200)
    end
    # Rounding errors can make the pivots positive for singular Hessians
    for _ in 1:200
        M = randn(rng,n,n-1)
        H = M*M'
        @test ParametricDAQP.setup_mpp((H=H,f=zeros(n),F=zeros(n,nth),A=[I(n);-I(n)],b=ones(2n),B=zeros(2n,nth))) isa ParametricDAQP.MPQP
    end
end

@testset "Stages do not depend on the units" begin
    N, Ad, Bd = 4, [1 0.5; 0 1], [0.125; 0.5]
    Φ = reduce(vcat, Ad^k for k in 1:N)
    Γ = reduce(vcat, reduce(hcat, i ≥ j ? Ad^(i-j)*Bd : zeros(2) for j in 1:N) for i in 1:N)
    stage_ids = [1:N;1:N;repeat(1:N,inner=2);repeat(1:N,inner=2)]
    function n_regions(sx,su,sJ) # (the states, the inputs, and the objective are scaled)
        mpQP = (H=sJ*su^2*(Γ'*Γ+0.1*I), f=zeros(N), F=sJ*su*sx*Γ'*Φ, A=su*[I(N);-I(N);Γ;-Γ], b=[ones(2N);fill(3.0,4N)],
                B=sx*[zeros(2N,2);-Φ;Φ], stage_ids=stage_ids)
        return ParametricDAQP.mpsolve(mpQP,(lb=fill(-3/sx,2),ub=fill(3/sx,2)))[2].nCR
    end
    nref = n_regions(1,1,1)
    @test all(n_regions(sx,su,sJ) == nref for sx in (1e-4,1e4), su in (1e-4,1e4), sJ in (1e-6,1,1e6))
end

@testset "Initial active set for bounded parameters" begin
    # There should be regions if there is a ball of feasible (θ,x) with -1 ≤ θ ≤ 1
    rng = MersenneTwister(1)
    n,m,nth = 3,8,2
    for _ in 1:300
        A,B,b = randn(rng,m,n),randn(rng,m,nth),randn(rng,m)
        G = [[-B A]; [I(nth) zeros(nth,n)]; [-I(nth) zeros(nth,n)]]'
        G,g = G./norm.(eachcol(G))', [b;ones(2nth)]./norm.(eachcol(G))
        ParametricDAQP.largest_ball(G,g)[2] > 0.01 || continue
        sol,_ = ParametricDAQP.mpsolve((H=diagm(ones(n)),f=zeros(n),F=zeros(n,nth),A=A,b=b,B=B),(lb=-ones(nth),ub=ones(nth)))
        @test !isempty(sol.CRs)
    end
end

@testset "Fixed parameters in general constraints" begin
    # θ₁ + θ₂ ≤ 1 with θ₂ = 0.5
    mpQP = (H=[1.0;;], f=[0.0], F=[1.0 0], A=[1.0;-1;;], b=5*ones(2), B=zeros(2,2))
    sol,_ = ParametricDAQP.mpsolve(mpQP,(lb=[-1,0.5],ub=[1,0.5],A=[1.0;1;;],b=[1.0]))
    CRs = ParametricDAQP.get_critical_regions(sol)
    @test !isempty(pointlocation([0.4],CRs)) && isempty(pointlocation([0.6],CRs))
end

@testset "Infinite bounds in make_singlesided" begin
    mpQP = (H=diagm(ones(3)), f=zeros(3), F=zeros(3,1), A=diagm(ones(3)), bu=[1,1e30,1], bl=-ones(3), B=zeros(3,1), senses=zeros(Cint,3))
    q = ParametricDAQP.make_singlesided(mpQP) # x₁ ≤ 1, x₃ ≤ 1, -x₁ ≤ 1, -x₂ ≤ 1, -x₃ ≤ 1
    @test q.bounds_table == [3,5,1,4,2]
end

@testset "mpVI with parameters that are not in [-1,1]" begin
    # The same problem with θ̃ = 10 θ + 5, where θ₁ + θ₂ ≤ -0.5
    rng = MersenneTwister(1)
    n,m,nth = 3,6,2
    for _ in 1:20
        M,F,f,A,b,B = randn(rng,n,n),randn(rng,n,nth),randn(rng,n),randn(rng,m,n),rand(rng,m).+0.1,0.1*randn(rng,m,nth)
        H = M*M'+I+[0 1 0;-1 0 0;0 0 0]
        n_regions(F,f,B,b,l,u,s) = ParametricDAQP.mpsolve((;H,F,f,A,b,B),(lb=l*ones(nth),ub=u*ones(nth),A=ones(nth,1),b=[s]))[2].nCR
        @test n_regions(F/10,f-F*ones(nth)/2,B/10,b-B*ones(nth)/2,-5.0,15.0,5.0) == n_regions(F,f,B,b,-1.0,1.0,-0.5)
    end
end
