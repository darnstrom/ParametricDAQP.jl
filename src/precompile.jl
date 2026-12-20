## Solve small problems when the package is precompiled, to reduce the compilation time of the first calls
@setup_workload begin
    # MPC for a double integrator with bounds on the input and the states (and the stage of each constraint)
    function mpc_problem(N)
        A, B = [1.0 0.5; 0.0 1.0], [0.125; 0.5]
        Φ, Γ = reduce(vcat,[A^k for k in 1:N]), zeros(2N,N)
        for k in 1:N, j in 1:k
            Γ[2k-1:2k,j] = A^(k-j)*B
        end
        G, W = [I(N); Γ], [zeros(N,2); -Φ]
        mpQP = (H=Γ'*Γ+0.1*I(N), f=zeros(N), F=Γ'*Φ, A=[G;-G], b=repeat([ones(N);2*ones(2N)],2), B=[W;-W])
        return mpQP, repeat([1:N;repeat(1:N,inner=2)],2)
    end
    Θ = (lb=-2*ones(2), ub=2*ones(2))
    opts = Dict(:verbose=>0)
    @compile_workload begin
        # The type of the active sets depends on the number of constraints (here: UInt64 and UInt128)
        for N in (5,11)
            mpQP, stage_ids = mpc_problem(N)
            mpsolve(mpQP,Θ;opts)
            mpsolve((;mpQP...,stage_ids),Θ;opts)
        end

        mpQP, _ = mpc_problem(5)
        # (a larger parameter set, since the tree is a single node otherwise)
        sol, _ = mpsolve((;mpQP...,out_inds=[1]),(lb=-3*ones(2), ub=3*ones(2));opts)
        bst = build_tree(sol;verbose=0)
        build_tree(sol;verbose=0,max_error=0.01)
        certify_tree(bst,sol;verbose=0)
        evaluate(bst,zeros(2))
        get_critical_regions(sol)
        mktempdir(dir -> codegen(bst;dir))
    end
end
