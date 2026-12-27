###################### Solution functions #############################

"""
Computes the model's deterministic steady state using the initialization, `x`, and the
algorithm specified by `method`.  Without bounds NLsolve is used (`method` defaults to
:newton); with the lower and upper bounds `lb` and `ub` NLboxsolve is used (`method`
defaults to :dogleg).  A single `tol` is used for both the step and function tolerances, or
these can be given separately as `xtol` and `ftol` in the box-constrained case.

Signatures
==========
```
ss_obj = compute_steady_state(model,x,tol,maxiters,method)
ss_obj = compute_steady_state(model,x,tol,maxiters)
ss_obj = compute_steady_state(model,x,lb,ub,tol,maxiters,method)
ss_obj = compute_steady_state(model,x,lb,ub,tol,maxiters)
ss_obj = compute_steady_state(model,x,lb,ub,xtol,ftol,maxiters,method)
ss_obj = compute_steady_state(model,x,lb,ub,xtol,ftol,maxiters)
```
"""
function compute_steady_state(model::REModel,x::Array{T,1},tol::T,maxiters::S,method::Symbol = :newton) where {T<:Real,S<:Integer}

    if hasproperty(model,:derivs_approximated_num) && isempty(model.derivs_approximated_num) == false
        error("The model contains deriv{} terms (generalized Euler equations), so its steady state cannot be computed from its static equations alone.  Solve the model with a projection scheme, or with a perturbation scheme, whose solvers compute the steady state along with the solution.")
    end

    if length(x) > model.number_equations
        error("The initialization has too many elements.")
    elseif length(x) < model.number_equations
        error("The initialization has too few elements.")
    end

    equations = model.nlsolve_static_function

    # The Jacobian is supplied using ForwardDiff, rather than through NLsolve's 'autodiff' keyword,
    # whose accepted values differ across NLsolve versions (from v5 a Symbol is no longer accepted)

    jacobian!(J,z) = ForwardDiff.jacobian!(J,equations,similar(z),z)

    nlsoln = nlsolve(equations,jacobian!,x,ftol = tol,xtol = tol,iterations = maxiters,inplace = true,method = method)

    return nlsoln

end

function compute_steady_state(model::REModel,x::Array{T,1},lb::Array{T,1},ub::Array{T,1},xtol::T,ftol::T,maxiters::S,method::Symbol = :dogleg) where {T<:Real,S<:Integer}

    if hasproperty(model,:derivs_approximated_num) && isempty(model.derivs_approximated_num) == false
        error("The model contains deriv{} terms (generalized Euler equations), so its steady state cannot be computed from its static equations alone.  Solve the model with a projection scheme, or with a perturbation scheme, whose solvers compute the steady state along with the solution.")
    end

    if length(x) > model.number_equations
        error("The initialization has too many elements.")
    elseif length(x) < model.number_equations
        error("The initialization has too few elements.")
    end

    if length(lb) != length(x) || length(ub) != length(x)
        error("The lower and upper bounds must have the same number of elements as the initialization.")
    end

    equations = model.nlsolve_static_function
    nlsoln = nlboxsolve(equations,x,lb,ub,xtol = xtol,ftol = ftol,iterations = maxiters,method = method)

    return nlsoln

end

function compute_steady_state(model::REModel,x::Array{T,1},lb::Array{T,1},ub::Array{T,1},tol::T,maxiters::S,method::Symbol = :dogleg) where {T<:Real,S<:Integer}

    return compute_steady_state(model,x,lb,ub,tol,tol,maxiters,method)

end

"""
Computes the Jacobian for the model's equations using automatic derivatives.

Internal function; not exposed to users.
"""
function compute_linearization(model::REModel,steady_state::Array{T,1}) where {T<:Real}

    equations = model.dynamic_function
    ns = model.number_shocks

    x = [steady_state; steady_state; zeros(ns)]    
    d = ForwardDiff.jacobian(equations,x)

    return d

end

"""
Computes the Jacobian for the model's shock processes using automatic derivatives.

Internal function; not exposed to users.
"""
function compute_shock_processes(model::REModel,steady_state::Array{T,1}) where {T<:Real}

    equations = model.each_eqn_function
    nv = model.number_variables
    nx = model.number_states
    ns = model.number_shocks

    k   = Array{T,2}(undef,ns,ns)
    rho = Array{T,2}(undef,ns,ns)

    x = [steady_state; steady_state; zeros(ns)]   
    for i in 1:ns 
        d = ForwardDiff.gradient(equations[i],x)
        k[i,:]   .= -d[2*nv+1:end]/d[nv+i] # Normalised by the coefficient on state i's lead (check_shock_processes ensures it is the only lead)
        rho[i,:] .= -d[1:ns]/d[nv+i]
    end

    return rho, k

end

"""
Checks that the model's shocks have the structure the projection solvers assume: the first ns
states are the shock states, the i'th equation is the law of motion for the i'th shock state,
containing no other next-period variable and, at time t, only the shock states, and no other
equation contains a shock.  Models in which a shock moves several states (an MA shock, say) or
in which the shock processes depend on endogenous variables are rejected, because the projection
solvers would take the wrong expectation for them.

Internal function; not exposed to users.
"""
function check_shock_processes(model::REModel,steady_state::Array{T,1}) where {T<:Real}

    nv = model.number_variables
    ns = model.number_shocks

    x = [steady_state; steady_state; zeros(ns)]

    valid = true
    for i = 1:nv
        if !(i in model.eqns_with_derivs) # Equations with deriv{} terms cannot be evaluated here
            d = ForwardDiff.gradient(model.each_eqn_function[i],x)
            if i <= ns
                if findall(d[nv+1:2*nv] .!= 0.0) != [i] || any(d[ns+1:nv] .!= 0.0) || all(d[2*nv+1:2*nv+ns] .== 0.0)
                    valid = false
                end
            elseif any(d[2*nv+1:2*nv+ns] .!= 0.0)
                valid = false
            end
        end
    end

    if !valid
        error("The projection solvers require each shock to enter through the law of motion of its own shock state, z(+1) = f(shock states) + shocks, with no other state's next-period value moved by the shocks and no endogenous variables in the shock processes.  Use a perturbation scheme for this model.")
    end

    check_shock_loadings(model,steady_state)

end

"""
Checks that the shocks enter the model linearly, with loadings that do not depend on the model's
variables.  The projection solvers and the higher-order perturbation solvers hold each shock's
loading fixed at its steady-state value, so with a state-dependent loading (stochastic
volatility, as in exp(sd)*ϵ) they would silently solve a model in which volatility has no
effect.  A first-order perturbation is unaffected.

Internal function; not exposed to users.
"""
function check_shock_loadings(model::REModel,steady_state::Array{T,1}) where {T<:Real}

    nv = model.number_variables
    ns = model.number_shocks

    x = [steady_state; steady_state; zeros(ns)]

    if hasproperty(model,:eqns_with_derivs)
        eqns_with_derivs = model.eqns_with_derivs
    else # Linear and perturbation models have no deriv{} terms
        eqns_with_derivs = Int64[]
    end

    for i in eachindex(model.each_eqn_function)
        if !(i in eqns_with_derivs) # Equations with deriv{} terms cannot be evaluated here
            H = ForwardDiff.hessian(model.each_eqn_function[i],x)
            if any(H[2*nv+1:2*nv+ns,:] .!= 0.0)
                error("A shock's loading depends on the model's variables (as with stochastic volatility, e.g. exp(sd)*ϵ), or a shock enters nonlinearly.  The projection and higher-order perturbation solvers hold each loading fixed at its steady-state value, so they would ignore this; only a first-order perturbation solution is available for this model.")
            end
        end
    end

end

"""
Solve a model to first-order accuracy using the method from Klein (2000)

Signature
=========
```
soln = solve_first_order(model,scheme)
```
"""
function solve_first_order(model::Union{REModelLinear,REModelPert,REModelAny},scheme::PerturbationScheme)

    if scheme.order != "first"
        error("A first order perturbation must be specified.")
    end

    ns = model.number_shocks
    if ns == 0
        soln = solve_first_order_det(model,scheme)
        return soln
    else
        soln = solve_first_order_stoch(model,scheme)
        return soln
    end

end

function solve_first_order_det(model::Union{REModelLinear,REModelPert,REModelAny},scheme::PerturbationScheme)

    nx = model.number_states
    ny = model.number_jumps
    nv = model.number_variables

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    # Compute the first-order deterministic terms

    d = compute_linearization(model,steady_state)

    a = d[1:nv,1:nv]
    b = -d[1:nv,nv+1:2*nv]

    # Construct QZ decomposition and reorder the generalized eigenvalues so that those with modulus greater
    # than "cutoff" reside at the bottom.

    q, z, sel = ordered_generalized_Schur!(a,b,cutoff) # Note a and b get over-written
    
    # Construct the rational expectations equilibrium by eliminating the unstable dynamics

    @views z11 = z[1:nx,1:nx]
    @views z21 = z[nx+1:nv,1:nx]
    @views t11 = b[1:nx,1:nx]
    @views s11 = a[1:nx,1:nx]

    if rank(z11) != nx
        error("The model does not have a stable solution.")
    end

    hx = (z11/t11)*(s11/z11)
    gx = z21/z11

    # Calculate the number of unstable eigenvalues

    grc = nv - sum(sel)

    soln_type = "determinate"
    if grc < ny
        soln_type = "indeterminate"
    elseif grc > ny
        soln_type = "explosive"
    end

    # Return the solution

    soln = FirstOrderSolutionDet(steady_state[1:nx],hx,steady_state[nx+1:nv],gx,grc,soln_type)
    return soln

end

function solve_first_order_stoch(model::Union{REModelLinear,REModelPert,REModelAny},scheme::PerturbationScheme)

    nx = model.number_states
    ny = model.number_jumps
    nv = model.number_variables
    ns = model.number_shocks

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    T = eltype(steady_state)

    # Compute the first-order deterministic terms

    d = compute_linearization(model,steady_state)

    a = d[1:nv,1:nv]
    b = -d[1:nv,nv+1:2*nv]

    # Construct QZ decomposition and reorder the generalized eigenvalues so that those with modulus greater
    # than "cutoff" reside at the bottom.

    q, z, sel = ordered_generalized_Schur!(a,b,cutoff) # Note a and b get over-written
    
    # Construct the rational expectations equilibrium by eliminating the unstable dynamics

    @views z11 = z[1:nx,1:nx]
    @views z21 = z[nx+1:nv,1:nx]
    @views t11 = b[1:nx,1:nx]
    @views s11 = a[1:nx,1:nx]

    if rank(z11) != nx
        error("The model does not have a stable solution.")
    end

    hx = (z11/t11)*(s11/z11)
    gx = z21/z11

    # Compute the first-order stochastic terms.  The equations containing shocks determine the next-period
    # values of the states they govern, D*x(+1) = ... - E*shocks, so those states load on the shocks through
    # k = -D\E.  (Row i of these equations need not be the law of motion for state i, nor need the
    # coefficient on the lead be one.)

    shock_rows   = findall(i -> any(d[i,2*nv+1:2*nv+ns] .!= 0.0),1:nv) # The equations that contain shocks
    D            = d[shock_rows,nv+1:nv+nx]
    shock_states = findall(j -> any(D[:,j] .!= 0.0),1:nx)                # The states whose next-period values they determine

    if length(shock_states) != length(shock_rows) || any(d[shock_rows,nv+nx+1:2*nv] .!= 0.0)
        error("Each equation containing shocks must determine the next-period value of one state variable.")
    end

    k = zeros(T,nx,ns)
    k[shock_states,:] .= -(D[:,shock_states]\d[shock_rows,2*nv+1:2*nv+ns])
    sigma = eye(T,ns)

    # Calculate the number of unstable eigenvalues

    grc = nv - sum(sel)

    soln_type = "determinate"
    if grc < ny
        soln_type = "indeterminate"
    elseif grc > ny
        soln_type = "explosive"
    end

    # Return the solution

    soln = FirstOrderSolutionStoch(steady_state[1:nx],hx,k,steady_state[nx+1:nv],gx,sigma,grc,soln_type)
    return soln

end

"""
Solve a model to second-order accuracy using the method from Gomme and Klein (2011)

Signature
=========
```
soln = solve_second_order(model,scheme)
```
"""
function solve_second_order(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    if scheme.order != "second"
        error("A second order perturbation must be specified.")
    end

    ns = model.number_shocks
    if ns == 0
        soln = solve_second_order_det(model,scheme)
        return soln
    else
        soln = solve_second_order_stoch(model,scheme)
        return soln
    end

end

function solve_second_order_det(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    nx = model.number_states
    ny = model.number_jumps
    nv = model.number_variables
    ne = model.number_equations

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    T = eltype(steady_state)

    # Calculate the first derivatives at the steady state

    d = compute_linearization(model,steady_state)

    # Calculate the Hessian at the steady state for each equation and stack the
    # Hessians vertically.

    point = [steady_state; steady_state]
    deriv2 = zeros(ne*2*nv,2*nv)
    for i = 1:ne
        deriv2[(i-1)*2*nv+1:i*2*nv,:] = ForwardDiff.hessian(model.each_eqn_function[i],point,ForwardDiff.HessianConfig(model.each_eqn_function[i],point,ForwardDiff.Chunk{2}()))[1:2*nv,1:2*nv]
    end

    # Compute the first-order solution

    first_order_soln = solve_first_order(model,PerturbationScheme(steady_state,cutoff,"first"))
    hx = first_order_soln.hx
    gx = first_order_soln.gx
    grc = first_order_soln.grc
    soln_type = first_order_soln.soln_type

    # Compute the second-order deterministic terms

    # Construct partitioned first derivative matrices

    @views fx  = d[:,1:nx]
    @views fy  = d[:,(nx+1):nv]
    @views fxp = d[:,(nv+1):(nv+nx)]
    @views fyp = d[:,(nv+nx+1):2*nv]

    # Set up the Sylvester equation needed to construct the matrices on the
    # second-order states.

    Mx = [I; gx; hx; gx*hx]
    q  = kron_prod_times_matrix(eye(T,nv),Mx',deriv2*Mx) #(eye(T,nv) ⊗ m')*(deriv2*m)
    b1 = kron(fxp,eye(T,nx)) #fxp ⊗ eye(T,nx) 
    b2 = kron(fyp,eye(T,nx)) #fyp ⊗ eye(T,nx)
    b4 = kron(fy,eye(T,nx)) #fy ⊗ eye(T,nx) 
    c1 = kron(eye(T,ny),hx') #eye(T,ny) ⊗ hx'
    c2 = kron(gx,eye(T,nx)) #gx ⊗ eye(T,nx)

    # Use a Sylvester equation solver to compute the second order terms on the
    # states.

    A = [b1+b2*c2 b4]
    C = hx
    B = [zeros(size(b2,1),nx*nx) b2*c1]
    D = q

    B .= A\B
    D .= A\D

    z = dsylvester(B,C,-D)
    hxx = Matrix(reshape(z[1:nx*nx,:]',nx*nx,nx)')
    gxx = Matrix(reshape(z[nx^2+1:end,:]',nx*nx,ny)')

    # Return the solution

    soln = SecondOrderSolutionDet(steady_state[1:nx],hx,hxx,steady_state[nx+1:nv],gx,gxx,grc,soln_type)
    return soln

end

function solve_second_order_stoch(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    nx = model.number_states
    ny = model.number_jumps
    nv = model.number_variables
    ne = model.number_equations
    ns = model.number_shocks

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    T = eltype(steady_state)

    # Calculate the first derivatives at the steady state

    d = compute_linearization(model,steady_state)

    # Calculate the Hessian at the steady state for each equation and stack the
    # Hessians vertically.

    point = [steady_state; steady_state; zeros(ns)]
    deriv2 = zeros(ne*2*nv,2*nv)
    for i = 1:ne
        deriv2[(i-1)*2*nv+1:i*2*nv,:] = ForwardDiff.hessian(model.each_eqn_function[i], point, ForwardDiff.HessianConfig(model.each_eqn_function[i], point, ForwardDiff.Chunk{2}()))[1:2*nv,1:2*nv]
    end

    # Compute the first-order solution 

    first_order_soln = solve_first_order(model, PerturbationScheme(steady_state, cutoff, "first"))
    hx        = first_order_soln.hx
    gx        = first_order_soln.gx
    grc       = first_order_soln.grc
    soln_type = first_order_soln.soln_type
    k         = first_order_soln.k
    sigma     = first_order_soln.sigma

    # Compute the second-order deterministic terms

    # Construct partitioned first derivative matrices

    @views fx  = d[:,1:nx]
    @views fy  = d[:,(nx+1):nv]
    @views fxp = d[:,(nv+1):(nv+nx)]
    @views fyp = d[:,(nv+nx+1):2*nv]

    # Set up the Sylvester equation needed to construct the matrices on the
    # second-order states.

    Mx = [I; gx; hx; gx * hx]
    q = kron_prod_times_matrix(eye(T,nv),Mx',deriv2*Mx) #(eye(T,nv) ⊗ m')*(deriv2*m)
    b1 = kron(fxp,eye(T,nx)) #fxp ⊗ eye(T,nx) 
    b2 = kron(fyp,eye(T,nx)) #fyp ⊗ eye(T,nx)
    b4 = kron(fy,eye(T,nx)) #fy ⊗ eye(T,nx) 
    c1 = kron(eye(T,ny),hx') #eye(T,ny) ⊗ hx'
    c2 = kron(gx,eye(T,nx)) #gx ⊗ eye(T,nx)

    # Use a Sylvester equation solver to compute the second order terms on the states.

    A = [b1+b2*c2 b4]
    B = [zeros(size(b2,1),nx*nx) b2*c1]
    C = hx
    D = q

    B .= A\B
    D .= A\D

    z = dsylvester(B,C,-D)
    hxx = z[1:nx*nx,:]
    gxx = z[nx^2+1:end,:]

    # Compute the second-order stochastic terms

    # Set up the LP problem needed to construct the intercepts, which contain
    # the volatility effects

    qq = [fxp+fyp*gx fyp+fy]
    nn = [zeros(nv,nx); I; gx]
    q = fyp*tracem(kron_prod_times_matrix(eye(T,ny),k*sigma'*k',gxx)) + tracem(kron_prod_times_matrix(eye(T,nv),nn',deriv2*nn*k*sigma'*k'))
    ss = -qq\q
    hss = ss[1:nx]
    gss = ss[nx+1:nv]

    # Reshape hxx and gxx to be conformable with Binning, Levintal, etc.

    hxx = Matrix(reshape(z[1:nx*nx,:]',nx*nx,nx)')
    gxx = Matrix(reshape(z[nx^2+1:end,:]',nx*nx,ny)')

    # Return the solution

    soln = SecondOrderSolutionStoch(steady_state[1:nx],hx,hss,hxx,k,steady_state[nx+1:nv],gx,gss,gxx,sigma,grc,soln_type)
    return soln

end

"""
Solve a model to third-order accuracy using the method from Binning (2013)

Signature
=========
```
soln = solve_third_order(model,scheme)
```
"""
function solve_third_order(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme,skewness::Union{Array{T,1},Array{T,2}} = zeros(model.number_shocks,model.number_shocks^2)) where {T<:Real}

    if scheme.order != "third"
        error("A third order perturbation must be supplied.")
    end

    ns = model.number_shocks
    if ns == 0
        soln = solve_third_order_det(model,scheme)
        return soln
    else
        soln = solve_third_order_stoch(model,scheme,skewness)
        return soln
    end

end

function solve_third_order_det(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    nv = model.number_variables
    nx = model.number_states
    ny = model.number_jumps
    ne = model.number_equations

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    # Compute the first, second, and third derivatives

    model_equations = model.each_eqn_function
    point = [steady_state; steady_state]

    first_derivs  = zeros(ne,2*nv)
    second_derivs = zeros(ne,4*nv^2)
    third_derivs  = zeros(ne,8*nv^3)

    for i = 1:ne

        first_d(x) = ForwardDiff.gradient(model_equations[i],x,ForwardDiff.GradientConfig(model_equations[i],x,ForwardDiff.Chunk{2}()))[1:2*nv]
        first_derivs[i,:] .= first_d(point)

        #second_d(x) = ForwardDiff.hessian(model_equations[i],x,ForwardDiff.HessianConfig(model_equations[i],x,ForwardDiff.Chunk{2}()))[:,1:2*nv]
        second_d(x) = ForwardDiff.jacobian(first_d,x,ForwardDiff.JacobianConfig(first_d,x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        second_derivs[i,:] .= vec(second_d(point))

        third_d(x) = ForwardDiff.jacobian(second_d,x,ForwardDiff.JacobianConfig(second_d,x,ForwardDiff.Chunk{2}()))[:,1:2*nv]
        third_derivs[i,:] .= vec(third_d(point))

    end

    # Compute the first-order solution

    first_order_soln = solve_first_order(model,PerturbationScheme(steady_state,cutoff,"first"))
    hx        = first_order_soln.hx
    gx        = first_order_soln.gx
    grc       = first_order_soln.grc
    soln_type = first_order_soln.soln_type

    # Compute the second-order deterministic terms

    Mx = [I; gx; hx; gx*hx] # Gradient of the policy functions

    @views fx  = first_derivs[:,1:nx]
    @views fy  = first_derivs[:,nx+1:nv]
    @views fxp = first_derivs[:,nv+1:nv+nx]
    @views fyp = first_derivs[:,nv+nx+1:2*nv]

    A = [fxp+fyp*gx fy]
    B = [zeros(nv,nx) fyp]
    D = -matrix_times_kron_prod(second_derivs,Mx,Mx)

    z = martin_van_loan(A,B,hx,D,1)
    hxx = z[1:nx,:]
    gxx = z[nx+1:nv,:]

    # Compute the third-order deterministic terms

    Mxx = [zeros(nx,nx^2); gxx; hxx; gxx*kron(hx,hx) + gx*hxx] # Hessian of the policy functions

    omega1 = create_omega3(nx)

    D = -matrix_times_kron_prod(third_derivs,Mx,Mx,Mx) - matrix_times_kron_prod(second_derivs,Mx,Mxx)*omega1 - fyp*gxx*kron(hx,hxx)*omega1

    z = martin_van_loan(A,B,hx,D,2)
    hxxx = z[1:nx,:]
    gxxx = z[nx+1:nv,:]

    # Return the solution

    soln = ThirdOrderSolutionDet(steady_state[1:nx],hx,hxx,hxxx,steady_state[nx+1:nv],gx,gxx,gxxx,grc,soln_type)
    return soln

end

function solve_third_order_stoch(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme,skewness::Union{Array{T,1},Array{T,2}}) where {T<:Real}

    ns = model.number_shocks
    nv = model.number_variables
    nx = model.number_states
    ny = model.number_jumps
    ne = model.number_equations

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    # Compute the first, second, and third derivatives

    model_equations = model.each_eqn_function
    point = [steady_state; steady_state; zeros(ns)]

    first_derivs  = zeros(ne,2*nv)
    second_derivs = zeros(ne,4*nv^2)
    third_derivs  = zeros(ne,8*nv^3)

    for i = 1:ne

        first_d(x) = ForwardDiff.gradient(model_equations[i],x,ForwardDiff.GradientConfig(model_equations[i],x,ForwardDiff.Chunk{2}()))[1:2*nv]
        first_derivs[i,:] .= first_d(point)

        #second_d(x) = ForwardDiff.hessian(model_equations[i],x,ForwardDiff.HessianConfig(model_equations[i],x,ForwardDiff.Chunk{2}()))[1:2*nv,1:2*nv]
        second_d(x) = ForwardDiff.jacobian(first_d,x,ForwardDiff.JacobianConfig(first_d,x,ForwardDiff.Chunk{1}()))[1:2*nv,1:2*nv]
        second_derivs[i,:] .= vec(second_d(point))

        third_d(x) = ForwardDiff.jacobian(second_d,x,ForwardDiff.JacobianConfig(second_d,x,ForwardDiff.Chunk{2}()))[:,1:2*nv]
        third_derivs[i,:] .= vec(third_d(point))

    end

    # Compute the first-order solution

    first_order_soln = solve_first_order(model,PerturbationScheme(steady_state,cutoff,"first"))
    hx        = first_order_soln.hx
    gx        = first_order_soln.gx
    grc       = first_order_soln.grc
    soln_type = first_order_soln.soln_type
    k         = first_order_soln.k
    sigma     = first_order_soln.sigma

    # Compute the second-order deterministic terms

    Mx = [I; gx; hx; gx*hx] # Gradient of the policy functions

    @views fx  = first_derivs[:,1:nx]
    @views fy  = first_derivs[:,nx+1:nv]
    @views fxp = first_derivs[:,nv+1:nv+nx]
    @views fyp = first_derivs[:,nv+nx+1:2*nv]

    A = [fxp+fyp*gx fy]
    B = [zeros(nv,nx) fyp]
    D = -matrix_times_kron_prod(second_derivs,Mx,Mx)

    z = martin_van_loan(A,B,hx,D,1)
    hxx = z[1:nx,:]
    gxx = z[nx+1:nv,:]

    # Compute the second-order stochastic terms

    Ns = [zeros(nv,nx); I; gx]

    G = [fxp + fyp*gx fy + fyp]
    F = -trm(matrix_times_kron_prod(second_derivs,Ns,Ns*k*sigma*k')) .- fyp*trm(matrix_times_kron_prod(gxx,eye(T,nx),k*sigma*k'))

    z = G\F
    hss = z[1:nx]
    gss = z[nx+1:nv]

    # Compute the third-order deterministic terms

    Mxx = [zeros(nx,nx^2); gxx; hxx; gxx*kron(hx,hx) + gx*hxx] # Hessian of the policy functions

    omega1 = create_omega3(nx)

    D = -matrix_times_kron_prod(third_derivs,Mx,Mx,Mx) .- matrix_times_kron_prod(second_derivs,Mx,Mxx)*omega1 .- fyp*gxx*kron(hx,hxx)*omega1

    z = martin_van_loan(A,B,hx,D,2)
    hxxx = z[1:nx,:]
    gxxx = z[nx+1:nv,:]

    # Compute the third-order stochastic terms

    Msx = [zeros(nv + nx,nx^2); gxx*kron(hx,eye(T,nx))]
    Mss = [zeros(nx,1); gss; hss; gx*hss + trm(gxx*kron(eye(T,nx),k*sigma*k')) + gss]

    C = hx
    F = (-trm2(matrix_times_kron_prod(third_derivs,Mx,Ns,Ns*k*sigma*k')) .- 2*trm2(matrix_times_kron_prod(second_derivs,Msx,Ns*k*sigma*k')) .- matrix_times_kron_prod(second_derivs,Mx,Mss[:,:])
        .-fyp*(trm2(gxxx*kron(hx,eye(T,nx^2))*kron(eye(T,nx^2),k*sigma*k')) .+ matrix_times_kron_prod(gxx,hx,hss[:,:])))

    F .= A\F

    z = dsylvester(A\B,C,F) # Solves A*z + B*z*hx = F, written as z + (A\B)*z*hx = A\F
    hssx = z[1:nx,:]
    gssx = z[nx+1:nv,:]

    # Compute the third-order stochastic terms related to skewness

    hsss = zeros(nx)
    gsss = zeros(ny)

    Nss = [zeros(nv+nx,nx^2); gxx]

    if any(skewness .!= 0.0)

        # skewness holds the third moments of the innovations (ns x ns^2); the third moments of the
        # state innovations, k*v, are k*skewness*kron(k,k)' (nx x nx^2)

        skew = k*reshape(skewness,ns,ns^2)*kron(k,k)'

        F = -trm(third_derivs*kron(Ns,kron(Ns,Ns*skew))) .- 3*trm(second_derivs*kron(Nss,Ns*skew)) .- fyp*trm(gxxx*kron(eye(T,nx^2),skew))
        z = G\F
        hsss .= z[1:nx]
        gsss .= z[nx+1:nv]

    end

    # Return the solution

    soln = ThirdOrderSolutionStoch(steady_state[1:nx],hx,hss,hxx,hsss,hssx,hxxx,k,steady_state[nx+1:nv],gx,gss,gxx,gsss,gssx,gxxx,sigma,skewness,grc,soln_type)
    return soln

end

"""
Solve a model to fourth-order accuracy drawing on Binning (2013) and Levintal (2017).

Signature
=========
```
soln = solve_fourth_order(model,scheme)
```
"""
function solve_fourth_order(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    if scheme.order != "fourth"
        error("A fourth order perturbation must be supplied.")
    end

    ns = model.number_shocks
    if ns == 0
        soln = solve_fourth_order_det(model,scheme)
        return soln
    else
        soln = solve_fourth_order_stoch(model,scheme)
        return soln
    end

end

function solve_fourth_order_det(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    nv = model.number_variables
    nx = model.number_states
    ny = model.number_jumps
    ne = model.number_equations

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    # Compute the first, second, third, and fourth derivatives

    model_equations = model.each_eqn_function
    point = [steady_state; steady_state]

    first_derivs  = zeros(ne,2*nv)
    second_derivs = zeros(ne,4*nv^2)
    third_derivs  = zeros(ne,8*nv^3)
    fourth_derivs = zeros(ne,16*nv^4)

    for i = 1:ne

        first_d(x) = ForwardDiff.gradient(model_equations[i],x,ForwardDiff.GradientConfig(model_equations[i],x,ForwardDiff.Chunk{1}()))[1:2*nv]
        first_derivs[i,:] .= first_d(point)

        #second_d(x) = ForwardDiff.hessian(model_equations[i],x,ForwardDiff.HessianConfig(model_equations[i],x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        second_d(x) = ForwardDiff.jacobian(first_d,x,ForwardDiff.JacobianConfig(first_d,x,ForwardDiff.Chunk{1}()))[1:2*nv,1:2*nv]
        second_derivs[i,:] .= vec(second_d(point))

        third_d(x) = ForwardDiff.jacobian(second_d,x,ForwardDiff.JacobianConfig(second_d,x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        third_derivs[i,:] .= vec(third_d(point))

        fourth_d(x) = ForwardDiff.jacobian(third_d,x,ForwardDiff.JacobianConfig(third_d,x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        fourth_derivs[i,:] .= vec(fourth_d(point))

    end

    # Compute the first-order solution

    first_order_soln = solve_first_order(model,PerturbationScheme(steady_state,cutoff,"first"))
    hx        = first_order_soln.hx
    gx        = first_order_soln.gx
    grc       = first_order_soln.grc
    soln_type = first_order_soln.soln_type

    # Compute the second-order deterministic terms

    Mx = [I; gx; hx; gx*hx] # Gradient of the policy functions

    @views fx  = first_derivs[:,1:nx]
    @views fy  = first_derivs[:,nx+1:nv]
    @views fxp = first_derivs[:,nv+1:nv+nx]
    @views fyp = first_derivs[:,nv+nx+1:2*nv]

    A = [fxp+fyp*gx fy]
    B = [zeros(nv,nx) fyp]
    D = -matrix_times_kron_prod(second_derivs,Mx,Mx)

    z = martin_van_loan(A,B,hx,D,1)
    hxx = z[1:nx,:]
    gxx = z[nx+1:nv,:]

    # Compute the third-order deterministic terms

    Mxx = [zeros(nx,nx^2); gxx; hxx; gxx*kron(hx,hx) + gx*hxx] # Hessian of the policy functions

    omega1 = create_omega3(nx)

    D = -matrix_times_kron_prod(third_derivs,Mx,Mx,Mx) - matrix_times_kron_prod(second_derivs,Mx,Mxx)*omega1 - fyp*gxx*kron(hx,hxx)*omega1

    z = martin_van_loan(A,B,hx,D,2)
    hxxx = z[1:nx,:]
    gxxx = z[nx+1:nv,:]

    # Compute the fourth-order deterministic terms

    Mxxx = [zeros(nx,nx^3); gxxx; hxxx; gxxx*kron(hx,hx,hx) + gxx*kron(hxx,hx)*omega1 + gx*hxxx] # Third derivatives of the policy functions

    omega2, omega3, omega4 = create_omega4(nx)

    D = (-matrix_times_kron_prod(fourth_derivs,[Mx, Mx, Mx, Mx]) - matrix_times_kron_prod(third_derivs,[Mx, Mx, Mxx])*omega2 - matrix_times_kron_prod(second_derivs,Mx,Mxxx)*omega3 - matrix_times_kron_prod(second_derivs,Mxx,Mxx)*omega4
        -fyp*(matrix_times_kron_prod(gxxx,[hx, hx, hxx])*omega2 + matrix_times_kron_prod(gxx,hx,hxxx)*omega3 + matrix_times_kron_prod(gxx,hxx,hxx)*omega4))

    z = martin_van_loan(A,B,hx,D,3)
    hxxxx = z[1:nx,:]
    gxxxx = z[nx+1:nv,:]

    # Return the solution

    soln = FourthOrderSolutionDet(steady_state[1:nx],hx,hxx,hxxx,hxxxx,steady_state[nx+1:nv],gx,gxx,gxxx,gxxxx,grc,soln_type)
    return soln

end

function solve_fourth_order_stoch(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme)

    ns = model.number_shocks
    nv = model.number_variables
    nx = model.number_states
    ny = model.number_jumps
    ne = model.number_equations

    steady_state = scheme.steady_state
    cutoff = scheme.cutoff

    # Compute the first, second, third and fourth derivatives

    model_equations = model.each_eqn_function
    point = [steady_state; steady_state; zeros(ns)]

    first_derivs  = zeros(ne,2*nv)
    second_derivs = zeros(ne,4*nv^2)
    third_derivs  = zeros(ne,8*nv^3)
    fourth_derivs = zeros(ne,16*nv^4)

    for i = 1:ne

        first_d(x) = ForwardDiff.gradient(model_equations[i],x,ForwardDiff.GradientConfig(model_equations[i],x,ForwardDiff.Chunk{1}()))[1:2*nv]
        first_derivs[i,:] .= first_d(point)

        #second_d(x) = ForwardDiff.hessian(model_equations[i],x,ForwardDiff.HessianConfig(model_equations[i],x,ForwardDiff.Chunk{1}()))[1:2*nv,1:2*nv]
        second_d(x) = ForwardDiff.jacobian(first_d,x,ForwardDiff.JacobianConfig(first_d,x,ForwardDiff.Chunk{1}()))[1:2*nv,1:2*nv]
        second_derivs[i,:] .= vec(second_d(point))

        third_d(x) = ForwardDiff.jacobian(second_d,x,ForwardDiff.JacobianConfig(second_d,x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        third_derivs[i,:] .= vec(third_d(point))

        fourth_d(x) = ForwardDiff.jacobian(third_d,x,ForwardDiff.JacobianConfig(third_d,x,ForwardDiff.Chunk{1}()))[:,1:2*nv]
        fourth_derivs[i,:] .= vec(fourth_d(point))

    end

    # Compute the first-order Solution

    first_order_soln = solve_first_order(model,PerturbationScheme(steady_state,cutoff,"first"))
    hx        = first_order_soln.hx
    gx        = first_order_soln.gx
    grc       = first_order_soln.grc
    soln_type = first_order_soln.soln_type
    k         = first_order_soln.k
    sigma     = first_order_soln.sigma

    # Compute the second-order deterministic terms

    Mx = [I; gx; hx; gx*hx] # Gradient of the policy functions

    @views fx  = first_derivs[:,1:nx]
    @views fy  = first_derivs[:,nx+1:nv]
    @views fxp = first_derivs[:,nv+1:nv+nx]
    @views fyp = first_derivs[:,nv+nx+1:2*nv]

    A = [fxp+fyp*gx fy]
    B = [zeros(nv,nx) fyp]
    D = -matrix_times_kron_prod(second_derivs,Mx,Mx)

    z = martin_van_loan(A,B,hx,D,1)
    hxx = z[1:nx,:]
    gxx = z[nx+1:nv,:]

    # Compute the second-order stochastic terms

    Ns = [zeros(nv,nx); I; gx]

    G = [fxp+fyp*gx fy+fyp]
    F = -trm(matrix_times_kron_prod(second_derivs,Ns,Ns*k*sigma*k')) .- fyp*trm(matrix_times_kron_prod(gxx,eye(nx),k*sigma*k'))

    z = G\F
    hss = z[1:nx]
    gss = z[nx+1:nv]

    # Compute the third-order deterministic terms

    Mxx = [zeros(nx,nx^2); gxx; hxx; gxx*kron(hx,hx) + gx*hxx] # Hessian of the policy functions

    omega1 = create_omega3(nx)

    D = -matrix_times_kron_prod(third_derivs,Mx,Mx,Mx) .- matrix_times_kron_prod(second_derivs,Mx,Mxx)*omega1 .- fyp*gxx*kron(hx,hxx)*omega1

    z = martin_van_loan(A,B,hx,D,2)
    hxxx = z[1:nx,:]
    gxxx = z[nx+1:nv,:]

    # Compute the third-order stochastic terms

    Mxs = [zeros(nv+nx,nx^2); gxx*kron(hx,eye(nx))]
    Mss = [zeros(nx,1); gss; hss; gx*hss+trm(gxx*kron(eye(nx),k*sigma*k'))+gss]

    C = hx
    F = (-trm2(matrix_times_kron_prod(third_derivs,Mx,Ns,Ns*k*sigma*k')) .- 2*trm2(matrix_times_kron_prod(second_derivs,Mxs,Ns*k*sigma*k')) .- matrix_times_kron_prod(second_derivs,Mx,Mss[:,:])
        .-fyp*(trm2(gxxx*kron(hx,eye(nx^2))*kron(eye(nx^2),k*sigma*k')) .+ matrix_times_kron_prod(gxx,hx,hss[:,:])))

    F .= A\F

    z = dsylvester(A\B,C,F) # Solves A*z + B*z*hx = F, written as z + (A\B)*z*hx = A\F
    hssx = z[1:nx,:]
    gssx = z[nx+1:nv,:]

    #hsxx = zeros(nx,nx^2)
    #gsxx = zeros(ny,nx^2)

    #hsss = zeros(nx)
    #gsss = zeros(ny)

    # Compute the fourth-order deterministic terms

    Mxxx = [zeros(nx,nx^3); gxxx; hxxx; gxxx*kron(hx,hx,hx) + gxx*kron(hx,hxx)*omega1 + gx*hxxx] # Third derivatives of the policy functions

    omega2, omega3, omega4 = create_omega4(nx)

    D = (-matrix_times_kron_prod(fourth_derivs,[Mx,Mx,Mx,Mx]) .- matrix_times_kron_prod(third_derivs,[Mx,Mx,Mxx])*omega2 .- matrix_times_kron_prod(second_derivs,Mx,Mxxx)*omega3 .- matrix_times_kron_prod(second_derivs,Mxx,Mxx)*omega4
        .-fyp*(matrix_times_kron_prod(gxxx,[hx,hx,hxx])*omega2 .+ matrix_times_kron_prod(gxx,hx,hxxx)*omega3 .+ matrix_times_kron_prod(gxx,hxx,hxx)*omega4))

    z = martin_van_loan(A,B,hx,D,3)
    hxxxx = z[1:nx,:]
    gxxxx = z[nx+1:nv,:]

    # Compute the fourth-order stochastic terms

    #= The expected model residual is E[f(v(x,σ,u))], where u = σ*k*v(t+1) and 
       v(x,σ,u) = [x; g(x,σ); h(x,σ)+u; g(h(x,σ)+u,σ)].  Expanding in u, its σσxx- and σσσσ-derivatives
       at the steady state are

         Φ_σσxx + tr(Φ_uuxx*ksk)   and   Φ_σσσσ + 6*tr(Φ_uuσσ*ksk) + E[Φ_uuuu(u,u,u,u)],

       where Φ(x,σ,u) = f(v(x,σ,u)) and ksk = k*sigma*k', the variance of the state innovations.  The derivatives of Φ follow from Faà di Bruno's
       formula and the derivatives of v below; odd σ-derivatives of h and g are zero, and the 
       innovations are normally distributed. =#

    ksk = k*sigma*k'
    Ix  = eye(nx)

    Vu   = Ns                                                                     # v_u
    Vuu  = [zeros(nv+nx,nx^2); gxx]                                               # v_uu
    Vxu  = [zeros(nv+nx,nx^2); gxx*kron(hx,Ix)]                                   # v_xu, columns (x,u)
    Vuuu = [zeros(nv+nx,nx^3); gxxx]                                              # v_uuu
    Vxuu = [zeros(nv+nx,nx^3); gxxx*kron(hx,Ix,Ix)]                               # v_xuu, columns (x,u,u)
    Vxxu = [zeros(nv+nx,nx^3); gxxx*kron(hx,hx,Ix) + gxx*kron(hxx,Ix)]            # v_xxu, columns (x,x,u)
    Vss  = [zeros(nx,1); gss; hss; gx*hss + gss]                                  # v_σσ
    Vssx = [zeros(nx,nx); gssx; hssx; gxx*kron(hx,hss) + gx*hssx + gssx*hx]       # v_σσx
    Vuss = [zeros(nv+nx,nx); gxx*kron(Ix,hss) + gssx]                             # v_uσσ

    # Terms for hssxx and gssxx

    D = (matrix_times_kron_prod(second_derivs,Vss,Mxx) .+ matrix_times_kron_prod(second_derivs,Vssx,Mx) .+ matrix_times_kron_prod(second_derivs,Mx,Vssx) .+ matrix_times_kron_prod(third_derivs,Vss,Mx,Mx)
        .+ fyp*(gxxx*kron(hx,hx,hss) + gxx*kron(hxx,hss) + gxx*kron(hx,hssx) + gxx*kron(hssx,hx) + gssx*hxx))  # Φ_σσxx, excluding the terms in hssxx and gssxx

    D .+= (contract_slots(fyp*(gxxxx*kron(hx,hx,Ix,Ix) + gxxx*kron(hxx,Ix,Ix)),nx,ksk,(1,2),(3,4))           # tr(Φ_uuxx*ksk)
        .+ 2*contract_slots(matrix_times_kron_prod(second_derivs,Vxxu,Vu),nx,ksk,(1,2),(3,4))
        .+ contract_slots(matrix_times_kron_prod(second_derivs,Vxuu,Mx),nx,ksk,(1,4),(2,3))
        .+ contract_slots(matrix_times_kron_prod(second_derivs,Mx,Vxuu),nx,ksk,(1,2),(3,4))
        .+ contract_slots(matrix_times_kron_prod(second_derivs,Mxx,Vuu),nx,ksk,(1,2),(3,4))
        .+ 2*contract_slots(matrix_times_kron_prod(second_derivs,Vxu,Vxu),nx,ksk,(1,3),(2,4))
        .+ contract_slots(matrix_times_kron_prod(third_derivs,Mxx,Vu,Vu),nx,ksk,(1,2),(3,4))
        .+ contract_slots(matrix_times_kron_prod(third_derivs,Vuu,Mx,Mx),nx,ksk,(3,4),(1,2))
        .+ 2*contract_slots(matrix_times_kron_prod(third_derivs,Vxu,Mx,Vu),nx,ksk,(1,3),(2,4))
        .+ 2*contract_slots(matrix_times_kron_prod(third_derivs,Mx,Vxu,Vu),nx,ksk,(1,2),(3,4))
        .+ contract_slots(matrix_times_kron_prod(fourth_derivs,[Mx,Mx,Vu,Vu]),nx,ksk,(1,2),(3,4)))

    z = martin_van_loan(A,B,hx,-D,1)
    hxxss = z[1:nx,:]
    gxxss = z[nx+1:nv,:]

    # Terms for hssss and gssss

    F = (3*matrix_times_kron_prod(second_derivs,Vss,Vss)[:,1] .+ fyp*(3*gxx*kron(hss,hss) .+ 6*gssx*hss))  # Φ_σσσσ, excluding the terms in hssss and gssss

    F .+= 6*((fyp*(gxxx*kron(Ix,Ix,hss) + gxxss) .+ 2*matrix_times_kron_prod(second_derivs,Vuss,Vu) .+ matrix_times_kron_prod(second_derivs,Vss,Vuu) .+ matrix_times_kron_prod(third_derivs,Vss,Vu,Vu))*vec(ksk))  # 6*tr(Φ_uuσσ*ksk)

    F .+= ((fyp*gxxxx .+ 4*matrix_times_kron_prod(second_derivs,Vuuu,Vu) .+ 3*matrix_times_kron_prod(second_derivs,Vuu,Vuu) .+ 6*matrix_times_kron_prod(third_derivs,Vuu,Vu,Vu) 
        .+ matrix_times_kron_prod(fourth_derivs,[Vu,Vu,Vu,Vu]))*normal_fourth_moments(ksk))  # E[Φ_uuuu(u,u,u,u)]

    G = [fxp+fyp*gx fy+fyp]

    z = -G\F
    hssss = z[1:nx]
    gssss = z[nx+1:nv]

    # Return the solution
    
    soln = FourthOrderSolutionStoch(steady_state[1:nx],hx,hss,hxx,hssx,hxxx,hssss,hxxss,hxxxx,k,steady_state[nx+1:nv],gx,gss,gxx,gssx,gxxx,gssss,gxxss,gxxxx,sigma,grc,soln_type)
    return soln

end

"""
Computes, from a perturbation solution, the coefficients of the polynomials that approximate a
model's deriv{v|s} terms.  Each term is the derivative of the decision rule for v (or, when v is
the lead of a state, of that state's transition equation) with respect to the state s, which is
a polynomial in the deviation of the state from its steady state, dx:

    deriv = c0 + c1*dx + c2*kron(dx,dx) + c3*kron(dx,dx,dx)

Row k of c0, c1, c2, and c3 holds the coefficients for the k'th term.  The terms in the shocks'
variance are evaluated at sigma = 1, so they enter the coefficients.

Internal function; not exposed to users.
"""
function derivative_coefficients(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:PerturbationSolution,S<:Integer}

    nx = length(soln.hbar)
    nd = length(derivs_num)

    T = eltype(soln.hx)

    c0 = zeros(T,nd)
    c1 = zeros(T,nd,nx)
    c2 = zeros(T,nd,nx^2)
    c3 = zeros(T,nd,nx^3)

    # Stacking the jumps' decision rules above the states' transition equations puts the rows in the
    # order in which derivs_num numbers them

    p1 = [soln.gx; soln.hx]
    for k = 1:nd
        c0[k] = p1[derivs_num[k],derivs_den[k]]
    end

    if hasproperty(soln,:gxx) # From (1/2)*gxx*kron(dx,dx)
        p2 = [soln.gxx; soln.hxx]
        for k = 1:nd
            r = derivs_num[k]
            s = derivs_den[k]
            for i = 1:nx
                c1[k,i] = (1/2)*(p2[r,(s-1)*nx+i] + p2[r,(i-1)*nx+s])
            end
        end
    end

    if hasproperty(soln,:gxxx) # From (1/6)*gxxx*kron(dx,dx,dx)
        p3 = [soln.gxxx; soln.hxxx]
        for k = 1:nd
            r = derivs_num[k]
            s = derivs_den[k]
            for i = 1:nx
                for j = 1:nx
                    c2[k,(i-1)*nx+j] = (1/6)*(p3[r,(s-1)*nx^2+(i-1)*nx+j] + p3[r,(i-1)*nx^2+(s-1)*nx+j] + p3[r,(i-1)*nx^2+(j-1)*nx+s])
                end
            end
        end
    end

    if hasproperty(soln,:gxxxx) # From (1/24)*gxxxx*kron(dx,dx,dx,dx)
        p4 = [soln.gxxxx; soln.hxxxx]
        for k = 1:nd
            r = derivs_num[k]
            s = derivs_den[k]
            for i = 1:nx
                for j = 1:nx
                    for l = 1:nx
                        c3[k,(i-1)*nx^2+(j-1)*nx+l] = (1/24)*(p4[r,(s-1)*nx^3+(i-1)*nx^2+(j-1)*nx+l] + p4[r,(i-1)*nx^3+(s-1)*nx^2+(j-1)*nx+l]
                                                    + p4[r,(i-1)*nx^3+(j-1)*nx^2+(s-1)*nx+l] + p4[r,(i-1)*nx^3+(j-1)*nx^2+(l-1)*nx+s])
                    end
                end
            end
        end
    end

    if hasproperty(soln,:gssx) # From (3/6)*gssx*dx
        p5 = [soln.gssx; soln.hssx]
        for k = 1:nd
            c0[k] += (1/2)*p5[derivs_num[k],derivs_den[k]]
        end
    end

    if hasproperty(soln,:gssxx) # From (6/24)*gssxx*kron(dx,dx)
        p6 = [soln.gssxx; soln.hssxx]
        for k = 1:nd
            r = derivs_num[k]
            s = derivs_den[k]
            for i = 1:nx
                c1[k,i] += (1/4)*(p6[r,(s-1)*nx+i] + p6[r,(i-1)*nx+s])
            end
        end
    end

    return c0, c1, c2, c3

end

"""
Evaluates the polynomials that approximate a model's deriv{} terms at the deviation of the state
from its steady state, dx.  See derivative_coefficients().

Internal function; not exposed to users.
"""
function derivative_polynomial(c0::Array{T,1},c1::Array{T,2},c2::Array{T,2},c3::Array{T,2},dx::AbstractArray{R,1}) where {T<:Real,R<:Real}

    d = c0 + c1*dx + c2*kron(dx,dx) + c3*kron(dx,kron(dx,dx))

    return d

end

"""
Returns a version of a model containing deriv{} terms in which each term is replaced by a
polynomial in the state with coefficients c0, c1, c2, and c3, centred at xbar, the states'
steady state.  The model returned contains no deriv{} terms, so the steady-state and
perturbation solvers can be applied to it.

Internal function; not exposed to users.
"""
function gee_model(model::Union{REModelPert,REModelAny},c0::Array{T,1},c1::Array{T,2},c2::Array{T,2},c3::Array{T,2},xbar::Array{T,1}) where {T<:Real}

    nx = model.number_states
    ny = model.number_jumps
    ns = model.number_shocks
    nv = model.number_variables
    ne = model.number_equations
    eqns_approx = model.eqns_approximated
    vars = model.variables

    # In the static equations each deriv{} term takes its steady-state value, c0

    nlsse(f,x) = model.nlsolve_static_function(f,[x;c0])
    sf(x) = model.static_function([x;c0])
    df(x) = model.dynamic_function([x;derivative_polynomial(c0,c1,c2,c3,x[1:nx]-xbar)])

    ief = Array{Function}(undef,ne)
    for i = 1:ne
        ffie(x) = model.each_eqn_function[i]([x;derivative_polynomial(c0,c1,c2,c3,x[1:nx]-xbar)])
        ief[i] = ffie
    end

    newmod = REModelPert(nx,ny,ns,nv,ne,eqns_approx,Int64[],Int64[],Int64[],vars,nlsse,sf,df,ief)

    return newmod

end

"""
Returns the solution of a lower order, `order`, formed from the lower-order terms of a
perturbation solution.  A fourth-order solution assumes that the shocks have no skewness, so the
third-order solution formed from it has none.

Internal function; not exposed to users.
"""
function lower_order_solution(soln::R,order::Q) where {R<:PerturbationSolution,Q<:AbstractString}

    if order == "first"
        if typeof(soln) <: PerturbationSolutionDet
            new_soln = FirstOrderSolutionDet(soln.hbar,soln.hx,soln.gbar,soln.gx,soln.grc,soln.soln_type)
        else
            new_soln = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
        end
    elseif order == "second"
        if typeof(soln) <: PerturbationSolutionDet
            new_soln = SecondOrderSolutionDet(soln.hbar,soln.hx,soln.hxx,soln.gbar,soln.gx,soln.gxx,soln.grc,soln.soln_type)
        else
            new_soln = SecondOrderSolutionStoch(soln.hbar,soln.hx,soln.hss,soln.hxx,soln.k,soln.gbar,soln.gx,soln.gss,soln.gxx,soln.sigma,soln.grc,soln.soln_type)
        end
    elseif order == "third"
        if typeof(soln) <: PerturbationSolutionDet
            new_soln = ThirdOrderSolutionDet(soln.hbar,soln.hx,soln.hxx,soln.hxxx,soln.gbar,soln.gx,soln.gxx,soln.gxxx,soln.grc,soln.soln_type)
        else
            nx = length(soln.hbar)
            ny = length(soln.gbar)
            ns = size(soln.sigma,1)
            new_soln = ThirdOrderSolutionStoch(soln.hbar,soln.hx,soln.hss,soln.hxx,zeros(nx),soln.hssx,soln.hxxx,soln.k,soln.gbar,soln.gx,soln.gss,soln.gxx,zeros(ny),soln.gssx,soln.gxxx,soln.sigma,zeros(ns,ns^2),soln.grc,soln.soln_type)
        end
    else
        error("The order must be first, second, or third.")
    end

    return new_soln

end

"""
Computes, from a projection solution, the values of a model's deriv{} terms at the state x and
their slopes there, c0 and c1 as in derivative_coefficients(), to initialize the perturbation
solution.  The derivatives are central differences of the solution's decision rules and state
transition.

Internal function; not exposed to users.
"""
function projection_derivative_coefficients(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1},x::Array{T,1}) where {R<:ProjectionSolution,S<:Integer,T<:Real}

    nx = length(x)
    nd = length(derivs_num)

    dr = decision_rule(soln)
    st = state_transition(soln)

    # The jumps followed by the next-period states, the order in which derivs_num numbers them

    function rules(z::AbstractArray{T,1}) where {T<:AbstractFloat}

        if typeof(soln) <: ProjectionSolutionStoch
            v = [dr(z); st(z,zeros(size(soln.k,2)))]
        else
            v = [dr(z); st(z)]
        end

        return v

    end

    h = 1e-4*max.(1.0,abs.(x)) # Step sizes for the differences

    c0 = zeros(T,nd)
    c1 = zeros(T,nd,nx)
    for k = 1:nd
        s  = derivs_den[k]
        es = zeros(T,nx)
        es[s] = h[s]
        c0[k] = (rules(x+es)[derivs_num[k]] - rules(x-es)[derivs_num[k]])/(2*h[s])
        for i = 1:nx
            ei = zeros(T,nx)
            ei[i] = h[i]
            c1[k,i] = (rules(x+es+ei)[derivs_num[k]] - rules(x+es-ei)[derivs_num[k]] - rules(x-es+ei)[derivs_num[k]] + rules(x-es-ei)[derivs_num[k]])/(4*h[s]*h[i])
        end
    end

    return c0, c1

end

"""
Computes a steady state of a model containing deriv{} terms together with the steady-state values
of those terms, c0 as in derivative_coefficients(), to initialize the perturbation solution when
no solution is supplied.  The static equations are solved for the variables and the deriv{} terms
jointly, by Gauss-Newton steps beginning from the initialization of the steady state,
`steady_state`, and from zero for the deriv{} terms.  There are more unknowns than equations, so
each step is the smallest that solves the linearized equations, and the solution found is one
close to the initialization.  Returns the steady state and c0.

Internal function; not exposed to users.
"""
function initial_derivative_values(model::Union{REModelPert,REModelAny},steady_state::Array{T,1},tol::T,maxiters::S) where {T<:Real,S<:Integer}

    nv = model.number_variables
    nd = length(model.derivs_approximated_num)

    if length(steady_state) != nv
        error("The steady state must have $nv elements.")
    end

    function static_residuals(z::Array{R,1}) where {R<:Real} # z holds the variables and the deriv{} terms

        f = model.static_function(z)

        return f

    end

    z = [steady_state; zeros(T,nd)]

    iters = 0
    len = Inf
    while len > tol && iters < maxiters

        f    = static_residuals(z)
        J    = ForwardDiff.jacobian(static_residuals,z)
        if all(isfinite,f) == false || all(isfinite,J) == false
            error("The static equations cannot be evaluated at $(z[1:nv]) while the steady state is computed.  Check the initialization of the steady state, whose elements are ordered as the variables are in the model: $(collect(keys(model.variables))).")
        end
        step = pinv(J)*f

        len = maximum(abs,step)
        z   = z - step

        iters += 1

    end

    new_steady_state = z[1:nv]
    c0               = z[nv+1:end]

    return new_steady_state, c0

end

"""
Solves a model containing deriv{} terms (generalized Euler equations) using perturbation.  Each
deriv{} term is replaced by a polynomial in the state, centred at the steady state, whose
coefficients are held fixed while the model is solved by the perturbation solvers.  The
coefficients are then updated from the derivatives of the solution and the process is repeated
until they converge.  On each pass the steady state is recomputed, with each deriv{} term set to
its value there.

The derivative of a solution of order n is a polynomial of degree n-1, one degree short of what
the solution of order n requires, so the model is solved one order higher than requested and the
solution is returned at the requested order.  The orders are solved in turn, beginning from
second, each starting from the coefficients obtained at the order before.

The scheme's steady state initializes the steady state, and c0, c1, c2, and c3 initialize the
coefficients of the deriv{} terms' polynomials (see derivative_coefficients()).  Convergence
requires every coefficient to change by less than tol; damping is the weight placed on the
previous coefficients when they are updated.

Internal function; not exposed to users.
"""
function solve_gee_perturbation(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme,c0::Array{T,1},c1::Array{T,2},c2::Array{T,2},c3::Array{T,2},tol::T,maxiters::S,damping::T) where {T<:Real,S<:Integer}

    nx = model.number_states
    nv = model.number_variables

    if scheme.order == "first"
        orders = ["second"]
    elseif scheme.order == "second"
        orders = ["second", "third"]
    elseif scheme.order == "third"
        orders = ["second", "third", "fourth"]
    else
        error("For models with deriv{} terms the highest order available is third, because the model is solved one order higher than requested.")
    end

    if damping < 0.0 || damping >= 1.0
        error("The damping parameter must be at least 0 and less than 1.")
    end

    if length(scheme.steady_state) != nv
        error("The steady state must have $nv elements.")
    end

    steady_state = copy(scheme.steady_state)

    soln = nothing
    for order in orders

        iters = 0
        len = Inf
        while len > tol && iters < maxiters

            # Recompute the steady state, with each deriv{} term set to its steady-state value

            nlsoln = compute_steady_state(gee_model(model,c0,c1,c2,c3,steady_state[1:nx]),steady_state,tol,maxiters)
            if converged(nlsoln) == false
                error("The steady state could not be computed.  Try a different initialization, or initialize the deriv{} terms from an existing solution with solve_model(model,soln,scheme).")
            end
            steady_state = nlsoln.zero

            # Solve the model with the deriv{} terms' polynomials held fixed, then update their coefficients

            soln = solve_model(gee_model(model,c0,c1,c2,c3,steady_state[1:nx]),PerturbationScheme(steady_state,scheme.cutoff,order))
            (new_c0,new_c1,new_c2,new_c3) = derivative_coefficients(soln,model.derivs_approximated_num,model.derivs_approximated_den)

            len = maximum(abs,[new_c0-c0; vec(new_c1-c1); vec(new_c2-c2); vec(new_c3-c3)])

            c0 = damping*c0 + (1-damping)*new_c0
            c1 = damping*c1 + (1-damping)*new_c1
            c2 = damping*c2 + (1-damping)*new_c2
            c3 = damping*c3 + (1-damping)*new_c3

            iters += 1

        end

        if len > tol
            println("Warning: The deriv{} terms did not converge in the $order-order solution; the largest change in a coefficient was $len.")
        end

    end

    soln = lower_order_solution(soln,scheme.order)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{ChebyshevSchemeDet,ChebyshevSchemeOBCDet})

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated  = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num
    derivs_approximated_den = model.derivs_approximated_den

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    state = Array{T,1}(undef,nx)
    init = Array{T,1}(undef,nv)

    N = prod(length.(grid))

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
        end

        for i = 1:N

            sub = ind2sub(i,Tuple(length.(grid)))
            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_chebyshev(state,weights,order,domain)
            if typeof(scheme) <: ChebyshevSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,order,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{ChebyshevSchemeDet,ChebyshevSchemeOBCDet},threads::S) where {S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated      = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    N = prod(length.(grid))

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                sub = ind2sub(i,Tuple(length.(grid)))
                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_chebyshev(state,weights,order,domain)
                if typeof(scheme) <: ChebyshevSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,order,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{ChebyshevSchemeStoch,ChebyshevSchemeOBCStoch})

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated      = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    (eps_nodes, eps_weights) = hermite(num_quad_nodes)
    integrals = compute_chebyshev_integrals(eps_nodes,eps_weights,order,k[1:ns,1:ns],domain)

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    state = Array{T,1}(undef,nx)
    init = Array{T,1}(undef,nv)

    N = prod(length.(grid))

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
              scaled_weights[i] .= scale_chebyshev_weights(weights[i],integrals,ns)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            sub = ind2sub(i,Tuple(length.(grid)))
            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_chebyshev(state,scaled_weights,order,domain)
            if typeof(scheme) <: ChebyshevSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,integrals,grid,order,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{ChebyshevSchemeStoch,ChebyshevSchemeOBCStoch},threads::S) where {S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated      = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    integrals = compute_chebyshev_integrals(eps_nodes,eps_weights,order,k[1:ns,1:ns],domain)

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    N = prod(length.(grid))

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
              scaled_weights[i] .= scale_chebyshev_weights(weights[i],integrals,ns)
            else
              scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end

                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_chebyshev(state,scaled_weights,order,domain)
                if typeof(scheme) <: ChebyshevSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end
    
                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,integrals,grid,order,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{ChebyshevSchemeDet,ChebyshevSchemeOBCDet}) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet}}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    node_generator = scheme.node_generator
    node_number = scheme.node_number
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    N = prod(length.(grid))
    state = Array{T,1}(undef,nx)

    for j = 1:N
        sub = ind2sub(j,Tuple(length.(grid)))

        for i = 1:nx
            state[i] = grid[i][sub[i]]
        end

        dr = ss_eqm.g(state)
        te = ss_eqm.h(state)

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
        end

        for i = 1:N

            sub = ind2sub(i,Tuple(length.(grid)))
            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_chebyshev(state,weights,order,domain)
            if typeof(scheme) <: ChebyshevSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,order,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{ChebyshevSchemeDet,ChebyshevSchemeOBCDet},threads::S) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet},S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    node_generator = scheme.node_generator
    node_number = scheme.node_number
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    N = prod(length.(grid))

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N
            sub = ind2sub(j,Tuple(length.(grid)))

            state = Array{T,1}(undef,nx)
            for i = 1:nx
                state[i] = grid[i][sub[i]]
            end

            dr = ss_eqm.g(state)
            te = ss_eqm.h(state)

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end

        end
    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                sub = ind2sub(i,Tuple(length.(grid)))
                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_chebyshev(state,weights,order,domain)
                if typeof(scheme) <: ChebyshevSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,order,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{ChebyshevSchemeStoch,ChebyshevSchemeOBCStoch}) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch}}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    (eps_nodes, eps_weights) = hermite(num_quad_nodes)
    integrals = compute_chebyshev_integrals(eps_nodes,eps_weights,order,k[1:ns,1:ns],domain)

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    N = prod(length.(grid))
    state = Array{T,1}(undef,nx)

    for j = 1:N
        sub = ind2sub(j,Tuple(length.(grid)))

        for i = 1:nx
            state[i] = grid[i][sub[i]]
        end

        dr = ss_eqm.g(state)
        te = ss_eqm.h(state,zeros(ns))

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
              scaled_weights[i] .= scale_chebyshev_weights(weights[i],integrals,ns)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            sub = ind2sub(i,Tuple(length.(grid)))
            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_chebyshev(state,scaled_weights,order,domain)
            if typeof(scheme) <: ChebyshevSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,integrals,grid,order,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{ChebyshevSchemeStoch,ChebyshevSchemeOBCStoch},threads::S) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch},S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    order = scheme.order
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: ChebyshevSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = node_generator(node_number[i],domain[:,i])
    end

    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    integrals = compute_chebyshev_integrals(eps_nodes,eps_weights,order,k[1:ns,1:ns],domain)

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    N = prod(length.(grid))

    for j = 1:N

        sub = ind2sub(j,Tuple(length.(grid)))

        state = Array{T,1}(undef,nx)
        for i = 1:nx
            state[i] = grid[i][sub[i]]
        end

        dr = ss_eqm.g(state)
        te = ss_eqm.h(state,zeros(ns))

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    if typeof(order) <: Integer
        ord = Tuple(fill(order,nx))
    else
        ord = Tuple(order)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,length(ord)}[zeros(ord.+1) for _ in 1:length(variables_approximated)]

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    if node_generator == chebyshev_nodes
        cheb_weights = chebyshev_weights
    elseif node_generator == chebyshev_extrema
        cheb_weights = chebyshev_weights_extrema
    elseif node_generator == chebyshev_extended
        cheb_weights = chebyshev_weights_extended
    end

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= cheb_weights(variables[variables_approximated[i]],grid,order,domain)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_chebyshev_weights(weights[i],integrals,ns)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end

                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_chebyshev(state,scaled_weights,order,domain)
                if typeof(scheme) <: ChebyshevSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = ChebyshevSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,integrals,grid,order,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{SmolyakSchemeDet,SmolyakSchemeOBCDet})

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights  = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_smolyak(grid[i,:],weights,multi_ind,domain)
            if typeof(scheme) <: SmolyakSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{SmolyakSchemeDet,SmolyakSchemeOBCDet},threads::S) where {S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights  = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim) # threaded through the interpolation matrix
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_smolyak(grid[i,:],weights,multi_ind,domain)
                if typeof(scheme) <: SmolyakSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{SmolyakSchemeStoch,SmolyakSchemeOBCStoch})

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Smolyak methods.")
        end
    end

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = smolyak_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_smolyak(grid[i,:],scaled_weights,multi_ind,domain)
            if typeof(scheme) <: SmolyakSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{SmolyakSchemeStoch,SmolyakSchemeOBCStoch},threads::S) where {S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Smolyak methods.")
        end
    end

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = smolyak_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_smolyak(grid[i,:],scaled_weights,multi_ind,domain)
                if typeof(scheme) <: SmolyakSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{SmolyakSchemeDet,SmolyakSchemeOBCDet}) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet}}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    for j = 1:N

        dr = ss_eqm.g(grid[j,:])
        te = ss_eqm.h(grid[j,:])

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights  = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_smolyak(grid[i,:],weights,multi_ind,domain)
            if typeof(scheme) <: SmolyakSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end
            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{SmolyakSchemeDet,SmolyakSchemeOBCDet},threads::S) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet},S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N

            dr = ss_eqm.g(grid[j,:])
            te = ss_eqm.h(grid[j,:])

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim) # threaded through the interpolation matrix
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_smolyak(grid[i,:],weights,multi_ind,domain)
                if typeof(scheme) <: SmolyakSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{SmolyakSchemeStoch,SmolyakSchemeOBCStoch}) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch}}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Smolyak methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = smolyak_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    for j = 1:N

        dr = ss_eqm.g(grid[j,:])
        te = ss_eqm.h(grid[j,:],zeros(ns))

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_smolyak(grid[i,:],scaled_weights,multi_ind,domain)
            if typeof(scheme) <: SmolyakSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{SmolyakSchemeStoch,SmolyakSchemeOBCStoch},threads::S) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch},S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: SmolyakSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Smolyak methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid,multi_ind = smolyak_grid(node_generator,nx,layer,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = smolyak_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N

            dr = ss_eqm.g(grid[j,:])
            te = ss_eqm.h(grid[j,:],zeros(ns))

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    smol_iim = smolyak_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= smolyak_weights(variables[variables_approximated[i]],smol_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_smolyak(grid[i,:],scaled_weights,multi_ind,domain)
                if typeof(scheme) <: SmolyakSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = SmolyakSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{PiecewiseLinearSchemeDet,PiecewiseLinearSchemeOBCDet})

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    state = Array{T,1}(undef,nx)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i = 1:N
            sub = ind2sub(i,Tuple(length.(grid)))

            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_piecewise(variables,grid,state)
            if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionDet([variables[ny+1:end]; variables[1:ny]],grid,domain,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{PiecewiseLinearSchemeDet,PiecewiseLinearSchemeOBCDet},threads::S) where {S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N
                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_piecewise(variables,grid,state)
                if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionDet([variables[ny+1:end]; variables[1:ny]],grid,domain,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{PiecewiseLinearSchemeStoch,PiecewiseLinearSchemeOBCStoch})

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via piecewise linear methods.")
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    expectation_matrices = compute_piecewise_linear_integrals(grid,k[1:ns,1:ns])
    integrals = ones(nx) # Leaves the interpolation weights in piecewise_linear_evaluate unchanged
    expected_variables = Array{Array{T,nx},1}(undef,nv)

    state = Array{T,1}(undef,nx)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for j = 1:nv
            expected_variables[j] = scale_piecewise_linear_values(variables[j],expectation_matrices,ns)
        end

        for i = 1:N
            sub = ind2sub(i,Tuple(length.(grid)))

            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_piecewise(variables,expected_variables,grid,state,integrals)
            if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionStoch([variables[ny+1:end]; variables[1:ny]],grid,domain,k,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{PiecewiseLinearSchemeStoch,PiecewiseLinearSchemeOBCStoch},threads::S) where {S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via piecewise linear methods.")
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    expectation_matrices = compute_piecewise_linear_integrals(grid,k[1:ns,1:ns])
    integrals = ones(nx) # Leaves the interpolation weights in piecewise_linear_evaluate unchanged
    expected_variables = Array{Array{T,nx},1}(undef,nv)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],Tuple(length.(grid)))
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],Tuple(length.(grid)))
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for j = 1:nv
            expected_variables[j] = scale_piecewise_linear_values(variables[j],expectation_matrices,ns)
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N
                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_piecewise(variables,expected_variables,grid,state,integrals)
                if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end
                
                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionStoch([variables[ny+1:end]; variables[1:ny]],grid,domain,k,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{PiecewiseLinearSchemeDet,PiecewiseLinearSchemeOBCDet}) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet}}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    state = Array{T,1}(undef,nx)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    for j = 1:N
        sub = ind2sub(j,Tuple(length.(grid)))

        for i = 1:nx
            state[i] = grid[i][sub[i]]
        end

        dr = ss_eqm.g(state)
        te = ss_eqm.h(state)

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i = 1:N
            sub = ind2sub(i,Tuple(length.(grid)))

            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_piecewise(variables,grid,state)
            if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionDet([variables[ny+1:end]; variables[1:ny]],grid,domain,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{PiecewiseLinearSchemeDet,PiecewiseLinearSchemeOBCDet},threads::S) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet},S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N
            sub = ind2sub(j,Tuple(length.(grid)))

            state = Array{T,1}(undef,nx)
            for i = 1:nx
                state[i] = grid[i][sub[i]]
            end

            dr = ss_eqm.g(state)
            te = ss_eqm.h(state)

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N
                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_piecewise(variables,grid,state)
                if typeof(scheme) <: PiecewiseLinearSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end
    
                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionDet([variables[ny+1:end]; variables[1:ny]],grid,domain,iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{PiecewiseLinearSchemeStoch,PiecewiseLinearSchemeOBCStoch}) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch}}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via piecewise linear methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    expectation_matrices = compute_piecewise_linear_integrals(grid,k[1:ns,1:ns])
    integrals = ones(nx) # Leaves the interpolation weights in piecewise_linear_evaluate unchanged
    expected_variables = Array{Array{T,nx},1}(undef,nv)

    state = Array{T,1}(undef,nx)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    for j = 1:N
        sub = ind2sub(j,Tuple(length.(grid)))

        for i = 1:nx
            state[i] = grid[i][sub[i]]
        end

        dr = ss_eqm.g(state)
        te = ss_eqm.h(state,zeros(ns))

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    init = Array{T,1}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for j = 1:nv
            expected_variables[j] = scale_piecewise_linear_values(variables[j],expectation_matrices,ns)
        end

        for i = 1:N
            sub = ind2sub(i,Tuple(length.(grid)))

            for j = 1:nx
                state[j] = grid[j][sub[j]]
            end
            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_piecewise(variables,expected_variables,grid,state,integrals)
            if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end
        
            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionStoch([variables[ny+1:end]; variables[1:ny]],grid,domain,k[1:ns,:],iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{PiecewiseLinearSchemeStoch,PiecewiseLinearSchemeOBCStoch},threads::S) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch},S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    initial_guess = scheme.initial_guess
    node_number = scheme.node_number
    num_quad_nodes = scheme.num_quad_nodes
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    if length(node_number) != nx
        error("The number of nodes is needed for each state and only each state variable.")
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via piecewise linear methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid = Array{Array{T,1},1}(undef,nx)
    for i = 1:nx
        grid[i] = piecewise_linear_nodes(node_number[i],domain[:,i])
    end

    expectation_matrices = compute_piecewise_linear_integrals(grid,k[1:ns,1:ns])
    integrals = ones(nx) # Leaves the interpolation weights in piecewise_linear_evaluate unchanged
    expected_variables = Array{Array{T,nx},1}(undef,nv)

    N = prod(length.(grid))

    variables = Array{Array{T,nx},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(Tuple(length.(grid)))
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N
            sub = ind2sub(j,Tuple(length.(grid)))

            state = Array{T,1}(undef,nx)
            for i = 1:nx
                state[i] = grid[i][sub[i]]
            end

            dr = ss_eqm.g(state)
            te = ss_eqm.h(state,zeros(ns))

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end
    end

    new_variables = [zeros(Tuple(length.(grid))) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for j = 1:nv
            expected_variables[j] = scale_piecewise_linear_values(variables[j],expectation_matrices,ns)
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N
                sub = ind2sub(i,Tuple(length.(grid)))

                state = Array{T,1}(undef,nx)
                for j = 1:nx
                    state[j] = grid[j][sub[j]]
                end
                init = Array{T,1}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_piecewise(variables,expected_variables,grid,state,integrals)
                if typeof(scheme) <: PiecewiseLinearSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end
    
                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = PiecewiseLinearSolutionStoch([variables[ny+1:end]; variables[1:ny]],grid,domain,k[1:ns,:],iters)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{HyperbolicCrossSchemeDet,HyperbolicCrossSchemeOBCDet})

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_hcross(grid[i,:],weights,multi_ind,domain)
            if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{HyperbolicCrossSchemeDet,HyperbolicCrossSchemeOBCDet},threads::S) where {S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim) # threaded through the interpolation matrix
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_hcross(grid[i,:],weights,multi_ind,domain)
                if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{HyperbolicCrossSchemeStoch,HyperbolicCrossSchemeOBCStoch})

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Hyperbolic cross methods.")
        end
    end

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = hcross_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_hcross(grid[i,:],scaled_weights,multi_ind,domain)
            if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},scheme::Union{HyperbolicCrossSchemeStoch,HyperbolicCrossSchemeOBCStoch},threads::S) where {S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    T = typeof(scheme.ftol)

    RHO, k = compute_shock_processes(model,initial_guess)
    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Hyperbolic cross methods.")
        end
    end

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = hcross_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:ny
        variables[i] = fill(initial_guess[nx+i],N)
    end
    for i = 1:nx
        variables[ny+i] = fill(initial_guess[i],N)
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_hcross(grid[i,:],scaled_weights,multi_ind,domain)
                if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{HyperbolicCrossSchemeDet,HyperbolicCrossSchemeOBCDet}) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet}}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    for j = 1:N

        dr = ss_eqm.g(grid[j,:])
        te = ss_eqm.h(grid[j,:])

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_hcross(grid[i,:],weights,multi_ind,domain)
            if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{HyperbolicCrossSchemeDet,HyperbolicCrossSchemeOBCDet},threads::S) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet},S<:Integer}

    nx = model.number_states
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    T = typeof(scheme.ftol)

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N

            dr = ss_eqm.g(grid[j,:])
            te = ss_eqm.h(grid[j,:])

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim) # threaded through the interpolation matrix
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_hcross(grid[i,:],weights,multi_ind,domain)
                if typeof(scheme) <: HyperbolicCrossSchemeOBCDet
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionDet([variables[ny+1:end]; variables[1:ny]],weights,grid,multi_ind,layer,domain,iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{HyperbolicCrossSchemeStoch,HyperbolicCrossSchemeOBCStoch}) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch}}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Hyperbolic cross methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = hcross_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    for j = 1:N

        dr = ss_eqm.g(grid[j,:])
        te = ss_eqm.h(grid[j,:],zeros(ns))

        for i = 1:ny
            variables[i][j] = min(max(dr[i],lb[i]),ub[i])
        end
        for i = 1:nx
            variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
        end

    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    init = Array{T}(undef,nv)

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        for i = 1:N

            for j = 1:nv
                init[j] = variables[j][i]
            end

            projection_equations = model.closure_function_hcross(grid[i,:],scaled_weights,multi_ind,domain)
            if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
                nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
            else
                nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
            end

            for j = 1:nv
                new_variables[j][i] = nlsoln.zero[j]
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

function solve_nonlinear(model::Union{REModelProj,REModelAny},soln::R,scheme::Union{HyperbolicCrossSchemeStoch,HyperbolicCrossSchemeOBCStoch},threads::S) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch},S<:Integer}

    nx = model.number_states
    ns = model.number_shocks
    ny = model.number_jumps
    nv = nx + ny

    jumps_approximated = model.jumps_approximated
    derivs_approximated_num = model.derivs_approximated_num

    initial_guess = scheme.initial_guess
    node_generator = scheme.node_generator
    num_quad_nodes = scheme.num_quad_nodes
    layer = scheme.layer
    n = scheme.n
    domain = scheme.domain

    ub = [Inf for _ in 1:nv]
    lb = [-Inf for _ in 1:nv]
    if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
        ub[1:ny]    .= scheme.ub[nx+1:nv]
        ub[ny+1:nv] .= scheme.ub[1:nx]
        lb[1:ny]    .= scheme.lb[nx+1:nv]
        lb[ny+1:nv] .= scheme.lb[1:nx]
    end

    ss_eqm = state_space_eqm(soln)

    k = soln.k[1:ns,:]

    if typeof(soln) <: PerturbationSolution
        RHO = soln.hx[1:ns,1:ns]
    elseif typeof(soln) <: ProjectionSolution
        RHO, k = compute_shock_processes(model,initial_guess)
    end

    if !isdiag(abs.(RHO) .> sqrt(eps()))
        error("This solver requires the shocks to be AR(1) processes.")
    end
    for i = 1:ns
        if sum(isless.(abs.(k[i,:]),sqrt(eps()))) != ns - 1 # Make sure there is only one shock per equation
            error("Models with correlated shocks cannot yet be solved via Hyperbolic cross methods.")
        end
    end

    T = typeof(scheme.ftol)

    if domain == []
        if typeof(soln) <: ProjectionSolution
            domain = soln.domain
        elseif typeof(soln) <: PerturbationSolutionStoch
            soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
            state_vars,jump_vars = compute_variances(soln_fo)
            domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
        end
    end

    grid,multi_ind = hyperbolic_cross_grid(node_generator,nx,layer,n,domain)
    (eps_nodes,eps_weights) = hermite(num_quad_nodes)
    weight_scale_factor = hcross_weight_scale_factors(eps_nodes,eps_weights,multi_ind,domain,k[1:ns,1:ns])

    N = size(grid,1)

    variables = Array{Array{T,1},1}(undef,nv)
    for i = 1:nv
        variables[i] = zeros(N)
    end

    @sync Threads.@threads for t = 1:threads
        for j = t:threads:N

            dr = ss_eqm.g(grid[j,:])
            te = ss_eqm.h(grid[j,:],zeros(ns))

            for i = 1:ny
                variables[i][j] = min(max(dr[i],lb[i]),ub[i])
            end
            for i = 1:nx
                variables[ny+i][j] = min(max(te[i],lb[ny+i]),ub[ny+i])
            end
    
        end
    end

    variables_approximated = [jumps_approximated;derivs_approximated_num]

    weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    scaled_weights = Array{Float64,1}[zeros(N) for _ in 1:length(variables_approximated)]
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix_threaded(grid,multi_ind,domain)

    new_variables = [zeros(N) for _ in 1:nv]

    iters = 0
    len = Inf
    while len > scheme.xtol && iters <= scheme.maxiters

        for i in eachindex(variables_approximated)
            weights[i] .= hyperbolic_cross_weights(variables[variables_approximated[i]],hcross_iim)
            if i <= length(jumps_approximated) # approximating a jump's expectation; derivatives are of current-period decision rules, so are not scaled
                scaled_weights[i] .= scale_sparse_weights(weights[i],weight_scale_factor)
            else
                scaled_weights[i] .= weights[i]
            end
        end

        @sync Threads.@threads for t = 1:threads
            for i = t:threads:N

                init = Array{T}(undef,nv)
                for j = 1:nv
                    init[j] = variables[j][i]
                end

                projection_equations = model.closure_function_hcross(grid[i,:],scaled_weights,multi_ind,domain)
                if typeof(scheme) <: HyperbolicCrossSchemeOBCStoch
                    nlsoln = nlboxsolve(projection_equations,init,lb,ub,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,method = scheme.method)
                else
                    nlsoln = nlsolve(projection_equations,init,xtol = scheme.xtol,ftol = scheme.ftol,iterations = scheme.maxiters,inplace = :true,method = scheme.method)
                end

                for j = 1:nv
                    new_variables[j][i] = nlsoln.zero[j]
                end
            end
        end

        len = zero(T)
        for j = 1:nv
            len = mylen(len,new_variables[j],variables[j])
        end

        for j = 1:nv
            variables[j] .= new_variables[j]
        end

        iters += 1

    end

    soln = HyperbolicCrossSolutionStoch([variables[ny+1:end]; variables[1:ny]],weights,weight_scale_factor,grid,multi_ind,layer,domain,k[1:ns,:],iters,scheme.node_generator)

    return soln

end

"""
Solves a model using the given solution scheme and employing any provided initial solution.

A model containing deriv{} terms (generalized Euler equations) is solved with a perturbation
scheme by iterating on polynomial approximations of those terms, with tol, maxiters, and damping
(by default 1e-8, 1000, and 0.5) controlling the iterations; first, second, and third order
solutions are available.  The scheme's steady state then initializes the steady state.  The
deriv{} terms begin, when a solution is supplied, at that solution's derivatives: those of a
perturbation solution exactly, and the values and slopes of a projection solution by central
differences.  Otherwise they begin with zero slopes and with steady-state values computed from the
static equations, jointly with a steady state close to the scheme's steady state.  If this fails
(if the model has no stable solution when the deriv{} terms' slopes are zero, say), supply a
solution, such as a projection solution.

Signature
=========
```
soln = solve_model(model,scheme)
soln = solve_model(model,scheme,tol,maxiters)
soln = solve_model(model,scheme,tol,maxiters,damping)
soln = solve_model(model,initial_soln,scheme)
soln = solve_model(model,initial_soln,scheme,tol,maxiters)
soln = solve_model(model,initial_soln,scheme,tol,maxiters,damping)
```
"""
function solve_model(model::Union{REModelLinear,REModelPert,REModelAny},scheme::PerturbationScheme)

    if hasproperty(model,:derivs_approximated_num) && isempty(model.derivs_approximated_num) == false
        soln = solve_model(model,scheme,1e-8,1000,0.5)
        return soln
    end

    if scheme.order != "first" && model.number_shocks != 0 && hasproperty(model,:each_eqn_function)
        check_shock_loadings(model,scheme.steady_state)
    end

    if scheme.order == "first" && (typeof(model) <: Union{REModelLinear,REModelPert,REModelAny})
        soln = solve_first_order(model, scheme)
        return soln
    elseif scheme.order == "second" && (typeof(model) <: Union{REModelPert,REModelAny})
        soln = solve_second_order(model, scheme)
        return soln
    elseif scheme.order == "third" && (typeof(model) <: Union{REModelPert,REModelAny})
        soln = solve_third_order(model, scheme)
        return soln
    elseif scheme.order == "fourth" && (typeof(model) <: Union{REModelPert,REModelAny})
        soln = solve_fourth_order(model, scheme)
        return soln
    else
        error("The chosen order has not been implemented or the solution scheme conflicts with the solvers specified in the model file.")
    end

end

function solve_model(model::Union{REModelPert,REModelAny},scheme::PerturbationScheme,tol::T,maxiters::S,damping::T = 0.5) where {T<:Real,S<:Integer}

    if isempty(model.derivs_approximated_num)
        error("tol, maxiters, and damping apply only to models with deriv{} terms (generalized Euler equations).")
    end

    nx = model.number_states
    nd = length(model.derivs_approximated_num)

    # The deriv{} terms begin with zero slopes and with steady-state values computed, together with
    # the steady state that they initialize, from the initialization of the steady state

    (steady_state,c0) = initial_derivative_values(model,scheme.steady_state,tol,maxiters)
    c1 = zeros(T,nd,nx)
    c2 = zeros(T,nd,nx^2)
    c3 = zeros(T,nd,nx^3)

    new_scheme = PerturbationScheme(steady_state,scheme.cutoff,scheme.order)

    soln = solve_gee_perturbation(model,new_scheme,c0,c1,c2,c3,tol,maxiters,damping)

    return soln

end

function solve_model(model::Union{REModelPert,REModelAny},soln::ModelSolution,scheme::PerturbationScheme,tol::T = 1e-8,maxiters::S = 1000,damping::T = 0.5) where {T<:Real,S<:Integer}

    if isempty(model.derivs_approximated_num)
        error("An existing solution initializes a perturbation solution only for models with deriv{} terms (generalized Euler equations).")
    end

    nx = model.number_states
    nv = model.number_variables
    nd = length(model.derivs_approximated_num)

    if length(scheme.steady_state) != nv
        error("The steady state must have $nv elements.")
    end

    # The deriv{} terms begin at the supplied solution's derivatives

    if typeof(soln) <: PerturbationSolution
        if length(soln.hbar) != nx
            error("The solution supplied has $(length(soln.hbar)) states, but the model has $nx.")
        end
        (c0,c1,c2,c3) = derivative_coefficients(soln,model.derivs_approximated_num,model.derivs_approximated_den)
    else
        (c0,c1) = projection_derivative_coefficients(soln,model.derivs_approximated_num,model.derivs_approximated_den,scheme.steady_state[1:nx])
        c2 = zeros(T,nd,nx^2)
        c3 = zeros(T,nd,nx^3)
    end

    new_soln = solve_gee_perturbation(model,scheme,c0,c1,c2,c3,tol,maxiters,damping)

    return new_soln

end

function solve_model(model::Union{REModelProj,REModelAny},scheme::P) where {P<:ProjectionScheme}

    if model.number_shocks != 0 && typeof(scheme) <: Union{ProjectionSchemeDet,ProjectionSchemeOBCDet}
        error("Stochastic model, but deterministic SolutionScheme.")
    elseif model.number_shocks == 0 && typeof(scheme) <: Union{ProjectionSchemeStoch,ProjectionSchemeOBCStoch}
        error("Deterministic model, but stochastic SolutionScheme.")
    end

    if model.number_shocks != 0
        check_shock_processes(model,scheme.initial_guess)
    end

    soln = solve_nonlinear(model,scheme)

    return soln

end

function solve_model(model::Union{REModelProj,REModelAny},scheme::P,threads::S) where {P<:ProjectionScheme,S<:Integer}

    if model.number_shocks != 0 && typeof(scheme) <: Union{ProjectionSchemeDet,ProjectionSchemeOBCDet}
        error("Stochastic model, but deterministic SolutionScheme.")
    elseif model.number_shocks == 0 && typeof(scheme) <: Union{ProjectionSchemeStoch,ProjectionSchemeOBCStoch}
        error("Deterministic model, but stochastic SolutionScheme.")
    end

    if model.number_shocks != 0
        check_shock_processes(model,scheme.initial_guess)
    end

    if threads < 0
        error("Number of threads cannot be negative.")
    elseif threads == 0
        soln = solve_nonlinear(model,scheme)
        return soln
    else
        soln = solve_nonlinear(model,scheme,threads)
        return soln
    end

end

function solve_model(model::Union{REModelProj,REModelAny},soln::ModelSolution,scheme::P) where {P<:ProjectionScheme}

    if model.number_shocks != 0 && typeof(scheme) <: Union{ProjectionSchemeDet,ProjectionSchemeOBCDet}
        error("Stochastic model, but deterministic SolutionScheme.")
    elseif model.number_shocks == 0 && typeof(scheme) <: Union{ProjectionSchemeStoch,ProjectionSchemeOBCStoch}
        error("Deterministic model, but stochastic SolutionScheme.")
    end

    if model.number_shocks != 0
        check_shock_processes(model,scheme.initial_guess)
    end

    soln = solve_nonlinear(model,soln,scheme)

    return soln

end

function solve_model(model::Union{REModelProj,REModelAny},soln::ModelSolution,scheme::P,threads::S) where {P<:ProjectionScheme,S<:Integer}

    if model.number_shocks != 0 && typeof(scheme) <: Union{ProjectionSchemeDet,ProjectionSchemeOBCDet}
        error("Stochastic model, but deterministic SolutionScheme.")
    elseif model.number_shocks == 0 && typeof(scheme) <: Union{ProjectionSchemeStoch,ProjectionSchemeOBCStoch}
        error("Deterministic model, but stochastic SolutionScheme.")
    end

    if model.number_shocks != 0
        check_shock_processes(model,scheme.initial_guess)
    end

    if threads < 0
        error("Number of threads cannot be negative.")
    elseif threads == 0
        soln = solve_nonlinear(model,soln,scheme)
        return soln
    else
        soln = solve_nonlinear(model,soln,scheme,threads)
        return soln
    end

end
