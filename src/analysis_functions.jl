##################### Analysis functions #########################

function decision_rule(soln::R) where {R<:Union{FirstOrderSolutionDet,FirstOrderSolutionStoch}}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end

        y = soln.gbar + soln.gx*(state - soln.hbar)

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:SecondOrderSolutionDet}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.gxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:SecondOrderSolutionStoch}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*soln.gss[i] + (1/2)*(soln.gxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:ThirdOrderSolutionDet}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.gxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1] + (1/6)*(soln.gxxx[i:i,:]*kron(kron((state - soln.hbar),(state - soln.hbar)),(state - soln.hbar)))[1]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:ThirdOrderSolutionStoch}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*soln.gss[i] + (1/2)*(soln.gxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1] + (1/6)*soln.gsss[i] + (3/6)*(soln.gssx[i:i,:]*(state-soln.hbar))[1] + (1/6)*(soln.gxxx[i:i,:]*kron(kron((state - soln.hbar),(state - soln.hbar)),(state - soln.hbar)))[1]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:FourthOrderSolutionDet}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.gxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (1/6)*(soln.gxxx[i:i,:]*kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)))[1] + (1/24)*(soln.gxxxx[i:i,:]*kron(kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)),(state-soln.hbar)))[1]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:FourthOrderSolutionStoch}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)
        ny = length(soln.gbar)

        y = zeros(ny)

        for i = 1:ny
            y[i] = soln.gbar[i] + (soln.gx[i:i,:]*(state-soln.hbar))[1] + (1/2)*soln.gss[i] + (1/2)*(soln.gxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (3/6)*(soln.gssx[i:i,:]*(state-soln.hbar))[1] + (1/6)*(soln.gxxx[i:i,:]*kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)))[1] + (6/24)*(soln.gssxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (1/24)*(soln.gxxxx[i:i,:]*kron(kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)),(state-soln.hbar)))[1] + (1/24)*soln.gssss[i]
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:Union{ChebyshevSolutionDet,ChebyshevSolutionStoch}}

    nx = length(soln.nodes)
    nv = length(soln.variables)
    ny = nv - nx

    T = eltype(soln.variables[1])

    w = Array{Array{T,nx},1}(undef,ny)
    if soln.node_generator == chebyshev_nodes
        for i = 1:ny
            w[i] = chebyshev_weights(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:ny
            w[i] = chebyshev_weights_extrema(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:ny
            w[i] = chebyshev_weights_extended(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    end

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        y = zeros(ny)

        for i = 1:ny
            y[i] = chebyshev_evaluate(w[i],state,soln.order,soln.domain)
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:Union{SmolyakSolutionDet,SmolyakSolutionStoch}}

    nx = size(soln.grid,2)
    nv = length(soln.variables)
    ny = nv - nx

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,ny)
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:ny
        weights[i] = smolyak_weights(soln.variables[nx+i],smol_iim)
    end

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        y    = zeros(ny)
        poly = smolyak_polynomial(state,soln.multi_index,soln.domain)
        for i = 1:ny
            y[i] = smolyak_evaluate(weights[i],poly)
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:Union{HyperbolicCrossSolutionDet,HyperbolicCrossSolutionStoch}}

    nx = size(soln.grid,2)
    nv = length(soln.variables)
    ny = nv - nx

    T = eltype(soln.variables[1])

    weights    = Array{Array{T,1},1}(undef,ny)
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)
    for i = 1:ny
        weights[i] = hyperbolic_cross_weights(soln.variables[nx+i],hcross_iim)
    end

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        y    = zeros(ny)
        poly = hyperbolic_cross_polynomial(state,soln.multi_index,soln.domain)

        for i = 1:ny
            y[i] = hyperbolic_cross_evaluate(weights[i],poly)
        end

        return y

    end

    return create_decision_rule

end

function decision_rule(soln::R) where {R<:Union{PiecewiseLinearSolutionDet,PiecewiseLinearSolutionStoch}}

    function create_decision_rule(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.nodes)
            error("State vector has incorrect size.")
        end
        nx = length(soln.nodes)
        nv = length(soln.variables)
        ny = nv - nx

        y = zeros(ny)

        for i = 1:ny
            y[i] = piecewise_linear_evaluate(soln.variables[nx+i],soln.nodes,state)
        end

        return y

    end

    return create_decision_rule

end

function state_transition(soln::R) where {R<:FirstOrderSolutionDet}

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end

        x_update = soln.hbar + soln.hx*(state - soln.hbar)

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:FirstOrderSolutionStoch}

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end

        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end

        x_update = soln.hbar + soln.hx*(state - soln.hbar) + soln.k*shocks

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:SecondOrderSolutionDet}

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.hxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:SecondOrderSolutionStoch}

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (soln.k[i:i,:]*shocks)[1] + (1/2)*soln.hss[i] + (1/2)*(soln.hxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:ThirdOrderSolutionDet}

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.hxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1] + (1/6)*(soln.hxxx[i:i,:]*kron(kron((state - soln.hbar),(state - soln.hbar)),(state - soln.hbar)))[1]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:ThirdOrderSolutionStoch}

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (soln.k[i:i,:]*shocks)[1] + (1/2)*soln.hss[i] + (1/2)*(soln.hxx[i:i,:]*kron((state - soln.hbar),(state - soln.hbar)))[1] + (1/6)*soln.hsss[i] + (3/6)*(soln.hssx[i:i,:]*(state-soln.hbar))[1] + (1/6)*(soln.hxxx[i:i,:]*kron(kron((state - soln.hbar),(state - soln.hbar)),(state - soln.hbar)))[1]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:FourthOrderSolutionDet}

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (1/2)*(soln.hxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (1/6)*(soln.hxxx[i:i,:]*kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)))[1] + (1/24)*(soln.hxxxx[i:i,:]*kron(kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)),(state-soln.hbar)))[1]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:FourthOrderSolutionStoch}

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != length(soln.hbar)
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end
        nx = length(soln.hbar)

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = soln.hbar[i] + (soln.hx[i:i,:]*(state-soln.hbar))[1] + (soln.k[i:i,:]*shocks)[1] + (1/2)*soln.hss[i] + (1/2)*(soln.hxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (3/6)*(soln.hssx[i:i,:]*(state-soln.hbar))[1] + (1/6)*(soln.hxxx[i:i,:]*kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)))[1] + (6/24)*(soln.hssxx[i:i,:]*kron((state-soln.hbar),(state-soln.hbar)))[1] + (1/24)*(soln.hxxxx[i:i,:]*kron(kron(kron((state-soln.hbar),(state-soln.hbar)),(state-soln.hbar)),(state-soln.hbar)))[1] + (1/24)*soln.hssss[i]
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:ChebyshevSolutionDet}

    nx = length(soln.nodes)

    T = eltype(soln.variables[1])

    w = Array{Array{T,nx},1}(undef,nx)
    if soln.node_generator == chebyshev_nodes
        for i = 1:nx
            w[i] = chebyshev_weights(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:nx
            w[i] = chebyshev_weights_extrema(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:nx
            w[i] = chebyshev_weights_extended(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    end

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = chebyshev_evaluate(w[i],state,soln.order,soln.domain)
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:ChebyshevSolutionStoch}

    nx = length(soln.nodes)
    ns = size(soln.k,2)

    T = eltype(soln.variables[1])

    w = Array{Array{T,nx},1}(undef,nx)
    if soln.node_generator == chebyshev_nodes
        for i = 1:nx
            w[i] = chebyshev_weights(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:nx
            w[i] = chebyshev_weights_extrema(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:nx
            w[i] = chebyshev_weights_extended(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    end

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = chebyshev_evaluate(w[i],state,soln.order,soln.domain)
        end
        x_update[1:ns] .+= soln.k*shocks

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:SmolyakSolutionDet}

    nx = size(soln.grid,2)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,nx)
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nx
        weights[i] = smolyak_weights(soln.variables[i],smol_iim)
    end

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        x_update = zeros(nx)
        poly     = smolyak_polynomial(state,soln.multi_index,soln.domain)

        for i = 1:nx
            x_update[i] = smolyak_evaluate(weights[i],poly)
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:SmolyakSolutionStoch}

    nx = size(soln.grid,2)
    ns = size(soln.k,2)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,nx)
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nx
        weights[i] = smolyak_weights(soln.variables[i],smol_iim)
    end

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end

        x_update = zeros(nx)
        poly     = smolyak_polynomial(state,soln.multi_index,soln.domain)

        for i = 1:nx
            x_update[i] = smolyak_evaluate(weights[i],poly)
        end
        x_update[1:ns] .+= soln.k*shocks

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:HyperbolicCrossSolutionDet}

    nx = size(soln.grid,2)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,nx)
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nx
        weights[i] = hyperbolic_cross_weights(soln.variables[i],hcross_iim)
    end

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        x_update = zeros(nx)
        poly = hyperbolic_cross_polynomial(state,soln.multi_index,soln.domain)

        for i = 1:nx
            x_update[i] = hyperbolic_cross_evaluate(weights[i],poly)
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:HyperbolicCrossSolutionStoch}

    nx = size(soln.grid,2)
    ns = size(soln.k,2)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,nx)
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nx
        weights[i] = hyperbolic_cross_weights(soln.variables[i],hcross_iim)
    end

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end

        x_update = zeros(nx)
        poly = hyperbolic_cross_polynomial(state,soln.multi_index,soln.domain)

        for i = 1:nx
            x_update[i] = hyperbolic_cross_evaluate(weights[i],poly)
        end
        x_update[1:ns] .+= soln.k*shocks

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:PiecewiseLinearSolutionDet}

    nx = length(soln.nodes)

    function create_state_transition(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = piecewise_linear_evaluate(soln.variables[i],soln.nodes,state)
        end

        return x_update

    end

    return create_state_transition

end

function state_transition(soln::R) where {R<:PiecewiseLinearSolutionStoch}

    nx = length(soln.nodes)
    ns = size(soln.k,2)

    function create_state_transition(state::AbstractArray{T,1},shocks::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end
        if length(shocks) != size(soln.k,2)
            error("Shocks vector has incorrect size.")
        end

        x_update = zeros(nx)

        for i = 1:nx
            x_update[i] = piecewise_linear_evaluate(soln.variables[i],soln.nodes,state)
        end
        x_update[1:ns] .+= soln.k*shocks

        return x_update

    end

    return create_state_transition

end

function expected_jumps(soln::R) where {R<:Union{PerturbationSolutionDet,ProjectionSolutionDet}}

    dec_rules = decision_rule(soln)
    state_trans = state_transition(soln)

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        y = dec_rules(state_trans(state))

        return y

    end

    return create_expected_jumps

end

function expected_jumps(soln::R) where {R<:PerturbationSolutionStoch}

    # E_t[y(t+1)] = E[g(h(x(t)) + k*v(t+1))].  The decision rule, g, is a polynomial in the state, so the
    # expectation is computed exactly from the moments of the innovations rather than by evaluating g at
    # the conditional mean of next period's state (which is exact only at first order).

    state_trans = state_transition(soln)

    nx = length(soln.hbar)
    ns = size(soln.k,2)

    omega = soln.k*soln.sigma*soln.k' # Variance of the state innovations

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        m = state_trans(state,zeros(ns)) - soln.hbar # Conditional mean of next period's state (deviation from hbar)

        y = soln.gbar + soln.gx*m
        if typeof(soln) <: FirstOrderSolutionStoch
            return y
        end

        e2 = kron(m,m) + vec(omega) # E[kron(x',x')]
        y += (1/2)*soln.gss + (1/2)*soln.gxx*e2
        if typeof(soln) <: SecondOrderSolutionStoch
            return y
        end

        # E[kron(x',x',x')] for symmetric innovations

        e3_cross = zeros(nx^3)
        for i = 1:nx
            for j = 1:nx
                for l = 1:nx
                    e3_cross[1 + (i-1)*nx^2 + (j-1)*nx + (l-1)] = omega[i,l]*m[j]
                end
            end
        end

        e3 = kron(kron(m,m),m) + kron(m,vec(omega)) + kron(vec(omega),m) + e3_cross
        y += (3/6)*soln.gssx*m
        if typeof(soln) <: ThirdOrderSolutionStoch
            if any(soln.skewness .!= 0.0)
                e3 += kron(kron(soln.k,soln.k),soln.k)*vec(soln.skewness)
            end
            y += (1/6)*soln.gsss + (1/6)*soln.gxxx*e3
            return y
        end

        # Fourth order (Gaussian innovations): E[kron(x',x',x',x')]

        e4 = zeros(nx^4)
        for a = 1:nx
            for b = 1:nx
                for c = 1:nx
                    for d = 1:nx
                        e4[1 + (a-1)*nx^3 + (b-1)*nx^2 + (c-1)*nx + (d-1)] = (m[a]*m[b]*m[c]*m[d] + m[a]*m[b]*omega[c,d] + m[a]*m[c]*omega[b,d] + m[a]*m[d]*omega[b,c] + m[b]*m[c]*omega[a,d]
                                                                           + m[b]*m[d]*omega[a,c] + m[c]*m[d]*omega[a,b] + omega[a,b]*omega[c,d] + omega[a,c]*omega[b,d] + omega[a,d]*omega[b,c])
                    end
                end
            end
        end

        y += (1/6)*soln.gxxx*e3 + (6/24)*soln.gssxx*e2 + (1/24)*soln.gxxxx*e4 + (1/24)*soln.gssss

        return y

    end

    return create_expected_jumps

end

function expected_jumps(soln::R) where {R<:ChebyshevSolutionStoch}

    nx = length(soln.nodes)
    nv = length(soln.variables)
    ny = nv - nx
    ns = size(soln.k,2)

    state_trans = state_transition(soln)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,nx},1}(undef,ny)
    scaled_weights = Array{Array{T,nx},1}(undef,ny)
    if soln.node_generator == chebyshev_nodes
        for i = 1:ny
            weights[i] = chebyshev_weights(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:ny
            weights[i] = chebyshev_weights_extrema(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:ny
            weights[i] = chebyshev_weights_extended(soln.variables[nx+i],soln.nodes,soln.order,soln.domain)
        end
    end

    for i = 1:ny
        scaled_weights[i] = scale_chebyshev_weights(weights[i],soln.integrals,ns)
    end

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        y = zeros(ny)

        for i = 1:ny

            y[i] = chebyshev_evaluate(scaled_weights[i],state_trans(state,zeros(ns)),soln.order,soln.domain)

        end

        return y

    end

    return create_expected_jumps

end

function expected_jumps(soln::R) where {R<:SmolyakSolutionStoch}

    nx = size(soln.grid,2)
    nv = length(soln.variables)
    ny = nv - nx
    ns = size(soln.k,2)

    state_trans = state_transition(soln)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,ny)
    for i = 1:ny
        weights[i] = scale_sparse_weights(smolyak_weights(soln.variables[nx+i],soln.grid,soln.multi_index,soln.domain),soln.scale_factor)
    end

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        y = zeros(ny)

        for i = 1:ny

            y[i] = smolyak_evaluate(weights[i],state_trans(state,zeros(ns)),soln.multi_index,soln.domain)

        end

        return y

    end

    return create_expected_jumps

end

function expected_jumps(soln::R) where {R<:HyperbolicCrossSolutionStoch}

    nx = size(soln.grid,2)
    nv = length(soln.variables)
    ny = nv - nx
    ns = size(soln.k,2)

    state_trans = state_transition(soln)

    T = eltype(soln.variables[1])

    weights = Array{Array{T,1},1}(undef,ny)
    for i = 1:ny
        weights[i] = scale_sparse_weights(hyperbolic_cross_weights(soln.variables[nx+i],soln.grid,soln.multi_index,soln.domain),soln.scale_factor)
    end

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        y = zeros(ny)

        for i = 1:ny

            y[i] = hyperbolic_cross_evaluate(weights[i],state_trans(state,zeros(ns)),soln.multi_index,soln.domain)

        end

        return y

    end

    return create_expected_jumps

end

function expected_jumps(soln::R) where {R<:PiecewiseLinearSolutionStoch}

    nx = length(soln.nodes)
    nv = length(soln.variables)
    ny = nv - nx
    ns = size(soln.k,2)

    state_trans = state_transition(soln)

    expectation_matrices = compute_piecewise_linear_integrals(soln.nodes,soln.k[1:ns,1:ns])
    expected_values = [scale_piecewise_linear_values(soln.variables[nx+i],expectation_matrices,ns) for i = 1:ny]

    function create_expected_jumps(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        if length(state) != nx
            error("State vector has incorrect size.")
        end

        next_state = state_trans(state,zeros(ns))

        y = zeros(ny)
        for i = 1:ny
            y[i] = piecewise_linear_evaluate(expected_values[i],soln.nodes,next_state)
        end

        return y

    end

    return create_expected_jumps

end

"""
Takes a solution and constructs the terms in a state space representation
of the equilibrium dynamics.

Signature
=========
```
eqm_dynamics = state_space_eqm(soln)
```
"""
function state_space_eqm(soln::R) where {R<:ModelSolution}

    dec_rules = decision_rule(soln)
    transition_eqn = state_transition(soln)
    forecast_eqn = expected_jumps(soln)

    eqm_dynamics = StateSpaceEqm(dec_rules,transition_eqn,forecast_eqn)

    return eqm_dynamics

end

"""
Computes the unconditional means of the state variables and the jump variables from a perturbation solution.

Signature
=========
```
zbar = compute_mean(soln)
```
"""
function compute_mean(soln::R) where {R<:PerturbationSolution}

    if typeof(soln) <: FirstOrderSolutionStoch

        mean_states = zeros(length(soln.hbar))
        mean_jumps  = zeros(length(soln.gbar))

    elseif typeof(soln) <: SecondOrderSolutionStoch

        nx = length(soln.hbar)
        ny = length(soln.gbar)

        mean_states = (I-soln.hx)\((1/2)*soln.hss + (1/2)*soln.hxx*((I-kron(soln.hx,soln.hx))\vec(soln.k*soln.sigma*soln.k')))
        mean_jumps  = soln.gx*mean_states + (1/2)*soln.gss + (1/2)*soln.gxx*((I-kron(soln.hx,soln.hx))\vec(soln.k*soln.sigma*soln.k'))

    elseif typeof(soln) <: ThirdOrderSolutionStoch

        mean_states = (I-soln.hx)\((1/2)*soln.hss + (1/2)*soln.hxx*((I-kron(soln.hx,soln.hx))\vec(soln.k*soln.sigma*soln.k')))
        mean_jumps  = soln.gx*mean_states + (1/2)*soln.gss + (1/2)*soln.gxx*((I-kron(soln.hx,soln.hx))\vec(soln.k*soln.sigma*soln.k'))

        term1 = (I-kron(kron(soln.hx,soln.hx),soln.hx))\(kron(kron(soln.k,soln.k),soln.k)*vec(soln.skewness))
        term2 = (I-kron(soln.hx,soln.hx))\(kron(soln.hx,(1/2)*soln.hxx)*term1)

        mean_third   = (I-soln.hx)\(soln.hxx*term2 + (1/6)*soln.hxxx*term1 + (1/6)*soln.hsss) # The sigma-sigma-x terms multiply E[x_f] = 0
        mean_states += mean_third
        mean_jumps  += soln.gx*mean_third + soln.gxx*term2 + (1/6)*soln.gxxx*term1 + (1/6)*soln.gsss

    elseif typeof(soln) <: FourthOrderSolutionStoch

        # Pruned system: x = x_f + x_s + x_t + x_fo, with Gaussian innovations, so all odd moments of x_f are
        # zero and E[x_f] = E[x_t] = 0.  Moments are those of the stationary distribution.

        nx  = length(soln.hbar)
        hx  = soln.hx
        A   = (1/2)*soln.hxx
        c   = (1/2)*soln.hss
        hx2 = kron(hx,hx)
        hx3 = kron(hx2,hx)

        omega = vec(soln.k*soln.sigma*soln.k')
        V1    = (I-hx2)\omega                         # E[kron(x_f,x_f)]
        M4    = normal_fourth_moments(reshape(V1,nx,nx)) # E[kron(x_f,x_f,x_f,x_f)]
        ms    = (I-hx)\(A*V1 + c)                     # E[x_s]

        E_ffs = (I-hx3)\(kron(hx2,A)*M4 + kron(hx2*V1,c) + kron(omega,ms)) # E[kron(x_f,x_f,x_s)]
        E_sff = (I-hx3)\(kron(A,hx2)*M4 + kron(c,hx2*V1) + kron(ms,omega)) # E[kron(x_s,x_f,x_f)]
        E_ft  = (I-hx2)\(kron(hx,2*A)*E_ffs + kron(hx,(1/6)*soln.hxxx)*M4 + kron(hx,(1/2)*soln.hssx)*V1) # E[kron(x_f,x_t)]
        E_ss  = (I-hx2)\(kron(hx,A)*E_sff + kron(A,hx)*E_ffs + kron(A,A)*M4 + kron(ms,c) + kron(c,ms) - kron(c,c)) # E[kron(x_s,x_s)]

        mfo = (I-hx)\(A*(2*E_ft + E_ss) + (1/2)*soln.hxxx*E_ffs + (1/24)*soln.hxxxx*M4 + (1/4)*soln.hssxx*V1 + (1/2)*soln.hssx*ms + (1/24)*soln.hssss) # E[x_fo]

        mean_states = ms + mfo
        mean_jumps  = soln.gx*(ms + mfo) + (1/2)*soln.gxx*(V1 + 2*E_ft + E_ss) + (1/2)*soln.gxxx*E_ffs + (1/2)*soln.gssx*ms + (1/24)*soln.gxxxx*M4 + (1/4)*soln.gssxx*V1 + (1/2)*soln.gss + (1/24)*soln.gssss

    else # All deterministic cases are handled here

        mean_states = zeros(length(soln.hbar))
        mean_jumps = zeros(length(soln.gbar))

    end

    return mean_states .+ soln.hbar,mean_jumps .+ soln.gbar

end

"""
Simulates data from a solved model, `soln`.  The simulation begins from `initial_state`
and extends for `sim_length` time periods.  The simulated data can be constrained to a
box specified by `lb` and `ub`.  Pruning is applied to the perturbation solutions.  For
stochastic models the seed for the random number generator is set through the keyword
argument `seed`.

Signatures
==========
```
data = simulate(soln,initial_state,sim_length,seed = seed)
data = simulate(soln,initial_state,sim_length)
data = simulate(soln,initial_state,lb,ub,sim_length,seed = seed)
data = simulate(soln,initial_state,lb,ub,sim_length)
```
"""
function simulate(soln::R,initial_state::Array{T,1},sim_length::S) where {R<:FirstOrderSolutionDet,T<:Real,S<:Integer}

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps_f = Array{T,2}(undef,ny,sim_length)
    simulated_states_f[:,1] .= initial_state .- soln.hbar

    @views for i = 2:sim_length+1
        simulated_states_f[:,i] = soln.hx*simulated_states_f[:,i-1]
        simulated_jumps_f[:,i-1] = soln.gx*simulated_states_f[:,i-1]
    end

    return [simulated_states_f[:,1:sim_length] .+ soln.hbar; simulated_jumps_f[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S; seed = 123456) where {R<:FirstOrderSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)
    ns = size(soln.sigma,2)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps_f = Array{T,2}(undef,ny,sim_length)
    simulated_states_f[:,1] .= initial_state .- soln.hbar

    @views for i = 2:sim_length+1
        simulated_states_f[:,i] = soln.hx*simulated_states_f[:,i-1] + soln.k*randn(ns)
        simulated_jumps_f[:,i-1] = soln.gx*simulated_states_f[:,i-1]
    end

    return [simulated_states_f[:,1:sim_length] .+ soln.hbar; simulated_jumps_f[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S) where {R<:SecondOrderSolutionDet,T<:Real,S<:Integer}

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_s = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps    = Array{T,2}(undef,ny,sim_length)

    simulated_states_f[:,1] .= initial_state .- soln.hbar
    simulated_states_s[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]  = soln.hx*simulated_states_f[:,i-1]
        simulated_states_s[:,i]  = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1])
        simulated_jumps[:,i-1]   = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1]) + gxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1])
    end

    simulated_states = simulated_states_f + simulated_states_s

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S; seed = 123456) where {R<:SecondOrderSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)
    ns = size(soln.sigma,2)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hss = (1/2)*soln.hss
    gss = (1/2)*soln.gss
    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_s = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps    = Array{T,2}(undef,ny,sim_length)

    simulated_states_f[:,1] .= initial_state - soln.hbar
    simulated_states_s[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]  = soln.hx*simulated_states_f[:,i-1] + soln.k*randn(ns)
        simulated_states_s[:,i]  = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + hss
        simulated_jumps[:,i-1]   = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1]) + gxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + gss

    end

    simulated_states = simulated_states_f + simulated_states_s

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S) where {R<:ThirdOrderSolutionDet,T<:Real,S<:Integer}

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hxx  = (1/2)*soln.hxx
    gxx  = (1/2)*soln.gxx
    hxxx = (1/6)*soln.hxxx
    gxxx = (1/6)*soln.gxxx

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_s = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_t = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps    = Array{T,2}(undef,ny,sim_length)
    
    simulated_states_f[:,1] .= initial_state .- soln.hbar
    simulated_states_s[:,1] .= zeros(nx)
    simulated_states_t[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]  = soln.hx*simulated_states_f[:,i-1]
        simulated_states_s[:,i]  = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1])
        simulated_states_t[:,i]  = soln.hx*simulated_states_t[:,i-1] + hxx*2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + hxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1])
        simulated_jumps[:,i-1]   = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1] + simulated_states_t[:,i-1]) + gxx*(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1])) + gxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1])
    end

    simulated_states = simulated_states_f + simulated_states_s + simulated_states_t

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S; seed = 123456) where {R<:ThirdOrderSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)
    ns = size(soln.sigma,2)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx
    hss = (1/2)*soln.hss
    gss = (1/2)*soln.gss
    hxxx = (1/6)*soln.hxxx
    gxxx = (1/6)*soln.gxxx
    hssx = (3/6)*soln.hssx
    gssx = (3/6)*soln.gssx
    hsss = (1/6)*soln.hsss
    gsss = (1/6)*soln.gsss

    simulated_states_f = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_s = Array{T,2}(undef,nx,sim_length + 1)
    simulated_states_t = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps    = Array{T,2}(undef,ny,sim_length)

    simulated_states_f[:,1] .= initial_state .- soln.hbar
    simulated_states_s[:,1] .= zeros(nx)
    simulated_states_t[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]  = soln.hx*simulated_states_f[:,i-1] + soln.k*randn(ns)
        simulated_states_s[:,i]  = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + hss
        simulated_states_t[:,i]  = soln.hx*simulated_states_t[:,i-1] + hxx*2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + hxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + hssx*simulated_states_f[:,i-1] + hsss
        simulated_jumps[:,i-1]   = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1] + simulated_states_t[:,i-1]) + gxx*(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1])) + gxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + gssx*simulated_states_f[:,i-1] + gss + gsss
    end

    simulated_states = simulated_states_f + simulated_states_s + simulated_states_t

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S) where {R<:FourthOrderSolutionDet,T<:Real,S<:Integer}

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hxx   = (1/2)*soln.hxx
    gxx   = (1/2)*soln.gxx
    hxxx  = (1/6)*soln.hxxx
    gxxx  = (1/6)*soln.gxxx
    hxxxx = (1/24)*soln.hxxxx
    gxxxx = (1/24)*soln.gxxxx

    simulated_states_f  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_s  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_t  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_fo = Array{T,2}(undef,nx,sim_length+1)
    simulated_jumps     = Array{T,2}(undef,ny,sim_length)

    simulated_states_f[:,1]  .= initial_state .- soln.hbar
    simulated_states_s[:,1]  .= zeros(nx)
    simulated_states_t[:,1]  .= zeros(nx)
    simulated_states_fo[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]   = soln.hx*simulated_states_f[:,i-1]
        simulated_states_s[:,i]   = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1])
        simulated_states_t[:,i]   = soln.hx*simulated_states_t[:,i-1] + hxx*2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + hxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1])
        simulated_states_fo[:,i]  = soln.hx*simulated_states_fo[:,i-1] + hxx*(2*kron(simulated_states_f[:,i-1],simulated_states_t[:,i-1]) + kron(simulated_states_s[:,i-1],simulated_states_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_s[:,i-1]) + hxxxx*kron(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]),simulated_states_f[:,i-1])
        simulated_jumps[:,i-1]    = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1] + simulated_states_t[:,i-1] + simulated_states_fo[:,i-1]) + gxx*(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_t[:,i-1]) + kron(simulated_states_s[:,i-1],simulated_states_s[:,i-1])) + gxxx*(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + 3*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_s[:,i-1])) + gxxxx*kron(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]),simulated_states_f[:,i-1])
    end

    simulated_states = simulated_states_f + simulated_states_s + simulated_states_t + simulated_states_fo

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S; seed = 123456) where {R<:FourthOrderSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)
    ns = size(soln.sigma,2)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    hxx   = (1/2)*soln.hxx
    gxx   = (1/2)*soln.gxx
    hss   = (1/2)*soln.hss
    gss   = (1/2)*soln.gss
    hxxx  = (1/6)*soln.hxxx
    gxxx  = (1/6)*soln.gxxx
    hssx  = (3/6)*soln.hssx
    gssx  = (3/6)*soln.gssx
    hxxxx = (1/24)*soln.hxxxx
    gxxxx = (1/24)*soln.gxxxx
    hssxx = (6/24)*soln.hssxx
    gssxx = (6/24)*soln.gssxx
    hssss = (1/24)*soln.hssss
    gssss = (1/24)*soln.gssss

    simulated_states_f  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_s  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_t  = Array{T,2}(undef,nx,sim_length+1)
    simulated_states_fo = Array{T,2}(undef,nx,sim_length+1)
    simulated_jumps     = Array{T,2}(undef,ny,sim_length)

    simulated_states_f[:,1]  .= initial_state .- soln.hbar
    simulated_states_s[:,1]  .= zeros(nx)
    simulated_states_t[:,1]  .= zeros(nx)
    simulated_states_fo[:,1] .= zeros(nx)

    @views for i = 2:sim_length+1
        simulated_states_f[:,i]   = soln.hx*simulated_states_f[:,i-1] + soln.k*randn(ns)
        simulated_states_s[:,i]   = soln.hx*simulated_states_s[:,i-1] + hxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + hss
        simulated_states_t[:,i]   = soln.hx*simulated_states_t[:,i-1] + hxx*2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + hxxx*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + hssx*simulated_states_f[:,i-1]
        simulated_states_fo[:,i]  = soln.hx*simulated_states_fo[:,i-1] + hxx*(2*kron(simulated_states_f[:,i-1],simulated_states_t[:,i-1]) + kron(simulated_states_s[:,i-1],simulated_states_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_s[:,i-1]) + hssx*simulated_states_s[:,i-1] + hxxxx*kron(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + hssxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + hssss
        simulated_jumps[:,i-1]    = soln.gx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1] + simulated_states_t[:,i-1] + simulated_states_fo[:,i-1]) + gxx*(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_s[:,i-1]) + 2*kron(simulated_states_f[:,i-1],simulated_states_t[:,i-1]) + kron(simulated_states_s[:,i-1],simulated_states_s[:,i-1])) + gxxx*(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + 3*kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_s[:,i-1])) + gssx*(simulated_states_f[:,i-1] + simulated_states_s[:,i-1]) + gxxxx*kron(kron(kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]),simulated_states_f[:,i-1]),simulated_states_f[:,i-1]) + gssxx*kron(simulated_states_f[:,i-1],simulated_states_f[:,i-1]) + gss + gssss
    end

    simulated_states = simulated_states_f + simulated_states_s + simulated_states_t + simulated_states_fo

    return [simulated_states[:,1:sim_length] .+ soln.hbar; simulated_jumps[:,1:end] .+ soln.gbar]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S) where {R<:ProjectionSolutionDet,T<:Real,S<:Integer}

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ny = nv - nx

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps = Array{T,2}(undef,ny,sim_length)
    simulated_states[:,1] .= initial_state

    for i = 2:sim_length+1
        simulated_states[:,i] .= eqm.h(simulated_states[:,i-1])
        simulated_jumps[:,i-1] .= eqm.g(simulated_states[:,i-1])
    end

    return [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

end

function simulate(soln::R,initial_state::Array{T,1},lb::Array{T,1},ub::Array{T,1},sim_length::S) where {R<:ProjectionSolutionDet,T<:Real,S<:Integer}

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ny = nv - nx

    x_temp = zeros(T,nx)
    y_temp = zeros(T,ny)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps = Array{T,2}(undef,ny,sim_length)
    simulated_states[:,1] .= initial_state

    for i = 2:sim_length+1
        x_temp .= eqm.h(simulated_states[:,i-1])
        y_temp .= eqm.g(simulated_states[:,i-1])
        x_temp .= clamp.(x_temp,lb[1:nx],ub[1:nx])
        y_temp .= clamp.(y_temp,lb[nx+1:end],ub[nx+1:end])
        simulated_states[:,i] .= x_temp
        simulated_jumps[:,i-1] .= y_temp

        #simulated_states[:,i] .= clamp.(eqm.h(simulated_states[:,i-1]),lb[1:nx],ub[1:nx])
        #simulated_jumps[:,i-1] .= clamp.(eqm.g(simulated_states[:,i-1]),lb[nx+1:end],ub[nx+1:end])
    end

    return [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

end

function simulate(soln::R,initial_state::Array{T,1},sim_length::S; seed = 123456) where {R<:ProjectionSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps = Array{T,2}(undef,ny,sim_length)
    simulated_states[:,1] .= initial_state

    for i = 2:sim_length+1
        simulated_states[:,i] .= eqm.h(simulated_states[:,i-1],randn(ns))
        simulated_jumps[:,i-1] .= eqm.g(simulated_states[:,i-1])
    end

    return [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

end

function simulate(soln::R,initial_state::Array{T,1},lb::Array{T,1},ub::Array{T,1},sim_length::S; seed = 123456) where {R<:ProjectionSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    x_temp = zeros(T,nx)
    y_temp = zeros(T,ny)

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    simulated_states = Array{T,2}(undef,nx,sim_length + 1)
    simulated_jumps = Array{T,2}(undef,ny,sim_length)
    simulated_states[:,1] .= initial_state

    for i = 2:sim_length+1
        x_temp .= eqm.h(simulated_states[:,i-1],randn(ns))
        y_temp .= eqm.g(simulated_states[:,i-1])
        x_temp .= clamp.(x_temp,lb[1:nx],ub[1:nx])
        y_temp .= clamp.(y_temp,lb[nx+1:end],ub[nx+1:end])
        simulated_states[:,i] .= x_temp
        simulated_jumps[:,i-1] .= y_temp
        #simulated_states[:,i] .= clamp(eqm.h(simulated_states[:,i-1],randn(ns)),lb[1:nx],ub[1:nx])
        #simulated_jumps[:,i-1] .= clamp(eqm.g(simulated_states[:,i-1]),lb[nx+1:end],ub[nx+1:end])
    end

    return [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

end

"""
Performs repeated simulations (sim_reps) of a solved model, `soln`.  Each simulation begins
from `initial_state` and extends for `sim_length` time periods.  The simulated data can be
constrained to a box specified by `lb` and `ub` (projection solutions only).  Pruning is applied
to the perturbation solutions.

Signatures
==========
```
data = ensemble_simulate(soln,initial_state,sim_reps,sim_length,seed)
data = ensemble_simulate(soln,initial_state,sim_reps,sim_length)
data = ensemble_simulate(soln,initial_state,lb,ub,sim_reps,sim_length,seed)
data = ensemble_simulate(soln,initial_state,lb,ub,sim_reps,sim_length)
```
"""
function ensemble_simulate(soln::R,initial_state::Array{T,1},sim_reps::S,sim_length::S,seed=123456) where {R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch},T<:Real,S<:Integer}

    Random.seed!(seed)
    sim_results = Array{Array{T,2},1}(undef,sim_reps)

    for j in 1:sim_reps

        random_seed = rand(1:10_000_000)
        sim_results[j] = simulate(soln,initial_state,sim_length,seed = random_seed)

    end

    return sim_results

end

function ensemble_simulate(soln::R,initial_state::Array{T,1},lb::Array{T,1},ub::Array{T,1},sim_reps::S,sim_length::S,seed=123456) where {R<:ProjectionSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)
    sim_results = Array{Array{T,2},1}(undef,sim_reps)

    for j in 1:sim_reps

        random_seed = rand(1:10_000_000)
        sim_results[j] = simulate(soln,initial_state,lb,ub,sim_length,seed = random_seed)

    end

    return sim_results

end

"""
Generates forecasts for each variable in the model, given a solution or vector of solutions.
If a single solution is provided the forecasts will acount for any shock uncertainty; if a vector
is provided then the forecasts will acount for shock and parameter uncertainty.  Each Forecast
begins from a specified initial state and extends over a specified forecast horizon. Forecasts are
provided for specified percentiles. For deterministic models the number of forecasts_reps is not 
needed and nor is the optional seed for the random number generator. The returned forecasts is a 
vector of matrices, with each matrix containing the forecast for each variable over the forecast 
horizon at a specific percentile.

Signatures
==========
```
forecasts = forecast(soln,initial_state,forecast_length)
forecasts = forecast(solns,initial_state,forecast_length,percentiles)
forecasts = forecast(soln,initial_state,forecast_length,forecast_reps,percentiles)
forecasts = forecast(soln,initial_state,forecast_length,forecast_reps,percentiles,seed)
forecasts = forecast(solns,initial_state,forecast_length,forecast_reps,percentiles)
forecasts = forecast(solns,initial_state,forecast_length,forecast_reps,percentiles,seed)
```
"""
function forecast(soln::R,state::Array{T,1},forecast_length::S) where {R <: Union{PerturbationSolutionDet,ProjectionSolutionDet}, T <: Real, S <: Integer}

    y = simulate(soln,state,forecast_length)

    return y

end

function forecast(solns::Array{R,1},state::Array{T,1},forecast_length::S,p::Union{T,Array{T,1}}) where {R <: Union{PerturbationSolutionDet,ProjectionSolutionDet}, T <: Real, S <: Integer}

    P = length(p)
    N = length(solns)

    forecast_data = Array{Array{T,2},1}(undef,N)
    for i in 1:N
      forecast_data[i] = forecast(solns[i],state,forecast_length)
    end

    n = size(forecast_data[1],1)

    store_forecasts = Array{T,2}(undef,N,forecast_length)
    y = [Array{T,2}(undef,n,forecast_length) for l = 1:P]

    for j = 1:n
      for i in 1:N
        store_forecasts[i,:] .= forecast_data[i][j,:]
      end
      for k in 1:forecast_length
        for l = 1:P
          y[l][j,k] = quantile(store_forecasts[:,k],p[l])
        end
      end
    end

    return y

end

function forecast(soln::R,state::Array{T,1},forecast_length::S,reps::S,p::Union{T,Array{T,1}},seed=123456) where {R <: Union{PerturbationSolutionStoch,ProjectionSolutionStoch}, T <: Real, S <: Integer}

    forecast_data = ensemble_simulate(soln,state,reps,forecast_length,seed)

    P = length(p)
    n = size(forecast_data[1],1)

    store_forecasts = Array{T,2}(undef,reps,forecast_length)
    y = [Array{T,2}(undef,n,forecast_length) for l = 1:P]

    for j = 1:n
      for i in 1:reps
        store_forecasts[i,:] = forecast_data[i][j,:]
      end
      for k in 1:forecast_length
        for l = 1:P
          y[l][j,k] = quantile(store_forecasts[:,k],p[l])
        end
      end
    end

    return y

end

function forecast(solns::Array{R,1},state::Array{T,1},forecast_length::S,reps::S,p::Union{T,Array{T,1}},seed=123456) where {R <: Union{PerturbationSolutionStoch,ProjectionSolutionStoch}, T <: Real, S <: Integer}

    P = length(p)
    N = length(solns)
    forecast_data = Array{Array{Array{T,2},1},1}(undef,N)

    for i in 1:N
      forecast_data[i] = forecast(solns[i],state,forecast_length,reps,p,seed)
    end

    n = size(forecast_data[1][1],1) # number of variables
    store_forecasts = Array{T,2}(undef,N,forecast_length)
    y = [Array{T,2}(undef,n,forecast_length) for l = 1:P]

    for l = 1:P
      for j = 1:n
        for i in 1:N
          store_forecasts[i,:] .= forecast_data[i][l][j,:]
        end
        for k in 1:forecast_length
          y[l][j,k] = quantile(store_forecasts[:,k],0.5) # median of the p'percentiles
        end
      end
    end

    return y

end

#=
function forecast(solns::Array{R,1},state::Array{T,1},forecast_length::S,reps::S,p::Union{T,Array{T,1}},seed=123456) where {R <: Union{PerturbationSolutionStoch,ProjectionSolutionStoch}, T <: Real, S <: Integer}

    P = length(p)
    N = length(solns)

    # Collect all simulation paths across every solution into one pool
    all_paths = Array{Array{T,2},1}(undef, N * reps)
    for i in 1:N
        paths_i = ensemble_simulate(solns[i], state, reps, forecast_length, seed)
        all_paths[(i-1)*reps+1 : i*reps] = paths_i
    end

    n = size(all_paths[1], 1)
    total_reps = N * reps
    store_forecasts = Array{T,2}(undef, total_reps, forecast_length)
    y = [Array{T,2}(undef, n, forecast_length) for l = 1:P]

    for j = 1:n
        for i in 1:total_reps
            store_forecasts[i, :] = all_paths[i][j, :]
        end
        for k in 1:forecast_length
            for l = 1:P
                y[l][j, k] = quantile(store_forecasts[:, k], p[l])
            end
        end
    end

    return y

end

=#

#=

function ensemble_simulate(soln::R,initial_state::Array{T,1},aggregate_shocks::Array{S,1},sim_reps::S,sim_length::S;seed = 123456) where {R<:ProjectionSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    sim_results = Array{Array{T,2},1}(undef,sim_reps)

    # Produce the paths for the aggregate shocks
    idiosyncratic_shocks = setdiff(1:ns,aggregate_shocks)
    shock_realizations = Array{T,2}(undef,ns,sim_length+1)
    for i in aggregate_shocks
        shock_realizations[i,:] = randn(sim_length+1)
    end
    
    for j in 1:sim_reps

        Random.seed!(rand(1:10_000_000))

        simulated_states = Array{T,2}(undef,nx,sim_length + 1)
        simulated_jumps = Array{T,2}(undef,ny,sim_length)
        simulated_states[:,1] .= initial_state

        # Produce the paths for the idiosyncratic shocks
        for i in idiosyncratic_shocks
            shock_realizations[i,:] = randn(sim_length + 1)
        end

        for i = 2:sim_length+1
            simulated_states[:,i] .= eqm.h(simulated_states[:,i-1],shock_realizations[:,i])
            simulated_jumps[:,i-1] .= eqm.g(simulated_states[:,i-1])
        end

        sim_results[j] = [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

    end

    return sim_results

end

function ensemble_simulate(soln::R,initial_state::Array{T,1},lb::Array{T,1},ub::Array{T,1},aggregate_shocks::Array{S,1},sim_reps::S,sim_length::S;seed = 123456) where {R<:ProjectionSolutionStoch,T<:Real,S<:Integer}

    Random.seed!(seed)

    eqm = state_space_eqm(soln)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(initial_state) != nx
        error("The number of inital values for the states must equal the number of states.")
    end

    sim_results = Array{Array{T,2},1}(undef,sim_reps)

    # Produce the paths for the aggregate shocks
    idiosyncratic_shocks = setdiff(1:ns,aggregate_shocks)
    shock_realizations = Array{T,2}(undef,ns,sim_length+1)
    for i in aggregate_shocks
        shock_realizations[i,:] = randn(sim_length+1)
    end
    
    for j in 1:sim_reps

        Random.seed!(rand(1:10_000_000))

        simulated_states = Array{T,2}(undef,nx,sim_length + 1)
        simulated_jumps = Array{T,2}(undef,ny,sim_length)
        simulated_states[:,1] .= initial_state

        # Produce the paths for the idiosyncratic shocks
        for i in idiosyncratic_shocks
            shock_realizations[i,:] = randn(sim_length + 1)
        end

        for i = 2:sim_length+1
            simulated_states[:,i] .= clamp.(eqm.h(simulated_states[:,i-1],shock_realizations[:,i]),lb[1:nx],ub[1:nx])
            simulated_jumps[:,i-1] .= clamp.(eqm.g(simulated_states[:,i-1]),lb[nx+1:end],ub[nx+1:end])
        end

        sim_results[j] = [simulated_states[:,1:sim_length]; simulated_jumps[:,1:end]]

    end

    return sim_results

end

=#

"""
Computes impulse responses for the shock given in `innovation_vector`, from a solution, `soln`, over time horizon: `n`.
The initial state is either given, is provided, or integrated out, if not provided.  A Monte Carlo integration (reps) is used
to integrate out the future shocks.  Pruning is applied to the perturbation solutions.  The seed for
the random number generator is set through the keyword argument `seed`.  For a first-order solution
the responses depend on neither the state nor the future shocks, so `reps` can be omitted.

The responses are returned in a matrix with a row for each variable (the states, followed by the jumps)
and a column for each period.

Signatures
==========
```
resp = impulses(soln,n,innovation_vector,reps,seed = seed)
resp = impulses(soln,n,innovation_vector,reps)
resp = impulses(soln,n,initial_state,innovation_vector,reps,seed = seed)
resp = impulses(soln,n,initial_state,innovation_vector,reps)
resp = impulses(soln,n,innovation_vector)
resp = impulses(soln,n,initial_state,innovation_vector)
```
"""
function impulses(soln::R,n::S,innovation_vector::Array{T,1},seed = 123456) where {R<:FirstOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    simulated_states_pos_f = zeros(nx,n + 1)
    simulated_jumps_pos_f = zeros(ny,n)
    simulated_states_pos_f[:,1] .= soln.k*innovation_vector

    @views for i = 2:n+1
        simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1]
        simulated_jumps_pos_f[:,i-1] = soln.gx*simulated_states_pos_f[:,i-1]
    end

    return [simulated_states_pos_f[:,1:n]; simulated_jumps_pos_f]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},seed = 123456) where {R<:FirstOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    simulated_states_pos_f = zeros(nx,n + 1)
    simulated_jumps_pos_f = zeros(ny,n)
    simulated_states_pos_f[:,1] .= initial_state - soln.hbar + soln.k*innovation_vector

    @views for i = 2:n+1
        simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1]
        simulated_jumps_pos_f[:,i-1] = soln.gx*simulated_states_pos_f[:,i-1]
    end

    return [simulated_states_pos_f[:,1:n]; simulated_jumps_pos_f]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:FirstOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    simulated_states_pos_f = zeros(nx,n + 1)
    simulated_jumps_pos_f = zeros(ny,n)
    simulated_states_pos_f[:,1] .= soln.k*innovation_vector

    @views for i = 2:n+1
        simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1]
        simulated_jumps_pos_f[:,i-1] = soln.gx*simulated_states_pos_f[:,i-1]
    end

    return [simulated_states_pos_f[:,1:n]; simulated_jumps_pos_f]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:FirstOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    simulated_states_pos_f = zeros(nx,n + 1)
    simulated_jumps_pos_f = zeros(ny,n)
    simulated_states_pos_f[:,1] .= initial_state - soln.hbar + soln.k*innovation_vector

    @views for i = 2:n+1
        simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1]
        simulated_jumps_pos_f[:,i-1] = soln.gx*simulated_states_pos_f[:,i-1]
    end

    return [simulated_states_pos_f[:,1:n]; simulated_jumps_pos_f]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:SecondOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx
    hss = (1/2)*soln.hss
    gss = (1/2)*soln.gss

    sample = simulate(soln,soln.hbar,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f = zeros(nx,n + 1)
        simulated_jumps_pos_f  = zeros(ny,n)
        simulated_states_pos_s = zeros(nx,n + 1)
        simulated_jumps_pos_s  = zeros(ny,n)

        simulated_states_base_f = zeros(nx,n + 1)
        simulated_jumps_base_f  = zeros(ny,n)
        simulated_states_base_s = zeros(nx,n + 1)
        simulated_jumps_base_s  = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)] - soln.hbar
        simulated_states_pos_f[:,1]  .= initial_state + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_jumps_pos_s[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]) + gxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + gss

            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_jumps_base_s[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]) + gxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + gss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s - simulated_states_base_f - simulated_states_base_s)
        impulses_jumps_pos  .+= (simulated_jumps_pos_s - simulated_jumps_base_s)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:SecondOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx
    hss = (1/2)*soln.hss
    gss = (1/2)*soln.gss

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f = zeros(nx,n + 1)
        simulated_jumps_pos_f  = zeros(ny,n)
        simulated_states_pos_s = zeros(nx,n + 1)
        simulated_jumps_pos_s  = zeros(ny,n)

        simulated_states_base_f = zeros(nx,n + 1)
        simulated_jumps_base_f  = zeros(ny,n)
        simulated_states_base_s = zeros(nx,n + 1)
        simulated_jumps_base_s  = zeros(ny,n)

        simulated_states_pos_f[:,1]  .= initial_state - soln.hbar + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state - soln.hbar

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_jumps_pos_s[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]) + gxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + gss

            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_jumps_base_s[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]) + gxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + gss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s - simulated_states_base_f - simulated_states_base_s)
        impulses_jumps_pos  .+= (simulated_jumps_pos_s - simulated_jumps_base_s)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:ThirdOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx  = (1/2)*soln.hxx
    gxx  = (1/2)*soln.gxx
    hxxx = (1/6)*soln.hxxx
    gxxx = (1/6)*soln.gxxx
    hssx = (3/6)*soln.hssx
    gssx = (3/6)*soln.gssx
    hss  = (1/2)*soln.hss
    gss  = (1/2)*soln.gss
    hsss = (1/6)*soln.hsss
    gsss = (1/6)*soln.gsss

    sample = simulate(soln,soln.hbar,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f = zeros(nx,n + 1)
        simulated_jumps_pos_f  = zeros(ny,n)
        simulated_states_pos_s = zeros(nx,n + 1)
        simulated_jumps_pos_s  = zeros(ny,n)
        simulated_states_pos_t = zeros(nx,n + 1)
        simulated_jumps_pos_t  = zeros(ny,n)

        simulated_states_base_f = zeros(nx,n + 1)
        simulated_jumps_base_f  = zeros(ny,n)
        simulated_states_base_s = zeros(nx,n + 1)
        simulated_jumps_base_s  = zeros(ny,n)
        simulated_states_base_t = zeros(nx,n + 1)
        simulated_jumps_base_t  = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)] - soln.hbar
        simulated_states_pos_f[:,1]  .= initial_state + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_states_pos_t[:,i]  = soln.hx*simulated_states_pos_t[:,i-1] + hxx*2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1]) + hxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssx*simulated_states_pos_f[:,i-1] + hsss
            simulated_jumps_pos_t[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]+simulated_states_pos_t[:,i-1]) + gxx*(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1])) + gxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + gssx*simulated_states_pos_f[:,i-1] + gss + gsss

            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_states_base_t[:,i]  = soln.hx*simulated_states_base_t[:,i-1] + hxx*2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1]) + hxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssx*simulated_states_base_f[:,i-1] + hsss
            simulated_jumps_base_t[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]+simulated_states_base_t[:,i-1]) + gxx*(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1])) + gxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + gssx*simulated_states_base_f[:,i-1] + gss + gsss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s + simulated_states_pos_t - simulated_states_base_f - simulated_states_base_s - simulated_states_base_t)
        impulses_jumps_pos  .+= (simulated_jumps_pos_t - simulated_jumps_base_t)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:ThirdOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx = (1/2)*soln.hxx
    gxx = (1/2)*soln.gxx
    hxxx = (1/6)*soln.hxxx
    gxxx = (1/6)*soln.gxxx
    hssx = (3/6)*soln.hssx
    gssx = (3/6)*soln.gssx
    hss = (1/2)*soln.hss
    gss = (1/2)*soln.gss
    hsss = (1/6)*soln.hsss
    gsss = (1/6)*soln.gsss

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f = zeros(nx,n + 1)
        simulated_jumps_pos_f  = zeros(ny,n)
        simulated_states_pos_s = zeros(nx,n + 1)
        simulated_jumps_pos_s  = zeros(ny,n)
        simulated_states_pos_t = zeros(nx,n + 1)
        simulated_jumps_pos_t  = zeros(ny,n)

        simulated_states_base_f = zeros(nx,n + 1)
        simulated_jumps_base_f  = zeros(ny,n)
        simulated_states_base_s = zeros(nx,n + 1)
        simulated_jumps_base_s  = zeros(ny,n)
        simulated_states_base_t = zeros(nx,n + 1)
        simulated_jumps_base_t  = zeros(ny,n)

        simulated_states_pos_f[:,1]  .= initial_state - soln.hbar + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state - soln.hbar

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_states_pos_t[:,i]  = soln.hx*simulated_states_pos_t[:,i-1] + hxx*2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1]) + hxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssx*simulated_states_pos_f[:,i-1] + hsss
            simulated_jumps_pos_t[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]+simulated_states_pos_t[:,i-1]) + gxx*(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1])) + gxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + gssx*simulated_states_pos_f[:,i-1] + gss + gsss

            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_states_base_t[:,i]  = soln.hx*simulated_states_base_t[:,i-1] + hxx*2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1]) + hxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssx*simulated_states_base_f[:,i-1] + hsss
            simulated_jumps_base_t[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]+simulated_states_base_t[:,i-1]) + gxx*(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1])) + gxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + gssx*simulated_states_base_f[:,i-1] + gss + gsss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s + simulated_states_pos_t - simulated_states_base_f - simulated_states_base_s - simulated_states_base_t)
        impulses_jumps_pos  .+= (simulated_jumps_pos_t - simulated_jumps_base_t)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:FourthOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx   = (1/2)*soln.hxx
    gxx   = (1/2)*soln.gxx
    hss   = (1/2)*soln.hss
    gss   = (1/2)*soln.gss
    hxxx  = (1/6)*soln.hxxx
    gxxx  = (1/6)*soln.gxxx
    hssx  = (3/6)*soln.hssx
    gssx  = (3/6)*soln.gssx
    hxxxx = (1/24)*soln.hxxxx
    gxxxx = (1/24)*soln.gxxxx
    hssxx = (6/24)*soln.hssxx
    gssxx = (6/24)*soln.gssxx
    hssss = (1/24)*soln.hssss
    gssss = (1/24)*soln.gssss

    sample = simulate(soln,soln.hbar,5*reps+100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n+1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f  = zeros(nx,n+1)
        simulated_jumps_pos_f   = zeros(ny,n)
        simulated_states_pos_s  = zeros(nx,n+1)
        simulated_jumps_pos_s   = zeros(ny,n)
        simulated_states_pos_t  = zeros(nx,n+1)
        simulated_jumps_pos_t   = zeros(ny,n)
        simulated_states_pos_fo = zeros(nx,n+1)
        simulated_jumps_pos_fo  = zeros(ny,n)

        simulated_states_base_f  = zeros(nx,n+1)
        simulated_jumps_base_f   = zeros(ny,n)
        simulated_states_base_s  = zeros(nx,n+1)
        simulated_jumps_base_s   = zeros(ny,n)
        simulated_states_base_t  = zeros(nx,n+1)
        simulated_jumps_base_t   = zeros(ny,n)
        simulated_states_base_fo = zeros(nx,n+1)
        simulated_jumps_base_fo  = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)] - soln.hbar
        simulated_states_pos_f[:,1]  .= initial_state + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state

        innovations = randn(size(soln.k,2),n+1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_states_pos_t[:,i]  = soln.hx*simulated_states_pos_t[:,i-1] + hxx*2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1]) + hxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssx*simulated_states_pos_f[:,i-1]
            simulated_states_pos_fo[:,i]  = soln.hx*simulated_states_pos_fo[:,i-1] + hxx*(2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_t[:,i-1]) + kron(simulated_states_pos_s[:,i-1],simulated_states_pos_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_s[:,i-1]) + hssx*simulated_states_pos_s[:,i-1] + hxxxx*kron(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hssss
            simulated_jumps_pos_fo[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]+simulated_states_pos_t[:,i-1]+simulated_states_pos_fo[:,i-1]) + gxx*(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_t[:,i-1])+kron(simulated_states_pos_s[:,i-1],simulated_states_pos_s[:,i-1])) + gxxx*(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1])+3*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_s[:,i-1])) + gssx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]) + gxxxx*kron(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + gssxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + gss + gssss
    
            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_states_base_t[:,i]  = soln.hx*simulated_states_base_t[:,i-1] + hxx*2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1]) + hxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssx*simulated_states_base_f[:,i-1]
            simulated_states_base_fo[:,i]  = soln.hx*simulated_states_base_fo[:,i-1] + hxx*(2*kron(simulated_states_base_f[:,i-1],simulated_states_base_t[:,i-1]) + kron(simulated_states_base_s[:,i-1],simulated_states_base_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_s[:,i-1]) + hssx*simulated_states_base_s[:,i-1] + hxxxx*kron(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hssss
            simulated_jumps_base_fo[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]+simulated_states_base_t[:,i-1]+simulated_states_base_fo[:,i-1]) + gxx*(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_t[:,i-1])+kron(simulated_states_base_s[:,i-1],simulated_states_base_s[:,i-1])) + gxxx*(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1])+3*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_s[:,i-1])) + gssx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]) + gxxxx*kron(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + gssxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + gss + gssss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s + simulated_states_pos_t + simulated_states_pos_fo - simulated_states_base_f - simulated_states_base_s - simulated_states_base_t - simulated_states_base_fo)
        impulses_jumps_pos  .+= (simulated_jumps_pos_fo - simulated_jumps_base_fo)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S;seed = 123456) where {R<:FourthOrderSolutionStoch,S<:Integer,T<:Real}

    if length(innovation_vector) > size(soln.k,2)
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < size(soln.k,2)
        error("Each shock needs an impulse (even if it's zero).")
    end

    Random.seed!(seed)

    nx = length(soln.hbar)
    ny = length(soln.gbar)

    hxx   = (1/2)*soln.hxx
    gxx   = (1/2)*soln.gxx
    hss   = (1/2)*soln.hss
    gss   = (1/2)*soln.gss
    hxxx  = (1/6)*soln.hxxx
    gxxx  = (1/6)*soln.gxxx
    hssx  = (3/6)*soln.hssx
    gssx  = (3/6)*soln.gssx
    hxxxx = (1/24)*soln.hxxxx
    gxxxx = (1/24)*soln.gxxxx
    hssxx = (6/24)*soln.hssxx
    gssxx = (6/24)*soln.gssxx
    hssss = (1/24)*soln.hssss
    gssss = (1/24)*soln.gssss

    impulses_states_pos = zeros(nx,n+1)
    impulses_jumps_pos  = zeros(ny,n)

    for j = 1:reps
        simulated_states_pos_f  = zeros(nx,n+1)
        simulated_jumps_pos_f   = zeros(ny,n)
        simulated_states_pos_s  = zeros(nx,n+1)
        simulated_jumps_pos_s   = zeros(ny,n)
        simulated_states_pos_t  = zeros(nx,n+1)
        simulated_jumps_pos_t   = zeros(ny,n)
        simulated_states_pos_fo = zeros(nx,n+1)
        simulated_jumps_pos_fo  = zeros(ny,n)

        simulated_states_base_f  = zeros(nx,n+1)
        simulated_jumps_base_f   = zeros(ny,n)
        simulated_states_base_s  = zeros(nx,n+1)
        simulated_jumps_base_s   = zeros(ny,n)
        simulated_states_base_t  = zeros(nx,n+1)
        simulated_jumps_base_t   = zeros(ny,n)
        simulated_states_base_fo = zeros(nx,n+1)
        simulated_jumps_base_fo  = zeros(ny,n)

        simulated_states_pos_f[:,1]  .= initial_state - soln.hbar + soln.k*innovation_vector
        simulated_states_base_f[:,1] .= initial_state - soln.hbar

        innovations = randn(size(soln.k,2),n+1)

        @views for i = 2:n+1
            simulated_states_pos_f[:,i]  = soln.hx*simulated_states_pos_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_pos_s[:,i]  = soln.hx*simulated_states_pos_s[:,i-1] + hxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hss
            simulated_states_pos_t[:,i]  = soln.hx*simulated_states_pos_t[:,i-1] + hxx*2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1]) + hxxx*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssx*simulated_states_pos_f[:,i-1]
            simulated_states_pos_fo[:,i]  = soln.hx*simulated_states_pos_fo[:,i-1] + hxx*(2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_t[:,i-1]) + kron(simulated_states_pos_s[:,i-1],simulated_states_pos_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_s[:,i-1]) + hssx*simulated_states_pos_s[:,i-1] + hxxxx*kron(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + hssxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + hssss
            simulated_jumps_pos_fo[:,i-1] = soln.gx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]+simulated_states_pos_t[:,i-1]+simulated_states_pos_fo[:,i-1]) + gxx*(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_s[:,i-1])+2*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_t[:,i-1])+kron(simulated_states_pos_s[:,i-1],simulated_states_pos_s[:,i-1])) + gxxx*(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1])+3*kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_s[:,i-1])) + gssx*(simulated_states_pos_f[:,i-1]+simulated_states_pos_s[:,i-1]) + gxxxx*kron(kron(kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]),simulated_states_pos_f[:,i-1]) + gssxx*kron(simulated_states_pos_f[:,i-1],simulated_states_pos_f[:,i-1]) + gss + gssss
    
            simulated_states_base_f[:,i]  = soln.hx*simulated_states_base_f[:,i-1] + soln.k*innovations[:,i]
            simulated_states_base_s[:,i]  = soln.hx*simulated_states_base_s[:,i-1] + hxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hss
            simulated_states_base_t[:,i]  = soln.hx*simulated_states_base_t[:,i-1] + hxx*2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1]) + hxxx*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssx*simulated_states_base_f[:,i-1]
            simulated_states_base_fo[:,i]  = soln.hx*simulated_states_base_fo[:,i-1] + hxx*(2*kron(simulated_states_base_f[:,i-1],simulated_states_base_t[:,i-1]) + kron(simulated_states_base_s[:,i-1],simulated_states_base_s[:,i-1])) + hxxx*3*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_s[:,i-1]) + hssx*simulated_states_base_s[:,i-1] + hxxxx*kron(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + hssxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + hssss
            simulated_jumps_base_fo[:,i-1] = soln.gx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]+simulated_states_base_t[:,i-1]+simulated_states_base_fo[:,i-1]) + gxx*(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_s[:,i-1])+2*kron(simulated_states_base_f[:,i-1],simulated_states_base_t[:,i-1])+kron(simulated_states_base_s[:,i-1],simulated_states_base_s[:,i-1])) + gxxx*(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1])+3*kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_s[:,i-1])) + gssx*(simulated_states_base_f[:,i-1]+simulated_states_base_s[:,i-1]) + gxxxx*kron(kron(kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]),simulated_states_base_f[:,i-1]) + gssxx*kron(simulated_states_base_f[:,i-1],simulated_states_base_f[:,i-1]) + gss + gssss
        end

        impulses_states_pos .+= (simulated_states_pos_f + simulated_states_pos_s + simulated_states_pos_t + simulated_states_pos_fo - simulated_states_base_f - simulated_states_base_s - simulated_states_base_t - simulated_states_base_fo)
        impulses_jumps_pos  .+= (simulated_jumps_pos_fo - simulated_jumps_base_fo)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:ChebyshevSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    N = ndims(soln.variables[1])

    w = Array{Array{eltype(soln.domain),N},1}(undef,length(soln.variables))
    if soln.node_generator == chebyshev_nodes
        for i = 1:nv
            w[i] = chebyshev_weights(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:nv
            w[i] = chebyshev_weights_extrema(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:nv
            w[i] = chebyshev_weights_extended(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    end

    estimated_steady_state = vec((soln.domain[1,:] + soln.domain[2,:]))/2

    sample = simulate(soln,estimated_steady_state,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)]
        simulated_states_pos[:,1] .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1] .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            for j = 1:nx
                simulated_states_pos[j,i]  = chebyshev_evaluate(w[j],simulated_states_pos[:,i-1],soln.order,soln.domain)
                simulated_states_base[j,i] = chebyshev_evaluate(w[j],simulated_states_base[:,i-1],soln.order,soln.domain)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = chebyshev_evaluate(w[nx+j],simulated_states_pos[:,i-1],soln.order,soln.domain)
                simulated_jumps_base[j,i-1] = chebyshev_evaluate(w[nx+j],simulated_states_base[:,i-1],soln.order,soln.domain)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:ChebyshevSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    N = ndims(soln.variables[1])

    w = Array{Array{eltype(soln.domain),N},1}(undef,length(soln.variables))
    if soln.node_generator == chebyshev_nodes
        for i = 1:nv
            w[i] = chebyshev_weights(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for i = 1:nv
            w[i] = chebyshev_weights_extrema(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for i = 1:nv
            w[i] = chebyshev_weights_extended(soln.variables[i],soln.nodes,soln.order,soln.domain)
        end
    end

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base = zeros(ny,n)

        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            for j = 1:nx
                simulated_states_pos[j,i]  = chebyshev_evaluate(w[j],simulated_states_pos[:,i-1],soln.order,soln.domain)
                simulated_states_base[j,i] = chebyshev_evaluate(w[j],simulated_states_base[:,i-1],soln.order,soln.domain)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = chebyshev_evaluate(w[nx+j],simulated_states_pos[:,i-1],soln.order,soln.domain)
                simulated_jumps_base[j,i-1] = chebyshev_evaluate(w[nx+j],simulated_states_base[:,i-1],soln.order,soln.domain)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:SmolyakSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    w = Array{Array{eltype(soln.domain),1},1}(undef,length(soln.variables))
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nv
        w[i] = smolyak_weights(soln.variables[i],smol_iim)
    end

    estimated_steady_state = vec((soln.domain[1,:] + soln.domain[2,:]))/2

    sample = simulate(soln,estimated_steady_state,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)]
        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            poly_pos  = smolyak_polynomial(simulated_states_pos[:,i-1],soln.multi_index,soln.domain)
            poly_base = smolyak_polynomial(simulated_states_base[:,i-1],soln.multi_index,soln.domain)
            for j = 1:nx
                simulated_states_pos[j,i]  = smolyak_evaluate(w[j],poly_pos)
                simulated_states_base[j,i] = smolyak_evaluate(w[j],poly_base)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = smolyak_evaluate(w[nx+j],poly_pos)
                simulated_jumps_base[j,i-1] = smolyak_evaluate(w[nx+j],poly_base)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:SmolyakSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    w = Array{Array{eltype(soln.domain),1},1}(undef,length(soln.variables))
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)
    
    for i = 1:nv
        w[i] = smolyak_weights(soln.variables[i],smol_iim)
    end

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos  = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base  = zeros(ny,n)

        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            poly_pos  = smolyak_polynomial(simulated_states_pos[:,i-1],soln.multi_index,soln.domain)
            poly_base = smolyak_polynomial(simulated_states_base[:,i-1],soln.multi_index,soln.domain)
            for j = 1:nx
                simulated_states_pos[j,i]  = smolyak_evaluate(w[j],poly_pos)
                simulated_states_base[j,i] = smolyak_evaluate(w[j],poly_base)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = smolyak_evaluate(w[nx+j],poly_pos)
                simulated_jumps_base[j,i-1] = smolyak_evaluate(w[nx+j],poly_base)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:HyperbolicCrossSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    w = Array{Array{eltype(soln.domain),1},1}(undef,length(soln.variables))
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nv
        w[i] = hyperbolic_cross_weights(soln.variables[i],hcross_iim)
    end

    estimated_steady_state = vec((soln.domain[1,:] + soln.domain[2,:]))/2

    sample = simulate(soln,estimated_steady_state,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos  = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base  = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)]
        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            poly_pos  = hyperbolic_cross_polynomial(simulated_states_pos[:,i-1],soln.multi_index,soln.domain)
            poly_base = hyperbolic_cross_polynomial(simulated_states_base[:,i-1],soln.multi_index,soln.domain)
            for j = 1:nx
                simulated_states_pos[j,i]  = hyperbolic_cross_evaluate(w[j],poly_pos)
                simulated_states_base[j,i] = hyperbolic_cross_evaluate(w[j],poly_base)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = hyperbolic_cross_evaluate(w[nx+j],poly_pos)
                simulated_jumps_base[j,i-1] = hyperbolic_cross_evaluate(w[nx+j],poly_base)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:HyperbolicCrossSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    w = Array{Array{eltype(soln.domain),1},1}(undef,length(soln.variables))
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)

    for i = 1:nv
        w[i] = hyperbolic_cross_weights(soln.variables[i],hcross_iim)
    end

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos  = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos  = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base  = zeros(ny,n)

        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            poly_pos  = hyperbolic_cross_polynomial(simulated_states_pos[:,i-1],soln.multi_index,soln.domain)
            poly_base = hyperbolic_cross_polynomial(simulated_states_base[:,i-1],soln.multi_index,soln.domain)
            for j = 1:nx
                simulated_states_pos[j,i]  = hyperbolic_cross_evaluate(w[j],poly_pos)
                simulated_states_base[j,i] = hyperbolic_cross_evaluate(w[j],poly_base)
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = hyperbolic_cross_evaluate(w[nx+j],poly_pos)
                simulated_jumps_base[j,i-1] = hyperbolic_cross_evaluate(w[nx+j],poly_base)
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:PiecewiseLinearSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    estimated_steady_state = vec((soln.domain[1,:] + soln.domain[2,:]))/2

    sample = simulate(soln,estimated_steady_state,5*reps + 100,seed = rand(1:10_000_000))

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base = zeros(ny,n)

        initial_state = sample[1:nx,rand(101:5*reps+100)]
        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            for j = 1:nx
                simulated_states_pos[j,i]  = piecewise_linear_evaluate(soln.variables[j],soln.nodes,simulated_states_pos[:,i-1])
                simulated_states_base[j,i] = piecewise_linear_evaluate(soln.variables[j],soln.nodes,simulated_states_base[:,i-1])
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = piecewise_linear_evaluate(soln.variables[nx+j],soln.nodes,simulated_states_pos[:,i-1])
                simulated_jumps_base[j,i-1] = piecewise_linear_evaluate(soln.variables[nx+j],soln.nodes,simulated_states_base[:,i-1])
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

function impulses(soln::R,n::S,initial_state::Array{T,1},innovation_vector::Array{T,1},reps::S; seed = 123456) where {R<:PiecewiseLinearSolutionStoch,S<:Integer,T<:Real}

    Random.seed!(seed)

    nv = length(soln.variables)
    nx = size(soln.domain,2)
    ns = size(soln.k,2)
    ny = nv - nx

    if length(innovation_vector) > ns
        error("There are more innovations than shocks.")
    elseif length(innovation_vector) < ns
        error("Each shock needs an impulse (even if it's zero).")
    end

    impulses_states_pos = zeros(nx,n + 1)
    impulses_jumps_pos = zeros(ny,n)

    for l = 1:reps
        simulated_states_pos = zeros(nx,n + 1)
        simulated_jumps_pos = zeros(ny,n)

        simulated_states_base = zeros(nx,n + 1)
        simulated_jumps_base = zeros(ny,n)

        simulated_states_pos[:,1]    .= initial_state
        simulated_states_pos[1:ns,1] .+= soln.k*innovation_vector
        simulated_states_base[:,1]   .= initial_state

        innovations = randn(size(soln.k,2),n + 1)

        @views for i = 2:n+1
            for j = 1:nx
                simulated_states_pos[j,i]  = piecewise_linear_evaluate(soln.variables[j],soln.nodes,simulated_states_pos[:,i-1])
                simulated_states_base[j,i] = piecewise_linear_evaluate(soln.variables[j],soln.nodes,simulated_states_base[:,i-1])
            end
            simulated_states_pos[1:ns,i]  .+= soln.k*innovations[:,i]
            simulated_states_base[1:ns,i] .+= soln.k*innovations[:,i]
            for j = 1:ny
                simulated_jumps_pos[j,i-1]  = piecewise_linear_evaluate(soln.variables[nx+j],soln.nodes,simulated_states_pos[:,i-1])
                simulated_jumps_base[j,i-1] = piecewise_linear_evaluate(soln.variables[nx+j],soln.nodes,simulated_states_base[:,i-1])
            end
        end

        impulses_states_pos .+= (simulated_states_pos - simulated_states_base)
        impulses_jumps_pos  .+= (simulated_jumps_pos - simulated_jumps_base)

    end

    impulses_states_pos = impulses_states_pos/reps
    impulses_jumps_pos  = impulses_jumps_pos/reps

    return [impulses_states_pos[:,1:n]; impulses_jumps_pos]

end

##################### Checking accuracy ####################

"""
Returns the positions in a projection solution's variables (states, then jumps) of the variables
whose derivatives the deriv{} terms take; derivs_num numbers the jumps first, then the states.

Internal function; not exposed to users.
"""
function solution_variable_positions(derivs_num::Array{S,1},nx::S,ny::S) where {S<:Integer}

    positions = zeros(S,length(derivs_num))
    for k in eachindex(derivs_num)
        if derivs_num[k] <= ny # A jump
            positions[k] = nx + derivs_num[k]
        else                   # The lead of a state
            positions[k] = derivs_num[k] - ny
        end
    end

    return positions

end

"""
Returns a function of the state that evaluates a model's deriv{} terms using a solution's own
derivatives, those of its decision rules (or, for the lead of a state, of its state transition)
with respect to the states.  Perturbation solutions are differentiated exactly; projection
solutions use the derivative functions that the projection solvers use.

Internal function; not exposed to users.
"""
function solution_derivatives(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:PerturbationSolution,S<:Integer}

    (c0,c1,c2,c3) = derivative_coefficients(soln,derivs_num,derivs_den)

    function create_derivatives(state::AbstractArray{T,1}) where {T<:Real}

        d = derivative_polynomial(c0,c1,c2,c3,state - soln.hbar)

        return d

    end

    return create_derivatives

end

function solution_derivatives(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:Union{ChebyshevSolutionDet,ChebyshevSolutionStoch},S<:Integer}

    nx = length(soln.nodes)
    ny = length(soln.variables) - nx
    nd = length(derivs_num)

    T = eltype(soln.variables[1])

    positions = solution_variable_positions(derivs_num,nx,ny)

    w = Array{Array{T,nx},1}(undef,nd)
    if soln.node_generator == chebyshev_nodes
        for k = 1:nd
            w[k] = chebyshev_weights(soln.variables[positions[k]],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extrema
        for k = 1:nd
            w[k] = chebyshev_weights_extrema(soln.variables[positions[k]],soln.nodes,soln.order,soln.domain)
        end
    elseif soln.node_generator == chebyshev_extended
        for k = 1:nd
            w[k] = chebyshev_weights_extended(soln.variables[positions[k]],soln.nodes,soln.order,soln.domain)
        end
    end

    function create_derivatives(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        d = zeros(nd)
        for k = 1:nd
            d[k] = chebyshev_derivative(w[k],state,derivs_den[k],soln.order,soln.domain)
        end

        return d

    end

    return create_derivatives

end

function solution_derivatives(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:Union{SmolyakSolutionDet,SmolyakSolutionStoch},S<:Integer}

    nx = size(soln.grid,2)
    ny = length(soln.variables) - nx
    nd = length(derivs_num)

    T = eltype(soln.variables[1])

    positions = solution_variable_positions(derivs_num,nx,ny)

    w        = Array{Array{T,1},1}(undef,nd)
    smol_iim = smolyak_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)
    for k = 1:nd
        w[k] = smolyak_weights(soln.variables[positions[k]],smol_iim)
    end

    function create_derivatives(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        d = zeros(nd)
        for k = 1:nd
            d[k] = smolyak_derivative(w[k],state,soln.multi_index,soln.domain,derivs_den[k])
        end

        return d

    end

    return create_derivatives

end

function solution_derivatives(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:Union{HyperbolicCrossSolutionDet,HyperbolicCrossSolutionStoch},S<:Integer}

    nx = size(soln.grid,2)
    ny = length(soln.variables) - nx
    nd = length(derivs_num)

    T = eltype(soln.variables[1])

    positions = solution_variable_positions(derivs_num,nx,ny)

    w          = Array{Array{T,1},1}(undef,nd)
    hcross_iim = hyperbolic_cross_inverse_interpolation_matrix(soln.grid,soln.multi_index,soln.domain)
    for k = 1:nd
        w[k] = hyperbolic_cross_weights(soln.variables[positions[k]],hcross_iim)
    end

    function create_derivatives(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        d = zeros(nd)
        for k = 1:nd
            d[k] = hyperbolic_cross_derivative(w[k],state,soln.multi_index,soln.domain,derivs_den[k])
        end

        return d

    end

    return create_derivatives

end

function solution_derivatives(soln::R,derivs_num::Array{S,1},derivs_den::Array{S,1}) where {R<:Union{PiecewiseLinearSolutionDet,PiecewiseLinearSolutionStoch},S<:Integer}

    nx = length(soln.nodes)
    ny = length(soln.variables) - nx
    nd = length(derivs_num)

    positions = solution_variable_positions(derivs_num,nx,ny)

    function create_derivatives(state::AbstractArray{T,1}) where {T<:AbstractFloat}

        d = zeros(nd)
        for k = 1:nd
            d[k] = piecewise_linear_derivative(soln.variables[positions[k]],soln.nodes,state,derivs_den[k])
        end

        return d

    end

    return create_derivatives

end

"""
Returns a function of the state that evaluates a model's deriv{} terms from a solution (see
solution_derivatives()), whose values the dynamic equations take after the variables and shocks.
For a model without deriv{} terms the function returns an empty vector.

Internal function; not exposed to users.
"""
function derivative_terms(model::REModel,soln::R) where {R<:ModelSolution}

    function create_no_derivatives(state::AbstractArray{T,1}) where {T<:Real}

        d = zeros(T,0)

        return d

    end

    if hasproperty(model,:derivs_approximated_num) && isempty(model.derivs_approximated_num) == false
        terms = solution_derivatives(soln,model.derivs_approximated_num,model.derivs_approximated_den)
    else
        terms = create_no_derivatives
    end

    return terms

end

"""
Returns the equations whose errors euler_errors() reports: those with expectations of jumps,
together with those containing deriv{} terms.

Internal function; not exposed to users.
"""
function accuracy_equations(model::REModel)

    if hasproperty(model,:eqns_with_derivs)
        eqns = sort(unique([model.eqns_approximated; model.eqns_with_derivs]))
    else
        eqns = model.eqns_approximated
    end

    return eqns

end

"""
Computes the predicted outcomes from two solutions at a set of random states and reports the largest
absolute difference for each jump variable.

Signature
=========
```
model_diff = compare_solutions(solna,solnb,domain,n,seed)
model_diff = compare_solutions(solna,solnb,domain,n)
```
"""
function compare_solutions(solna::R1,solnb::R2,domain::Array{T,2},n::S,seed::S = 123456) where {T<:Real,S<:Integer,R1<:ModelSolution,R2<:ModelSolution}

    if typeof(solna) <: PerturbationSolution && typeof(solnb) <: PerturbationSolution
        if length(solna.gbar) != length(solnb.gbar) || length(solna.hbar) != length(solnb.hbar)
            error("The solutions are not of the same model.")
        end
        nx = length(solna.hbar)
        ny = length(solna.gbar)
        sup_errors = zeros(ny)
    elseif typeof(solna) <: PerturbationSolution && typeof(solnb) <: ProjectionSolution
        if length(solna.hbar) != size(solnb.domain,2) || length(solna.gbar) != length(solnb.variables) - size(solnb.domain,2)
            error("The solutions are not of the same model.")
        end
        nx = length(solna.hbar)
        ny = length(solna.gbar)
        sup_errors = zeros(ny)
    elseif typeof(solna) <: ProjectionSolution && typeof(solnb) <: PerturbationSolution
        if length(solnb.hbar) != size(solna.domain,2) || length(solnb.gbar) != length(solna.variables) - size(solna.domain,2)
            error("The solutions are not of the same model.")
        end
        nx = length(solnb.hbar)
        ny = length(solnb.gbar)
        sup_errors = zeros(ny)
    else
        if size(solna.domain) != size(solnb.domain) || length(solna.variables) != length(solnb.variables)
            error("The solutions are not of the same model.")
        end
        nx = size(solna.domain,2)
        ny = length(solna.variables) - nx
        sup_errors = zeros(ny)
    end

    eqma = state_space_eqm(solna)
    eqmb = state_space_eqm(solnb)

    Random.seed!(seed)

    state = domain[2,:] .+ rand(nx,n) .* (domain[1,:] - domain[2,:])
    varsa = zeros(ny,n)
    varsb = zeros(ny,n)
    for i = 1:n
        varsa[:,i] .= eqma.g(state[:,i])
        varsb[:,i] .= eqmb.g(state[:,i])
    end
    for j = 1:ny
        sup_errors[j] = maximum(abs,varsa[j,:] - varsb[j,:])
    end

    return sup_errors

end

"""
Computes the Euler-equation errors associated with each approximated equation in the model.  For
a model with deriv{} terms (generalized Euler equations) the errors are also reported for the
equations containing those terms, which are evaluated using the derivatives of the solution's own
decision rules; the rows of the errors follow the order of the equations.

The function returns the Euler errors and the states in which those errors were computed.

Signatures
==========
```
errors, states = euler_errors(model,soln,domain,npoints,seed)
errors, states = euler_errors(model,soln,domain,npoints)
errors, states = euler_errors(model,soln,npoints,seed)
errors, states = euler_errors(model,soln,npoints)
```

The first two signatures are used for perturbation solutions, the third and fourth for projection solutions.
"""
function euler_errors(model::Union{REModelLinear,REModelPert,REModelAny},soln::R,domain::Union{Array{T,2},Array{T,1}},npoints::S,seed::S = 123456) where {S<:Integer,T<:AbstractFloat,R<:PerturbationSolutionDet}

    nx = model.number_states
    ny = model.number_jumps

    f = zeros(nx+ny)

    dynamics = state_space_eqm(soln)

    derivs = derivative_terms(model,soln)
    eqns   = accuracy_equations(model)

    euler_errors = zeros(length(eqns),npoints)

    Random.seed!(seed)
    states = domain[2,:] .+ rand(nx,npoints) .* (domain[1,:] - domain[2,:])

    @views for i = 1:npoints
        point = [states[:,i]; dynamics.g(states[:,i]); dynamics.h(states[:,i]); dynamics.gh(states[:,i]); derivs(states[:,i])]
        f .= model.dynamic_function(point)
        euler_errors[:,i] .= f[eqns]
    end

    return euler_errors, states

end

function euler_errors(model::Union{REModelLinear,REModelPert,REModelAny},soln::R,domain::Union{Array{T,2},Array{T,1}},npoints::S,seed::S = 123456) where {S<:Integer,T<:AbstractFloat,R<:PerturbationSolutionStoch}

    nx = model.number_states
    ny = model.number_jumps
    ns = model.number_shocks

    shocks = zeros(ns)
    
    f = zeros(nx+ny)

    dynamics = state_space_eqm(soln)

    derivs = derivative_terms(model,soln)
    eqns   = accuracy_equations(model)

    euler_errors = zeros(length(eqns),npoints)

    Random.seed!(seed)
    states = domain[2,:] .+ rand(nx,npoints) .* (domain[1,:] - domain[2,:])

    @views for i = 1:npoints
        point = [states[:,i]; dynamics.g(states[:,i]); dynamics.h(states[:,i],shocks); dynamics.gh(states[:,i]); shocks; derivs(states[:,i])]
        f .= model.dynamic_function(point)
        euler_errors[:,i] .= f[eqns]
    end

    return euler_errors, states

end

function euler_errors(model::Union{REModelLinear,REModelPert,REModelAny},soln::R,npoints::S,seed::S = 123456) where {S<:Integer,R<:PerturbationSolutionStoch}

    nx = model.number_states
    ny = model.number_jumps
    ns = model.number_shocks

    shocks = zeros(ns)
    
    f = zeros(nx+ny)

    dynamics = state_space_eqm(soln)

    derivs = derivative_terms(model,soln)
    eqns   = accuracy_equations(model)

    euler_errors = zeros(length(eqns),npoints)

    if typeof(soln) <: FirstOrderSolutionStoch
        state_vars,jump_vars = compute_variances(soln)
        domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
    else
        soln_fo = FirstOrderSolutionStoch(soln.hbar,soln.hx,soln.k,soln.gbar,soln.gx,soln.sigma,soln.grc,soln.soln_type)
        state_vars,jump_vars = compute_variances(soln_fo)
        domain = Matrix([soln.hbar + 3*sqrt.(diag(state_vars)) soln.hbar - 3*sqrt.(diag(state_vars))]')   # dimension are 2*nx
    end

    Random.seed!(seed)
    states = domain[2,:] .+ rand(nx,npoints) .* (domain[1,:] - domain[2,:])

    @views for i = 1:npoints
        point = [states[:,i]; dynamics.g(states[:,i]); dynamics.h(states[:,i],shocks); dynamics.gh(states[:,i]); shocks; derivs(states[:,i])]
        f .= model.dynamic_function(point)
        euler_errors[:,i] .= f[eqns]
    end

    return euler_errors, states

end

function euler_errors(model::Union{REModelProj,REModelAny},soln::R,npoints::S,seed::S = 123456) where {S<:Integer,R<:ProjectionSolutionDet}

    nx = model.number_states
    ny = model.number_jumps

    f = zeros(nx+ny)

    dynamics = state_space_eqm(soln)

    derivs = derivative_terms(model,soln)
    eqns   = accuracy_equations(model)

    euler_errors = zeros(length(eqns),npoints)

    Random.seed!(seed)
    states = soln.domain[2,:] .+ rand(nx,npoints).*(soln.domain[1,:] - soln.domain[2,:])

    @views for i = 1:npoints
        point = [states[:,i]; dynamics.g(states[:,i]); dynamics.h(states[:,i]); dynamics.gh(states[:,i]); derivs(states[:,i])]
        f .= model.dynamic_function(point)
        euler_errors[:,i] .= f[eqns]
    end

    return euler_errors, states

end

function euler_errors(model::Union{REModelProj,REModelAny},soln::R,npoints::S,seed::S = 123456) where {S<:Integer,R<:ProjectionSolutionStoch}

    nx = model.number_states
    ny = model.number_jumps
    ns = model.number_shocks

    shocks = zeros(ns)
    
    f = zeros(nx+ny)

    dynamics = state_space_eqm(soln)

    derivs = derivative_terms(model,soln)
    eqns   = accuracy_equations(model)

    euler_errors = zeros(length(eqns),npoints)

    Random.seed!(seed)
    states = soln.domain[2,:] .+ rand(nx,npoints).*(soln.domain[1,:] - soln.domain[2,:])

    @views for i = 1:npoints
        point = [states[:,i]; dynamics.g(states[:,i]); dynamics.h(states[:,i],shocks); dynamics.gh(states[:,i]); shocks; derivs(states[:,i])]
        f .= model.dynamic_function(point)
        euler_errors[:,i] .= f[eqns]
    end

    return euler_errors, states

end

"""
Implements a simple version of the Den Haan and Marcet (1994) test of numerical accuracy.

The implementation is based on the mean residual.

Performs 1000 tests and returns the 1%, 5%, 10% test statistics and the number of degrees of freedom.

The test uses the equations with expectations of jumps.  Any deriv{} terms (generalized Euler
equations) are evaluated using the derivatives of the solution's own decision rules.

Signature
=========
```
dhm = den_haan_marcet(model,soln,steady_state,seed)
dhm = den_haan_marcet(model,soln,steady_state)
```
"""
function den_haan_marcet(model::REModel,soln::R,steady_state::Array{T,1},seed::S = 123456) where {T<:AbstractFloat,S<:Integer,R<:Union{PerturbationSolutionStoch,ProjectionSolutionStoch}}

    nv = model.number_variables
    nx = model.number_states
    ns = model.number_shocks

    derivs = derivative_terms(model,soln)

    num_approx_eqns = length(model.eqns_approximated)

    shocks         = zeros(ns)
    f              = Array{T,1}(undef,nv)

    sim_length       = 3_500
    retained_length  = 3_000
    discarded_length = 500

    simulated_data = Array{T,2}(undef,nv,retained_length+1)

    num_tests = 1_000
    dhm_statistics = zeros(num_tests)

    Random.seed!(seed)
    for i = 1:num_tests
        random_seed = rand(1:10_000_000)
        errors  = zeros(num_approx_eqns)
        weights = zeros(num_approx_eqns,num_approx_eqns)
        simulated_data .= simulate(soln,steady_state[1:nx],sim_length+1,seed = random_seed)[:,(discarded_length+1):end]
        @views for j = 1:retained_length
            point = [simulated_data[:,j]; simulated_data[:,j+1]; shocks; derivs(simulated_data[1:nx,j])]
            f .= model.dynamic_function(point)
            errors  .+= f[model.eqns_approximated]
            weights .+= f[model.eqns_approximated]*f[model.eqns_approximated]'
        end
        dhm_statistics[i] = (errors'/weights)*errors
    end

    sort!(dhm_statistics,rev=true)

    dhm_stat = DenHaanMarcetStatistic(dhm_statistics[11],dhm_statistics[51],dhm_statistics[101],num_approx_eqns)

    return dhm_stat

end

###################### Functions for prior analysis ############################

"""
Returns the steady state of `model` computed from the initialization `x`, or nothing if the
computation fails or does not converge.  Newton steps from a distant initialization can leave the
domain of the model's equations (a negative capital stock raised to a power, say), so a
DomainError, or a non-finite value of the equations, counts as a failure.

Internal function; not exposed to users.
"""
function draw_steady_state(model::REModel,x::Array{T,1},tol::T,maxiters::S) where {T<:Real,S<:Integer}

    try
        nlsoln = compute_steady_state(model,x,tol,maxiters)
        if converged(nlsoln) == true && all(isfinite,nlsoln.zero) == true
            return nlsoln.zero
        else
            return nothing
        end
    catch e
        if typeof(e) <: Union{NLsolve.IsFiniteException,DomainError}
            return nothing
        else
            rethrow(e)
        end
    end

end

"""
Returns the solution scheme for one parameter draw in prior_analysis().  The steady state of a
perturbation scheme is part of the solution, so it is recomputed for the draw's parameters,
starting from the scheme's steady state and, if that fails, from the previous draw's steady
state, `previous`.  Projection schemes, whose steady state is only an initial guess, and
perturbation schemes for models with deriv{} terms, whose solvers compute the steady state along
with the solution, are returned unchanged.

Internal function; not exposed to users.
"""
function prior_analysis_scheme(model::REModel,scheme::SolutionScheme,previous::Array{T,1},tol::T,maxiters::S,draw::S) where {T<:Real,S<:Integer}

    return scheme

end

function prior_analysis_scheme(model::REModel,scheme::PerturbationScheme,previous::Array{T,1},tol::T,maxiters::S,draw::S) where {T<:Real,S<:Integer}

    if hasproperty(model,:derivs_approximated_num) && isempty(model.derivs_approximated_num) == false
        return scheme
    end

    steady_state = draw_steady_state(model,scheme.steady_state,tol,maxiters)
    if typeof(steady_state) <: Nothing
        steady_state = draw_steady_state(model,previous,tol,maxiters)
    end
    if typeof(steady_state) <: Nothing
        error("The steady state did not converge for parameter draw $draw.  Give the scheme a better steady state, or change steady_state_tol or steady_state_maxiters.")
    end

    new_scheme = PerturbationScheme(steady_state,scheme.cutoff,scheme.order)

    return new_scheme

end

"""
Returns the steady state that the next draw falls back on in prior_analysis().

Internal function; not exposed to users.
"""
function prior_analysis_previous(scheme::SolutionScheme,previous::Array{T,1}) where {T<:Real}

    return previous

end

function prior_analysis_previous(scheme::PerturbationScheme,previous::Array{T,1}) where {T<:Real}

    return scheme.steady_state

end

"""
Returns the initialization of the steady state that prior_analysis() falls back on for the first
draw.

Internal function; not exposed to users.
"""
function prior_analysis_initial(scheme::SolutionScheme)

    return zeros(0)

end

function prior_analysis_initial(scheme::PerturbationScheme)

    return scheme.steady_state

end

"""
Prior analysis solves a model multiple times, seting model parameters either by sampling from a prior or by taking parameters from a supplied matrix.

With a perturbation scheme the steady state is recomputed for each draw's parameters, starting
from the scheme's steady state (and, if that fails, from the previous draw's steady state), with
tolerance `steady_state_tol` and at most `steady_state_maxiters` iterations; an error is raised
if it does not converge.  For models with deriv{} terms the perturbation solvers compute the
steady state themselves, from the scheme's steady state.  A projection scheme is used unchanged
for every draw: its initial guess starts the iterations, and its domain must cover the draws.

Signatures
==========
```
solutions, param_draws = prior_analysis(prior,model,scheme,Ndraws,seed)
solutions, param_draws = prior_analysis(prior,model,scheme,Ndraws)
solutions, params      = prior_analysis(params,model,scheme)
solutions, param_draws = prior_analysis(prior,model,soln,scheme,Ndraws,seed)
solutions, param_draws = prior_analysis(prior,model,soln,scheme,Ndraws)
solutions, params      = prior_analysis(params,model,soln,scheme)
solutions, param_draws = prior_analysis(prior,model,scheme,Ndraws,seed,steady_state_tol = tol,steady_state_maxiters = maxiters)
```

Each row of `param_draws` (or `params`) holds the parameter values used for the corresponding
solution, ordered as in the model's unassigned_parameters.
"""
function prior_analysis(prior::Prior,mod::REModelPartial,scheme::SolutionScheme,Ndraws::S,seed::S = 123456; steady_state_tol = 1e-12, steady_state_maxiters = 100) where {S <: Integer}

    if Ndraws < 1
        error("Ndraws must be at least 1.")
    end

    #if  typeof(scheme) <: PerturbationScheme
    #    solutions = Array{PerturbationSolution,1}(undef,Ndraws)
    #else
    #    solutions = Array{ProjectionSolution,1}(undef,Ndraws)
    #end

    param_draws = zeros(Ndraws,length(prior.dists))

    Random.seed!(seed)
    
    param_draw        = [rand.(prior.dists)...]
    new_mod           = assign_parameters(mod,param_draw)
    draw_scheme       = prior_analysis_scheme(new_mod,scheme,prior_analysis_initial(scheme),float(steady_state_tol),steady_state_maxiters,1)
    soln              = solve_model(new_mod,draw_scheme)
    param_draws[1,:] .= param_draw
    previous          = prior_analysis_previous(draw_scheme,prior_analysis_initial(scheme))

    solutions    = Array{typeof(soln),1}(undef,Ndraws)
    solutions[1] = soln

    for i in 2:Ndraws

        param_draw        = [rand.(prior.dists)...]
        new_mod           = assign_parameters(mod,param_draw)
        draw_scheme       = prior_analysis_scheme(new_mod,scheme,previous,float(steady_state_tol),steady_state_maxiters,i)
        solutions[i]      = solve_model(new_mod,draw_scheme)
        param_draws[i,:] .= param_draw
        previous          = prior_analysis_previous(draw_scheme,previous)

    end

    return solutions, param_draws

end

function prior_analysis(prior::Prior,mod::REModelPartial,soln::R,scheme::SolutionScheme,Ndraws::S,seed::S = 123456; steady_state_tol = 1e-12, steady_state_maxiters = 100) where {S <: Integer, R <: ModelSolution}

    if Ndraws < 1
        error("Ndraws must be at least 1.")
    end

    param_draws = zeros(Ndraws,length(prior.dists))
    
    Random.seed!(seed)

    param_draw        = [rand.(prior.dists)...]
    new_mod           = assign_parameters(mod,param_draw)
    draw_scheme       = prior_analysis_scheme(new_mod,scheme,prior_analysis_initial(scheme),float(steady_state_tol),steady_state_maxiters,1)
    first_soln        = solve_model(new_mod,soln,draw_scheme)
    param_draws[1,:] .= param_draw
    previous          = prior_analysis_previous(draw_scheme,prior_analysis_initial(scheme))

    solutions    = Array{typeof(first_soln),1}(undef,Ndraws)
    solutions[1] = first_soln

    for i in 2:Ndraws

        param_draw        = [rand.(prior.dists)...]
        new_mod           = assign_parameters(mod,param_draw)
        draw_scheme       = prior_analysis_scheme(new_mod,scheme,previous,float(steady_state_tol),steady_state_maxiters,i)
        solutions[i]      = solve_model(new_mod,soln,draw_scheme)
        param_draws[i,:] .= param_draw
        previous          = prior_analysis_previous(draw_scheme,previous)

    end

    return solutions, param_draws

end

function prior_analysis(params::Array{T,2},mod::REModelPartial,scheme::SolutionScheme; steady_state_tol = 1e-12, steady_state_maxiters = 100) where {T <: AbstractFloat}

    Ndraws = size(params,1)

    if Ndraws < 1
        error("params must have at least one row.")
    end

    #if typeof(scheme) <: PerturbationScheme
    #    solutions = Array{PerturbationSolution,1}(undef,Ndraws)
    #else
    #    solutions = Array{ProjectionSolution,1}(undef,Ndraws)
    #end

    new_mod           = assign_parameters(mod,params[1,:])
    draw_scheme       = prior_analysis_scheme(new_mod,scheme,prior_analysis_initial(scheme),float(steady_state_tol),steady_state_maxiters,1)
    soln              = solve_model(new_mod,draw_scheme)
    previous          = prior_analysis_previous(draw_scheme,prior_analysis_initial(scheme))

    solutions    = Array{typeof(soln),1}(undef,Ndraws)
    solutions[1] = soln

    for i in 2:Ndraws

        new_mod      = assign_parameters(mod,params[i,:])
        draw_scheme  = prior_analysis_scheme(new_mod,scheme,previous,float(steady_state_tol),steady_state_maxiters,i)
        solutions[i] = solve_model(new_mod,draw_scheme)
        previous     = prior_analysis_previous(draw_scheme,previous)

    end

    return solutions, params

end

function prior_analysis(params::Array{T,2},mod::REModelPartial,soln::R,scheme::SolutionScheme; steady_state_tol = 1e-12, steady_state_maxiters = 100) where {T <: AbstractFloat, R <: ModelSolution}

    Ndraws = size(params,1)

    if Ndraws < 1
        error("params must have at least one row.")
    end

    new_mod     = assign_parameters(mod,params[1,:])
    draw_scheme = prior_analysis_scheme(new_mod,scheme,prior_analysis_initial(scheme),float(steady_state_tol),steady_state_maxiters,1)
    first_soln  = solve_model(new_mod,soln,draw_scheme)
    previous    = prior_analysis_previous(draw_scheme,prior_analysis_initial(scheme))

    solutions    = Array{typeof(first_soln),1}(undef,Ndraws)
    solutions[1] = first_soln

    for i in 2:Ndraws

        new_mod      = assign_parameters(mod,params[i,:])
        draw_scheme  = prior_analysis_scheme(new_mod,scheme,previous,float(steady_state_tol),steady_state_maxiters,i)
        solutions[i] = solve_model(new_mod,soln,draw_scheme)
        previous     = prior_analysis_previous(draw_scheme,previous)

    end

    return solutions, params

end
