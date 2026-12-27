########################## Auxiliary functions #############################

"""
Creates identity matrix.

Internal function; not exposed to users.
"""
function eye(tpe::Type,n::S) where {S<:Integer}

    if tpe <: Number

        return Matrix{tpe}(I,n,n)

    end

end

eye(n::Integer) = eye(Float64,n::Integer)

"""
Computes the matrix-trace as defined by Gomme and Klein (2011)

Internal function; not exposed to users.
"""
function tracem(x::Array{T,2}) where {T<:Real}

    (n1,n2) = size(x)

    if n1 == 0 # No blocks to trace (as for the jumps of a model without jumps)
        return zeros(T,0,1)
    end

    if n1 == n2 # Matrix is square

        y = reshape([tr(x)],1,1)

        return y

    elseif n1 >= n2 # Matrix is skinny

        m = div(n1,n2)
        y = Array{T,2}(undef,m,1)  # We want this to be a 2-d array for subsequent matrix multiplication

        @inbounds for i = 1:m
            @views y[i,1] = tr(x[(n2*(i-1)+1):i*n2,1:n2])
        end

        return y

    else # Matrix is fat

        m = div(n2,n1)
        y = Array{T,2}(undef,1,m)  # We want this to be a 2-d array for subsequent matrix multiplication

        @inbounds for i = 1:m
            @views y[1,i] = tr(x[1:n1,(n1*(i-1)+1):i*n1])
        end

        return y

    end

end

"""
Efficiently computes (a ⊗ b) × v where a and b are matrices and v is a vector.

Internal function; not exposed to users.
"""
function kron_prod_times_vector(a::AbstractArray{T,2},b::AbstractArray{T,2},v::AbstractArray{T,1}) where {T<:Real}

    (n1, n2) = size(a)
    (n3, n4) = size(b)
    n5 = length(v)

    if n5 != n2*n4
        error("a, b, and v do not have the correct sizes.")
    end

    p = vec(b*reshape(v,n4,n2)*a')

    return p

end

"""
Efficiently computes v × (a ⊗ b) where a and b are matrices and v is a vector.

Internal function; not exposed to users.
"""
function vector_times_kron_prod(v::AbstractArray{T,1},a::AbstractArray{T,2},b::AbstractArray{T,2}) where {T<:Real}

    p = Matrix(kron_prod_times_vector(a',b',v)')

    return p

end

"""
Efficiently computes (a ⊗ b) × v where a and b and v are conformable matrices.

Internal function; not exposed to users.
"""
function kron_prod_times_matrix(a::AbstractArray{T,2},b::AbstractArray{T,2},v::AbstractArray{T,2}) where {T<:Real}

    (n1, n2) = size(a)
    (n3, n4) = size(b)
    (n5, n6) = size(v)

    if n5 != n2*n4
        error("a, b, and v do not have the correct sizes.")
    end

    p = zeros(n1*n3,n6)
    for i = 1:n6
        @views p[:,i] = kron_prod_times_vector(a,b,v[:,i])
    end

    return p

end

"""
Efficiently computes v × (a ⊗ b) where a and b and v are conformable matrices.

Internal function; not exposed to users.
"""
function matrix_times_kron_prod(v::AbstractArray{T,2},a::AbstractArray{T,2},b::AbstractArray{T,2}) where {T<:Real}

    p = Matrix(kron_prod_times_matrix(a',b',v')')

    return p

end

"""
Efficiently computes (a ⊗ b ⊗ c) × v where a, b, and c are matrices and v is a vector.

Internal function (not actually used); not exposed to users.
"""
function kron_prod_times_vector(a::AbstractArray{T,2},b::AbstractArray{T,2},c::AbstractArray{T,2},v::AbstractArray{T,1}) where {T<:Real}

    (n1, n2) = size(a)
    (n3, n4) = size(b)
    (n5, n6) = size(c)
    n7 = length(v)

    if n7 != n2* n4*n6
        error("a, b, c, and v do not have the correct sizes.")
    end

    v_tilda = reshape(v,n4*n6,n2)*a'
    p = vec(kron_prod_times_matrix(b,c,v_tilda))

    return p

end

"""
Efficiently computes v × (a ⊗ b ⊗ c) where a, b, and c # are matrices and v is a vector.

Internal function (not actually used); not exposed to users.
"""
function vector_times_kron_prod(v::AbstractArray{T,1},a::AbstractArray{T,2},b::AbstractArray{T,2},c::AbstractArray{T,2}) where {T<:Real}


    product = Matrix(kron_prod_times_vector(a',b',c',v)')

    return product

end

"""
Efficiently computes (a ⊗ b ⊗ c) × v where a, b, c and v are comformable matrices.

Internal function; not exposed to users.
"""
function kron_prod_times_matrix(a::AbstractArray{T,2},b::AbstractArray{T,2},c::AbstractArray{T,2},v::AbstractArray{T,2}) where {T<:Real}

    (n1, n2) = size(a)
    (n3, n4) = size(b)
    (n5, n6) = size(c)
    (n7, n8) = size(v)

    if n7 != n2*n4*n6
        error("a, b, c, and v do not have the correct sizes.")
    end

    p = zeros(n1*n3*n5,n8)
    for i = 1:n8
        @views v_tilda = reshape(v[:,i],n4*n6,n2)*a'
        p[:,i] .= vec(kron_prod_times_matrix(b,c,v_tilda))
    end

    return p

end

"""
Efficiently computes v × (a ⊗ b ⊗ c) where a, b, c and v are comformable matrices.

Internal function; not exposed to users.
"""
function matrix_times_kron_prod(v::AbstractArray{T,2},a::AbstractArray{T,2},b::AbstractArray{T,2},c::AbstractArray{T,2}) where {T<:Real}

    p = Matrix(kron_prod_times_matrix(a',b',c',v')')

    return p

end

"""
Efficiently computes (q1 ⊗ q2 ⊗ q3 ⊗ ... ⊗ qN) × v where the matrices in q and v are comformable.

Internal function; not exposed to users.
"""
function kron_prod_times_matrix(q::Array{Array{T,2},1},v::Array{T,2}) where {T<:Real}

    qnr = size.(q,1)
    qnc = size.(q,2)

    (vnr, vnc) = size(v)

    if vnr != prod(qnc)
        error("Matrices are not conformable.")
    end

    if length(q) == 2
        p = kron_prod_times_matrix(q[1],q[2],v)
        return p
    else
        p = zeros(prod(qnr),vnc)
        for i = 1:vnc
            @views v_tilda = reshape(v[:,i],prod(qnc[2:end]),qnc[1])*q[1]'
            p[:,i] .= vec(kron_prod_times_matrix(q[2:end],v_tilda))
        end
        return p
    end

end

"""
Efficiently computes v × (q1 ⊗ q2 ⊗ q3 ⊗ ... ⊗ qN) where the matrices in q and v are comformable.

Internal function; not exposed to users.
"""
function matrix_times_kron_prod(v::Array{T,2},q::Array{Array{T,2},1}) where {T<:Real}

    p = Matrix(kron_prod_times_matrix(reshape(Matrix.(q'),length(q)),Matrix(v'))')
    return p

end

"""
Uses the Hessenberg-Schur method to find the bounded solution of the
discrete Sylvester equation:

      X + A*X*B = C

Based on Golub, Nash, and Van Loan (1979).

Internal function; not exposed to users.
"""
function dsylvester(a::AbstractArray{T,2},b::AbstractArray{T,2},c::Union{AbstractArray{T,1},AbstractArray{T,2}}) where {T<:Real}

    n = size(a,1)
    m = size(b,1)
    x = zeros(size(c))

    (s, u) = schur(Matrix(b'))
    (v, t) = hessenberg(a)

    c = v'*c*u

    j = m
    while j > 0
        j1 = j
        if j == 1
            block_size = 1
        elseif isequal(s[j,j-1],0.0) == false
            block_size = 2
            j -= 1
        else
            block_size = 1
        end
        @views ajj = kron(s[j:j1,j:j1],t) + I
        @views rhs = vec(c[:,j:j1])
        if j1 < m
            @views rhs2 = t*(x[:,(j+1):m]*s[j:j1,(j+1):m]')
            rhs -= vec(rhs2)
        end
        w = ajj\rhs
        @views x[:,j] = w[1:n]
        if block_size == 2
            @views x[:,j1] = w[(n+1):2*n]
        end
        j -= 1
    end

    x = v*x*u'

    return x

end

"""
Computes the matrix trace as defined by Binning (2013).  Used for # computing the second-order terms, hss, gss.

Internal function; not exposed to users.
"""
function trm(x::AbstractArray{T,2}) where {T<:Real}

    (n1, n2) = size(x)
    k = Int(round(sqrt(n2)))

    y = zeros(n1)
    for i = 1:k
        @views y += x[:,i+(i-1)*k]
    end

    return y

end

"""
Computes the matrix trace as defined by Binning (2013).  Used for computing the third-order terms, hssx, gssx.

Internal function; not exposed to users.
"""
function trm2(x::AbstractArray{T,2}) where {T<:Real}

    (n1, n2) = size(x)
    k = Int(round(n2^(1//3)))

    y = zeros(n1,k)
    for j = 1:k
        for i = 1:k
            @views y[:,j] += x[:,(j-1)*k^2+i+(i-1)*k] # Column (j,i,i): the first index is free, the last two are traced
        end
    end

    return y

end

"""
Contracts two of the four index slots of the columns of x with the symmetric matrix s.  The
columns of x are ordered as a Kronecker product of four slots, each of size m, with slot 1
varying slowest.  'free' gives the slots of the two indices that are kept and 'summed' the slots
of the two indices that are contracted, so that

      y[:,(a-1)*m+b] = sum_{i,j} x[:,col(a,b,i,j)]*s[i,j],

where col(a,b,i,j) places a, b, i, and j in the slots free[1], free[2], summed[1], and summed[2].
Used for computing the fourth-order terms, hssxx, gssxx.

Internal function; not exposed to users.
"""
function contract_slots(x::AbstractArray{T,2},m::S,s::AbstractArray{T,2},free::NTuple{2,S},summed::NTuple{2,S}) where {T<:Real,S<:Integer}

    y    = zeros(T,size(x,1),m^2)
    slot = zeros(S,4)
    for a = 1:m
        for b = 1:m
            for i = 1:m
                for j = 1:m
                    if s[i,j] != 0.0
                        slot[free[1]]   = a
                        slot[free[2]]   = b
                        slot[summed[1]] = i
                        slot[summed[2]] = j
                        col = 1 + (slot[1]-1)*m^3 + (slot[2]-1)*m^2 + (slot[3]-1)*m + (slot[4]-1)
                        @views y[:,(a-1)*m+b] .+= s[i,j]*x[:,col]
                    end
                end
            end
        end
    end

    return y

end

"""
Returns the fourth moments, E[u_i*u_j*u_k*u_l], of a normally distributed vector, u, with mean
zero and variance-covariance matrix s, as a vector ordered as the columns of a Kronecker product
of four slots (slot 1 varying slowest).  Used for computing the fourth-order terms, hssss, gssss.

Internal function; not exposed to users.
"""
function normal_fourth_moments(s::AbstractArray{T,2}) where {T<:Real}

    m = size(s,1)
    w = zeros(T,m^4)
    for i = 1:m
        for j = 1:m
            for k = 1:m
                for l = 1:m
                    w[1 + (i-1)*m^3 + (j-1)*m^2 + (k-1)*m + (l-1)] = s[i,j]*s[k,l] + s[i,k]*s[j,l] + s[i,l]*s[j,k]
                end
            end
        end
    end

    return w

end

"""
Creates the combination matrix for a third-order perturbation as defined in Levintal (2017).

Internal function; not exposed to users
"""
function create_omega3(n::S) where {S<:Integer}

    # This function is a simplified version of the create_OMEGA function originally written in
    # Matlab by Oren Levintal for his paper "Fifth Order Perturbation Solution to DSGE Models"
    # published in the Journal of Economic Dynamics and Control, 2017.  Permission to translate
    # this function into Julia and release it within the SolveDSGE module was granted by Oren
    # Levintal on February 5, 2020.

    ind = [1:n^3;]
    M = reshape(ind,1,n,n,n)
    Ix = eye(S,n^3)
    omega1 = (reshape(Ix[:,PermutedDimsArray(M,[1, 4, 2, 3])],n^3,n^3)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 4, 3])],n^3,n^3)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4])],n^3,n^3))

    return omega1

end

"""
Creates the combination matrices for a fourth-order perturbation as defined in Levintal (2017).

Internal function; not exposed to users.
"""
function create_omega4(n::S) where {S<:Integer}

    # This function is a simplified version of the create_OMEGA function originally written in
    # Matlab by Oren Levintal for his paper "Fifth Order Perturbation Solution to DSGE Models"
    # published in the Journal of Economic Dynamics and Control, 2017.  Permission to translate
    # this function into Julia and release it within the SolveDSGE module was granted by Oren
    # Levintal on February 5, 2020.

    ind = [1:n^4;]
    M = reshape(ind,1,n,n,n,n)
    Ix = eye(S,n^4)
    omega2 = (reshape(Ix[:,PermutedDimsArray(M,[1, 5, 4, 2, 3])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 4, 3])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 4, 3])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 3, 4])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 3, 4])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 5, 4])],n^4,n^4))

    omega3 = (reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 3, 4])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 3, 4])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 5, 4])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 5])],n^4,n^4))

    omega4 = (reshape(Ix[:,PermutedDimsArray(M,[1, 4, 2, 3, 5])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 4, 3, 5])],n^4,n^4)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 5])],n^4,n^4))

    return omega2, omega3, omega4

end

"""
Creates the combination matrices for a fifth-order perturbation as defined in Levintal (2017).

Internal function (not actually used); not exposed to users.
"""
function create_omega5(n::S) where {S<:Integer}

    # This function is a simplified version of the create_OMEGA function originally written in
    # Matlab by Oren Levintal for his paper "Fifth Order Perturbation Solution to DSGE Models"
    # published in the Journal of Economic Dynamics and Control, 2017.  Permission to translate
    # this function into Julia and release it within the SolveDSGE module was granted by Oren
    # Levintal on February 5, 2020.

    ind = [1:n^5;]
    M = reshape(ind,1,n,n,n,n,n)
    Ix = eye(S,n^5)
    omega5 = (reshape(Ix[:,PermutedDimsArray(M,[1, 6, 5, 4, 2, 3])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 5, 2, 4, 3])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 5, 4, 3])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 5, 4, 3])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 5, 2, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 5, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 5, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 3, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 3, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 6, 5, 4])],n^5,n^5))

    omega6 = (reshape(Ix[:,PermutedDimsArray(M,[1, 6, 5, 2, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 5, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 5, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 3, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 3, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 6, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 6, 5, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 6, 5])],n^5,n^5))

    omega7 = (reshape(Ix[:,PermutedDimsArray(M,[1, 6, 4, 2, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 4, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 4, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 6, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 4, 6, 2, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 4, 2, 6, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 4, 6, 3, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 4, 2, 3, 6, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 4, 3, 6, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 6, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 4, 2, 3, 6, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 4, 3, 5, 6])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 5, 6])],n^5,n^5))

    omega8 = (reshape(Ix[:,PermutedDimsArray(M,[1, 6, 2, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 6, 3, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 6, 4, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 6, 5])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 5, 6])],n^5,n^5))

    omega9 = (reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 3, 4, 6])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 3, 4, 6])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 5, 4, 6])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 4, 5, 6])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 3, 6, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 3, 6, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 3, 5, 6, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 2, 5, 6, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 5, 2, 6, 3, 4])],n^5,n^5)
            + reshape(Ix[:,PermutedDimsArray(M,[1, 5, 6, 2, 3, 4])],n^5,n^5))

    return omega5, omega6, omega7, omega8, omega9

end

"""
Computes y = (A[p]⊗A[p-1]⊗...⊗A[1])*x where the elements of A are matrices and x is a conformable vector.

Internal function; not exposed to users.
"""
function kron_prod_times_vector(A::Union{Array{Array{T,2},1},Array{Array{Complex{T},2},1}},x::Union{Array{T,1},Array{Complex{T},1}},n::Array{S,1},p::S) where {T<:Real,S<:Integer}

    N = prod(n[1:p])
    z = copy(x)
    for i = 1:p
        z = transpose(A[i]*reshape(z,n[i],div(N,n[i])))
    end
    y = reshape(Matrix(z),N)

    return y

end

"""
Computes y = (A[p]⊗A[p-1]⊗...⊗A[1] )*x where the elements of A and x are conformable matrices.

Internal function; not exposed to users.
"""
function kron_prod_times_matrix(A::Union{Array{Array{T,2},1},Array{Array{Complex{T},2},1}},x::Union{Array{T,2},Array{Complex{T},2}},n::Array{S,1},p::S) where {T<:Real,S<:Integer}

    N = prod(n[1:p])
    y = Array{Complex{T}}(undef,N,size(x,2))
    for j in axes(x,2)
        @views z = x[:,j]
        for i = 1:p
            z = transpose(A[i]*reshape(z,n[i],div(N,n[i])))
        end
        y[:,j] .= reshape(Matrix(z),N)
    end

    return y

end

function KPShiftSolve(TT::Union{Array{Array{T,2},1},Array{Array{Complex{T},2},1}},n::Array{S,1},c::Union{Array{T,1},Array{Complex{T},1}},lambda::T,alpha::Union{T,Complex{T}}) where {T<:Real,S<:Integer}

    p = length(n)
    N = prod(n)

    c = copy(c)

    TT[p] = alpha*TT[p]
    if p == 1
        y = (TT[1] + lambda*Matrix{T}(I,n[1],n[1]))\c
    else
        y = Array{Complex{T}}(undef,N)
        mp = Int(N/n[p])
        for i = n[p]:-1:1
            idx = ((i-1)*mp+1):(i*mp)
            y[idx] = KPShiftSolve(TT[1:(p-1)],n[1:(p-1)],c[idx],lambda,TT[p][i,i])
            z = kron_prod_times_vector(TT[1:p],y[idx],n,p-1)
            for j = 1:(i-1)
                jdx = ((j-1)*mp+1):(j*mp)
                c[jdx] = c[jdx] - TT[p][j,i]*z
            end
        end
    end

    return y

end

"""
Uses a recursive Schur method to find the bounded solution of the Sylvester
equation:

AX + B*X*(Kron^(k)C) = D

Based on Martin and Van Loan (2006).  This is a simplified implementation
of their algorithm, but it captures most of the gains over Golub, Nash,
and van Loan (1979).

Internal function; not exposed to users.
"""
function martin_van_loan(a::Array{T,2},b::Array{T,2},c::Array{T,2},d::Array{T,2},k::S) where {T<:Real,S<:Integer}

    a = copy(a)
    b = a\copy(b)
    c = copy(c)
    d = a\copy(d)

    (v, s) = hessenberg(b)       # v*s*v' = b
    (t, q) = schur(complex(c'))  # q*t*q' = c'

    v = Matrix(v)

    p = k + 2
    TT = Array{typeof(t)}(undef,p)
    TT[1] = s
    for i = 2:p
        TT[i] = conj(t)
    end

    Q = fill(q,k + 1)
    inv_Q = fill(Matrix(q'),k+1)

    n = fill(size(c,1),p)
    n[1] = size(b,1)
    N = prod(n)

    lambda = 1.0

    e = vec(v'*kron_prod_times_matrix(inv_Q,Matrix(d'),n[2:end],k+1)')

    y = reshape(KPShiftSolve(TT,n,e,lambda,1.0),size(d))
    x = real(Matrix(v*kron_prod_times_matrix(Q,Matrix(y'),n[2:end],k+1)'))

    return x

end

"""

Solves discrete Lyapunov equations.

Internal function; not exposed to users.
"""
function dlyap(a::Array{T,2},b::Array{T,2}) where {T<:Real}

    n = size(a,1)
    x = zeros(n,n)
    j = n

    (s, u) = schur(a)
    b = u'b*u

    while j > 0
        j1 = j
        if j == 1
            block = 1
        elseif !isequal(s[j,j-1],0.0)
            block = 2
            j -= 1
        else
            block = 1
        end
        @views lhs = kron(s[j:j1,j:j1],s) - I # I = eye(block*n)
        @views rhs = vec(b[:,j:j1])
        if j1 < n
            @views rhs2 = s*(x[:,(j1+1):n]*s[j:j1,(j1+1):n]')
            rhs += vec(rhs2)
        end
        w = -lhs\rhs
        @views x[:,j] = w[1:n]
        if block == 2
            @views x[:,j1] = w[(n+1):block*n]
        end
        j -= 1
    end

    x = u*x*u'

    return x

end

"""
Converts from a Cartesian Index to subscripts.

Internal function; not exposed to users.
"""
function ind2sub(i::S,dims::Tuple{S,Vararg{S}}) where {S<:Integer}

    if i < 1 || i > prod(dims)
        error("Index is out of bounds.")
    end

    subs = CartesianIndices(dims)[i]

    return subs

end

"""
Computes the unconditional variance of a first-order VAR.

Internal function; not exposed to users.
"""
function compute_variances(soln::FirstOrderSolutionStoch)

    hx = soln.hx
    k = soln.k
    gx = soln.gx
    sigma = soln.sigma

    var_states = dlyap(hx,k*sigma*k')
    var_jumps = gx*var_states*gx'

    return var_states, var_jumps

end

"""
Computes the matrix whose column n+1 holds the coefficients of T_n(u + h) on T_0(u), ...,
T_order(u), n = 0, ..., order, where T_n is the Chebyshev polynomial of degree n.  Because
T_n(u + h) is a polynomial of degree n in u, the representation is exact and the matrix is upper
triangular.

Internal function; not exposed to users.
"""
function chebyshev_shift_matrix(order::S,h::T) where {S<:Integer,T<:AbstractFloat}

    n = order + 1
    u = [cos((2*j - 1)*pi/(2*n)) for j = 1:n] # Chebyshev roots, for which discrete orthogonality is exact up to degree order

    poly_u = chebyshev_polynomial(order,u)      # poly_u[j,m+1] = T_m(u_j)
    poly_h = chebyshev_polynomial(order,u .+ h) # poly_h[j,i+1] = T_i(u_j + h)

    c = (2/n)*(poly_u'*poly_h)
    c[1,:] ./= 2

    return triu(c) # Entries below the diagonal are zero up to rounding error

end

"""
Computes the matrix that maps the weights of a Chebyshev polynomial in a shock, s, into the
weights of the polynomial that gives its conditional expectation.  The shock evolves according
to z' = (predetermined part) + sigma*e, e ~ N(0,1), with z' normalized to s' = u + d*e on the
approximation domain, where u is the normalized predetermined part and d = 2*sigma/(ub - lb).
E[T_n(u + d*e)] is a polynomial of degree n in u, so E[sum_n b_n*T_n(s')] = sum_m (M*b)_m*T_m(u).
The expectation is computed with the Gauss-Hermite rule (eps_nodes, eps_weights); it is exact
when the rule has at least (order + 1)/2 nodes.  This is the precomputation of expectations
described in Judd, Maliar, Maliar, and Tsener (2017).

Internal function; not exposed to users.
"""
function chebyshev_expectation_matrix(eps_nodes::Array{T,1},eps_weights::Array{T,1},order::S,sigma::T,dom::AbstractArray{T,1}) where {T<:AbstractFloat,S<:Integer}

    if dom[1] == dom[2]
        error("The domain for each shock must have distinct upper and lower bounds.")
    end

    d = 2*sigma/(dom[1] - dom[2])

    expectation_matrix = zeros(T,order+1,order+1)
    for q in eachindex(eps_nodes)
        expectation_matrix .+= eps_weights[q]*chebyshev_shift_matrix(order,sqrt(2)*d*eps_nodes[q])
    end

    return expectation_matrix/sqrt(pi)

end

"""
Computes the matrix that maps the weights of a tensor-product Chebyshev polynomial in ns shocks
with correlated innovations into the weights of the polynomial that gives its conditional
expectation.  The shocks evolve according to z' = (predetermined part) + k*e, e ~ N(0,I).  The
matrix acts on the weights for the shock dimensions, arranged as the first ns dimensions of the
weight array (column-major, so it is a sum of kron(C_ns,...,C_1) terms).

Internal function; not exposed to users.
"""
function chebyshev_expectation_matrix(eps_nodes::Array{T,1},eps_weights::Array{T,1},order::Array{S,1},k::Array{T,2},domain::AbstractArray{T,2}) where {T<:AbstractFloat,S<:Integer}

    ns = size(k,1)
    ne = size(k,2)
    nq = length(eps_nodes)

    for i = 1:ns
        if domain[1,i] == domain[2,i]
            error("The domain for each shock must have distinct upper and lower bounds.")
        end
    end

    scale = 2 ./(domain[1,1:ns] - domain[2,1:ns])

    expectation_matrix = zeros(T,prod(order[1:ns].+1),prod(order[1:ns].+1))
    eps_node = Array{T,1}(undef,ne)
    for j = 1:nq^ne
        jj = ind2sub(j,Tuple(fill(nq,ne)))
        eps_w = one(T)
        for i = 1:ne
            eps_node[i] = eps_nodes[jj[i]]
            eps_w *= eps_weights[jj[i]]
        end
        h = sqrt(2)*scale.*(k*eps_node)
        c = chebyshev_shift_matrix(order[1],h[1])
        for i = 2:ns
            c = kron(chebyshev_shift_matrix(order[i],h[i]),c)
        end
        expectation_matrix .+= eps_w*c
    end

    return expectation_matrix*pi^(-ne/2)

end

"""
Computes the matrices needed for precomputed quadrature with Chebyshev polynomials.  For
independent innovations the result is a vector holding one matrix per shock; for correlated
innovations it is a single matrix acting on the shock dimensions jointly.

Internal function; not exposed to users.
"""
function compute_chebyshev_integrals(eps_nodes::Array{T,1},eps_weights::Array{T,1},order::Union{S,Array{S,1}},k::Array{T,2},domain::Union{Array{T,1},Array{T,2}}) where {T<:AbstractFloat,S<:Integer}

    ns = size(k,1)

    if typeof(order) <: Integer
        ord = fill(order,ns)
    else
        ord = order[1:ns]
    end

    dom = reshape(domain,2,:)

    if !isdiag(abs.(k) .> sqrt(eps())) # Correlated innovations
        integrals = chebyshev_expectation_matrix(eps_nodes,eps_weights,ord,k,dom)
        return integrals
    else # Uncorrelated innovations
        integrals = Array{Array{T,2},1}(undef,ns)
        for i = 1:ns
            integrals[i] = chebyshev_expectation_matrix(eps_nodes,eps_weights,ord[i],k[i,i],dom[:,i])
        end
        return integrals
    end

end

"""
Uses the precomputed integrals to scale the Chebyshev weights, case of independent innovations.
The shocks are the first ns state variables; the matrix for shock j acts along dimension j of
the weight array.

Internal function; not exposed to users.
"""
function scale_chebyshev_weights(weights::Array{T,N},integrals::Array{Array{T,2},1},ns::S) where {T<:AbstractFloat,N,S<:Integer}

    scaled_weights = copy(weights)

    for j = 1:ns
        index = [1:N;]
        index[1],index[j] = index[j],index[1]
        permuted_weights = permutedims(scaled_weights,index)
        dims = size(permuted_weights)
        permuted_weights = reshape(integrals[j]*reshape(permuted_weights,dims[1],:),dims)
        scaled_weights = permutedims(permuted_weights,index)
    end

    return scaled_weights

end

"""
Uses the precomputed integrals to scale the Chebyshev weights, case of correlated innovations.
The shocks are the first ns state variables; the matrix acts on those dimensions jointly.

Internal function; not exposed to users.
"""
function scale_chebyshev_weights(weights::Array{T,N},integrals::Array{T,2},ns::S) where {T<:AbstractFloat,N,S<:Integer}

    dims = size(weights)
    scaled_weights = reshape(integrals*reshape(weights,prod(dims[1:ns]),:),dims)

    return scaled_weights

end

"""
Computes the sparse matrix that maps the weights of a Smolyak or hyperbolic cross polynomial into
the weights of the polynomial that gives its conditional expectation, given the degree of each
basis function in each dimension (one row per basis function).  The innovations are independent
and the shocks are the first ns state variables.  The expectation of a basis function involves
only basis functions of equal or lower degree in the shock dimensions, which the Smolyak and
hyperbolic cross bases contain.

Internal function; not exposed to users.
"""
function sparse_expectation_matrix(eps_nodes::Array{T,1},eps_weights::Array{T,1},degrees::Array{S,2},domain::AbstractArray{T,2},k::Array{T,2}) where {T<:AbstractFloat,S<:Integer}

    ns = size(k,1)
    N  = size(degrees,1)

    expectation_matrices = Array{Array{T,2},1}(undef,ns)
    for i = 1:ns
        expectation_matrices[i] = chebyshev_expectation_matrix(eps_nodes,eps_weights,maximum(degrees[:,i]),k[i,i],domain[:,i])
    end

    position = Dict{Array{S,1},Int}()
    for b = 1:N
        position[degrees[b,:]] = b
    end

    rows = Int[]
    cols = Int[]
    vals = T[]
    target = Array{S,1}(undef,size(degrees,2))
    for b = 1:N
        target .= degrees[b,:]
        for m in CartesianIndices(Tuple(degrees[b,1:ns] .+ 1))
            val = one(T)
            for i = 1:ns
                val *= expectation_matrices[i][m[i],degrees[b,i]+1]
            end
            if val != zero(T)
                for i = 1:ns
                    target[i] = m[i] - 1
                end
                if haskey(position,target) == false
                    error("The basis does not contain the lower-degree terms needed to compute the expectation.")
                end
                push!(rows,position[target])
                push!(cols,b)
                push!(vals,val)
            end
        end
    end

    return sparse(rows,cols,vals,N,N)

end

"""
Computes the degree of each Smolyak basis function in each dimension, in the order used by
SmolyakApprox: block by block (one block per row of the multi-index), and within a block as the
Kronecker product, over the dimensions, of the degrees introduced at each dimension's level, the
last dimension fastest.

Internal function; not exposed to users.
"""
function smolyak_degrees(multi_index::Array{S,2}) where {S<:Integer}

    d = size(multi_index,2)

    degrees = zeros(S,0,d)
    for j in axes(multi_index,1)
        block = zeros(S,1,0)
        for i = 1:d
            if multi_index[j,i] == 1
                new_degrees = [0]
            else
                new_degrees = collect(SmolyakApprox.m_i(multi_index[j,i]-1):SmolyakApprox.m_i(multi_index[j,i])-1)
            end
            new_block = zeros(S,0,i)
            for a in axes(block,1)
                for p in new_degrees
                    new_block = [new_block; [block[a,:]; p]']
                end
            end
            block = new_block
        end
        degrees = [degrees; block]
    end

    return degrees

end

"""
Computes the degree of each hyperbolic cross basis function in each dimension, in the order used
by HyperbolicCrossApprox: block by block (one block per row of the multi-index), and within a
block as the Kronecker product, over the dimensions, of degree 0 when the index is 0 and degrees
2m-1 and 2m when the index m >= 1, the last dimension fastest.

Internal function; not exposed to users.
"""
function hcross_degrees(multi_index::Array{S,2}) where {S<:Integer}

    d = size(multi_index,2)

    degrees = zeros(S,0,d)
    for j in axes(multi_index,1)
        block = zeros(S,1,0)
        for i = 1:d
            if multi_index[j,i] == 0
                new_degrees = [0]
            else
                new_degrees = [2*multi_index[j,i]-1, 2*multi_index[j,i]]
            end
            new_block = zeros(S,0,i)
            for a in axes(block,1)
                for p in new_degrees
                    new_block = [new_block; [block[a,:]; p]']
                end
            end
            block = new_block
        end
        degrees = [degrees; block]
    end

    return degrees

end

"""
Uses precomputed quadrature to construct the matrix that scales the weights of Smolyak
polynomials.

Internal function; not exposed to users.
"""
function smolyak_weight_scale_factors(eps_nodes::Array{T,1},eps_weights::Array{T,1},multi_index::Array{S,2},domain::Union{Array{T,1},Array{T,2}},k::Array{T,2}) where {T<:AbstractFloat,S<:Integer}

    weight_scale_factor = sparse_expectation_matrix(eps_nodes,eps_weights,smolyak_degrees(multi_index),reshape(domain,2,:),k)

    return weight_scale_factor

end

"""
Uses precomputed quadrature to construct the matrix that scales the weights of hyperbolic cross
polynomials.

Internal function; not exposed to users.
"""
function hcross_weight_scale_factors(eps_nodes::Array{T,1},eps_weights::Array{T,1},multi_index::Array{S,2},domain::Union{Array{T,1},Array{T,2}},k::Array{T,2}) where {T<:AbstractFloat,S<:Integer}

    weight_scale_factor = sparse_expectation_matrix(eps_nodes,eps_weights,hcross_degrees(multi_index),reshape(domain,2,:),k)

    return weight_scale_factor

end

"""
Uses the precomputed scale factors to scale the weights in either Smolyak or hyperbolic cross
polynomials.

Internal function; not exposed to users.
"""
function scale_sparse_weights(weights::Array{T,1},weight_scale_factor::SparseMatrixCSC{T,Int}) where {T<:AbstractFloat}

    scaled_weights = weight_scale_factor*weights

    return scaled_weights

end

"""
Computes the matrix P whose element (i,j) is E[phi_j(x_i + sigma*e)], e ~ N(0,1), where phi_j
is the piecewise linear basis function (hat function) for node j, extrapolated linearly beyond
the end nodes as in PiecewiseLinearApprox.  For a piecewise linear function with values y at the
nodes, P*y gives its conditional expectation at each node.  Each linear piece is integrated
against the normal density in closed form.

Internal function; not exposed to users.
"""
function piecewise_linear_expectation_matrix(x::Array{T,1},sigma::T) where {T<:AbstractFloat}

    n = length(x)
    if n < 2
        error("Piecewise linear approximation needs at least two nodes for each shock.")
    end
    if !issorted(x)
        error("The nodes must be in increasing order.")
    end

    if sigma == zero(T)
        return eye(T,n)
    end

    dist = Normal()

    expectation_matrix = zeros(T,n,n)
    for i = 1:n
        m = x[i]
        for t = 0:n # Pieces: (-Inf,x[1]], [x[1],x[2]], ..., [x[n],Inf); piece t lies between l and r and uses nodes a and b
            if t == 0
                a = 1
                b = 2
                l = -T(Inf)
                r = x[1]
            elseif t == n
                a = n-1
                b = n
                l = x[n]
                r = T(Inf)
            else
                a = t
                b = t+1
                l = x[t]
                r = x[t+1]
            end
            lo = (l - m)/sigma
            hi = (r - m)/sigma
            prob = cdf(dist,hi) - cdf(dist,lo)          # Pr(l < z < r)
            dens = sigma*(pdf(dist,lo) - pdf(dist,hi))  # E[(z - m)*1(l < z < r)]
            h = x[b] - x[a]
            expectation_matrix[i,a] += ((x[b] - m)*prob - dens)/h
            expectation_matrix[i,b] += ((m - x[a])*prob + dens)/h
        end
    end

    return expectation_matrix

end

"""
Computes the matrices needed for precomputed quadrature using piecewise linear approximation,
one per shock.  The innovations are independent and the shocks are the first ns state variables.

Internal function; not exposed to users.
"""
function compute_piecewise_linear_integrals(nodes::Array{Array{T,1},1},k::Array{T,2}) where {T<:AbstractFloat}

    ns = size(k,1)

    integrals = Array{Array{T,2},1}(undef,ns)
    for i = 1:ns
        integrals[i] = piecewise_linear_expectation_matrix(nodes[i],abs(k[i,i]))
    end

    return integrals

end

"""
Uses the precomputed matrices to turn the values of a piecewise linear function at the nodes
into the values of its conditional expectation.  The matrix for shock j acts along dimension j
of the array of values.

Internal function; not exposed to users.
"""
function scale_piecewise_linear_values(values::Array{T,N},integrals::Array{Array{T,2},1},ns::S) where {T<:AbstractFloat,N,S<:Integer}

    expected_values = copy(values)

    for j = 1:ns
        index = [1:N;]
        index[1],index[j] = index[j],index[1]
        permuted_values = permutedims(expected_values,index)
        dims = size(permuted_values)
        permuted_values = reshape(integrals[j]*reshape(permuted_values,dims[1],:),dims)
        expected_values = permutedims(permuted_values,index)
    end

    return expected_values

end

"""
Computes the maximum absolute distance between elements in two multi-dimensional arrays.

Internal function; not exposed to users.
"""
function mylen(len::T,a::Array{T,N},b::Array{T,N}) where {T<:AbstractFloat,N}

    for i in eachindex(a)
        len = max(len,abs(a[i]-b[i]))
    end

    return len

end

"""
Performs the generalized QZ decomposition (in-place) and orders it according to cutoff.

Internal function; not exposed to users.
"""
function ordered_generalized_Schur!(A::Array{N,2},B::Array{N,2},cutoff::M) where {N <: Number, M <: AbstractFloat}

  A, B, alpha, beta, Q, Z = LinearAlgebra.LAPACK.gges!('V', 'V', A, B)
  select = Int64.(abs.(alpha./beta) .< cutoff)
  A, B, alpha, beta, Q, Z = LinearAlgebra.LAPACK.tgsen!(select, A, B, Q, Z)
  
  return Q', Z, select

end

"""
Performs the generalized QZ decomposition and orders it according to cutoff.

Internal function; not exposed to users.
"""
function ordered_generalized_Schur(A::Array{N,2},B::Array{N,2},cutoff::M) where {N <: Number, M <: AbstractFloat}

  S = copy(A)
  T = copy(B)

  S, T, alpha, beta, Q, Z = LinearAlgebra.LAPACK.gges!('V', 'V', S, T)
  select = Int64.(abs.(alpha./beta) .< cutoff)
  S, T, alpha, beta, Q, Z = LinearAlgebra.LAPACK.tgsen!(select, S, T, Q, Z)
  
  return S, T, Q', Z, select

end
