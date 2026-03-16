import OrdinaryDiffEq: constvalue, recursive_unitless_bottom_eltype, @OnDemandTableauExtract

function _tsit5_tableau(::Type{T}, ::Type{T2}) where {T, T2}
  return (; c1=convert(T2, 0.161), c2=convert(T2, 0.327), c3=convert(T2, 0.9),
          c4=convert(T2, 0.9800255409045097), a21=convert(T, 0.161),
          a31=convert(T, -0.008480655492356989), a32=convert(T, 0.335480655492357),
          a41=convert(T, 2.8971530571054935), a42=convert(T, -6.359448489975075),
          a43=convert(T, 4.3622954328695815), a51=convert(T, 5.325864828439257),
          a52=convert(T, -11.748883564062828), a53=convert(T, 7.4955393428898365),
          a54=convert(T, -0.09249506636175525), a61=convert(T, 5.86145544294642),
          a62=convert(T, -12.92096931784711), a63=convert(T, 8.159367898576159),
          a64=convert(T, -0.071584973281401), a65=convert(T, -0.028269050394068383),
          a71=convert(T, 0.09646076681806523), a72=convert(T, 0.01),
          a73=convert(T, 0.4798896504144996), a74=convert(T, 1.379008574103742),
          a75=convert(T, -3.290069515436081), a76=convert(T, 2.324710524099774),
          btilde1=convert(T, -0.00178001105222577714),
          btilde2=convert(T, -0.0008164344596567469),
          btilde3=convert(T, 0.007880878010261995),
          btilde4=convert(T, -0.1447110071732629),
          btilde5=convert(T, 0.5823571654525552),
          btilde6=convert(T, -0.45808210592918697),
          btilde7=convert(T, 0.015151515151515152))
end

function _perform_step(integrator, cache::Tsit5ConstantCache, p, reg_type::Val)
  @unpack t, dt, uprev, u, f = integrator

  T = constvalue(recursive_unitless_bottom_eltype(u))
  T2 = constvalue(typeof(one(t)))
  @OnDemandTableauExtract Tsit5ConstantCacheActual T T2

  k1 = integrator.fsalfirst
  a = dt * a21
  k2 = f(uprev + a * k1, p, t + c1 * dt)
  k3 = f(uprev + dt * (a31 * k1 + a32 * k2), p, t + c2 * dt)
  k4 = f(uprev + dt * (a41 * k1 + a42 * k2 + a43 * k3), p, t + c3 * dt)
  k5 = f(uprev + dt * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4), p, t + c4 * dt)
  g6 = uprev + dt * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5)
  k6 = f(g6, p, t + dt)
  u = uprev + dt * (a71 * k1 + a72 * k2 + a73 * k3 + a74 * k4 + a75 * k5 + a76 * k6)
  integrator.fsallast = f(u, p, t + dt)
  k7 = integrator.fsallast
  utilde = dt * (btilde1 * k1 +
            btilde2 * k2 +
            btilde3 * k3 +
            btilde4 * k4 +
            btilde5 * k5 +
            btilde6 * k6 +
            btilde7 * k7)
  reg_val = _compute_regularization_value(cache, reg_type, utilde, uprev, u,
                                          integrator.opts.abstol, integrator.opts.reltol,
                                          k7, k6, u, g6, dt)
  return u, reg_val, 6 + integrator.sol.destats.nf, dt
end

function _perform_tsit5_step(integrator, p, reg_type::Val)
  @unpack t, dt, uprev, u, f = integrator

  T = u isa Number ? typeof(u) : eltype(u)
  T2 = typeof(one(t))
  tableau = _tsit5_tableau(T, T2)
  c1 = tableau.c1
  c2 = tableau.c2
  c3 = tableau.c3
  c4 = tableau.c4
  a21 = tableau.a21
  a31 = tableau.a31
  a32 = tableau.a32
  a41 = tableau.a41
  a42 = tableau.a42
  a43 = tableau.a43
  a51 = tableau.a51
  a52 = tableau.a52
  a53 = tableau.a53
  a54 = tableau.a54
  a61 = tableau.a61
  a62 = tableau.a62
  a63 = tableau.a63
  a64 = tableau.a64
  a65 = tableau.a65
  a71 = tableau.a71
  a72 = tableau.a72
  a73 = tableau.a73
  a74 = tableau.a74
  a75 = tableau.a75
  a76 = tableau.a76
  btilde1 = tableau.btilde1
  btilde2 = tableau.btilde2
  btilde3 = tableau.btilde3
  btilde4 = tableau.btilde4
  btilde5 = tableau.btilde5
  btilde6 = tableau.btilde6
  btilde7 = tableau.btilde7

  k1 = integrator.fsalfirst
  a = dt * a21
  k2 = f(uprev + a * k1, p, t + c1 * dt)
  k3 = f(uprev + dt * (a31 * k1 + a32 * k2), p, t + c2 * dt)
  k4 = f(uprev + dt * (a41 * k1 + a42 * k2 + a43 * k3), p, t + c3 * dt)
  k5 = f(uprev + dt * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4), p, t + c4 * dt)
  g6 = uprev + dt * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5)
  k6 = f(g6, p, t + dt)
  u = uprev + dt * (a71 * k1 + a72 * k2 + a73 * k3 + a74 * k4 + a75 * k5 + a76 * k6)
  integrator.fsallast = f(u, p, t + dt)
  k7 = integrator.fsallast
  utilde = dt * (btilde1 * k1 +
            btilde2 * k2 +
            btilde3 * k3 +
            btilde4 * k4 +
            btilde5 * k5 +
            btilde6 * k6 +
            btilde7 * k7)
  reg_val = _compute_regularization_value(reg_type, utilde, uprev, u,
                                          integrator.opts.abstol, integrator.opts.reltol,
                                          k7, k6, u, g6, dt)
  return u, reg_val, 6 + integrator.sol.destats.nf, dt
end

function _compute_regularization_value(::Tsit5ConstantCache, ::Val{:error_estimate}, utilde,
                                       uprev, u, abstol, reltol, k7, k6, g7, g6, dt)
  return (sqrt(sum(abs2, _calculate_residuals(utilde, uprev, u, abstol, reltol)) /
               length(u)) * dt)
end

function _compute_regularization_value(::Tsit5ConstantCache, ::Val{:stiffness_estimate},
                                       utilde, uprev, u, abstol, reltol, k7, k6, g7, g6, dt)
  # NOTE: 3.5068f0 is OrdinaryDiffEq.alg_stability_size(Tsit5())
  den = sqrt(mean(abs2, g7 .- g6))
  iszero(den) && return 0.0f0
  est = abs(sqrt(mean(abs2, k7 .- k6)) ./ (den + eps(eltype(u)))) ./ 3.5068f0
  return est
end

function _compute_regularization_value(::Val{:error_estimate}, utilde, uprev, u, abstol,
                                       reltol, k7, k6, g7, g6, dt)
  return (sqrt(sum(abs2, _calculate_residuals(utilde, uprev, u, abstol, reltol)) /
               length(u)) * dt)
end

function _compute_regularization_value(::Val{:stiffness_estimate}, utilde, uprev, u, abstol,
                                       reltol, k7, k6, g7, g6, dt)
  den = sqrt(mean(abs2, g7 .- g6))
  iszero(den) && return 0.0f0
  est = abs(sqrt(mean(abs2, k7 .- k6)) ./ (den + eps(eltype(u)))) ./ 3.5068f0
  return est
end

function _perform_eulerheun_step(integrator, p)
  @unpack t, dt, uprev, W = integrator
  prob = integrator.sol.prob
  drift1 = integrator.f(uprev, p, t)
  diffusion1 = integrator.g(uprev, p, t)
  if StochasticDiffEq.is_diagonal_noise(prob)
    noise1 = diffusion1 .* W.dW
  else
    noise1 = diffusion1 * W.dW
  end
  tmp = @.. uprev + dt * drift1 + noise1
  drift_tmp = integrator.f(tmp, p, t + dt)
  diffusion2 = (diffusion1 .+ integrator.g(tmp, p, t + dt)) ./ 2
  if StochasticDiffEq.is_diagonal_noise(prob)
    noise2 = diffusion2 .* W.dW
  else
    noise2 = diffusion2 * W.dW
  end
  u = uprev .+ (dt / 2) .* (drift1 .+ drift_tmp) .+ noise2

  predictor = uprev + dt * drift1
  drift2 = integrator.f(predictor, p, t + dt)
  Ed = dt * (drift2 - drift1) / 2

  utilde = uprev + diffusion1 * integrator.sqdt
  ggprime = (integrator.g(utilde, p, t) .- diffusion1) ./ integrator.sqdt
  En = ggprime .* (W.dW .^ 2) ./ 2

  EEst = sqrt(sum(abs2,
                  _calculate_residuals(Ed, En, uprev, u, integrator.opts.abstol,
                                       integrator.opts.reltol, integrator.opts.delta)) /
              length(u))

  return u, EEst * dt, 0, dt
end

function _perform_step(integrator, cache::FourStageSRIConstantCache, p)
  @unpack t, dt, uprev, u, W, f = integrator
  @unpack a021, a031, a032, a041, a042, a043, a121, a131, a132, a141, a142, a143 = cache
  @unpack b021, b031, b032, b041, b042, b043, b121, b131, b132, b141, b142, b143 = cache
  @unpack c02, c03, c04, c11, c12, c13, c14, α1, α2, α3, α4 = cache
  @unpack beta11, beta12, beta13, beta14, beta21, beta22, beta23, beta24, beta31 = cache
  @unpack beta32, beta33, beta34, beta41, beta42, beta43, beta44 = cache

  sqrt3 = sqrt(3one(eltype(W.dW)))
  chi1 = (W.dW .^ 2 .- abs(dt)) / (2integrator.sqdt) #I_(1,1)/sqrt(h)
  chi2 = (W.dW .+ W.dZ ./ sqrt3) ./ 2 #I_(1,0)/h
  chi3 = (W.dW .^ 3 .- 3 * W.dW * dt) / (6dt) #I_(1,1,1)/h

  k1 = integrator.f(uprev, p, t)
  g1 = integrator.g(uprev, p, t + c11 * dt)

  H01 = uprev + dt * a021 * k1 + b021 * chi2 .* g1
  H11 = uprev + dt * a121 * k1 + integrator.sqdt * b121 * g1

  k2 = integrator.f(H01, p, t + c02 * dt)
  g2 = integrator.g(H11, p, t + c12 * dt)

  H02 = uprev + dt * (a031 * k1 + a032 * k2) + chi2 .* (b031 * g1 + b032 * g2)
  H12 = uprev + dt * (a131 * k1 + a132 * k2) + integrator.sqdt * (b131 * g1 + b132 * g2)

  k3 = integrator.f(H02, p, t + c03 * dt)
  g3 = integrator.g(H12, p, t + c13 * dt)

  H03 = uprev +
        dt * (a041 * k1 + a042 * k2 + a043 * k3) +
        chi2 .* (b041 * g1 + b042 * g2 + b043 * g3)
  H13 = uprev +
        dt * (a141 * k1 + a142 * k2 + a143 * k3) +
        integrator.sqdt * (b141 * g1 + b142 * g2 + b143 * g3)

  k4 = integrator.f(H03, p, t + c04 * dt)
  g4 = integrator.g(H13, p, t + c14 * dt)

  E₂ = chi2 .* (beta31 * g1 + beta32 * g2 + beta33 * g3 + beta34 * g4) +
       chi3 .* (beta41 * g1 + beta42 * g2 + beta43 * g3 + beta44 * g4)

  u = uprev +
      dt * (α1 * k1 + α2 * k2 + α3 * k3 + α4 * k4) +
      E₂ +
      W.dW .* (beta11 * g1 + beta12 * g2 + beta13 * g3 + beta14 * g4) +
      chi1 .* (beta21 * g1 + beta22 * g2 + beta23 * g3 + beta24 * g4)

  E₁ = dt * (k1 + k2 + k3 + k4)

  E₁ = dt .* (k1 .+ k2 .+ k3 .+ k4)

  EEst = sqrt(sum(abs2,
                  _calculate_residuals(E₁, E₂, uprev, u, integrator.opts.abstol,
                                       integrator.opts.reltol, integrator.opts.delta)) /
              length(u))

  return u, EEst * dt, 0, dt
end

function _perform_step(integrator, cache::RKMilCommuteConstantCache, p)
  @unpack t, dt, uprev, u, W, f = integrator
  dW = W.dW
  sqdt = integrator.sqdt
  Jalg = cache.Jalg

  ggprime_norm = 0.0

  J = StochasticDiffEq.get_iterated_I(dt, dW, W.dZ, Jalg)

  mil_correction = zero(u)
  if StochasticDiffEq.alg_interpretation(integrator.alg) == :Ito
    if typeof(dW) <: Number || StochasticDiffEq.is_diagonal_noise(integrator.sol.prob)
      J = J .- 1 // 2 .* abs(dt)
    else
      J -= 1 // 2 .* UniformScaling(abs(dt))
    end
  end

  du1 = integrator.f(uprev, p, t)
  L = integrator.g(uprev, p, t)

  K = uprev + dt * du1

  if StochasticDiffEq.is_diagonal_noise(integrator.sol.prob)
    tmp = (StochasticDiffEq.alg_interpretation(integrator.alg) == :Ito ? K : uprev) .+
          integrator.sqdt .* L
    gtmp = integrator.g(tmp, p, t)
    Dgj = (gtmp - L) / sqdt
    ggprime_norm = _internalnorm(Dgj)
    u = @. K + L * dW + Dgj * J
  else
    for j in 1:length(dW)
      if typeof(dW) <: Number
        Kj = K + sqdt * L
      else
        Kj = K + sqdt * @view(L[:, j])
      end
      gtmp = integrator.g(Kj, p, t)
      Dgj = (gtmp - L) / sqdt
      if integrator.opts.adaptive
        ggprime_norm += _internalnorm(Dgj)
      end
      if typeof(dW) <: Number
        tmp = Dgj * J
      else
        tmp = Dgj * @view(J[:, j])
      end
      mil_correction += tmp
    end
    tmp = L * dW
    u = uprev + dt * du1 + tmp + mil_correction
  end

  En = _internalnorm(dW)^3 * ggprime_norm^2 / 6
  du2 = integrator.f(K, p, t + dt)
  tmp = _internalnorm(integrator.opts.delta * dt * (du2 - du1) / 2) + En

  tmp = _calculate_residuals(uprev, u, integrator.opts.abstol, integrator.opts.reltol)
  EEst = _internalnorm(tmp)

  return u, EEst * dt, 0, dt
end

function _perform_step(integrator, cache::LambaEulerHeunConstantCache, p)
  @unpack t, dt, uprev, u, W, f = integrator
  du1 = integrator.f(uprev, p, t)
  K = uprev + dt * du1
  L = integrator.g(uprev, p, t)

  if StochasticDiffEq.is_diagonal_noise(integrator.sol.prob)
    noise = L .* W.dW
  else
    noise = L * W.dW
  end
  tmp = K .+ noise
  gtmp2 = (1 / 2) .* (L .+ integrator.g(tmp, p, t + dt))
  if StochasticDiffEq.is_diagonal_noise(integrator.sol.prob)
    noise2 = gtmp2 .* W.dW
  else
    noise2 = gtmp2 * W.dW
  end

  u = uprev .+ (dt / 2) .* (du1 .+ integrator.f(tmp, p, t + dt)) .+ noise2

  du2 = integrator.f(K, p, t + dt)
  Ed = dt * (du2 - du1) / 2

  utilde = uprev + L * integrator.sqdt
  ggprime = (integrator.g(utilde, p, t) .- L) ./ (integrator.sqdt)
  En = ggprime .* (W.dW .^ 2) ./ 2

  EEst = sqrt(sum(abs2,
                  _calculate_residuals(Ed, En, uprev, u, integrator.opts.abstol,
                                       integrator.opts.reltol, integrator.opts.delta)) /
              length(u))

  return u, EEst * dt, 0, dt
end

_internalnorm(x) = sqrt(mean(abs2, x))

@inline function _calculate_residuals(ũ, u₀, u₁, alpha, rho)
  return ũ ./ (alpha .+ max.(abs.(u₀), abs.(u₁)) .* rho)
end

@inline function _calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ)
  return (δ .* E₁ .+ E₂) ./ (α .+ max.(abs.(u₀), abs.(u₁)) .* ρ)
end

@inline function _calculate_residuals(u₀, u₁, alpha, rho)
  return (u₁ .- u₀) ./ (alpha .+ max.(abs.(u₀), abs.(u₁)) .* rho)
end
