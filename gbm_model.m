function g = gbm_model()
%GBM_MODEL  Geometric Brownian motion, dS = mu S dt + sigma S dW.
%
%   g = gbm_model()
%   g.simulate(S0, mu, sigma, T, dW, scheme)   terminal values on given paths
%   g.moments(S0, mu, sigma, T, N, scheme)     exact moments of a scheme (no noise)
%   g.bs_call(S0, K, r, sigma, T)              Black-Scholes call price
%
%   scheme: 'euler' (Euler-Maruyama), 'milstein', or 'log_exact' (simulate only)

    g.simulate = @gbm_simulate;
    g.moments = @gbm_scheme_moments;
    g.bs_call = @bs_call;
end

function S = gbm_simulate(S0, mu, sigma, T, dW, scheme)
%GBM_SIMULATE  Terminal values of geometric Brownian motion by time stepping.
%
%   S = gbm_simulate(S0, mu, sigma, T, dW, scheme)
%
%   dS = mu S dt + sigma S dW,  t in [0, T].
%   dW      M x N Brownian increments (each ~ N(0, h), h = T/N). Passing the
%           same increments to different schemes compares them on the same
%           random paths ("strong" comparison).
%   scheme  'euler'     Euler-Maruyama:  S += S (mu h + sigma dW)
%           'milstein'  adds 0.5 sigma^2 S (dW^2 - h)
%           'log_exact' steps log S exactly: S *= exp((mu - sigma^2/2) h + sigma dW)
%   S       M x 1 terminal values.

    [M, N] = size(dW);
    h = T / N;
    S = S0 * ones(M, 1);
    switch lower(scheme)
        case 'euler'
            for n = 1:N
                S = S .* (1 + mu * h + sigma * dW(:, n));
            end
        case 'milstein'
            for n = 1:N
                w = dW(:, n);
                S = S .* (1 + mu * h + sigma * w + 0.5 * sigma^2 * (w .^ 2 - h));
            end
        case 'log_exact'
            S = S0 * exp((mu - 0.5 * sigma^2) * T + sigma * sum(dW, 2));
        otherwise
            error('gbm_simulate:scheme', 'Unknown scheme "%s".', scheme);
    end
end

function [m1, m2, m1_exact, m2_exact] = gbm_scheme_moments(S0, mu, sigma, T, N, scheme)
%GBM_SCHEME_MOMENTS  Exact first and second moments of a GBM time-stepping
%scheme, with no Monte Carlo noise.
%
%   [m1, m2, m1_exact, m2_exact] = gbm_scheme_moments(S0, mu, sigma, T, N, scheme)
%
%   Each step multiplies S by an independent factor G, so
%   E[S_T] = S0 E[G]^N and E[S_T^2] = S0^2 E[G^2]^N, with
%     Euler-Maruyama: E[G] = 1 + mu h,  E[G^2] = (1 + mu h)^2 + sigma^2 h
%     Milstein:       E[G] = 1 + mu h,  E[G^2] = (1 + mu h)^2 + sigma^2 h + sigma^4 h^2 / 2
%   Exact SDE: E[S_T] = S0 e^(mu T), E[S_T^2] = S0^2 e^((2 mu + sigma^2) T).
%   The gap shrinks like h (weak order 1) - visible here without sampling error.

    h = T / N;
    EG = 1 + mu * h;
    switch lower(scheme)
        case 'euler',    EG2 = (1 + mu * h)^2 + sigma^2 * h;
        case 'milstein', EG2 = (1 + mu * h)^2 + sigma^2 * h + 0.5 * sigma^4 * h^2;
        otherwise, error('gbm_scheme_moments:scheme', 'Unknown scheme "%s".', scheme);
    end
    m1 = S0 * EG^N;
    m2 = S0^2 * EG2^N;
    m1_exact = S0 * exp(mu * T);
    m2_exact = S0^2 * exp((2 * mu + sigma^2) * T);
end

function C = bs_call(S0, K, r, sigma, T)
%BS_CALL  Black-Scholes price of a European call (no dividends).
%
%   C = bs_call(S0, K, r, sigma, T)

    d1 = (log(S0 ./ K) + (r + 0.5 * sigma.^2) .* T) ./ (sigma .* sqrt(T));
    d2 = d1 - sigma .* sqrt(T);
    C = S0 .* norm_cdf(d1) - K .* exp(-r .* T) .* norm_cdf(d2);
end

function p = norm_cdf(x)
    p = 0.5 * erfc(-x / sqrt(2));
end
