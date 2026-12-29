function run_tests()
%RUN_TESTS  Run all checks:  >> run_tests
    tests = {@test_convergence_orders, ...
             @test_euler_stability, ...
             @test_machine_equations, ...
             @test_steady_state_theory, ...
             @test_gbm_strong_order, ...
             @test_gbm_weak_and_pricing};
    n_fail = 0;
    for i = 1:numel(tests)
        name = func2str(tests{i});
        try
            tests{i}();
            fprintf('PASS  %s\n', name);
        catch err
            n_fail = n_fail + 1;
            fprintf('FAIL  %s: %s\n', name, err.message);
        end
    end
    fprintf('%d passed, %d failed\n', numel(tests) - n_fail, n_fail);
    if n_fail > 0, error('run_tests:failed', '%d test(s) failed.', n_fail); end
end

function test_convergence_orders()
% Each integrator must show its theoretical order on a problem with a known
% exact solution: y' = -y + cos(t), y(0) = 0 -> y = (sin t + cos t - e^-t)/2.
    f = @(t, y) -y + cos(t);
    exact = (sin(2) + cos(2) - exp(-2)) / 2;
    hs = 2 ./ [20 40 80 160];
    expected = struct('euler', 1, 'heun', 2, 'rk4', 4, 'backward_euler', 1, 'trapezoidal', 2);
    methods = fieldnames(expected);
    for m = 1:numel(methods)
        err = zeros(size(hs));
        for k = 1:numel(hs)
            [~, Y] = ode_fixed_step(f, [0 2], 0, hs(k), methods{m});
            err(k) = abs(Y(end) - exact);
        end
        p = convergence_order(hs, err);
        assert(abs(p - expected.(methods{m})) < 0.15, sprintf('%s: order %.2f', methods{m}, p));
    end
end

function test_euler_stability()
% Lightly damped oscillator x' = [-a -b; b -a] x: forward Euler must decay
% just below the predicted step limit 2a/(a^2+b^2) and grow just above it.
    a = 2; b = 50;
    Amat = [-a -b; b -a];
    h_max = 2*a / (a^2 + b^2);
    f = @(t, x) Amat * x;
    T = 400 * h_max;
    for s = [0.95 1.05]
        h = s * h_max; N = round(T / h);
        [~, X] = ode_fixed_step(f, [0 N*h], [1; 0], h, 'euler');
        grew = norm(X(:, end)) > 1;
        assert(grew == (s > 1), sprintf('h = %.2f h_max: grew = %d', s, grew));
    end
    % Implicit methods are stable at any step for this decaying system
    [~, X] = ode_fixed_step(f, [0 100*h_max], [1; 0], 10 * h_max, 'trapezoidal');
    assert(norm(X(:, end)) < 1, 'trapezoidal should not grow');
end

function test_machine_equations()
% The fast model must match the same equations written out in full.
    m = scig_model();
    p = m.p; f = m.rhs;
    rng(1);
    for k = 1:50
        x = [3 * randn(4, 1); 300 + 100 * rand];
        t = rand / 60;
        d = f(t, x) - rhs_written_out(t, x, p);
        assert(max(abs(d)) < 1e-9 * max(1, max(abs(rhs_written_out(t, x, p)))), 'rhs mismatch');
    end
end

function test_steady_state_theory()
% Machine at frozen speed 1750 rpm:
%  (1) the time-domain model (trapezoidal, 100 us) settles to the torque of
%      the exact equivalent circuit;
%  (2) forward Euler at 50 us settles to the steady current predicted by
%      the discrete-time formula, not to the true one.
    m = scig_model(true);
    p = m.p;
    wr = 1750 * 2 * pi / 60 * p.P;
    f = m.rhs;
    x0 = [0; 0; 0; 0; wr];

    [t, X] = ode_fixed_step(f, [0 1.0], x0, 100e-6, 'trapezoidal');
    [~, Te] = m.outputs(X);
    Te_ss = mean(Te(t > 0.95));
    Te_eq = m.torque((p.n_sync - 1750) / p.n_sync);
    assert(abs(Te_ss / Te_eq - 1) < 2e-3, sprintf('torque %.1f vs %.1f', Te_ss, Te_eq));

    [t, X] = ode_fixed_step(f, [0 1.2], x0, 50e-6, 'euler');
    i = m.outputs(X);
    i_sim = max(abs(i(1, t > 1.1)));
    i_th = m.steady_current(50e-6, wr, 'euler');
    i_true = m.steady_current(50e-6, wr, 'exact');
    assert(abs(i_sim / i_th - 1) < 1e-3, sprintf('Euler current %.2f vs theory %.2f', i_sim, i_th));
    assert(i_th / i_true > 1.15, 'Euler at 50 us should overstate the current noticeably');
end

function test_gbm_strong_order()
% Strong (pathwise) error on shared Brownian paths: Euler-Maruyama ~ h^0.5,
% Milstein ~ h^1.
    g = gbm_model();
    rng(5);
    S0 = 100; mu = 0.05; sigma = 0.4; T = 1; M = 4000; Nmax = 256;
    dW = sqrt(T / Nmax) * randn(M, Nmax);
    S_exact = g.simulate(S0, mu, sigma, T, dW, 'log_exact');
    Ns = [16 32 64 128 256];
    e_em = zeros(size(Ns)); e_mil = e_em;
    for k = 1:numel(Ns)
        c = Nmax / Ns(k);
        dWc = squeeze(sum(reshape(dW, M, c, Ns(k)), 2));
        e_em(k)  = mean(abs(g.simulate(S0, mu, sigma, T, dWc, 'euler')    - S_exact));
        e_mil(k) = mean(abs(g.simulate(S0, mu, sigma, T, dWc, 'milstein') - S_exact));
    end
    p_em = convergence_order(T ./ Ns, e_em);
    p_mil = convergence_order(T ./ Ns, e_mil);
    assert(abs(p_em - 0.5) < 0.15, sprintf('Euler-Maruyama strong order %.2f', p_em));
    assert(abs(p_mil - 1.0) < 0.15, sprintf('Milstein strong order %.2f', p_mil));
end

function test_gbm_weak_and_pricing()
% Weak order 1 from exact scheme moments; Black-Scholes reference values;
% the log-exact scheme is unbiased even with a single time step.
    g = gbm_model();
    [m1, m2, e1, e2] = g.moments(100, 0.05, 0.3, 1, 64, 'euler');
    [~, m2b] = g.moments(100, 0.05, 0.3, 1, 128, 'euler');
    ratio = (m2 - e2) / (m2b - e2);
    assert(abs(ratio - 2) < 0.05, sprintf('halving h should halve the weak error (ratio %.3f)', ratio));
    assert(m1 < e1, 'Euler mean is biased low for mu > 0');

    C = g.bs_call(100, 100, 0.05, 0.2, 1);
    assert(abs(C - 10.4506) < 1e-4, sprintf('BS call %.5f', C));
    P = C - 100 + 100 * exp(-0.05);                % put via parity
    assert(P > 0 && abs(P - 5.5735) < 1e-4, sprintf('put %.5f', P));

    rng(6);
    M = 400000;
    S = g.simulate(100, 0.05, 0.2, 1, randn(M, 1), 'log_exact');
    pay = exp(-0.05) * max(S - 100, 0);
    se = std(pay) / sqrt(M);
    assert(abs(mean(pay) - C) < 4 * se, sprintf('log-exact MC %.4f vs %.4f (se %.4f)', mean(pay), C, se));
end

% ---- helpers ----

function dx = rhs_written_out(t, x, p)
% The machine equations with every current computed explicitly.
    vds =  p.V_ph_pk * sin(p.ws * t);
    vqs = -p.V_ph_pk * cos(p.ws * t);

    lds = x(1); lqs = x(2); ldr = x(3); lqr = x(4); wr = x(5);
    ids = (p.Lr * lds - p.Lm * ldr) / p.D;
    iqs = (p.Lr * lqs - p.Lm * lqr) / p.D;
    idr = (p.Ls * ldr - p.Lm * lds) / p.D;
    iqr = (p.Ls * lqr - p.Lm * lqs) / p.D;

    Te = 1.5 * p.P * (lds * iqs - lqs * ids);
    dx = [vds - p.Rs * ids;
          vqs - p.Rs * iqs;
          -p.Rr * idr - wr * lqr;
          -p.Rr * iqr + wr * ldr;
          0];
    if ~p.fixed_speed
        dx(5) = (p.P / p.J) * (Te - p.Tm);
    end
end

function [p, c] = convergence_order(h, err)
%CONVERGENCE_ORDER  Fit err ~ c * h^p by least squares in log-log space.
%
%   [p, c] = convergence_order(h, err)
%   Points with non-finite or non-positive error are ignored.

    ok = isfinite(err) & err > 0 & isfinite(h) & h > 0;
    q = polyfit(log(h(ok)), log(err(ok)), 1);
    p = q(1);
    c = exp(q(2));
end
