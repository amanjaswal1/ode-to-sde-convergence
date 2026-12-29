function make_figures()
%MAKE_FIGURES  Recreate every figure and number in README.md.
%   Plots are saved in figures/. No toolboxes. Takes a few minutes.
%   Monte Carlo digits depend slightly on the random number stream.
    close all;
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    t_start = tic;

    mac = scig_model();              % rotor speed is a state
    macf = scig_model(true);         % rotor speed frozen
    p = mac.p; f = mac.rhs; ff = macf.rhs;
    gbm = gbm_model();
    rpm2wr = @(n) n * 2 * pi / 60 * p.P;
    methods = {'euler', 'backward_euler', 'heun', 'trapezoidal', 'rk4'};
    names   = {'forward Euler (1)', 'backward Euler (1)', 'Heun (2)', 'trapezoidal (2)', 'RK4 (4)'};
    mcol    = {palette('red'), palette('orange'), palette('green'), palette('purple'), palette('blue')};

    %% Figure 1 - start-up transient: reference vs the original Euler setting ---
    x0 = [0; 0; 0; 0; rpm2wr(1750)];
    runs = {'rk4', 10e-6; 'euler', 50e-6; 'trapezoidal', 50e-6};
    res = struct();
    for k = 1:size(runs, 1)
        h = runs{k, 2};
        [t, X] = ode_fixed_step(f, [0 1], x0, h, runs{k, 1}, max(1, round(20e-6 / h)));
        [i, Te, nm] = mac.outputs(X);
        res(k).t = t; res(k).i = i; res(k).Te = Te; res(k).nm = nm;
        w = t > 0.9;
        res(k).Te_max = max(Te); res(k).Te_min = min(Te);
        res(k).i_ss = max(abs(i(1, w))); res(k).n_end = nm(end);
    end
    i_noload = mac.steady_current(1, rpm2wr(1800), 'exact');
    fprintf('\nStart-up from 1750 rpm, no load (direct-on-line, zero initial flux):\n');
    fprintf('  %-22s %10s %10s %14s %12s\n', 'method', 'Te max', 'Te min', 'i_a steady pk', 'speed 1 s');
    labels1 = {'RK4, 10 us (reference)', 'Euler, 50 us', 'trapezoidal, 50 us'};
    for k = 1:3
        fprintf('  %-22s %8.2f kN %8.2f kN %12.1f A %10.3f rpm\n', labels1{k}, res(k).Te_max/1e3, ...
                res(k).Te_min/1e3, res(k).i_ss, res(k).n_end);
    end
    fprintf('  equivalent-circuit no-load current at 1800 rpm: %.1f A peak\n', i_noload);
    fprintf('  Euler 50 us: peak torque %+.1f %%, steady current x%.1f vs reference\n', ...
            100 * (res(2).Te_max / res(1).Te_max - 1), res(2).i_ss / res(1).i_ss);

    fig = figure('Visible', 'off', 'Color', 'w');
    lc = {[0 0 0], palette('red'), palette('blue')};
    lw = [2.2 1.2 1.0];
    ls = {'-', '-', '--'};
    subplot(3, 1, 1); hold on;
    for k = 1:3
        plot(res(k).t, res(k).i(1, :) / 1e3, ls{k}, 'Color', lc{k}, 'LineWidth', lw(k));
    end
    grid on; box on; xlim([0 0.5]); ylim([-2 14]); ylabel('i_a [kA]');
    legend(labels1, 'Location', 'northeast');
    title('Direct-on-line start of a 3 MW induction generator from 1750 rpm');
    subplot(3, 1, 2); hold on;
    for k = 1:3
        plot(res(k).t, res(k).Te / 1e3, ls{k}, 'Color', lc{k}, 'LineWidth', lw(k));
    end
    grid on; box on; xlim([0 0.5]); ylabel('T_e [kN m]');
    subplot(3, 1, 3); hold on;
    for k = 1:3
        plot(res(k).t, res(k).nm, ls{k}, 'Color', lc{k}, 'LineWidth', lw(k));
    end
    grid on; box on; xlim([0 1]); ylabel('speed [rpm]'); xlabel('time [s]');
    save_png(fig, fullfile(out_dir, 'fig1_startup_transient.png'), 1000, 860);

    %% Figure 2 - convergence order and cost -----------------------------------
    T_end = 0.1;
    x0c = [0; 0; 0; 0; rpm2wr(1750)];
    [~, Xr, sr] = ode_fixed_step(f, [0 T_end], x0c, 1e-4 / 64, 'rk4', 6400);
    x_ref = Xr(:, end);
    [~, Xr2] = ode_fixed_step(f, [0 T_end], x0c, 1e-4 / 32, 'rk4', 3200);
    scale = [max(abs(Xr(1:4, :)), [], 2); 1];        % flux scale, speed in rad/s
    scale(5) = abs(x_ref(5));
    ref_err = max(abs(Xr2(:, end) - x_ref) ./ scale);
    hs = 1e-4 ./ [1 2 4 8 16];
    err = NaN(numel(methods), numel(hs)); work = err;
    for m = 1:numel(methods)
        for k = 1:numel(hs)
            [~, Xh, st] = ode_fixed_step(f, [0 T_end], x0c, hs(k), methods{m}, round(T_end / hs(k)));
            err(m, k) = max(abs(Xh(:, end) - x_ref) ./ scale);
            work(m, k) = st.n_f;
        end
    end
    fprintf('\nConvergence at t = %.1f s (max relative state error), reference RK4 h = %.3g us (self-check %.1e):\n', ...
            T_end, 1e6 * 1e-4 / 64, ref_err);
    ord = zeros(1, numel(methods));
    for m = 1:numel(methods)
        ok = err(m, :) > 50 * ref_err;
        ord(m) = convergence_order(hs(ok), err(m, ok));
        fprintf('  %-20s observed order %.2f   errors %s\n', names{m}, ord(m), mat2str(err(m, :), 2));
    end
    target = 1e-4;
    fprintf('  RHS evaluations to reach 1e-4 relative error (interpolated):\n');
    for m = 1:numel(methods)
        q = polyfit(log(err(m, :)), log(work(m, :)), 1);
        fprintf('    %-20s ~%.0f\n', names{m}, exp(polyval(q, log(target))));
    end

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 2, 1);
    for m = 1:numel(methods)
        loglog(hs * 1e6, err(m, :), 'o-', 'Color', mcol{m}, 'LineWidth', 1.6, 'MarkerFaceColor', mcol{m}); hold on;
    end
    grid on; box on; xlim([5 120]);
    xlabel('step size h [\mus]'); ylabel('relative error at t = 0.1 s');
    leg = cell(1, numel(methods));
    for m = 1:numel(methods), leg{m} = sprintf('%s: slope %.2f', names{m}, ord(m)); end
    title('(a) Error vs step: slope = order');
    subplot(1, 2, 2);
    for m = 1:numel(methods)
        loglog(work(m, :), err(m, :), 'o-', 'Color', mcol{m}, 'LineWidth', 1.6, 'MarkerFaceColor', mcol{m}); hold on;
    end
    grid on; box on; xlim([5e2 1e7]);
    legend(leg, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);
    xlabel('right-hand-side evaluations'); ylabel('relative error at t = 0.1 s');
    title('(b) Error vs cost: RK4 wins by orders of magnitude');
    save_png(fig, fullfile(out_dir, 'fig2_convergence.png'), 1100, 620);

    %% Figure 3 - stability is not accuracy ------------------------------------
    wr_sync = rpm2wr(1800);
    lam = eig(mac.A(wr_sync));
    h_lim = min(-2 * real(lam) ./ abs(lam) .^ 2);      % |1 + h*lambda| <= 1
    fprintf('\nFrozen-speed eigenvalues at 1800 rpm: %s\n', mat2str(lam.', 4));
    fprintf('  forward-Euler step limit 2a/|lambda|^2 = %.1f us\n', h_lim * 1e6);

    h_grid = linspace(140e-6, 180e-6, 200);
    g_th = arrayfun(@(h) max(log(abs(1 + h * lam))) / h, h_grid);
    h_sim = [150 155 160 165 166 170 175] * 1e-6;
    g_sim = zeros(size(h_sim));
    for k = 1:numel(h_sim)
        h = h_sim(k); N = round(6 / h);
        [t, Xa] = ode_fixed_step(ff, [0 N*h], [0; 0; 0; 0; wr_sync], h, 'euler', 10);
        [~, Xb] = ode_fixed_step(ff, [0 N*h], [1e-3; 0; 0; 0; wr_sync], h, 'euler', 10);
        dd = sqrt(sum((Xa(1:4, :) - Xb(1:4, :)) .^ 2, 1));
        g_sim(k) = (log(max(dd(t > 5))) - log(max(dd(t > 3 & t <= 4)))) / 2;
    end
    fprintf('  perturbation growth rate [1/s], theory vs simulation:\n');
    for k = 1:numel(h_sim)
        fprintf('    h = %3.0f us: %+.3f vs %+.3f\n', h_sim(k) * 1e6, ...
                max(log(abs(1 + h_sim(k) * lam))) / h_sim(k), g_sim(k));
    end

    wr_m = rpm2wr(1750);
    h_ss = linspace(1e-6, 160e-6, 160);
    meth_ss = {'euler', 'backward_euler', 'trapezoidal'};
    e_ss = zeros(numel(meth_ss), numel(h_ss));
    i_ex = mac.steady_current(1, wr_m, 'exact');
    for m = 1:numel(meth_ss)
        for k = 1:numel(h_ss)
            e_ss(m, k) = 100 * (mac.steady_current(h_ss(k), wr_m, meth_ss{m}) / i_ex - 1);
        end
    end
    h_chk = [25 50 100] * 1e-6;
    e_chk = zeros(2, numel(h_chk));
    chk_meth = {'euler', 'trapezoidal'};
    for m = 1:2
        for k = 1:numel(h_chk)
            [t, Xs] = ode_fixed_step(ff, [0 1.2], [0; 0; 0; 0; wr_m], h_chk(k), chk_meth{m}, 1);
            ii = mac.outputs(Xs);
            e_chk(m, k) = 100 * (max(abs(ii(1, t > 1.1))) / i_ex - 1);
        end
    end
    fprintf('\nSteady-state current error at frozen 1750 rpm (exact %.1f A peak):\n', i_ex);
    for k = 1:numel(h_chk)
        fprintf('  h = %3.0f us: Euler theory %+.2f %% / simulated %+.2f %%;  trapezoidal theory %+.3f %% / simulated %+.3f %%\n', ...
                h_chk(k) * 1e6, 100 * (mac.steady_current(h_chk(k), wr_m, 'euler') / i_ex - 1), e_chk(1, k), ...
                100 * (mac.steady_current(h_chk(k), wr_m, 'trapezoidal') / i_ex - 1), e_chk(2, k));
    end

    % With the speed free (not frozen) the system is no longer LTI; check what
    % forward Euler actually does near the frozen-speed limit over 12 s.
    fprintf('\nFree-speed forward Euler, start at 1800 rpm, 12 s:\n');
    for h = [150e-6 155e-6]
        N = round(12 / h);
        [t, Xs] = ode_fixed_step(f, [0 N*h], [0; 0; 0; 0; wr_sync], h, 'euler', 1);
        [ii, ~, nn] = mac.outputs(Xs);
        fprintf('  h = %3.0f us: peak i_a in 6-8 s = %.0f A, in 10-12 s = %.0f A, final speed %.1f rpm\n', ...
                h * 1e6, max(abs(ii(1, t > 6 & t <= 8))), max(abs(ii(1, t > 10))), nn(end));
    end

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 2, 1); hold on;
    plot(h_grid * 1e6, g_th, '-', 'Color', 'k', 'LineWidth', 1.8);
    plot(h_sim * 1e6, g_sim, 'o', 'Color', palette('red'), 'MarkerFaceColor', palette('red'), 'MarkerSize', 7);
    plot([140 180], [0 0], 'k-', 'LineWidth', 0.5);
    plot(h_lim * 1e6 * [1 1], [-2 1], '--', 'Color', palette('grey'));
    text(h_lim * 1e6 + 0.5, -1.7, sprintf('limit %.1f \\mus', h_lim * 1e6), 'FontSize', 9);
    grid on; box on; xlim([140 180]); ylim([-2 1]);
    xlabel('forward Euler step h [\mus]'); ylabel('growth rate of a perturbation [1/s]');
    legend({'theory: max ln|1 + h\lambda| / h', 'simulation'}, 'Location', 'southoutside');
    title('(a) Stability limit: theory vs simulation');
    subplot(1, 2, 2); hold on;
    cs = {palette('red'), palette('orange'), palette('purple')};
    for m = 1:numel(meth_ss)
        plot(h_ss * 1e6, e_ss(m, :), '-', 'Color', cs{m}, 'LineWidth', 1.8);
    end
    plot(h_chk * 1e6, e_chk(1, :), 'o', 'Color', cs{1}, 'MarkerFaceColor', cs{1}, 'MarkerSize', 7);
    plot(h_chk * 1e6, e_chk(2, :), 's', 'Color', cs{3}, 'MarkerFaceColor', cs{3}, 'MarkerSize', 7);
    plot([0 160], [0 0], 'k-', 'LineWidth', 0.5);
    grid on; box on; xlim([0 160]); ylim([-60 110]);
    xlabel('step h [\mus]'); ylabel('steady-state current error [%]');
    legend({'forward Euler', 'backward Euler', 'trapezoidal', 'simulated (Euler)', 'simulated (trapezoidal)'}, ...
           'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 8);
    title('(b) Stable is not accurate (1750 rpm)');
    save_png(fig, fullfile(out_dir, 'fig3_stability_vs_accuracy.png'), 1100, 620);

    %% Figure 4 - model validation: torque-speed curve -------------------------
    n_curve = linspace(1500, 2100, 601);
    T_curve = mac.torque((p.n_sync - n_curve) / p.n_sync);
    n_pts = [1550 1650 1720 1760 1840 1880 1950 2050];
    T_pts = zeros(size(n_pts));
    for k = 1:numel(n_pts)
        [t, Xs] = ode_fixed_step(ff, [0 1.0], [0; 0; 0; 0; rpm2wr(n_pts(k))], 100e-6, 'trapezoidal', 1);
        [~, Tq] = mac.outputs(Xs);
        T_pts(k) = mean(Tq(t > 0.95));
    end
    T_eq = mac.torque((p.n_sync - n_pts) / p.n_sync);
    fprintf('\nTorque-speed check (time domain, trapezoidal 100 us, vs equivalent circuit):\n');
    fprintf('  max relative difference over %d speeds: %.3f %%\n', numel(n_pts), 100 * max(abs(T_pts ./ T_eq - 1)));
    [T_bk_m, kb] = max(T_curve); [T_bk_g, kg] = min(T_curve);
    fprintf('  breakdown torque: %+.1f kN m at %.0f rpm (motoring), %+.1f kN m at %.0f rpm (generating)\n', ...
            T_bk_m / 1e3, n_curve(kb), T_bk_g / 1e3, n_curve(kg));

    fig = figure('Visible', 'off', 'Color', 'w'); hold on;
    fill([1500 1800 1800 1500], [-80 -80 80 80], [0.93 0.95 0.98], 'EdgeColor', 'none');
    fill([1800 2100 2100 1800], [-80 -80 80 80], [0.98 0.95 0.92], 'EdgeColor', 'none');
    h_c = plot(n_curve, T_curve / 1e3, 'k-', 'LineWidth', 2);
    h_p = plot(n_pts, T_pts / 1e3, 'o', 'Color', palette('blue'), 'MarkerFaceColor', palette('blue'), 'MarkerSize', 8);
    plot([1500 2100], [0 0], 'k-', 'LineWidth', 0.5);
    text(1520, 70, 'motoring', 'FontSize', 10); text(1950, 70, 'generating', 'FontSize', 10);
    grid on; box on; xlim([1500 2100]); ylim([-80 80]); set(gca, 'Layer', 'top');
    xlabel('rotor speed [rpm]'); ylabel('steady-state torque [kN m]');
    legend([h_c h_p], {'equivalent circuit (exact)', 'time-domain model, settled'}, 'Location', 'southwest');
    title('Model check: dq simulation reproduces the steady-state torque-speed curve');
    save_png(fig, fullfile(out_dir, 'fig4_torque_speed_check.png'), 900, 520);

    %% Figure 5 - the same questions for SDEs: GBM and option pricing ----------
    rng(10);
    S0 = 100; mu = 0.05; sigma = 0.4; T = 1;
    M = 10000; Nmax = 1024;
    dW = sqrt(T / Nmax) * randn(M, Nmax);
    S_ex = gbm.simulate(S0, mu, sigma, T, dW, 'log_exact');
    Ns = 2 .^ (2:10);
    se_em = zeros(size(Ns)); se_mil = se_em; ci_em = se_em; ci_mil = se_em;
    for k = 1:numel(Ns)
        c = Nmax / Ns(k);
        dWc = squeeze(sum(reshape(dW, M, c, Ns(k)), 2));
        if Ns(k) == 1, dWc = dWc(:); end
        a = abs(gbm.simulate(S0, mu, sigma, T, dWc, 'euler') - S_ex);
        b = abs(gbm.simulate(S0, mu, sigma, T, dWc, 'milstein') - S_ex);
        se_em(k) = mean(a);  ci_em(k) = 1.96 * std(a) / sqrt(M);
        se_mil(k) = mean(b); ci_mil(k) = 1.96 * std(b) / sqrt(M);
    end
    p_em = convergence_order(T ./ Ns, se_em);
    p_mil = convergence_order(T ./ Ns, se_mil);
    clear dW
    fprintf('\nGBM (S0 = %g, mu = %g, sigma = %g, T = %g), %d shared Brownian paths:\n', S0, mu, sigma, T, M);
    fprintf('  strong order: Euler-Maruyama %.2f (theory 0.5), Milstein %.2f (theory 1.0)\n', p_em, p_mil);

    Nw = 2 .^ (0:10);
    we = zeros(2, numel(Nw));
    for k = 1:numel(Nw)
        [~, m2a, ~, e2] = gbm.moments(S0, mu, sigma, T, Nw(k), 'euler');
        [~, m2b] = gbm.moments(S0, mu, sigma, T, Nw(k), 'milstein');
        we(:, k) = abs([m2a; m2b] - e2) / e2;
    end
    fprintf('  weak order (exact second moment, no sampling noise): Euler %.2f, Milstein %.2f\n', ...
            convergence_order(T ./ Nw(5:end), we(1, 5:end)), convergence_order(T ./ Nw(5:end), we(2, 5:end)));

    % Monte Carlo price of an at-the-money call under risk-neutral GBM
    r = 0.05; sig_q = 0.2; K = 100;
    C_bs = gbm.bs_call(S0, K, r, sig_q, T);
    Np = 2 .^ (0:5); n_chunks = 20; Mc = 200000;
    sum_e = zeros(size(Np)); sq_e = sum_e; sum_x = 0; sq_x = 0;
    for ch = 1:n_chunks
        dWf = sqrt(T / Np(end)) * randn(Mc, Np(end));
        for k = 1:numel(Np)
            c = Np(end) / Np(k);
            dWc = squeeze(sum(reshape(dWf, Mc, c, Np(k)), 2));
            if Np(k) == 1, dWc = dWc(:); end
            pay = exp(-r * T) * max(gbm.simulate(S0, r, sig_q, T, dWc, 'euler') - K, 0);
            sum_e(k) = sum_e(k) + sum(pay); sq_e(k) = sq_e(k) + sum(pay .^ 2);
        end
        pay = exp(-r * T) * max(gbm.simulate(S0, r, sig_q, T, dWf, 'log_exact') - K, 0);
        sum_x = sum_x + sum(pay); sq_x = sq_x + sum(pay .^ 2);
    end
    Mt = n_chunks * Mc;
    price_em = sum_e / Mt; se_p = sqrt((sq_e / Mt - price_em .^ 2) / Mt);
    price_x = sum_x / Mt;  se_x = sqrt((sq_x / Mt - price_x ^ 2) / Mt);
    fprintf('\nAt-the-money call (S0 = K = 100, r = 5 %%, sigma = 20 %%, T = 1): Black-Scholes %.4f\n', C_bs);
    fprintf('  %d paths; Euler-Maruyama price by number of steps N (bias = MC - BS):\n', Mt);
    for k = 1:numel(Np)
        fprintf('    N = %2d: %.4f +/- %.4f (95%%)  bias %+.4f = %+.1f standard errors\n', Np(k), price_em(k), ...
                1.96 * se_p(k), price_em(k) - C_bs, (price_em(k) - C_bs) / se_p(k));
    end
    fprintf('  log-exact scheme (any N): %.4f +/- %.4f, bias %+.1f standard errors\n', price_x, 1.96 * se_x, (price_x - C_bs) / se_x);
    fprintf('  Euler bias order (N = 1..8): %.2f\n', convergence_order(T ./ Np(1:4), abs(price_em(1:4) - C_bs)));

    fig = figure('Visible', 'off', 'Color', 'w');
    subplot(1, 3, 1);
    loglog(T ./ Ns, se_em, 'o-', 'Color', palette('red'), 'LineWidth', 1.6, 'MarkerFaceColor', palette('red')); hold on;
    loglog(T ./ Ns, se_mil, 's-', 'Color', palette('blue'), 'LineWidth', 1.6, 'MarkerFaceColor', palette('blue'));
    hh = T ./ Ns;
    loglog(hh, se_em(end) * (hh / hh(end)) .^ 0.5, 'k:', 'LineWidth', 1.2);
    loglog(hh, se_mil(end) * (hh / hh(end)) .^ 1.0, 'k--', 'LineWidth', 1.2);
    grid on; box on; xlim([5e-4 0.5]); xlabel('step h'); ylabel('E|S_T^h - S_T|');
    legend({sprintf('Euler-Maruyama (%.2f)', p_em), sprintf('Milstein (%.2f)', p_mil), 'slope 1/2', 'slope 1'}, ...
           'Location', 'southoutside', 'FontSize', 8);
    title('(a) Strong error (same paths)');
    subplot(1, 3, 2);
    loglog(T ./ Nw, we(1, :), 'o-', 'Color', palette('red'), 'LineWidth', 1.6, 'MarkerFaceColor', palette('red')); hold on;
    loglog(T ./ Nw, we(2, :), 's-', 'Color', palette('blue'), 'LineWidth', 1.6, 'MarkerFaceColor', palette('blue'));
    loglog(T ./ Nw, we(1, end) * (Nw(end) ./ Nw), 'k--', 'LineWidth', 1.2);
    grid on; box on; xlim([5e-4 2]); xlabel('step h'); ylabel('relative error in E[S_T^2]');
    legend({'Euler-Maruyama', 'Milstein', 'slope 1'}, 'Location', 'southoutside', 'FontSize', 8);
    title('(b) Weak error (exact, no MC noise)');
    subplot(1, 3, 3); hold on;
    h_bs = plot([0.7 45], C_bs * [1 1], 'k-', 'LineWidth', 1.5);
    h_em = err_bars(Np, price_em, 1.96 * se_p, palette('red'), 'o-');
    h_x  = err_bars(Np * 1.1, price_x * ones(size(Np)), 1.96 * se_x * ones(size(Np)), palette('green'), 's');
    set(gca, 'XScale', 'log', 'XTick', Np, 'XTickLabel', arrayfun(@num2str, Np, 'UniformOutput', false));
    grid on; box on; xlim([0.7 45]); ylim([10.15 10.5]);
    xlabel('time steps N'); ylabel('call price (95% CI)');
    legend([h_bs h_em h_x], {'Black-Scholes', 'Euler-Maruyama', 'log-exact'}, ...
           'Location', 'southoutside', 'FontSize', 8);
    title('(c) MC option price: bias vs N');
    save_png(fig, fullfile(out_dir, 'fig5_sde_convergence.png'), 1300, 640);

    fprintf('\nTotal run time: %.0f s\n\n', toc(t_start));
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

function h = err_bars(x, y, e, color, marker)
%ERR_BARS  Points with vertical error bars.
    h = plot(x, y, marker, 'Color', color, 'MarkerFaceColor', color, ...
             'MarkerSize', 7, 'LineWidth', 1.4);
    for k = 1:numel(x)
        plot([x(k) x(k)], [y(k) - e(k), y(k) + e(k)], '-', 'Color', color, 'LineWidth', 1.4);
    end
end

function c = palette(name)
%PALETTE  Consistent colours for all figures in this repo.
    switch lower(name)
        case 'blue',   c = [0.000 0.447 0.741];
        case 'orange', c = [0.850 0.325 0.098];
        case 'green',  c = [0.466 0.674 0.188];
        case 'purple', c = [0.494 0.184 0.556];
        case 'red',    c = [0.800 0.100 0.150];
        case 'grey',   c = [0.450 0.450 0.450];
        case 'black',  c = [0.000 0.000 0.000];
        otherwise,     error('palette:name', 'Unknown colour "%s".', name);
    end
end

function save_png(fig, file, width_px, height_px)
%SAVE_PNG  Save a figure as a PNG at a fixed pixel size.
%   Forces the light theme first: MATLAB R2025a+ follows the desktop theme,
%   which would otherwise export dark figures with grey text.
    if isprop(fig, 'Theme')
        set(fig, 'Theme', 'light');
    end
    dpi = 150;
    set(fig, 'Units', 'pixels', 'Position', [50 50 width_px height_px]);
    set(fig, 'PaperUnits', 'inches', ...
             'PaperPosition', [0 0 width_px/dpi height_px/dpi], ...
             'PaperSize', [width_px/dpi height_px/dpi]);
    print(fig, file, '-dpng', sprintf('-r%d', dpi));
    fprintf('  saved %s\n', file);
end
