%% Tea sub-study: coffee only vs coffee + green tea
% Uses EXACTLY the same baseline as the smoking sub-study (caffeine_smoking.m):
%   same ODEs, same k_a and V_d, same two coffees (100 mg at 08:00 and 14:00),
%   same 5,000 baseline people (same random seed and half-life distribution).
% The only change is the tea: 30 mg of caffeine, 1 h after each coffee.
%
% Model (gut -> blood):
%   dA_g/dt = -k_a*A_g
%   dA_c/dt =  k_a*A_g - k_e*A_c
%   C = A_c / V_d,      k_e = ln(2) / t_half
% Each drink adds its caffeine to A_g at the moment it is drunk (F = 1).

clear; clc; close all;
rng(212);                         % same seed -> identical baseline people to the smoking sub-study

%% 1. Shared baseline (identical to caffeine_smoking.m) ----------------------
k_a = 4.43;                       % absorption rate (1/h) - fitted to Teekachunhatean et al. 2013
V_d = 39.9;                       % apparent volume (L)   - same fit
coffee_t  = [0 6];                % hours after 08:00 -> 08:00 and 14:00
coffee_mg = [100 100];            % mg caffeine per coffee
t_end = 24; t_out = (0:0.05:t_end)';
i22 = find(abs(t_out-14) < 1e-9); % 22:00 (bedtime)
mu = 4.3; sd = 1.5;               % baseline half-life (h), Seng et al. 2009
N  = 5000;                        % simulated people
opts = odeset('RelTol',1e-6,'AbsTol',1e-9);

%% 2. Tea scenario -----------------------------------------------------------
tea_delay = 1;                    % tea 1 h after each coffee (must be > 0)
tea_mg    = 30;                   % caffeine per cup of green tea (mg), typical ~29 mg
tea_t     = coffee_t + tea_delay; % 09:00 and 15:00
[all_t, k] = sort([coffee_t, tea_t]);
all_mg = [coffee_mg, tea_mg*ones(size(tea_t))];
all_mg = all_mg(k);
thr = 1.5;                        % sleep threshold (mg/L), derived from published sleep trials via this model:
                                  %   100 mg 4 h before bed -> 1.36 mg/L, no effect (Gardiner et al. 2025, Sleep)
                                  %   400 mg 12 h before bed -> 1.50 mg/L, delayed sleep onset (Gardiner et al. 2025)
                                  %   400 mg 6 h before bed -> 3.95 mg/L, ~1.1 h less sleep (Drake et al. 2013, JCSM)

%% 3. Monte Carlo: the same random people drink both schedules ------------------
s = sqrt(log(1 + (sd/mu)^2)); m = log(mu) - s^2/2;
t_half = exp(m + s*randn(N,1));   % lognormal half-lives (always positive)
k_e    = log(2) ./ t_half;

C_cof = zeros(numel(t_out), N);   % coffee only (= baseline)
C_all = zeros(numel(t_out), N);   % coffee + tea
for p = 1:N
    C_cof(:,p) = simulate_person(k_a, k_e(p), V_d, coffee_t, coffee_mg, t_out, opts);
    C_all(:,p) = simulate_person(k_a, k_e(p), V_d, all_t,    all_mg,    t_out, opts);
end
C_tea = C_all - C_cof;            % tea's own contribution (the model is linear, so they add)

%% 4. Statistics ---------------------------------------------------------------
A22_cof = C_cof(i22,:)' * V_d;    A22_all = C_all(i22,:)' * V_d;   % mg left at 22:00
C22_cof = C_cof(i22,:)';          C22_all = C_all(i22,:)';         % mg/L at 22:00
Cmax_cof = max(C_cof)';           Cmax_all = max(C_all)';          % daily peak (mg/L)

fprintf('\n===== TEA SUB-STUDY (N = %d, same people in both scenarios) =====\n', N);
report('Caffeine left in body at 22:00 (mg)', A22_cof, A22_all);
report('Concentration at 22:00 (mg/L)',       C22_cof, C22_all);
report('Peak concentration (mg/L)',           Cmax_cof, Cmax_all);
[mx, hx] = mean_ci(A22_all - A22_cof);
fprintf('\nExtra caffeine at 22:00 from the two teas: %.1f mg (95%% CI %.1f to %.1f)\n', mx, mx-hx, mx+hx);
fprintf('Share above %.1f mg/L at 22:00: coffee only %.1f%%, coffee + tea %.1f%%\n', ...
    thr, 100*mean(C22_cof > thr), 100*mean(C22_all > thr));

%% 5. Figure (shared colour scheme) ------------------------------------------------
col_base   = [0.00 0.45 0.74];    % baseline (coffee only) - blue
col_factor = [0.85 0.33 0.10];    % factor being studied (coffee + tea) - orange
col_ref    = [0.357 0.404 0.439]; % reference lines - slate grey
col_thr    = [0.30 0.30 0.30];    % threshold - dark grey
band_alpha = 0.18;

outdir = fullfile(pwd, 'figures'); if ~exist(outdir,'dir'), mkdir(outdir); end
tclock = 8 + t_out;
f5 = figure('Color','w','Position',[100 100 1000 520]); theme(f5,'light'); hold on;
fill([tclock; flipud(tclock)], [prctile_base(C_cof,5); flipud(prctile_base(C_cof,95))], col_base, ...
    'FaceAlpha',band_alpha, 'EdgeColor','none', 'HandleVisibility','off');
fill([tclock; flipud(tclock)], [prctile_base(C_all,5); flipud(prctile_base(C_all,95))], col_factor, ...
    'FaceAlpha',band_alpha, 'EdgeColor','none', 'HandleVisibility','off');
plot(tclock, mean(C_cof,2), 'Color',col_base,   'LineWidth',3,   'DisplayName','Baseline (coffee only)');
plot(tclock, mean(C_all,2), 'Color',col_factor, 'LineWidth',3,   'DisplayName','Coffee + green tea');
plot(tclock, mean(C_tea,2), '--', 'Color',col_factor, 'LineWidth',2, 'DisplayName','Green tea only');
for j = 1:numel(coffee_t)
    xline(8+coffee_t(j), '--', sprintf('Coffee %d', j), 'Color',col_ref, 'LineWidth',1.5, ...
        'LabelVerticalAlignment','top', 'LabelOrientation','horizontal', 'HandleVisibility','off', 'FontSize',13);
    xline(8+tea_t(j), ':', 'Tea', 'Color',col_ref, 'LineWidth',1.5, ...
        'LabelVerticalAlignment','middle', 'LabelOrientation','horizontal', 'HandleVisibility','off', 'FontSize',12);
end
yline(thr, '-', 'Sleep threshold 1.5 mg/L', 'Color',col_thr, 'LineWidth',1.2, ...
    'LabelHorizontalAlignment','right', 'HandleVisibility','off', 'FontSize',12);
xline(22, '--k', 'Bedtime 22:00', 'LineWidth',1.5, 'LabelVerticalAlignment','bottom', 'HandleVisibility','off', 'FontSize',13);
ylim([0 4.5]); xlim([8 32]);
xticks(8:4:32); xticklabels({'08:00','12:00','16:00','20:00','00:00','04:00','08:00'});
ylabel('Caffeine in blood (mg/L)'); xlabel('Time of day');
legend('Location','northeast'); set(gca,'FontSize',16); box on; grid on;
exportgraphics(f5, fullfile(outdir,'fig5_tea_daily.png'), 'Resolution',200);
fprintf('\nFigure saved to %s\n', fullfile(outdir,'fig5_tea_daily.png'));

%% ===== Local functions (same as caffeine_smoking.m) ============================
function C = simulate_person(k_a, k_e, V_d, dose_times, dose_mg, t_out, opts)
% Solve the gut->blood ODE with ode45, adding each dose to the gut at its time.
    x = [0; 0];  C = zeros(size(t_out));
    seg = [dose_times(:); t_out(end)];
    rhs = @(t,x) [-k_a*x(1); k_a*x(1) - k_e*x(2)];
    for j = 1:numel(dose_times)
        x(1) = x(1) + dose_mg(j);
        idx  = t_out >= seg(j) & t_out <= seg(j+1);
        tt   = t_out(idx);
        if numel(tt) < 3, tt = linspace(seg(j), seg(j+1), 3)'; end
        [~, X] = ode45(rhs, tt, x, opts);
        C(idx) = X(1:nnz(idx),2) / V_d;
        x = X(end,:)';
    end
end

function report(label, a, b)
% Mean +/- 95% CI for both scenarios and a two-sample t-test (ttest2, as in Lab 4)
    [ma, ha] = mean_ci(a); [mb, hb] = mean_ci(b);
    [~, p, ~, st] = ttest2(a, b);
    fprintf('\n%s\n  Coffee only    %8.3f (95%% CI %.3f to %.3f)\n  Coffee + tea   %8.3f (95%% CI %.3f to %.3f)\n  t = %.1f, p = %.2g\n', ...
        label, ma, ma-ha, ma+ha, mb, mb-hb, mb+hb, st.tstat, p);
end

function [m, hw] = mean_ci(x)
% Mean and half-width of the 95% confidence interval: x_bar +/- t * s/sqrt(n)
    n = numel(x); m = mean(x);
    hw = tinv(0.975, n-1) * std(x) / sqrt(n);
end

function y = prctile_base(X, pct)
% Row-wise percentile of matrix X (columns = people)
    Xs = sort(X, 2); n = size(X,2);
    pos = 1 + (n-1)*pct/100; lo = floor(pos); hi = ceil(pos); w = pos - lo;
    y = (1-w)*Xs(:,lo) + w*Xs(:,hi);
end
