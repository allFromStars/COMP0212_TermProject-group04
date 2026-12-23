%% Caffeine in smokers vs baseline: ODE + Monte Carlo study
% Same two coffees for everyone (100 mg at 08:00 and 14:00).
% Only difference between groups: elimination half-life (smoking speeds up
% the liver enzyme CYP1A2 that breaks caffeine down).
%
% Model (gut -> blood):
%   dA_g/dt = -k_a*A_g
%   dA_c/dt =  k_a*A_g - k_e*A_c
%   C = A_c / V_d,      k_e = ln(2) / t_half
% Each coffee adds its dose D to A_g at the moment it is drunk.
%
% Randomness: each simulated person gets their own half-life, drawn from a
% lognormal distribution with the published mean and SD of their group.
%
% Statistics: ttest2 as in Lab 4 (Statistics and Machine Learning Toolbox).

clear; clc; close all;
rng(212);                         % fixed seed -> reproducible results

%% 1. Parameters ---------------------------------------------------------
k_a  = 4.43;      % absorption rate (1/h)        - fitted to Teekachunhatean et al. 2013 oral coffee data
V_d  = 39.9;      % apparent volume (L)          - same fit
dose_times = [0 6];      % hours after 08:00 -> 08:00 and 14:00
dose_mg    = [100 100];  % mg caffeine per coffee
t_end = 24;              % simulate until 08:00 next morning
t_out = (0:0.05:t_end)'; % output every 3 minutes
i22   = find(abs(t_out-14) < 1e-9);   % index of 22:00
i08   = numel(t_out);                 % index of 08:00 next day

% Published half-lives (mean, SD in hours) - Seng et al. 2009, 59 healthy men
groups(1).name = 'Baseline'; groups(1).mu = 4.3; groups(1).sd = 1.5;
groups(2).name = 'Smokers';     groups(2).mu = 3.0; groups(2).sd = 0.7;
N = 5000;                 % simulated people per group

opts = odeset('RelTol',1e-6,'AbsTol',1e-9);

%% 2. Monte Carlo simulation ---------------------------------------------
for g = 1:2
    % lognormal with the published mean and SD (always positive, right-skewed)
    s = sqrt(log(1 + (groups(g).sd/groups(g).mu)^2));
    m = log(groups(g).mu) - s^2/2;
    t_half = exp(m + s*randn(N,1));
    k_e    = log(2) ./ t_half;

    C = zeros(numel(t_out), N);
    for p = 1:N
        C(:,p) = simulate_person(k_a, k_e(p), V_d, dose_times, dose_mg, t_out, opts);
    end

    groups(g).t_half = t_half;
    groups(g).k_e    = k_e;
    groups(g).C      = C;
    groups(g).Cmax   = max(C)';          % peak during the day (mg/L)
    groups(g).C22    = C(i22,:)';        % at 22:00 (mg/L)
    groups(g).C08    = C(i08,:)';        % at 08:00 next day (mg/L)
    groups(g).A22    = groups(g).C22 * V_d;   % amount left in body at 22:00 (mg)
    fprintf('%s simulated.\n', groups(g).name);
end

%% 3. Statistics: means with 95% confidence intervals + two-sample t-test --
fprintf('\n===== RESULTS (N = %d per group) =====\n', N);
metrics = {'Cmax','Peak concentration (mg/L)'; 'C22','Concentration at 22:00 (mg/L)'; ...
           'A22','Caffeine left in body at 22:00 (mg)'; 'C08','Concentration at 08:00 next day (mg/L)'};
for k = 1:size(metrics,1)
    fprintf('\n%s\n', metrics{k,2});
    for g = 1:2
        [mu_x, hw] = mean_ci(groups(g).(metrics{k,1}));
        fprintf('  %-12s %8.3f  (95%% CI %.3f to %.3f)\n', groups(g).name, mu_x, mu_x-hw, mu_x+hw);
    end
    [~, pval, ~, st] = ttest2(groups(1).(metrics{k,1}), groups(2).(metrics{k,1})); tstat = st.tstat;   % two-sample t-test, as in Lab 4
    fprintf('  t = %.1f, p = %.2g\n', tstat, pval);
end
ratio22 = mean(groups(1).C22) / mean(groups(2).C22);
thr = 1.5;   % sleep threshold (mg/L): 100 mg 4 h before bed -> 1.36 mg/L no effect, 400 mg 12 h before -> 1.50 mg/L delayed sleep (Gardiner et al. 2025); Drake et al. 2013
fprintf('Share above %.1f mg/L at 22:00: %s %.1f%%, %s %.1f%%\n', thr, groups(1).name, 100*mean(groups(1).C22 > thr), groups(2).name, 100*mean(groups(2).C22 > thr));
fprintf('\nBaseline group has %.1fx the caffeine of smokers at 22:00.\n', ratio22);

%% 4. Verification: numerical solver vs exact (analytic) solution --------
k_e_test = log(2)/4.3;
C_num = simulate_person(k_a, k_e_test, V_d, dose_times, dose_mg, t_out, opts);
C_ex  = zeros(size(t_out));
for j = 1:numel(dose_times)
    tau = t_out - dose_times(j);  on = tau > 0;
    C_ex(on) = C_ex(on) + dose_mg(j)/V_d * k_a/(k_a-k_e_test) .* (exp(-k_e_test*tau(on)) - exp(-k_a*tau(on)));
end
fprintf('\nVerification: max |ODE - exact| = %.2e mg/L\n', max(abs(C_num - C_ex)));

%% 5. Validation -----------------------------------------------------------
% (a) Input check: sampled half-lives reproduce the published mean AND spread
for g = 1:2
    fprintf('%s half-life: simulated %.2f +/- %.2f h, published %.1f +/- %.1f h\n', ...
        groups(g).name, mean(groups(g).t_half), std(groups(g).t_half), groups(g).mu, groups(g).sd);
end
% (b) Black-box check against independent studies: how much faster do smokers clear caffeine?
model_ratio    = mean(groups(2).k_e) / mean(groups(1).k_e);
parsons_ratio  = 155/94;     % Parsons & Neims 1978: clearance 155 vs 94 mL/kg/h (13 vs 13 people)
vistisen_ratio = 7.8/4.7;    % Vistisen et al. 1992: CYP1A2 index, men 7.8 vs 4.7 (31 vs 103 people)
fprintf('Smoker/baseline elimination ratio: model %.2f, Parsons 1978 %.2f, Vistisen 1992 %.2f\n', ...
    model_ratio, parsons_ratio, vistisen_ratio);

%% 6. Figures --------------------------------------------------------------
outdir = fullfile(pwd, 'figures');
if ~exist(outdir,'dir'), mkdir(outdir); end
col = [0.00 0.45 0.74; 0.85 0.33 0.10];   % blue = baseline, orange = smokers
tclock = 8 + t_out;                       % clock time in hours (8 -> 32)

% Figure 1: caffeine over the day (mean + middle 90% of people)
f1 = figure('Color','w','Position',[100 100 1000 520]); theme(gcf,'light'); hold on;
for g = 1:2
    lo = prctile_base(groups(g).C, 5); hi = prctile_base(groups(g).C, 95);
    fill([tclock; flipud(tclock)], [lo; flipud(hi)], col(g,:), 'FaceAlpha',0.18, 'EdgeColor','none', 'HandleVisibility','off');
    plot(tclock, mean(groups(g).C,2), 'Color',col(g,:), 'LineWidth',3, 'DisplayName',groups(g).name);
end
xline(22, '--k', 'Bedtime 22:00', 'LineWidth',1.5, 'LabelVerticalAlignment','top', 'HandleVisibility','off', 'FontSize',13);
yline(1.5, '-', 'Sleep threshold 1.5 mg/L', 'Color',[0.30 0.30 0.30], 'LineWidth',1.2, 'LabelHorizontalAlignment','right', 'HandleVisibility','off', 'FontSize',12); ylim([0 4]);
for j = 1:numel(dose_times)
    xline(8+dose_times(j), '--', sprintf('Coffee %d', j), 'Color',[0.357 0.404 0.439], 'LineWidth',1.5, 'LabelVerticalAlignment','top', 'LabelOrientation','horizontal', 'HandleVisibility','off', 'FontSize',13);
end
xticks(8:4:32); xticklabels({'08:00','12:00','16:00','20:00','00:00','04:00','08:00'});
xlim([8 32]); ylabel('Caffeine in blood (mg/L)'); xlabel('Time of day');
legend('Location','northeast'); set(gca,'FontSize',16); box on; grid on;

exportgraphics(f1, fullfile(outdir,'fig1_daily_curves.png'), 'Resolution',200);

% Figure 2: caffeine left in the body at bedtime
f2 = figure('Color','w','Position',[100 100 1000 520]); theme(gcf,'light'); hold on;
edges = 0:4:140;
for g = 1:2
    histogram(groups(g).A22, edges, 'Normalization','probability', 'FaceColor',col(g,:), 'FaceAlpha',0.55, ...
        'EdgeColor','w', 'DisplayName', sprintf('%s: mean %.0f mg', groups(g).name, mean(groups(g).A22)));
end
for g = 1:2
    xline(mean(groups(g).A22), '-', 'Color',col(g,:), 'LineWidth',3, 'HandleVisibility','off');
end
xline(1.5*V_d, '-', sprintf('Sleep threshold (1.5 mg/L = %.0f mg)', 1.5*V_d), 'Color',[0.30 0.30 0.30], 'LineWidth',1.5, 'LabelVerticalAlignment','middle', 'HandleVisibility','off', 'FontSize',12); xlabel('Caffeine still in the body at 22:00 (mg)'); ylabel('Share of simulated people');
legend('Location','northeast'); set(gca,'FontSize',16); box on; grid on; xlim([0 140]);

exportgraphics(f2, fullfile(outdir,'fig2_bedtime_distribution.png'), 'Resolution',200);

% Figure 3: validation
f3 = figure('Color','w','Position',[100 100 1100 480]); theme(gcf,'light');
subplot(1,2,1); hold on;
x = linspace(0.5,12,400);
for g = 1:2
    histogram(groups(g).t_half, 0:0.25:12, 'Normalization','pdf', 'FaceColor',col(g,:), 'FaceAlpha',0.4, 'EdgeColor','none', 'HandleVisibility','off');
    s = sqrt(log(1 + (groups(g).sd/groups(g).mu)^2)); m = log(groups(g).mu) - s^2/2;
    plot(x, exp(-(log(x)-m).^2/(2*s^2))./(x*s*sqrt(2*pi)), 'Color',col(g,:), 'LineWidth',2.5, ...
        'DisplayName', sprintf('%s (published %.1f \\pm %.1f h)', groups(g).name, groups(g).mu, groups(g).sd));
end
xlabel('Half-life (h)'); ylabel('Probability density'); legend('Location','northeast'); xlim([0 12]);
title('Sampled vs published half-lives'); set(gca,'FontSize',14); box on; grid on;
subplot(1,2,2);
b = bar(categorical({'This model','Parsons 1978','Vistisen 1992'},{'This model','Parsons 1978','Vistisen 1992'}), ...
    [model_ratio parsons_ratio vistisen_ratio], 0.55);
b.FaceColor = 'flat'; b.CData = [0.30 0.30 0.30; 0.60 0.60 0.60; 0.60 0.60 0.60];
text(1:3, [model_ratio parsons_ratio vistisen_ratio]+0.06, compose('%.2fx',[model_ratio parsons_ratio vistisen_ratio]), ...
    'HorizontalAlignment','center','FontSize',14);
ylabel('Clearance ratio (smokers / non-smokers)'); ylim([0 2]);
title('Check against independent studies'); set(gca,'FontSize',14); box on; grid on;
exportgraphics(f3, fullfile(outdir,'fig3_validation.png'), 'Resolution',200);

fprintf('\nFigures saved to %s\n', outdir);

%% ===== Local functions =====================================================
function C = simulate_person(k_a, k_e, V_d, dose_times, dose_mg, t_out, opts)
% Solve the gut->blood ODE with ode45, adding each dose to the gut at its time.
    x = [0; 0];                        % [A_g; A_c] in mg, caffeine-free start
    C = zeros(size(t_out));
    seg = [dose_times(:); t_out(end)];
    rhs = @(t,x) [-k_a*x(1); k_a*x(1) - k_e*x(2)];
    for j = 1:numel(dose_times)
        x(1) = x(1) + dose_mg(j);      % coffee drunk -> caffeine enters gut
        idx  = t_out >= seg(j) & t_out <= seg(j+1);
        tt   = t_out(idx);
        if numel(tt) < 3, tt = linspace(seg(j), seg(j+1), 3)'; end
        [~, X] = ode45(rhs, tt, x, opts);
        C(idx) = X(1:nnz(idx),2) / V_d;
        x = X(end,:)';
    end
end

function [m, hw] = mean_ci(x)
% Mean and half-width of the 95% confidence interval: x_bar +/- t * s/sqrt(n)
    n = numel(x); m = mean(x);
    hw = t_crit(0.975, n-1) * std(x) / sqrt(n);
end

function q = t_crit(prob, df)
% Quantile of the t-distribution (base MATLAB, no toolbox)
    f = @(x) 1 - 0.5*betainc(df/(df + x^2), df/2, 0.5) - prob;
    q = fzero(f, [0 50]);
end

function y = prctile_base(X, pct)
% Row-wise percentile of matrix X (columns = people), base MATLAB
    Xs = sort(X, 2); n = size(X,2);
    pos = 1 + (n-1)*pct/100; lo = floor(pos); hi = ceil(pos); w = pos - lo;
    y = (1-w)*Xs(:,lo) + w*Xs(:,hi);
end
