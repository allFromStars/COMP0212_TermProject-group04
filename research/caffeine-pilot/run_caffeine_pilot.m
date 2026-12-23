function run_caffeine_pilot(saveDiagnostics)
% Default: three figures and three tables in output/.
% Use run_caffeine_pilot(true) for all four report figures, diagnostics and sensitivity runs.
% Model: G'=-ka*G, B'=ka*G-ke*B, C=B/V. V is apparent volume V/F.
% Units: h, mg oral-dose equivalents, 1/h, L and mg/L.
if nargin < 1, saveDiagnostics = false; end
validateattributes(saveDiagnostics, {'logical'}, {'scalar'});
root = fileparts(mfilename('fullpath'));
out = fullfile(root, 'output');
if ~exist(out, 'dir'), mkdir(out); end
diag = fullfile(out, 'diagnostics');
if saveDiagnostics && ~exist(diag, 'dir'), mkdir(diag); end
S = readtable(fullfile(root, 'data', 'teekachunhatean2013_oral_summary.csv'), TextType='string', Delimiter=',', NumHeaderLines=0);
P = readtable(fullfile(root, 'data', 'teekachunhatean2013_protocol.csv'), Delimiter=',', NumHeaderLines=0);
L = readtable(fullfile(root, 'data', 'lin2022_saliva_summary.csv'), TextType='string', Delimiter=',', NumHeaderLines=0);
getMean = @(name) S.mean(S.metric == name);
D = P.dose_mg;
checkSummary = table;

%% Summary-based consistency checks, separate from the fitted model
ke = log(2) / getMean("half_life");
tp = getMean("tmax");
ka = fzero(@(a) log(a/ke)/(a-ke) - tp, [ke*1.0001, 100]);
V = D*ka/(ka-ke)*(exp(-ke*tp)-exp(-ka*tp))/getMean("cmax");
summaryParameters = table(ka,ke,V,log(2)/ke,'VariableNames', ...
    {'ka_per_h','ke_per_h','apparent_volume_L','half_life_h'});
t = unique([linspace(0,12,2401), tp])';
[C,X] = solveModel(t,0,D,ka,ke,V,1e-7,[0;0;0]);
[Ct,~] = solveModel(t,0,D,ka,ke,V,1e-10,[0;0;0]);
Ca = analytic(t,0,D,ka,ke,V);
C0 = analytic(t,0,D,Inf,ke,V);
auc1 = trapz(t,C); auc0 = trapz(t,C0);
metric = ["auc_0_12";"auc_inf"];
observed = [getMean("auc_0_12");getMean("auc_inf")];
candidate = [auc1;D/(V*ke)]; baseline = [auc0;D/(V*ke)];
summaryChecks = table(metric,observed,baseline,candidate,100*(candidate./observed-1), ...
    'VariableNames',{'metric','observed','baseline','candidate','candidate_error_percent'});
for j=1:2
    checkSummary = addCheck(checkSummary,"summary_consistency",metric(j),candidate(j),observed(j), ...
        "mg*h/L","diagnostic","Summary-matched parameters; same-study comparison, not the curve fit.");
end

% Saliva endpoint ratios assume stable scaling and negligible background.
W = sortrows(L(L.condition=="acute_caffeine_deprivation" & L.analyte=="caffeine",:),'sample_id');
observedRatio = W.mean_mg_L(end)/W.mean_mg_L(1);
checkSummary = addCheck(checkSummary,"external","summary_parameter_decay_ratio",exp(-ke*19),observedRatio, ...
    "ratio","review_required","43 h / 24 h group means; separate study and measurement matrix.");

%% Numerical verification
tr = unique([linspace(0,20,2001),6])';
[Cr,~] = solveModel(tr,[0,6],[100,100],ka,ke,V,1e-9,[0;0;0]);
[Cn,~] = solveModel(tr,[],[],ka,ke,V,1e-9,[0;20;0]);
checkNames = ["single_dose_max_abs_error";"repeat_dose_max_abs_error"; ...
    "nonzero_initial_max_abs_error";"mass_balance_max_error"; ...
    "auc_relative_tolerance_change";"minimum_state"];
values = [max(abs(C-Ca));max(abs(Cr-analytic(tr,[0,6],[100,100],ka,ke,V))); ...
    max(abs(Cn-20/V*exp(-ke*tr)));max(abs(sum(X,2)-D)); ...
    abs(trapz(t,Ct)-auc1)/auc1;min(X(:))];
limits = [1e-5;1e-5;1e-5;1e-5;0.01;-1e-8];
units = ["mg/L";"mg/L";"mg/L";"mg";"fraction";"mg"];
passed = [values(1:5)<limits(1:5);values(6)>limits(6)];
for j=1:6
    status="pass"; if ~passed(j), status="fail"; end
    note="Value must be below reference.";
    if j==6, note="Value must exceed reference."; end
    checkSummary = addCheck(checkSummary,"numerical_summary",checkNames(j),values(j),limits(j),units(j),status,note);
end
writetable(checkSummary,fullfile(out,'checks.csv'));
assert(all(passed),'A numerical verification failed. See output/checks.csv.');

if saveDiagnostics
    writetable(summaryParameters,fullfile(diag,'summary_parameters.csv'));
    writetable(summaryChecks,fullfile(diag,'summary_checks.csv'));
    f = figure('Visible','off','Position',[100,100,1100,450]);
    if isprop(f,'Theme'), theme(f,'light'); end
    subplot(1,2,1);
    plot(t,C0,'--',t,C,'-','LineWidth',1.6); hold on;
    plot(tp,getMean("cmax"),'ko','MarkerFaceColor','k');
    xlabel('Hours after intake'); ylabel('Plasma caffeine (mg/L)');
    legend('Instant absorption baseline','Absorption model','Published mean peak anchor','Location','northeast');
    title('Summary matching; separate from curve fitting'); grid on;
    subplot(1,2,2);
    bar([observed,baseline,candidate]);
    xticklabels({'AUC 0-12 h','AUC 0-infinity'}); ylabel('AUC (mg h/L)');
    legend('Published summary','Baseline','Absorption model','Location','northwest');
    title('Same-study summary checks');
    exportgraphics(f,fullfile(diag,'summary_anchor_check.png'),'Resolution',180); close(f);
end

%% Fit both models to six plasma observations from the single-dose experiment
R=readtable(fullfile(root,'data','teekachunhatean2013_cc_digitized.csv'), ...
    TextType='string',Delimiter=',',NumHeaderLines=0);
train=R.split=="calibration"; test=R.split=="holdout";
opts=optimset('Display','off','MaxFunEvals',5000,'MaxIter',2500,'TolX',1e-9,'TolFun',1e-11);
fitRows=[];
for a=[1,3,10]
    for h=[3,5,8]
        e=log(2)/h;
        [q,sse]=fminsearch(@(q) curveLoss(q,R.time_h(train),R.mean_mg_L(train),D,false), ...
            [log(e),log(a-e),log(40)],opts);
        fitRows(end+1,:)=[sse,exp(q(1))+exp(q(2)),exp(q(1)),exp(q(3))];
    end
end
% These fitted parameters replace the summary-matched values for scenarios.
fitRows=sortrows(fitRows,1); ka=fitRows(1,2); ke=fitRows(1,3); V=fitRows(1,4);
[qb,~]=fminsearch(@(q) curveLoss(q,R.time_h(train),R.mean_mg_L(train),D,true), ...
    [log(0.14),log(40)],opts);
ke0=exp(qb(1)); V0=exp(qb(2));
fitCandidate=analytic(R.time_h,0,D,ka,ke,V);
fitBaseline=analytic(R.time_h,0,D,Inf,ke0,V0);
model=["instant_absorption";"gut_plus_central"];
trainRMSE=[sqrt(mean((fitBaseline(train)-R.mean_mg_L(train)).^2)); ...
    sqrt(mean((fitCandidate(train)-R.mean_mg_L(train)).^2))];
holdoutRMSE=[sqrt(mean((fitBaseline(test)-R.mean_mg_L(test)).^2)); ...
    sqrt(mean((fitCandidate(test)-R.mean_mg_L(test)).^2))];
modelEvaluation = table(model,[Inf;ka],[ke0;ke],[V0;V],log(2)./[ke0;ke],trainRMSE,holdoutRMSE, ...
    'VariableNames',{'model','ka_per_h','ke_per_h','apparent_volume_L','half_life_h','trainRMSE','holdoutRMSE'});
checkSummary = addCheck(checkSummary,"external","curve_fitted_decay_ratio",exp(-ke*19),observedRatio, ...
    "ratio","review_required","External late-decay discrepancy remains unresolved; not individual validation.");
tc=unique([linspace(0,12,2401),R.time_h'])';
[odeC,~]=solveModel(tc,0,D,ka,ke,V,1e-8,[0;0;0]);
[odeCt,~]=solveModel(tc,0,D,ka,ke,V,1e-11,[0;0;0]);
fitValues=[max(abs(odeC-analytic(tc,0,D,ka,ke,V))); ...
    abs(trapz(tc,odeC)-trapz(tc,odeCt))/trapz(tc,odeCt)];
fitNames=["analytical_max_abs_error";"auc_relative_tolerance_change"];
fitLimits=[1e-5;0.01]; fitUnits=["mg/L";"fraction"];
for j=1:2
    status="pass"; if ~(fitValues(j)<fitLimits(j)), status="fail"; end
    checkSummary = addCheck(checkSummary,"numerical_curve",fitNames(j),fitValues(j),fitLimits(j), ...
        fitUnits(j),status,"Value must be below reference.");
end
writetable(checkSummary,fullfile(out,'checks.csv'));
assert(all(fitValues<fitLimits),'Fitted curve numerical check failed. See output/checks.csv.');
writetable(modelEvaluation,fullfile(out,'model_evaluation.csv'));
f = figure('Visible','off','Color','w','Position',[100,100,1200,460]);
if isprop(f,'Theme'), theme(f,'light'); end
axes('Position',[0.08 0.16 0.62 0.79],'FontSize',14);
curves = plot(tc,analytic(tc,0,D,Inf,ke0,V0),'--',tc,odeC,'-','LineWidth',2.2);
hold on;
% Bars show the reading uncertainty of each digitized marker.
errorbar(R.time_h(train),R.mean_mg_L(train),R.extraction_envelope_mg_L(train),'ko','MarkerFaceColor','k');
errorbar(R.time_h(test),R.mean_mg_L(test),R.extraction_envelope_mg_L(test),'rs','MarkerFaceColor','w');
xlabel('Hours after coffee intake'); ylabel('Mean plasma caffeine (mg/L)'); grid on;
legend('Instant absorption','Gradual absorption','6 fitting points','4 withheld points','Location','northeast');
% Match each held-out error to the corresponding curve.
axes('Position',[0.74 0.16 0.25 0.79],'Visible','off');
text(0,0.90,'Holdout RMSE (mg/L)','FontSize',17,'FontWeight','bold');
modelLabels = ["Instant absorption","Gradual absorption"];
for k = 1:2
    y = 0.68 - (k-1)*0.40;
    text(0,y,modelLabels(k),'FontSize',16);
    text(0,y-0.16,sprintf('%.3f',holdoutRMSE(k)),'FontSize',32, ...
        'FontWeight','bold','Color',curves(k).Color);
end
exportgraphics(f,fullfile(out,'model_fit.png'),'Resolution',180); close(f);

%% Use the curve-fitted parameters to predict two 200 mg schedules
% t=0 is 08:00, t=14 is 22:00, and t=24 is next-day 08:00.
scheduleNames = ["200mg_08";"100mg_08_14"];
times = {0,[0,6]}; doses = {200,[100,100]};
ts = (0:0.01:24)';
f = figure('Visible','off','Position',[100,100,1100,450]);
if isprop(f,'Theme'), theme(f,'light'); end
labels = ["200 mg at 08:00","100 mg at 08:00 and 14:00"];
results = zeros(2,7);
for k=1:2
    a = analytic(ts,times{k},doses{k},ka,ke,V);
    b = analytic(ts,times{k},doses{k},Inf,ke0,V0);
    results(k,:) = [max(a(ts<=14)),a(ts==14),a(end),max(b(ts<=14)),b(ts==14),b(end),sum(doses{k})];
    hold on;
    plot(ts,a,'LineWidth',1.6,'DisplayName',labels(k));
end
xline(14,':','22:00','HandleVisibility','off');
xticks(0:2:24);
xticklabels(compose('%02d:00',mod(8:2:32,24)));
xlabel('Time of day'); ylabel('Plasma caffeine (mg/L)');
legend('Location','northeast'); grid on;
set(gca,'FontSize',14);
exportgraphics(f,fullfile(out,'schedule_comparison.png'),'Resolution',180); close(f);
scheduleMetrics = [table(scheduleNames),array2table(results,'VariableNames', ...
    {'candidate_peak_to_22','candidate_at_22','candidate_next_08','baseline_peak_to_22', ...
    'baseline_at_22','baseline_next_08','total_dose_mg'})];

%% Paired Monte Carlo simulation of evening concentrations
% Reuse each sampled half-life across both schedules.
rng(212,'twister'); n = 5000;
muH = getMean("half_life"); sdH = S.sd(S.metric=="half_life");
sigma = sqrt(log(1+(sdH/muH)^2)); mu = log(muH)-sigma^2/2;
half = exp(mu+sigma*randn(n,1));
c22 = zeros(n,2);
for j=1:n
    for k=1:2
        c22(j,k) = analytic(14,times{k},doses{k},ka,log(2)/half(j),V);
    end
end
delta = c22(:,2)-c22(:,1);
q = localQuantile(delta,[0.025,0.5,0.975]);
scheduleMetrics.paired_reference = ["";scheduleNames(1)];
pairedQuantiles = [nan(1,3);q];
scheduleMetrics.scenario_delta22_p025=pairedQuantiles(:,1);
scheduleMetrics.scenario_delta22_median=pairedQuantiles(:,2);
scheduleMetrics.scenario_delta22_p975=pairedQuantiles(:,3);
writetable(scheduleMetrics,fullfile(out,'schedule_metrics.csv'));

f = figure('Visible','off','Color','w','Position',[100,100,1100,430]);
if isprop(f,'Theme'), theme(f,'light'); end
% Both schedules use identical bin edges so the counts are directly comparable.
edges = linspace(0,ceil(max(c22(:))*2)/2,51);
colors = [0 0.447 0.741; 0.85 0.325 0.098];
hold on;
for k = 1:2
    histogram(c22(:,k),edges,'FaceColor',colors(k,:),'FaceAlpha',0.38, ...
        'EdgeColor',colors(k,:),'DisplayName',sprintf('%s (median %.2f mg/L)',labels(k),median(c22(:,k))));
end
for k = 1:2
    xline(median(c22(:,k)),'--','Color',colors(k,:),'LineWidth',2,'HandleVisibility','off');
end
xlim(edges([1,end]));
xlabel('Plasma caffeine concentration at 22:00 (mg/L)');
ylabel('Number of simulations');
legend('Location','northeast','FontSize',14);
set(gca,'FontSize',15,'Box','off','YGrid','on');
exportgraphics(f,fullfile(out,'monte_carlo.png'),'Resolution',160);
close(f);

%% Additional diagnostics are computed or saved only when requested
if saveDiagnostics
    writetable(array2table(fitRows,'VariableNames',{'sse','ka_per_h','ke_per_h','apparent_volume_L'}), ...
        fullfile(diag,'curve_multistart.csv'));
    writetable([R,table(fitBaseline,fitCandidate)],fullfile(diag,'curve_predictions.csv'));
    writetable(table(half,c22(:,1),c22(:,2),'VariableNames', ...
        {'half_life_h','c22_all_morning','c22_split_14'}), ...
        fullfile(diag,'scenario_draws.csv'));
    plot_half_life(half, mu, sigma, out);
    % Perturb calibration readings only; holdout readings stay fixed.
    rng(213,'twister'); perturb=zeros(100,5);
    for j=1:100
        y=R.mean_mg_L(train)+(2*rand(sum(train),1)-1).*R.extraction_envelope_mg_L(train);
        q=fminsearch(@(q) curveLoss(q,R.time_h(train),y,D,false), ...
            [log(ke),log(ka-ke),log(V)],opts);
        ej=exp(q(1)); aj=ej+exp(q(2)); vj=exp(q(3));
        perturb(j,:)=[aj,ej,vj,analytic(14,[0,6],[100,100],aj,ej,vj), ...
            sqrt(mean((analytic(R.time_h(test),0,D,aj,ej,vj)-R.mean_mg_L(test)).^2))];
    end
    writetable(array2table(perturb,'VariableNames',{'ka_per_h','ke_per_h','volume_L','split_c22_mg_L','holdout_rmse_mg_L'}), ...
        fullfile(diag,'extraction_sensitivity.csv'));
    sen = []; label = strings(0,1);
    for h=[2,4.87,8]
        sen(end+1,:)=[ka,h,analytic(14,[0,6],[100,100],ka,log(2)/h,V)];
        label(end+1,1)="half_life_sweep";
    end
    for a=[1,3,10]
        sen(end+1,:)=[a,log(2)/ke,analytic(14,[0,6],[100,100],a,ke,V)];
        label(end+1,1)="absorption_sweep";
    end
    writetable([table(label),array2table(sen,'VariableNames',{'ka_per_h','half_life_h','c22_mg_L'})], ...
        fullfile(diag,'sensitivity.csv'));
end
fprintf('Pilot complete. Main results: %s\n',out);
fprintf('Numerical checks passed. External decay checks still require review: checks.csv.\n');
disp(modelEvaluation);
disp(scheduleMetrics(:,{'scheduleNames','candidate_peak_to_22','candidate_at_22','scenario_delta22_median'}));
if saveDiagnostics, fprintf('Detailed diagnostics: %s\n',diag); end
end

function checks = addCheck(checks,category,name,value,reference,unit,status,note)
% Reference is a numerical limit or an observed value, as identified by category.
row=table(string(category),string(name),value,reference,string(unit),string(status),string(note), ...
    'VariableNames',{'category','check','value','reference','unit','status','note'});
if isempty(checks), checks=row; else, checks=[checks;row]; end
end

function loss=curveLoss(q,t,y,dose,isBaseline)
% SSE objective. q=[log(ke),log(V)] or [log(ke),log(ka-ke),log(V)].
ke=exp(q(1));
if isBaseline, ka=Inf; V=exp(q(2)); else, ka=ke+exp(q(2)); V=exp(q(3)); end
% Numerical guardrails, not empirical population ranges.
if ke<0.02 || ke>1 || V<5 || V>150 || (~isBaseline && ka>100)
    loss=1e9+sum(q.^2); return
end
loss=sum((analytic(t,0,dose,ka,ke,V)-y).^2);
end

function C = analytic(t,doseTimes,doses,ka,ke,V)
% Zero-initial-state analytical ODE response; dose contributions add linearly.
C = zeros(size(t));
for k=1:numel(doseTimes)
    use = t>=doseTimes(k); lag=t(use)-doseTimes(k);
    if isinf(ka)
        C(use)=C(use)+doses(k)/V*exp(-ke*lag);
        % Continuous limit avoids division by zero when ka equals ke.
    elseif abs(ka-ke)<1e-10
        C(use)=C(use)+doses(k)/V*ka*lag.*exp(-ke*lag);
    else
        C(use)=C(use)+doses(k)/V*ka/(ka-ke)*(exp(-ke*lag)-exp(-ka*lag));
    end
end
end

function [C,X] = solveModel(t,doseTimes,doses,ka,ke,V,tol,initial)
% Inputs: hours, mg, 1/h, L, tolerance, initial [G;B;E]. Outputs: C and X.
% E tracks eliminated mass for verification. X contains all three states.
% Split integration at dose times and add each intake to G.
knots=unique([0,doseTimes,t(end)]); X=nan(numel(t),3); state=initial;
opts=odeset('RelTol',tol,'AbsTol',tol*0.01,'NonNegative',1:3);
for k=1:numel(knots)-1
    left=knots(k); right=knots(k+1);
    state(1)=state(1)+sum(doses(doseTimes==left));
    sol=ode45(@(~,x)[-ka*x(1);ka*x(1)-ke*x(2);ke*x(2)],[left,right],state,opts);
    use=t>=left & t<=right;
    X(use,:)=deval(sol,t(use))'; state=deval(sol,right);
end
C=X(:,2)/V;
end

function q = localQuantile(x,p)
% Toolbox-free quantiles by interpolation between sorted ranks.
x=sort(x); pos=1+(numel(x)-1)*p; lo=floor(pos); hi=ceil(pos);
q=x(lo)'.*(hi-pos)+x(hi)'.*(pos-lo);
same=lo==hi; q(same)=x(lo(same));
end
