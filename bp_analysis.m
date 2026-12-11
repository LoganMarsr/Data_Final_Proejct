%% =======================================================================
%  Hydrostatic Blood Pressure: Arm vs. Ankle - Final Project Analysis
%  -----------------------------------------------------------------------
%  Hypothesis: the ankle-minus-arm pressure difference is set by the
%  hydrostatic column of blood between the two cuff locations:
%
%        dP_theory = rho_blood * g * dh        (converted to mmHg)
%
%  Figures produced (saved to ./figures as 300-dpi PNGs):
%    Fig 1  Calibration of the Vernier BP sensor (needs calibration data)
%    Fig 2  Raw data example: Vernier cuff-pressure trace
%    Fig 3  MAIN: measured vs. theoretical dP with uncertainties
%    Fig 4  Statistics: interaction plots for the 2-way ANOVA
%    Fig 5  Normal probability plot + residual plot
%
%  Statistics printed to the Command Window and saved to
%  ./figures/stats_results.txt:
%    - Paired t-test, ankle vs. arm (MAP, or systolic & diastolic - see pressureMode)
%    - Paired t-test, measured dP vs. theoretical dP
%    - 2-way ANOVA, Location (arm/ankle) x Gender (M/F)
%        * repeated-measures version (fitrm/ranova) - correct for paired data
%        * classical anovan version, for reference
%
%  Requires: Statistics and Machine Learning Toolbox, MATLAB R2020b+
%  =======================================================================

clear; clc; close all;

%% ---------------------------- User settings ----------------------------
dataFile   = 'Data_final_Project.xlsx';   % arm/ankle dataset
rawFile    = 'Logan_Vernier.csv';         % Vernier raw export (Fig 2)
rawRun     = 1;                           % which Vernier run to show
outDir     = 'figures';

% Which pressure(s) to analyze:
%   'MAP'    -> mean arterial pressure, MAP = DBP + (SBP - DBP)/3
%   'SysDia' -> systolic and diastolic analyzed separately
pressureMode = 'MAP';

% Physical constants
rho        = 1060;      % kg/m^3, density of whole blood
u_rho      = 10;        % kg/m^3, uncertainty (range ~1050-1070)
g          = 9.81;      % m/s^2
Pa2mmHg    = 1/133.322;

% Measurement uncertainties (edit to match your equipment)
u_h        = 0.25*0.0254;   % m, height reading per location (+/-0.25 in)
u_cuff     = 3;             % mmHg, cuff/sensor accuracy per reading

% Physiological limits used to flag data-entry errors
validSys   = [60 260];      % mmHg
validDia   = [30 200];      % mmHg

% ---- Calibration data (Fig 1) -----------------------------------------
% Enter paired readings: reference instrument vs. Vernier sensor (mmHg).
% Leave empty to skip the calibration figure.
cal.reference = [];      % e.g. aneroid manometer / clinical cuff readings
cal.sensor    = [];      % Vernier readings at the same pressures
cal.refName   = 'Reference manometer';

%% ---------------------------- Plot styling -----------------------------
fontBase = 16;      % <-- main font size for ALL figures (axes, labels, ticks).
                    %     Legends and line labels use fontBase-2.
if ~exist(outDir, 'dir'), mkdir(outDir); end
set(groot, 'defaultAxesFontName', 'Helvetica', 'defaultAxesFontSize', fontBase, ...
           'defaultAxesTitleFontSizeMultiplier', 1.1, 'defaultAxesLabelFontSizeMultiplier', 1.0, ...
           'defaultTextFontSize', fontBase, ...
           'defaultAxesLineWidth', 0.8, 'defaultLineLineWidth', 1.3, ...
           'defaultAxesBox', 'on', 'defaultAxesTickDir', 'out', ...
           'defaultFigureColor', 'w');

C.M    = [0.00 0.45 0.74];   % male
C.F    = [0.85 0.33 0.10];   % female
C.th   = [0.30 0.30 0.30];   % theory
C.band = [0.75 0.75 0.75];

%% ------------------------------ Load data ------------------------------
num    = readmatrix(dataFile, 'NumHeaderLines', 1);
txt    = readcell(dataFile);
gender = categorical(strtrim(string(txt(2:size(num,1)+1, 1))), {'M','F'});

id      = num(:,2);
armSys  = num(:,3);   armDia  = num(:,4);   hArm  = num(:,6);   % m
ankleSys = num(:,7);   ankleDia = num(:,8);   hAnkle = num(:,10);  % m
dh      = hArm - hAnkle;                                          % m
n       = numel(id);

% Documented data-entry corrections
ankleDia(id == 28) = 118;    % recorded as 11 mmHg; correct value is 118

% Flag impossible values (data-entry errors) -> NaN
[armSys,  ankleSys] = flagInvalid(armSys,  ankleSys, validSys, id, 'systolic');
[armDia,  ankleDia] = flagInvalid(armDia,  ankleDia, validDia, id, 'diastolic');

%% ----------------------- Theory and uncertainties ----------------------
dPth   = rho*g*dh*Pa2mmHg;                                    % mmHg
u_dh   = sqrt(2)*u_h;
u_dPth = dPth .* sqrt((u_rho/rho)^2 + (u_dh./dh).^2);         % propagated

% Build the list of pressures to analyze: {name, arm, ankle, marker}
switch upper(pressureMode)
    case 'MAP'
        armMAP   = armDia  + (armSys  - armDia )/3;
        ankleMAP  = ankleDia + (ankleSys - ankleDia)/3;
        measures = {'MAP', armMAP, ankleMAP, 'o'};
        u_meas   = u_cuff;      % MAP is a weighted average of SBP and DBP;
                                % conservatively keep the per-reading uncertainty
    case 'SYSDIA'
        measures = {'Systolic',  armSys, ankleSys, 'o'; ...
                    'Diastolic', armDia, ankleDia, 's'};
        u_meas   = u_cuff;
    otherwise
        error('pressureMode must be ''MAP'' or ''SysDia''.');
end
nP    = size(measures, 1);
u_dPm = sqrt(2)*u_meas;                                       % measured dP

%% ================== FIGURE 1: Calibration ==============================
if isempty(cal.reference) || isempty(cal.sensor)
    warning(['No calibration data entered - Figure 1 skipped. ', ...
             'Fill in cal.reference and cal.sensor at the top of the script.']);
else
    x  = cal.reference(:);  y = cal.sensor(:);
    pf = polyfit(x, y, 1);   yfit = polyval(pf, x);
    R2 = 1 - sum((y-yfit).^2)/sum((y-mean(y)).^2);
    res = y - yfit;

    f1 = figure('Name','Calibration','Position',[100 100 700 780]);
    tl = tiledlayout(f1, 3, 1, 'TileSpacing','compact','Padding','compact');

    ax = nexttile(tl, [2 1]); hold(ax,'on');
    lims = [min([x;y])-5, max([x;y])+5];
    plot(ax, lims, lims, ':', 'Color', C.th, 'DisplayName', 'Ideal (1:1)');
    plot(ax, lims, polyval(pf,lims), '-', 'Color', C.M, ...
         'DisplayName', sprintf('Fit: y = %.3fx %+.2f  (R^2 = %.4f)', pf(1), pf(2), R2));
    errorbar(ax, x, y, u_cuff*ones(size(y)), 'o', 'Color', 'k', ...
         'MarkerFaceColor', 'w', 'CapSize', 3, 'DisplayName', 'Sensor reading');
    xlim(ax, lims); ylim(ax, lims); axis(ax,'square'); grid(ax,'on');
    ylabel(ax, 'Vernier sensor (mmHg)');
    legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', fontBase-2);

    ax = nexttile(tl); hold(ax,'on');
    yline(ax, 0, ':', 'Color', C.th);
    plot(ax, x, res, 'o', 'Color', 'k', 'MarkerFaceColor', C.M);
    xlim(ax, lims); grid(ax,'on');
    xlabel(ax, sprintf('%s (mmHg)', cal.refName)); ylabel(ax, 'Residual (mmHg)');

    exportgraphics(f1, fullfile(outDir,'Fig1_calibration.png'), 'Resolution', 300);
end

%% ================== FIGURE 2: Raw data example =========================
if ~isfile(rawFile)
    warning('Raw Vernier file "%s" not found - Figure 2 skipped.', rawFile);
else
    raw = readmatrix(rawFile, 'NumHeaderLines', 1);
    c0  = 6*(rawRun-1);
    t   = raw(:, c0+1);  p = raw(:, c0+2);
    ok  = ~isnan(t) & ~isnan(p);  t = t(ok);  p = p(ok);
    SBP = raw(1, c0+3);  DBP = raw(1, c0+4);  MAP = raw(1, c0+6);
    fs  = 1/median(diff(t));

    % Deflation window and oscillometric component
    [~, iPk] = max(p);
    i0  = iPk + round(2*fs);
    i1  = i0 - 1 + find(p(i0:end) < 55, 1, 'first');
    idx = i0:i1;
    osc = p(idx) - movmean(p(idx), round(1.5*fs));

    f2 = figure('Name','Raw data','Position',[120 120 1050 720]);
    tl = tiledlayout(f2, 2, 1, 'TileSpacing','compact','Padding','compact');

    ax = nexttile(tl); hold(ax,'on');
    patch(ax, t(idx([1 end end 1])), [0; 0; 1; 1]*ceil(max(p)/20)*20, C.band, ...
          'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', 'Deflation (analysis) window');
    plot(ax, t, p, 'Color', C.M, 'LineWidth', 1.1, 'DisplayName', 'Cuff pressure');
    yline(ax, SBP, '--', sprintf('Systolic %.0f', SBP),  'Color', C.F, 'LabelHorizontalAlignment','left', 'HandleVisibility','off', 'FontSize', fontBase-2);
    yline(ax, MAP, '-.', sprintf('MAP %.0f', MAP),        'Color', C.th, 'LabelHorizontalAlignment','left', 'HandleVisibility','off', 'FontSize', fontBase-2);
    yline(ax, DBP, ':',  sprintf('Diastolic %.0f', DBP), 'Color', C.F, 'LabelHorizontalAlignment','left', 'HandleVisibility','off', 'FontSize', fontBase-2);
    xlim(ax, [0 t(end)]); ylim(ax, [0 ceil(max(p)/20)*20]); grid(ax,'on');
    ylabel(ax, 'Cuff pressure (mmHg)');
    legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', fontBase-2);

    ax = nexttile(tl); hold(ax,'on');
    plot(ax, t(idx), osc, 'Color', 'k', 'LineWidth', 0.8);
    xlim(ax, [0 t(end)]); grid(ax,'on');
    xlabel(ax, 'Time (s)'); ylabel(ax, 'Oscillation (mmHg)');

    exportgraphics(f2, fullfile(outDir,'Fig2_raw_data.png'), 'Resolution', 300);
end

%% ================== FIGURE 3: MAIN - Theory vs. experiment =============
f3 = figure('Name','Main figure','Position',[60 60 1550 680]);
tl = tiledlayout(f3, 1, 2, 'TileSpacing','compact','Padding','compact');

% ---- (a) Measured vs. predicted, per subject ----
ax = nexttile(tl); hold(ax,'on');
lims = [20 95];
xx   = linspace(lims(1), lims(2), 50);
uRel = mean(u_dPth./dPth);                         % mean relative theory unc.
fill(ax, [xx fliplr(xx)], [xx.*(1-uRel)-u_dPm fliplr(xx.*(1+uRel)+u_dPm)], ...
     C.band, 'FaceAlpha', 0.35, 'EdgeColor', 'none', 'DisplayName', 'Theory \pm combined uncertainty');
plot(ax, lims, lims, '-', 'Color', C.th, 'DisplayName', 'Theory: \DeltaP = \rhog\Deltah');

grp = {'M','F'};  nm = {'Male','Female'};
for j = 1:nP
    dPj = measures{j,3} - measures{j,2};
    for k = 1:2
        s = gender == grp{k} & ~isnan(dPj);  col = C.(grp{k});
        face = col;  if j > 1, face = 'w'; end             % 2nd measure: open markers
        lbl  = nm{k};  if nP > 1, lbl = [nm{k} ' - ' lower(measures{j,1})]; end
        plot(ax, dPth(s), dPj(s), measures{j,4}, 'LineStyle', 'none', ...
             'Color', col, 'MarkerFaceColor', face, 'MarkerSize', 8, ...
             'DisplayName', lbl);
    end
end
xlim(ax, lims); ylim(ax, lims); axis(ax, 'square'); grid(ax, 'on');
xlabel(ax, 'Predicted \DeltaP = \rhog\Deltah  (mmHg)');
ylabel(ax, 'Measured \DeltaP = P_{ankle} - P_{arm}  (mmHg)');
legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', fontBase-2);

% ---- (b) Distribution of the measured difference by gender ----
ax = nexttile(tl); hold(ax,'on');
for j = 1:nP
    dPj = measures{j,3} - measures{j,2};
    pos = 3*(j-1) + [1 2];             % [male, female] box positions
    for k = 1:2
        s = gender == grp{k} & ~isnan(dPj);
        y = dPj(s);  col = C.(grp{k});
        boxchart(ax, pos(k)*ones(size(y)), y, 'BoxFaceColor', col, ...
                 'BoxWidth', 0.6, 'HandleVisibility', 'off');   % true outliers still shown
    end
end
if nP == 1
    % One pressure measure: label each box directly
    set(ax, 'XTick', [1 2], 'XTickLabel', nm);
else
    % Systolic/diastolic: group label under each pair, colors in a legend
    set(ax, 'XTick', 3*(0:nP-1) + 1.5, 'XTickLabel', measures(:,1));
    plot(ax, NaN, NaN, 's', 'MarkerFaceColor', C.M, 'MarkerEdgeColor', C.M, 'DisplayName', 'Male');
    plot(ax, NaN, NaN, 's', 'MarkerFaceColor', C.F, 'MarkerEdgeColor', C.F, 'DisplayName', 'Female');
    legend(ax, 'Location', 'southwest', 'Box', 'off', 'FontSize', fontBase-2);
end
xlim(ax, [0.3 3*nP-0.7]); grid(ax, 'on');
ylabel(ax, '\DeltaP = P_{ankle} - P_{arm}  (mmHg)');

exportgraphics(f3, fullfile(outDir,'Fig3_main_theory_vs_experiment.png'), 'Resolution', 300);

%% ========================== STATISTICS =================================
statsFile = fullfile(outDir,'stats_results.txt');
if isfile(statsFile), delete(statsFile); end
diary(statsFile); diary on;
fprintf('\n================ STATISTICAL ANALYSIS ================\n');
fprintf('n = %d subjects (%d M, %d F)\n', n, nnz(gender=='M'), nnz(gender=='F'));
fprintf('Theory: rho = %d kg/m^3, mean dh = %.3f m -> mean dP_theory = %.1f +/- %.1f mmHg\n', ...
        rho, mean(dh), mean(dPth), mean(u_dPth));

AOV = struct();

for j = 1:nP
    name = measures{j,1};  arm = measures{j,2};  ankle = measures{j,3};
    ok   = ~isnan(arm) & ~isnan(ankle);
    a = arm(ok); c = ankle(ok); gg = gender(ok); th = dPth(ok); uth = u_dPth(ok); d = c - a;

    fprintf('\n------------------- %s -------------------\n', upper(name));
    fprintf('Arm   : %6.1f +/- %4.1f mmHg (mean +/- SD), n = %d\n', mean(a), std(a), numel(a));
    fprintf('Ankle : %6.1f +/- %4.1f mmHg\n', mean(c), std(c));

    % --- Paired t-test 1: ankle vs arm ---
    [~, p, ci, st] = ttest(c, a);
    fprintf('\nPaired t-test, ankle vs. arm:\n');
    fprintf('  mean diff = %.1f mmHg, 95%% CI [%.1f, %.1f], t(%d) = %.2f, p = %.2e, d_z = %.2f\n', ...
            mean(d), ci(1), ci(2), st.df, st.tstat, p, mean(d)/std(d));

    % --- Paired t-test 2: measured dP vs theory ---
    [~, p, ci, st] = ttest(d, th);
    fprintf('Paired t-test, measured dP vs. theoretical dP:\n');
    fprintf('  measured %.1f vs. theory %.1f mmHg, diff = %.1f, 95%% CI [%.1f, %.1f], t(%d) = %.2f, p = %.3f\n', ...
            mean(d), mean(th), mean(d-th), ci(1), ci(2), st.df, st.tstat, p);
    if p < 0.05
        fprintf('  -> Measured dP differs significantly from theory (alpha = 0.05).\n');
    else
        fprintf('  -> No significant difference from theory (alpha = 0.05).\n');
    end
    for k = 1:2                                            % same test, per gender
        s = gg == grp{k};
        [~, pk] = ttest(d(s), th(s));
        fprintf('     %-6s: measured %.1f vs. theory %.1f mmHg (n = %d), p = %.3f\n', ...
                nm{k}, mean(d(s)), mean(th(s)), nnz(s), pk);
    end

    % --- 2-way repeated-measures ANOVA: Location (within) x Gender (between) ---
    T      = table(gg, a, c, 'VariableNames', {'Gender','Arm','Ankle'});
    within = table(categorical({'Arm';'Ankle'}), 'VariableNames', {'Location'});
    rm     = fitrm(T, 'Arm-Ankle ~ Gender', 'WithinDesign', within);
    rWith  = ranova(rm, 'WithinModel', 'Location');
    rBetw  = anova(rm);

    fprintf('\n2-way repeated-measures ANOVA (Location x Gender):\n');
    printRow('Gender',            rBetw, 'Gender');
    printRow('Location',          rWith, '(Intercept):Location');
    printRow('Gender x Location', rWith, 'Gender:Location');

    % --- Classical 2-way ANOVA (treats observations as independent) ---
    y    = [a; c];
    loc  = [repmat({'Arm'}, numel(a), 1); repmat({'Ankle'}, numel(c), 1)];
    gen  = [cellstr(gg); cellstr(gg)];
    [pA, tblA] = anovan(y, {loc, gen}, 'model', 'interaction', ...
                        'varnames', {'Location','Gender'}, 'display', 'off');
    fprintf('Classical 2-way ANOVA (for reference, ignores pairing):\n');
    fprintf('  Location p = %.2e | Gender p = %.3f | Interaction p = %.3f\n', pA(1), pA(2), pA(3));

    % Store for the interaction plot
    for k = 1:2
        s = gg == grp{k};
        AOV(j).mean(k,:) = [mean(a(s)) mean(c(s))];
        AOV(j).sem(k,:)  = [std(a(s)) std(c(s))] / sqrt(nnz(s));
    end
    AOV(j).pInt = rWith.pValue(strcmp(rWith.Properties.RowNames, 'Gender:Location'));
    AOV(j).name = name;
end
fprintf('\nNote: with only two locations, the Gender x Location interaction is\n');
fprintf('equivalent to asking whether dP (ankle - arm) differs between genders.\n');
diary off;

%% ================== FIGURE 4: Interaction plots ========================
f4 = figure('Name','Interaction plots','Position',[160 160 100+650*nP 580]);
tl = tiledlayout(f4, 1, nP, 'TileSpacing','compact','Padding','compact');
xl = [1 2];
for j = 1:nP
    ax = nexttile(tl); hold(ax,'on');
    for k = 1:2
        col = C.(grp{k});
        errorbar(ax, xl, AOV(j).mean(k,:), AOV(j).sem(k,:), '-o', 'Color', col, ...
                 'MarkerFaceColor', col, 'MarkerSize', 7, 'CapSize', 6, 'LineWidth', 1.6, ...
                 'DisplayName', nm{k});
    end
    set(ax, 'XTick', xl, 'XTickLabel', {'Arm','Ankle'});
    xlim(ax, [0.7 2.3]); grid(ax, 'on');
    ylabel(ax, sprintf('%s pressure (mmHg)', AOV(j).name));
    legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', fontBase-2);
end
exportgraphics(f4, fullfile(outDir,'Fig4_interaction_plots.png'), 'Resolution', 300);

%% ================== FIGURE 5: Normality & residuals ====================
% (a) Normal probability plot of the paired differences (ankle - arm).
%     The paired t-test assumes these are normal: if the points fall close
%     to the straight line, the assumption holds.
% (b) Residual plot: measured dP minus predicted dP, for every subject.
%     A good model leaves residuals scattered randomly around zero with no
%     trend; a constant offset means a systematic bias.
warning('off', 'stats:adtest:OutOfRangePHigh');
diary(statsFile); diary on;
fprintf('\n================ NORMALITY CHECK ================\n');

for j = 1:nP
    name = measures{j,1};  arm = measures{j,2};  ankle = measures{j,3};
    ok   = ~isnan(arm) & ~isnan(ankle);
    gg   = gender(ok);
    d    = ankle(ok) - arm(ok);              % paired differences
    th   = dPth(ok);
    r    = d - th;                          % residuals vs. theory
    [~, pAD] = adtest(d);
    fprintf('%s: Anderson-Darling test on dP, n = %d, p %s', name, numel(d), fmtP(pAD));
    if pAD > 0.05, fprintf('  -> consistent with normal\n');
    else,          fprintf('  -> NOT normal: consider a Wilcoxon signed-rank test\n'); end

    f5 = figure('Name', ['Normality - ' name], 'Position', [80 80 1450 620]);
    tl = tiledlayout(f5, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % ---- (a) Normal probability plot ----
    ax = nexttile(tl);
    h  = normplot(ax, d);
    title(ax, '');                      % normplot adds a default title
    set(h(1), 'Marker', 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', C.M, 'MarkerSize', 6);
    set(h(2), 'Color', C.F, 'LineWidth', 1.5);
    set(h(3), 'Color', C.F, 'LineStyle', '--');
    grid(ax, 'on');
    xlabel(ax, sprintf('%s  \\DeltaP = P_{ankle} - P_{arm}  (mmHg)', name));
    ylabel(ax, 'Probability');

    % ---- (b) Residual plot ----
    ax = nexttile(tl); hold(ax, 'on');
    yline(ax, 0, '-', 'Color', C.th, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    for k = 1:2
        s = gg == grp{k};
        scatter(ax, th(s), r(s), 40, C.(grp{k}), 'filled', ...
                'MarkerEdgeColor', 'k', 'DisplayName', nm{k});
    end
    grid(ax, 'on');
    xlabel(ax, 'Predicted \DeltaP = \rhog\Deltah  (mmHg)');
    ylabel(ax, 'Residual = measured - predicted  (mmHg)');
    legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', fontBase-2);

    exportgraphics(f5, fullfile(outDir, sprintf('Fig5_normality_%s.png', name)), 'Resolution', 300);
end
diary off;

fprintf('\nFigures and stats saved to ./%s\n', outDir);

%% ============================ Local functions ==========================
function [arm, ankle] = flagInvalid(arm, ankle, lim, id, label)
% Replace physiologically impossible readings with NaN and report them.
    bad = arm < lim(1) | arm > lim(2) | ankle < lim(1) | ankle > lim(2);
    for i = find(bad).'
        warning('Sample %d %s (arm %g, ankle %g mmHg) is outside %d-%d mmHg - excluded.', ...
                id(i), label, arm(i), ankle(i), lim(1), lim(2));
    end
    arm(bad) = NaN;  ankle(bad) = NaN;
end

function s = fmtP(p)
% Format a p-value for printouts.
    if p >= 0.5,      s = '> 0.50';
    elseif p < 0.001, s = '< 0.001';
    else,             s = sprintf('= %.3f', p);
    end
end

function printRow(label, tbl, rowName)
% Print F, df and p for one row of a ranova/anova table.
    names = string(tbl.Properties.RowNames);
    if ismember('Within', tbl.Properties.VariableNames)      % anova(rm) layout
        r = find(strcmp(string(tbl.Between), rowName), 1);
        e = find(strcmp(string(tbl.Between), 'Error'), 1);
    else                                                      % ranova layout
        r = find(names == rowName, 1);
        if contains(rowName, ':')                             % within-subject term
            errName = "Error(" + extractAfter(string(rowName), ':') + ")";
        else                                                  % between-subject term
            errName = "Error";
        end
        e = find(names == errName, 1);
    end
    fprintf('  %-18s F(%d,%d) = %7.2f, p = %.3g\n', label, ...
            tbl.DF(r), tbl.DF(e), tbl.F(r), tbl.pValue(r));
end