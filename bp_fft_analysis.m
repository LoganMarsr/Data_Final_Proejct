%% Blood Pressure Cuff Analysis + FFT Heart Rate
% Vernier blood-pressure sensor export: 7 data sets, 6 columns each:
%   Time (s) | Cuff Pressure (mmHg) | Systolic | Diastolic | Pulse (bpm) | MAP
% Systolic/Diastolic/Pulse/MAP are single values stored in row 1 of each set.
%
% Method
%   1. Isolate the deflation ramp (2 s after peak inflation -> cuff < 55 mmHg,
%      i.e. just before the dump valve opens).
%   2. Remove the slow deflation trend with a 1.5 s moving mean, leaving the
%      oscillometric (pulse) oscillations.
%   3. Hann-window + zero-padded FFT, pick the largest peak in 40-200 bpm.
%   4. Cross-check with beat-to-beat peak counting in the time domain.
% Only base-MATLAB functions are used (no Signal Processing Toolbox needed).

clear; clc; close all;

%% ---------------- User settings ----------------
fileName   = 'Logan_Vernier.csv';
setsToRun  = [1 5 6 7];  % which data sets to analyze (2-4 were test runs)
skipAfterPk = 2.0;       % s to skip after peak inflation (valve settling)
pEnd        = 55;        % mmHg, end of analysis window (before dump valve)
trendWin    = 1.5;       % s, moving-mean window for detrending
hrBand      = [40 200];  % bpm, search band for heart-rate peak
padFactor   = 16;        % zero-padding multiplier for a smoother spectrum

% Apple Watch reference heart rates (bpm), matched by set number
watchSets = [1  5  6  7];
watchHR   = [70 51 72 66];

% Subject names, matched by set number
nameSets  = [1 5 6 7];
names     = {'Dylan', 'Jack', 'Michael', 'Logan'};

%% ---------------- Load data ----------------
raw   = readmatrix(fileName, 'NumHeaderLines', 1);   % blanks -> NaN
nSets = numel(setsToRun);

res = table('Size',[nSets 11], ...
    'VariableTypes',repmat({'double'},1,11), ...
    'VariableNames',{'Set','Fs_Hz','Systolic','Diastolic','MAP', ...
                     'DevicePulse_bpm','Watch_bpm','FFT_HR_bpm','PeakCount_HR_bpm', ...
                     'FFTvsWatch_pctErr','Window_s'});

S = struct();   % store per-set data for plotting

for ii = 1:nSets
    k   = setsToRun(ii);
    c0  = 6*(k-1);
    t   = raw(:, c0+1);
    p   = raw(:, c0+2);
    ok  = ~isnan(t) & ~isnan(p);
    t   = t(ok);  p = p(ok);

    fs  = 1/median(diff(t));

    % Device-reported summary values (row 1). Reject obviously invalid ones.
    vals = raw(1, c0+3:c0+6);
    vals(vals < 1 | vals > 300) = NaN;
    [SBP, DBP, PR, MAP] = deal(vals(1), vals(2), vals(3), vals(4));

    % ----- Deflation window -----
    [~, iPk] = max(p);
    i0 = iPk + round(skipAfterPk*fs);
    i1 = i0 - 1 + find(p(i0:end) < pEnd, 1, 'first');
    if isempty(i1), i1 = numel(p); end
    idx = (i0:i1).';

    % ----- Oscillation extraction (detrend) -----
    seg   = p(idx);
    trend = movmean(seg, round(trendWin*fs));
    osc   = seg - trend;

    % ----- FFT -----
    x  = osc - mean(osc);
    n  = numel(x);
    w  = 0.5 - 0.5*cos(2*pi*(0:n-1).'/(n-1));       % Hann window
    N  = 2^nextpow2(n*padFactor);
    X  = abs(fft(x.*w, N));
    X  = X(1:N/2+1);
    X  = X / max(X);                                  % normalize for plotting
    f  = fs*(0:N/2).'/N;
    bpm = 60*f;

    inBand = bpm >= hrBand(1) & bpm <= hrBand(2);
    bandIdx = find(inBand);
    [~, j] = max(X(inBand));
    j = bandIdx(j);
    % Parabolic interpolation around the peak for sub-bin accuracy
    a = X(j-1); b = X(j); cc = X(j+1);
    delta = 0.5*(a - cc)/(a - 2*b + cc);
    HR_fft = 60*(f(j) + delta*fs/N);

    % ----- Time-domain cross-check: count beats -----
    minDist = round(0.4*fs);                          % max 150 bpm
    os      = sort(osc);                              % adaptive prominence:
    prom    = 0.3*(os(round(0.95*n)) - os(max(1,round(0.05*n))));  % 30% of 5-95% range
    pkIdx   = simplePeaks(osc, minDist, prom);
    HR_pk   = 60/median(diff(t(idx(pkIdx))));

    WH = NaN;
    if any(watchSets == k), WH = watchHR(watchSets == k); end
    pctErr = 100*(HR_fft - WH)/WH;

    res(ii,:) = {k, fs, SBP, DBP, MAP, PR, WH, HR_fft, HR_pk, pctErr, t(i1)-t(i0)};
    S(ii).WH = WH;

    nmIdx = find(nameSets == k, 1);
    if isempty(nmIdx), S(ii).name = sprintf('Set %d', k);
    else,              S(ii).name = names{nmIdx}; end
    S(ii).k = k;   S(ii).t = t;  S(ii).p = p;  S(ii).idx = idx;
    S(ii).osc = osc; S(ii).pkIdx = pkIdx;
    S(ii).bpm = bpm; S(ii).X = X; S(ii).HR_fft = HR_fft; S(ii).PR = PR;
    S(ii).SBP = SBP; S(ii).DBP = DBP; S(ii).MAP = MAP;
end

res.Subject = {S.name}.';
res = movevars(res, 'Subject', 'Before', 1);
disp(res);

%% ---------------- Plot styling ----------------
fontBase = 16;      % <-- main font size for ALL figures
set(groot, 'defaultAxesFontSize', fontBase, ...
           'defaultTextFontSize', fontBase, ...
           'defaultAxesTitleFontSizeMultiplier', 1.1);
cP   = [0.00 0.32 0.60];   % pressure trace
cW   = [0.85 0.33 0.10];   % analysis window / FFT peak
cD   = [0.40 0.40 0.40];   % device reference lines
cA   = [0.13 0.55 0.13];   % Apple Watch reference
cols = ceil(sqrt(nSets)); rows = ceil(nSets/cols);

%% Figure 1: Cuff pressure vs time (shaded = deflation window used for FFT)
figure('Name','Cuff Pressure','Color','w','Position',[40 40 1600 1000]);
tl = tiledlayout(rows, cols, 'TileSpacing','compact','Padding','compact');
for ii = 1:nSets
    s = S(ii); nexttile; hold on; box on; grid on;
    tw = s.t(s.idx([1 end]));
    patch([tw(1) tw(2) tw(2) tw(1)], [0 0 220 220], cW, ...
          'FaceAlpha',0.08,'EdgeColor','none','HandleVisibility','off');
    plot(s.t, s.p, 'Color', cP, 'LineWidth', 1.1);
    if ~isnan(s.SBP), yline(s.SBP,'--','Color',cD,'Label','Systolic','FontSize',fontBase-2); end
    if ~isnan(s.DBP), yline(s.DBP,':','Color',cD,'Label','Diastolic','FontSize',fontBase-2); end
    xlabel('Time (s)'); ylabel('Cuff pressure (mmHg)');
    ylim([0 220]); xlim([0 max(s.t)]);
    panelName(s.name, fontBase);
end

%% Figure 2: Extracted oscillations (dots = detected beats)
figure('Name','Oscillations','Color','w','Position',[60 60 1600 1000]);
tl = tiledlayout(rows, cols, 'TileSpacing','compact','Padding','compact');
for ii = 1:nSets
    s = S(ii); nexttile; hold on; box on; grid on;
    tt = s.t(s.idx);
    plot(tt, s.osc, 'Color', cP, 'LineWidth', 0.9);
    plot(tt(s.pkIdx), s.osc(s.pkIdx), '.', 'Color', cW, 'MarkerSize', 12);
    xlabel('Time (s)'); ylabel('Oscillation (mmHg)');
    xlim(tt([1 end]));
    panelName(s.name, fontBase);
end

%% Figure 3: FFT spectra
figure('Name','FFT','Color','w','Position',[80 80 1600 1000]);
tl = tiledlayout(rows, cols, 'TileSpacing','compact','Padding','compact');
for ii = 1:nSets
    s = S(ii); nexttile; hold on; box on; grid on;
    plot(s.bpm, s.X, 'Color', cP, 'LineWidth', 1.1, 'HandleVisibility', 'off');
    xline(s.HR_fft, '-', 'Color', cW, 'LineWidth', 1.8, ...
          'DisplayName', sprintf('FFT peak: %.0f bpm', s.HR_fft));
    xlim([0 240]); ylim([0 1.1]);
    xlabel('Heart rate (bpm)'); ylabel('Relative magnitude');
    lg = legend('Location', 'northeast', 'Box', 'off', 'FontSize', fontBase-2);
    lg.Title.String = s.name;
end

%% Figure 4: Summary comparison
figure('Name','Summary','Color','w','Position',[100 100 1050 620]);
subjNames = {S.name};
hb = bar(categorical(subjNames, subjNames), ...
    [res.FFT_HR_bpm res.PeakCount_HR_bpm res.Watch_bpm res.DevicePulse_bpm]);
hb(1).FaceColor = cW; hb(2).FaceColor = [0.95 0.65 0.40];
hb(3).FaceColor = cA; hb(4).FaceColor = cD;
grid on; box on;
xlabel('Subject'); ylabel('Heart rate (bpm)');
legend({'FFT','Beat counting','Apple Watch','Cuff reading'}, ...
       'Location','northoutside','Orientation','horizontal', 'FontSize', fontBase-2);

%% ---------------- Local functions ----------------
function panelName(name, fontBase)
% Label a subplot with the subject's name in its top-right corner.
    text(0.97, 0.95, name, 'Units', 'normalized', 'FontSize', fontBase, ...
         'FontWeight', 'bold', 'HorizontalAlignment', 'right', ...
         'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 2);
end

function locs = simplePeaks(y, minDist, minProm)
% Lightweight peak finder (avoids Signal Processing Toolbox findpeaks).
% Local maxima with prominence >= minProm, separated by >= minDist samples.
    y = y(:);
    cand = find(y(2:end-1) > y(1:end-2) & y(2:end-1) >= y(3:end)) + 1;
    keep = false(size(cand));
    for m = 1:numel(cand)
        i  = cand(m);
        lo = max(1, i-minDist); hi = min(numel(y), i+minDist);
        keep(m) = y(i) - max(min(y(lo:i)), min(y(i:hi))) >= minProm;
    end
    cand = cand(keep);
    % enforce minimum spacing, keeping the taller peak
    [~, order] = sort(y(cand), 'descend');
    taken = false(numel(y),1); locs = [];
    for m = order.'
        i = cand(m);
        if ~any(taken(max(1,i-minDist):min(end,i+minDist)))
            locs(end+1,1) = i; %#ok<AGROW>
            taken(i) = true;
        end
    end
    locs = sort(locs);
end