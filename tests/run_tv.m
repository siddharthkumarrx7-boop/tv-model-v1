%% run_tv.m - 90 s torque-vectoring run: metrics and reference-vs-actual plots
% Needs in this folder: Values.m, delta.csv, Motor data.csv, and the model.
clear; clc; close all;

%% Settings
mdl        = 'TV_Model';
steer_sign = +1;            % +1: positive delta = right turn (SAE J670)
t_stop     = 90;            % [s]
run_all    = true;          % true: run the three cases below; false: run only tv_on / ref_mode
tv_on      = true;
ref_mode   = 'neutral';     % 'neutral' (Ku = 0) or 'passive' (Ku = Ku_passive)
cases = {'TV off',          false, 'neutral'     % {label, tv_on, ref_mode}
         'TV on (passive)', true,  'passive'
         'TV on (neutral)', true,  'neutral'};
out_dir = 'tv_results';
c_ref = [1 0.3 0.3];  c_act = [0.3 0.75 0.93];   % readable on light and dark backgrounds

%% Load inputs and model
Values;
d = readtable('delta.csv');
Delta = timeseries(steer_sign*deg2rad(d.Road_wheel_angle_deg), d.Time_s);   % [rad], read by the model
if max(d.Time_s) < t_stop, warning('delta.csv ends before t_stop.'); end
if ~exist(out_dir,'dir'), mkdir(out_dir); end

if bdIsLoaded(mdl), close_system(mdl, 0); end
load_system(mdl);
chk = {'TV OFF','Value','TV_off'; 'Block 1/Feedback/PID Controller','P','Kp'; 'Block 1/Feedback/PID Controller','I','Ki'};
for i = 1:size(chk,1)
    if ~strcmp(get_param([mdl '/' chk{i,1}], chk{i,2}), chk{i,3}), error('Wrong model version: %s.%s', chk{i,1}, chk{i,2}); end
end

%% Runs
if ~run_all, cases = {sprintf('TV %s, %s ref', tern(tv_on,'on','off'), ref_mode), tv_on, ref_mode}; end
nC = size(cases,1);  R = cell(nC,1);  S = [];
for c = 1:nC
    [label, on, mode] = cases{c,:};
    TV_off = ~on;  Ku = tern(strcmpi(mode,'passive'), Ku_passive, 0);
    assignin('base','TV_off',TV_off);  assignin('base','Ku',Ku);  assignin('base','Delta',Delta);
    fprintf('Running %-16s (TV_off = %d, Ku = %.4g) ... ', label, TV_off, Ku);
    out = sim(mdl, 'StopTime', num2str(t_stop));  fprintf('done\n');

    t  = unique(out.get('r_log').Time);
    r  = onto(out.get('r_log'), t);   Vx = onto(out.get('Vx_log'), t);
    Vy = onto(out.get('Vy_log'), t);  dT = onto(out.get('dTfront_log'), t);  Mz = onto(out.get('Mz_TV_log'), t);

    % reference: same equations as RefGen (measured Vx, 1.1 g clamp)
    delta = interp1(Delta.Time, Delta.Data, t, 'linear', 0);
    V     = max(Vx, V_min_ref);
    dmax  = ay_ref_limit*(L + Ku*V.^2)./V.^2;
    rr    = V.*min(max(delta,-dmax),dmax)./(L + Ku*V.^2);

    S = [S; metrics(t, r, rr, Vx, Vy, dT)];                       %#ok<AGROW>
    R{c} = struct('label',label,'t',t,'r',r,'rr',rr);

    f = figure('Position',[80 80 950 760],'Name',label);
    ax(1) = subplot(3,1,1);  plot(t,rr,'--','Color',c_ref,'LineWidth',1.6); hold on; plot(t,r,'Color',c_act,'LineWidth',1.4);
    grid on; ylabel('yaw rate [rad/s]'); legend('reference','actual','Location','best');
    title(sprintf('%s | RMSE %.4f rad/s (%.2f %%) | max overshoot %.2f %%', label, S(end).RMSE, S(end).RMSE_pct, S(end).overshoot_pct));
    ax(2) = subplot(3,1,2);  plot(t,Vx*3.6,'Color',c_act,'LineWidth',1.2); grid on; ylabel('Vx [km/h]');
    ax(3) = subplot(3,1,3);  plot(t,dT,'Color',c_act,'LineWidth',1.2);     grid on; ylabel('front torque split [Nm]'); xlabel('time [s]');
    linkaxes(ax,'x');
    tag = regexprep(lower(label),'[^a-z0-9]+','_');
    exportgraphics(f, fullfile(out_dir,[tag '.png']), 'Resolution',200);
    writetable(table(t,delta,rr,r,Vx,dT,Mz), fullfile(out_dir,[tag '.csv']));
end

%% Summary
T = struct2table(S);  names = matlab.lang.makeValidName(cases(:,1)');
disp(array2table(T{:,:}', 'RowNames', T.Properties.VariableNames, 'VariableNames', names));
T.Properties.RowNames = cases(:,1);  writetable(T, fullfile(out_dir,'metrics.csv'), 'WriteRowNames', true);

if nC > 1
    f = figure('Position',[80 80 950 560],'Name','Comparison');  hold on;
    col = lines(nC);  h = gobjects(nC,1);
    for c = 1:nC
        plot(R{c}.t, R{c}.rr, '--', 'Color', col(c,:), 'LineWidth', 1);          % that case's reference
        h(c) = plot(R{c}.t, R{c}.r, 'Color', col(c,:), 'LineWidth', 1.5);        % that case's actual
    end
    grid on; xlabel('time [s]'); ylabel('yaw rate [rad/s]'); legend(h, cases(:,1), 'Location','best');
    title('Actual (solid) and its own reference (dashed)');
    exportgraphics(f, fullfile(out_dir,'comparison.png'), 'Resolution',200);
end
fprintf('Saved to "%s".\n', out_dir);

%% Local functions
function y = onto(sig, t)
    [tt, iu] = unique(sig.Time);  v = squeeze(sig.Data);  v = v(:);  y = interp1(tt, v(iu), t, 'linear', 'extrap');
end
function v = tern(c, a, b)
    if c, v = a; else, v = b; end
end
function x = tcross(t, q, f)          % first time q reaches f; NaN if it never does
    i = find(q >= f, 1);  x = nan;  if ~isempty(i), x = t(i); end
end
function s = metrics(t, r, rr, Vx, Vy, dT)
% RMSE / RMSE_pct   time-weighted, pct = RMSE / RMS(reference)
% overshoot_pct     max of (|r| - |r_ref|) in the reference's direction, % of max|r_ref| (0 if none)
% rise_s, rise_ref_s  10->90 % time of the first excursion of the reference, for r and for r_ref
% settle_s          time after that excursion's peak until |r - r_ref| stays within 5 % of the peak
% ss_err            mean (r - r_ref) where the reference is nearly constant (plateau)
% lag_s             delay (0-1 s) that best aligns r_ref to r
    T = t(end) - t(1);  e = r - rr;  pkr = max(abs(rr));
    s.RMSE          = sqrt(trapz(t, e.^2)/T);
    s.RMSE_pct      = 100*s.RMSE/sqrt(trapz(t, rr.^2)/T);
    s.peak_err      = max(abs(e));
    s.overshoot_pct = max(0, 100*max(sign(rr).*e)/pkr);
    % first excursion: from the first |r_ref| > 10 % of max until r_ref returns to zero
    i0  = find(abs(rr) > 0.1*pkr, 1);  sgn = sign(rr(i0));
    z   = i0 - 1 + find(sgn*rr(i0:end) <= 0, 1);  if isempty(z), z = numel(t); end
    q   = sgn*rr(1:z);  qa = sgn*r(1:z);  pk = max(q);
    s.rise_s     = tcross(t(1:z), qa, 0.9*pk) - tcross(t(1:z), qa, 0.1*pk);
    s.rise_ref_s = tcross(t(1:z), q,  0.9*pk) - tcross(t(1:z), q,  0.1*pk);
    tp  = tcross(t(1:z), q, 0.98*pk);
    bad = find(abs(e(1:z)) > 0.05*pk & t(1:z) >= tp, 1, 'last');
    s.settle_s = nan;  if isempty(bad), s.settle_s = 0; elseif bad < z, s.settle_s = t(bad+1) - tp; end
    pl = abs(movmean(gradient(rr,t), 50)) < 0.002 & abs(rr) > 0.1*pkr;
    s.ss_err = mean(e(pl));                                       % NaN if no plateau
    lags = 0:0.01:1;
    [~, im] = min(arrayfun(@(l) mean((r - interp1(t, rr, t - l, 'linear', 0)).^2), lags));
    s.lag_s          = lags(im);
    s.peak_ay_g      = max(abs(r.*Vx))/9.81;
    s.peak_beta_deg  = max(abs(atan2(Vy, max(Vx,1))))*180/pi;
    s.peak_dT_Nm     = max(abs(dT));
    s.TV_active_pct  = 100*mean(abs(dT) > 0.01);
    s.final_speed_kmh = Vx(end)*3.6;
end
