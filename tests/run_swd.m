%% run_swd.m - sine-with-dwell test, TV off vs TV on, neutral reference
% - road-wheel angle is commanded, not handwheel angle
% THIS IS THE TEST SET. Do not change gains or limits after seeing its results.

clear; clc; close all;

%% Test definition
A_deg    = 0.621;            % road-wheel angle for 0.3 g, TV-off SIS
gain_A   = 1.5:0.5:6.5;      % amplitude series, multiples of A
dirs     = [1 -1];           % first half-cycle: +1 right, -1 left (SAE)
f        = 0.7;              % [Hz]
t_dwell  = 0.5;              % [s]
t_bos    = 1.0;              % beginning of steer [s]
t_cos    = t_bos + 1/f + t_dwell;       % completion of steer [s]
t_stop   = t_cos + 2.0;
mdl      = 'TV_Model';
out_dir  = 'swd_results';

%% Parameters and model
Values;
V0 = 80/3.6;  throttle = 0.18;  omega_X_ref = V0/Rw;  Ku = 0;   % test definition
if Kp ~= 100 || Ki ~= 1500, error('Gains in Values.m differ from the frozen Kp = 100, Ki = 1500.'); end
if ~exist(out_dir,'dir'), mkdir(out_dir); end

if bdIsLoaded(mdl)
    if strcmp(get_param(mdl,'Dirty'),'on'), error('%s has unsaved changes. Save or close it first.', mdl); end
    close_system(mdl);
end
load_system(mdl);
chk = {'TV OFF','Value','TV_off'; 'Block 1/Feedback/PID Controller','P','Kp'; 'Block 1/Feedback/PID Controller','I','Ki'};
for i = 1:size(chk,1)
    if ~strcmp(get_param([mdl '/' chk{i,1}], chk{i,2}), chk{i,3}), error('Wrong model version: %s.%s', chk{i,1}, chk{i,2}); end
end

%% Runs
res = table();
keep = struct();
for s = dirs
    for gA = gain_A
        amp = s*gA*A_deg*pi/180;
        tt  = (0:0.001:t_stop).';
        tau = tt - t_bos;
        d   = zeros(size(tt));
        i1  = tau >= 0 & tau < 0.75/f;                          d(i1) = amp*sin(2*pi*f*tau(i1));
        i2  = tau >= 0.75/f & tau < 0.75/f + t_dwell;           d(i2) = -amp;
        i3  = tau >= 0.75/f + t_dwell & tau <= 1/f + t_dwell;   d(i3) = amp*sin(2*pi*f*(tau(i3) - t_dwell));
        Delta = timeseries(d, tt);

        for k = 1:2
            TV_off = (k == 1);
            out = sim(mdl, 'StopTime', num2str(t_stop, 8));

            rs = out.get('r_log');
            [t, iu] = unique(rs.Time);  r = squeeze(rs.Data);  r = r(iu);  r = r(:);
            Vx = onto(out.get('Vx_log'), t);
            Vy = onto(out.get('Vy_log'), t);
            dT = onto(out.get('dTfront_log'), t);

            psi = cumtrapz(t, r);
            Y   = cumtrapz(t, Vx.*sin(psi) + Vy.*cos(psi));
            y107 = abs(interp1(t, Y, t_bos + 1.07) - interp1(t, Y, t_bos));

            % peak yaw rate after the steering changes sign
            w    = t >= t_bos + 0.5/f & t <= t_cos;
            peak = max(-s*r(w));
            p100 = 100*abs(interp1(t, r, t_cos + 1.00))/peak;
            p175 = 100*abs(interp1(t, r, t_cos + 1.75))/peak;

            delta = interp1(tt, d, t, 'linear', 0);
            V     = max(Vx, 1);
            dmax  = ay_ref_limit*(L + Ku*V.^2)./V.^2;
            r_ref = V.*min(max(delta, -dmax), dmax)./(L + Ku*V.^2);
            we    = t >= t_bos & t <= t_cos + 1.75;
            rms_e = sqrt(trapz(t(we), (r(we)-r_ref(we)).^2)/(t(find(we,1,'last')) - t(find(we,1))));

            res = [res; table(s, gA, k-1, interp1(t,Vx,t_bos)*3.6, peak, p100, p175, y107, rms_e, ...
                   max(abs(atan2(Vy,max(Vx,1))))*180/pi, max(abs(dT)), ...
                   'VariableNames', {'dir','gain_A','tv_on','entry_kmh','peak_r','pct_100','pct_175', ...
                   'lat_disp','rms_err','peak_beta_deg','peak_dT'})];

            if gA == gain_A(end) && s == 1
                keep(k).t = t;  keep(k).r = r;  keep(k).r_ref = r_ref;  keep(k).delta = delta;
            end
        end
        fprintf('dir %+d  %.1fA done\n', s, gA);
    end
end

%% Pass or fail (TV on)
on  = res(res.tv_on == 1, :);
off = res(res.tv_on == 0, :);
need_disp = on.gain_A >= 5;
checks = {
    'Entry speed 80 +/- 2 km/h',            all(abs(res.entry_kmh - 80) <= 2)
    'TV off: no torque split',              all(off.peak_dT < 0.01)
    'Yaw rate at COS+1.00 s <= 35% of peak', all(on.pct_100 <= 35)
    'Yaw rate at COS+1.75 s <= 20% of peak', all(on.pct_175 <= 20)
    'Displacement >= 1.83 m (5A and up)',   all(on.lat_disp(need_disp) >= 1.83)
    'RMS yaw error: TV on <= TV off',       all(on.rms_err <= off.rms_err)
    };
fprintf('\n');
for i = 1:size(checks,1)
    fprintf('  %-40s %s\n', checks{i,1}, tern(checks{i,2}, 'PASS', 'FAIL'));
end
fprintf('\n'); disp(res);
writetable(res, fullfile(out_dir,'swd_results.csv'));

%% Plots
fig = figure('Color','w','Position',[100 100 900 700]);
try, theme(fig,'light'); catch, end
names = {'pct_100','pct_175','lat_disp','rms_err'};
labels = {'r at COS+1.00 s [% of peak]','r at COS+1.75 s [% of peak]', ...
          'lateral displacement [m]','RMS yaw-rate error [rad/s]'};
limits = [35 20 1.83 NaN];
for p = 1:4
    subplot(2,2,p); hold on; grid on;
    for s = dirs
        ls = tern(s == 1, '-', '--');
        plot(off.gain_A(off.dir==s), off.(names{p})(off.dir==s), ['b' ls 'o']);
        plot(on.gain_A(on.dir==s),  on.(names{p})(on.dir==s),  ['r' ls 'o']);
    end
    if ~isnan(limits(p)), yline(limits(p), 'k:'); end
    xlabel('amplitude [multiples of A]'); ylabel(labels{p});
end
legend('off, right','on, right','off, left','on, left','Location','best');
exportgraphics(fig, fullfile(out_dir,'swd_summary.png'), 'Resolution',200);

fig2 = figure('Color','w','Position',[120 120 900 500]);
try, theme(fig2,'light'); catch, end
subplot(2,1,1); plot(keep(1).t, keep(1).delta*180/pi, 'k'); grid on; ylabel('road-wheel angle [deg]');
title(sprintf('%.1fA, first half-cycle right', gain_A(end)));
subplot(2,1,2); plot(keep(1).t, keep(1).r, 'b', keep(2).t, keep(2).r, 'r', keep(2).t, keep(2).r_ref, 'k--'); grid on;
ylabel('yaw rate [rad/s]'); xlabel('time [s]'); legend('TV off','TV on','reference');
exportgraphics(fig2, fullfile(out_dir,'swd_6p5A.png'), 'Resolution',200);

%% Local functions
function y = onto(sig, t)
    [ts, iu] = unique(sig.Time);
    D = squeeze(sig.Data);
    if size(D,1) ~= numel(sig.Time), D = D.'; end
    y = interp1(ts, D(iu,:), t);
end
function v = tern(c, a, b)
    if c, v = a; else, v = b; end
end
