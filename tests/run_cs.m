%% run_cs.m - constant-steer test, TV off vs TV on, neutral and passive references

clear; clc; close all;

%% Test definition
cases    = [1.5 80; 3.0 60];    % [road-wheel angle (deg), top speed (km/h)]
t_end    = [16; 11];            % simulation time per case [s]
V_from   = 40/3.6;              % start of the scoring window [m/s]
mdl       = 'TV_Model';
ref_modes = {'neutral','passive'};
out_dir   = 'cs_results';

%% Pass limits
lim_err    = 2.0;    % TV on: RMS yaw-rate error in window [%]
lim_ratio  = 0.5;    % TV on error / TV off error
lim_over   = 5.0;    % TV on: yaw rate above reference, from 2 s on [%]
lim_speed  = 0.5;    % speed difference TV on vs TV off [m/s]
lim_Fz     = 1.0;    % wheel-load sum error [%]

%% Parameters and model
Values;
V0 = 5;                        % initial speed [m/s]        (overrides Values.m)
throttle = 0.5;                % constant throttle          (overrides Values.m)
omega_X_ref = V0/Rw;
gains = sprintf('Kp%g_Ki%g', Kp, Ki);             % gains come from Values.m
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

for im = 1:numel(ref_modes)
ref_mode = ref_modes{im};
if strcmp(ref_mode,'passive'), Ku = Ku_passive; col_on = [1 0.8 0]; else, Ku = 0; col_on = [1 0 0]; end

summary = table();
for c = 1:size(cases,1)
    d     = cases(c,1)*pi/180;
    V_top = cases(c,2)/3.6;
    Delta = timeseries([0; 0; d; d], [0; 0.5; 1.0; t_end(c)]);

    for k = 1:2
        TV_off = (k == 1);
        out = sim(mdl, 'StopTime', num2str(t_end(c)));

        rs = out.get('r_log');
        [t, iu] = unique(rs.Time);  r = squeeze(rs.Data);  r = r(iu);  r = r(:);
        Vx = onto(out.get('Vx_log'), t);
        Vy = onto(out.get('Vy_log'), t);
        dT = onto(out.get('dTfront_log'), t);
        Fz = onto(out.get('Fz_log'), t);

        i_end = find(Vx >= V_top, 1);
        if isempty(i_end), error('Top speed not reached: increase t_end.'); end
        i = (1:i_end).';

        delta = interp1(Delta.Time, squeeze(Delta.Data), t);
        V     = max(Vx, 1);
        dmax  = ay_ref_limit*(L + Ku*V.^2)./V.^2;
        r_ref = V.*min(max(delta, -dmax), dmax)./(L + Ku*V.^2);

        % Path of the CG (SAE axes: Y to the right, yaw positive clockwise)
        psi = cumtrapz(t, r);
        X = cumtrapz(t, Vx.*cos(psi) - Vy.*sin(psi));
        Y = cumtrapz(t, Vx.*sin(psi) + Vy.*cos(psi));
        s = cumtrapz(t, Vx);
        X = X - interp1(t, X, 0.75);  Y = Y - interp1(t, Y, 0.75);
        s = s - interp1(t, s, 0.75);

        R      = L/tan(d);
        ip     = i(t(i) >= 0.75);
        radial = hypot(X(ip), Y(ip) - R) - R;
        arc    = min(s(i_end)/R, pi);
        nrmsd  = 100*sqrt(mean_t(t(ip), radial.^2))/(R*(1 - cos(arc)));

        w  = i(Vx(i) >= V_from);
        o  = i(t(i) >= 2);
        res(k).t = t(i);  res(k).r = r(i);  res(k).r_ref = r_ref(i);
        res(k).V = Vx(i); res(k).X = X(ip); res(k).Y = Y(ip);
        res(k).err   = 100*sqrt(mean_t(t(w), (r(w)-r_ref(w)).^2) / mean_t(t(w), r_ref(w).^2));
        res(k).over  = 100*max(r(o)./r_ref(o) - 1);
        res(k).nrmsd = nrmsd;
        res(k).ay    = max(Vx(i).*r(i))/g;
        res(k).Fzerr = 100*max(abs(sum(Fz(i,:),2) - m*g))/(m*g);
        res(k).dT    = max(abs(dT(i)));

        name = sprintf('cs_%sdeg_%s_%s_%s', strrep(num2str(cases(c,1)),'.','p'), tern(TV_off,'TVoff','TVon'), ref_mode, gains);
        writetable(table(t(i), Vx(i), r(i), r_ref(i), X(i), Y(i), dT(i), ...
            'VariableNames', {'t','Vx','r','r_ref','X','Y','dTfront'}), fullfile(out_dir,[name '.csv']));
    end

    off = res(1);  on = res(2);
    tc  = linspace(0, min(off.t(end), on.t(end)), 500);
    dV  = max(abs(interp1(off.t, off.V, tc) - interp1(on.t, on.V, tc)));

    pass = [ max([off.Fzerr on.Fzerr]) <= lim_Fz
             off.dT < 0.01
             dV <= lim_speed
             max([off.ay on.ay]) < 1.1
             on.err <= lim_err
             on.err <= lim_ratio*off.err
             on.over <= lim_over
             on.nrmsd <= off.nrmsd ];
    check = {'Wheel-load sum'; 'TV off: no torque split'; 'Same speed, on vs off'; ...
             'Below 1.1 g'; 'Yaw-rate error, TV on'; 'Error at least halved'; ...
             'Overshoot, TV on'; 'Path no worse than TV off'};
    value = [ max([off.Fzerr on.Fzerr]); off.dT; dV; max([off.ay on.ay]); ...
              on.err; on.err/off.err; on.over; on.nrmsd - off.nrmsd ];
    result = arrayfun(@(p) tern(p,'PASS','FAIL'), pass, 'UniformOutput', false);

    fprintf('\n=== %.1f deg, up to %d km/h, %s reference, %s ===\n', cases(c,1), cases(c,2), ref_mode, gains);
    disp(table(check, value, result));
    fprintf('  yaw-rate error   off %.2f %%   on %.2f %%\n', off.err, on.err);
    fprintf('  path NRMSD       off %.2f %%   on %.2f %%\n', off.nrmsd, on.nrmsd);
    fprintf('  peak ay          off %.2f g    on %.2f g\n', off.ay, on.ay);
    fprintf('  peak |T_fl-T_fr| on %.1f Nm\n', on.dT);

    summary = [summary; table(repmat(cases(c,1),8,1), check, value, result, ...
        'VariableNames', {'steer_deg','check','value','result'})];

    fig = figure('Color','w','Position',[100 100 900 750]);
    try, theme(fig,'light'); catch, end
    subplot(2,1,1); hold on; grid on;
    plot(off.V*3.6, off.r, 'b', on.V*3.6, on.r_ref, 'k--', 'LineWidth', 1.5);
    plot(on.V*3.6, on.r, 'Color', col_on, 'LineWidth', 1.5);
    xlabel('speed [km/h]'); ylabel('yaw rate [rad/s]');
    legend('TV off','reference',['TV on, ' ref_mode],'Location','northwest');
    title(sprintf('Constant steer %.1f deg, %s reference', cases(c,1), ref_mode));
    R = L/tan(cases(c,1)*pi/180);  th = linspace(0, pi/1.5, 200);
    subplot(2,1,2); hold on; grid on; axis equal;
    plot(off.Y, off.X, 'b', R*(1-cos(th)), R*sin(th), 'k--', 'LineWidth', 1.5);
    plot(on.Y, on.X, 'Color', col_on, 'LineWidth', 1.5);
    xlabel('Y, to the right [m]'); ylabel('X, forward [m]');
    legend('TV off','ideal circle',['TV on, ' ref_mode],'Location','southeast');
    exportgraphics(fig, fullfile(out_dir, sprintf('cs_%sdeg_%s_%s.png', strrep(num2str(cases(c,1)),'.','p'), ref_mode, gains)), 'Resolution',200);
end
writetable(summary, fullfile(out_dir,['cs_pass_fail_' ref_mode '_' gains '.csv']));
end
fprintf('Saved to "%s".\n', out_dir);

%% Local functions
function y = onto(sig, t)
    [ts, iu] = unique(sig.Time);
    D = squeeze(sig.Data);
    if size(D,1) ~= numel(sig.Time), D = D.'; end
    y = interp1(ts, D(iu,:), t);
end
function v = mean_t(t, x)
    v = trapz(t, x)/(t(end) - t(1));
end
function s = tern(c, a, b)
    if c, s = a; else, s = b; end
end
