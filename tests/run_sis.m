%% run_sis.m - slowly increasing steer: TV off, TV on (passive), TV on (neutral)

clear; clc; close all;

%% Settings
mdl       = 'TV_Model';
cases     = {'TVoff',        false, 'neutral'    % {tag, tv_on, ref_mode}
             'TVon_passive', true,  'passive'
             'TVon_neutral', true,  'neutral'};
rampFiles = {'SIS_left.csv','SIS_right.csv'};
tolKu     = 0.15;                 % allowed relative error of Ku (TV off only)
out_dir   = 'sis_results';
col       = [0 0 1; 1 0.8 0; 1 0 0];          % off blue, passive yellow, neutral red

%% Parameters and model
Values;
V0 = 22.22222;  omega_X_ref = V0/Rw;  throttle = 0.18;      % test definition
Fz_static = [Fz_front/2*[1 1], Fz_rear/2*[1 1]];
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

% Body-frame lateral tyre forces are not logged in TV_Model. Log them for this
% session only; the model is closed without saving at the end.

ph = get_param([mdl '/Block 2/Wheel Force Transformation'],'PortHandles');
set_param(ph.Outport(2),'DataLogging','on','DataLoggingNameMode','Custom','DataLoggingName','FyBody_log');
set_param(mdl,'SignalLogging','on','SignalLoggingName','logsout');

sig.Vx = 'Vx_log';  sig.r = 'r_log';  sig.Fz = 'Fz_log';  sig.ydot = 'Vy_log';
sig.dT = 'dTfront_log';  sig.FyB = 'FyBody_log';

%% Runs and checks
F = gobjects(1,size(cases,1));
for c = 1:size(cases,1)
    [tag, tv_on, ref_mode] = cases{c,:};
    TV_off = ~tv_on;
    if strcmp(ref_mode,'passive'), Ku = Ku_passive; else, Ku = 0; end
    runs = cell(1,2);
    for side = 1:2
        T = readtable(rampFiles{side});  time = T.Time_s;  dd_deg = T.Road_wheel_angle_deg;
        tu = (0:0.01:time(end))';                       % common 100 Hz analysis grid
        Delta = timeseries(dd_deg*pi/180, time);
        fprintf('Running %-13s ramp %d ...\n', tag, side);
        so  = sim(mdl,'StopTime',num2str(time(end)));
        so2 = sim(mdl,'StopTime',num2str(time(end)),'RelTol','1e-5','MaxStep','0.002');
        runs{side} = analyse(so, sig, tu, time, dd_deg, m,g,a,b,L,V0,Fz_static);
        runs{side}.conv = convergence(so, so2, sig, tu);
    end

    r1 = getsig(runs{1}.so, sig.r, runs{1}.tu);  r2 = getsig(runs{2}.so, sig.r, runs{2}.tu);
    k1 = runs{1}.tu >= 2;
    symErr = sqrt(mean((r1(k1)+r2(k1)).^2)) / sqrt(mean(r1(k1).^2));

    names = {}; vals = []; tgts = {}; ok = [];
    sides = {'left','right'};
    for side = 1:2
        s = runs{side}; tg = sides{side};
        names{end+1} = ['Ku_est ' tg];  vals(end+1) = s.Ku_est;
        if TV_off, tgts{end+1} = sprintf('%.3e +/-%d%%',Ku_passive,100*tolKu); ok(end+1) = abs(s.Ku_est-Ku_passive)/Ku_passive <= tolKu;
        else,      tgts{end+1} = 'report'; ok(end+1) = NaN; end
        names{end+1} = ['Ku error % ' tg];  vals(end+1) = 100*(s.Ku_est-Ku_passive)/Ku_passive; tgts{end+1} = 'report'; ok(end+1) = NaN;
        slope_ref = L/s.Vm^2 + Ku_passive;              % analytical slope at the measured window speed
        names{end+1} = ['slope d(delta)/d(ay) err ' tg]; vals(end+1) = (s.p1-slope_ref)/slope_ref;
        if TV_off, tgts{end+1} = '< 0.05'; ok(end+1) = abs(vals(end)) < 0.05;
        else,      tgts{end+1} = 'report'; ok(end+1) = NaN; end
        names{end+1} = ['A_rw deg (0.3 g) ' tg];       vals(end+1) = s.A;        tgts{end+1} = 'report'; ok(end+1) = NaN;
        names{end+1} = ['Fz sum error ' tg];           vals(end+1) = s.FzSumErr; tgts{end+1} = '< 0.005'; ok(end+1) = s.FzSumErr < 0.005;
        names{end+1} = ['Fz(t=0) vs static ' tg];      vals(end+1) = s.Fz0Err;   tgts{end+1} = '< 0.01';  ok(end+1) = s.Fz0Err < 0.01;
        names{end+1} = ['max |Vx-V0| fit window ' tg]; vals(end+1) = s.dV;       tgts{end+1} = '< 0.1';   ok(end+1) = s.dV < 0.1;
        names{end+1} = ['max |Vx-V0| to 0.5 g ' tg];   vals(end+1) = s.dV05;     tgts{end+1} = 'report';  ok(end+1) = NaN;
        names{end+1} = ['max |Vx-V0| whole ramp ' tg]; vals(end+1) = s.dVfull;   tgts{end+1} = 'report';  ok(end+1) = NaN;
        names{end+1} = ['max |T_fl-T_fr| Nm ' tg];     vals(end+1) = s.dTmax;
        if TV_off, tgts{end+1} = '< 1e-6'; ok(end+1) = s.dTmax < 1e-6;
        else,      tgts{end+1} = 'report'; ok(end+1) = NaN; end
        names{end+1} = ['sum Fy vs m*ay ' tg];         vals(end+1) = s.balance;  tgts{end+1} = '< 0.05';  ok(end+1) = s.balance < 0.05;
        names{end+1} = ['solver conv. (r) ' tg];       vals(end+1) = s.conv;     tgts{end+1} = '< 0.01';  ok(end+1) = s.conv < 0.01;
    end
    names{end+1} = 'left/right symmetry (r)'; vals(end+1) = symErr; tgts{end+1} = '< 0.02'; ok(end+1) = symErr < 0.02;
    Results = table(names(:), vals(:), tgts(:), ok(:), 'VariableNames', {'Check','Value','Target','Pass'});
    fprintf('\n=== %s ===\n', tag);  disp(Results);
    writetable(Results, fullfile(out_dir,['verification_results_' tag '.csv']));

    F(c) = figure('Color','w','Name',tag); light_theme(F(c)); hold on; grid on;
    style = {'-','--'};
    for side = 1:2
        s = runs{side};  kk = s.tu >= 2;
        plot(abs(s.dd(kk))*180/pi, abs(s.ay(kk))/g, style{side}, 'Color', col(c,:), 'LineWidth', 1.5);
    end
    xlabel('|road-wheel angle| [deg]'); ylabel('|a_y| [g]'); legend('left','right','Location','southeast');
    title(['SIS: a_y vs steering (' strrep(tag,'_',' ') ')']);
    exportgraphics(F(c), fullfile(out_dir,['sis_ay_vs_delta_' tag '.png']), 'Resolution',200);
end
close_system(mdl, 0);
fprintf('Saved to "%s".\n', out_dir);

%% Local functions
function s = analyse(so,sig,tu,time,dd_deg,m,g,a,b,L,V0,Fz_static)
Vx = getsig(so,sig.Vx,tu);  r = getsig(so,sig.r,tu);  Fz = getsig(so,sig.Fz,tu);
dd = interp1(time,dd_deg*pi/180,tu,'linear','extrap');
ydot = getsig(so,sig.ydot,tu);
ay = movmean(gradient(ydot,tu),11) + Vx.*r;              % body lateral acceleration
k  = tu >= 2;                                            % ramp only
w  = k & abs(ay)/g >= 0.1 & abs(ay)/g <= 0.2;            % fit window
p  = polyfit(abs(ay(w)),abs(dd(w)),1);                   % delta = p1*ay + p2
s.p1 = p(1);  s.Vm = mean(Vx(w));
s.Ku_est = s.p1 - L/s.Vm^2;
s.A = compute_A(tu(k), dd(k)*180/pi, ay(k));
s.FzSumErr = max(abs(sum(Fz,2)-m*g))/(m*g);
s.Fz0Err   = max(abs(Fz(1,:)-Fz_static)./Fz_static);
s.dV     = max(abs(Vx(w)-V0));
kk = k & abs(ay)/g <= 0.5;
s.dV05   = max(abs(Vx(kk)-V0));
s.dVfull = max(abs(Vx(k)-V0));
dT = getsig(so,sig.dT,tu);  s.dTmax = max(abs(dT));
Fy = getsig(so,sig.FyB,tu);  sf = abs(sum(Fy,2));
s.balance = max(abs(sf(w)-m*abs(ay(w))))/max(m*abs(ay(w)));
s.so = so;  s.tu = tu;  s.dd = dd;  s.ay = ay;
end

function c = convergence(so,so2,sig,tu)
r1 = getsig(so,sig.r,tu);  r2 = getsig(so2,sig.r,tu);
c = max(abs(r1-r2))/max(abs(r1));
end

function y = getsig(so,name,tu)
% Fetch a To Workspace or logged signal and resample it onto tu.
v = [];
try, v = so.get(name); catch, end
if isempty(v)
    try, v = so.logsout.getElement(name).Values; catch, end
end
if isempty(v), error('Signal "%s" not found in the simulation output.', name); end
t = v.Time;  y = squeeze(v.Data);
if size(y,1) ~= numel(t), y = y.'; end
[t,iu] = unique(t);  y = y(iu,:);
y = interp1(t,y,tu,'linear','extrap');
end

function light_theme(f)
try, theme(f,'light'); catch, end
end
