% Keep it in the same folder with run_sis.m, run_cs.m, run_swd.m, and run_tv.m

%% Environment 
g = 9.81; % Gravitational Acceleration [m/s^2]
Pabs = 101325; % Ambient Air Pressure [Pa]
Tair = 298.15; % Ambient Air Temperature [K]
mu_road = 1.0; % Nominal Road Friction Scaling

%% Vehicle Mass & Geometry
m = 250; % total vehicle + driver mass [kg]
L = 1.6; % wheelbase [m]
a = 0.72; % CG to front axle [m]
b = 0.88; % CG to rear axle [m]
tf = 1.20; % front track width [m]
tr = 1.18; % rear track width [m]
track = [tf, tr]; % Track Width Vector [front, rear]
h = 0.28; % CG height [m]
Iz = 110; % yaw moment of inertia [kg*m^2]
Jw = 0.30; % single wheel rotational inertia [kg*m^2]
Rw = 0.26035; % effective wheel rolling radius [m] (20.5 in tyre)

%% Static Loads
Fz_front      = (b / L) * m * g;              % 1348.875 N
Fz_rear       = (a / L) * m * g;              % 1103.625 N
Fz_front_init = [Fz_front/2; Fz_front/2];     % [674.4375; 674.4375] N 
Fz_rear_init  = [Fz_rear/2;  Fz_rear/2];      % [551.8125; 551.8125] N 

%% Aerodynamics
Af = 0.887; % frontal area [m^2]
Cd = 0.65; % longitudinal drag coefficient
Cl = 0; % aerodynamic lift coefficient
Cpm = 0; % aerodynamic pitch moment coefficient
vertOff = 0.35; % vertical reference offset [m]
xdot_tol   = 0.1; % low-speed longitudinal tolerance [m/s]
Fxtire_sat = 7e4; % Vehicle Body longitudinal force saturation [N]
Fytire_sat = 7e4; % Vehicle Body lateral force saturation [N]

%% Initial Conditions
V0 = 22.22222; %initial longitudinal speed [m/s]
X_o = 0; % initial inertial X position [m]
Y_o = 0; % initial inertial Y position [m]
ydot_o = 0; % initial lateral velocity [m/s]
psi_o = 0; % initial yaw angle [rad]
r_o = 0; % initial yaw rate [rad/s]
omega_X_ref = V0 / Rw; % initial wheel spin rate [rad/s]

%% Tyre Pacejka Magic Formula Data (Provisional fits: Hoosier 20.5x6.0-13 R25B (TTC Run 2 lateral, Run 49 long.))
grip_scale = 0.55; % global peak-force grip scaling

% Lateral Coefficients
Fz_y_table = [208;  656;  1101; 1546]; % normal load breakpoints [N]
By_table = [21.2; 14.0; 9.4;  7.0]; % stiffness factor B_y
Cy_table = [1.33; 1.53; 1.85; 1.94]; % shape factor C_y
Dy_table_raw = [560;  1733; 2730; 3535]; % unscaled peak lateral force [N]
Dy_table = Dy_table_raw * grip_scale; % scaled peak lateral force [N]
Ey_table = [0.54; 0.47; 0.42; 0.37]; % curvature factor E_y

% Longitudinal Coefficients
Fz_x_table = [203;  647;  1074; 1528]; % normal load breakpoints [N]
Bx_table = [15.2; 17.0; 20.5; 16.8]; % stiffness factor B_x 
Cx_table = [1.38; 1.38; 1.38; 1.38]; % shape factor C_x 
Dx_table_raw = [359;  1315; 2239; 2893]; % unscaled peak longitudinal force [N]
Dx_table = Dx_table_raw * grip_scale; % scaled peak longitudinal force [N]
Ex_table = [0; 0; 0; 0]; % curvature factor E_x

% Linear cornering stiffnesses (evaluated at static per-wheel loads)
tyre_cs = @(fz) interp1(Fz_y_table, By_table, fz) .* interp1(Fz_y_table, Cy_table, fz) .* interp1(Fz_y_table, Dy_table, fz);
Caf = 2 * tyre_cs(Fz_front / 2); % front axle cornering stiffness [N/rad]
Car = 2 * tyre_cs(Fz_rear  / 2); % rear axle cornering stiffness [N/rad]
Ku_passive = (m / L) * (b / Caf - a / Car);   % static linear understeer gradient [s^2/m]

%% Low-speed singularity protection
V_min_slip = 0.5; % slip-ratio & slip-angle denominator floor [m/s]
V_min_ref  = 1.0; % reference generator & feedforward low-speed cutoff [m/s]

%% Feedback PI Controller
ay_ref_limit = 1.1 * g; % reference lateral acceleration ceiling [m/s^2]
Kp = 100; % proportional gain [Nm/(rad/s)]
Ki = 1500; % integral gain [Nm/rad]
Mz_fb_sat = 200; % symmetric feedback output & integrator saturation [Nm]
Kb = 5; % back-calculation anti-windup gain [1/s]

%% Stateflow supervisor (Chart)
V_min_tv = 1.0; % minimum speed to enable TV [m/s]
delta_on = 0.05236; % steering enable threshold [rad] (~3.0 deg)
delta_off = 0.03491; % steering disable threshold [rad] (~2.0 deg)
Mz_on = 10.0; % demanded yaw-moment enable threshold [Nm]
Mz_off = 5.0; % demanded yaw-moment disable threshold [Nm]

% Yaw Moment Rate Limiter
Mz_slew_lim  = 1000; % symmetric slew-rate limit (+/-1000 Nm/s)

%% Torque Allocator
kf = 0.4; % nominal front axle Mz share
kr = 0.6; % nominal rear axle Mz share

%% Default driver throttle & mode flags
throttle = 0.18; 
Ku = 0; % default neutral-steer reference [s^2/m]

%% Motor Data
motor_data   = readtable("Motor data.csv");
omega_motor  = motor_data.Speed_rpm;
torque_motor = motor_data.Torque_Nm;
[omega_m, idx] = sort(omega_motor(:)); % breakpoints for the 1-D lookup (ascending)
torque_m = torque_motor(idx(:));
