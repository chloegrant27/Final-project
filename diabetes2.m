%% bolie_multi_meal_IR.m
% Bolie insulin-glucose model over 24 h with multiple meals.
% Compare NORMAL vs INSULIN-RESISTANT subject.

clear; clc; close all;

%% ---- Shared constants ----
V     = 10;      % distribution volume 
kxdeg = 0.25;    % insulin degradation rate

% ---- Simulate 24 hours (minutes) ----
tspan = [0 1440];         % 0–1440 min = 24 h

% Meal times: breakfast 8:00, lunch 12:00, dinner 18:00 (in minutes)
meal_times = [8 12 18] * 60;
sigma      = 40;          % spread (min) of each meal peak

% Shape function for meals (unit amplitude); strength will be scaled by Gmeal
meal_shape = @(t) sum( exp(-0.5*((t - meal_times)/sigma).^2) );

% No exogenous insulin injection
I_dot = @(t) 0;

%% ================= NORMAL SUBJECT (baseline homeostasis) =================
% Target fasting values
Xf_N = 10;        % fasting insulin (model units)
Yf_N = 95;        % fasting glucose ~95 mg/dL

parN.V     = V;
parN.kxdeg = kxdeg;
parN.Yb    = 80;                  % secretion threshold (< fasting)

% Enforce fasting SS for insulin: 0 = -kxdeg*X + kins*(Y - Yb)
parN.kins  = kxdeg * Xf_N / (Yf_N - parN.Yb);

% Glucose utilization parameters (tuned for decent meal recovery)
parN.kliv  = 3.0e-4;              % hepatic insulin-dependent uptake
parN.k0    = 3.0e-3;              % basal uptake
parN.kmus  = 6.0e-4;              % muscle insulin-dependent uptake

% Enforce fasting SS for glucose: 0 = Gbasal - kliv*X*Y - (k0 + kmus*X)*Y
parN.Gbasal = (parN.kliv*Xf_N + parN.k0 + parN.kmus*Xf_N) * Yf_N;

% Meal "strength" for normal subject
parN.Gmeal  = 8;                  % scales meal_shape(t)

%% ================= INSULIN-RESISTANT SUBJECT =================
% Start from normal, then modify
parIR       = parN;

% Target fasting values for IR subject (hyperglycemia + hyperinsulinemia)
Xf_IR = 25;       % higher fasting insulin
Yf_IR = 150;      % fasting glucose >= 126 mg/dL

% Make β-cell response require higher glucose (right-shifted)
parIR.Yb   = 110;

% Recompute kins so (Xf_IR, Yf_IR) is steady for insulin:
parIR.kins = kxdeg * Xf_IR / (Yf_IR - parIR.Yb);

% Insulin resistance: weaker liver & muscle response, less basal uptake
parIR.kliv = parN.kliv * 0.3;     % ↓ hepatic insulin sensitivity
parIR.kmus = parN.kmus * 0.3;     % ↓ muscle insulin sensitivity
parIR.k0   = parN.k0   * 0.7;     % ↓ basal insulin-independent uptake

% Recompute Gbasal so (Xf_IR, Yf_IR) is fasting steady state:
parIR.Gbasal = (parIR.kliv*Xf_IR + parIR.k0 + parIR.kmus*Xf_IR) * Yf_IR;

% Same meal pattern, but effectively "larger" net appearance in IR subject
parIR.Gmeal = parN.Gmeal * 1.3;

%% ================= Bolie ODEs (same structure for both) =================
% y(1) = X(t) (insulin), y(2) = Y(t) (glucose)
bolie_rhs = @(t, y, p) [
    ( I_dot(t) ...
      - p.kxdeg * y(1) ...
      + p.kins  * max(y(2) - p.Yb, 0) ) / p.V ;                     % dX/dt

    ( p.Gbasal + p.Gmeal * meal_shape(t) ...
      - p.kliv * y(1) * y(2) ...
      - (p.k0 + p.kmus * y(1)) * y(2) ) / p.V                      % dY/dt
];

%% ================= Simulate over 24 h =================
y0_N  = [Xf_N;  Yf_N ];     % normal fasting equilibrium
y0_IR = [Xf_IR; Yf_IR];     % IR fasting equilibrium

opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

[tN, yN]   = ode45(@(t,y) bolie_rhs(t,y,parN),   tspan, y0_N,  opts);
[tIR, yIR] = ode45(@(t,y) bolie_rhs(t,y,parIR),  tspan, y0_IR, opts);

XN  = yN(:,1);   YN  = yN(:,2);
XIR = yIR(:,1);  YIR = yIR(:,2);

%% ================= Plots =================

% ---- Glucose over the day ----
figure; hold on;
plot(tN/60,  YN,  'LineWidth', 2);
plot(tIR/60, YIR, 'LineWidth', 2);

% Vertical lines at meal times (in hours)
for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end


xlabel('Time (hours)');
ylabel('Glucose [mg/dL]');
title('Glucose: Normal vs Insulin-Resistant (multiple meals, Bolie model)');
legend('Normal','Insulin-resistant','Location','Best');
grid on;

% ---- Insulin over the day ----
figure; hold on;
plot(tN/60,  XN,  'LineWidth', 2);
plot(tIR/60, XIR, 'LineWidth', 2);

for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end

xlabel('Time (hours)');
ylabel('Insulin (µIU/mL)');
title('Insulin: Normal vs Insulin-Resistant (multiple meals, Bolie model)');
legend('Normal','Insulin-resistant','Location','Best');
grid on;

% ---- Optional: show common glucose input pattern ----
tt = linspace(tspan(1), tspan(2), 1000);
G_in_N  = parN.Gbasal  + parN.Gmeal  * arrayfun(meal_shape, tt);
G_in_IR = parIR.Gbasal + parIR.Gmeal * arrayfun(meal_shape, tt);

figure; hold on;
plot(tt/60, G_in_N,  'LineWidth', 2);
plot(tt/60, G_in_IR, 'LineWidth', 2);
for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end
xlabel('Time (hours)');
ylabel('Glucose appearance \dot{G}(t) (arb. units)');
title('Basal + meal glucose input: Normal vs Insulin-Resistant');
legend('Normal input','IR input','Location','Best');
grid on;
