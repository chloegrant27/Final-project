%% bolie_multi_meal_baseline.m
% Bolie insulin-glucose model over a "day" with multiple meals.
% Glucose & insulin oscillate around a homeostatic baseline.

clear; clc; close all;

%% ---- Basic constants ----
V     = 10;      % extracellular volume
kxdeg = 0.25;    % insulin degradation rate

% Target fasting (homeostatic) values for NORMAL subject
Xf = 10;         % fasting insulin (model units)
Yf = 95;         % fasting glucose ~95 mg/dL

%% ---- Meal schedule (in minutes) ----
% Simulate 24 hours (0–1440 min)
tspan = [0 1440];

% Meal times: breakfast 8:00, lunch 12:00, dinner 18:00
meal_times = [8 12 18] * 60;     % minutes
meal_sizes = [8 10 9];           % relative meal "sizes" (tunable)
sigma      = 40;                 % spread of each meal peak (min)

% Glucose meal input as sum of Gaussians
meal_fun = @(t) sum(meal_sizes .* exp(-0.5*((t - meal_times)/sigma).^2));

% No exogenous insulin injection
I_dot = @(t) 0;

%% ---- Parameter set for NORMAL subject ----
par.V     = V;
par.Yb    = 80;       % threshold for insulin secretion (< fasting)
par.kxdeg = kxdeg;

% Enforce fasting steady state for insulin:
% 0 = -kxdeg*Xf + kins*(Yf - Yb)  ->  kins = kxdeg*Xf / (Yf - Yb)
par.kins  = kxdeg * Xf / (Yf - par.Yb);

% Glucose utilization parameters (tune for realistic dynamics)
par.kliv  = 3.0e-4;   % hepatic insulin-dependent uptake
par.k0    = 3.0e-3;   % basal insulin-independent uptake
par.kmus  = 6.0e-4;   % muscle insulin-dependent uptake

% Enforce fasting steady state for glucose:
% 0 = Gbasal - kliv*Xf*Yf - (k0 + kmus*Xf)*Yf
par.Gbasal = (par.kliv*Xf + par.k0 + par.kmus*Xf) * Yf;

%% ---- Bolie ODEs ----
% y(1) = X(t): insulin
% y(2) = Y(t): glucose (mg/dL-ish)

bolie_rhs = @(t, y, p) [
    ( I_dot(t) ...
      - p.kxdeg * y(1) ...
      + p.kins  * max(y(2) - p.Yb, 0) ) / p.V ;              % dX/dt

    ( p.Gbasal + meal_fun(t) ...
      - p.kliv * y(1) * y(2) ...
      - (p.k0 + p.kmus * y(1)) * y(2) ) / p.V               % dY/dt
];

%% ---- Simulate over 24 hours ----
y0   = [Xf; Yf];     % start exactly at fasting baseline
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

[t, y] = ode45(@(t,y) bolie_rhs(t,y,par), tspan, y0, opts);

X = y(:,1);  % insulin
Y = y(:,2);  % glucose

%% ---- Plot GLUCOSE over the day ----
figure; hold on;
plot(t/60, Y, 'LineWidth', 2);   % convert time to hours for x-axis

% Mark meals
for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end




xlabel('Time (hours)');
ylabel('Glucose [mg/dL]');
title('Baseline glucose: oscillations with multiple meals (Bolie model)');
grid on;

%% ---- Plot INSULIN over the day ----
figure; hold on;
plot(t/60, X, 'LineWidth', 2);

for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end

xlabel('Time (hours)');
ylabel('Insulin (µIU/mL)');
title('Baseline insulin: oscillations with multiple meals (Bolie model)');
grid on;

%% ---- Optional: visualize glucose input over time ----
tt = linspace(tspan(1), tspan(2), 1000);
G_in = par.Gbasal + arrayfun(meal_fun, tt);

figure; hold on;
plot(tt/60, G_in, 'LineWidth', 2);
for k = 1:length(meal_times)
    xline(meal_times(k)/60, 'k:');
end
xlabel('Time (hours)');
ylabel('Glucose appearance \dot{G}(t) (arb. units)');
title('Basal + meal glucose input over 24 hours');
grid on;
