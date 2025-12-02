%% bolie_day_oscillations_IR.m
% Daily glucose oscillations with meals:
% NORMAL vs PERIPHERAL IR vs HEPATIC IR vs BETA-CELL FAILURE
%
% Uses Bolie equations:
%   V dX/dt = I_dot - F1(X) + F2(Y)
%   V dY/dt = G_dot - F3(X,Y) - F4(X,Y)

clear; clc; close all;

%% ---- Model constants ----
V     = 10;
kxdeg = 0.25;

% Daily simulation: 0–1440 min (24 hours)
tspan = [0 1440];

% Meal times: 8 AM, 12 PM, 6 PM
meal_times = [8 12 18] * 60;  
sigma      = 40;   % meal width

% Meals for entire day
meal_fun = @(t) sum(exp(-0.5 * ((t - meal_times)/sigma).^2));

I_dot    = @(t) 0;       % no exogenous insulin


%% ================= NORMAL SUBJECT =================
Yf_N = 95;       % fasting glucose
Xf_N = 10;       % fasting insulin

parN.V     = V;
parN.kxdeg = kxdeg;
parN.Yb    = 80;

% Enforce fasting SS for insulin
parN.kins  = kxdeg * Xf_N / (Yf_N - parN.Yb);

% Glucose disposal (healthy physiology)
parN.kliv  = 3.0e-4;
parN.k0    = 3.0e-3;
parN.kmus  = 6.0e-4;

% Enforce fasting SS for glucose
parN.Gbasal = (parN.kliv*Xf_N + parN.k0 + parN.kmus*Xf_N) * Yf_N;

parN.Gmeal  = 8;   % meal magnitude


%% ================= INSULIN RESISTANCE TARGET =================
Yf_IR = 140;    % fasting glucose for ALL IR cases

%% ---- Helper: recompute basal G for fasting steady state ----
recompute_Gbasal = @(p, Xf, Yf) ...
    (p.kliv*Xf + p.k0 + p.kmus*Xf) * Yf;


%% ================= 1) PERIPHERAL IR =================
parP = parN;
Xf_P = 25;     % high fasting insulin (compensation)

parP.Yb    = 90;
parP.kins  = kxdeg * Xf_P / (Yf_IR - parP.Yb);

% Reduced muscle + basal disposal
parP.kmus  = parN.kmus * 0.25;
parP.k0    = parN.k0   * 0.5;

% Liver mostly normal
parP.kliv  = parN.kliv * 0.9;

parP.Gbasal = recompute_Gbasal(parP, Xf_P, Yf_IR);
parP.Gmeal  = parN.Gmeal;


%% ================= 2) HEPATIC IR =================
parH = parN;
Xf_H = 18;

parH.Yb   = 85;
parH.kins = kxdeg * Xf_H / (Yf_IR - parH.Yb);

% Liver severely insensitive
parH.kliv = parN.kliv * 0.25;

% Muscle mostly ok
parH.kmus = parN.kmus * 0.9;
parH.k0   = parN.k0   * 0.9;

parH.Gbasal = recompute_Gbasal(parH, Xf_H, Yf_IR);
parH.Gmeal  = parN.Gmeal;


%% ================= 3) BETA-CELL FAILURE =================
parB = parN;
Xf_B = 7;       % low fasting insulin

% Pancreas responds only at high glucose
parB.Yb   = 120;
parB.kins = kxdeg * Xf_B / (Yf_IR - parB.Yb);

% Sensitivity normal
parB.kliv = parN.kliv;
parB.kmus = parN.kmus;
parB.k0   = parN.k0;

parB.Gbasal = recompute_Gbasal(parB, Xf_B, Yf_IR);
parB.Gmeal  = parN.Gmeal;


%% ================= Bolie RHS =================
bolie_rhs = @(t, y, p) [
    ( I_dot(t) ...
    - p.kxdeg*y(1) ...
    + p.kins*max(y(2) - p.Yb, 0) ) / p.V ;

    ( p.Gbasal + p.Gmeal * meal_fun(t) ...
    - p.kliv*y(1)*y(2) ...
    - (p.k0 + p.kmus*y(1))*y(2) ) / p.V
];


%% ================= Simulations =================
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Normal
[tN, yN] = ode45(@(t,y) bolie_rhs(t,y,parN), tspan, [Xf_N; Yf_N], opts);

% Peripheral IR
[tP, yP] = ode45(@(t,y) bolie_rhs(t,y,parP), tspan, [Xf_P; Yf_IR], opts);

% Hepatic IR
[tH, yH] = ode45(@(t,y) bolie_rhs(t,y,parH), tspan, [Xf_H; Yf_IR], opts);

% Beta-cell Failure
[tB, yB] = ode45(@(t,y) bolie_rhs(t,y,parB), tspan, [Xf_B; Yf_IR], opts);


%% ================= Extract =================
YN = yN(:,2);  XN = yN(:,1);
YP = yP(:,2);  XP = yP(:,1);
YH = yH(:,2);  XH = yH(:,1);
YB = yB(:,2);  XB = yB(:,1);


%% ================= PLOTS =================

%% ---- Glucose Oscillations ----
figure; hold on;
plot(tN/60, YN, 'k', 'LineWidth', 2);
plot(tP/60, YP, 'b', 'LineWidth', 2);
plot(tH/60, YH, 'r', 'LineWidth', 2);
plot(tB/60, YB, 'm', 'LineWidth', 2);

% Meal markers
for m = meal_times
    xline(m/60, 'k:');
end



xlabel('Time (hours)');
ylabel('Glucose (mg/dL)');
title('Daily Glucose Oscillations: Normal vs. Types of Insulin Resistance');
legend('Normal','Peripheral IR','Hepatic IR','β-cell Failure', 'Location','Best');
grid on;


%% ---- Insulin Oscillations ----
figure; hold on;
plot(tN/60, XN, 'k', 'LineWidth', 2);
plot(tP/60, XP, 'b', 'LineWidth', 2);
plot(tH/60, XH, 'r', 'LineWidth', 2);
plot(tB/60, XB, 'm', 'LineWidth', 2);

for m = meal_times
    xline(m/60, 'k:');
end

xlabel('Time (hours)');
ylabel('Insulin (µIU/mL)');
title('Daily Insulin Oscillations: Normal vs. Types of Insulin Resistance');
legend('Normal','Peripheral IR','Hepatic IR','β-cell Failure', 'Location','Best');
grid on;
