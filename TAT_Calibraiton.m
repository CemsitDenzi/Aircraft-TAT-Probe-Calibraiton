clc; clear; close all;

load("flightdata.mat")



mach_data = MACH.data;
tat_data  = TAT.data;
alt_data  = ALT.data; 
sat_data  = SAT.data;

mach_rate = MACH.Rate;
tat_rate  = TAT.Rate;
alt_rate  = ALT.Rate; 
sat_rate  = SAT.Rate;

dt_mach = 1 / mach_rate;
t_mach = (0 : length(mach_data) - 1)' * dt_mach;

dt_tat = 1 / tat_rate;
t_tat = (0 : length(tat_data) - 1)' * dt_tat;

dt_alt = 1 / alt_rate;
t_alt = (0 : length(alt_data) - 1)' * dt_alt;

dt_sat = 1 / sat_rate;
t_sat = (0 : length(sat_data) - 1)' * dt_sat;

mach_synced = interp1(t_mach, mach_data, t_tat, 'linear', 'extrap');
alt_synced  = interp1(t_alt, alt_data, t_tat, 'linear', 'extrap');
sat_synced  = interp1(t_sat, sat_data, t_tat, 'linear', 'extrap');

mach_squared = (mach_synced) .^ 2;



% Find constant altitude
target_alt = mode(round(alt_synced / 100) * 100); 

alt_tolerance = 50; 
idx_const_alt = abs(alt_synced - target_alt) <= alt_tolerance;
idx_const_alt(find(idx_const_alt,1,'last') : end) = 0;

mach_sq_filtered = mach_squared(idx_const_alt);
tat_filtered     = tat_data(idx_const_alt);

%% Plot
figure(1);

plot(mach_sq_filtered, tat_filtered, 'b.', 'DisplayName', 'Ucus Verisi');
hold on; grid on;
% xlim([0 0.6])

 % p = polyfit(mach_sq_filtered, tat_filtered, 1)

% Linear fit adjusted manually, will be fixed later 
 p = [41 -40.1575];

poly_idx  = 0 :0.01 :0.6;

% y_fit = polyval(p, mach_sq_filtered);
y_fit = polyval(p, poly_idx);

plot(poly_idx, y_fit, 'r--', 'LineWidth', 2);

% Solve for recovery factor 
syms r 

%Choose a value from linear fit to solve for recovery factor
% e.g M^2 = 0.3 and T_total = -27.7575 degree cel.
eq1 = (p(2) + 273.15) == (-27.7575 + 273.15) /(1 + r * 0.2 * 0.3);   
r_ = solve(eq1,r);
r_val = double(r_)

Ts = (tat_data + 273.15) ./ (1 + r_val * 0.2 * mach_squared);

xlabel('Mach square (M^2)');
ylabel('Total Air Temperature (TAT) [^\circ C]');
title(sprintf('TAT vs M^2 (Alt.: ~%d)', target_alt));

 figure(2);
 plot(t_tat, sat_synced, 'g', 'LineWidth', 1.5);hold on;
 plot(t_tat, Ts - 273.15,'b', 'LineWidth',1.5);
 legend("Real data","Calculated data -")


 grid on;
 xlabel('Time (s)');
 ylabel('Static Air Temperature (SAT) [^\circ C]');
 title('SAT ');





