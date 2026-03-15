%% Problem 4: Mission to Didymos
% Aras Vakilimafakheri
% Prof. Yuri Shimane 
% MAE 146 - Astronautics
% Final Project

%% Given Constants:
clc; 
clear; 
close all;
format long;

AU = 149.6e6;   % [km]
MU = 132712000000;  % [km^3/s^2]
day = 86400;    % [s]

kep_earth = [1.00000011*AU;
             0.016710212;
             deg2rad(0.00005);
             deg2rad(-11.26064);
             deg2rad(102.94719);
             deg2rad(100.46435)];

kep_didymos = [1.6442*AU;
               0.38385;
               deg2rad(3.4079);
               deg2rad(73.196);
               deg2rad(319.321);
               deg2rad(195.0)];

%% (a) What are the position and velocity vectors of Earth on t = tref + 12 days?
% First compute the cartesian state of 
% Earth at the reference time

cartesian_earth_ref = kep2rv(kep_earth, MU);

% Propogate the Earth cartesian state by 12 days

t_earth = 12*day;
cartesian_earth_12 = propagate_elliptical(cartesian_earth_ref, t_earth, MU);

% Extract velocity and position vector via matrix index

earth_pos_12 = cartesian_earth_12(1:3);
earth_velocity_12 = cartesian_earth_12(4:6);

disp('Earth position vector @ t = tref + 12 days [km]:')
disp(earth_pos_12')
disp('Earth velocity vector @ t = tref + 12 days [km/s]:')
disp(earth_velocity_12')

%% (b) What are the position and velocity vectors of Didymos on t = tref + 412 days?

% First compute the cartesian state of 
% Didymos at the reference time

cartesian_didymos_ref = kep2rv(kep_didymos, MU);

% Propogate the Didymos cartesian state by 412 days

t_didymos = 412*day;
cartesian_didymos_412 = propagate_elliptical(cartesian_didymos_ref, t_didymos, MU);

% Extract velocity and position vector via matrix index

didymos_pos_412 = cartesian_didymos_412(1:3);
didymos_velocity_412 = cartesian_didymos_412(4:6);

disp('Didymos position vector @ t = tref + 412 days [km]:')
disp(didymos_pos_412')

disp('Didymos velocity vector @ t = tref + 412 days [km/s]:')
disp(didymos_velocity_412')

%% (c) Earth to Didymos Transfer Cost
% Compute time of flight

departure = 12*day;
arrival = 412*day;
tof = arrival - departure;

% Lambert solver parameters

cw = 0;
eps = 1e-8;
tol = 1e-10;

% Solve Lambert's problem

[v1_lambert, v2_lambert, residual] = lambert_universal(earth_pos_12, didymos_pos_412, tof, MU, cw, eps, tol);

% Compute cost requirements

delta_v_earth = norm(v1_lambert - earth_velocity_12);
delta_v_didymos = norm(v2_lambert - didymos_velocity_412);

total_delta_v = delta_v_earth + delta_v_didymos;

disp('Total mission cost [km/s]:')
disp(total_delta_v')

figure;
hold on; 
grid on;
axis equal;
xlabel('X [km]')
ylabel('Y [km]')
zlabel('Z [km]')
title('Earth to Didymos Transfer')

% Plot Earth orbit
ta_vals = linspace(0, 2*pi, 300);
earth_orbit = zeros(3, length(ta_vals));

% Generate for loop to plot many points on orbit so curve is smooth
for k = 1:length(ta_vals)
    kep_temp = kep_earth;
    kep_temp(6) = ta_vals(k);
    rv_temp = kep2rv(kep_temp, MU);
    earth_orbit(:,k) = rv_temp(1:3);
end

plot3(earth_orbit(1,:), earth_orbit(2,:), earth_orbit(3,:), 'g')

% Plot Didymos orbit
didymos_orbit = zeros(3, length(ta_vals));

% Generate for loop to plot many points on orbit so curve is smooth
for k = 1:length(ta_vals)
    kep_temp = kep_didymos;
    kep_temp(6) = ta_vals(k);
    rv_temp = kep2rv(kep_temp, MU);
    didymos_orbit(:,k) = rv_temp(1:3);
end

plot3(didymos_orbit(1,:), didymos_orbit(2,:), didymos_orbit(3,:), 'r')

% Plot transfer trajectory
% Builds the initial Cartesian state of the spacecraft transfer
cartesian_transfer_0 = [earth_pos_12; v1_lambert];
transfer_traj = zeros(3, 300);

for k = 1:300
    t_now = (k-1)/(300-1) * tof;
    rv_now = propagate_elliptical(cartesian_transfer_0, t_now, MU);
    transfer_traj(:,k) = rv_now(1:3);
end

plot3(transfer_traj(1,:), transfer_traj(2,:), transfer_traj(3,:), 'b')

% Mark departure and arrival points
plot3(earth_pos_12(1), earth_pos_12(2), earth_pos_12(3), 'g*')
plot3(didymos_pos_412(1), didymos_pos_412(2), didymos_pos_412(3), 'r*')

% Plot sun
plot3(0, 0, 0, 'ypentagram')

legend('Earth Orbit', 'Didymos Orbit', 'Transfer Orbit', 'Earth Departure', 'Didymos Arrival', 'Sun', 'FontSize', 8)

% Make graph 3D
view(3)

%% (d) Porkchop Plot
t_days = 0:5:1000;
DV_map = nan(length(t_days), length(t_days));

for i = 1:length(t_days)     % Launch Date (t0)
    t0 = t_days(i) * day;
    cartesian_earth_depart = propagate_elliptical(cartesian_earth_ref, t0, MU);
    for j = 1:length(t_days) % Arrival Date (tf)
        tf = t_days(j) * day;
        tof = tf - t0;
        if tof >= 100 * day
            cartesian_didymos_arrive = propagate_elliptical(cartesian_didymos_ref, tf, MU);
            try
                [v1_p, v2_p, ~] = lambert_universal(cartesian_earth_depart(1:3), cartesian_didymos_arrive(1:3), tof, MU, 0, 1e-10, 1e-4);
                dv = norm(v1_p - cartesian_earth_depart(4:6)) + norm(v2_p - cartesian_didymos_arrive(4:6));
                if dv < 50 % Filter out unphysical outliers
                    DV_map(j, i) = dv;
                end
            catch
                continue; % Skip failed convergences
            end
        end
    end
end
figure(2);
contourf(t_days, t_days, DV_map, 0:2:30);
colorbar; colormap('jet'); grid on;
xlabel('Launch Date [days from t_{ref}]'); ylabel('Arrival Date [days from t_{ref}]');
title('Didymos Outbound Porkchop Plot (\DeltaV [km/s])');

%% (e) Optimal Trajectory Visualization
% Find minimum Delta-V point from the porkchop plot
[min_dv, linear_idx] = min(DV_map(:), [], 'omitnan');
[row, col] = ind2sub(size(DV_map), linear_idx);

best_t0_days = t_days(col);
best_tf_days = t_days(row);
best_tof = (best_tf_days - best_t0_days) * day;

fprintf('Local Minimum Found:\n');
fprintf(' Launch Date: t_ref + %.0f days\n', best_t0_days);
fprintf(' Arrival Date: t_ref + %.0f days\n', best_tf_days);
fprintf(' Minimum Delta-V: %.4f km/s\n', min_dv);

% Recalculate best transfer
cartesian_earth_opt = propagate_elliptical(cartesian_earth_ref, best_t0_days * day, MU);
cartesian_didymos_opt = propagate_elliptical(cartesian_didymos_ref, best_tf_days * day, MU);

earth_pos_opt = cartesian_earth_opt(1:3);
earth_velocity_opt = cartesian_earth_opt(4:6);

didymos_pos_opt = cartesian_didymos_opt(1:3);
didymos_velocity_opt = cartesian_didymos_opt(4:6);

[v1_opt, v2_opt, residual_opt] = lambert_universal(earth_pos_opt, didymos_pos_opt, best_tof, MU, cw, eps, tol);

delta_v_earth_opt = norm(v1_opt - earth_velocity_opt);
delta_v_didymos_opt = norm(v2_opt - didymos_velocity_opt);
total_delta_v_opt = delta_v_earth_opt + delta_v_didymos_opt;

fprintf(' Recomputed Total Delta-V: %.4f km/s\n', total_delta_v_opt);
fprintf(' Lambert Residual: %.4e\n', residual_opt);

figure(3);
hold on;
grid on;
axis equal;
xlabel('X [km]');
ylabel('Y [km]');
zlabel('Z [km]');
title('Optimal Earth-Didymos Transfer Trajectory');

% Plot Earth orbit
ta_vals = linspace(0, 2*pi, 300);
earth_orbit = zeros(3, length(ta_vals));

for k = 1:length(ta_vals)
    kep_temp = kep_earth;
    kep_temp(6) = ta_vals(k);
    rv_temp = kep2rv(kep_temp, MU);
    earth_orbit(:,k) = rv_temp(1:3);
end

plot3(earth_orbit(1,:), earth_orbit(2,:), earth_orbit(3,:), 'g')

% Plot Didymos orbit
didymos_orbit = zeros(3, length(ta_vals));

for k = 1:length(ta_vals)
    kep_temp = kep_didymos;
    kep_temp(6) = ta_vals(k);
    rv_temp = kep2rv(kep_temp, MU);
    didymos_orbit(:,k) = rv_temp(1:3);
end

plot3(didymos_orbit(1,:), didymos_orbit(2,:), didymos_orbit(3,:), 'r')

% Plot optimal transfer trajectory
cartesian_transfer_opt = [earth_pos_opt; v1_opt];
transfer_traj = zeros(3, 300);

for k = 1:300
    t_now = (k-1)/(300-1) * best_tof;
    rv_now = propagate_elliptical(cartesian_transfer_opt, t_now, MU);
    transfer_traj(:,k) = rv_now(1:3);
end

plot3(transfer_traj(1,:), transfer_traj(2,:), transfer_traj(3,:), 'b')

% Mark departure and arrival points
plot3(earth_pos_opt(1), earth_pos_opt(2), earth_pos_opt(3), 'g*')
plot3(didymos_pos_opt(1), didymos_pos_opt(2), didymos_pos_opt(3), 'r*')

% Plot Sun
plot3(0, 0, 0, 'ypentagram')

legend('Earth Orbit', 'Didymos Orbit', 'Optimal Transfer Orbit', ...
       'Departure', 'Arrival', 'Sun', 'FontSize', 8)

view(3)