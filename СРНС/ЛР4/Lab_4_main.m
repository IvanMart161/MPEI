clear all
close all
clc

hour = 9;
min = 50;
sec = 52;
time = [hour min sec];
t = 3600 * time(1) + 60 * time(2) + time(3);

SatsIDs = 1:24;
config.c = 299792458;
config.Rz = 6371e3;
config.Rh = 19100e3;
config.mask_angle_rad = deg2rad(10);

wgs84 = wgs84Ellipsoid('kilometer');

lat_true = 267;
lon_true = 105;
h_true = 150e-3;
[config.X_ecef_true(1,1), config.X_ecef_true(2,1), config.X_ecef_true(3,1)] = geodetic2ecef(wgs84, lat_true, lon_true, h_true);
config.X_ecef_true = config.X_ecef_true * 1e3;

SatPos_ECEF_vis = [];
for k = 1:length(SatsIDs)
    SatPos_ECEF_full(:,k) = ephemerids(SatsIDs(k), t);
    if visible(SatPos_ECEF_full(1:3,k), config)
        SatPos_ECEF_vis = [SatPos_ECEF_vis SatPos_ECEF_full(1:3,k)];
    end
end

visIDs = [1 2 3 4 5 6 7];
SatPos_ECEF_vis = SatPos_ECEF_vis(:, visIDs);

figure
ellipsoid(0, 0, 0, wgs84.SemimajorAxis, wgs84.SemimajorAxis, wgs84.SemiminorAxis)
hold on
p1 = plot3(config.X_ecef_true(1,1)*1e-3, config.X_ecef_true(2,1)*1e-3, config.X_ecef_true(3,1)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'r', 'DisplayName', "Истинное положение приемника");
plot3(config.X_ecef_true(1,1)*1e-3, config.X_ecef_true(2,1)*1e-3, config.X_ecef_true(3,1)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'r');
daspect([1 1 1])
alpha 0.5
grid on

p2 = plot3(SatPos_ECEF_full(1,:)*1e-3, SatPos_ECEF_full(2,:)*1e-3, SatPos_ECEF_full(3,:)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b', 'DisplayName', "Истинное положение всех спутников");
plot3(SatPos_ECEF_full(1,:)*1e-3, SatPos_ECEF_full(2,:)*1e-3, SatPos_ECEF_full(3,:)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b')

p3 = plot3(SatPos_ECEF_vis(1,:)*1e-3, SatPos_ECEF_vis(2,:)*1e-3, SatPos_ECEF_vis(3,:)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'g', 'DisplayName', "Истинное положение видимых спутников");
plot3(SatPos_ECEF_vis(1,:)*1e-3, SatPos_ECEF_vis(2,:)*1e-3, SatPos_ECEF_vis(3,:)*1e-3, 'o', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'g')

max_xyz = 7000;
plot3([-max_xyz max_xyz], [0 0], [0 0], 'k')
plot3([0 0], [-max_xyz max_xyz], [0 0], 'k')
plot3([0 0], [0 0], [-max_xyz max_xyz], 'k')
quiver3(0, 0, 0, 8000, 0, 0, 'k')
quiver3(0, 0, 0, 0, 8000, 0, 'k')
quiver3(0, 0, 0, 0, 0, 8000, 'k')
legend([p1 p2 p3])
xlabel('X (ECEF), км')
ylabel('Y (ECEF), км')
zlabel('Z (ECEF), км')
set(gca, 'FontSize', 12)
view([120, 30])

H = zeros(length(visIDs), 4);
for j = 1:length(visIDs)
    D = sqrt((SatPos_ECEF_vis(1,j) - config.X_ecef_true(1,1))^2 + (SatPos_ECEF_vis(2,j) - config.X_ecef_true(2,1))^2 + (SatPos_ECEF_vis(3,j) - config.X_ecef_true(3,1))^2);
    H(j,1) = (config.X_ecef_true(1,1) - SatPos_ECEF_vis(1,j)) / D;
    H(j,2) = (config.X_ecef_true(2,1) - SatPos_ECEF_vis(2,j)) / D;
    H(j,3) = (config.X_ecef_true(3,1) - SatPos_ECEF_vis(3,j)) / D;
    H(j,4) = 1;
end
DOP_true = sqrt(trace(inv(H' * H)));

NumofMeas = 1000;
PD_meas = zeros(size(SatPos_ECEF_vis, 2), NumofMeas);
std_n = 20;
c_delta_tau = 100;
X_0 = [config.X_ecef_true + [100; 100; 100]; c_delta_tau + 20];
X_stor = zeros(4, NumofMeas);
SatPos_err = SatPos_ECEF_vis;
SatPos_err(:, :) = SatPos_err(:,:) + 500; 

for k = 1:NumofMeas
    for q = 1:size(SatPos_ECEF_vis, 2)
        PD_meas(q,k) = norm(config.X_ecef_true - SatPos_ECEF_vis(:,q)) + c_delta_tau + randn * std_n;
    end
    if k == 1
        [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis(:,:) + 0);
        % [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis(:,:) + 5);
        % [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis(:,:) + 10);
        % [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis(:,:) + 30);
        % [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis(:,:) + 50);
    else
        [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis(:,:) + 0);
        % [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis(:,:) + 5);
        % [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis(:,:) + 10);
        % [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis(:,:) + 30);
        % [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis(:,:) + 50);
    end
    X_stor(:,k) = X;
end

figure
subplot(4,1,1)
plot(X_stor(1,:))
subplot(4,1,2)
plot(X_stor(2,:))
subplot(4,1,3)
plot(X_stor(3,:))
subplot(4,1,4)
plot(X_stor(4,:))
grid on

%% 3D-визуализация Земли с картой и проекциями спутников
figure('Color', 'w', 'Name', '3D ECEF: Земля и спутники');
hold on;

load('topo.mat', 'topo', 'topomap1');
lat_grid = linspace(-90, 90, size(topo, 1));
lon_grid = linspace(0, 360, size(topo, 2));
[LON, LAT] = meshgrid(lon_grid, lat_grid);

[Xe, Ye, Ze] = geodetic2ecef(wgs84, LAT, LON, zeros(size(LAT)));

surf(Xe, Ye, Ze, 'CData', topo, ...
    'FaceColor', 'texturemap', ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.95, ...
    'HandleVisibility', 'off');
demcmap(topo); % реалистичная палитра рельефа и океанов (из Mapping Toolbox)

load coastlines
[Xc, Yc, Zc] = geodetic2ecef(wgs84, coastlat, coastlon, 25);
plot3(Xc, Yc, Zc, 'Color', [0.15 0.15 0.15], 'LineWidth', 0.8, 'HandleVisibility', 'off');

% 3. Координаты в километрах
rx_km      = config.X_ecef_true * 1e-3;
sat_all_km = SatPos_ECEF_full(1:3, :) * 1e-3;
sat_vis_km = SatPos_ECEF_vis(1:3, :)  * 1e-3;

% 4. Проекции (подспутниковые точки) на поверхность эллипсоида (h = 0)
[lat_all, lon_all, ~] = ecef2geodetic(wgs84, sat_all_km(1,:), sat_all_km(2,:), sat_all_km(3,:));
[Xp_all, Yp_all, Zp_all] = geodetic2ecef(wgs84, lat_all, lon_all, zeros(size(lat_all)));

[lat_vis, lon_vis, ~] = ecef2geodetic(wgs84, sat_vis_km(1,:), sat_vis_km(2,:), sat_vis_km(3,:));
[Xp_vis, Yp_vis, Zp_vis] = geodetic2ecef(wgs84, lat_vis, lon_vis, zeros(size(lat_vis)));

% Линии проекции (надир) от всех спутников к поверхности
for k = 1:size(sat_all_km, 2)
    plot3([sat_all_km(1,k) Xp_all(k)], ...
          [sat_all_km(2,k) Yp_all(k)], ...
          [sat_all_km(3,k) Zp_all(k)], ...
          ':', 'Color', [0.2 0.4 0.9], 'LineWidth', 0.9, 'HandleVisibility', 'off');
end

% Линии проекции от видимых спутников к поверхности + линии визирования от приемника
for k = 1:size(sat_vis_km, 2)
    plot3([sat_vis_km(1,k) Xp_vis(k)], ...
          [sat_vis_km(2,k) Yp_vis(k)], ...
          [sat_vis_km(3,k) Zp_vis(k)], ...
          '--', 'Color', [0 0.7 0.2], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    % Луч визирования от приемника к видимому спутнику
    plot3([rx_km(1) sat_vis_km(1,k)], ...
          [rx_km(2) sat_vis_km(2,k)], ...
          [rx_km(3) sat_vis_km(3,k)], ...
          '-', 'Color', [0.9 0.2 0.2 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');
end

p1 = plot3(rx_km(1), rx_km(2), rx_km(3), 'o', 'MarkerSize', 9, ...
    'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', ...
    'DisplayName', 'Истинное положение приемника');

p2 = plot3(sat_all_km(1,:), sat_all_km(2,:), sat_all_km(3,:), 'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b', ...
    'DisplayName', 'Все спутники');

p3 = plot3(sat_vis_km(1,:), sat_vis_km(2,:), sat_vis_km(3,:), 'o', 'MarkerSize', 9, ...
    'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k', ...
    'DisplayName', 'Видимые спутники');

p4 = plot3(Xp_all, Yp_all, Zp_all, 'x', 'MarkerSize', 7, 'LineWidth', 1.5, ...
    'Color', [0 0.2 0.8], 'DisplayName', 'Проекции всех спутников');

p5 = plot3(Xp_vis, Yp_vis, Zp_vis, 'd', 'MarkerSize', 6, ...
    'MarkerFaceColor', [0 0.8 0.2], 'MarkerEdgeColor', 'k', ...
    'DisplayName', 'Проекции видимых спутников');

max_xyz = 8500;
quiver3(0, 0, 0, max_xyz, 0, 0, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
quiver3(0, 0, 0, 0, max_xyz, 0, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
quiver3(0, 0, 0, 0, 0, max_xyz, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
text(max_xyz*1.05, 0, 0, 'X', 'FontWeight', 'bold');
text(0, max_xyz*1.05, 0, 'Y', 'FontWeight', 'bold');
text(0, 0, max_xyz*1.05, 'Z', 'FontWeight', 'bold');

daspect([1 1 1]);
grid on;
box on;
legend([p1 p2 p3 p4 p5], 'Location', 'bestoutside');
xlabel('X (ECEF), км');
ylabel('Y (ECEF), км');
zlabel('Z (ECEF), км');
set(gca, 'FontSize', 12);
view([120, 30]);
rotate3d on;

% 7. Оси ECEF
max_xyz = 8500;
quiver3(0, 0, 0, max_xyz, 0, 0, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
quiver3(0, 0, 0, 0, max_xyz, 0, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
quiver3(0, 0, 0, 0, 0, max_xyz, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
text(max_xyz*1.05, 0, 0, 'X', 'FontWeight', 'bold');
text(0, max_xyz*1.05, 0, 'Y', 'FontWeight', 'bold');
text(0, 0, max_xyz*1.05, 'Z', 'FontWeight', 'bold');

% 8. Оформление
daspect([1 1 1]);
grid on;
box on;
legend([p1 p2 p3 p4 p5], 'Location', 'bestoutside');
xlabel('X (ECEF), км');
ylabel('Y (ECEF), км');
zlabel('Z (ECEF), км');
set(gca, 'FontSize', 12);
view([120, 30]);
rotate3d on;

disp("Геометрический фактор")
disp(DOP_true)
disp("Флуктуационная ошибка оценок")
disp([std(X_stor(1,:)) std(X_stor(2,:)) std(X_stor(3,:)) std(X_stor(4,:))])
disp("Систематическая ошибка оценок")
disp([mean(X_stor(1,:)) - config.X_ecef_true(1) mean(X_stor(2,:)) - config.X_ecef_true(2) mean(X_stor(3,:)) - config.X_ecef_true(3) mean(X_stor(4,:)) - c_delta_tau])
