clear all
close all
clc

%% 1. Исходные параметры моделирования и координаты потребителя
hour = 9;
min = 48;
sec = 40;
time = [hour min sec];
t = 3600*time(1) + 60*time(2) + time(3);
SatsIDs = 1:24;

config.c = 299792458;
config.Rz = 6371e3;
config.Rh = 19100e3;
config.mask_angle_rad = deg2rad(10);

wgs84 = wgs84Ellipsoid('kilometer');
lat_true = 55.754299;
lon_true = 37.706739;
h_true = 150e-3;
[config.X_ecef_true(1,1), config.X_ecef_true(2,1), config.X_ecef_true(3,1)] = geodetic2ecef(wgs84, lat_true, lon_true, h_true);
config.X_ecef_true = config.X_ecef_true * 1e3;

%% 2. Расчет эфемерид и отбор видимых спутников
SatPos_ECEF_vis = [];
for k = 1:length(SatsIDs)
    SatPos_ECEF_full(:,k) = ephemerids(SatsIDs(k), t);
    B = visible(SatPos_ECEF_full(1:3,k), config);
    if B == 1
        SatPos_ECEF_vis = [SatPos_ECEF_vis SatPos_ECEF_full(1:3,k)];
    end
end

visIDs = [1 2 3 4 5 6 7]; % менять для задачи № 2
SatPos_ECEF_vis = SatPos_ECEF_vis(:, visIDs);

%% 3. 3D-визуализация Земли с картой и проекциями спутников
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
demcmap(topo);

load coastlines
[Xc, Yc, Zc] = geodetic2ecef(wgs84, coastlat, coastlon, 25);
plot3(Xc, Yc, Zc, 'Color', [0.15 0.15 0.15], 'LineWidth', 0.8, 'HandleVisibility', 'off');

% Координаты в километрах
rx_km      = config.X_ecef_true * 1e-3;
sat_all_km = SatPos_ECEF_full(1:3, :) * 1e-3;
sat_vis_km = SatPos_ECEF_vis(1:3, :)  * 1e-3;

% Проекции (подспутниковые точки) на поверхность эллипсоида (h = 0)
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

% Линии проекции от видимых спутников к поверхности + лучи визирования
for k = 1:size(sat_vis_km, 2)
    plot3([sat_vis_km(1,k) Xp_vis(k)], ...
          [sat_vis_km(2,k) Yp_vis(k)], ...
          [sat_vis_km(3,k) Zp_vis(k)], ...
          '--', 'Color', [0 0.7 0.2], 'LineWidth', 1.3, 'HandleVisibility', 'off');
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

% Оси ECEF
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
xlabel('X_{ECEF}, км');
ylabel('Y_{ECEF}, км');
zlabel('Z_{ECEF}, км');
set(gca, 'FontSize', 12);
view([120, 30]);
rotate3d on;

%% 4. Расчет теоретического геометрического фактора (DOP)
H = zeros(length(visIDs), 4);
for j = 1:length(visIDs)
    D = sqrt((SatPos_ECEF_vis(1,j) - config.X_ecef_true(1,1))^2 ...
           + (SatPos_ECEF_vis(2,j) - config.X_ecef_true(2,1))^2 ...
           + (SatPos_ECEF_vis(3,j) - config.X_ecef_true(3,1))^2);
    H(j,1) = (config.X_ecef_true(1,1) - SatPos_ECEF_vis(1,j)) / D;
    H(j,2) = (config.X_ecef_true(2,1) - SatPos_ECEF_vis(2,j)) / D;
    H(j,3) = (config.X_ecef_true(3,1) - SatPos_ECEF_vis(3,j)) / D;
    H(j,4) = 1;
end
DOP_true = sqrt(trace(inv(H' * H)));

%% 5. Моделирование навигационных определений (МНК)
NumofMeas = 1000;
PD_meas = zeros(size(SatPos_ECEF_vis, 2), NumofMeas);
std_n = 10;                                                  % менять для задачи № 1
c_delta_tau = 100;
X_0 = [config.X_ecef_true + [100; 100; 100]; c_delta_tau + 20]; % менять для задачи № 1
X_stor = zeros(4, NumofMeas);

% --- Вариант А: для задач № 1 и № 2 (точные эфемериды) ---
for k = 1:NumofMeas
    for q = 1:size(SatPos_ECEF_vis, 2)
        PD_meas(q,k) = norm(config.X_ecef_true - SatPos_ECEF_vis(:,q)) + c_delta_tau + randn * std_n;
    end
    if k == 1
        [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis);
    else
        [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis);
    end
    X_stor(:,k) = X;
end

% --- Вариант Б: для задачи № 3 (погрешность координат спутников) ---
% std_eph = 10; % СКО погрешности координат спутников (менять: 0, 5, 10, 30, 50 м)
% for k = 1:NumofMeas
%     for q = 1:size(SatPos_ECEF_vis, 2)
%         PD_meas(q,k) = norm(config.X_ecef_true - SatPos_ECEF_vis(:,q)) + c_delta_tau + randn * std_n;
%     end
%     SatPos_ECEF_err = SatPos_ECEF_vis + randn(size(SatPos_ECEF_vis)) * std_eph;
%     if k == 1
%         [X, DOP] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_err);
%     else
%         [X, DOP] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_err);
%     end
%     X_stor(:,k) = X;
% end

%% 6. Графики оценок и вывод статистики
figure('Color', 'w', 'Name', 'Оценки координат и смещения шкалы времени');
subplot(4,1,1)
plot(X_stor(1,:))
ylabel('X, м')
grid on

subplot(4,1,2)
plot(X_stor(2,:))
ylabel('Y, м')
grid on

subplot(4,1,3)
plot(X_stor(3,:))
ylabel('Z, м')
grid on

subplot(4,1,4)
plot(X_stor(4,:))
ylabel('c\Delta\tau, м')
xlabel('Номер отсчета, k')
grid on

disp('Геометрический фактор')
disp(DOP_true)
disp('Систематическая ошибка оценок')
disp([mean(X_stor(1,:)) - config.X_ecef_true(1), ...
      mean(X_stor(2,:)) - config.X_ecef_true(2), ...
      mean(X_stor(3,:)) - config.X_ecef_true(3), ...
      mean(X_stor(4,:)) - c_delta_tau])
disp('Флуктуационная ошибка оценок')
disp([std(X_stor(1,:)), std(X_stor(2,:)), std(X_stor(3,:)), std(X_stor(4,:))])


%% ПУНКТ 1. ПОСТРОЕНИЕ ВСЕХ ЗАВИСИМОСТЕЙ (ОТДЕЛЬНЫЕ ОКНА + СОХРАНЕНИЕ В PNG)

% --- 1А. Влияние СКО шума измерений ---
std_n_vec = [1, 5, 10, 20, 50];
sys_err_all   = zeros(length(std_n_vec), 4);
fluct_err_all = zeros(length(std_n_vec), 4);

X_0 = [config.X_ecef_true + [100; 100; 100]; c_delta_tau + 20];

for idx = 1:length(std_n_vec)
    curr_std = std_n_vec(idx);
    X_stor = zeros(4, NumofMeas);
    for k = 1:NumofMeas
        for q = 1:size(SatPos_ECEF_vis, 2)
            PD_meas(q,k) = norm(config.X_ecef_true - SatPos_ECEF_vis(:,q)) + c_delta_tau + randn * curr_std;
        end
        if k == 1
            [X, ~] = LSM_pd_3D(X_0, PD_meas(:,k), SatPos_ECEF_vis);
        else
            [X, ~] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis);
        end
        X_stor(:,k) = X;
    end
    sys_err_all(idx, :)   = mean(X_stor, 2)' - [config.X_ecef_true' c_delta_tau];
    fluct_err_all(idx, :) = std(X_stor, 0, 2)';
end

disp('СКО измерений (м) | Систематическая ошибка [X, Y, Z, c*dtau] (м)')
disp([std_n_vec' sys_err_all])
disp('СКО измерений (м) | Флуктуационная ошибка [X, Y, Z, c*dtau] (м)')
disp([std_n_vec' fluct_err_all])

f1 = figure('Color', 'w', 'Name', '1-1: Флуктуационные ошибки от СКО измерений');
plot(std_n_vec, fluct_err_all, '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('СКО шума измерений \sigma_n, м')
ylabel('Флуктуационная ошибка, м')
title('Зависимость СКО оценок от уровня шума измерений')
legend('\sigma_X', '\sigma_Y', '\sigma_Z', '\sigma_{c\Delta\tau}', 'Location', 'northwest')
set(gca, 'FontSize', 12)
exportgraphics(f1, 'fig_1_std_fluct.png', 'Resolution', 300)

f2 = figure('Color', 'w', 'Name', '1-2: Систематические ошибки от СКО измерений');
plot(std_n_vec, sys_err_all, '-s', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('СКО шума измерений \sigma_n, м')
ylabel('Систематическая ошибка, м')
title('Зависимость смещения оценок от уровня шума измерений')
legend('\Delta X', '\Delta Y', '\Delta Z', '\Delta(c\Delta\tau)', 'Location', 'best')
set(gca, 'FontSize', 12)
exportgraphics(f2, 'fig_1_std_sys.png', 'Resolution', 300)

% --- 1Б. Влияние начального приближения ---
warning('off', 'MATLAB:nearlySingularMatrix');
std_n = 10;
delta_vec = [100, 1e4, 1e6, 6.37e6, 1.2e7, 2.5e7]; 
sys_err_x0   = nan(length(delta_vec), 4);
fluct_err_x0 = nan(length(delta_vec), 4);
first_err_x0 = nan(length(delta_vec), 1);

for idx = 1:length(delta_vec)
    d = delta_vec(idx);
    if d == 6.37e6
        X_0_curr = [0; 0; 0; 0]; % холодный старт из центра Земли
    else
        X_0_curr = [config.X_ecef_true + [d; d; d]; c_delta_tau + 0.2*d];
    end
    
    X_stor = zeros(4, NumofMeas);
    diverged = false;
    for k = 1:NumofMeas
        for q = 1:size(SatPos_ECEF_vis, 2)
            PD_meas(q,k) = norm(config.X_ecef_true - SatPos_ECEF_vis(:,q)) + c_delta_tau + randn * std_n;
        end
        if k == 1
            [X, ~] = LSM_pd_3D(X_0_curr, PD_meas(:,k), SatPos_ECEF_vis);
            first_err_x0(idx) = norm(X(1:3) - config.X_ecef_true);
            if any(isnan(X)) || first_err_x0(idx) > 1e6
                diverged = true;
                break;
            end
        else
            [X, ~] = LSM_pd_3D(X_stor(:,k-1), PD_meas(:,k), SatPos_ECEF_vis);
        end
        X_stor(:,k) = X;
    end
    
    if ~diverged
        sys_err_x0(idx, :)   = mean(X_stor, 2)' - [config.X_ecef_true' c_delta_tau];
        fluct_err_x0(idx, :) = std(X_stor, 0, 2)';
    end
end
warning('on', 'MATLAB:nearlySingularMatrix');

disp('Нач. смещение (м) | Ошибка 1-го шага 3D (м) | СКО оценок [X, Y, Z, c*dtau] (м)')
disp([delta_vec' first_err_x0 fluct_err_x0])
disp('Нач. смещение (м) | Систематическая ошибка [X, Y, Z, c*dtau] (м)')
disp([delta_vec' sys_err_x0])

f3 = figure('Color', 'w', 'Name', '1-3: Флуктуационные ошибки от начального приближения');
semilogx(delta_vec, fluct_err_x0, '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('Начальное смещение по осям \Delta X_0, м (лог. шкала)')
ylabel('Флуктуационная ошибка, м')
title('Зависимость СКО оценок от начального приближения X_0 (\sigma_n = 10 м)')
legend('\sigma_X', '\sigma_Y', '\sigma_Z', '\sigma_{c\Delta\tau}', 'Location', 'northwest')
set(gca, 'FontSize', 12)
exportgraphics(f3, 'fig_1_x0_fluct.png', 'Resolution', 300)

f4 = figure('Color', 'w', 'Name', '1-4: Систематические ошибки от начального приближения');
semilogx(delta_vec, sys_err_x0, '-s', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('Начальное смещение по осям \Delta X_0, м (лог. шкала)')
ylabel('Систематическая ошибка, м')
title('Зависимость смещения оценок от начального приближения X_0 (\sigma_n = 10 м)')
legend('\Delta X', '\Delta Y', '\Delta Z', '\Delta(c\Delta\tau)', 'Location', 'northwest')
set(gca, 'FontSize', 12)
exportgraphics(f4, 'fig_1_x0_sys.png', 'Resolution', 300)
%% ПУНКТ 2. ВЛИЯНИЕ КОЛИЧЕСТВА СПУТНИКОВ И ГЕОМЕТРИЧЕСКОГО ФАКТОРА (DOP)
% Используем полный массив всех видимых спутников на заданное время
SatPos_all_vis = [];
for k = 1:length(SatsIDs)
    if visible(SatPos_ECEF_full(1:3,k), config) == 1
        SatPos_all_vis = [SatPos_all_vis SatPos_ECEF_full(1:3,k)];
    end
end
fprintf('Всего видимых спутников над углом маски: %d\n', size(SatPos_all_vis, 2));

std_n = 20; % фиксируем СКО измерений, м
X_0 = [config.X_ecef_true + [100; 100; 100]; c_delta_tau + 20];

%% 2А. Зависимость от количества спутников (4, 5, 6, 7)
clear min
num_sats_vec = 4:min(8, size(SatPos_all_vis, 2)); % можно исследовать от 4 до всех 8 спутников
gdop_num  = zeros(length(num_sats_vec), 1);
fluct_num = zeros(length(num_sats_vec), 4);
sys_num   = zeros(length(num_sats_vec), 4);

for idx = 1:length(num_sats_vec)
    N_curr = num_sats_vec(idx);
    Sats_sub = SatPos_all_vis(:, 1:N_curr);
    
    % Теоретический GDOP
    H_sub = zeros(N_curr, 4);
    for j = 1:N_curr
        D = norm(Sats_sub(:,j) - config.X_ecef_true);
        H_sub(j, 1:3) = (config.X_ecef_true' - Sats_sub(:,j)') / D;
        H_sub(j, 4) = 1;
    end
    gdop_num(idx) = sqrt(trace(inv(H_sub' * H_sub)));
    
    % Моделирование 1000 реализаций
    X_stor = zeros(4, NumofMeas);
    PD_sub = zeros(N_curr, NumofMeas);
    for k = 1:NumofMeas
        for q = 1:N_curr
            PD_sub(q,k) = norm(config.X_ecef_true - Sats_sub(:,q)) + c_delta_tau + randn * std_n;
        end
        if k == 1
            [X, ~] = LSM_pd_3D(X_0, PD_sub(:,k), Sats_sub);
        else
            [X, ~] = LSM_pd_3D(X_stor(:,k-1), PD_sub(:,k), Sats_sub);
        end
        X_stor(:,k) = X;
    end
    sys_num(idx, :)   = mean(X_stor, 2)' - [config.X_ecef_true' c_delta_tau];
    fluct_num(idx, :) = std(X_stor, 0, 2)';
end

disp('=== 2А. Влияние количества спутников ===')
disp('N_КА | GDOP | СКО [X, Y, Z, c*dtau] (м)')
disp([num_sats_vec' gdop_num fluct_num])
disp('N_КА | Систематическая ошибка [X, Y, Z, c*dtau] (м)')
disp([num_sats_vec' sys_num])

figure('Color', 'w', 'Name', '2А-1: Зависимость GDOP от числа спутников');
plot(num_sats_vec, gdop_num, '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xticks(num_sats_vec)
xlabel('Количество используемых спутников, N_{КА}')
ylabel('GDOP')
title('Зависимость геометрического фактора GDOP от числа спутников')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '2А-2: Флуктуационные ошибки от числа спутников');
plot(num_sats_vec, fluct_num, '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xticks(num_sats_vec)
xlabel('Количество используемых спутников, N_{КА}')
ylabel('СКО оценок, м')
title('Зависимость флуктуационных ошибок от числа спутников (\sigma_n = 20 м)')
legend('\sigma_X', '\sigma_Y', '\sigma_Z', '\sigma_{c\Delta\tau}', 'Location', 'northeast')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '2А-3: Систематические ошибки от числа спутников');
plot(num_sats_vec, sys_num, '-s', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xticks(num_sats_vec)
xlabel('Количество используемых спутников, N_{КА}')
ylabel('Систематическая ошибка, м')
title('Зависимость систематических ошибок от числа спутников')
legend('\Delta X', '\Delta Y', '\Delta Z', '\Delta(c\Delta\tau)', 'Location', 'northeast')
set(gca, 'FontSize', 12)

%% 2Б. Влияние геометрии при фиксированном числе спутников (N_КА = 4)
sets_cell = {[1 2 3 4], [1 3 5 7], [2 3 4 6], [4 5 6 7]};
sets_labels = {'1,2,3,4', '1,3,5,7', '2,3,4,6', '4,5,6,7'};
gdop_geom  = zeros(length(sets_cell), 1);
fluct_geom = zeros(length(sets_cell), 4);
sys_geom   = zeros(length(sets_cell), 4);

for idx = 1:length(sets_cell)
    ids = sets_cell{idx};
    Sats_sub = SatPos_all_vis(:, ids);
    
    H_sub = zeros(4, 4);
    for j = 1:4
        D = norm(Sats_sub(:,j) - config.X_ecef_true);
        H_sub(j, 1:3) = (config.X_ecef_true' - Sats_sub(:,j)') / D;
        H_sub(j, 4) = 1;
    end
    gdop_geom(idx) = sqrt(trace(inv(H_sub' * H_sub)));
    
    X_stor = zeros(4, NumofMeas);
    PD_sub = zeros(4, NumofMeas);
    for k = 1:NumofMeas
        for q = 1:4
            PD_sub(q,k) = norm(config.X_ecef_true - Sats_sub(:,q)) + c_delta_tau + randn * std_n;
        end
        if k == 1
            [X, ~] = LSM_pd_3D(X_0, PD_sub(:,k), Sats_sub);
        else
            [X, ~] = LSM_pd_3D(X_stor(:,k-1), PD_sub(:,k), Sats_sub);
        end
        X_stor(:,k) = X;
    end
    sys_geom(idx, :)   = mean(X_stor, 2)' - [config.X_ecef_true' c_delta_tau];
    fluct_geom(idx, :) = std(X_stor, 0, 2)';
end

disp('=== 2Б. Влияние геометрии при 4 спутниках ===')
for idx = 1:length(sets_cell)
    fprintf('Набор [%s]: GDOP = %.4f | СКО = [%.2f, %.2f, %.2f, %.2f] м | Смещ. = [%.2f, %.2f, %.2f, %.2f] м\n', ...
        sets_labels{idx}, gdop_geom(idx), fluct_geom(idx,:), sys_geom(idx,:));
end

[gdop_sorted, s_idx] = sort(gdop_geom);

figure('Color', 'w', 'Name', '2Б-1: GDOP для различных комбинаций из 4 спутников');
bar(gdop_geom)
grid on
xticks(1:length(sets_labels))
xticklabels(sets_labels)
xlabel('Индексы спутников в наборе')
ylabel('GDOP')
title('Геометрический фактор GDOP для различных комбинаций из 4 спутников')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '2Б-2: Флуктуационные ошибки от GDOP');
plot(gdop_sorted, fluct_geom(s_idx, :), '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('Геометрический фактор GDOP')
ylabel('СКО оценок, м')
title('Зависимость флуктуационных ошибок от GDOP (N_{КА} = 4, \sigma_n = 20 м)')
legend('\sigma_X', '\sigma_Y', '\sigma_Z', '\sigma_{c\Delta\tau}', 'Location', 'northwest')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '2Б-3: Систематические ошибки от GDOP'); 
plot(gdop_sorted, sys_geom(s_idx, :), '-s', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('Геометрический фактор GDOP')
ylabel('Систематическая ошибка, м')
title('Зависимость систематических ошибок от GDOP (N_{КА} = 4)')
legend('\Delta X', '\Delta Y', '\Delta Z', '\Delta(c\Delta\tau)', 'Location', 'northwest')
set(gca, 'FontSize', 12)

%% ПУНКТ 3. ВЛИЯНИЕ ПОГРЕШНОСТИ КООРДИНАТ СПУТНИКОВ (ЭФЕМЕРИД)
visIDs_3 = [1 2 3 4 5 6 7];
Sats_true_3 = SatPos_all_vis(:, visIDs_3);
std_n = 20;
X_0 = [config.X_ecef_true + [100; 100; 100]; c_delta_tau + 20];

std_eph_vec = [0, 5, 10, 20, 50, 100]; % СКО ошибок координат КА, м
sys_eph   = zeros(length(std_eph_vec), 4);
fluct_eph = zeros(length(std_eph_vec), 4);
rmse_eph  = zeros(length(std_eph_vec), 4);

% Фиксируем единичный вектор ошибки координат спутников, чтобы масштабировать его по std_eph
base_eph_noise = randn(size(Sats_true_3));

for idx = 1:length(std_eph_vec)
    curr_eph_std = std_eph_vec(idx);
    Sats_err = Sats_true_3 + base_eph_noise * curr_eph_std;
    
    X_stor = zeros(4, NumofMeas);
    PD_3 = zeros(length(visIDs_3), NumofMeas);
    for k = 1:NumofMeas
        for q = 1:length(visIDs_3)
            % Псевдодальности формируются по ИСТИННЫМ координатам спутников
            PD_3(q,k) = norm(config.X_ecef_true - Sats_true_3(:,q)) + c_delta_tau + randn * std_n;
        end
        % А в МНК подаются координаты спутников С ПОГРЕШНОСТЬЮ
        if k == 1
            [X, ~] = LSM_pd_3D(X_0, PD_3(:,k), Sats_err);
        else
            [X, ~] = LSM_pd_3D(X_stor(:,k-1), PD_3(:,k), Sats_err);
        end
        X_stor(:,k) = X;
    end
    
    sys_eph(idx, :)   = mean(X_stor, 2)' - [config.X_ecef_true' c_delta_tau];
    fluct_eph(idx, :) = std(X_stor, 0, 2)';
    rmse_eph(idx, :)  = sqrt(fluct_eph(idx, :).^2 + sys_eph(idx, :).^2);
end

disp('=== ПУНКТ 3. Влияние ошибок координат спутников ===')
disp('СКО КА (м) | Систематическая ошибка [X, Y, Z, c*dtau] (м)')
disp([std_eph_vec' sys_eph])
disp('СКО КА (м) | Флуктуационная ошибка [X, Y, Z, c*dtau] (м)')
disp([std_eph_vec' fluct_eph])
disp('СКО КА (м) | Полная ошибка RMSE [X, Y, Z, c*dtau] (м)')
disp([std_eph_vec' rmse_eph])

%% Графики для Задачи 3 (отдельные окна)
figure('Color', 'w', 'Name', '3-1: Систематические ошибки от погрешности эфемерид');
plot(std_eph_vec, sys_eph, '-s', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('СКО погрешности координат спутников \sigma_{КА}, м')
ylabel('Систематическая ошибка, м')
title('Зависимость систематических ошибок от погрешности координат спутников')
legend('\Delta X', '\Delta Y', '\Delta Z', '\Delta(c\Delta\tau)', 'Location', 'best')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '3-2: Флуктуационные ошибки от погрешности эфемерид');
plot(std_eph_vec, fluct_eph, '-o', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('СКО погрешности координат спутников \sigma_{КА}, м')
ylabel('Флуктуационная ошибка (СКО), м')
title('Зависимость флуктуационных ошибок от погрешности координат спутников')
legend('\sigma_X', '\sigma_Y', '\sigma_Z', '\sigma_{c\Delta\tau}', 'Location', 'best')
set(gca, 'FontSize', 12)

figure('Color', 'w', 'Name', '3-3: Полная ошибка RMSE от погрешности эфемерид');
plot(std_eph_vec, rmse_eph, '-^', 'LineWidth', 1.8, 'MarkerSize', 7)
grid on
xlabel('СКО погрешности координат спутников \sigma_{КА}, м')
ylabel('Полная ошибка RMSE, м')
title('Зависимость полной погрешности RMSE от погрешности координат спутников')
legend('RMSE_X', 'RMSE_Y', 'RMSE_Z', 'RMSE_{c\Delta\tau}', 'Location', 'northwest')
set(gca, 'FontSize', 12)