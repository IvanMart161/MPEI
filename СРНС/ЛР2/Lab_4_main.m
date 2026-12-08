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

lat_true = 55.754299;
lon_true = 37.706739;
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

%% ---- Карта мира: материки и страны ----
land = readgeotable("landareas.shp");          % материки (встроенный файл)

% Границы стран: встроенного файла стран в тулбоксе нет, берём Natural Earth
if ~isfile("ne_110m_admin_0_countries.shp")
    url = "https://naciscdn.org/naturalearth/110m/cultural/ne_110m_admin_0_countries.zip";
    websave("ne_countries.zip", url);
    unzip("ne_countries.zip");                  % распакует файлы в текущую папку
end
countries = readgeotable("ne_110m_admin_0_countries.shp");

figure
newmap                                   % Equal Earth по умолчанию (вместо newmap(goodnear))
geoplot(land, FaceColor=[0.7 0.9 0.5], EdgeColor="none")
hold on
geoplot(countries, FaceColor="none", EdgeColor=[0.4 0.4 0.4], LineWidth=0.5)
geolimits([-85 85], [-180 180])

% Пользователь (Москва)
geoplot(lat_true, lon_true, "rp", MarkerSize=14, MarkerFaceColor="r");

% Спутники: ECEF (метры) -> геодезические координаты
for k = 1:size(SatPos_ECEF_vis, 2)
    xyz_km = SatPos_ECEF_vis(:,k) / 1e3;        % эллипсоид у вас в километрах
    [latS, lonS] = ecef2geodetic(xyz_km(1), xyz_km(2), xyz_km(3), wgs84);
    geoplot(latS, lonS, "bo", MarkerSize=7, MarkerFaceColor="b")
end
title("Видимые спутники GPS над горизонтом")


disp("Геометрический фактор")
disp(DOP_true)
disp("Флуктуационная ошибка оценок")
disp([std(X_stor(1,:)) std(X_stor(2,:)) std(X_stor(3,:)) std(X_stor(4,:))])
disp("Систематическая ошибка оценок")
disp([mean(X_stor(1,:)) - config.X_ecef_true(1) mean(X_stor(2,:)) - config.X_ecef_true(2) mean(X_stor(3,:)) - config.X_ecef_true(3) mean(X_stor(4,:)) - c_delta_tau])
