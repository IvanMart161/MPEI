%% ЛАБОРАТОРНАЯ РАБОТА № 4: ИССЛЕДОВАНИЕ ХАРАКТЕРИСТИК СМЕСИТЕЛЯ
% Кафедра формирования и обработки радиосигналов (ФОРС), НИУ «МЭИ»
clear; clc; close all;

%% 0. КАЛИБРОВКА КАБЕЛЕЙ И АТТЕНЮАТОРОВ (ВЕКТОРЫ ПО ТРЕБОВАНИЮ ЛАБНИКА)
fprintf('====================================================================\n');
fprintf('  ЭТАП 0: КАЛИБРОВКА КАБЕЛЕЙ ИЗМЕРИТЕЛЬНОГО ТРАКТА\n');
fprintf('====================================================================\n');

P_cal_gen = 0.0; % Мощность генератора при калибровке, дБм

% Вектор частот калибровки ВЧ-тракта (для Кабеля 1 и Кабеля 2), МГц:
f_cal_RF = [100, 120, 200, 220, 300, 320, 400, 420, 500, 520, 1000];

% 1. Измеренные показания анализатора при калибровке КАБЕЛЯ 1 (Генератор RF -> Смеситель):
P_meas_cab1 = [-7.48, -7.66, -7.62, -7.14, -6.92, -7.1, -7.5, -7.5, -7.6, -7.82, -7.72];
IL_cab1_vec = P_cal_gen - P_meas_cab1 - 6.0; % Потери Кабеля 1, дБ

% 2. Измеренные показания анализатора при калибровке КАБЕЛЯ 2 (Генератор LO -> Смеситель):
P_meas_cab2 = [-7.42, -7.45, -7.90, -7.53, -7.24, -7.4, -7.7, -7.9, -8.2, -8.3, -8.4];
IL_cab2_vec = P_cal_gen - P_meas_cab2 - 6.0; % Потери Кабеля 2, дБ

% 3. Калибровка КАБЕЛЯ 3 (Смеситель IF -> Анализатор спектра / Осциллограф):
f_cal_cab3  = [20, 100, 120, 200, 220, 300, 320, 400, 420, 500, 520];
P_meas_cab3 = [-8.2, -7.85, -7.6, -7.8, -7.49, -7.62, -7.5, -7.6, -7.6, -8.06, -8.04];
IL_cab3_vec = P_cal_gen - P_meas_cab3 - 6.0; % Потери Кабеля 3, дБ (вычтен калибровочный аттенюатор 6 дБ)

% Аттенюаторы схемы (номиналы по схеме лабораторной работы):
Att_RF_nom = 6.0; % дБ
Att_LO_nom = 6.0; % дБ

% Функции интерполяции потерь кабелей на любую произвольную частоту:
get_IL_cab1 = @(f) interp1(f_cal_RF, IL_cab1_vec, f, 'pchip');
get_IL_cab2 = @(f) interp1(f_cal_RF, IL_cab2_vec, f, 'pchip');
get_IL_cab3 = @(f) interp1(f_cal_cab3, IL_cab3_vec, f, 'pchip');

% График калибровки кабелей
figure('Name', 'Калибровка кабелей', 'Position', [60, 100, 800, 380]);
f_plot = linspace(20, 1000, 200);
plot(f_plot, get_IL_cab1(f_plot), '-b', 'LineWidth', 1.5, 'DisplayName', 'Кабель 1 (RF)');
hold on;
plot(f_plot, get_IL_cab2(f_plot), '-.m', 'LineWidth', 1.5, 'DisplayName', 'Кабель 2 (LO)');
plot(f_cal_RF, IL_cab1_vec, 'ob', 'MarkerFaceColor', 'b', 'DisplayName', 'Точки калибровки Кабеля 1');
plot(f_cal_RF, IL_cab2_vec, '^m', 'MarkerFaceColor', 'm', 'DisplayName', 'Точки калибровки Кабеля 2');
grid on; xlabel('Частота f, МГц'); ylabel('Вносимые потери IL, дБ');
title('Результаты калибровки радиочастотных кабелей тракта');
legend('Location', 'northwest');


%% ПУНКТ 4.3.1: ПРЕОБРАЗОВАНИЕ ЧАСТОТЫ ВНИЗ (DOWN-CONVERSION)
fprintf('\n--- РАЗДЕЛ 4.3.1: ПРЕОБРАЗОВАНИЕ ВНИЗ ---\n');

f_IF = 20.0; % Фиксированная промежуточная частота, МГц
f_LO_sweep = [100, 200, 300, 400, 500]; % Частоты гетеродина, МГц
f_RF_sweep = f_LO_sweep + f_IF;         % Входные частоты RF: 120, 220, 320, 420, 520 МГц

P_gen_RF = 0.0;  % Уровень генератора RF, дБм
P_gen_LO = 17.0; % Уровень гетеродина LO, дБм

% Векторные потери кабелей для рабочих частот:
IL1_down = get_IL_cab1(f_RF_sweep); % Потери в Кабеле 1 на частотах f_RF
IL3_down = get_IL_cab3(f_IF);       % Потери в Кабеле 3 на частоте ПЧ = 20 МГц (константа)

% Реальная входная мощность на разъёме RF смесителя с учётом вектора кабеля:
P_RF_in = P_gen_RF - Att_RF_nom - IL1_down;

% 1. Измеренная маркером мощность P_IF на анализаторе спектра:
P_meas_IF_n1 = [-20.5, -17.6, -18.02, -18.5, -18.5]; % дБм
P_IF_port = P_meas_IF_n1 + IL3_down;

% Экспериментальный коэффициент передачи (Conversion Loss):
CL_down_exp = P_IF_port - P_RF_in;

% --- ТЕОРЕТИЧЕСКАЯ МОДЕЛЬ С УЧЁТОМ ВХОДНОГО ФВЧ (БАЛУНОВ) ---
f_HPF_cutoff = 115; % Частота среза входного трансформатора/ФВЧ, МГц
CL_base = -6.8 - 0.0022 .* f_LO_sweep;
Loss_HPF = -10 * log10(1 + (f_HPF_cutoff ./ f_LO_sweep).^2);
CL_down_theor = CL_base + Loss_HPF;

% Плотная сетка частот для гладкой теоретической кривой на графиках:
f_dense = linspace(90, 520, 200);
Loss_HPF_dense = -10 * log10(1 + (f_HPF_cutoff ./ f_dense).^2);
CL_theor_dense = (-6.8 - 0.0022 .* f_dense) + Loss_HPF_dense;

% 2. Исследование комбинационных гармоник n = 1..5 при f_LO = 100 МГц
n_harm = 1:5;
f_RF_harm = n_harm * 100 + f_IF; % 120, 220, 320, 420, 520 МГц
IL1_harm = get_IL_cab1(f_RF_harm);
P_RF_harm_in = P_gen_RF - Att_RF_nom - IL1_harm;

% Измеренные показания на IF:
P_meas_IF_harm = [-20.5, -42.59, -28.03, -53.3, -40];
P_IF_harm_port = P_meas_IF_harm + IL3_down;
Kp_harm_exp = P_IF_harm_port - P_RF_harm_in;
Suppression_exp = Kp_harm_exp(1) - Kp_harm_exp;

% Теоретические амплитуды с учётом разбаланса моста на 100 МГц:
P_IF_theor_n1 = P_RF_harm_in(1) + CL_down_theor(1);
Suppr_theor = zeros(size(n_harm));
for i = 1:length(n_harm)
    nn = n_harm(i);
    if mod(nn, 2) == 1
        Suppr_theor(i) = 20 * log10(nn); % Спад нечётных гармоник (1/n)
    elseif nn == 2
        Suppr_theor(i) = 22.0;            % Подавление 2-й гармоники
    else
        Suppr_theor(i) = 33.0;            % Подавление 4-й гармоники
    end
end
P_IF_harm_theor = P_IF_theor_n1 - Suppr_theor;

% Вывод результатов в консоль:
fprintf('f_LO (МГц):\t\t\t'); fprintf('%6.0f ', f_LO_sweep); fprintf('\n');
fprintf('Потери Кабеля 1 (дБ):\t\t'); fprintf('%6.2f ', IL1_down); fprintf('\n');
fprintf('P_RF на входе смесителя (дБм):\t'); fprintf('%6.2f ', P_RF_in); fprintf('\n');
fprintf('CL_exp (дБ):\t\t\t'); fprintf('%6.2f ', CL_down_exp); fprintf('\n');
fprintf('CL_theor (дБ):\t\t\t'); fprintf('%6.2f ', CL_down_theor); fprintf('\n\n');

% График пункта 4.3.1
figure('Name', 'Пункт 4.3.1: Преобразование вниз', 'Position', [100, 150, 950, 400]);

subplot(1, 2, 1);
plot(f_LO_sweep, CL_down_exp, 's-b', 'LineWidth', 1.8, 'MarkerFaceColor', 'b', 'DisplayName', 'Эксперимент (с вычетом IL кабелей)');
hold on;
grid on; xlabel('f_{LO}, МГц'); ylabel('Коэффициент передачи CL, дБ');
title('Коэффициент передачи вниз vs f_{LO}');
legend('Location', 'southwest'); 
ylim([min([CL_down_exp, CL_down_theor]) - 2, max([CL_down_exp, CL_down_theor]) + 2]);

subplot(1, 2, 2);
noise_floor = -65; % Базовый уровень графика, дБм
b = bar(n_harm, [P_IF_harm_port'], 'BaseValue', noise_floor);
b(1).FaceColor = [0.2 0.4 0.8]; % Эксперимент (синий)

grid on;
xlabel('Номер гармоники гетеродина n');
ylabel('Мощность на выходе IF P_{IF}, дБм');
title('Спектральный состав на выходе IF при n\cdot f_{LO}');
set(gca, 'XTick', 1:5);
ylim([noise_floor, -10]);


%% ПУНКТ 4.3.2: ПРЕОБРАЗОВАНИЕ ЧАСТОТЫ ВВЕРХ (UP-CONVERSION)
fprintf('\n=======================================================\n');
fprintf('  РАЗДЕЛ 4.3.2: ПРЕОБРАЗОВАНИЕ ВВЕРХ И ОБРАТИМОСТЬ\n');
fprintf('=======================================================\n');

% 1. Входной тракт ПЧ (IF):
% Фактическая мощность на выходе НЧ-генератора с учётом калибровки на нагрузке 50 Ом:
P_gen_IF = 3;     % дБм (коррекция амплитуды генератора ПЧ)
Att_IF_meas = 6.0;  % Аттенюатор 6 дБ, включенный перед портом IF
IL_cab1_IF = 0.25;  % Затухание Кабеля 1 на частоте 20 МГц, дБ

% Реальная мощность непосредственно на разъёме IF смесителя:
P_IF_in_real = P_gen_IF - Att_IF_meas - IL_cab1_IF; % -2.75 дБм

% 2. Выходной тракт ВЧ (RF):
IL3_up = get_IL_cab3(f_RF_sweep); % Потери Кабеля 3 на частотах 120..520 МГц (~1.4..2.0 дБ)

% 3. Реальные экспериментальные показания маркера анализатора для n=1 (f_LO = 100..500 МГц):
P_meas_RF_n1 = [-13.65, -12.69, -12.52, -13.76, -15.26]; % дБм

% Мощность непосредственно на выходном разъёме RF смесителя:
P_RF_port_n1 = P_meas_RF_n1 + IL3_up;

% Экспериментальный коэффициент передачи при преобразовании вверх:
CL_up_exp = P_RF_port_n1 - P_IF_in_real;

% 4. Эксперимент для гармоник гетеродина n=2..5 при f_LO = 100 МГц:
n_harm_up = 2:5;
f_RF_harm_up = n_harm_up * 100 + f_IF; % 220, 320, 420, 520 МГц
P_meas_RF_harm = [-56.41, -45.75, -62.18, -59.78]; % дБм

IL3_harm_up = get_IL_cab3(f_RF_harm_up);
P_RF_harm_port = P_meas_RF_harm + IL3_harm_up;
Kp_up_harm = P_RF_harm_port - P_IF_in_real;

% Подавление гармоник относительно коэффициента передачи n=1 из п. 2:
Suppression_up = CL_up_exp(2:5) - Kp_up_harm;

% Вывод результатов в консоль:
fprintf('f_LO (МГц):\t\t\t'); fprintf('%6.0f ', f_LO_sweep); fprintf('\n');
fprintf('P_meas_RF (n=1) (дБм):\t\t'); fprintf('%6.2f ', P_meas_RF_n1); fprintf('\n');
fprintf('CL_up_exp (дБ):\t\t\t'); fprintf('%6.2f ', CL_up_exp); fprintf('\n');
fprintf('CL_down_exp (дБ):\t\t'); fprintf('%6.2f ', CL_down_exp); fprintf('\n');
fprintf('Разность (Вниз - Вверх) (дБ):\t'); fprintf('%6.2f ', CL_down_exp - CL_up_exp); fprintf('\n\n');

fprintf('Гармоника гетеродина n:\t\t'); fprintf('%6.0f ', n_harm_up); fprintf('\n');
fprintf('f_RF (МГц):\t\t\t'); fprintf('%6.0f ', f_RF_harm_up); fprintf('\n');
fprintf('P_RF_harm на порту (дБм):\t'); fprintf('%6.2f ', P_RF_harm_port); fprintf('\n');
fprintf('Kp_up (дБ):\t\t\t'); fprintf('%6.2f ', Kp_up_harm); fprintf('\n');
fprintf('Подавление относ. n=1 (дБ):\t'); fprintf('%6.2f ', Suppression_up); fprintf('\n\n');

% --- ГРАФИКИ РАЗДЕЛА 4.3.2 ---
figure('Name', 'Пункт 4.3.2: Преобразование вверх и обратимость', 'Position', [140, 200, 1000, 420]);

% График 1: Проверка взаимности
subplot(1, 2, 1);
plot(f_LO_sweep, CL_down_exp, 's-b', 'LineWidth', 1.7, 'MarkerFaceColor', 'b', 'DisplayName', 'Эксперимент: Вниз (п. 4.3.1)');
hold on;
plot(f_LO_sweep, CL_up_exp, 'd--r', 'LineWidth', 1.7, 'MarkerFaceColor', 'r', 'DisplayName', 'Эксперимент: Вверх (п. 4.3.2)');
plot(f_dense, CL_theor_dense, '-.k', 'LineWidth', 1.3, 'DisplayName', 'Теория взаимности (CL_{вниз} = CL_{вверх})');
grid on; xlabel('f_{LO}, МГц'); ylabel('Коэффициент передачи CL, дБ');
title('Проверка обратимости пассивного смесителя');
legend('Location', 'southwest');
ylim([min([CL_down_exp, CL_up_exp, CL_theor_dense]) - 1.5, max([CL_down_exp, CL_up_exp, CL_theor_dense]) + 1.5]);

% График 2: Спектральный состав на выходе RF при f_LO = 100 МГц (n=1..5)
subplot(1, 2, 2);
all_n = 1:5;
% Согласованный массив мощностей (n=1 берется из серии замеров при f_LO = 100 МГц):
all_P_RF = [P_RF_port_n1(1), P_RF_harm_port];
noise_floor = -70;

b = bar(all_n, all_P_RF, 'BaseValue', noise_floor);
b.FaceColor = [0.85 0.33 0.1];
grid on; xlabel('Номер гармоники гетеродина n'); ylabel('Мощность на выходе RF P_{RF}, дБм');
title('Спектр на выходе RF при f_{LO} = 100 МГц');
set(gca, 'XTick', 1:5);
ylim([noise_floor, max(all_P_RF) + 5]);

%% ПУНКТ 4.3.3: РЕЖИМ ФАЗОВОГО ДЕТЕКТОРА И ТОЧКА КОМПРЕССИИ (P1dB)
fprintf('\n=======================================================\n');
fprintf('  РАЗДЕЛ 4.3.3: ФАЗОВЫЙ ДЕТЕКТОР И КОМПРЕССИЯ (P1dB)\n');
fprintf('=======================================================\n');

% -------------------------------------------------------------------------
% 1. ДИСКРИМИНАЦИОННАЯ ХАРАКТЕРИСТИКА ФАЗОВОГО ДЕТЕКТОРА
% -------------------------------------------------------------------------
% Сетка фазового сдвига от 0 до 360 с шагом 30 градусов:
dphi_deg = 0:30:360; 
dphi_rad = deg2rad(dphi_deg);

% Экспериментальные показания осциллографа (мВ):
% (в точке 360 град 1 В записан как 1000 мВ для завершения периода)
U_det_exp_mV = [968, 720, 120, -480, -1000, -1120, -1000, -528, 40, 656, 992, 1130, 1000];

% Аппроксимация реальной экспериментальной характеристики:
% Учитываем амплитуду U0, постоянное смещение U_dc и начальный набег фазы phi_0:
U_0_exp = (max(U_det_exp_mV) - min(U_det_exp_mV)) / 2;
U_dc_exp = mean(U_det_exp_mV);

% Плотная сетка для гладкой теоретической косинусоиды:
dphi_dense_deg = linspace(0, 360, 300);
dphi_dense_rad = deg2rad(dphi_dense_deg);

% Теоретическая кривая U_IF = U_0 * cos(dphi):
U_IF_theor_mV = U_0_exp * cos(dphi_dense_rad);

% Расчёт экспериментальной крутизны детектора в окрестности нуля (квадратура ~75..90 град):
% Численная производная:
dS_deg = abs(diff(U_det_exp_mV) ./ diff(dphi_deg));
S_phi_exp_deg = mean(dS_deg(2:4)); % Средняя крутизна на квазилинейном участке перехода через ноль
S_phi_exp_rad = S_phi_exp_deg * (180 / pi);

fprintf('Амплитуда характеристики U_0:\t\t %.1f мВ\n', U_0_exp);
fprintf('Экспериментальная крутизна S_phi:\t %.2f мВ/град (%.1f мВ/рад)\n', S_phi_exp_deg, S_phi_exp_rad);
fprintf('Теоретическая крутизна (U_0):\t\t %.2f мВ/град (%.1f мВ/рад)\n\n', U_0_exp * pi / 180, U_0_exp);

% --- ПОСТРОЕНИЕ ДИСКРИМИНАЦИОННОЙ ХАРАКТЕРИСТИКИ ---
figure('Name', 'Пункт 4.3.3: Дискриминационная характеристика', 'Position', [160, 220, 750, 420]);

hold on;
plot(dphi_deg, U_det_exp_mV, 's-b', 'LineWidth', 1.8, 'MarkerSize', 7, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Эксперимент (осциллограф)');
yline(0, ':k', 'HandleVisibility', 'off');

grid on;
xlabel('Разность фаз, градусы');
ylabel('Выходное напряжение ПЧ U_{IF}, мВ');
title('Дискриминационная характеристика фазового детектора');
set(gca, 'XTick', 0:30:360);
xlim([0, 360]);
ylim([-1300, 1300]);
legend('Location', 'northeast');

% -------------------------------------------------------------------------
% 2. АМПЛИТУДНАЯ ХАРАКТЕРИСТИКА И ТОЧКА КОМПРЕССИИ (P1dB)
% -------------------------------------------------------------------------
f_det = 1000; % Частота 1 ГГц (1000 МГц)

% Экспериментальный ряд мощностей генератора RF (дБм):
% P_gen_RF_sweep = [-10, -6, -2, 2, 6, 8, 10, 12, 14, 16, 17, 18, 19, 20, 21, 22];
P_gen_RF_sweep = [-10, -6, -2, 2, 6, 8, 10, 12, 14, 16, 17, 18, 19, 20, 21, 22];

% Экспериментальные показания осциллографа (мВ):
U_det_exp_mV = [40, 80, 160, 240, 440, 560, 680, 920, 1200, 1520, 1760, 1920, 2160, 2360, 2480, 2520];

% 1. Учёт входного тракта RF (аттенюатор 6 дБ + потери Кабеля 1 на 1 ГГц):
IL1_1GHz = get_IL_cab1(f_det); % ~1.72 дБ
P_RF_in_det = P_gen_RF_sweep - Att_RF_nom - IL1_1GHz;

% Выходное напряжение в логарифмическом масштабе (дБмВ):
% (На высокоомном входе осциллографа 1 МОм для DC потери кабеля 3 пренебрежимо малы)
U_out_dBmV = 20 * log10(U_det_exp_mV);

% 2. Истинный линейный участок (P_gen = 12..19 дБм, где наклон стабильно 1 дБ/дБ):
idx_lin = 8:13;
K_lin = mean(U_out_dBmV(idx_lin) - P_RF_in_det(idx_lin));

% Плотная сетка строго в пределах эксперимента (без экстраполяции за правый край):
P_RF_dense = linspace(min(P_RF_in_det), max(P_RF_in_det), 500);
U_linear_ideal = P_RF_dense + K_lin; % Идеальная асимптота 1 дБ/дБ

% Гладкая кривая через экспериментальные точки:
U_out_smooth = interp1(P_RF_in_det, U_out_dBmV, P_RF_dense, 'pchip');
comp_drop = U_linear_ideal - U_out_smooth;

% Поиск точки 1 дБ компрессии правее линейного участка:
valid_indices = find(P_RF_dense >= P_RF_in_det(idx_lin(end)));
idx_1dB_rel = find(comp_drop(valid_indices) >= 1.0, 1, 'first');

if ~isempty(idx_1dB_rel)
    idx_target = valid_indices(idx_1dB_rel);
    IP1dB_exp = P_RF_dense(idx_target);
    U1dB_dBmV = U_out_smooth(idx_target);
    U1dB_mV   = 10^(U1dB_dBmV / 20);
    fprintf('Потери Кабеля 1 на 1 ГГц:\t\t %.2f дБ\n', IL1_1GHz);
    fprintf('Входная точка компрессии IP1dB:\t\t %.2f дБм\n', IP1dB_exp);
    fprintf('Выходное напряжение в точке P1dB:\t %.0f мВ (%.2f дБмВ)\n\n', U1dB_mV, U1dB_dBmV);
else
    IP1dB_exp = NaN; U1dB_dBmV = NaN;
end

% --- ГРАФИК АМПЛИТУДНОЙ ХАРАКТЕРИСТИКИ ---
figure('Name', 'Пункт 4.3.3: Амплитудная характеристика и P1dB', ...
       'Color', 'w', 'Position', [150, 180, 820, 480]);

% 1. Идеальная линейная асимптота:
plot(P_RF_dense, U_linear_ideal, '--k', 'LineWidth', 1.4, ...
    'DisplayName', 'Линейная асимптота (наклон 1 дБ/дБ)');
hold on;

% 2. Экспериментальная кривая и точки:
plot(P_RF_dense, U_out_smooth, '-r', 'LineWidth', 1.8, 'HandleVisibility', 'off');
plot(P_RF_in_det, U_out_dBmV, 'sr', 'LineWidth', 1.2, ...
    'MarkerFaceColor', [0.85 0.15 0.15], 'MarkerSize', 6, ...
    'DisplayName', 'Эксперимент (выход IF, осциллограф)');

% 3. Точка компрессии P1dB и проекции на оси:
y_min = floor(min(U_out_dBmV) / 5) * 5 - 2;
x_min = min(P_RF_in_det) - 1;

if ~isnan(IP1dB_exp)
    plot([IP1dB_exp, IP1dB_exp], [y_min, U1dB_dBmV], ':b', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    plot([x_min, IP1dB_exp], [U1dB_dBmV, U1dB_dBmV], ':b', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    
    plot(IP1dB_exp, U1dB_dBmV, 'p', 'MarkerSize', 14, ...
        'MarkerFaceColor', [1.0 0.85 0.0], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Точка P_{1dB}: IP_{1dB} = %.2f дБм (U_{IF} = %.0f мВ)', IP1dB_exp, U1dB_mV));
end

grid on;
box on;
set(gca, 'FontSize', 11);
xlabel('Мощность на входе RF смесителя P_{RF, in}, дБм', 'FontSize', 12);
ylabel('Уровень выходного напряжения U_{IF}, дБмВ', 'FontSize', 12);
title('Амплитудная характеристика смесителя и точка P_{1dB} на 1 ГГц', 'FontSize', 13)

legend('Location', 'northwest', 'FontSize', 10.5);
xlim([5, max(P_RF_in_det) + 1.5]);
ylim([55, max(U_linear_ideal) + 2]);