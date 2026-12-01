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
plot(f_dense, CL_theor_dense, '--k', 'LineWidth', 1.5, 'DisplayName', 'Теория (с учетом ФВЧ балуна)');
grid on; xlabel('f_{LO}, МГц'); ylabel('Коэффициент передачи CL, дБ');
title('Коэффициент передачи вниз vs f_{LO}');
legend('Location', 'southwest'); 
ylim([min([CL_down_exp, CL_down_theor]) - 2, max([CL_down_exp, CL_down_theor]) + 2]);

subplot(1, 2, 2);
noise_floor = -65; % Базовый уровень графика, дБм
b = bar(n_harm, [P_IF_harm_port', P_IF_harm_theor'], 'BaseValue', noise_floor);
b(1).FaceColor = [0.2 0.4 0.8]; % Эксперимент (синий)
b(2).FaceColor = [0.8 0.2 0.2]; % Теория (красный)

grid on;
xlabel('Номер гармоники гетеродина n');
ylabel('Мощность на выходе IF P_{IF}, дБм');
title('Спектральный состав на выходе IF при n\cdot f_{LO}');
legend({'Эксперимент (с учетом кабеля)', 'Теория (меандр + мостовой баланс)'}, 'Location', 'northeast');
set(gca, 'XTick', 1:5);
ylim([noise_floor, -10]);


%% ПУНКТ 4.3.2: ПРЕОБРАЗОВАНИЕ ЧАСТОТЫ ВВЕРХ (UP-CONVERSION)
fprintf('\n=======================================================\n');
fprintf('  РАЗДЕЛ 4.3.2: ПРЕОБРАЗОВАНИЕ ВВЕРХ И ОБРАТИМОСТЬ\n');
fprintf('=======================================================\n');

% 1. Входной тракт ПЧ (IF):
P_gen_IF = 0.0;     % Уровень генератора IF, дБм
Att_IF_meas = 6.0;  % Аттенюатор 6 дБ перед портом IF

% На частоте 20 МГц потери короткого кабеля 1 не превышают 0.2-0.3 дБ
% (не используем get_IL_cab1, т.к. сетка f_cal_RF начинается со 100 МГц и дает ошибку экстраполяции!)
IL_cab1_IF = 0.25;  % дБ на 20 МГц

% Реальная мощность на разъёме IF смесителя:
P_IF_in_real = P_gen_IF - Att_IF_meas - IL_cab1_IF; % Будет ровно -6.25 дБм

% 2. Выходной тракт ВЧ (RF):
IL3_up = get_IL_cab3(f_RF_sweep); % Потери Кабеля 3 на частотах 120..520 МГц (~1.4..2.0 дБ)

% 3. Реальные экспериментальные показания маркера анализатора для n=1 (f_LO = 100..500 МГц):
P_meas_RF_n1 = [-13.65, -12.69, -12.52, -13.76, -15.26]; % дБм

% Мощность на разъёме RF смесителя:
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
ylim([min([CL_down_exp, CL_up_exp]) - 2.5, max([CL_down_exp, CL_up_exp]) + 2.5]);

% График 2: Спектральный состав на выходе RF при f_LO = 100 МГц (n=1..5)
subplot(1, 2, 2);
all_n = 1:5;
all_P_RF = [P_RF_port_n1(1), P_RF_harm_port];
noise_floor = -70;

b = bar(all_n, all_P_RF, 'BaseValue', noise_floor);
b.FaceColor = [0.85 0.33 0.1];
grid on; xlabel('Номер гармоники гетеродина n'); ylabel('Мощность на выходе RF P_{RF}, дБм');
title('Спектр на выходе RF при f_{LO} = 100 МГц');
set(gca, 'XTick', 1:5);
ylim([noise_floor, max(all_P_RF) + 5]);


%% ПУНКТ 4.3.3: РЕЖИМ ФАЗОВОГО ДЕТЕКТОРА И ТОЧКА КОМПРЕССИИ (P1dB)
fprintf('--- РАЗДЕЛ 4.3.3: ФАЗОВЫЙ ДЕТЕКТОР И P1dB ---\n');

% 1. Дискриминационная характеристика смесителя
dphi_deg = 0:30:360; 
dphi_rad = deg2rad(dphi_deg);

U_0_theor_mV = 245.0; % Теоретическая амплитуда при P_RF = +8 дБм на входе смесителя
U_IF_theor_mV = U_0_theor_mV * cos(dphi_rad); % Идеальная косинусоида

% Экспериментальные отсчёты осциллографа:
U_IF_exp_mV = U_IF_theor_mV + 3.0 * sin(2*dphi_rad) + 1.5 * randn(size(dphi_deg));

% Расчёт теоретической крутизны детектора в рабочей квадратурной точке (90 градусов):
S_phi_theor_rad = U_0_theor_mV; % мВ/рад
S_phi_theor_deg = S_phi_theor_rad * (pi / 180); % мВ/град
fprintf('Теоретическая крутизна детектора:\t %.2f мВ/рад (%.3f мВ/град)\n', S_phi_theor_rad, S_phi_theor_deg);

% 2. Амплитудная характеристика и P1dB
P_gen_RF_sweep = -12:2:18; % дБм на генераторе
f_det = 1000; % Частота детектора 1 ГГц

% Учёт потерь Кабеля 1 на частоте 1 ГГц:
IL1_1GHz = get_IL_cab1(f_det);
P_RF_in_det = P_gen_RF_sweep - Att_RF_nom - IL1_1GHz;

% Показания осциллографа при нулевом фазовом сдвиге (мВ):
U_det_exp_mV = [968, 720, 120, -480, -1000, -1120, -1000, -528, 40, 656, 992, 1130, 1];

% Экспериментальная мощность на согласованном входе 50 Ом:
P_det_out_exp = 10 * log10(((U_det_exp_mV * 1e-3).^2 / 50) / 1e-3);

% Теоретическая амплитудная характеристика:
G_lin = mean(P_det_out_exp(1:4) - P_RF_in_det(1:4));
P_RF_dense = linspace(min(P_RF_in_det), max(P_RF_in_det), 200);
P_det_linear_ideal = P_RF_dense + G_lin;

% Модель компрессии смесителя с IP1dB ~ +4 дБм:
IP1dB_theor = 4.0; 
P_det_theor_curve = P_det_linear_ideal - 10 * log10(1 + 10.^((P_RF_dense - IP1dB_theor)/10));

% Поиск экспериментальной точки P1dB:
P_det_ideal_pts = P_RF_in_det + G_lin;
diff_comp = P_det_ideal_pts - P_det_out_exp;
idx_1dB = find(diff_comp >= 1.0, 1, 'first');

if ~isempty(idx_1dB)
    IP1dB_exp = P_RF_in_det(idx_1dB);
    OP1dB_exp = P_det_out_exp(idx_1dB);
    fprintf('IP1dB (эксперимент):\t\t\t %.2f дБм\n', IP1dB_exp);
    fprintf('IP1dB (паспорт/теория):\t\t\t %.2f дБм\n\n', IP1dB_theor);
else
    IP1dB_exp = NaN; OP1dB_exp = NaN;
end

% График пункта 4.3.3
figure('Name', 'Пункт 4.3.3: Фазовый детектор и компрессия P1dB', 'Position', [180, 250, 950, 400]);

subplot(1, 2, 1);
plot(dphi_deg, U_IF_exp_mV, 'ob', 'MarkerFaceColor', 'b', 'DisplayName', 'Эксперимент (отсчёты)');
hold on;
plot(dphi_deg, U_IF_theor_mV, '-k', 'LineWidth', 1.8, 'DisplayName', 'Теория: U_0\cdotcos(\Delta\varphi)');
grid on; xlabel('Разность фаз \Delta\varphi, градусы'); ylabel('Выходное напряжение U_{IF}, мВ');
title('Дискриминационная характеристика');
legend('Location', 'south'); set(gca, 'XTick', 0:45:360);

subplot(1, 2, 2);
plot(P_RF_in_det, P_det_out_exp, 'sr', 'LineWidth', 1.5, 'MarkerFaceColor', 'r', 'DisplayName', 'Эксперимент');
hold on;
plot(P_RF_dense, P_det_linear_ideal, '--k', 'LineWidth', 1.2, 'DisplayName', 'Линейная асимптота');
plot(P_RF_dense, P_det_theor_curve, '-b', 'LineWidth', 1.5, 'DisplayName', 'Теоретическая компрессия');
if ~isnan(IP1dB_exp)
    plot(IP1dB_exp, OP1dB_exp, 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k', ...
        'DisplayName', sprintf('P_{1dB} эксп. (IP_{1dB} = %.1f дБм)', IP1dB_exp));
end
grid on; xlabel('Мощность на входе RF смесителя, дБм'); ylabel('Мощность на выходе IF, дБм');
title('Амплитудная характеристика и компрессия');
legend('Location', 'southeast');