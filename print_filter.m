clc; clear; close all;

%% ===================== 参数设置 =====================
alpha   = 0.35;   % RRC滚降系数
BT      = 0.30;   % Gaussian BT
sps     = 32;     % 每符号采样点数
span_rc = 16;      % RRC滤波器长度，单位：symbol
span_g  = 4;      % Gaussian滤波器长度，单位：symbol

Nfft = 65536;     % 频域分辨率，越大曲线越平滑

%% ===================== 生成滤波器 =====================
% 根升余弦滤波器
h_rrc = rcosdesign(alpha, span_rc, sps, 'sqrt');

% 高斯滤波器
h_g = gaussdesign(BT, span_g, sps);

%% ===================== 构造时域横坐标 =====================
% 横坐标单位：t / T_b
n_rrc = 0:length(h_rrc)-1;
t_rrc = (n_rrc - (length(h_rrc)-1)/2) / sps;

n_g = 0:length(h_g)-1;
t_g = (n_g - (length(h_g)-1)/2) / sps;

% 为了只比较“形状”，时域幅度归一化到峰值=1
h_rrc_norm = h_rrc / max(abs(h_rrc));
h_g_norm   = h_g   / max(abs(h_g));

%% ===================== 计算频域响应 =====================
H_rrc = fftshift(fft(h_rrc, Nfft));
H_g   = fftshift(fft(h_g,   Nfft));

f = (-Nfft/2 : Nfft/2-1) / Nfft * sps;   % 横轴：f / R_b

% 频响按峰值归一化到 0 dB
H_rrc_db = 20*log10(abs(H_rrc)/max(abs(H_rrc)) + eps);
H_g_db   = 20*log10(abs(H_g)/max(abs(H_g))     + eps);

%% ===================== 画图 =====================
figure('Color','w','Position',[100 80 1000 800]);

%% --------- (1) 时域冲激响应 ----------
subplot(2,1,1);
xlim([-5 5]);

h1 = plot(t_rrc, h_rrc_norm, 'b', 'LineWidth', 2); 
hold on;
h2 = plot(t_g,   h_g_norm,   'r', 'LineWidth', 2);

grid on;
xlabel('t / T_b');
ylabel('归一化冲激响应幅度');
add_caption_below(gca, 'RRC 与 Gaussian 滤波器时域冲激响应对比');
% 只给主曲线加图例，避免出现 data1-4
legend([h1, h2], ...
       {'RRC (\alpha = 0.35)', 'Gaussian (BT = 0.3)'}, ...
       'Location', 'Best');

% 画 t=0 参考线（不进入图例）
yl = ylim;
h_ref1 = line([0 0], yl, 'Color', [0.3 0.3 0.3], ...
              'LineStyle', '--', 'LineWidth', 1);
set(get(get(h_ref1,'Annotation'),'LegendInformation'), ...
    'IconDisplayStyle', 'off');

text(0.05, yl(2)*0.92, 't=0', 'Color', [0.3 0.3 0.3]);

%% --------- (2) 频域幅频响应 ----------
subplot(2,1,2);

h3 = plot(f, H_rrc_db, 'b', 'LineWidth', 2);
hold on;
h4 = plot(f, H_g_db,   'r', 'LineWidth', 2);

grid on;
xlabel('f / R_b');
ylabel('归一化幅频响应 / dB');
add_caption_below(gca, 'RRC 与 Gaussian 滤波器频域响应对比');

% 只给主曲线加图例
legend([h3, h4], ...
       {'RRC (\alpha = 0.35)', 'Gaussian (BT = 0.3)'}, ...
       'Location', 'Best');

xlim([-2 2]);
ylim([-80 5]);

% RRC理论关键频率点
f1 = (1 - alpha)/2;   % 内边界
f2 = (1 + alpha)/2;   % 外边界

yl = ylim;

% 画 RRC 内边界 ±(1-alpha)/2（不进入图例）
h_ref2 = line([ f1  f1], yl, 'Color', [0 0 0], 'LineStyle', '--', 'LineWidth', 1);
h_ref3 = line([-f1 -f1], yl, 'Color', [0 0 0], 'LineStyle', '--', 'LineWidth', 1);

% 画 RRC 外边界 ±(1+alpha)/2（不进入图例）
h_ref4 = line([ f2  f2], yl, 'Color', [0 0 0], 'LineStyle', ':', 'LineWidth', 1.2);
h_ref5 = line([-f2 -f2], yl, 'Color', [0 0 0], 'LineStyle', ':', 'LineWidth', 1.2);

set(get(get(h_ref2,'Annotation'),'LegendInformation'), 'IconDisplayStyle', 'off');
set(get(get(h_ref3,'Annotation'),'LegendInformation'), 'IconDisplayStyle', 'off');
set(get(get(h_ref4,'Annotation'),'LegendInformation'), 'IconDisplayStyle', 'off');
set(get(get(h_ref5,'Annotation'),'LegendInformation'), 'IconDisplayStyle', 'off');

% 加 -20 dB 参考线
h_ref20 = line([-1.5 1.5], [-20 -20], 'Color', [0.5 0.5 0.5], 'LineStyle', '--', 'LineWidth', 1);
set(get(get(h_ref20,'Annotation'),'LegendInformation'),  'IconDisplayStyle', 'off');
text(-1.45, -17, '-20 dB', 'Color', [0.5 0.5 0.5], 'FontSize', 9);

text( f1+0.02, -8,  '(1-\alpha)/2', 'Color', 'k');
text( f2+0.02, -18, '(1+\alpha)/2', 'Color', 'k');

%% ===================== 打印关键参数 =====================
fprintf('RRC filter length = %d taps\n', length(h_rrc));
fprintf('Gaussian filter length = %d taps\n', length(h_g));
fprintf('RRC inner edge  = (1-alpha)/2 = %.4f\n', f1);
fprintf('RRC outer edge  = (1+alpha)/2 = %.4f\n', f2);
% 计算并打印 -20 dB 带宽（双边）
[~, idx_rrc_20dB_pos] = min(abs(H_rrc_db(f >= 0) + 20));
f_pos = f(f >= 0);
BW20_rrc = 2 * f_pos(idx_rrc_20dB_pos);
[~, idx_g_20dB_pos] = min(abs(H_g_db(f >= 0) + 20));
BW20_g = 2 * f_pos(idx_g_20dB_pos);
fprintf('RRC -20 dB bandwidth (two-sided) = %.3f R_b\n', BW20_rrc);
fprintf('Gaussian -20 dB bandwidth (two-sided) = %.3f R_b\n', BW20_g);

