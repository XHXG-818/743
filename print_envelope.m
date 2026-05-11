%% =====================================================================
%% 三种调制方案的恒包络特性验证
%% =====================================================================
%% 本脚本生成以下图表：
%%   图1：三种调制的连续时域包络 |s(t)| + 采样时刻标记
%%   图2：IQ复平面轨迹（星座轨迹图）
%%   图3：包络的统计分布（直方图）
%%   图4：PAPR（峰均功率比）量化对比
%%
%% 核心目的：
%%   不仅要证明"GMSK是恒包络、BPSK不是"，
%%   更要精确回应老师的问题——
%%   "BPSK在采样时刻的幅度是否恒定？如果是，这算不算恒包络？"
%% =====================================================================

clear all; close all; clc;

%% ======================== 参数设置 ========================
Rb   = 1e6;
Tb   = 1/Rb;
sps  = 32;           % 用32保证连续波形足够平滑
Fs   = Rb * sps;
Ts   = 1/Fs;

BT     = 0.3;
span_g = 4;
alpha  = 0.35;
span_rc = 24;        % 用收敛后的span

nBits = 200;         % 包络分析不需要太多比特，200个足够看清模式
rng(42);
bits = randi([0 1], 1, nBits);
nrz  = 1 - 2*bits;

%% ======================== 信号生成 ========================

% --- RC-BPSK (RRC脉冲成型，插零上采样) ---
rrc_filt = rcosdesign(alpha, span_rc, sps, 'sqrt');
tx_up_rc = upsample(nrz, sps);
s_rc = conv(tx_up_rc, rrc_filt, 'same');
% 功率归一化：使平均功率 = 1
s_rc = s_rc / rms(s_rc);

% --- Gaussian-BPSK (高斯脉冲成型，插零上采样) ---
gfilt = gaussdesign(BT, span_g, sps);
gfilt = gfilt / max(gfilt);          % 峰值归一化
tx_up_g = upsample(nrz, sps);
s_gbpsk = conv(tx_up_g, gfilt, 'same');
s_gbpsk = s_gbpsk / rms(s_gbpsk);

% --- GMSK (频率域高斯成型，零阶保持上采样) ---
nrz_up = kron(nrz, ones(1, sps));
gfilt_gmsk = gaussdesign(BT, span_g, sps);
K_gmsk = (pi/2) / sum(gfilt_gmsk);
gfilt_gmsk = K_gmsk * gfilt_gmsk;
freq_shaped = conv(nrz_up, gfilt_gmsk, 'same');
phase = cumsum(freq_shaped) / sps;
s_gmsk = exp(1j * phase);
s_gmsk = s_gmsk / rms(abs(s_gmsk));

%% ======================== 图1：时域包络 + 采样时刻标记 ========================
%% 这是回应老师问题的核心图
%% 蓝色连续线 = 连续时域包络 |s(t)|（PA看到的真实波形）
%% 红色圆点   = 最佳采样时刻的包络值（接收端ADC采到的值）

figure('Name', '图1：时域包络与采样时刻', 'Position', [50 50 1200 700]);

% 显示的符号范围（取中间一段，避免边界效应）
sym_start = 50;
sym_end   = 80;
sample_start = (sym_start-1)*sps + 1;
sample_end   = sym_end*sps;
nShow = sample_end - sample_start + 1;
t_axis = (0:nShow-1) / sps;  % 归一化时间 t/Tb

% 采样时刻的索引（每隔sps个点采一次）
samp_indices = 1:sps:nShow;
t_samp = (samp_indices - 1) / sps;

signals = {s_rc, s_gbpsk, s_gmsk};
titles  = {'RC-BPSK (RRC, \alpha=0.35)', ...
           'Gaussian-BPSK (BT=0.3)', ...
           'GMSK (BT=0.3)'};

for k = 1:3
    subplot(3, 1, k);
    
    sig_segment = signals{k}(sample_start:sample_end);
    env = abs(sig_segment);  % 包络 = 复信号模长
    
    % 连续包络（PA看到的波形）
    plot(t_axis, env, 'b-', 'LineWidth', 1.2); hold on;
    
    % 采样时刻的包络值（接收端ADC采到的值）
    env_at_samples = env(samp_indices);
    plot(t_samp, env_at_samples, 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
    
    % 参考线：理想恒包络 = 1
    xl = xlim;h_ref = line(xl, [1 1], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 0.5);set(get(get(h_ref,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
    
    xlabel('t / T_b （归一化时间）');
    ylabel('|s(t)| （包络幅度）');
    title(titles{k});
    ylim([0 2.0]);
    grid on;
    
    % 计算并标注采样时刻的包络统计
    env_mean = mean(env_at_samples);
    env_std  = std(env_at_samples);
    env_min  = min(env_at_samples);
    env_max  = max(env_at_samples);
    
    % 在图上标注
    text(t_axis(end)*0.6, 1.8, ...
        sprintf('采样时刻: mean=%.3f, std=%.4f, min=%.3f, max=%.3f', ...
        env_mean, env_std, env_min, env_max), ...
        'FontSize', 9, 'Color', 'r', 'BackgroundColor', 'w');
    
    % 连续波形的统计
    env_cont_min = min(env);
    env_cont_max = max(env);
    PAPR = 10*log10(max(env.^2) / mean(env.^2));
    
    text(t_axis(end)*0.6, 1.55, ...
        sprintf('连续波形: min=%.3f, max=%.3f, PAPR=%.2f dB', ...
        env_cont_min, env_cont_max, PAPR), ...
        'FontSize', 9, 'Color', 'b', 'BackgroundColor', 'w');
end

%% ======================== 图2：IQ复平面轨迹 ========================
%% 信号在复平面上的运动轨迹，直观展示"是否在单位圆上运动"
%%
%% 物理含义：
%%   恒包络信号 → 轨迹始终在单位圆上（距原点距离恒定）
%%   非恒包络   → 轨迹穿越复平面内部，经过原点附近（包络过零）

figure('Name', '图2：IQ复平面轨迹', 'Position', [50 50 1200 400]);

% 选取一小段信号（约20个符号）用于画轨迹
traj_start = (sym_start-1)*sps + 1;
traj_end   = (sym_start + 20)*sps;

for k = 1:3
    subplot(1, 3, k);
    
    sig_seg = signals{k}(traj_start:traj_end);
    
    % 对于RC-BPSK和Gaussian-BPSK（实信号），构造解析信号
    if isreal(sig_seg)
        % 实信号：I路 = sig, Q路 = 0
        % BPSK在基带是纯实信号，IQ轨迹在实轴上来回
        I = real(sig_seg);
        Q = zeros(size(sig_seg));
    else
        I = real(sig_seg);
        Q = imag(sig_seg);
    end
    
    % 画单位圆参考
    theta = linspace(0, 2*pi, 200);
    plot(cos(theta), sin(theta), 'k--', 'LineWidth', 0.5); hold on;
    
    % 画轨迹
    plot(I, Q, 'b-', 'LineWidth', 0.8, 'Color', [0.2 0.4 0.8 0.5]);
    
    % 标记采样时刻的星座点
    samp_idx_traj = 1:sps:length(sig_seg);
    plot(I(samp_idx_traj), Q(samp_idx_traj), 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r');
    
    % 标记原点
    plot(0, 0, 'k+', 'MarkerSize', 10, 'LineWidth', 1.5);
    
    axis equal;
    lim = 1.8;
    xlim([-lim lim]); ylim([-lim lim]);
    xlabel('I (同相分量)');
    ylabel('Q (正交分量)');
    title(titles{k});
    grid on;
end

%% ======================== 图3：包络的统计分布 ========================
%% 直方图对比：连续包络值 vs 采样时刻包络值
%%
%% 如果是恒包络 → 直方图是一条窄竖线（所有值=1）
%% 如果不是恒包络 → 直方图是一个展开的分布

figure('Name', '图3：包络统计分布', 'Position', [50 50 1200 400]);

% 使用全部信号（不仅仅是显示的那段）
for k = 1:3
    subplot(1, 3, k);
    
    env_full = abs(signals{k});
    
    % 所有采样点的包络（连续波形）
    histogram(env_full, 100, 'Normalization', 'pdf', ...
        'FaceColor', [0.5 0.7 1], 'EdgeColor', 'none', ...
        'DisplayName', '连续波形 |s(t)|');
    hold on;
    
    % 仅采样时刻的包络
    samp_all = 1:sps:length(env_full);
    env_sampled = env_full(samp_all);
    histogram(env_sampled, 50, 'Normalization', 'pdf', ...
        'FaceColor', [1 0.3 0.3], 'EdgeColor', 'none', ...
        'FaceAlpha', 0.6, ...
        'DisplayName', '采样时刻 |s(nT)|');
    
    xlabel('|s(t)| （包络幅度）');
    ylabel('概率密度');
    title(titles{k});
    legend('Location', 'northwest');
    xlim([0 2.5]);
    
    % 标注关键统计量
    text(1.5, max(ylim)*0.8, ...
        sprintf('连续: std=%.3f\n采样: std=%.4f', ...
        std(env_full), std(env_sampled)), ...
        'FontSize', 9, 'BackgroundColor', 'w');
end

%% ======================== 图4：PAPR量化对比 ========================
%% PAPR = Peak-to-Average Power Ratio = 10·log10(max(|s|?) / mean(|s|?))
%%
%% 物理意义：
%%   PAPR越高 → PA需要更大的"回退"空间 → 效率越低
%%   恒包络信号：PAPR = 0 dB（峰值功率 = 平均功率）
%%   非恒包络信号：PAPR > 0 dB

figure('Name', '图4：PAPR对比', 'Position', [50 50 600 400]);

papr_values = zeros(1, 3);
labels_bar = {'RC-BPSK', 'G-BPSK', 'GMSK'};

for k = 1:3
    env_full = abs(signals{k});
    power = env_full.^2;
    papr_values(k) = 10*log10(max(power) / mean(power));
end

bar_colors = [0.2 0.4 0.8; 0.2 0.7 0.4; 0.8 0.2 0.2];
b = bar(papr_values);
b.FaceColor = 'flat';
b.CData = bar_colors;

set(gca, 'XTickLabel', labels_bar);
ylabel('PAPR [dB]');
title('峰均功率比对比');
grid on;

% 标注数值
for k = 1:3
    text(k, papr_values(k) + 0.15, sprintf('%.2f dB', papr_values(k)), ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end

% 标注参考线
xl = xlim;
h_ref1 = line(xl, [0 0], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
set(get(get(h_ref1,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
text(xl(2)-0.15*(xl(2)-xl(1)), 0.12, '理想恒包络 (0 dB)', ...
    'Color', 'r', 'FontSize', 9, 'BackgroundColor', 'w');

h_ref2 = line(xl, [3 3], 'Color', 'k', 'LineStyle', ':', 'LineWidth', 0.5);
set(get(get(h_ref2,'Annotation'),'LegendInformation'),'IconDisplayStyle','off');
text(xl(2)-0.15*(xl(2)-xl(1)), 3.12, '3dB (功率翻倍)', ...
    'Color', 'k', 'FontSize', 9, 'BackgroundColor', 'w');

%% ======================== 输出汇总 ========================
fprintf('================================================================\n');
fprintf('  恒包络特性量化对比\n');
fprintf('================================================================\n\n');

for k = 1:3
    env_full = abs(signals{k});
    samp_all = 1:sps:length(env_full);
    env_sampled = env_full(samp_all);
    power = env_full.^2;
    
    fprintf('--- %s ---\n', titles{k});
    fprintf('  连续波形包络:\n');
    fprintf('    mean = %.4f\n', mean(env_full));
    fprintf('    std  = %.4f (越小越接近恒包络)\n', std(env_full));
    fprintf('    min  = %.4f\n', min(env_full));
    fprintf('    max  = %.4f\n', max(env_full));
    fprintf('    PAPR = %.2f dB\n', 10*log10(max(power)/mean(power)));
    fprintf('  采样时刻包络:\n');
    fprintf('    mean = %.4f\n', mean(env_sampled));
    fprintf('    std  = %.4f\n', std(env_sampled));
    fprintf('    min  = %.4f\n', min(env_sampled));
    fprintf('    max  = %.4f\n', max(env_sampled));
    fprintf('\n');
end

fprintf('================================================================\n');
fprintf('  关键观察\n');
fprintf('================================================================\n');
fprintf('1. RC-BPSK 连续包络：剧烈波动，最小值触及0（过零点）\n');
fprintf('   RC-BPSK 采样时刻：std极小 → 老师说的"采样时刻恒包络"是对的！\n');
fprintf('   → 但PA看到的是连续波形，不是采样值\n\n');
fprintf('2. Gaussian-BPSK 连续包络：也有过零，但波动比RC-BPSK平缓\n');
fprintf('   Gaussian-BPSK 采样时刻：std比RC-BPSK大 → 高斯脉冲不满足Nyquist\n');
fprintf('   → 连ISI都不为零，采样时刻的幅度也不恒定\n\n');
fprintf('3. GMSK 连续/采样都恒包络：std≈0\n');
fprintf('   → 这才是真正的恒包络\n');


%% =========================================================
%  图5：扫描采样偏移 tau，观察采样包络标准差 std(|s(nT+tau)|)
%  目的：
%  1) 看不同采样偏移会不会让采样包络更稳定
%  2) 判断是否存在某个固定偏移，使 RC-BPSK / Gaussian-BPSK 近似恒包络
%% =========================================================

signals = {s_rc, s_gbpsk, s_gmsk};
titles_scan = {'RC-BPSK (RRC, \alpha=0.35)', ...
               'Gaussian-BPSK (BT=0.3)', ...
               'GMSK (BT=0.3)'};

% 为避免卷积边界效应，只取中间一段
guard_sym = 20;   % 去掉前后各20个符号
N_total = length(s_rc);   % 假设三者长度一致

std_vs_tau  = zeros(3, sps);
mean_vs_tau = zeros(3, sps);
min_vs_tau  = zeros(3, sps);
max_vs_tau  = zeros(3, sps);

for k = 1:3
    sig = signals{k};
    env = abs(sig);
    
    % 中间有效区间
    valid_start = guard_sym * sps + 1;
    valid_end   = N_total - guard_sym * sps;
    
    % 扫描 tau = 0,1,2,...,sps-1
    for tau = 0:sps-1
        idx = valid_start + tau : sps : valid_end;
        env_samples = env(idx);
        
        std_vs_tau(k, tau+1)  = std(env_samples);
        mean_vs_tau(k, tau+1) = mean(env_samples);
        min_vs_tau(k, tau+1)  = min(env_samples);
        max_vs_tau(k, tau+1)  = max(env_samples);
    end
end

tau_axis = (0:sps-1) / sps;   % 归一化偏移 tau/Tb

%% ---------------- 图5-1：std 随 tau 变化 ----------------
figure('Name', '图5-1：采样偏移扫描（std）', 'Position', [80 80 1000 700]);

subplot(3,1,1);
plot(tau_axis, std_vs_tau(1,:), 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4); grid on;
xlabel('\tau / T_b');
ylabel('std(|s(nT+\tau)|)');
title(titles_scan{1});
[min_std_1, idx1] = min(std_vs_tau(1,:));
text(tau_axis(round(end*0.55)), max(std_vs_tau(1,:))*0.85, ...
    sprintf('最小std = %.4f @ \\tau/T_b = %.4f', min_std_1, tau_axis(idx1)), ...
    'Color', 'b', 'BackgroundColor', 'w');

subplot(3,1,2);
plot(tau_axis, std_vs_tau(2,:), 'm-o', 'LineWidth', 1.5, 'MarkerSize', 4); grid on;
xlabel('\tau / T_b');
ylabel('std(|s(nT+\tau)|)');
title(titles_scan{2});
[min_std_2, idx2] = min(std_vs_tau(2,:));
text(tau_axis(round(end*0.55)), max(std_vs_tau(2,:))*0.85, ...
    sprintf('最小std = %.4f @ \\tau/T_b = %.4f', min_std_2, tau_axis(idx2)), ...
    'Color', 'm', 'BackgroundColor', 'w');

subplot(3,1,3);
plot(tau_axis, std_vs_tau(3,:), 'r-o', 'LineWidth', 1.5, 'MarkerSize', 4); grid on;
xlabel('\tau / T_b');
ylabel('std(|s(nT+\tau)|)');
title(titles_scan{3});
[min_std_3, idx3] = min(std_vs_tau(3,:));
text(tau_axis(round(end*0.55)), max(std_vs_tau(3,:))*0.85 + 1e-6, ...
    sprintf('最小std = %.4f @ \\tau/T_b = %.4f', min_std_3, tau_axis(idx3)), ...
    'Color', 'r', 'BackgroundColor', 'w');

%% ---------------- 图5-2：mean/min/max 随 tau 变化 ----------------
figure('Name', '图5-2：采样偏移扫描（mean/min/max）', 'Position', [100 100 1100 750]);

for k = 1:3
    subplot(3,1,k);
    plot(tau_axis, mean_vs_tau(k,:), 'b-', 'LineWidth', 1.5); hold on;
    plot(tau_axis, min_vs_tau(k,:),  'r--', 'LineWidth', 1.2);
    plot(tau_axis, max_vs_tau(k,:),  'g-.', 'LineWidth', 1.2);
    grid on;
    xlabel('\tau / T_b');
    ylabel('包络统计值');
    title(titles_scan{k});
    legend('mean', 'min', 'max', 'Location', 'Best');
end

%% ---------------- 图5-3：三种方案的 std 曲线叠加 ----------------
figure('Name', '图5-3：三种方案采样包络std对比', 'Position', [120 120 900 500]);

plot(tau_axis, std_vs_tau(1,:), 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4); hold on;
plot(tau_axis, std_vs_tau(2,:), 'm-s', 'LineWidth', 1.5, 'MarkerSize', 4);
plot(tau_axis, std_vs_tau(3,:), 'r-^', 'LineWidth', 1.5, 'MarkerSize', 4);
grid on;
xlabel('\tau / T_b');
ylabel('std(|s(nT+\tau)|)');
title('不同采样偏移下三种方案的采样包络波动对比');
legend('RC-BPSK', 'Gaussian-BPSK', 'GMSK', 'Location', 'Best');

%% ---------------- 打印最优tau及对应统计量 ----------------
fprintf('\n================ 采样偏移扫描结果 ================\n');

names = {'RC-BPSK', 'Gaussian-BPSK', 'GMSK'};
best_idx = [idx1, idx2, idx3];
best_std = [min_std_1, min_std_2, min_std_3];

for k = 1:3
    ii = best_idx(k);
    fprintf('%s:\n', names{k});
    fprintf('  最优 tau/Tb = %.6f\n', tau_axis(ii));
    fprintf('  最小 std    = %.6f\n', std_vs_tau(k,ii));
    fprintf('  mean        = %.6f\n', mean_vs_tau(k,ii));
    fprintf('  min         = %.6f\n', min_vs_tau(k,ii));
    fprintf('  max         = %.6f\n', max_vs_tau(k,ii));
    fprintf('\n');
end

