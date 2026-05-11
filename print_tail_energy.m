%% =====================================================================
%% 三种调制方案的时域拖尾能量占比仿真（论文 6.2.1 节）
%% =====================================================================
%% 仿真目的：
%%   量化三种调制方案在符号周期 T_b 之外的残余能量比例，作为 1.5 节
%%   "基带时域拖尾经 OFT 映射形成邻跳干扰"论点的直接量化依据。
%%
%% 仿真方法：
%%   对单符号 RC-BPSK / Gaussian-BPSK / GMSK 分别计算脉冲在
%%   [-T_b/2, +T_b/2] 之外的能量占总能量的比例：
%%       η_tail = ∫_{|t|>T_b/2} |s(t)|? dt / ∫|s(t)|? dt
%% =====================================================================

clear all; close all; clc;

%% ======================== 参数设置 ========================
Rb   = 1e6;              % 比特率 [bps]
Tb   = 1/Rb;             % 比特周期 [s]
sps  = 32;               % 每符号采样点数
Fs   = Rb * sps;
Ts   = 1/Fs;

% 与 print_psd.m 完全一致的滤波器参数
BT      = 0.3;
span_g  = 4;
alpha   = 0.35;
span_rc = 16;

%% ======================== 单符号脉冲生成 ========================
% 关键：用单个比特 +1 输入,生成单符号脉冲响应,然后计算其能量分布

% ----- (a) RC-BPSK 单符号 -----
% 单个 +1 比特经过 RC 滤波器,得到单脉冲响应
rc_filt = rcosdesign(alpha, span_rc, sps, 'normal');
% 在中心位置放一个 +1 冲激,通过滤波器
single_imp_rc = zeros(1, length(rc_filt));
single_imp_rc((length(rc_filt)+1)/2) = 1;
s_rc = conv(single_imp_rc, rc_filt, 'same');
% 时间轴(以 Tb 为单位)
t_rc = ((1:length(s_rc)) - (length(s_rc)+1)/2) / sps;

% ----- (b) Gaussian-BPSK 单符号 -----
gfilt = gaussdesign(BT, span_g, sps);
gfilt = gfilt / max(gfilt);
single_imp_g = zeros(1, length(gfilt));
single_imp_g((length(gfilt)+1)/2) = 1;
s_gbpsk = conv(single_imp_g, gfilt, 'same');
t_gbpsk = ((1:length(s_gbpsk)) - (length(s_gbpsk)+1)/2) / sps;

% ----- (c) GMSK 单符号 -----
% GMSK 是 CPM,"单符号脉冲响应"对应的是单个 +1 比特引起的相位演化
% 由于 GMSK 是恒包络,|s(t)| 恒为常数——拖尾占比这一指标不直接适用
% 但可以用"频率脉冲"的能量分布来等效描述其时域紧凑性
% 即:观察 +1 比特通过高斯频率脉冲后的频率响应在 T_b 之外的能量占比
gfilt_gmsk = gaussdesign(BT, span_g, sps);
K_gmsk = (pi/2) / sum(gfilt_gmsk);
gfilt_gmsk = K_gmsk * gfilt_gmsk;
% 单 +1 比特,零阶保持后通过高斯频率滤波器
nrz_single = ones(1, sps);  % 单个比特的零阶保持
% 在前后填充零,模拟"前后无信号"的情况
pad_len = length(gfilt_gmsk);
nrz_padded = [zeros(1, pad_len), nrz_single, zeros(1, pad_len)];
freq_shaped_gmsk = conv(nrz_padded, gfilt_gmsk, 'same');
% 时间轴(中心对齐到 +1 比特中心)
t_gmsk = ((1:length(freq_shaped_gmsk)) - ...
          (pad_len + sps/2 + 0.5)) / sps;
% 用频率脉冲作为"单符号能量分布"的代理
s_gmsk_freq = freq_shaped_gmsk;

%% ======================== 拖尾能量占比计算 ========================

% --- RC-BPSK ---
in_window_rc  = abs(t_rc) <= 0.5;  % |t/Tb| <= 0.5 即 |t| <= Tb/2
E_total_rc    = sum(abs(s_rc).^2);
E_in_rc       = sum(abs(s_rc(in_window_rc)).^2);
eta_tail_rc   = (E_total_rc - E_in_rc) / E_total_rc;

% --- Gaussian-BPSK ---
in_window_g   = abs(t_gbpsk) <= 0.5;
E_total_g     = sum(abs(s_gbpsk).^2);
E_in_g        = sum(abs(s_gbpsk(in_window_g)).^2);
eta_tail_g    = (E_total_g - E_in_g) / E_total_g;

% --- GMSK (基于频率脉冲) ---
in_window_gmsk = abs(t_gmsk) <= 0.5;
E_total_gmsk   = sum(abs(s_gmsk_freq).^2);
E_in_gmsk      = sum(abs(s_gmsk_freq(in_window_gmsk)).^2);
eta_tail_gmsk  = (E_total_gmsk - E_in_gmsk) / E_total_gmsk;

%% ======================== 命令行输出 ========================
fprintf('================================================================\n');
fprintf('  三种调制方案时域拖尾能量占比对比（论文 6.2.1 节）\n');
fprintf('================================================================\n');
fprintf('窗口定义: |t| <= T_b/2 (即 [-0.5 T_b, +0.5 T_b])\n');
fprintf('拖尾能量占比 η_tail = ∫_{|t|>Tb/2}|s(t)|? dt / ∫|s(t)|? dt\n\n');

fprintf('%-25s | %-15s | %-15s\n', '调制方案', '拖尾能量占比', '本时隙内能量占比');
fprintf('%s-+-%s-+-%s\n', repmat('-',1,25), repmat('-',1,15), repmat('-',1,15));
fprintf('%-25s | %-13.2f%% | %-13.2f%%\n', 'RC-BPSK (α=0.35)', ...
        eta_tail_rc*100, (1-eta_tail_rc)*100);
fprintf('%-25s | %-13.2f%% | %-13.2f%%\n', 'Gaussian-BPSK (BT=0.3)', ...
        eta_tail_g*100, (1-eta_tail_g)*100);
fprintf('%-25s | %-13.2f%% | %-13.2f%%\n', 'GMSK (BT=0.3, 频率脉冲)', ...
        eta_tail_gmsk*100, (1-eta_tail_gmsk)*100);
fprintf('\n');

%% ======================== 绘图 ========================
figure('Name','单符号时域拖尾对比','Position',[100 100 1200 700]);

% --- 子图 1: RC-BPSK ---
subplot(3,1,1);
plot(t_rc, abs(s_rc).^2 / max(abs(s_rc).^2), 'b', 'LineWidth', 1.5);
hold on;
yl = ylim;
% 标记本时隙窗口 [-0.5, +0.5]
fill([-0.5 0.5 0.5 -0.5], [yl(1) yl(1) yl(2) yl(2)], ...
     [0.85 1 0.85], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
plot(t_rc, abs(s_rc).^2 / max(abs(s_rc).^2), 'b', 'LineWidth', 1.5);
xlabel('t / T_b');
ylabel('|s(t)|^2 (归一化)');
xlim([-8 8]);
grid on;
text(0.05, 0.92, sprintf('RC-BPSK (α=0.35)   拖尾能量占比 = %.2f%%', ...
    eta_tail_rc*100), 'Units','normalized','FontSize',11,'FontWeight','bold');

% --- 子图 2: Gaussian-BPSK ---
subplot(3,1,2);
plot(t_gbpsk, abs(s_gbpsk).^2 / max(abs(s_gbpsk).^2), 'g', 'LineWidth', 1.5);
hold on;
yl = ylim;
fill([-0.5 0.5 0.5 -0.5], [yl(1) yl(1) yl(2) yl(2)], ...
     [0.85 1 0.85], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
plot(t_gbpsk, abs(s_gbpsk).^2 / max(abs(s_gbpsk).^2), 'g', 'LineWidth', 1.5);
xlabel('t / T_b');
ylabel('|s(t)|^2 (归一化)');
xlim([-8 8]);
grid on;
text(0.05, 0.92, sprintf('Gaussian-BPSK (BT=0.3)   拖尾能量占比 = %.2f%%', ...
    eta_tail_g*100), 'Units','normalized','FontSize',11,'FontWeight','bold');

% --- 子图 3: GMSK 频率脉冲 ---
subplot(3,1,3);
plot(t_gmsk, abs(s_gmsk_freq).^2 / max(abs(s_gmsk_freq).^2), 'r', 'LineWidth', 1.5);
hold on;
yl = ylim;
fill([-0.5 0.5 0.5 -0.5], [yl(1) yl(1) yl(2) yl(2)], ...
     [0.85 1 0.85], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
plot(t_gmsk, abs(s_gmsk_freq).^2 / max(abs(s_gmsk_freq).^2), 'r', 'LineWidth', 1.5);
xlabel('t / T_b');
ylabel('|频率脉冲|^2 (归一化)');
xlim([-8 8]);
grid on;
text(0.05, 0.92, sprintf('GMSK (BT=0.3, 频率脉冲)   拖尾能量占比 = %.2f%%', ...
    eta_tail_gmsk*100), 'Units','normalized','FontSize',11,'FontWeight','bold');

% 整体图题
add_caption_below(gca, '三种调制方案单符号时域能量分布与本时隙占比');

fprintf('程序运行完毕。\n');