%% =====================================================================
%% 步骤③修正版：三种调制BER仿真（修复所有已知bug）
%% =====================================================================
%% 修复内容：
%%   1. RC-BPSK：用 conv(...,'full') + 精确延迟补偿，不再用 'same'
%%   2. Gaussian-BPSK：完全重写MMSE均衡器，用LMS自适应训练
%%   3. GMSK：用comm toolbox对象，严格对齐Viterbi延迟
%% =====================================================================

clear all; close all; clc;

%% ======================== 全局参数 ========================
Rb    = 1e6;
sps   = 8;          % 工程常用值，16或32用于画图，BER仿真用8够了
Fs    = Rb * sps;
BT    = 0.3;
alpha = 0.35;
span_rc = 10;       % RRC截断长度（符号数），不需要24那么长做BER
span_g  = 4;

nBits  = 500000;    % 50万比特，BER可测到~1e-5
EbN0_dB = 0:1:14;

%% ======================== 1. RC-BPSK（修正版） ========================
fprintf('正在仿真 RC-BPSK...\n');

% RRC滤波器
rrc = rcosdesign(alpha, span_rc, sps, 'sqrt');
rrc_delay = span_rc * sps / 2;  % RRC滤波器的群延迟（采样点数）

% 生成数据
rng(42);
bits_bpsk = randi([0 1], 1, nBits);
symbols_bpsk = 1 - 2*bits_bpsk;

% 上采样（插零）
tx_up = upsample(symbols_bpsk, sps);

% 发送端RRC脉冲成型（用'full'卷积，保留完整输出）
tx_shaped = conv(tx_up, rrc);
% tx_shaped 长度 = length(tx_up) + length(rrc) - 1
% 额外长度 = length(rrc) - 1 = span_rc*sps

% 信号功率归一化
tx_power = mean(abs(tx_shaped).^2);
tx_shaped = tx_shaped / sqrt(tx_power);

ber_rcbpsk = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    % 噪声
    EbN0_lin = 10^(EbN0_dB(idx)/10);
    noise_var = sps / (2 * EbN0_lin);
    noise = sqrt(noise_var) * randn(size(tx_shaped));
    rx = tx_shaped + noise;
    
    % 接收端RRC匹配滤波
    rx_filtered = conv(rx, rrc);
    % 此时总延迟 = 2 * rrc_delay（发送+接收各一个RRC）
    
    % 精确采样：跳过总延迟，然后每sps个点采一次
    total_delay = 2 * rrc_delay;
    sample_indices = total_delay + 1 : sps : total_delay + nBits*sps;
    
    % 确保不越界
    sample_indices = sample_indices(sample_indices <= length(rx_filtered));
    nValid = length(sample_indices);
    
    rx_sampled = real(rx_filtered(sample_indices));
    
    % 硬判决
    rx_bits = rx_sampled < 0;
    
    % 计算BER
    ber_rcbpsk(idx) = sum(rx_bits(1:nValid) ~= bits_bpsk(1:nValid)) / nValid;
end
fprintf('  RC-BPSK 完成。BER@10dB = %.2e\n', ber_rcbpsk(EbN0_dB==10));

%% ======================== 2. Gaussian-BPSK（完全重写） ========================
fprintf('正在仿真 Gaussian-BPSK...\n');

% 高斯脉冲
gfilt = gaussdesign(BT, span_g, sps);
gfilt = gfilt / sqrt(sum(gfilt.^2));  % 能量归一化
gfilt_delay = span_g * sps / 2;       % 高斯滤波器群延迟

% 使用相同比特流
bits_gbpsk = bits_bpsk;
symbols_gbpsk = 1 - 2*bits_gbpsk;

% 上采样（插零）+ 高斯脉冲成型
tx_up_g = upsample(symbols_gbpsk, sps);
tx_shaped_g = conv(tx_up_g, gfilt);
tx_power_g = mean(abs(tx_shaped_g).^2);
tx_shaped_g = tx_shaped_g / sqrt(tx_power_g);

ber_gbpsk = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx)/10);
    noise_var = sps / (2 * EbN0_lin);
    noise = sqrt(noise_var) * randn(size(tx_shaped_g));
    rx = tx_shaped_g + noise;
    
    % 匹配滤波（同一个高斯滤波器）
    rx_filtered = conv(rx, gfilt);
    
    % 采样（补偿双重延迟）
    total_delay_g = 2 * gfilt_delay;
    sample_idx_g = total_delay_g + 1 : sps : total_delay_g + nBits*sps;
    sample_idx_g = sample_idx_g(sample_idx_g <= length(rx_filtered));
    nValid_g = length(sample_idx_g);
    
    rx_sampled_g = real(rx_filtered(sample_idx_g));
    rx_sampled_g = rx_sampled_g(1:nValid_g);
    
    % ================================================================
    % MMSE均衡器（LMS自适应算法）
    % ================================================================
    % 为什么用LMS而不是直接矩阵求逆？
    %   1. LMS不需要预先知道信道的精确ISI结构
    %   2. 用训练序列自动学习最优均衡器系数
    %   3. 实现简单，不容易出索引bug
    %
    % 原理：
    %   均衡器输出 y[n] = w^T · r[n-K:n+K]  （2K+1个抽头的FIR滤波器）
    %   LMS更新：w = w + mu * e[n] * r[n-K:n+K]
    %   其中 e[n] = d[n] - y[n]，d[n]是训练符号（已知）
    % ====== 在LMS训练之前加这两行 ======
    rx_scale = std(rx_sampled_g);
    rx_sampled_g = rx_sampled_g / rx_scale;  % 归一化到单位方差
    % 之后LMS的mu=0.01就是安全的（0.01 < 2/(31×1) ≈ 0.065）
    nTaps = 31;                          % 均衡器抽头数（奇数）
    halfTaps = floor(nTaps/2);
    mu = 0.01;                           % LMS步长（太大发散，太小收敛慢）
    nTrain = 5000;                       % 训练符号数
    
    w = zeros(nTaps, 1);                 % 均衡器系数初始化为0
    w(halfTaps+1) = 1;                   % 中心抽头初始化为1（直通）
    
    % 训练阶段
    for n = halfTaps+1 : min(nTrain, nValid_g-halfTaps)
        % 取当前符号周围的nTaps个样本
        r_vec = rx_sampled_g(n-halfTaps : n+halfTaps)';
        
        % 均衡器输出
        y = w' * r_vec;
        
        % 误差（训练符号已知）
        e = symbols_gbpsk(n) - y;
        
        % LMS更新
        w = w + mu * e * r_vec;
    end
    
    % 判决阶段（用训练好的均衡器处理所有符号）
    rx_equalized = zeros(1, nValid_g);
    for n = halfTaps+1 : nValid_g-halfTaps
        r_vec = rx_sampled_g(n-halfTaps : n+halfTaps)';
        rx_equalized(n) = real(w' * r_vec);
    end
    
    % 硬判决（跳过边界的halfTaps个符号）
    valid_start = halfTaps + 1;
    valid_end = nValid_g - halfTaps;
    rx_bits_g = rx_equalized(valid_start:valid_end) < 0;
    ref_bits_g = bits_gbpsk(valid_start:valid_end);
    
    ber_gbpsk(idx) = sum(rx_bits_g ~= ref_bits_g) / length(ref_bits_g);
end
fprintf('  Gaussian-BPSK 完成。BER@10dB = %.2e\n', ber_gbpsk(EbN0_dB==10));

%% ======================== 3. GMSK（修正版） ========================
fprintf('正在仿真 GMSK...\n');

% 使用 comm toolbox 的系统对象
gmskMod = comm.GMSKModulator('BitInput', true, ...
    'BandwidthTimeProduct', BT, ...
    'PulseLength', span_g, ...
    'SamplesPerSymbol', sps);

gmskDemod = comm.GMSKDemodulator('BitOutput', true, ...
    'BandwidthTimeProduct', BT, ...
    'PulseLength', span_g, ...
    'SamplesPerSymbol', sps, ...
    'TracebackDepth', 20);  % 增大回溯深度提高精度

% GMSK调制
bits_gmsk = bits_bpsk(:);  % 列向量
tx_gmsk = gmskMod(bits_gmsk);

% 功率归一化
tx_power_gmsk = mean(abs(tx_gmsk).^2);
tx_gmsk_norm = tx_gmsk / sqrt(tx_power_gmsk);

ber_gmsk = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx)/10);
    noise_var = sps / (2 * EbN0_lin);
    
    % 复噪声（I和Q独立）
    noise = sqrt(noise_var) * (randn(size(tx_gmsk_norm)) + ...
                                  1j*randn(size(tx_gmsk_norm)));
    rx = tx_gmsk_norm + noise;
    
    % 反归一化后送入解调器
    rx_denorm = rx * sqrt(tx_power_gmsk);
    
    % 重置解调器状态（每个SNR点独立）
    reset(gmskDemod);
    
    % 解调
    rx_bits_gmsk = gmskDemod(rx_denorm);
    
    % Viterbi解调器有固定延迟 = TracebackDepth
    delay = gmskDemod.TracebackDepth;
    
    % 对齐：解调输出的前delay个比特是垃圾，对应原始比特的后delay个也扔掉
    ref = bits_gmsk(1:end-delay);
    det = rx_bits_gmsk(delay+1:end);
    
    minLen = min(length(ref), length(det));
    ber_gmsk(idx) = sum(ref(1:minLen) ~= det(1:minLen)) / minLen;
end

release(gmskMod);
release(gmskDemod);
fprintf('  GMSK 完成。BER@10dB = %.2e\n', ber_gmsk(EbN0_dB==10));

%% ======================== 绘图 ========================
ber_theory = 0.5 * erfc(sqrt(10.^(EbN0_dB/10)));

figure('Name', '步骤③修正版：AWGN信道下三种调制BER对比', ...
       'Position', [100 100 800 600]);

semilogy(EbN0_dB, ber_theory, 'k--', 'LineWidth', 2.5); hold on;
semilogy(EbN0_dB, ber_rcbpsk, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_gbpsk, 'g^-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_gmsk, 'rs-', 'LineWidth', 1.5, 'MarkerSize', 7);

grid on;
xlabel('E_b/N_0 [dB]');
ylabel('BER');
title('步骤③修正版：AWGN信道下三种调制BER对比');
legend('BPSK理论值 Q(\surd(2E_b/N_0))', ...
       sprintf('RC-BPSK (RRC, \\alpha=%.2f)', alpha), ...
       sprintf('Gaussian-BPSK (BT=%.1f, LMS-MMSE均衡)', BT), ...
       sprintf('GMSK (BT=%.1f, Viterbi解调)', BT), ...
       'Location', 'southwest');
ylim([1e-6 1]);
xlim([0 14]);

%% ======================== 预期结果检查 ========================
fprintf('\n================================================================\n');
fprintf('  预期结果检查\n');
fprintf('================================================================\n');
fprintf('如果代码正确，你应该看到：\n\n');

fprintf('1. RC-BPSK（蓝色圆点）应该与BPSK理论值（黑色虚线）几乎重合\n');
fprintf('   允许偏差：< 0.2 dB（来自有限比特数的统计波动）\n');
fprintf('   如果偏差 > 0.5 dB → 检查采样时刻对齐\n\n');

fprintf('2. Gaussian-BPSK（绿色三角）应该在理论值右侧 0.5-2 dB\n');
fprintf('   具体损失取决于BT积和均衡器性能\n');
fprintf('   BT=0.3时，LMS均衡后预期损失约 1-2 dB\n');
fprintf('   如果BER仍≈0.5 → 均衡器未收敛，增大nTrain或减小mu\n\n');

fprintf('3. GMSK（红色方块）应该在理论值右侧约 0.5-1 dB\n');
fprintf('   BT=0.3 + 4-state Viterbi → 损失约 0.46 dB\n');
fprintf('   如果比理论值还好 → 延迟对齐有误，部分错误比特被跳过\n\n');

fprintf('4. 性能排序（从好到差）应该是：\n');
fprintf('   BPSK理论 > RC-BPSK ≈ GMSK > Gaussian-BPSK\n');
fprintf('   RC-BPSK和GMSK非常接近（差 < 0.5 dB）\n');
fprintf('   Gaussian-BPSK比前两者差 1-2 dB\n');
