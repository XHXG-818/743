%% ================================================================
%% 步骤①：BPSK vs GMSK 全链路BER仿真 (AWGN)
%% ================================================================

% === BPSK 调制解调链路 ===
% 流程：比特→NRZ映射(0→+1, 1→-1)→上采样→RRC脉冲成型→加噪→RRC匹配滤波→下采样→判决
%
% 注意：发送端用RRC滤波器，接收端也用RRC匹配滤波器，
% 两者级联等效于RC滤波器，满足Nyquist零ISI条件。
% 这是通信系统的标准做法，不是用RC滤波器做脉冲成型！


clear all; close all; clc;

%% ================================================================
%% 全局参数设置
%% ================================================================
clear all; close all; clc;

% --- 核心通信参数 ---
Rb     = 1.6e9;          % 比特率: 1.6 Gbps (匹配OFT系统单通道量级)
                          % 注意：270.833 kbps仅用于GSM标准验证，OFT系统应使用Gbps级
Tb     = 1 / Rb;          % 比特周期 [s]
sps    = 16;              % 每符号采样点数 (仿真精度用16，工程可用4或8)
Fs     = Rb * sps;        % 采样率 [Hz]
Ts     = 1 / Fs;          % 采样间隔 [s]

% --- 滤波器参数 ---
BT     = 0.3;             % 高斯滤波器BT积 (GSM标准值)
span_g = 4;               % 高斯滤波器截断长度 [符号周期]
alpha  = 0.35;            % 升余弦滤波器滚降系数
span_rc = 6;              % 升余弦滤波器截断长度 [符号周期]

% --- 仿真参数 ---
nBits  = 1e5;             % 比特数 (BER仿真到1e-5需要至少1e5 bits)
EbN0_dB = 0:0.5:15;       % Eb/N0 扫描范围 [dB]

% --- OFT/光域参数 (步骤④使用) ---
lambda   = 1550e-9;       % 工作波长 [m]
c_light  = 3e8;           % 光速 [m/s]
D_fiber  = 17e-6;         % 色散系数 [s/(m·m)] = 17 ps/(nm·km) 换算
beta2    = -D_fiber * lambda^2 / (2*pi*c_light); % GVD参数 [s^2/m]
                          % ≈ -21.7 ps^2/km for SMF-28 @ 1550nm

% --- 跳频参数 (步骤④使用) ---
nHopChannels = 64;        % 跳频信道数 (匹配OFT 64信道演示 [3])
channelSpacing = 25e9;    % 信道间距 25 GHz
hopRate  = 1e6;           % 跳频速率 1M跳/秒 (OFT系统可实现远高于此)
dwellTime = 1/hopRate;    % 驻留时间 [s]
bitsPerHop = floor(Rb * dwellTime); % 每跳传输的比特数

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
    noise = sqrt(noise_var/2) * (randn(size(tx_gmsk_norm)) + ...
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

figure('Name', 'AWGN信道下BPSK与GMSK BER对比', ...
       'Position', [100 100 800 600]);

semilogy(EbN0_dB, ber_theory, 'k--', 'LineWidth', 2.5); hold on;
semilogy(EbN0_dB, ber_rcbpsk, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_gmsk, 'rs-', 'LineWidth', 1.5, 'MarkerSize', 7);

grid on;
xlabel('E_b/N_0 [dB]');
ylabel('BER');
title('AWGN信道下BPSK与GMSK BER对比');
legend('BPSK理论值 Q(\surd(2E_b/N_0))', ...
       sprintf('RC-BPSK (RRC, \\alpha=%.2f)', alpha), ...
       sprintf('GMSK (BT=%.1f, Viterbi解调)', BT), ...
       'Location', 'southwest');
ylim([1e-6 1]);
xlim([0 14]);








function ber = sim_BPSK_AWGN(nBits, EbN0_dB, sps, alpha, span_rc)
    % 生成随机比特
    bits = randi([0 1], 1, nBits);
    
    % NRZ映射：0→+1, 1→-1
    symbols = 1 - 2*bits;  % BPSK符号
    
    % 上采样（插零）
    tx_up = upsample(symbols, sps);
    
    % RRC脉冲成型滤波器（发送端）
    rrc_filter = rcosdesign(alpha, span_rc, sps, 'sqrt');
    % 'sqrt' = 根升余弦(RRC)，不是'normal'(RC)！
    % 发送端RRC + 接收端RRC = 端到端RC（满足Nyquist准则）
    
    tx_shaped = conv(tx_up, rrc_filter, 'same');
    
    % 信号功率归一化（确保Eb/N?计算正确）
    tx_power = mean(abs(tx_shaped).^2);
    tx_shaped = tx_shaped / sqrt(tx_power);
    
    ber = zeros(size(EbN0_dB));
    
    for idx = 1:length(EbN0_dB)
        % 计算噪声功率
        % Eb/N? = (信号功率 · Ts) / (N?)
        % 其中 Ts = 1/(Rb·sps) 是采样间隔
        % 噪声方差 σ? = N? · Fs/2 = Fs/(2·Rb·10^(EbN0/10))
        EbN0_linear = 10^(EbN0_dB(idx)/10);
        noise_var = sps / (2 * EbN0_linear);
        
        % 加AWGN噪声
        noise = sqrt(noise_var) * randn(size(tx_shaped));
        rx = tx_shaped + noise;
        
        % 匹配滤波（接收端RRC）
        rx_filtered = conv(rx, rrc_filter, 'same');
        
        % 最佳采样时刻下采样
        rx_sampled = rx_filtered(1:sps:end);
        rx_sampled = rx_sampled(1:nBits);  % 截取有效部分
        
        % 硬判决
        rx_bits = real(rx_sampled) < 0;
        
        % 计算BER
        ber(idx) = sum(rx_bits ~= bits) / nBits;
    end
end

% === GMSK 调制解调链路 ===
% 调制流程：
%   比特→NRZ映射(0→+1, 1→-1)→上采样(每符号sps个点)
%   →与高斯频率脉冲卷积→累加积分得到相位轨迹
%   →exp(j·phase) 生成I/Q信号
%
% 解调流程（Laurent分解 + 4-state Viterbi）：
%   接收信号→C?主脉冲匹配滤波→下采样→4-state Viterbi译码→输出比特
%
% Laurent分解的物理意义 [7]：
%   GMSK虽然是CPM（非线性调制），但可以分解为多个PAM分量之和。
%   主分量C?承载约97%的能量（BT=0.3时），
%   因此只用C?匹配滤波+低状态数Viterbi即可逼近最优性能。

function ber = sim_GMSK_AWGN(nBits, EbN0_dB, sps, BT, span_g)
    % 生成随机比特
    bits = randi([0 1], 1, nBits);
    
    % === GMSK调制 ===
    % NRZ映射
    nrz = 1 - 2*bits;  % {+1, -1}
    
    % 上采样（零阶保持，即kron方式）
    nrz_up = kron(nrz, ones(1, sps));
    
    % 高斯频率脉冲
    gfilt = gaussdesign(BT, span_g, sps);
    % 归一化使得 sum(gfilt)/sps = 1/2
    % 这保证调制指数 h = 0.5（MSK条件：1比特对应π/2相位偏移）
    gfilt = gfilt * (pi/2) / (sum(gfilt)/sps * pi);
    % 更精确的写法：
    K = (pi/2) / sum(gfilt);
    gfilt = K * gfilt;
    
    % 频率脉冲成型
    freq_shaped = conv(nrz_up, gfilt, 'same');
    
    % 相位积分（累加求和）
    phase = cumsum(freq_shaped) / sps;
    
    % 生成复基带信号（恒包络）
    tx_gmsk = exp(1j * phase);
    
    % 信号功率归一化
    tx_power = mean(abs(tx_gmsk).^2);  % 恒包络下这应该≈1
    tx_gmsk = tx_gmsk / sqrt(tx_power);
    
    % === Laurent C? 主脉冲生成 ===
    % C?脉冲是GMSK信号的主PAM分量对应的脉冲形状
    % 生成方法：对单个'+1'比特进行GMSK调制，取前L+1个符号周期的波形
    L = span_g;  % 高斯脉冲截断长度
    single_bit = [ones(1, sps), zeros(1, (L)*sps)];
    single_freq = conv(single_bit, gfilt, 'same');
    single_phase = cumsum(single_freq) / sps;
    
    % C?脉冲（简化计算，用半符号余弦脉冲近似）
    % 对于BT=0.3，更精确的方法是Laurent完整推导
    % 这里使用MATLAB comm toolbox的内置功能
    
    % 简化方案：使用comm.GMSKModulator/Demodulator
    % （推荐用于工程仿真，内部实现了Viterbi解调）
    
    gmskMod = comm.GMSKModulator('BitInput', true, ...
        'BandwidthTimeProduct', BT, ...
        'PulseLength', span_g, ...
        'SamplesPerSymbol', sps);
    
    gmskDemod = comm.GMSKDemodulator('BitOutput', true, ...
        'BandwidthTimeProduct', BT, ...
        'PulseLength', span_g, ...
        'SamplesPerSymbol', sps, ...
        'TracebackDepth', 16);  % Viterbi回溯深度
    
    % 调制
    tx_gmsk = gmskMod(bits(:));
    tx_power = mean(abs(tx_gmsk).^2);
    tx_gmsk = tx_gmsk / sqrt(tx_power);
    
    ber = zeros(size(EbN0_dB));
    
    for idx = 1:length(EbN0_dB)
        EbN0_linear = 10^(EbN0_dB(idx)/10);
        noise_var = sps / (2 * EbN0_linear);
        
        % AWGN（复噪声，I/Q各分量独立）
        noise = sqrt(noise_var/2) * (randn(size(tx_gmsk)) + 1j*randn(size(tx_gmsk)));
        rx = tx_gmsk + noise;
        
        % 解调（内部包含匹配滤波+Viterbi）
        rx_bits = gmskDemod(rx * sqrt(tx_power));
        
        % 对齐（Viterbi有延迟）
        delay = gmskDemod.TracebackDepth;
        valid_bits = bits(1:end-delay)';
        rx_valid = rx_bits(delay+1:end);
        minLen = min(length(valid_bits), length(rx_valid));
        
        ber(idx) = sum(valid_bits(1:minLen) ~= rx_valid(1:minLen)) / minLen;
    end
    
    % 释放系统对象
    release(gmskMod); release(gmskDemod);
end


function ber = sim_GaussianBPSK_AWGN(nBits, EbN0_dB, sps, BT, span_g)
    % 生成随机比特
    bits = randi([0 1], 1, nBits);
    symbols = 1 - 2*bits;  % NRZ
    
    % 上采样（插零）
    tx_up = upsample(symbols, sps);
    
    % 高斯脉冲成型（幅度域）
    gfilt = gaussdesign(BT, span_g, sps);
    gfilt = gfilt / sqrt(sum(gfilt.^2));  % 能量归一化
    
    tx_shaped = conv(tx_up, gfilt, 'same');
    
    % 功率归一化
    tx_power = mean(abs(tx_shaped).^2);
    tx_shaped = tx_shaped / sqrt(tx_power);
    
    ber = zeros(size(EbN0_dB));
    
    for idx = 1:length(EbN0_dB)
        EbN0_linear = 10^(EbN0_dB(idx)/10);
        noise_var = sps / (2 * EbN0_linear);
        
        % 加AWGN
        noise = sqrt(noise_var) * randn(size(tx_shaped));
        rx = tx_shaped + noise;
        
        % 匹配滤波（同一个高斯滤波器）
        rx_filtered = conv(rx, gfilt, 'same');
        
        % 下采样到符号率
        rx_sampled = rx_filtered(1:sps:end);
        rx_sampled = rx_sampled(1:nBits);
        
        % === MMSE均衡 ===
        % 高斯脉冲的ISI特性：自卷积仍是高斯（但更宽），
        % 在整数符号时刻不为零（不满足Nyquist条件）
        
        % 计算等效信道（发送滤波器*匹配滤波器的符号率采样）
        h_eq = conv(gfilt, gfilt);
        h_eq_sampled = h_eq(1:sps:end);
        h_eq_sampled = h_eq_sampled / max(h_eq_sampled);
        
        % MMSE均衡器设计
        nTaps = 21;  % 均衡器抽头数
        center = ceil(nTaps/2);
        
        % 构造Toeplitz矩阵
        h_pad = [zeros(1, nTaps), h_eq_sampled, zeros(1, nTaps)];
        H_toep = zeros(nTaps, nTaps);
        for m = 1:nTaps
            for n = 1:nTaps
                tap_idx = center + (m - center) - (n - center);
                if tap_idx >= 1 && tap_idx <= length(h_pad)
                    H_toep(m, n) = h_pad(tap_idx);
                end
            end
        end
        
        % MMSE解：w = (H^H·H + σ?·I)^{-1} · H^H · e_center
        sigma2 = noise_var / tx_power;
        e_center = zeros(nTaps, 1);
        e_center(center) = 1;
        w_mmse = (H_toep' * H_toep + sigma2 * eye(nTaps)) \ (H_toep' * e_center);
        
        % 应用均衡器
        rx_equalized = conv(rx_sampled, w_mmse, 'same');
        
        % 硬判决
        rx_bits = real(rx_equalized) < 0;
        
        ber(idx) = sum(rx_bits ~= bits) / nBits;
    end
end