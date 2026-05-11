%% =====================================================================
%% 三种调制方案的 AWGN 信道 BER 性能仿真（论文 6.3 节）
%% =====================================================================
%% 仿真目的：
%%   测量 RC-BPSK / Gaussian-BPSK / GMSK 三种调制方案在 AWGN 信道下、
%%   不经 OFT 链路时的 BER 性能基线，作为 Task 3 中评估 OFT 环境下
%%   各方案退化量的参照。
%%
%% 链路实现：
%%   (a) RC-BPSK：  发射端 RRC + 接收端匹配 RRC（级联 = RC，零 ISI）
%%   (b) Gaussian-BPSK：高斯滤波 + 31 抽头 LMS 均衡（高斯非 Nyquist，
%%                       存在固有 ISI，线性均衡只能部分补偿）
%%   (c) GMSK：     Communications Toolbox + Viterbi 序列检测
%% =====================================================================
clear all; close all; clc;

%% ======================== 全局参数 ========================
Rb       = 1e6;             % 比特率 [bps]
sps      = 8;               % 每符号采样点数（BER 仿真用 8 足够）
Fs       = Rb * sps;
BT       = 0.3;             % 高斯滤波器 BT 积
alpha    = 0.35;            % 升余弦滤波器滚降系数
span_rc  = 10;              % RRC 滤波器截断长度（BER 仿真用 10 足够）
span_g   = 4;               % 高斯滤波器截断长度
nBits    = 500000;          % 比特数（足够测到 BER ~ 1e-5）
EbN0_dB  = 0:1:11;          % E_b/N_0 扫描范围（避免高 SNR 不收敛）

%% ======================== 1. RC-BPSK ========================
fprintf('正在仿真 RC-BPSK...\n');

rrc = rcosdesign(alpha, span_rc, sps, 'sqrt');
rrc_delay = span_rc * sps / 2;

rng(42);
bits_bpsk = randi([0 1], 1, nBits);
symbols_bpsk = 1 - 2*bits_bpsk;

tx_up = upsample(symbols_bpsk, sps);
tx_shaped = conv(tx_up, rrc);
tx_power = mean(abs(tx_shaped).^2);
tx_shaped = tx_shaped / sqrt(tx_power);

ber_rcbpsk = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx)/10);
    noise_var = sps / (2 * EbN0_lin);
    noise = sqrt(noise_var) * randn(size(tx_shaped));
    rx = tx_shaped + noise;
    
    rx_filtered = conv(rx, rrc);
    
    total_delay = 2 * rrc_delay;
    sample_indices = total_delay + 1 : sps : total_delay + nBits*sps;
    sample_indices = sample_indices(sample_indices <= length(rx_filtered));
    nValid = length(sample_indices);
    
    rx_sampled = real(rx_filtered(sample_indices));
    rx_bits = rx_sampled < 0;
    
    ber_rcbpsk(idx) = sum(rx_bits(1:nValid) ~= bits_bpsk(1:nValid)) / nValid;
end
fprintf('  RC-BPSK 完成。BER@10dB = %.2e\n', ber_rcbpsk(EbN0_dB==10));

%% ======================== 2. Gaussian-BPSK ========================
fprintf('正在仿真 Gaussian-BPSK...\n');

gfilt = gaussdesign(BT, span_g, sps);
gfilt = gfilt / sqrt(sum(gfilt.^2));   % 能量归一化
gfilt_delay = span_g * sps / 2;

bits_gbpsk = bits_bpsk;
symbols_gbpsk = 1 - 2*bits_gbpsk;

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
    
    rx_filtered = conv(rx, gfilt);
    
    total_delay_g = 2 * gfilt_delay;
    sample_idx_g = total_delay_g + 1 : sps : total_delay_g + nBits*sps;
    sample_idx_g = sample_idx_g(sample_idx_g <= length(rx_filtered));
    nValid_g = length(sample_idx_g);
    
    rx_sampled_g = real(rx_filtered(sample_idx_g));
    rx_sampled_g = rx_sampled_g(1:nValid_g);
    
    % --- LMS 自适应均衡器 ---
    rx_scale = std(rx_sampled_g);
    rx_sampled_g = rx_sampled_g / rx_scale;
    
    nTaps = 31;
    halfTaps = floor(nTaps/2);
    mu = 0.01;
    nTrain = 5000;
    
    w = zeros(nTaps, 1);
    w(halfTaps+1) = 1;
    
    % 训练阶段
    for n = halfTaps+1 : min(nTrain, nValid_g-halfTaps)
        r_vec = rx_sampled_g(n-halfTaps : n+halfTaps)';
        y = w' * r_vec;
        e = symbols_gbpsk(n) - y;
        w = w + mu * e * r_vec;
    end
    
    % 判决阶段
    rx_equalized = zeros(1, nValid_g);
    for n = halfTaps+1 : nValid_g-halfTaps
        r_vec = rx_sampled_g(n-halfTaps : n+halfTaps)';
        rx_equalized(n) = real(w' * r_vec);
    end
    
    valid_start = halfTaps + 1;
    valid_end = nValid_g - halfTaps;
    rx_bits_g = rx_equalized(valid_start:valid_end) < 0;
    ref_bits_g = bits_gbpsk(valid_start:valid_end);
    
    ber_gbpsk(idx) = sum(rx_bits_g ~= ref_bits_g) / length(ref_bits_g);
end
fprintf('  Gaussian-BPSK 完成。BER@10dB = %.2e\n', ber_gbpsk(EbN0_dB==10));

%% ======================== 3. GMSK ========================
fprintf('正在仿真 GMSK...\n');

gmskMod = comm.GMSKModulator('BitInput', true, ...
    'BandwidthTimeProduct', BT, ...
    'PulseLength', span_g, ...
    'SamplesPerSymbol', sps);

gmskDemod = comm.GMSKDemodulator('BitOutput', true, ...
    'BandwidthTimeProduct', BT, ...
    'PulseLength', span_g, ...
    'SamplesPerSymbol', sps, ...
    'TracebackDepth', 20);

bits_gmsk = bits_bpsk(:);
tx_gmsk = gmskMod(bits_gmsk);
tx_power_gmsk = mean(abs(tx_gmsk).^2);
tx_gmsk_norm = tx_gmsk / sqrt(tx_power_gmsk);

ber_gmsk = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0_lin = 10^(EbN0_dB(idx)/10);
    noise_var = sps / (2 * EbN0_lin);
    
    noise = sqrt(noise_var) * (randn(size(tx_gmsk_norm)) + ...
                               1j*randn(size(tx_gmsk_norm)));
    rx = tx_gmsk_norm + noise;
    rx_denorm = rx * sqrt(tx_power_gmsk);
    
    reset(gmskDemod);
    rx_bits_gmsk = gmskDemod(rx_denorm);
    
    delay = gmskDemod.TracebackDepth;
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

figure('Name', '图 6-4 三种调制方案 BER 对比', ...
       'Position', [100 100 800 600]);

semilogy(EbN0_dB, ber_theory,  'k--', 'LineWidth', 2.5); hold on;
semilogy(EbN0_dB, ber_rcbpsk,  'bo-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_gbpsk,   'g^-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_gmsk,    'rs-', 'LineWidth', 1.5, 'MarkerSize', 7);

grid on;
xlabel('E_b / N_0  [dB]');
ylabel('BER');
legend('BPSK 理论值  Q(\surd(2E_b/N_0))', ...
       sprintf('RC-BPSK (RRC, \\alpha=%.2f)', alpha), ...
       sprintf('Gaussian-BPSK (BT=%.1f, LMS 均衡)', BT), ...
       sprintf('GMSK (BT=%.1f, Viterbi)', BT), ...
       'Location', 'southwest');

ylim([1e-6 1]);
xlim([0 max(EbN0_dB)+1]);

% 图题在下方
add_caption_below(gca, 'AWGN 信道下三种调制方案 BER-E_b/N_0 性能对比');

%% ======================== 表 6-3 数据输出 ========================
fprintf('\n');
fprintf('================================================================\n');
fprintf('  表 6-3 数据：AWGN 信道下三种方案 BER 关键点（论文直接复制）\n');
fprintf('================================================================\n');
fprintf('%-25s | %-12s | %-12s | %-12s\n', ...
        '调制方案', 'BER@8dB', 'BER@10dB', 'BER@11dB');
fprintf('%s-+-%s-+-%s-+-%s\n', ...
        repmat('-',1,25), repmat('-',1,12), ...
        repmat('-',1,12), repmat('-',1,12));

idx_8  = find(EbN0_dB == 8);
idx_10 = find(EbN0_dB == 10);
idx_11 = find(EbN0_dB == 11);

fprintf('%-25s | %-12.2e | %-12.2e | %-12.2e\n', 'BPSK 理论值', ...
        ber_theory(idx_8), ber_theory(idx_10), ber_theory(idx_11));
fprintf('%-25s | %-12.2e | %-12.2e | %-12.2e\n', 'RC-BPSK (α=0.35)', ...
        ber_rcbpsk(idx_8), ber_rcbpsk(idx_10), ber_rcbpsk(idx_11));
fprintf('%-25s | %-12.2e | %-12.2e | %-12.2e\n', 'Gaussian-BPSK (BT=0.3)', ...
        ber_gbpsk(idx_8), ber_gbpsk(idx_10), ber_gbpsk(idx_11));
fprintf('%-25s | %-12.2e | %-12.2e | %-12.2e\n', 'GMSK (BT=0.3)', ...
        ber_gmsk(idx_8), ber_gmsk(idx_10), ber_gmsk(idx_11));

% --- BER = 1e-4 灵敏度 ---
fprintf('\n  达到 BER = 10^-4 的 E_b/N_0 灵敏度（线性插值）：\n');
target_ber = 1e-4;

ebn0_theory  = interp_sens(ber_theory,  EbN0_dB, target_ber);
ebn0_rcbpsk  = interp_sens(ber_rcbpsk,  EbN0_dB, target_ber);
ebn0_gbpsk   = interp_sens(ber_gbpsk,   EbN0_dB, target_ber);
ebn0_gmsk    = interp_sens(ber_gmsk,    EbN0_dB, target_ber);

fprintf('    BPSK 理论值       = %.2f dB\n', ebn0_theory);
fprintf('    RC-BPSK            = %.2f dB （相对理论 +%.2f dB）\n', ...
        ebn0_rcbpsk, ebn0_rcbpsk - ebn0_theory);
fprintf('    Gaussian-BPSK      = %.2f dB （相对理论 +%.2f dB）\n', ...
        ebn0_gbpsk, ebn0_gbpsk - ebn0_theory);
fprintf('    GMSK               = %.2f dB （相对理论 +%.2f dB）\n', ...
        ebn0_gmsk, ebn0_gmsk - ebn0_theory);

fprintf('\n程序运行完毕。\n');

%% ======================== 辅助函数 ========================
function ebn0 = interp_sens(ber_curve, ebn0_axis, target)
    % 在 BER 曲线上插值找到达到目标 BER 的 E_b/N_0 值
    valid = ber_curve > 0;
    if sum(valid) < 2 || min(ber_curve(valid)) > target
        ebn0 = NaN;
        return;
    end
    ebn0 = interp1(log10(ber_curve(valid)), ebn0_axis(valid), ...
                   log10(target), 'linear', 'extrap');
end