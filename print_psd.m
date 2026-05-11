%% =====================================================================
%% 三种调制方案的频谱特性量化对比 —— 完整仿真验证
%% （对应论文 6.1.2 节 PSD 对比 + 6.1.3 节定量指标）
%% =====================================================================
%% 本脚本测量频谱指标：
%%   1. 99% 功率带宽 (99% Power Bandwidth)
%%   2. 首旁瓣电平 (First Sidelobe Level)
%%   3. 20 dB 带宽 (20 dB Bandwidth)
%%   4. 30 dB 带宽 / 保护带需求
%%   5. 频谱效率
%%
%% 对比的三种调制方案（对应论文 1.5 节"基准三角"）：
%%   (a) RC-BPSK (α=0.35，发射端升余弦脉冲成型)
%%   (b) Gaussian-BPSK (BT=0.3，高斯脉冲成型，幅度域)
%%   (c) GMSK (BT=0.3，高斯频率脉冲成型 + 相位积分 + exp(jφ))
%%
%% 注：RC-BPSK 此处用 RC（rcosdesign 'normal'）观察空口发射信号 PSD；
%%     若做 BER 仿真则需用 RRC（'sqrt'）配合接收端匹配滤波（见 prin.m）。
%% =====================================================================

clear all; close all; clc;

%% ======================== 参数设置 ========================
Rb   = 1e6;            % 比特率 [bps]（选 1 Mbps 方便归一化，结论与 Rb 无关）
Tb   = 1/Rb;           % 比特周期 [s]
sps  = 32;             % 每符号采样点数
Fs   = Rb * sps;       % 采样率 [Hz]
Ts   = 1/Fs;           % 采样间隔 [s]

% 滤波器参数
BT      = 0.3;         % 高斯滤波器 BT 积（GSM 标准值）
span_g  = 4;           % 高斯滤波器截断长度 [符号周期]（已收敛）
alpha   = 0.35;        % 升余弦滤波器滚降系数
span_rc = 16;          % 升余弦滤波器截断长度 [符号周期]（已收敛，与 6.1.1 节一致）

% 仿真参数
nBits = 100000;        % 比特数（越多 PSD 估计越平滑）
rng(42);               % 固定随机种子，确保可复现
bits = randi([0 1], 1, nBits);
nrz  = 1 - 2*bits;     % NRZ 映射：0→+1, 1→?1

%% ======================== 三种信号生成 ========================

% ----- (a) RC-BPSK (α=0.35) -----
% 用 RC（normal）滤波器进行发射端脉冲成形——观察空口发射信号 PSD
rc_filt = rcosdesign(alpha, span_rc, sps, 'normal');
tx_up_rc = upsample(nrz, sps);                % 插零上采样
s_rc = conv(tx_up_rc, rc_filt, 'same');        % RC 脉冲成型
s_rc = s_rc / std(s_rc);                       % 功率归一化

% ----- (b) Gaussian-BPSK (BT=0.3) -----
% 高斯滤波器作用于【幅度域】
% 比特流 → 插零上采样 → 高斯脉冲成型 → I 路信号（Q=0）
gfilt = gaussdesign(BT, span_g, sps);
gfilt = gfilt / max(gfilt);
tx_up_g = upsample(nrz, sps);
s_gbpsk = conv(tx_up_g, gfilt, 'same');
s_gbpsk = s_gbpsk / std(s_gbpsk);

% ----- (c) GMSK (BT=0.3) -----
% 高斯滤波器作用于【频率域】
% 比特流 → 零阶保持上采样 → 高斯频率脉冲 → 相位积分 → exp(jφ)
nrz_up = kron(nrz, ones(1, sps));              % 零阶保持
gfilt_gmsk = gaussdesign(BT, span_g, sps);
K_gmsk = (pi/2) / sum(gfilt_gmsk);             % 归一化保证调制指数 h=0.5
gfilt_gmsk = K_gmsk * gfilt_gmsk;

freq_shaped = conv(nrz_up, gfilt_gmsk, 'same');
phase = cumsum(freq_shaped) / sps;
s_gmsk = exp(1j * phase);
s_gmsk = s_gmsk / std(abs(s_gmsk));

fprintf('信号生成完毕。各信号长度：\n');
fprintf('  RC-BPSK:        %d samples\n', length(s_rc));
fprintf('  Gaussian-BPSK:  %d samples\n', length(s_gbpsk));
fprintf('  GMSK:           %d samples\n', length(s_gmsk));

%% ======================== PSD 估计 ========================
% Welch 方法（分段平均周期图法）

NFFT = 2^16;
window_len = min(NFFT, 2^14);

signals = {s_rc, s_gbpsk, s_gmsk};
names   = {'RC-BPSK (\alpha=0.35)', 'Gaussian-BPSK (BT=0.3)', 'GMSK (BT=0.3)'};
colors  = {'b', 'g', 'r'};

psd_all = cell(1, 3);
f_all   = cell(1, 3);

for k = 1:3
    sig = signals{k};
    [pxx, f] = pwelch(sig, hamming(window_len), window_len/2, NFFT, Fs, 'twosided');
    
    % 双边谱中心化到 0 频
    pxx_shifted = fftshift(pxx);
    f_shifted = f - Fs/2;
    
    psd_all{k} = pxx_shifted;
    f_all{k}   = f_shifted;
end

%% ======================== 绘制 PSD 对比图 ========================
figure('Name', '三种方案 PSD 对比', 'Position', [50 50 1400 800]);

% --- 顶行：三个独立子图 ---
for k = 1:3
    subplot(2, 3, k);
    f_norm = f_all{k} / Rb;
    psd_dB = 10*log10(psd_all{k} / max(psd_all{k}));
    
    plot(f_norm, psd_dB, colors{k}, 'LineWidth', 1.5);
    xlabel('f / R_b （归一化频率）');
    ylabel('PSD [dB] （相对峰值）');
    title(names{k}, 'FontSize', 10);
    xlim([-3 3]); ylim([-80 5]);
    grid on;
    
    % -20 dB 参考线
    hold on;
    xl = xlim;
    line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
    text(2, -17, '-20 dB', 'Color', 'r', 'FontSize', 9);
end

% --- 底行：三条曲线叠加对比 ---
subplot(2, 3, [4 5 6]);
for k = 1:3
    f_norm = f_all{k} / Rb;
    psd_dB = 10*log10(psd_all{k} / max(psd_all{k}));
    plot(f_norm, psd_dB, colors{k}, 'LineWidth', 1.5); hold on;
end
xlabel('f / R_b （归一化频率）');
ylabel('PSD [dB] （相对峰值）');
xlim([-3 3]); ylim([-80 5]);
xl = xlim;
line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
text(2.7, -17, '-20 dB', 'Color', 'r', 'FontSize', 9);
legend(names, 'Location', 'northeast');
grid on;

% 图题在图下方
add_caption_below(gca, '三种调制方案功率谱密度对比');

%% ======================== 三个指标的精确计算 ========================

fprintf('\n');
fprintf('================================================================\n');
fprintf('  三种调制方案频谱特性量化对比\n');
fprintf('================================================================\n\n');

% 准备表格数据存储
results_table = cell(3, 5);  % [name, BW20, BW40, BW60, eff]

for k = 1:3
    f = f_all{k};
    psd = psd_all{k};
    
    fprintf('--- %s ---\n', names{k});
    
    % --- 99% 功率带宽 ---
    df = f(2) - f(1);
    P_total = sum(psd) * df;
    
    center_idx = find(f >= 0, 1, 'first');
    P_cum = psd(center_idx) * df;
    bw_idx = 0;
    for m = 1:center_idx-1
        P_cum = P_cum + psd(center_idx + m) * df + psd(center_idx - m) * df;
        if P_cum >= 0.99 * P_total
            bw_idx = m;
            break;
        end
    end
    bw_99_Hz = 2 * f(center_idx + bw_idx);
    bw_99_norm = bw_99_Hz / Rb;
    fprintf('  99%%功率带宽 = %.4f × R_b (双边)\n', bw_99_norm);
    
    % --- 首旁瓣电平 ---
    psd_dB = 10*log10(psd / max(psd));
    pos_idx = f > 0;
    f_pos = f(pos_idx);
    psd_pos = psd(pos_idx);
    psd_pos_dB = psd_dB(pos_idx);
    
    main_lobe_end = find(psd_pos_dB < -10, 1, 'first');
    sidelobe_str = '无显著旁瓣';  % 默认
    
    if ~isempty(main_lobe_end)
        psd_after = psd_pos(main_lobe_end:end);
        f_after = f_pos(main_lobe_end:end);
        
        local_maxima = [];
        for m = 2:length(psd_after)-1
            if psd_after(m) > psd_after(m-1) && psd_after(m) > psd_after(m+1)
                local_maxima = [local_maxima, m];
            end
        end
        
        if ~isempty(local_maxima)
            first_sidelobe_val = psd_after(local_maxima(1));
            first_sidelobe_dB = 10*log10(first_sidelobe_val / max(psd));
            first_sidelobe_freq = f_after(local_maxima(1)) / Rb;
            sidelobe_str = sprintf('%.1f dB (f/R_b = %.2f)', ...
                                   first_sidelobe_dB, first_sidelobe_freq);
            fprintf('  首旁瓣电平 = %s\n', sidelobe_str);
        else
            fprintf('  首旁瓣电平 = 无显著旁瓣（PSD 单调下降）\n');
        end
    end
    
    % --- 20 / 40 / 60 dB 带宽 ---
    bw_dB_norm = nan(1, 3);  % 存储 20/40/60 dB 带宽
    dB_levels = [-20, -40, -60];
    
    for kk = 1:3
        idx = find(psd_pos_dB < dB_levels(kk), 1, 'first');
        if ~isempty(idx)
            bw_dB_norm(kk) = 2 * f_pos(idx) / Rb;
            fprintf('  %d dB 带宽 = %.4f × R_b (双边)\n', ...
                    -dB_levels(kk), bw_dB_norm(kk));
        else
            fprintf('  %d dB 带宽 = 超出分析范围\n', -dB_levels(kk));
        end
    end
    
    % --- 频谱效率 ---
    spectral_eff = Rb / (bw_99_Hz/2);
    fprintf('  频谱效率 = %.4f bit/s/Hz（基于单边 99%% 带宽）\n', spectral_eff);
    
    % 存入表格
    results_table{k, 1} = names{k};
    results_table{k, 2} = bw_dB_norm(1);  % 20 dB
    results_table{k, 3} = bw_dB_norm(2);  % 40 dB
    results_table{k, 4} = bw_dB_norm(3);  % 60 dB
    results_table{k, 5} = spectral_eff;
    
    fprintf('\n');
end

%% ======================== 表 6-1 汇总（论文直接用） ========================
fprintf('================================================================\n');
fprintf('  表 6-1 数据（论文直接复制）\n');
fprintf('================================================================\n');
fprintf('%-22s | %-10s | %-10s | %-10s | %-10s\n', ...
        '调制方案', '20dB/Rb', '40dB/Rb', '60dB/Rb', '频谱效率');
fprintf('%s-+-%s-+-%s-+-%s-+-%s\n', ...
        repmat('-', 1, 22), repmat('-', 1, 10), repmat('-', 1, 10), ...
        repmat('-', 1, 10), repmat('-', 1, 10));
for k = 1:3
    bw20 = results_table{k, 2};
    bw40 = results_table{k, 3};
    bw60 = results_table{k, 4};
    
    bw20_str = num2str_or_dash(bw20);
    bw40_str = num2str_or_dash(bw40);
    bw60_str = num2str_or_dash(bw60);
    
    fprintf('%-22s | %-10s | %-10s | %-10s | %-10.3f\n', ...
            results_table{k, 1}, bw20_str, bw40_str, bw60_str, ...
            results_table{k, 5});
end
fprintf('\n');

fprintf('程序运行完毕。请检查生成的 figure。\n');

%% ======================== 辅助函数 ========================
function s = num2str_or_dash(x)
    if isnan(x)
        s = '> 范围';
    else
        s = sprintf('%.3f', x);
    end
end