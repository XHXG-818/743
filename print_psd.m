%% =====================================================================
%% 四种调制方案的频谱特性量化对比 —— 完整仿真验证
%% =====================================================================
%% 本脚本测量四个频谱指标：
%%   1. 99%功率带宽 (99% Power Bandwidth)
%%   2. 首旁瓣电平 (First Sidelobe Level)
%%   3. 20dB带宽 (20dB Bandwidth)
%%   4. 信道间保护带需求 (Guard Band Requirement) —— 定性评估
%%
%% 对比的四种调制方案：
%%   (a) 矩形脉冲BPSK（无脉冲成型，直接NRZ矩形脉冲）
%%   (b) RC-BPSK (α=0.35，升余弦脉冲成型)
%%   (c) Gaussian-BPSK (BT=0.3，高斯脉冲成型，幅度域)
%%   (d) GMSK (BT=0.3，高斯脉冲成型，频率域 + 相位积分 + exp(jφ))
%%
%% 作者注：所有信号使用相同的比特流、相同的比特率、相同的采样率，
%%         确保控制变量的一致性。
%% =====================================================================

clear all; close all; clc;

%% ======================== 参数设置 ========================
Rb   = 1e6;            % 比特率 [bps]（选1 Mbps方便归一化，结论与Rb无关）
Tb   = 1/Rb;           % 比特周期 [s]
sps  = 32;             % 每符号采样点数（用32保证频谱分辨率足够高）
Fs   = Rb * sps;       % 采样率 [Hz]
Ts   = 1/Fs;           % 采样间隔 [s]

% 滤波器参数
BT     = 0.3;          % 高斯滤波器 BT积（GSM标准值）
span_g = 4;            % 高斯滤波器截断长度 [符号周期],也就是只保留了 4T_b 长度
alpha  = 0.35;         % 升余弦滤波器滚降系数
span_rc = 16;           % 升余弦滤波器截断长度 [符号周期],也就是只保留了 6T_b 长度

% 仿真参数
nBits = 100000;        % 比特数（越多PSD估计越平滑） 
rng(42);               % 固定随机种子，确保可复现
bits = randi([0 1], 1, nBits);
nrz  = 1 - 2*bits;     % NRZ映射：0→+1, 1→-1
%% ======================== 四种信号生成 ========================

% ----- (a) 矩形脉冲BPSK -----
% 最原始的BPSK：每个符号就是一个持续Tb秒的矩形脉冲，幅度±1
% 频谱是 sinc^2 形状，旁瓣衰减极慢
s_rect = kron(nrz, ones(1, sps));  % 零阶保持 = 矩形脉冲
s_rect = s_rect / std(s_rect);     % 功率归一化

% ----- (b) RC-BPSK (α=0.35) -----
% 这里使用根升余弦(RRC)滤波器进行发送端脉冲成形。
% 注意：
% 1) 若观察空口中实际发射信号的频谱，应使用 RRC；
% 2) 若观察发送端与接收端匹配滤波器级联后的整体频谱，
%    则等效响应为 RC（因为 RRC * RRC = RC）。
% 这里我们关注空口发送信号的频谱，因此使用 RRC。
rrc_filt = rcosdesign(alpha, span_rc, sps, 'sqrt');  %生成根升余弦滤波器 RRC
tx_up_rc = upsample(nrz, sps);               % 插零上采样，生成的是类似于1 0 0 0 -1 0 0 0这种
s_rc = conv(tx_up_rc, rrc_filt, 'same');      % RRC脉冲成型
s_rc = s_rc / std(s_rc);                      % 功率归一化

% ----- (c) Gaussian-BPSK (BT=0.3) -----
% 高斯滤波器作用于【幅度域】
% 比特流 → 插零上采样 → 高斯脉冲成型 → 输出I路信号（Q路=0）
% 这是线性调制，频谱 = 高斯脉冲频谱 × 数据PSD
gfilt = gaussdesign(BT, span_g, sps);         % MATLAB内置高斯FIR滤波器
gfilt = gfilt / max(gfilt);                   % 峰值归一化
tx_up_g = upsample(nrz, sps);                 % 插零上采样
s_gbpsk = conv(tx_up_g, gfilt, 'same');       % 高斯脉冲成型（幅度域）
s_gbpsk = s_gbpsk / std(s_gbpsk);             % 功率归一化

% ----- (d) GMSK (BT=0.3) -----
% 高斯滤波器作用于【频率域】
% 比特流 → 零阶保持上采样 → 高斯频率脉冲成型 → 累加积分得相位
% → exp(j·phase) 得恒包络复信号
% 这是非线性调制（CPM），频谱由非线性FM过程决定
nrz_up = kron(nrz, ones(1, sps));             % 零阶保持（GMSK用kron，不是upsample！）生成的是类似于1 1 1 1 -1 -1 -1 -1这种
gfilt_gmsk = gaussdesign(BT, span_g, sps);
K_gmsk = (pi/2) / sum(gfilt_gmsk);            % 归一化：保证调制指数h=0.5
%   pi/2 / sum(gfilt) 的含义：
%   MSK要求一个"+1"比特在一个符号周期内产生总相位偏移 = π/2
%   sum(gfilt_gmsk) 是滤波器冲激响应的积分（离散近似）
%   乘以K后，对全"+1"输入累加sps个点，相位增量恰好 = π/2
gfilt_gmsk = K_gmsk * gfilt_gmsk;

freq_shaped = conv(nrz_up, gfilt_gmsk, 'same'); % 高斯频率脉冲成型
phase = cumsum(freq_shaped) / sps;               % 相位 = 频率的时间积分
s_gmsk = exp(1j * phase);                        % 恒包络复信号
s_gmsk = s_gmsk / std(abs(s_gmsk));              % 功率归一化

fprintf('信号生成完毕。各信号长度：\n');
fprintf('  矩形BPSK: %d samples\n', length(s_rect));
fprintf('  RC-BPSK:   %d samples\n', length(s_rc));
fprintf('  G-BPSK:    %d samples\n', length(s_gbpsk));
fprintf('  GMSK:      %d samples\n', length(s_gmsk));

%% ======================== PSD估计 ========================
% 使用Welch方法（分段平均周期图法）估计功率谱密度
% Welch比单次FFT更稳定，减少随机波动

NFFT = 2^16;  % FFT点数（越大频率分辨率越高）
window_len = min(NFFT, 2^14);  % Welch窗长度

signals = {s_rect, s_rc, s_gbpsk, s_gmsk};
names   = {'矩形脉冲BPSK', 'RC-BPSK (\alpha=0.35)', ...
           'Gaussian-BPSK (BT=0.3)', 'GMSK (BT=0.3)'};
colors  = {'k', 'b', 'g', 'r'};

% 存储各信号的PSD和频率轴
psd_all = cell(1, 4);
f_all   = cell(1, 4);

for k = 1:4
    sig = signals{k};
    [pxx, f] = pwelch(sig, hamming(window_len), window_len/2, NFFT, Fs, 'twosided');
    
    % 将双边谱转为以0频为中心
    % pwelch 'twosided' 返回 [0, Fs) 的频率
    % 需要 fftshift 使频率轴变为 [-Fs/2, Fs/2)
    pxx_shifted = fftshift(pxx);
    f_shifted = f - Fs/2;  % 中心化频率轴
    
    psd_all{k} = pxx_shifted;
    f_all{k}   = f_shifted;
end

%% ======================== 绘制PSD总图 ========================
figure('Name', 'PSD对比总图', 'Position', [50 50 1400 900]);

% 上半部分：四个独立子图
for k = 1:4
    subplot(2, 4, k);
    f_norm = f_all{k} / Rb;  % 归一化频率 f/Rb
    psd_dB = 10*log10(psd_all{k} / max(psd_all{k}));  % 相对于峰值的dB
    
    plot(f_norm, psd_dB, colors{k}, 'LineWidth', 1.5);
    xlabel('f / R_b （归一化频率）');
    ylabel('PSD [dB]（相对峰值）');
    title(names{k}, 'FontSize', 10);
    xlim([-5 5]); ylim([-80 5]);
    grid on;
    
    % 画20dB参考线
    hold on;
    xl = xlim;line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
    text(3.5, -18, '-20dB', 'Color', 'r', 'FontSize', 8);
end

% 下半部分：四条曲线叠加对比
subplot(2, 4, [5 6 7 8]);
for k = 1:4
    f_norm = f_all{k} / Rb;
    psd_dB = 10*log10(psd_all{k} / max(psd_all{k}));
    plot(f_norm, psd_dB, colors{k}, 'LineWidth', 1.5); hold on;
end
xlabel('f / R_b （归一化频率）');
ylabel('PSD [dB]（相对峰值）');
title('四种调制方案PSD叠加对比');
xlim([-5 5]); ylim([-80 5]);
xl = xlim;line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
legend(names, 'Location', 'northeast');
grid on;

%% ======================== 四个指标的精确计算 ========================

fprintf('\n');
fprintf('================================================================\n');
fprintf('  四种调制方案频谱特性量化对比\n');
fprintf('================================================================\n\n');

for k = 1:4
    f = f_all{k};
    psd = psd_all{k};
    
    fprintf('--- %s ---\n', names{k});
    
    % ============================================================
    % 指标1：99%功率带宽 (99% Occupied Bandwidth, OBW)
    % ============================================================
    % 定义：包含总信号功率99%的最小连续频带的宽度
    % 计算方法：
    %   1. 对PSD在全频率范围上积分，得到总功率 P_total
    %   2. 从频谱中心(f=0)向两侧对称扩展，直到积分面积 = 0.99 * P_total
    %   3. 此时两侧边界之间的频率范围就是99%功率带宽
    % 物理意义：衡量信号"绝大部分能量"占了多宽的频带
    %   99%带宽越窄 → 信号越集中 → 需要的信道带宽越小 → 频谱效率越高
    
    df = f(2) - f(1);  % 频率分辨率 [Hz]
    P_total = sum(psd) * df;  % 总功率（PSD对频率积分）
    
    % 从中心向外扩展
    center_idx = find(f >= 0, 1, 'first');  % f=0的索引
    P_cum = psd(center_idx) * df;  % 从中心开始累加
    bw_idx = 0;
    for m = 1:center_idx-1
        % 对称地加入正频率和负频率的功率
        P_cum = P_cum + psd(center_idx + m) * df + psd(center_idx - m) * df;
        if P_cum >= 0.99 * P_total
            bw_idx = m;
            break;
        end
    end
    bw_99_Hz = 2 * f(center_idx + bw_idx);  % 双边带宽 [Hz]
    bw_99_norm = bw_99_Hz / Rb;              % 归一化（以Rb为单位）
    
    fprintf('  99%%功率带宽 = %.4f kHz = %.4f × Rb (双边)\n', bw_99_Hz/1e3, bw_99_norm);
    
    % ============================================================
    % 指标2：首旁瓣电平 (First Sidelobe Level)
    % ============================================================
    % 定义：PSD中第一个旁瓣的峰值相对于主瓣峰值的dB差
    % 计算方法：
    %   1. 找到PSD的主瓣峰值位置
    %   2. 找到主瓣右侧的第一个局部最小值（主瓣与首旁瓣之间的谷底）
    %   3. 在谷底右侧找到第一个局部最大值 → 这就是首旁瓣峰值
    %   4. 首旁瓣电平 = 10·log10(首旁瓣峰值 / 主瓣峰值) [dB]
    % 物理意义：衡量信号在主信道之外的"能量泄漏"强度
    %   -13 dB 意味着首旁瓣的功率是主瓣的1/20
    %   -30 dB 意味着首旁瓣的功率是主瓣的1/1000
    %   "无旁瓣"（高斯衰减）意味着PSD单调下降，没有局部最大值
    %   旁瓣越低 → 对相邻信道的干扰越小 → 在FHSS中越友好
    
    psd_dB = 10*log10(psd / max(psd));
    
    % 只看正频率部分
    pos_idx = f > 0;
    f_pos = f(pos_idx);
    psd_pos = psd(pos_idx);
    psd_pos_dB = psd_dB(pos_idx);
    
    % 寻找旁瓣：PSD的局部最大值（排除主瓣本身）
    % 先找到主瓣右边界（PSD第一次降到峰值以下10dB的位置）
    main_lobe_end = find(psd_pos_dB < -10, 1, 'first');
    
    if ~isempty(main_lobe_end)
        % 在主瓣之后寻找局部最大值
        psd_after = psd_pos(main_lobe_end:end);
        f_after = f_pos(main_lobe_end:end);
        
        % 寻找局部最大值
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
            fprintf('  首旁瓣电平 = %.1f dB（位于 f/Rb = %.2f）\n', ...
                    first_sidelobe_dB, first_sidelobe_freq);
        else
            fprintf('  首旁瓣电平 = 无旁瓣（PSD在主瓣后单调下降，高斯衰减特性）\n');
        end
    else
        fprintf('  首旁瓣电平 = 无法确定（主瓣过宽）\n');
    end
    
    % ============================================================
    % 指标3：20dB带宽 (20dB Bandwidth)
    % ============================================================
    % 定义：PSD从峰值下降20dB时对应的频率范围（双边）
    % 计算方法：
    %   从PSD峰值位置（通常在f=0）向正频率方向扫描，
    %   找到PSD第一次降到 (峰值 - 20dB) 以下的频率点 f_20dB
    %   20dB带宽 = 2 × f_20dB（双边）
    % 物理意义：比99%带宽更严格的频谱占用度量
    %   20dB ≈ 功率衰减到峰值的1/100
    %   在FHSS系统设计中，20dB带宽是决定信道间距的关键参数：
    %   如果信道间距 ≥ 20dB带宽，则相邻信道的干扰至少低于信号20dB
    %   这个指标比99%功率带宽更"工程化"，因为它直接关联到邻道抑制
    
    f_20dB_idx = find(psd_pos_dB < -20, 1, 'first');
    if ~isempty(f_20dB_idx)
        bw_20dB_Hz = 2 * f_pos(f_20dB_idx);
        bw_20dB_norm = bw_20dB_Hz / Rb;
        fprintf('  20dB带宽 = %.4f kHz = %.4f × Rb (双边)\n', bw_20dB_Hz/1e3, bw_20dB_norm);
    else
        fprintf('  20dB带宽 = 超出分析范围\n');
    end
    
    % ============================================================
    % 指标4：信道间保护带需求 (Guard Band Requirement)
    % ============================================================
    % 定义：为了将邻道干扰控制在可接受水平（通常-30dB以下），
    %       两个相邻FHSS信道中心频率之间需要留出的额外频率间隔
    % 这是一个定性指标，由以下因素综合决定：
    %   - 旁瓣衰减速度（sinc型 ~1/f 衰减 vs 高斯型指数衰减）
    %   - 20dB带宽与99%带宽的差距（差距越大 → 旁瓣越"肥" → 保护带越大）
    %   - 是否有"旁瓣振荡"（有旁瓣意味着远离主瓣处仍有能量突起）
    % 量化方法：计算-30dB带宽与主瓣带宽的差值
    
    f_30dB_idx = find(psd_pos_dB < -30, 1, 'first');
    if ~isempty(f_30dB_idx)
        bw_30dB_Hz = 2 * f_pos(f_30dB_idx);
        bw_30dB_norm = bw_30dB_Hz / Rb;
        guard_band = (bw_30dB_norm - bw_20dB_norm) / 2;  % 单边保护带
        fprintf('  30dB带宽 = %.4f × Rb → 单边保护带需求 ≈ %.3f × Rb\n', ...
                bw_30dB_norm, guard_band);
    else
        fprintf('  30dB带宽 = 超出分析范围\n');
    end
    
    % 频谱效率
    spectral_eff = Rb / (bw_99_Hz/2);  % bit/s/Hz（使用单边99%带宽）
    fprintf('  频谱效率 = %.4f bit/s/Hz（基于单边99%%带宽）\n', spectral_eff);
    
    fprintf('\n');
end

%% ======================== 汇总表格 ========================
fprintf('================================================================\n');
fprintf('  汇总对比表\n');
fprintf('================================================================\n');
fprintf('%-22s | %12s | %12s | %12s | %s\n', ...
        '调制方案', '99%%带宽/Rb', '首旁瓣[dB]', '20dB带宽/Rb', '保护带评估');
fprintf('%-22s-+-%12s-+-%12s-+-%12s-+-%s\n', ...
        '----------------------', '------------', '------------', '------------', '----------');

%% ======================== 补充：PSD旁瓣放大图 ========================
% 为了清楚看到旁瓣的有无和衰减速度

figure('Name', '旁瓣细节放大', 'Position', [50 50 1200 500]);

subplot(1,2,1);
% 矩形BPSK和RC-BPSK的旁瓣对比（有旁瓣的两个）
f_norm_rect = f_all{1}/Rb;
psd_dB_rect = 10*log10(psd_all{1}/max(psd_all{1}));
f_norm_rc = f_all{2}/Rb;
psd_dB_rc = 10*log10(psd_all{2}/max(psd_all{2}));

plot(f_norm_rect, psd_dB_rect, 'k-', 'LineWidth', 1.5); hold on;
plot(f_norm_rc, psd_dB_rc, 'b-', 'LineWidth', 1.5);
xlabel('f / R_b'); ylabel('PSD [dB]');
title('有旁瓣的调制方案');
xlim([0 5]); ylim([-60 5]);
xl = xlim;line(xl, [-13.2 -13.2], 'Color', 'k', 'LineStyle', ':', 'LineWidth', 1);text(2.2, -11.5, '首旁瓣 -13.2dB (矩形BPSK理论值)', 'Color', 'k');
xl = xlim;line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);text(4.0, -18.5, '-20dB', 'Color', 'r');
legend('矩形BPSK', 'RC-BPSK', 'Location', 'northeast');
grid on;

subplot(1,2,2);
% Gaussian-BPSK和GMSK的旁瓣对比（无旁瓣/极低旁瓣的两个）
f_norm_gb = f_all{3}/Rb;
psd_dB_gb = 10*log10(psd_all{3}/max(psd_all{3}));
f_norm_gmsk = f_all{4}/Rb;
psd_dB_gmsk = 10*log10(psd_all{4}/max(psd_all{4}));

plot(f_norm_gb, psd_dB_gb, 'g-', 'LineWidth', 1.5); hold on;
plot(f_norm_gmsk, psd_dB_gmsk, 'r-', 'LineWidth', 1.5);
xlabel('f / R_b'); ylabel('PSD [dB]');
title('无旁瓣/极低旁瓣的调制方案');
xlim([0 3]); ylim([-80 5]);
xl = xlim;line(xl, [-20 -20], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);text(2.2, -18.5, '-20dB', 'Color', 'r');
legend('Gaussian-BPSK', 'GMSK', 'Location', 'northeast');
grid on;
% 注意观察：
% Gaussian-BPSK 的主瓣顶部更尖（高斯衰减更陡）
% GMSK 在主瓣两侧有轻微的"肩膀"（spectral regrowth，FM非线性导致）
%   → 但整体能量更集中（99%带宽更窄）

fprintf('\n程序运行完毕。请检查生成的figure。\n');
