function dpcr_rain_with_traces()

clc; close all;

%% ---------- 全局设置 ----------
N       = 20000;    % dPCR微孔数量
lambda  = 0.6;      % 泊松参数
CYCLES  = 40; 
E0      = 1.00;     % 初始效率（0~1 制，100%效率对应 1.00）
rng(2025);

E_levels = [0.99 0.95:-0.05:0.05];
nEff  = numel(E_levels);
Umax  = max(E_levels);
Umin  = min(E_levels);

%% ---------- Ct、U 参考值的标定 ----------
Ct_ref = 19.13;    
U_ref  = 0.5;      

%% ---------- 读取 qPCR curve 模板 ----------
csv_file = '20-6.csv';  % 调整该程序路径下的对应的用户文件
[T_template, ~] = load_pmt_template(csv_file, CYCLES);

nVec = 1:CYCLES;
Fthr = interp1(nVec, T_template, Ct_ref, 'pchip', 'extrap');
Fthr = min(max(Fthr, 0.05), 0.95); 
fprintf('固定荧光阈值 Fthr = %.4f \n', Fthr);

%% ---------- shared_params.csv 的中心参数（调整为输入 qPCR curve 模板的EDMM参数） ----------
a_max_mu = 0.980;
a_min_mu = 0.250;
eta_mu   = 1.000;
n50_mu   = 21.000;
w_mu     = 7.5;

%% ---------- 孔间异质性EDMM参数抖动 ----------
jitter.a_max_cv = 0.03;
jitter.a_min_cv = 0.05;
jitter.eta_cv   = 0.15;
jitter.n50_sd   = 1.5;
jitter.w_cv     = 0.20;


neg_center = 0.10;
neg_sigma  = 0.03;

sigma_pos_high  = 0.03;
sigma_pos_low   = 0.20;

mech_weight = 0.5;

k_guard = 3.5;
pos_center_floor = 0.37;

tailLen = 5;
tailLen = min(tailLen, CYCLES);


U_ref_NT = Umax;
[~, E_ref_NT] = build_aE_single(E0, U_ref_NT, ...
    a_max_mu, a_min_mu, eta_mu, n50_mu, w_mu, CYCLES);

G_ref = exp(sum(log(1 + E_ref_NT)));
NT     = G_ref * 0.70;


%% ---------- 孔间随机参数 ----------
[a_max_i, a_min_i, eta_i, n50_i, w_i] = ...
    sample_a_params(N, a_max_mu, a_min_mu, eta_mu, n50_mu, w_mu, jitter);

%% ---------- 初始分子数：Poisson(lambda) ----------
n0_all  = poissrnd(lambda, [1, N]);
neg_all = (n0_all == 0);
pos_all = ~neg_all;

%% ---------- 泊松信息（理论+实测） ----------
kMaxShow = 12;
kShowMax = min(kMaxShow, max(n0_all));
kList = 0:kShowMax;

P_theory_list = exp(-lambda) .* (lambda.^kList) ./ arrayfun(@factorial, kList);
P_tail_theory = max(0, 1 - sum(P_theory_list));

count_emp_list = zeros(size(kList));
for kk = 1:numel(kList)
    count_emp_list(kk) = sum(n0_all == kList(kk));
end
count_tail_emp = sum(n0_all >= (kShowMax+1));

frac_emp_list  = count_emp_list / N;
frac_tail_emp  = count_tail_emp / N;

P_theory_perWell = zeros(N,1);
count_emp_perWell = zeros(N,1);
frac_emp_perWell = zeros(N,1);

for i = 1:N
    k = n0_all(i);
    if k <= kShowMax
        P_theory_perWell(i)  = P_theory_list(k+1);
        count_emp_perWell(i) = count_emp_list(k+1);
        frac_emp_perWell(i)  = frac_emp_list(k+1);
    else
        P_theory_perWell(i)  = P_tail_theory;
        count_emp_perWell(i) = count_tail_emp;
        frac_emp_perWell(i)  = frac_tail_emp;
    end
end

%% ---------- 图像与输出目录 ----------
nRow = 4; nCol = 5;
edges = 0:0.01:1;

outdir = fullfile(pwd, 'dpcr_traces_outputs');
try
    if ~exist(outdir,'dir'), mkdir(outdir); end
    testfile = fullfile(outdir, ['__write_test_' char(java.util.UUID.randomUUID) '.tmp']);
    fid = fopen(testfile,'w'); assert(fid>0);
    fprintf(fid,'test'); fclose(fid); delete(testfile);
catch
    outdir = fullfile(tempdir, 'dpcr_traces_outputs');
    if ~exist(outdir,'dir'), mkdir(outdir); end
    fprintf(2,'当前目录无写权限，已切换输出到: %s\n', outdir);
end

figScatter = figure('Name','Rain patterns (Endpoint F_{norm})', 'Position',[50,50,1200,800]);
tl1 = tiledlayout(figScatter, nRow, nCol, 'TileSpacing','compact', 'Padding','compact');
axScatter = gobjects(1, nEff);

figHist = figure('Name','Histograms (Endpoint F_{norm})', 'Position',[50,50,1200,800]);
tl2 = tiledlayout(figHist, nRow, nCol, 'TileSpacing','compact', 'Padding','compact');
axHist = gobjects(1, nEff);
h1_first=[]; h2_first=[];

%% ============================================================
%% 主循环
%% ============================================================
for idxE = 1:nEff
    U = E_levels(idxE);

    U_break = 0.40;
    p_accel = 2.5;

    sigma_break = interp1([Umax Umin], [sigma_pos_high sigma_pos_low], U_break, 'linear','extrap');
    if U >= U_break
        sigma_pos = interp1([Umax U_break], [sigma_pos_high sigma_break], U, 'linear','extrap');
    else
        t = (U_break - U) / (U_break - Umin);
        sigma_pos = sigma_break + (sigma_pos_low - sigma_break) * (t^p_accel);
    end
    sigma_pos = min(max(sigma_pos, sigma_pos_high), sigma_pos_low);

    pos_center = 1 - k_guard * sigma_pos;
    pos_center = max(pos_center, pos_center_floor);

    fprintf('\n=== U=%.2f, sigma_pos=%.3f, pos_center=%.3f ===\n', U, sigma_pos, pos_center);

    [~, E_mat] = build_aE_multi(E0, U, a_max_i, a_min_i, eta_i, n50_i, w_i, CYCLES);

    % 扩增轨迹 X_n
    X_mat = zeros(CYCLES, N);
    X_mat(1,:) = n0_all .* (1 + E_mat(1,:));
    for n = 2:CYCLES
        X_mat(n,:) = X_mat(n-1,:) .* (1 + E_mat(n,:));
    end
    n_end = X_mat(end,:);

    %% ---------- 物理端点 ----------
    F_end_phys = zeros(1,N);

    F_end_phys(neg_all) = neg_center + neg_sigma * randn(1, sum(neg_all));
    F_end_phys(neg_all) = max(F_end_phys(neg_all), 0);

    idx_pos = find(pos_all);
    if ~isempty(idx_pos)
        logX = log10(max(n_end(idx_pos), 1));
        if std(logX) > 0
            z_mech = (logX - mean(logX)) / std(logX);
        else
            z_mech = zeros(size(logX));
        end
        noise = randn(size(z_mech));
        F_pos_phys = pos_center + sigma_pos * (mech_weight*z_mech + (1-mech_weight)*noise);
        F_pos_phys = max(F_pos_phys, 0);
        F_end_phys(idx_pos) = F_pos_phys;
    end

    %% ---------- 每面板归一化 ----------
    if any(pos_all)
        denom = max(F_end_phys(pos_all));
        if denom<=0, denom=1; end
    else
        denom=1;
    end
    F_norm_end = max(F_end_phys/denom, 0);

    if any(pos_all)
        idx_pos2 = find(pos_all);
        [~, imax] = max(F_norm_end(idx_pos2));
        F_norm_end(idx_pos2(imax)) = 1.0;
    end
    F_norm_end = min(F_norm_end, 1);

    %% =========================================================
    % 过程曲线：PMT 模板 + Ct shift（固定荧光阈值） + endpoint 缩放
    
    % 1) 定义“固定阈值对应的 Ct_1(U)”（n0=1 的平均 Ct）
    Ct1_U = Ct_ref * log(1 + U_ref) / log(1 + U);

    % 2) 每孔 Ct_i：由 n0 提前项 + 孔间 Ct 抖动
  
    ct_sd_high = 0.25;    
    ct_sd_low  = 2.50;    
    ct_sd = interp1([Umax Umin], [ct_sd_high ct_sd_low], U, 'linear','extrap');
    ct_sd = max(ct_sd, 0.05);

    Ct_i = ones(N,1) * (CYCLES-1);   
    for ii = 1:N
        if pos_all(ii)
            n0 = n0_all(ii);
            Ct_det = Ct1_U - log(max(n0,1)) / log(1 + U);
            Ct_i(ii) = Ct_det + ct_sd*randn;
        end
    end
    Ct_i = min(max(Ct_i, 1), CYCLES-1);  

    % 3) 模板横移
    shift_i = Ct_i - Ct_ref;  

    % 4) 纵向变换
    F_traces_out = zeros(N, CYCLES);
    for ii = 1:N
        bg = neg_center + neg_sigma*randn;
        bg = min(max(bg, 0), 0.30);

        if neg_all(ii)
            
            drift = 0.0005 * (1:CYCLES);
            F_traces_out(ii,:) = min(max(bg + drift, 0), 1);
        else
            xq = nVec - shift_i(ii);
            Tshift = interp1(nVec, T_template, xq, 'pchip', 'extrap');
            Tshift = min(max(Tshift, 0), 1);

            Tend = Tshift(end);
            if Tend <= 0, Tend = 1; end

            F_traces_out(ii,:) = bg + (F_norm_end(ii) - bg) * (Tshift / Tend);
        end
    end

    F_traces_out = min(max(F_traces_out,0),1);

    idx = find(pos_all);
    delta = F_norm_end(idx).' - F_traces_out(idx, end);
    startC = CYCLES - tailLen + 1;

    for c = startC:CYCLES
        alpha = (c - startC + 1) / tailLen;
        F_traces_out(idx, c) = F_traces_out(idx, c) + alpha .* delta;
    end

    F_traces_out = min(max(F_traces_out, 0), 1);
    F_traces_out(idx, end) = F_norm_end(idx);

    %% ---------- 图 1：雨滴图 ----------
    figure(figScatter);
    axScatter(idxE) = nexttile(tl1);
    x = 1:N;
    plot(x(neg_all), F_norm_end(neg_all), '.', 'Color',[0.6 0.6 0.6], 'MarkerSize',3); hold on;
    plot(x(pos_all), F_norm_end(pos_all), '.', 'Color',[0 0.45 1],   'MarkerSize',3);
    ylim([0 1]); xlim([1 N]); grid on;
    ylabel('Endpoint F_{norm}'); xlabel('Partition number');
    title(sprintf('U = %.2f', U));

    %% ---------- 图 2：直方图 ----------
    figure(figHist);
    axHist(idxE) = nexttile(tl2);
    h1 = histogram(F_norm_end(neg_all), 'BinEdges',edges, ...
        'FaceColor',[0.7 0.7 0.7], 'EdgeColor','none'); hold on;
    h2 = histogram(F_norm_end(pos_all), 'BinEdges',edges, ...
        'FaceColor',[0 0.45 1], 'EdgeColor','none', 'FaceAlpha',0.6);
    xlim([0 1]); grid on;
    xlabel('Endpoint F_{norm}'); ylabel('Counts');
    title(sprintf('U = %.2f', U));
    if idxE==1, h1_first=h1; h2_first=h2; end

    %% ---------- CSV 输出 ----------
    PartID = (1:N).';
    n0_col = n0_all(:);

    T_out = table;
    T_out.Partition = PartID;
    T_out.n0 = n0_col;
    T_out.Poisson_P_theory_n0   = P_theory_perWell;
    T_out.Poisson_emp_count_n0  = count_emp_perWell;
    T_out.Poisson_emp_frac_n0   = frac_emp_perWell;

    for c = 1:CYCLES
        T_out.(sprintf('F%d',c)) = F_traces_out(:,c);
    end

    Ustr = strrep(sprintf('%.2f', U), '.', 'p');
    fname_csv = fullfile(outdir, ['traces_E', Ustr, '.csv']);
    writetable(T_out, fname_csv);

    fprintf('  -> 已保存表格到: %s\n', fname_csv);

    if abs(U - U_ref) < 1e-9
        Ct_check = nan(sum(pos_all),1);
        idp = find(pos_all);
        for k=1:numel(idp)
            ii = idp(k);
            idxc = find(F_traces_out(ii,:) >= Fthr, 1, 'first');
            if ~isempty(idxc), Ct_check(k)=idxc; end
        end
        fprintf('  [Check U=%.2f] Ct(mean±sd) ≈ %.2f ± %.2f (cycles)\n', ...
            U, mean(Ct_check,'omitnan'), std(Ct_check,'omitnan'));
    end
end

%% ---------- 全局 legend ----------
figure(figScatter);
lg1 = legend(axScatter(1), {'n_0=0 (negative)','n_0>0 (positive)'}, ...
    'Orientation','horizontal','FontSize',8,'Box','off');
lg1.Layout.Tile = 'north';

figure(figHist);
lg2 = legend([h1_first h2_first], {'n_0=0 (negative)','n_0>0 (positive)'}, ...
    'Orientation','horizontal','FontSize',8,'Box','off');
lg2.Layout.Tile = 'north';

fprintf('\n=== Done. CSV files in folder: %s ===\n', outdir);

end

%% ===========================================================
%% 子函数
%% ===========================================================

function [T, dummyCt] = load_pmt_template(fname, CYCLES)
% 读取 PMT CSV，提取每个 cycle 的“末端荧光”作为模板，并做归一化+单调化
% 兼容列名包含 cycle / fluor / pmt / f_raw / f

if ~exist(fname,'file')
    error('找不到 PMT 文件：%s（请放在当前目录或修改 pmt_file 路径）', fname);
end

Ttab = readtable(fname);
vars = lower(string(Ttab.Properties.VariableNames));

idxC = find(contains(vars,'cycle') | contains(vars,'循环'), 1, 'first');
if isempty(idxC)
    error('PMT 文件未找到 Cycle 列（列名需包含 cycle 或 循环）。');
end

cand = contains(vars,'fluor') | contains(vars,'pmt') | contains(vars,'f_raw') | (vars=="f");
idxF = find(cand, 1, 'first');
if isempty(idxF), idxF = 2; end

cycle = double(Ttab{:, idxC});
Fraw  = double(Ttab{:, idxF});

mask = ~isnan(cycle) & ~isnan(Fraw);
cycle = cycle(mask);
Fraw  = Fraw(mask);

cycle = cycle(cycle>0);
Fraw  = Fraw(1:numel(cycle));

% 每个 cycle 取末端点（该 cycle 最后一个采样）
Tcyc = nan(CYCLES,1);
for c = 1:CYCLES
    idx = find(cycle == c);
    if ~isempty(idx)
        Tcyc(c) = Fraw(idx(end));
    end
end

x = (1:CYCLES).';
good = ~isnan(Tcyc);
if sum(good) < 5
    error('PMT 模板可用点太少，无法构建模板。');
end
Tcyc(~good) = interp1(x(good), Tcyc(good), x(~good), 'pchip', 'extrap');

% 归一化
Tcyc = Tcyc - min(Tcyc);
if max(Tcyc) > 0, Tcyc = Tcyc / max(Tcyc); end
Tcyc = cummax(Tcyc);
Tcyc = smoothdata(Tcyc, 'movmean', 3);
Tcyc = min(max(Tcyc,0),1);
Tcyc = cummax(Tcyc);

T = Tcyc(:).';
dummyCt = NaN;
end

function [a_max_i, a_min_i, eta_i, n50_i, w_i] = ...
    sample_a_params(N, a_max_mu, a_min_mu, eta_mu, n50_mu, w_mu, jitter)

a_max_i = clamp( lognrnd(log(a_max_mu) - 0.5*log(1+jitter.a_max_cv^2), ...
                         sqrt(log(1+jitter.a_max_cv^2)), [N,1]), ...
                 0.80, 0.995 );

a_min_i = clamp( lognrnd(log(a_min_mu) - 0.5*log(1+jitter.a_min_cv^2), ...
                         sqrt(log(1+jitter.a_min_cv^2)), [N,1]), ...
                 0.50, 0.95 );

eta_i   = lognrnd(log(eta_mu) - 0.5*log(1+jitter.eta_cv^2), ...
                  sqrt(log(1+jitter.eta_cv^2)), [N,1]);

n50_i   = normrnd(n50_mu, jitter.n50_sd, [N,1]);

w_i     = lognrnd(log(w_mu) - 0.5*log(1+jitter.w_cv^2), ...
                  sqrt(log(1+jitter.w_cv^2)), [N,1]);
end

function y = clamp(x, lo, hi)
y = max(min(x, hi), lo);
end

function [a,E] = build_aE_single(E0, U, a_max, a_min, eta, n50, w, C)

a = zeros(1, C);
prev = 1.0;
for n = 1:C
    s = 1/(1+exp((n - n50)/w));
    a_raw = a_min + (a_max - a_min) * s^eta;
    a(n)  = min(prev, max(min(a_raw,1),0));
    prev  = a(n);
end

E = zeros(1, C);
E(1) = a(1)*E0 + (1-a(1))*U;
for n = 2:C
    E(n) = a(n)*E(n-1) + (1-a(n))*U;
end


E = min(max(E, 0), 1);
end

function [a_mat, E_mat] = build_aE_multi(E0, U, ...
    a_max_i, a_min_i, eta_i, n50_i, w_i, C)

a_max_i = a_max_i(:);
a_min_i = a_min_i(:);
eta_i   = eta_i(:);
n50_i   = n50_i(:);
w_i     = w_i(:);
N = numel(a_max_i);

a_mat = zeros(C, N);
E_mat = zeros(C, N);
prev_a_row = [];

for n = 1:C
    s_col = 1 ./ (1 + exp((n - n50_i) ./ w_i));
    a_col_raw = a_min_i + (a_max_i - a_min_i) .* (s_col .^ eta_i);
    a_col_raw = min(max(a_col_raw, 0), 1);

    if isempty(prev_a_row)
        a_row = a_col_raw.';
    else
        a_row = min(prev_a_row, a_col_raw.');
    end

    a_mat(n,:) = a_row;
    prev_a_row = a_row;

    if n==1
        E_mat(n,:) = a_row .* E0 + (1-a_row) .* U;
    else
        E_mat(n,:) = a_row .* E_mat(n-1,:) + (1-a_row) .* U;
    end
end

E_mat = min(max(E_mat, 0), 1);
end