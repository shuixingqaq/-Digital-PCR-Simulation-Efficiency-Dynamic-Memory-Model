function fit_single_csv_EDMM_with_Uref()
clc; close all;

%% =========================
% 1. 用户输入区
% =========================
csv_path = 'C:\Users\86157\Desktop\10-9.csv';   % 单条曲线文件
Uref     = 0.10;                                % 用户给定
E0_fixed = 1.0;
X0_fixed = 1.0;

do_normalize = true;

% 输出文件夹
[out_dir, base_name, ~] = fileparts(csv_path);
save_dir = fullfile(out_dir, [base_name '_fit_output']);
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% =========================
% 2. 参数范围（可自行调整）
% =========================
% 待拟合参数顺序：
% p = [a_max, a_min, eta, n50, w, B, Fmax, gain, T]

lb = [0.980, 0.10, 0.8,  15.0,  5,  0.00, 0.90, 0.05, 0.50];
ub = [0.999,0.50, 2.0, 35.0, 10.0,  0.10, 1.15, 8.00, 15.0];

% 初值
p0 = [0.980, 0.20, 1.00, 20.0,  7.5,  0.01, 1.00, 0.80,  3.0];

% 优化选项
opts = optimset('Display','iter', 'MaxIter',10000, 'MaxFunEvals',15000);

%% =========================
% 3. 读取单条 csv 曲线
% =========================
[cycle, Fraw] = read_single_curve_csv(csv_path);

if numel(Fraw) < 10
    error('曲线点数太少，至少需要 10 个点。');
end

% 去除 NaN
good = isfinite(cycle) & isfinite(Fraw);
cycle = cycle(good);
Fraw  = Fraw(good);

% 若 cycle 不是从1开始，可统一映射成 1:N
N = numel(Fraw);
cycle_fit = (1:N)';

% 归一化
if do_normalize
    nBaseline = min(5, N);
    B0_robust = median(Fraw(1:nBaseline));
    Fm_robust = max(Fraw);
    denom = max(Fm_robust - B0_robust, eps);
    Fobs = (Fraw - B0_robust) / denom;
    Fobs = min(max(Fobs, 0), 1);
else
    Fobs = Fraw(:);
end

%% =========================
% 4. 拟合
% =========================
objfun = @(p) obj_EDMM_single_curve(p, Fobs, Uref, E0_fixed, X0_fixed);

[p_opt, fval] = fminsearchbnd(objfun, p0, lb, ub, opts);

% 生成最终轨迹
traj = forward_model_Boltzmann_single(N, p_opt, Uref, E0_fixed, X0_fixed);
Fhat = traj.Fhat(:);

% 拟合指标
metrics = compute_fit_metrics(Fobs(:), Fhat(:));

%% =========================
% 5. 输出结果
% =========================
fprintf('\n========== 拟合完成 ==========\n');
fprintf('Uref = %.4f\n', Uref);
fprintf('a_max = %.6f\n', p_opt(1));
fprintf('a_min = %.6f\n', p_opt(2));
fprintf('eta   = %.6f\n', p_opt(3));
fprintf('n50   = %.6f\n', p_opt(4));
fprintf('w     = %.6f\n', p_opt(5));
fprintf('B     = %.6f\n', p_opt(6));
fprintf('Fmax  = %.6f\n', p_opt(7));
fprintf('gain  = %.6f\n', p_opt(8));
fprintf('T     = %.6f\n', p_opt(9));
fprintf('SSE   = %.6f\n', fval);
fprintf('R2    = %.3f\n', metrics.R2);
fprintf('RMSE  = %.3f\n', metrics.RMSE);
fprintf('r     = %.3f\n', metrics.r);

%% =========================
% 6. 保存参数
% =========================
param_names = {'a_max';'a_min';'eta';'n50';'w';'B';'Fmax';'gain';'T'};
T_param = table(param_names, p_opt(:), ...
    'VariableNames', {'Parameter','Value'});
writetable(T_param, fullfile(save_dir, 'fitted_parameters.csv'));

T_info = table(Uref, E0_fixed, X0_fixed, fval, metrics.R2, metrics.RMSE, metrics.r, ...
    'VariableNames', {'Uref','E0','X0','SSE','R2','RMSE','Pearson_r'});
writetable(T_info, fullfile(save_dir, 'fit_summary.csv'));

%% =========================
% 7. 保存轨迹
% =========================
T_traj = table(cycle_fit, cycle, Fraw(:), Fobs(:), ...
               traj.s(:), traj.a(:), traj.E(:), traj.X(:), traj.Fhat(:), ...
    'VariableNames', {'FitCycle','OriginalCycle','Fraw','Fobs','s_n','a_n','E_n','X_n','Fhat'});
writetable(T_traj, fullfile(save_dir, 'fit_trajectory.csv'));

%% =========================
% 8. 作图：原始/归一化/拟合
% =========================
fig1 = figure('Color','w','Position',[100 100 850 650]);
plot(cycle_fit, Fobs, '-o', ...
    'Color',[0 0 0], 'LineWidth',1.5, ...
    'MarkerFaceColor','w', 'MarkerSize',5);
hold on;
plot(cycle_fit, Fhat, '-', ...
    'Color',[0 0.4470 0.7410], 'LineWidth',2.2);

xlabel('Cycle');
ylabel('Normalized fluorescence');
title(sprintf('%s | Uref = %.3f | R^2 = %.3f, RMSE = %.3f, r = %.3f', ...
    base_name, Uref, metrics.R2, metrics.RMSE, metrics.r), ...
    'Interpreter','none');
xlim([1 N]);
ylim([min([Fobs;Fhat])-0.05, max([Fobs;Fhat])+0.05]);
grid on; box on;
saveas(fig1, fullfile(save_dir, 'fit_curve.png'));
close(fig1);

%% =========================
% 9. 作图：a / E / X
% =========================
fig2 = figure('Color','w','Position',[100 100 1200 350]);

subplot(1,3,1);
plot(cycle_fit, traj.a, '-', 'LineWidth',2);
xlabel('Cycle'); ylabel('a_n');
title('Memory coefficient');
grid on; box on;

subplot(1,3,2);
plot(cycle_fit, traj.E, '-', 'LineWidth',2);
xlabel('Cycle'); ylabel('E_n');
title('Efficiency');
grid on; box on;

subplot(1,3,3);
plot(cycle_fit, traj.X, '-', 'LineWidth',2);
xlabel('Cycle'); ylabel('X_n');
title('Copy number');
grid on; box on;

saveas(fig2, fullfile(save_dir, 'a_E_X_curves.png'));
close(fig2);

fprintf('结果已保存到：%s\n', save_dir);

end

%% =========================================================
% 读取单条 csv
% 支持两种格式：
% 1）两列：cycle, fluorescence
% 2）一列：fluorescence
% =========================================================
function [cycle, F] = read_single_curve_csv(csv_path)
    M = readmatrix(csv_path);

    if isempty(M)
        error('CSV 文件为空或无法读取。');
    end

    % 去掉全 NaN 行
    M = M(any(isfinite(M),2), :);

    if size(M,2) >= 2
        cycle = M(:,1);
        F     = M(:,2);
    elseif size(M,2) == 1
        F = M(:,1);
        cycle = (1:numel(F))';
    else
        error('CSV 格式无法识别。');
    end

    cycle = cycle(:);
    F     = F(:);
end

%% =========================================================
% 单条曲线目标函数
% p = [a_max, a_min, eta, n50, w, B, Fmax, gain, T]
% U = Uref 固定
% =========================================================
function SSE = obj_EDMM_single_curve(p, Fobs, Uref, E0, X0)

    a_max = p(1);
    a_min = p(2);
    eta   = p(3);
    n50   = p(4);
    w     = p(5);

    % 约束：a_max >= a_min
    if a_max < a_min
        SSE = 1e12;
        return;
    end

    traj = forward_model_Boltzmann_single(numel(Fobs), p, Uref, E0, X0);
    Fhat = traj.Fhat(:);

    if any(~isfinite(Fhat))
        SSE = 1e12;
        return;
    end

    res = Fobs(:) - Fhat(:);

    SSE = sum(res.^2);

end

%% =========================================================
% 前向模型
% =========================================================
function out = forward_model_Boltzmann_single(CYC, p, U, E0, X0)

    a_max = p(1);
    a_min = p(2);
    eta   = p(3);
    n50   = p(4);
    w     = p(5);
    B     = p(6);
    Fmax  = p(7);
    gain  = p(8);
    T     = p(9);

    n = 1:CYC;

    % s_n
    s = 1 ./ (1 + exp((n - n50) / w));

    % a_n
    a = a_min + (a_max - a_min) .* (s .^ eta);
    a = min(max(a, 0), 1);
    a = min(cummin(a), 1);   

    % E_n
    E = zeros(1, CYC);
    E(1) = a(1) * E0 + (1 - a(1)) * U;
    E(1) = min(max(E(1), 0), 1);

    for k = 2:CYC
        E(k) = a(k) * E(k-1) + (1 - a(k)) * U;
        E(k) = min(max(E(k), 0), 1);
    end

    % X_n
    X = zeros(1, CYC);
    X(1) = X0 * (1 + E(1));
    for k = 2:CYC
        X(k) = X(k-1) * (1 + E(k));
    end

    % Boltzmann 读出
    logX = log10(max(X, eps));
    Fhat = B + (Fmax - B) ./ (1 + exp((T - logX) / gain));

    out = struct('s', s, 'a', a, 'E', E, 'X', X, 'Fhat', Fhat);
end

%% =========================================================
% 拟合指标
% =========================================================
function metrics = compute_fit_metrics(Fobs, Fhat)
    SSres = sum((Fobs - Fhat).^2);
    SStot = sum((Fobs - mean(Fobs)).^2);

    R2 = 1 - SSres / max(SStot, eps);
    RMSE = sqrt(mean((Fobs - Fhat).^2));

    if std(Fobs) < eps || std(Fhat) < eps
        r = NaN;
    else
        r = corr(Fobs(:), Fhat(:), 'rows', 'complete');
    end

    metrics = struct('R2', R2, 'RMSE', RMSE, 'r', r);
end

%% =========================================================
% 有界 fminsearch
% =========================================================
function [x, fval, exitflag, output] = fminsearchbnd(fun, x0, LB, UB, options)
    x0 = x0(:)'; LB = LB(:)'; UB = UB(:)';
    assert(all(LB < UB), 'LB 必须小于 UB');

    y0 = x2y(x0, LB, UB);
    obj = @(y) fun(y2x(y, LB, UB));
    [yopt, fval, exitflag, output] = fminsearch(obj, y0, options);
    x = y2x(yopt, LB, UB);

    function y = x2y(x, LB, UB)
        r = 2*(x-LB)./(UB-LB) - 1;
        r = max(min(r, 0.999999), -0.999999);
        y = asin(r);
    end

    function x = y2x(y, LB, UB)
        s = sin(y);
        x = LB + (UB-LB).*(s+1)/2;
    end
end