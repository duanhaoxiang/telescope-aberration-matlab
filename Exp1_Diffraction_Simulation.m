%% 实验1：衍射极限的标度验证 —— 纯理论 MATLAB 仿真
% =========================================================================
% 项目：开普勒式望远镜成像分辨率的限制机制探究
% 实验一：圆孔夫琅禾费衍射（艾里斑）—— 全部结果由物理公式计算，不含实测数据
%
% 理论模型
%   圆孔夫琅禾费衍射焦面归一化光强：
%       I(v)/I0 = [ 2*J1(v) / v ]^2 ,   v = pi*D*r/(lambda*f)
%   J1 为一阶贝塞尔函数。第一暗环为 J1 的第一个零点 v1 = 3.8317，故
%       r1 = 1.22*lambda*f/D    （艾里斑半径）
%       d  = 2.44*lambda*f/D    （艾里斑直径）
%       theta_R = 1.22*lambda/D （瑞利角半径）
%
% 本脚本依次完成（全部为理论计算）：
%   §1  理论参数
%   §2  1D 艾里图样径向光强分布（暗环、能量集中度）
%   §3  2D 艾里斑图样（D = 3/5/8/10 mm）
%   §4  理论验证 d ∝ 1/D 与 d ∝ f（含拟合）
%   §5  瑞利分辨角随口径的变化
%   §6  相机像素化对艾里斑测量的影响（理论采样）
%   §7  结果汇总
%
% 运行环境：MATLAB R2018b 及以上（sgtitle、局部函数、besselj）
% =========================================================================

clear; clc; close all;

%% ===================== §1 理论参数 =====================
lambda = 658e-9;        % 波长 (m)
f0     = 200e-3;        % 衍射实验物镜焦距 (m)
p_pix  = 3.21e-6;       % 像素当量 (m/px) = 3.21 um/px

D_list = [3 5 8 10];    % 圆孔直径 (mm)

% 理论常数
c_theory = 2.44*lambda;             % d = c_theory * f / D (SI)
slope_th = c_theory * f0 * 1e9;     % d(um) = slope_th * (1/D[mm^-1]) ≈ 321.1
v1 = 3.8317;                        % J1 第一个零点

fprintf('理论系数 2.44*lambda = %.4e m\n', c_theory);
fprintf('lambda=658nm, f=200mm 时 d = %.1f / D(mm)  (um)\n', slope_th);

%% ===================== §2 1D 艾里图样与能量集中度 =====================
figure('Name','§2 艾里图样径向光强','NumberTitle','off','Color','w');

v = linspace(0, 16, 3000);
I = ones(size(v));
nz = v > 0;
I(nz) = (2*besselj(1, v(nz)) ./ v(nz)).^2;

subplot(1,2,1);
plot(v, I, 'LineWidth', 2, 'Color', [0 0.45 0.74]); hold on;
zeros_J1 = [3.8317 7.0156 10.1735 13.3237];
for i = 1:numel(zeros_J1)
    plot([zeros_J1(i) zeros_J1(i)], [0 1], '--r', 'LineWidth', 1);
end
xlabel('v = \pi D r / (\lambda f)','FontSize',12);
ylabel('归一化光强 I/I_0','FontSize',12);
title('I/I_0 = [2J_1(v)/v]^2','FontSize',13);
legend('I/I_0','各暗环位置','Location','NE'); grid on;
xlim([0 16]); ylim([0 1.05]);

% 能量集中度：E(v) = 1 - J0(v)^2 - J1(v)^2
subplot(1,2,2);
E = 1 - besselj(0,v).^2 - besselj(1,v).^2;
plot(v, E, 'LineWidth', 2, 'Color', [0.2 0.6 0.3]); hold on;
plot([v1 v1], [0 1], '--r', 'LineWidth', 1.2);
E1 = 1 - besselj(0,v1)^2 - besselj(1,v1)^2;
plot(v1, E1, 'ro', 'MarkerFaceColor','r');
xlabel('v'); ylabel('环带内能量占比 E(v)','FontSize',12);
title(sprintf('第一暗环内能量占比 = %.2f%%', E1*100),'FontSize',13);
legend('E(v)','第一暗环 v_1','Location','SE'); grid on;
xlim([0 16]); ylim([0 1.05]);
sgtitle('圆孔夫琅禾费衍射：光强分布与能量集中度','FontSize',14);

fprintf('第一暗环内能量占比 = %.4f (即 %.2f%%)\n', E1, E1*100);

%% ===================== §3 2D 艾里斑图样 =====================
figure('Name','§3 二维艾里斑图样','NumberTitle','off','Color','w');
Ngrid = 500;
for k = 1:numel(D_list)
    D  = D_list(k)*1e-3;              % m
    r1 = 1.22*lambda*f0/D;            % 艾里斑半径 (m)
    FOV = 7*r1;                       % 视场范围
    x = linspace(-FOV/2, FOV/2, Ngrid);
    I2 = airy2D(D, lambda, f0, x, x);

    subplot(2,2,k);
    imagesc(x*1e3, x*1e3, I2); axis image; colormap gray;
    hold on;
    th = linspace(0, 2*pi, 200);
    plot(r1*1e3*cos(th), r1*1e3*sin(th), 'r--', 'LineWidth', 1.2);
    title(sprintf('D = %d mm,  d_{th} = %.1f um', ...
          D_list(k), 2.44*lambda*f0/D*1e6), 'FontSize',12);
    xlabel('x (mm)'); ylabel('y (mm)');
    set(gca,'FontSize',10);
end
sgtitle('不同口径下的二维艾里斑（红虚线为第一暗环）','FontSize',14);

%% ===================== §4 理论验证 d ∝ 1/D 与 d ∝ f =====================
% --- (a) d ∝ 1/D ---
D_fine = linspace(2, 20, 100);                       % mm
d_fine = c_theory*f0./(D_fine*1e-3)*1e6;             % um
invD_fine = 1./D_fine;

figure('Name','§4a d 与 1/D 的理论关系','NumberTitle','off','Color','w');
plot(invD_fine, d_fine, 'LineWidth', 2.5, 'Color',[0 0.45 0.74]); hold on;
p = polyfit(invD_fine, d_fine, 1);
plot(invD_fine, polyval(p, invD_fine), 'r--', 'LineWidth',1.5, ...
     'DisplayName',sprintf('线性拟合 d = %.1f/D', p(1)));
xlabel('1/D  (mm^{-1})','FontSize',12);
ylabel('艾里斑直径 d  (\mu m)','FontSize',12);
title(sprintf('d ∝ 1/D 成立（理论斜率 %.1f，拟合 %.1f um·mm）', ...
      slope_th, p(1)),'FontSize',13);
legend('理论 d=2.44\lambda f/D','Location','SE'); grid on;

% --- (b) 双对数验证幂律 ---
figure('Name','§4b 双对数','NumberTitle','off','Color','w');
p_log = polyfit(log10(D_fine), log10(d_fine), 1);
loglog(D_fine, d_fine, 'LineWidth', 2.5, 'Color',[0 0.45 0.74]); hold on;
loglog(D_fine, 10.^(polyval(p_log,log10(D_fine))), 'r--','LineWidth',1.5, ...
       'DisplayName',sprintf('幂律拟合 指数=%.4f', p_log(1)));
xlabel('D (mm)'); ylabel('d (\mu m)');
title(sprintf('双对数：d ∝ D^{%.4f}（理论 -1）', p_log(1)),'FontSize',13);
legend('Location','NE'); grid on;

% --- (c) d ∝ f ---
f_fine = linspace(20, 300, 100);                     % mm
d_f_fine = c_theory.*(f_fine*1e-3)./(5e-3)*1e6;      % um, D=5mm
k_th = c_theory*1e-3/(5e-3)*1e6;                     % 理论斜率 um/mm

figure('Name','§4c d 与 f 的理论关系','NumberTitle','off','Color','w');
plot(f_fine, d_f_fine, 'LineWidth', 2.5, 'Color',[0.2 0.6 0.3]); hold on;
k_fit = sum(f_fine.*d_f_fine)/sum(f_fine.^2);
plot(f_fine, k_fit*f_fine, 'r--','LineWidth',1.5, ...
     'DisplayName',sprintf('过原点拟合 k=%.4f', k_fit));
xlabel('焦距 f (mm)'); ylabel('艾里斑直径 d (\mu m)');
title(sprintf('d ∝ f 成立（理论斜率 %.4f，拟合 %.4f um/mm）', ...
      k_th, k_fit),'FontSize',13);
legend('理论 d=2.44\lambda f/D','Location','SE'); grid on;

fprintf('\n[§4] d ∝ 1/D: 线性拟合斜率 %.1f um·mm（理论 %.1f）\n', p(1), slope_th);
fprintf('     双对数幂律指数 %.4f（理论 -1）\n', p_log(1));
fprintf('     d ∝ f: 过原点拟合斜率 %.4f um/mm（理论 %.4f）\n', k_fit, k_th);

%% ===================== §5 瑞利分辨角随口径变化 =====================
D_ray = linspace(10, 100, 200)*1e-3;                 % m
theta_arcsec = 1.22*lambda./D_ray * 206265;          % 角秒

figure('Name','§5 瑞利极限','NumberTitle','off','Color','w');
plot(D_ray*1e3, theta_arcsec, 'LineWidth', 2.5, 'Color',[0.6 0.2 0.6]); hold on;
idx = [10 20 40 80];
plot(idx, 1.22*lambda./(idx*1e-3)*206265, 'o', ...
     'MarkerFaceColor',[0.6 0.2 0.6], 'MarkerSize',8);
xlabel('物镜口径 D (mm)'); ylabel('瑞利角半径 \theta_R (角秒)','FontSize',12);
title('\theta_R = 1.22\lambda/D（加倍口径，分辨角减半）','FontSize',13);
grid on;
for i = 1:numel(idx)
    txt = sprintf('D=%dmm: %.1f arcsec', idx(i), 1.22*lambda/(idx(i)*1e-3)*206265);
    text(idx(i), 1.22*lambda/(idx(i)*1e-3)*206265*1.12, txt, ...
         'FontSize',9, 'HorizontalAlignment','center');
end

fprintf('\n[§5] 瑞利极限：D=10mm -> %.2f″，D=80mm -> %.2f″\n', ...
        1.22*lambda/(10e-3)*206265, 1.22*lambda/(80e-3)*206265);

%% ===================== §6 相机像素化对测量的影响 =====================
figure('Name','§6 像素化理论模拟','NumberTitle','off','Color','w');
D = 5e-3;                       % 取 D=5mm 演示
r1 = 1.22*lambda*f0/D;
FOV = 6*r1;
Npx = round(FOV/p_pix);
x = (-floor(Npx/2):floor(Npx/2))' * p_pix;
I2 = airy2D(D, lambda, f0, x, x);

subplot(1,2,1);
imagesc(x*1e6, x*1e6, I2); axis image; colormap gray;
title(sprintf('D=5mm 艾里斑像素化图像\n(像素当量 %.2f um/px)', p_pix*1e6));
xlabel('x (\mu m)'); ylabel('y (\mu m)');

subplot(1,2,2);
plot(x*1e6, I2(round(end/2),:), 'LineWidth',1.5); hold on;
plot([-r1 r1]*1e6, [0 0], 'rv','MarkerFaceColor','r');
xlabel('x (\mu m)'); ylabel('I/I_0');
title(sprintf('沿 x 剖面：第一暗环在 ±%.1f um', r1*1e6));
grid on; xlim([-4*r1*1e6 4*r1*1e6]);
sgtitle('相机像素离散化对艾里斑测量的影响（理论示意）','FontSize',14);

% 像素当量系统误差讨论
fprintf('\n[§6] 若像素当量由 3.21 改为 3.45 um/px，测得的 d 将按比例放大 %.1f%%\n', ...
        (3.45/3.21-1)*100);

%% ===================== §7 结果汇总 =====================
fprintf('\n================== 理论结果汇总 ==================\n');
fprintf('d = 2.44*lambda*f/D,  lambda=658nm,  f=200mm:\n');
for k = 1:numel(D_list)
    dd = 2.44*lambda*f0/(D_list(k)*1e-3)*1e6;
    fprintf('  D=%2d mm: d = %6.2f um,  r1 = %5.2f um\n', ...
            D_list(k), dd, dd/2);
end
fprintf('两条标度律：d ∝ 1/D（斜率 %.1f um·mm），d ∝ f（斜率 %.4f um/mm）\n', ...
        slope_th, k_th);
fprintf('第一暗环能量集中度 %.2f%%；D=10->80mm 瑞利极限 %.1f″ -> %.1f″\n', ...
        E1*100, 1.22*lambda/(10e-3)*206265, 1.22*lambda/(80e-3)*206265);
fprintf('==================================================\n');

%% ===================== 局部函数 =====================
function I = airy2D(D, lambda, f, x, y)
    % 圆孔夫琅禾费衍射二维归一化光强
    [X, Y] = meshgrid(x, y);
    R = sqrt(X.^2 + Y.^2);
    v = pi * D * R / (lambda * f);
    I = zeros(size(v));
    m = v > 0;
    I(m) = (2*besselj(1, v(m)) ./ v(m)).^2;
    I(~m) = 1;
end
