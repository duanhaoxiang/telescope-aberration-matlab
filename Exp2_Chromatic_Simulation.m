%% 实验2：色差对焦距的影响 —— 纯理论 MATLAB 仿真
% =========================================================================
% 项目：开普勒式望远镜成像分辨率的限制机制探究
% 实验二：玻璃色散 -> 焦距随波长变化 —— 全部由物理公式计算，不含实测数据
%
% 理论模型
%   N-BK7 (对应 K9) 的 Sellmeier 色散公式：
%       n^2(lambda) = 1 + sum_i B_i*lambda^2/(lambda^2 - C_i)   [lambda 单位 um]
%   薄透镜焦距与折射率关系：
%       f(lambda) = f_d * (n_d - 1) / (n(lambda) - 1)
%   阿贝数：
%       V_d = (n_d - 1)/(n_F - n_C),   Δf(F-C) ≈ f/V
%   色差横向弥散（口径 D 内，F-C 两线）：
%       B_ch = D / V
%
% 本脚本依次完成（全部为理论计算）：
%   §1  理论参数与 Sellmeier 系数
%   §2  折射率色散曲线 n(lambda)（F/d/C 谱线 + 三支激光）
%   §3  焦距随波长变化 f(lambda)（三波长理论焦距）
%   §4  焦移与阿贝数（精确值 vs f/V 近似）
%   §5  色差横向弥散 B_ch = D/V 随口径变化
%   §6  结果汇总
%
% 运行环境：MATLAB R2018b 及以上（sgtitle、局部函数）
% =========================================================================

clear; clc; close all;

%% ===================== §1 理论参数与 Sellmeier 系数 =====================
% N-BK7 (K9) Sellmeier 系数（SCHOTT 数据）
B = [1.03961212   0.231792344   1.01046945];
C = [0.00600069867 0.0200179144 103.560653];   % um^2

lam_d  = 0.5876;      % d 线 (um)
lam_F  = 0.4861;      % F 线 (蓝光)
lam_C  = 0.6563;      % C 线 (红光)
lam_L  = [0.405 0.532 0.650];   % 三支激光 (um)

f_d    = 150;         % d 线标称焦距 (mm)
D_ap   = 20;          % 考察口径 (mm)

n_d = n_bk7(lam_d, B, C);
n_F = n_bk7(lam_F, B, C);
n_C = n_bk7(lam_C, B, C);
V_d = (n_d - 1)/(n_F - n_C);

fprintf('n_d=%.5f, n_F=%.5f, n_C=%.5f\n', n_d, n_F, n_C);
fprintf('阿贝数 V_d = %.2f （论文 64.17）\n', V_d);

%% ===================== §2 折射率色散曲线 =====================
lam = linspace(0.380, 0.750, 800);   % um
nlam = n_bk7(lam, B, C);

figure('Name','§2 折射率色散曲线','NumberTitle','off','Color','w');
plot(lam*1000, nlam, 'LineWidth', 2.5, 'Color',[0 0.45 0.74]); hold on;
plot([lam_F lam_d lam_C]*1000, [n_F n_d n_C], 'o', ...
     'MarkerFaceColor',[0.85 0.33 0.1], 'MarkerSize',9);
% 三激光波长
nL = n_bk7(lam_L, B, C);
plot(lam_L*1000, nL, 's', 'MarkerFaceColor',[0.2 0.6 0.3], 'MarkerSize',9);
xlabel('\lambda (nm)'); ylabel('折射率 n(\lambda)','FontSize',12);
title(sprintf('N-BK7 (K9) 正常色散：V_d = %.1f', V_d),'FontSize',13);
legend('n(\lambda)','F/d/C 谱线','405/532/650 nm 激光','Location','SE');
grid on;
text(lam_F*1000, n_F, '  F线','FontSize',10);
text(lam_C*1000, n_C, '  C线','FontSize',10);

%% ===================== §3 焦距随波长变化 =====================
flam = f_d*(n_d - 1)./(nlam - 1);
fL   = f_d*(n_d - 1)./(nL - 1);

figure('Name','§3 焦距随波长变化','NumberTitle','off','Color','w');
plot(lam*1000, flam, 'LineWidth', 2.5, 'Color',[0.6 0.2 0.6]); hold on;
plot([lam_F lam_d lam_C]*1000, ...
     f_d*(n_d-1)./[n_F n_d n_C], 'o', 'MarkerFaceColor',[0.85 0.33 0.1], 'MarkerSize',9);
plot(lam_L*1000, fL, 's', 'MarkerFaceColor',[0.2 0.6 0.3], 'MarkerSize',9);
xlabel('\lambda (nm)'); ylabel('焦距 f(\lambda) (mm)','FontSize',12);
title('薄透镜焦距随波长变化：短波焦点更靠近透镜','FontSize',13);
legend('f(\lambda)','F/d/C 谱线','405/532/650 nm','Location','SE'); grid on;
for i = 1:3
    text(lam_L(i)*1000, fL(i), sprintf('  %.2f mm', fL(i)), 'FontSize',10);
end

fprintf('\n[§3] 三波长理论焦距:\n');
fprintf('  405 nm: %.2f mm\n  532 nm: %.2f mm\n  650 nm: %.2f mm\n', ...
        fL(1), fL(2), fL(3));
fprintf('  论文理论值 146.21 / 149.23 / 150.66 mm\n');

%% ===================== §4 焦移与阿贝数 =====================
% 精确 F-C 焦移 vs 近似 f/V
df_exact = f_d*(n_d-1)/(n_F-1) - f_d*(n_d-1)/(n_C-1);
df_approx = f_d/V_d;

figure('Name','§4 焦移与阿贝数','NumberTitle','off','Color','w');
bar([df_exact df_approx], 0.5, 'FaceColor',[0.2 0.6 0.3]); hold on;
text(1, df_exact, sprintf(' 精确 %.3f mm', df_exact), 'FontSize',11);
text(2, df_approx, sprintf(' f/V %.3f mm', df_approx), 'FontSize',11);
set(gca,'XTickLabel',{'精确 F-C 焦移','f/V 近似'});
ylabel('焦移 \Delta f (mm)','FontSize',12);
title(sprintf('F-C 焦移：精确与 f/V 近似一致（V_d=%.1f）', V_d),'FontSize',13);
grid on; ylim([0 max(df_exact,df_approx)*1.25]);

% 405-650 nm 焦移
df_laser = fL(1) - fL(3);
fprintf('\n[§4] 精确 F-C 焦移 = %.3f mm, f/V 近似 = %.3f mm\n', df_exact, df_approx);
fprintf('     405-650 nm 焦移 = %.3f mm（蓝端更靠近透镜）\n', df_laser);

%% ===================== §5 色差横向弥散 B_ch = D/V =====================
D_scan = linspace(2, 40, 200);        % mm
B_ch = D_scan/V_d;                    % mm

figure('Name','§5 色差弥散随口径','NumberTitle','off','Color','w');
plot(D_scan, B_ch, 'LineWidth', 2.5, 'Color',[0.85 0.33 0.1]); hold on;
D_pts = [5 10 20 40];
plot(D_pts, D_pts/V_d, 'o','MarkerFaceColor',[0.85 0.33 0.1], 'MarkerSize',8);
xlabel('口径 D (mm)'); ylabel('色差横向弥散 B_{ch}=D/V (mm)','FontSize',12);
title('色差弥散随口径线性增大（与衍射弥散竞争）','FontSize',13);
legend('B_{ch}=D/V','Location','SE'); grid on;
for i = 1:numel(D_pts)
    text(D_pts(i), D_pts(i)/V_d, sprintf('  %.3f', D_pts(i)/V_d), 'FontSize',10);
end

fprintf('\n[§5] 色差弥散 B_ch = D/V：D=20mm 时 %.4f mm, D=40mm 时 %.4f mm\n', ...
        20/V_d, 40/V_d);

%% ===================== §6 结果汇总 =====================
fprintf('\n================== 理论结果汇总 ==================\n');
fprintf('N-BK7 (K9): n_d=%.5f, V_d=%.2f\n', n_d, V_d);
fprintf('f(\lambda) = f_d*(n_d-1)/(n(\lambda)-1), f_d=150mm:\n');
fprintf('  \lambda=405nm -> %.2f mm\n  \lambda=532nm -> %.2f mm\n  \lambda=650nm -> %.2f mm\n', ...
        fL(1), fL(2), fL(3));
fprintf('F-C 焦移 %.3f mm (f/V 近似 %.3f mm), 405-650 焦移 %.3f mm\n', ...
        df_exact, df_approx, df_laser);
fprintf('色差弥散 B_ch = D/V (D=20mm 为 %.3f mm)\n', 20/V_d);
fprintf('结论：正常色散下蓝光焦点更近；焦移与 f/V 同量级；色差弥散随口径线性增大。\n');
fprintf('==================================================\n');

%% ===================== 局部函数 =====================
function n = n_bk7(lam_um, B, C)
    % N-BK7 Sellmeier 色散公式（lambda 单位 um，支持标量/向量）
    s = 1;
    for i = 1:3
        s = s + B(i)*lam_um.^2./(lam_um.^2 - C(i));
    end
    n = sqrt(s);
end
