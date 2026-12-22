%% 实验3：球差与 LSA ∝ D² —— 纯理论 MATLAB 仿真
% =========================================================================
% 项目：开普勒式望远镜成像分辨率的限制机制探究
% 实验三：球面像差 —— 全部由球面折射精确光线追迹计算，不含实测数据
%
% 理论模型
%   平凸透镜，平面迎平行光，第二面为球面（半径 R = f*(n-1)）。
%   高度 h 的入射光线在球面处折射，用矢量斯涅尔定律求折射方向，
%   与光轴交点 z_cross(h) 即该环带的会聚位置。边缘光线（h 大）交点更靠近透镜。
%   纵向球差 LSA(h) = f_paraxial - z_cross(h) ≈ k*h^2 ∝ D²
%   其中三阶近似给出 k = LSA/D²（D=2h 为双孔间距）。
%
% 本脚本依次完成（全部为理论计算）：
%   §1  理论参数与光线追迹函数
%   §2  光线扇形图（边缘光线先会聚）
%   §3  会聚位置 z_cross 随 D² 线性下降
%   §4  纵向球差 LSA ∝ D² 与 k 随焦距变化
%   §5  近轴焦面上的横向球差弥散
%   §6  结果汇总
%
% 运行环境：MATLAB R2018b 及以上（sgtitle、局部函数）
% =========================================================================

clear; clc; close all;

%% ===================== §1 理论参数 =====================
n = 1.5168;                 % K9 (N-BK7) d 线折射率
f_list = [75 100 150];      % 三只透镜焦距 (mm)
D_list = [5 10 15 20];      % 双孔间距 (mm)，h = D/2

fprintf('K9 折射率 n = %.4f\n', n);
for i = 1:numel(f_list)
    fprintf('  f=%dmm 平凸透镜: R = f(n-1) = %.2f mm\n', f_list(i), f_list(i)*(n-1));
end

%% ===================== §2 光线扇形图 =====================
f_demo = 100;               % 以 f=100mm 为例
D_demo = 20;
R = f_demo*(n-1);

figure('Name','§2 光线扇形图','NumberTitle','off','Color','w');

% 全光路
subplot(1,2,1);
z0 = -25;
hs = linspace(-D_demo/2, D_demo/2, 13);
for h = hs
    [zs, slope, zc] = trace_ray(f_demo, h, n);
    plot([z0 zs], [h h], 'Color',[0.75 0.75 0.75], 'LineWidth',1); hold on;
    plot([zs zc], [h 0], 'Color',[0.2 0.5 0.8], 'LineWidth',1.2);
end
plot(f_demo, 0, 'r+', 'MarkerSize',12, 'LineWidth',2);
xline(f_demo, 'r--');
xlabel('z (mm)'); ylabel('光线高度 h (mm)');
title(sprintf('f=%dmm, D=%dmm 光线追迹', f_demo, D_demo));
legend('平行入射','折射光线','近轴焦点','Location','NE'); grid on;
xlim([-25 f_demo+10]);

% 焦点附近放大
subplot(1,2,2);
for h = hs
    [zs, slope, zc] = trace_ray(f_demo, h, n);
    plot([zs zc], [h 0], 'Color',[0.2 0.5 0.8], 'LineWidth',1.5); hold on;
    plot(zc, 0, 'o','MarkerFaceColor',[0.85 0.33 0.1], 'MarkerSize',5);
end
plot(f_demo, 0, 'r+', 'MarkerSize',12, 'LineWidth',2);
xline(f_demo, 'r--');
xlabel('z (mm)'); ylabel('h (mm)');
title('焦点附近放大：边缘光线交点更靠近透镜');
grid on; xlim([f_demo-25 f_demo+5]); ylim([-D_demo/2-1 D_demo/2+1]);
sgtitle('平凸透镜球面折射：球差来源于边缘光线过度偏折','FontSize',14);

[~, ~, zc_edge] = trace_ray(f_demo, D_demo/2, n);
fprintf('\n[§2] f=100mm：近轴焦点 %.2fmm，边缘(h=10mm)交点 %.2fmm，LSA=%.2fmm\n', ...
        f_demo, zc_edge, f_demo-zc_edge);

%% ===================== §3 会聚位置 z_cross 随 D² 线性下降 =====================
figure('Name','§3 z0 随 D² 变化','NumberTitle','off','Color','w');
colors = lines(3);
D2_scan = linspace(0, 450, 100);
for i = 1:numel(f_list)
    f = f_list(i);
    zc = zeros(size(D2_scan));
    for j = 1:numel(D2_scan)
        [~,~,zc(j)] = trace_ray(f, sqrt(D2_scan(j))/2, n);   % h = sqrt(D²)/2 = D/2
    end
    plot(D2_scan, zc, 'LineWidth', 2.2, 'Color', colors(i,:)); hold on;
    % 散点
    zc_pts = zeros(size(D_list));
    for j = 1:numel(D_list)
        [~,~,zc_pts(j)] = trace_ray(f, D_list(j)/2, n);
    end
    plot(D_list.^2, zc_pts, 'o','MarkerFaceColor',colors(i,:),'MarkerSize',8);
end
xlabel('D² (mm²)'); ylabel('会聚位置 z_{cross} (mm)','FontSize',12);
title('会聚位置随 D² 线性前移（LSA ∝ D²）','FontSize',13);
legend('f=75mm','f=100mm','f=150mm','Location','NE'); grid on;

%% ===================== §4 LSA ∝ D² 与 k 随焦距变化 =====================
figure('Name','§4 LSA 随 D²','NumberTitle','off','Color','w');
k_vals = zeros(size(f_list));
for i = 1:numel(f_list)
    f = f_list(i);
    lsa = zeros(size(D_list));
    for j = 1:numel(D_list)
        [~,~,zc] = trace_ray(f, D_list(j)/2, n);
        lsa(j) = f - zc;
    end
    k_fit = sum(D_list.^2 .* lsa)/sum((D_list.^2).^2);   % 过原点拟合
    k_vals(i) = k_fit;
    plot(D_list.^2, lsa, 'o-', 'LineWidth',2, 'Color',colors(i,:)); hold on;
    plot(D_list.^2, k_fit*D_list.^2, '--','Color',colors(i,:), 'LineWidth',1.2);
end
xlabel('D² (mm²)'); ylabel('纵向球差 LSA (mm)','FontSize',12);
title(sprintf('LSA ∝ D²：k = %.4f / %.4f / %.4f mm^{-1} (f=75/100/150)', ...
      k_vals(1), k_vals(2), k_vals(3)),'FontSize',12);
legend('f=75 理论','f=75 拟合','f=100 理论','f=100 拟合', ...
       'f=150 理论','f=150 拟合','Location','SE'); grid on;

fprintf('\n[§4] 过原点拟合斜率 k = LSA/D² (mm^{-1}):\n');
for i = 1:numel(f_list)
    fprintf('  f=%3dmm: k = %.5f\n', f_list(i), k_vals(i));
end
fprintf('  k 随焦距增大而减小（k ∝ 1/f），与论文趋势一致。\n');

%% ===================== §5 近轴焦面上的横向球差弥散 =====================
figure('Name','§5 横向球差弥散','NumberTitle','off','Color','w');
D_scan = linspace(2, 24, 200);
for i = 1:numel(f_list)
    f = f_list(i);
    B = zeros(size(D_scan));
    for j = 1:numel(D_scan)
        [~,~,zc] = trace_ray(f, D_scan(j)/2, n);
        lsa = f - zc;
        B(j) = D_scan(j)*lsa/f;     % 近轴焦面处弥散直径 ≈ D*LSA/f
    end
    plot(D_scan, B, 'LineWidth', 2.2, 'Color',colors(i,:)); hold on;
end
xlabel('双孔间距 D (mm)'); ylabel('近轴焦面横向弥散 B_{sph} (mm)','FontSize',12);
title('横向球差弥散 ∝ D⁴（近轴焦面）','FontSize',13);
legend('f=75mm','f=100mm','f=150mm','Location','SE'); grid on;

fprintf('\n[§5] D=20mm 时近轴焦面横向球差弥散:\n');
for i = 1:numel(f_list)
    [~,~,zc] = trace_ray(f_list(i), 10, n);
    fprintf('  f=%3dmm: %.3f mm\n', f_list(i), 20*(f_list(i)-zc)/f_list(i));
end

%% ===================== §6 结果汇总 =====================
fprintf('\n================== 理论结果汇总 ==================\n');
fprintf('平凸 K9 透镜，平面迎平行光，R = f(n-1)，n=%.4f\n', n);
fprintf('精确球面折射追迹：LSA = f - z_cross(h) ≈ k*D²\n');
for i = 1:numel(f_list)
    [~,~,zc20] = trace_ray(f_list(i), 10, n);
    fprintf('  f=%3dmm: z_cross(D=20)=%.2fmm, LSA=%.2fmm, k=%.5f/mm²\n', ...
            f_list(i), zc20, f_list(i)-zc20, k_vals(i));
end
fprintf('结论：边缘光线先会聚；z_cross 与 D² 线性下降；LSA ∝ D² 且 k ∝ 1/f。\n');
fprintf('==================================================\n');

%% ===================== 局部函数 =====================
function [zs, slope, zcross] = trace_ray(f_mm, h_mm, n)
    % 单条平行光线的球面折射精确追迹（平凸透镜，平面迎光，第二面球面）
    % 返回：球面交点 zs、折射后斜率 slope、与光轴交点 zcross
    R = f_mm*(n-1);                  % 球面半径 (mm)，中心在顶点左侧
    if h_mm == 0
        zs = 0; slope = 0; zcross = f_mm; return;   % 近轴光线
    end
    if h_mm >= R
        zs = NaN; slope = NaN; zcross = NaN; return;
    end
    sinh = h_mm/R;
    cosi = sqrt(1 - sinh^2);         % 入射角余弦（入射光为 (1,0)）
    s = n*sinh;
    if s >= 1
        zs = NaN; slope = NaN; zcross = NaN; return;   % 全反射
    end
    cost = sqrt(1 - s^2);            % 折射角余弦
    % 矢量斯涅尔：k_t = n*k_i + (cost - n*cosi)*N,  N=(cosi,sinh) 为外法线
    kx = n + (cost - n*cosi)*cosi;
    kh = (cost - n*cosi)*sinh;
    slope = kh/kx;                   % 负值：光线向轴偏折
    zs = -R + sqrt(R^2 - h_mm^2);    % 球面交点 z 坐标
    zcross = zs - h_mm/slope;        % 与光轴交点
end
