%% 清除工作空间
clear
clc

%% 参数初始化
global m Pop lambda gamma alpha1 alpha2 diff w0 w theta kmaxreal r c phi1 phi2
m = 100;                  % 地区总数（子种群总数）
nave = 1000;              % 子种群平均人口规模
Pop = m * nave;           % 总人口
lambda = 0.09;           % 传染率
gamma = 0.2;              % 恢复率
alpha1 = 2.6;             % 幂律系数(种群内部)
alpha2 = 2.05;            % 幂律系数(r)
phi1 = 3.3856;            % 泊松系数(种群内部)
phi2 = 2.1759;            % 泊松系数(r)
w0 = 1;
theta = 0.5;

%% 时间范围和迁移率设置
tspan = 0:1:500;  % 时间范围
p_values = 0:0.1:0.9;  % 迁移率p的范围
num_p = length(p_values);

%% ODE选项
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 1);

%% 定义四种网络分布组合情况
cases = {
    'PLD-PLD',   'power', 'power';
    'PLD-PD',   'power', 'poisson';
    'PD-PLD',   'poisson', 'power';
    'PD-PD',   'poisson', 'poisson';
};

num_cases = size(cases, 1);

%% 预分配存储数组
final_R_values = zeros(num_cases, num_p);  % 存储最终累积恢复者人数

%% 主循环：对每种网络组合和每种迁移率进行模拟
for case_idx = 1:num_cases
    case_name = cases{case_idx, 1};
    internal_type = cases{case_idx, 2};
    r_type = cases{case_idx, 3};
    
    fprintf('正在处理情况 %d/%d: %s\n', case_idx, num_cases, case_name);
    
    %% 首先构建固定的网络结构（与迁移率无关的部分）
    [meta_degree, meta_V, meta_link] = degreedis(m, 2.5); % 幂律
    meta_kmaxreal = max(find(meta_V));
    [meta_nodedegree, meta_sumdeg] = degreesequence(m, meta_V, meta_kmaxreal);
    [meta_A] = Netbuilt(m, meta_link, meta_sumdeg); 

    % 子种群间的边权重（基础权重，与迁移率无关）
    w = zeros(m);
    for i = 1:m
        for j = 1:m
            if meta_A(i, j) ~= 0
                w(i, j) = w0 * (meta_nodedegree(i) * meta_nodedegree(j))^theta;
            end
        end
    end

    % 归一化基础权重
    row_sum = sum(w, 2);
    for i = 1:m
        for j = 1:m
            if row_sum(i) ~= 0
                w(i, j) = w(i, j) / row_sum(i);
            end
        end
    end

    %% 子种群初始内部网络（固定）
    % 计算度的 theta 阶矩
    ktheta = 0;
    for k = 2:meta_kmaxreal
        ktheta = ktheta + k^(1 + theta) * (meta_V(k) / m);
    end

    % 计算各子种群内的个体数
    Nsize = 0;
    n = zeros(1, m);
    for i = 1:m
        n(i) = floor(nave * meta_nodedegree(i)^(1 + theta) / ktheta);
        Nsize = Nsize + n(i);
    end

    if Nsize < Pop
        for i = 1:m
            n(i) = n(i) + 1;
            Nsize = Nsize + 1;
            if Nsize == Pop 
                break;
            end
        end
    end

    % 构建内部网络
    degree = cell(m, 1);
    V = cell(m, 1);
    link = zeros(m, 1);
    kmaxreal = zeros(m, 1);
    nodedegree = cell(m, 1);
    sumdeg = cell(m, 1);
    A = cell(m, 1);

    for i = 1:m
        if strcmp(internal_type, 'power')
            [degree{i}, V{i}, link(i)] = degreedis(n(i), alpha1); % 幂律网络
        else
            [degree{i}, V{i}, link(i)] = degreedis2(n(i), phi1); % 泊松网络
        end
        kmaxreal(i) = max(find(V{i}));
        [nodedegree{i}, sumdeg{i}] = degreesequence(n(i), V{i}, kmaxreal(i));
        [A{i}] = Netbuilt(n(i), link(i), sumdeg{i}); 
    end

    %% 计算 r(i,k) - 根据r类型选择
    r = cell(1, m); 
    for i = 1:m
        r{i} = zeros(1, kmaxreal(i));
        if strcmp(r_type, 'power')
            % 幂律概率
            for k = 1:kmaxreal(i)
                r{i}(k) = k^(-alpha2) / sum((1:kmaxreal(i)).^(-alpha2));
            end
        else
            % 泊松概率
            for k = 1:kmaxreal(i)
                r{i}(k) = ((phi2^k * exp(-phi2)) / factorial(k)) / ...
                          sum(phi2.^(1:kmaxreal(i)) .* exp(-phi2) ./ factorial(1:kmaxreal(i)));
            end
        end
    end

    %% 计算c
    c = zeros(1, m);
    for i = 1:m
        for k = 1:kmaxreal(i)
            c(i) = c(i) + k * r{i}(k);
        end
    end

    %% 初始化条件：子种群1度为2的个体中有50个染病者
    y0_base = zeros(3 * sum(kmaxreal), 1);
    % 子种群1的情况
    y0_base(kmaxreal(1) + 2) = 50;  % I(1,2)
    y0_base(2) = V{1}(2) - 50;      % S(1,2)
    for k = 3:kmaxreal(1)
        y0_base(k) = V{1}(k);       % S(1,k)
    end
    % 其他子种群情况
    h0 = 3 * kmaxreal(1);
    for i = 2:m
        for k = 1:kmaxreal(i)
            y0_base(h0 + k) = V{i}(k);  % S(i,k)
        end
        h0 = h0 + 3 * kmaxreal(i);
    end
    
    %% 对不同迁移率进行模拟
    for p_idx = 1:num_p
        diff = p_values(p_idx);  % 设置当前迁移率
        
        if mod(p_idx, 5) == 0  % 每5个迁移率输出一次进度
            fprintf('mobility rate= %.3f (%d/%d)\n', diff, p_idx, num_p);
        end
        
        % 运行模拟
        [t, Y] = ode45(@meta2, tspan, y0_base, options);
        
        % 处理结果：计算最终累积恢复者总人数
        total_R = 0;
        h0 = 0;
        for i = 1:m
            for k = 1:kmaxreal(i)
                % R(i,k)存储在第三个段中：h0 + 2*kmaxreal(i) + k
                total_R = total_R + Y(end, h0 + 2*kmaxreal(i) + k);
            end
            h0 = h0 + 3 * kmaxreal(i);
        end
        
        % 存储最终累积恢复者人数
        final_R_values(case_idx, p_idx) = total_R;
    end
end

%% 四种网络结构下迁移率p对累积恢复者人数的影响
figure('Position', [100, 100, 800, 600]);

% 颜色方案
case_colors = [
    1 0 0;    % 红色 - 幂律-幂律
    0 0 1;    % 蓝色 - 幂律-泊松
    0 0.5 0;  % 绿色 - 泊松-幂律
    0.5 0 0.5 % 紫色 - 泊松-泊松
];

% 线型和标记
line_styles = {'-', '--', ':', '-.'};
marker_styles = {'o', 's', '^', 'd'};

hold on;

% 绘制四条曲线 - 线条宽度设为5
for case_idx = 1:num_cases
    plot(p_values, final_R_values(case_idx, :), ...
         'LineWidth', 5, ...  % 线条宽度设为5
         'LineStyle', line_styles{case_idx}, ...
         'Color', case_colors(case_idx, :), ...
         'Marker', marker_styles{case_idx}, ...
         'MarkerSize', 6, ...
         'MarkerFaceColor', case_colors(case_idx, :), ...
         'MarkerEdgeColor', 'k', ...
         'DisplayName', cases{case_idx, 1});
end
box on;

% 设置图表属性 - 去掉标题
xlabel('Mobility rate', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Final size', 'FontSize', 14, 'FontWeight', 'bold');

% 设置坐标轴框的线宽为5
set(gca, 'LineWidth', 5);  % 坐标轴框线宽设为5

% 设置坐标轴范围
xlim([min(p_values), max(p_values)]);
ylim([0, max(final_R_values(:)) * 1.1]);

% 添加图例 - 图例外框线宽也设为5
legend('Location', 'best', 'FontSize', 11, 'Box', 'on', 'LineWidth', 5);

hold off;

%% 输出结束
fprintf('\n========== 模拟完成 ==========\n');
for case_idx = 1:num_cases
    [max_R, max_idx] = max(final_R_values(case_idx, :));
    fprintf('\n%s:\n', cases{case_idx, 1});
    fprintf('  最大恢复者: %.0f (p=%.3f)\n', max_R, p_values(max_idx));
    fprintf('  最小恢复者: %.0f (p=%.3f)\n', ...
        min(final_R_values(case_idx, :)), p_values(find(final_R_values(case_idx, :) == min(final_R_values(case_idx, :)), 1)));
end