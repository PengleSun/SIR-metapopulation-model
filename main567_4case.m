%% 清除工作空间
clear
clc

%% 参数初始化
global m Pop lambda gamma alpha1 alpha2 diff w0 w theta kmaxreal r c phi1 phi2
m = 100;                  % 地区总数（子种群总数）；
nave = 1000;              % 子种群平均人口规模
Pop = m * nave;           % 总人口；
lambda = 0.09;           % 传染率；
gamma = 0.2;              % 恢复率；
alpha1 = 2.6;             % 幂律系数(种群内部)；
alpha2 = 2.05;            % 幂律系数(r)；
phi1 = 3.3856;            % 泊松系数(种群内部)
phi2 = 2.1759;            % 泊松系数(r)
w0 = 1;
theta = 0.5;
infectiveseeds = floor(Pop * 0.01); % 染病人数

%% 时间范围和迁移率设置
tspan = 0:1:500;  % 时间范围 - x轴
p_values = 0:0.02:0.3;  % 迁移率p的范围 - y轴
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

%% 存储结构初始化
% 存储每个网络组合、每个迁移率、每个子种群的染病者时间序列
I_all_populations = cell(num_cases, num_p, m);
t_all_populations = cell(num_cases, num_p, m);
selected_populations_info = cell(num_cases, 3); % 存储每个case选择的3个子种群信息

%% ========== 首先构建一次元网络（集合种群网络）来确定固定的子种群选择 ==========
fprintf('首先构建集合种群网络来确定固定子种群选择...\n');
[meta_degree, meta_V, meta_link] = degreedis(m, 2.5); % 幂律
meta_kmaxreal = max(find(meta_V));
[meta_nodedegree, meta_sumdeg] = degreesequence(m, meta_V, meta_kmaxreal);

% 计算每个子种群的预期人口规模（基于元网络度分布）
ktheta = 0;
for k = 2:meta_kmaxreal
    ktheta = ktheta + k^(1 + theta) * (meta_V(k) / m);
end

n_expected = zeros(1, m);
for i = 1:m
    n_expected(i) = floor(nave * meta_nodedegree(i)^(1 + theta) / ktheta);
end

% 构建元网络邻接矩阵来计算子种群外面的度
[meta_A] = Netbuilt(m, meta_link, meta_sumdeg);

% 计算每个子种群在元网络中的度（外面的度）
meta_node_degrees_outside = sum(meta_A, 2);  % 每一行的和就是该子种群的外面度

% 计算集合种群网络（元网络）的平均度
meta_avg_degree = mean(meta_node_degrees_outside);
fprintf('集合种群网络平均度: %.2f\n', meta_avg_degree);

% 寻找最接近平均度的子种群（排除子种群1）
valid_indices = 2:m;  % 排除子种群1
meta_degrees_excluding_1 = meta_node_degrees_outside(valid_indices);
[~, idx_in_valid] = min(abs(meta_degrees_excluding_1 - meta_avg_degree));
avg_degree_idx = valid_indices(idx_in_valid);
avg_degree_value = meta_node_degrees_outside(avg_degree_idx);

% 排序元网络度（外面的度），选择最小度（排除子种群1）
[sorted_meta_degrees, sorted_indices_by_meta] = sort(meta_node_degrees_outside);

% 找到最小度的子种群（排除子种群1）
low_degree_candidates = sorted_indices_by_meta(sorted_indices_by_meta ~= 1);
if isempty(low_degree_candidates)
    fixed_low_idx = 2;  % 如果只有子种群1，选择子种群2
else
    fixed_low_idx = low_degree_candidates(1);  % 选择排除1后的最小度子种群
end
outside_degree_low = meta_node_degrees_outside(fixed_low_idx);

% 找到最大度的子种群
fixed_high_idx = sorted_indices_by_meta(end);
outside_degree_high = sorted_meta_degrees(end);

% 中度子种群选择最接近平均度的子种群（已排除子种群1）
fixed_mid_idx = avg_degree_idx;
outside_degree_mid = avg_degree_value;

fprintf('\n======= 固定选择的子种群 (基于集合种群网络的度) =======\n');
fprintf('低度子种群: 子种群%d (度=%.2f) - 最小度（排除子种群1）\n', fixed_low_idx, outside_degree_low);
fprintf('中度子种群: 子种群%d (度=%.2f) - 最接近平均度(%.2f)（排除子种群1）\n', fixed_mid_idx, outside_degree_mid, meta_avg_degree);
fprintf('高度子种群: 子种群%d (度=%.2f) - 最大度\n', fixed_high_idx, outside_degree_high);

% 存储元网络信息以便后续使用
meta_info.meta_A = meta_A;
meta_info.meta_nodedegree = meta_nodedegree;
meta_info.meta_sumdeg = meta_sumdeg;
meta_info.meta_link = meta_link;
meta_info.ktheta = ktheta;
meta_info.meta_avg_degree = meta_avg_degree;

%% 存储每个case的子种群度信息（内部网络）
population_degrees_all_cases = cell(num_cases, 3); % 存储每个case的三个子种群度和索引
all_pop_internal_degrees = cell(num_cases, m); % 存储每个case所有子种群的内部网络度

%% 主循环：对每种网络组合和每种迁移率进行模拟
for case_idx = 1:num_cases
    case_name = cases{case_idx, 1};
    internal_type = cases{case_idx, 2};
    r_type = cases{case_idx, 3};
    
    fprintf('\n正在处理情况 %d/%d: %s\n', case_idx, num_cases, case_name);
    
    %% 首先构建固定的网络结构（与迁移率无关的部分）
    % 使用相同的元网络结构
    meta_A = meta_info.meta_A;
    meta_nodedegree = meta_info.meta_nodedegree;
    ktheta = meta_info.ktheta;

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

    %% ========== 计算每个子种群的内部网络平均度 ==========
    fprintf('  计算子种群内部网络平均度...\n');
    pop_internal_degrees = zeros(1, m);
    for i = 1:m
        % 计算子种群i的内部网络平均度
        if ~isempty(nodedegree{i})
            pop_internal_degrees(i) = mean(nodedegree{i});
        else
            pop_internal_degrees(i) = 0;
        end
        all_pop_internal_degrees{case_idx, i} = pop_internal_degrees(i);
    end
    
    % 显示内部网络度信息
    fprintf('  内部网络平均度范围: %.2f 到 %.2f\n', min(pop_internal_degrees), max(pop_internal_degrees));
    
    % 使用固定的三个子种群索引（基于集合种群网络）
    low_deg_idx = fixed_low_idx;
    mid_deg_idx = fixed_mid_idx;
    high_deg_idx = fixed_high_idx;
    
    % 获取这三个子种群的内部网络度
    low_internal_deg = pop_internal_degrees(low_deg_idx);
    mid_internal_deg = pop_internal_degrees(mid_deg_idx);
    high_internal_deg = pop_internal_degrees(high_deg_idx);
    
    % 存储选择的信息
    selected_populations_info{case_idx, 1} = low_deg_idx;
    selected_populations_info{case_idx, 2} = mid_deg_idx;
    selected_populations_info{case_idx, 3} = high_deg_idx;
    
    % 存储度值信息：外面度 + 内部度
    population_degrees_all_cases{case_idx, 1} = [low_deg_idx, outside_degree_low, low_internal_deg];
    population_degrees_all_cases{case_idx, 2} = [mid_deg_idx, outside_degree_mid, mid_internal_deg];
    population_degrees_all_cases{case_idx, 3} = [high_deg_idx, outside_degree_high, high_internal_deg];
    
    fprintf('\n  ===== 选择的子种群信息 =====\n');
    fprintf('  低度子种群: 子种群%d (外面度=%.2f, 内部度=%.2f)\n', low_deg_idx, outside_degree_low, low_internal_deg);
    fprintf('  中度子种群: 子种群%d (外面度=%.2f, 内部度=%.2f) - 最接近集合种群平均度\n', mid_deg_idx, outside_degree_mid, mid_internal_deg);
    fprintf('  高度子种群: 子种群%d (外面度=%.2f, 内部度=%.2f)\n', high_deg_idx, outside_degree_high, high_internal_deg);
    fprintf('  ====================================\n');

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
    y0_base(kmaxreal(1) + 2) = 50;
    y0_base(2) = V{1}(2) - 50;
    for k = 3:kmaxreal(1)
        y0_base(k) = V{1}(k);
    end
    % 其他子种群情况
    h0 = 3 * kmaxreal(1);
    for i = 2:m
        for k = 1:kmaxreal(i)
            y0_base(h0 + k) = V{i}(k);
        end
        h0 = h0 + 3 * kmaxreal(i);
    end
    
    %% 对不同迁移率进行模拟
    for p_idx = 1:num_p
        diff = p_values(p_idx);  % 设置当前迁移率
        
        fprintf('  迁移率 p = %.3f (%d/%d)\n', diff, p_idx, num_p);
        
        % 运行模拟
        [t, Y] = ode45(@meta2, tspan, y0_base, options);
        
        % 提取每个子种群的染病者数据
        for pop_idx = 1:m
            % 计算该子种群在ODE向量中的起始位置
            if pop_idx == 1
                start_pos = 0;
            else
                start_pos = 3 * sum(kmaxreal(1:pop_idx-1));
            end
            
            % 提取该子种群的染病者数据
            pop_I = zeros(length(t), 1);
            for time = 1:length(t)
                for k = 1:kmaxreal(pop_idx)
                    pop_I(time) = pop_I(time) + Y(time, start_pos + kmaxreal(pop_idx) + k);
                end
            end
            
            % 存储结果
            I_all_populations{case_idx, p_idx, pop_idx} = pop_I;
            t_all_populations{case_idx, p_idx, pop_idx} = t;
        end
    end
end

%% 创建分析图表：三种子种群在不同迁移率下的染病者变化
figure('Position', [100, 100, 1600, 1200]);

% 颜色方案
case_colors = [
    1 0 0;    % 红色 - 幂律-幂律
    0 0 1;    % 蓝色 - 幂律-泊松
    0 0.5 0;  % 绿色 - 泊松-幂律
    0.5 0 0.5 % 紫色 - 泊松-泊松
];

% 设置线型
line_styles = {'-', '--', ':', '-.'};
p_line_styles = {'-', '--', ':'}; % 三种迁移率的线型

% 选择几个代表性的迁移率
selected_p_indices = [1, floor(num_p/2), num_p];
selected_p_values = p_values(selected_p_indices);
num_selected_p = length(selected_p_indices);

% 为每个网络组合创建子图
for case_idx = 1:num_cases
    % 获取选择的子种群索引和度值
    low_info = population_degrees_all_cases{case_idx, 1};
    mid_info = population_degrees_all_cases{case_idx, 2};
    high_info = population_degrees_all_cases{case_idx, 3};
    
    low_idx = low_info(1);
    low_meta_deg = low_info(2);
    low_internal_deg = low_info(3);
    
    mid_idx = mid_info(1);
    mid_meta_deg = mid_info(2);
    mid_internal_deg = mid_info(3);
    
    high_idx = high_info(1);
    high_meta_deg = high_info(2);
    high_internal_deg = high_info(3);
    
    %% 子图1：低度子种群
    subplot(4, 3, (case_idx-1)*3 + 1);
    hold on;
    
    legend_handles = [];
    legend_labels = {};
    
    for p_idx = 1:num_selected_p
        p_val = selected_p_values(p_idx);
        p_val_idx = selected_p_indices(p_idx);
        
        % 获取数据
        t_data = t_all_populations{case_idx, p_val_idx, low_idx};
        I_data = I_all_populations{case_idx, p_val_idx, low_idx};
        
        if ~isempty(I_data)
            h = plot(t_data, I_data, ...
                 'LineWidth', 2, ...
                 'LineStyle', p_line_styles{p_idx}, ...
                 'Color', case_colors(case_idx, :));
            
            % 存储图例句柄和标签
            legend_handles = [legend_handles, h];
            legend_labels = [legend_labels, {sprintf('b=%.3f', p_val)}];
        end
    end
    
    title(sprintf('%s\nsubpopulation%d (degree=%.2f)', cases{case_idx, 1}, low_idx, low_meta_deg), ...
          'FontSize', 11, 'FontWeight', 'bold');
    xlabel('time');
    ylabel('The number of infectious individuals');
    grid off;
    box on;
    
    % 添加图例，显示线型含义（迁移率）
    if ~isempty(legend_handles)
        legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
    end
    
    xlim([0, max(tspan)]);
    hold off;
    
    %% 子图2：中度子种群
    subplot(4, 3, (case_idx-1)*3 + 2);
    hold on;
    
    legend_handles = [];
    legend_labels = {};
    
    for p_idx = 1:num_selected_p
        p_val = selected_p_values(p_idx);
        p_val_idx = selected_p_indices(p_idx);
        
        % 获取数据
        t_data = t_all_populations{case_idx, p_val_idx, mid_idx};
        I_data = I_all_populations{case_idx, p_val_idx, mid_idx};
        
        if ~isempty(I_data)
            h = plot(t_data, I_data, ...
                 'LineWidth', 2, ...
                 'LineStyle', p_line_styles{p_idx}, ...
                 'Color', case_colors(case_idx, :));
            
            % 存储图例句柄和标签
            legend_handles = [legend_handles, h];
            legend_labels = [legend_labels, {sprintf('b=%.3f', p_val)}];
        end
    end
    
    title(sprintf('%s\nsubpopulation%d (degree=%.2f)', cases{case_idx, 1}, mid_idx, mid_meta_deg), ...
          'FontSize', 11, 'FontWeight', 'bold');
    xlabel('time');
    ylabel('The number of infectious individuals');
    grid off;
    box on;
    
    if ~isempty(legend_handles)
        legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
    end
    
    xlim([0, max(tspan)]);
    hold off;
    
    %% 子图3：高度子种群
    subplot(4, 3, (case_idx-1)*3 + 3);
    hold on;
    
    legend_handles = [];
    legend_labels = {};
    
    for p_idx = 1:num_selected_p
        p_val = selected_p_values(p_idx);
        p_val_idx = selected_p_indices(p_idx);
        
        % 获取数据
        t_data = t_all_populations{case_idx, p_val_idx, high_idx};
        I_data = I_all_populations{case_idx, p_val_idx, high_idx};
        
        if ~isempty(I_data)
            h = plot(t_data, I_data, ...
                 'LineWidth', 2, ...
                 'LineStyle', p_line_styles{p_idx}, ...
                 'Color', case_colors(case_idx, :));
            
            % 存储图例句柄和标签
            legend_handles = [legend_handles, h];
            legend_labels = [legend_labels, {sprintf('b=%.3f', p_val)}];
        end
    end
    
    title(sprintf('%s\nsubpopulation%d (degree=%.2f)', cases{case_idx, 1}, high_idx, high_meta_deg), ...
          'FontSize', 11, 'FontWeight', 'bold');
    xlabel('time');
    ylabel('The number of infectious individuals');
    grid off;
    box on;
    
    if ~isempty(legend_handles)
        legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
    end
    
    xlim([0, max(tspan)]);
    hold off;
end

% % 添加全局颜色说明
% subplot(3, 4, 12);  % 最后一个子图用于说明颜色
% axis off;
% text(0.1, 0.9, '颜色表示网络组合类型:', 'FontSize', 12, 'FontWeight', 'bold');
% text(0.1, 0.8, '红色: 幂律-幂律', 'Color', [1 0 0], 'FontSize', 11);
% text(0.1, 0.7, '蓝色: 幂律-泊松', 'Color', [0 0 1], 'FontSize', 11);
% text(0.1, 0.6, '绿色: 泊松-幂律', 'Color', [0 0.5 0], 'FontSize', 11);
% text(0.1, 0.5, '紫色: 泊松-泊松', 'Color', [0.5 0 0.5], 'FontSize', 11);
% text(0.1, 0.4, '线型表示迁移率:', 'FontSize', 12, 'FontWeight', 'bold');
% text(0.1, 0.3, '实线: p=0.000 (低迁移率)', 'FontSize', 11);
% text(0.1, 0.2, '虚线: p=0.150 (中迁移率)', 'FontSize', 11);
% text(0.1, 0.1, '点线: p=0.300 (高迁移率)', 'FontSize', 11);
% text(0.1, -0.1, sprintf('固定选择子种群: %d(度=%.2f), %d(度=%.2f), %d(度=%.2f)\n集合种群平均度: %.2f', ...
%     fixed_low_idx, outside_degree_low, fixed_mid_idx, outside_degree_mid, fixed_high_idx, outside_degree_high, meta_avg_degree), ...
%     'FontSize', 11, 'Color', 'b');

%% 创建对比图表：相同子种群类型在不同网络组合下的比较
figure('Position', [100, 100, 1400, 1000]);

% 选择中等迁移率作为代表
mid_p_idx = floor(num_p/2);
mid_p_value = p_values(mid_p_idx);

% 子图1：低度子种群对比（子种群X）
subplot(3, 1, 1);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    low_info = population_degrees_all_cases{case_idx, 1};
    low_idx = low_info(1);
    low_meta_deg = low_info(2);
    low_internal_deg = low_info(3);
    
    % 获取数据
    t_data = t_all_populations{case_idx, mid_p_idx, low_idx};
    I_data = I_all_populations{case_idx, mid_p_idx, low_idx};
    
    if ~isempty(I_data)
        h = plot(t_data, I_data, ...
             'LineWidth', 2.5, ...
             'LineStyle', line_styles{case_idx}, ...
             'Color', case_colors(case_idx, :));
        
        % 存储图例句柄和标签
        legend_handles = [legend_handles, h];
        legend_labels = [legend_labels, {sprintf('%s (subpopulation%d, degree=%.2f)', ...
            cases{case_idx, 1}, low_idx, low_meta_deg)}];
    end
end

xlabel('time');
ylabel('The number of infectious individuals');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 10);
end

xlim([0, max(tspan)]);
hold off;

% 子图2：中度子种群对比（子种群Y）
subplot(3, 1, 2);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    mid_info = population_degrees_all_cases{case_idx, 2};
    mid_idx = mid_info(1);
    mid_meta_deg = mid_info(2);
    mid_internal_deg = mid_info(3);
    
    % 获取数据
    t_data = t_all_populations{case_idx, mid_p_idx, mid_idx};
    I_data = I_all_populations{case_idx, mid_p_idx, mid_idx};
    
    if ~isempty(I_data)
        h = plot(t_data, I_data, ...
             'LineWidth', 2.5, ...
             'LineStyle', line_styles{case_idx}, ...
             'Color', case_colors(case_idx, :));
        
        % 存储图例句柄和标签
        legend_handles = [legend_handles, h];
        legend_labels = [legend_labels, {sprintf('%s (subpopulation%d, degree=%.2f)', ...
            cases{case_idx, 1}, mid_idx, mid_meta_deg)}];
    end
end

xlabel('time');
ylabel('The number of infectious individual');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 10);
end

xlim([0, max(tspan)]);
hold off;

% 子图3：高度子种群对比（子种群Z）
subplot(3, 1, 3);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    high_info = population_degrees_all_cases{case_idx, 3};
    high_idx = high_info(1);
    high_meta_deg = high_info(2);
    high_internal_deg = high_info(3);
    
    % 获取数据
    t_data = t_all_populations{case_idx, mid_p_idx, high_idx};
    I_data = I_all_populations{case_idx, mid_p_idx, high_idx};
    
    if ~isempty(I_data)
        h = plot(t_data, I_data, ...
             'LineWidth', 2.5, ...
             'LineStyle', line_styles{case_idx}, ...
             'Color', case_colors(case_idx, :));
        
        % 存储图例句柄和标签
        legend_handles = [legend_handles, h];
        legend_labels = [legend_labels, {sprintf('%s (subpopulation%d, degree=%.2f)', ...
            cases{case_idx, 1}, high_idx, high_meta_deg)}];
    end
end

xlabel('time');
ylabel('The number of infectious individual');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 10);
end

xlim([0, max(tspan)]);
hold off;


%% 创建峰值分析图表
figure('Position', [100, 100, 1200, 800]);

% 存储峰值数据
peak_data = zeros(num_cases, num_p, 3); % [case_idx, p_idx, 子种群类型]

% 计算峰值
for case_idx = 1:num_cases
    for p_idx = 1:num_p
        % 低度子种群峰值
        I_data = I_all_populations{case_idx, p_idx, fixed_low_idx};
        if ~isempty(I_data)
            peak_data(case_idx, p_idx, 1) = max(I_data);
        end
        
        % 中度子种群峰值
        I_data = I_all_populations{case_idx, p_idx, fixed_mid_idx};
        if ~isempty(I_data)
            peak_data(case_idx, p_idx, 2) = max(I_data);
        end
        
        % 高度子种群峰值
        I_data = I_all_populations{case_idx, p_idx, fixed_high_idx};
        if ~isempty(I_data)
            peak_data(case_idx, p_idx, 3) = max(I_data);
        end
    end
end

% 子图1：低度子种群峰值随迁移率变化
subplot(1, 3, 1);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    h = plot(p_values, squeeze(peak_data(case_idx, :, 1)), ...
         'LineWidth', 2.5, ...
         'Color', case_colors(case_idx, :));
    
    legend_handles = [legend_handles, h];
    legend_labels = [legend_labels, {sprintf('%s (subpopulation%d)', cases{case_idx, 1}, fixed_low_idx)}];
end

title(sprintf('degree=%.2f)', fixed_low_idx, outside_degree_low), ...
      'FontSize', 12, 'FontWeight', 'bold');
xlabel('mobility rate');
ylabel('peak prevalence');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
end

hold off;

% 子图2：中度子种群峰值随迁移率变化
subplot(1, 3, 2);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    h = plot(p_values, squeeze(peak_data(case_idx, :, 2)), ...
         'LineWidth', 2.5, ...
         'Color', case_colors(case_idx, :));
    
    legend_handles = [legend_handles, h];
    legend_labels = [legend_labels, {sprintf('%s (subpopulation%d)', cases{case_idx, 1}, fixed_mid_idx)}];
end

xlabel('mobility rate');
ylabel('peak prevalence');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
end

hold off;

% 子图3：高度子种群峰值随迁移率变化
subplot(1, 3, 3);
hold on;

legend_handles = [];
legend_labels = {};

for case_idx = 1:num_cases
    h = plot(p_values, squeeze(peak_data(case_idx, :, 3)), ...
         'LineWidth', 2.5, ...
         'Color', case_colors(case_idx, :));
    
    legend_handles = [legend_handles, h];
    legend_labels = [legend_labels, {sprintf('%s (subpopulation%d)', cases{case_idx, 1}, fixed_high_idx)}];
end

xlabel('mobility rate');
ylabel('peak prevalence');
grid off;
box on;

if ~isempty(legend_handles)
    legend(legend_handles, legend_labels, 'Location', 'best', 'FontSize', 9);
end

hold off;
