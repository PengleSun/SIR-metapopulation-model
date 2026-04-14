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
p_values = 0:0.02:0.26;  % 迁移率p的范围 - y轴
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
I_all = cell(num_cases, num_p);
t_all = cell(num_cases, num_p);
peak_values = zeros(num_cases, num_p);  % 存储峰值人数
peak_times = zeros(num_cases, num_p);   % 存储峰值时间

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
        
        % 处理结果：计算染病者总人数
        total_I = zeros(length(t), 1);
        for time = 1:length(t)
            h0 = 0;
            I_temp = 0;
            for i = 1:m
                for k = 1:kmaxreal(i)
                    I_temp = I_temp + Y(time, h0 + kmaxreal(i) + k);
                end
                h0 = h0 + 3 * kmaxreal(i);
            end
            total_I(time) = I_temp;
        end
        
        % 存储结果
        I_all{case_idx, p_idx} = total_I;
        t_all{case_idx, p_idx} = t;
        
        % 计算峰值指标
        [peak_val, peak_idx] = max(total_I);
        peak_values(case_idx, p_idx) = peak_val;
        peak_times(case_idx, p_idx) = t(peak_idx);
    end
end

%% 创建一个新的专门图表：四种网络组合的峰值变化对比（标记最大峰值）
figure('Position', [100, 100, 1200, 800]);

% 颜色方案
case_colors = [
    1 0 0;    % 红色 - 幂律-幂律
    0 0 1;    % 蓝色 - 幂律-泊松
    0 0.5 0;  % 绿色 - 泊松-幂律
    0.5 0 0.5 % 紫色 - 泊松-泊松
];

% 设置更清晰的线型和标记
line_styles = {'-', '--', ':', '-.'};
marker_styles = {'o', 's', '^', 'd'};

% 存储每个网络组合的最大峰值信息
max_peak_info = cell(num_cases, 4); % [p值, 峰值, p索引, 时间]

hold on;

%% 第一步：绘制所有曲线并找到最大峰值点
for case_idx = 1:num_cases
    % 绘制峰值随迁移率变化曲线
    plot(p_values, peak_values(case_idx, :), ...
         'LineWidth', 5, ...
         'LineStyle', line_styles{case_idx}, ...
         'Color', case_colors(case_idx, :), ...
         'Marker', marker_styles{case_idx}, ...
         'MarkerSize', 8, ...
         'MarkerFaceColor', case_colors(case_idx, :), ...
         'MarkerEdgeColor', 'k', ...
         'DisplayName', cases{case_idx, 1});
    box on;
    grid off;
    
    % 找到最大峰值点
    [max_val, max_idx] = max(peak_values(case_idx, :));
    max_p = p_values(max_idx);
    max_time = peak_times(case_idx, max_idx);
    
    % 存储最大峰值信息
    max_peak_info{case_idx, 1} = max_p;
    max_peak_info{case_idx, 2} = max_val;
    max_peak_info{case_idx, 3} = max_idx;
    max_peak_info{case_idx, 4} = max_time;
    
    % 标记最大峰值点（用大星星标记）
    scatter(max_p, max_val, 250, 'h', ...
            'MarkerFaceColor', 'yellow', ...
            'MarkerEdgeColor', case_colors(case_idx, :), ...
            'LineWidth', 2.5, ...
            'HandleVisibility', 'off');
end

%% 第二步：智能标注最大峰值点（避免重叠）
% 为每个最大峰值点找到最佳标注位置
annotation_positions = cell(num_cases, 1);
for case_idx = 1:num_cases
    max_p = max_peak_info{case_idx, 1};
    max_val = max_peak_info{case_idx, 2};
    annotation_positions{case_idx} = [max_p, max_val];
end

% 调整标注位置（避免重叠）
adjusted_positions = adjust_max_peak_annotations(annotation_positions, p_values, peak_values);

% 绘制调整后的标注
for case_idx = 1:num_cases
    max_p = max_peak_info{case_idx, 1};
    max_val = max_peak_info{case_idx, 2};
    adj_pos = adjusted_positions(case_idx, :);
    
    % 添加箭头指向实际最大峰值点（如果需要）
    if abs(adj_pos(1) - max_p) > 0.01 || abs(adj_pos(2) - max_val) > 0.05*max_val
        annotation('arrow', 'LineWidth', 1.5, 'Color', [0.5 0.5 0.5], ...
                   'HeadLength', 8, 'HeadWidth', 6, ...
                   'X', [adj_pos(1), max_p], ...
                   'Y', [adj_pos(2), max_val]);
    end
    
    % 创建详细的标注文本
    annotation_text = {
        sprintf('maximum peak value');
        sprintf('p=%.3f', max_p);
        sprintf('I_{max}=%.0f', max_val);
    };
    
    % 在调整后的位置添加标注
    text(adj_pos(1), adj_pos(2), annotation_text, ...
         'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10, 'FontWeight', 'bold', ...
         'Color', case_colors(case_idx, :), ...
         'BackgroundColor', [1 1 1 0.95], ...
         'EdgeColor', case_colors(case_idx, :), ...
         'Margin', 4);
end

% 第三步：添加汇总表格
% 计算所有网络的最大峰值统计
all_max_peaks = cell2mat(max_peak_info(:, 2));
all_max_p = cell2mat(max_peak_info(:, 1));

% 找到全局最大峰值
[global_max_val, global_max_idx] = max(all_max_peaks);
global_max_p = all_max_p(global_max_idx);
global_max_case = cases{global_max_idx, 1};


%% 第四步：设置图表属性和图例
xlabel('Mobility rate', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('peak prevalence', 'FontSize', 14, 'FontWeight', 'bold');

% 创建自定义图例
legend_items = cell(num_cases + 1, 1);
legend_texts = cell(num_cases + 1, 1);

for case_idx = 1:num_cases
    legend_items{case_idx} = plot(NaN, NaN, ...
        'LineStyle', line_styles{case_idx}, ...
        'Color', case_colors(case_idx, :), ...
        'LineWidth', 3, ...
        'Marker', marker_styles{case_idx}, ...
        'MarkerSize', 8, ...
        'MarkerFaceColor', case_colors(case_idx, :));
    legend_texts{case_idx} = cases{case_idx, 1};
end

% 添加最大峰值点图例
legend_items{num_cases + 1} = scatter(NaN, NaN, 150, 'h', ...
    'MarkerFaceColor', 'yellow', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
legend_texts{num_cases + 1} = 'max peak prevalence';

legend([legend_items{:}], legend_texts, ...
       'Location', 'northwest', ...
       'FontSize', 11, ...
       'Box', 'off', ...
       'NumColumns', 2);

grid on;
box on;
xlim([min(p_values), max(p_values)]);
ylim([0, max(all_max_peaks) * 1.25]); % 增加一点空间给标注

hold off;

%% 辅助函数：调整最大峰值标注位置
function adjusted_positions = adjust_max_peak_annotations(positions, p_vals, peak_vals)
    num_annots = length(positions);
    adjusted_positions = zeros(num_annots, 2);
    
    if num_annots == 0
        return;
    end
    
    % 获取原始位置矩阵
    orig_pos = cell2mat(positions);
    
    % 获取数据范围
    p_range = range(p_vals);
    peak_range = range(peak_vals(:));
    
    % 最小间距
    min_p_spacing = p_range * 0.1;
    min_peak_spacing = peak_range * 0.1;
    
    % 初始化调整后的位置
    adjusted_positions = orig_pos;
    
    % 为每个标注分配一个方向（顺时针排列）
    angles = linspace(0, 2*pi, num_annots+1);
    angles = angles(1:end-1);
    
    % 计算偏移量（相对值）
    offset_distance = min(min_p_spacing, min_peak_spacing) * 0.8;
    
    % 按角度偏移每个标注
    for i = 1:num_annots
        offset_x = offset_distance * cos(angles(i));
        offset_y = offset_distance * sin(angles(i)) * 0.5; % y方向缩小一些
        
        adjusted_positions(i, 1) = orig_pos(i, 1) + offset_x;
        adjusted_positions(i, 2) = orig_pos(i, 2) + offset_y;
        
        % 确保在边界内
        adjusted_positions(i, 1) = min(max(adjusted_positions(i, 1), min(p_vals)), max(p_vals));
        adjusted_positions(i, 2) = min(max(adjusted_positions(i, 2), 0), max(peak_vals(:))*1.2);
    end
end