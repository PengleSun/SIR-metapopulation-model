%% 清除工作空间
clear
clc

%% 参数初始化
global m Pop lambda gamma alpha1 alpha2 diff w0 w theta kmaxreal r c phi1 phi2
m = 100;                  % 地区总数（子种群总数）；
nave = 1000;              % 子种群平均人口规模
Pop = m * nave;           % 总人口；
% lambda = 0.0045;           % 传染率；
lambda = 0.09;           % 传染率；
gamma = 0.2;              % 恢复率；
alpha1 = 2.6;             % 幂律系数(种群内部)；
alpha2 = 2.05;            % 幂律系数(r)；
phi1 = 3.3856;            % 泊松系数(种群内部)
phi2 = 2.1759;            % 泊松系数(r)
diff = 0.03;              % 迁移率
w0 = 1;
theta = 0.5;
infectiveseeds = floor(Pop * 0.01); % 染病人数

tspan = 0:1:500;  % 时间范围
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 1);

%% 定义四种网络分布组合情况
cases = {
    'PLD-PLD',   'power', 'power';
    'PLD-PD',   'power', 'poisson';
    'PD-PLD',   'poisson', 'power';
    'PD-PD',   'poisson', 'poisson';
};

%% 存储所有情况的累计恢复者数量结果
cumulative_recoveries = cell(4, 1); % 存储每种情况每个时间点的累计恢复者数量
case_names = cell(4, 1);
final_recoveries = zeros(4, 1); % 存储最终累计恢复者数量
time_points = cell(4, 1);

%% 对每种情况分别运行模拟（使用相同的初始条件）
for case_idx = 1:size(cases, 1)
    case_name = cases{case_idx, 1};
    internal_type = cases{case_idx, 2};
    r_type = cases{case_idx, 3};
    case_names{case_idx} = case_name;
    
    fprintf('正在模拟情况 %d/%d: %s\n', case_idx, size(cases, 1), case_name);
    
    %% 子种群之间的网络（固定该网络邻接矩阵以及边权重）
    [meta_degree, meta_V, meta_link] = degreedis(m, 2.5); % 幂律
    meta_kmaxreal = max(find(meta_V));
    [meta_nodedegree, meta_sumdeg] = degreesequence(m, meta_V, meta_kmaxreal);
    [meta_A] = Netbuilt(m, meta_link, meta_sumdeg); 

    % 子种群间的边权重
    w = zeros(m);
    for i = 1:m
        for j = 1:m
            if meta_A(i, j) ~= 0
                w(i, j) = w0 * (meta_nodedegree(i) * meta_nodedegree(j))^theta;
            end
        end
    end

    % 归一化
    row_sum = sum(w, 2);
    for i = 1:m
        for j = 1:m
            if row_sum(i) ~= 0
                w(i, j) = w(i, j) / row_sum(i);
            end
        end
    end

    %% 子种群初始内部网络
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

    % 初始化
    degree = cell(m, 1);
    V = cell(m, 1);
    link = zeros(m, 1);
    kmaxreal = zeros(m, 1);
    nodedegree = cell(m, 1);
    sumdeg = cell(m, 1);
    A = cell(m, 1);

    % 构建网络 - 根据内部类型选择
    for i = 1:m
        if strcmp(internal_type, 'power')
            [degree{i}, V{i}, link(i)] = degreedis(n(i), alpha1); % 子种群内部是幂律网络
        else
            [degree{i}, V{i}, link(i)] = degreedis2(n(i), phi1); % 子种群内部是泊松网络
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

    %% 使用相同的初始条件：子种群1度为2的个体中有50个染病者
    fprintf('  使用初始条件: 子种群1度为2的个体中有50个染病者\n');
    
    y0 = zeros(3 * sum(kmaxreal), 1);
    % 子种群1的情况
    y0(kmaxreal(1) + 2) = 50;
    y0(2) = V{1}(2) - 50;
    for k = 3:kmaxreal(1)
        y0(k) = V{1}(k);
    end
    % 其他子种群情况
    h0 = 3 * kmaxreal(1);
    for i = 2:m
        for k = 1:kmaxreal(i)
            y0(h0 + k) = V{i}(k);
        end
        h0 = h0 + 3 * kmaxreal(i);
    end
    
    % 运行模拟
    [t, Y] = ode45(@meta2, tspan, y0, options);
    
    % 存储时间点
    time_points{case_idx} = t;
    
    % 处理结果：计算累计恢复者数量
    recovery_count = zeros(length(t), 1); % 每个时间点的累计恢复者数量
    
    for time = 1:length(t)
        h0 = 0;
        total_R = 0;
        
        for i = 1:m
            for k = 1:kmaxreal(i)
                % R(i,k)存储在第三个段中：h0 + 2*kmaxreal(i) + k
                total_R = total_R + Y(time, h0 + 2*kmaxreal(i) + k);
            end
            h0 = h0 + 3 * kmaxreal(i);
        end
        
        recovery_count(time) = total_R;
    end
    
    % 存储结果
    cumulative_recoveries{case_idx} = recovery_count;
    final_recoveries(case_idx) = recovery_count(end);
    
    fprintf('  最终累计恢复者数量: %.0f (占%.1f%%)\n', final_recoveries(case_idx), final_recoveries(case_idx)/Pop*100);
end

%% 绘图 - 四种网络结构下的累计恢复者数量随时间变化
figure('Position', [100, 100, 900, 700]);

% 颜色设置
colors = [
    1 0 0;    % 红色 - 幂律-幂律
    0 0 1;    % 蓝色 - 幂律-泊松
    0 0.5 0;  % 绿色 - 泊松-幂律
    0.5 0 0.5 % 紫色 - 泊松-泊松
];

line_styles = {'-', '--', ':', '-.'};

hold on;

legend_handles = [];
legend_labels = {};

% 绘制四条曲线
for case_idx = 1:length(cumulative_recoveries)
    t_data = time_points{case_idx};
    R_data = cumulative_recoveries{case_idx};
    
    h = plot(t_data, R_data, ...
         'LineWidth', 5, ...  % 线条宽度设为5
         'LineStyle', line_styles{case_idx}, ...
         'Color', colors(case_idx, :), ...
         'DisplayName', case_names{case_idx});
    
    legend_handles = [legend_handles, h];
    legend_labels = [legend_labels, case_names{case_idx}];
end

% 设置图表属性
xlabel('time', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Recovered individuals', 'FontSize', 14, 'FontWeight', 'bold');

% 设置坐标轴外框线宽为5
set(gca, 'LineWidth', 5);

% 添加图例，设置图例外框线宽为3
legend(legend_handles, legend_labels, 'Location', 'southeast', 'FontSize', 12, ...
       'Box', 'on', 'LineWidth', 3);

% 关闭网格
grid off;
box on;

% 设置坐标轴范围
xlim([0, max(tspan)]);
ylim([0, max(final_recoveries) * 1.15]);

hold off;

%% 输出结束
for case_idx = 1:length(case_names)
    recovery_percent = final_recoveries(case_idx) / Pop * 100;
    fprintf('%s\t\t%.0f\t\t%.1f%%\n', ...
            case_names{case_idx}, ...
            final_recoveries(case_idx), ...
            recovery_percent);
end

fprintf('\n图像已生成：四种网络结构下累计恢复者数量随时间的变化\n');