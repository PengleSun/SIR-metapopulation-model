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
p_values = 0:0.02:0.32;  % 迁移率p的范围 - y轴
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
        
        fprintf('p = %.3f (%d/%d)\n', diff, p_idx, num_p);
        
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

%% 颜色方案
case_colors = [
    1 0 0;    % 红色 - 幂律-幂律
    0 0 1;    % 蓝色 - 幂律-泊松
    0 0.5 0;  % 绿色 - 泊松-幂律
    0.5 0 0.5 % 紫色 - 泊松-泊松
];

%% 第六步：创建3D图（标记每个迁移率下的峰值点并用线连接）
figure('Position', [100, 100, 1400, 1000]);

for case_idx = 1:num_cases
    subplot(2, 2, case_idx);
    
    % 准备三维数据
    X = repmat(tspan', 1, num_p);  % 时间矩阵
    Y = repmat(p_values, length(tspan), 1);  % 迁移率矩阵
    Z = zeros(length(tspan), num_p);  % 染病者人数矩阵
    
    % 填充Z矩阵
    for p_idx = 1:num_p
        I_data = I_all{case_idx, p_idx};
        t_data = t_all{case_idx, p_idx};
        
        if length(I_data) == length(tspan)
            Z(:, p_idx) = I_data;
        else
            Z(:, p_idx) = interp1(t_data, I_data, tspan, 'linear', 'extrap');
        end
    end
    
    % 创建表面图
    surf(X, Y, Z, 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    
    % 设置颜色映射
    colormap(parula);
    hc = colorbar;
    ylabel(hc, 'I(t)');
    
    % 设置视角
    view(45, 30);
    
    % 添加标签
    xlabel('Time', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Mobility rate', 'FontSize', 11, 'FontWeight', 'bold');
    zlabel('The number of infectious individuals', 'FontSize', 11, 'FontWeight', 'bold');
    
    title(sprintf('%s', cases{case_idx, 1}), 'FontSize', 12, 'FontWeight', 'bold');
    
    % 设置网格
    grid off;
    box on;
    
    % 设置坐标轴范围
    xlim([0, max(tspan)]);
    ylim([min(p_values), max(p_values)]);
    zlim([0, max(max(Z)) * 1.1]);
    
    % ============ 在3D图上标记每个迁移率下的峰值点 ============
    hold on;
    
    % 准备峰值点数据
    peak_X = peak_times(case_idx, :);  % 峰值时间
    peak_Y = p_values;                 % 迁移率
    peak_Z = peak_values(case_idx, :); % 峰值人数
    
    % 绘制峰值点连线（红色粗线）
    plot3(peak_X, peak_Y, peak_Z, ...
          'r-', 'LineWidth', 4, 'Marker', 'none');
    
    % 标记每个迁移率下的峰值点
    for p_idx = 1:num_p
        % 绘制峰值点（大黄色圆点）
        scatter3(peak_X(p_idx), peak_Y(p_idx), peak_Z(p_idx), ...
                 120, 'o', ...
                 'MarkerFaceColor', 'yellow', ...
                 'MarkerEdgeColor', 'red', ...
                 'LineWidth', 2); 
    end
    
    hold off;
end
