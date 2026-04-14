%% 清除工作空间
clear
clc

%% 参数初始化
global m Pop lambda  gamma alpha1 alpha2 diff w0 w theta kmaxreal r c phi1 phi2
m = 100;                  % 地区总数（子种群总数）；
nave = 1000;              % 子种群平均人口规模
Pop=m*nave;               % 总人口；
lambda = 0.09;            % 传染率；
gamma = 0.2;              % 恢复率；
alpha1 =2.6;              % 幂律系数(种群内部)；
phi1=3.3856;              % 泊松系数(种群内部)
alpha2 =2.05;             % 幂律系数(r)；
phi2=2.1759;              % 泊松系数(r)
diff=0.03;                % 迁移率
w0 = 1;
w = zeros(m);             % 权重矩阵
theta = 0.5;
%% 子种群之间的网络（固定该网络邻接矩阵以及边权重）
[meta_degree, meta_V, meta_link] = degreedis(m, 2.5);
meta_kmaxreal = max(find(meta_V));
[meta_nodedegree, meta_sumdeg] = degreesequence(m, meta_V, meta_kmaxreal);
[meta_A] = Netbuilt(m, meta_link, meta_sumdeg); 
% 子种群间的边权重
for i = 1:m
    for j = 1:m
        if meta_A(i, j) ~= 0
            w(i, j) = w0 * (meta_nodedegree(i) * meta_nodedegree(j))^theta;
        end
    end
end
% 判断网络是否强连通
% 假设 w 是一个100x100的迁移概率矩阵

% 条件1: 无“单向隔绝”的迁移路径（即图是强连通的）
% 通过检查有向图的强连通分量数量是否为1来判断
G = digraph(w);
[bins, ~] = conncomp(G, 'Type', 'strong');
isStronglyConnected = (numel(unique(bins)) == 1);

% 条件2: 无“孤立子种群”（即没有全零的行，每个种群至少有一个出边到其他种群）
% 检查是否存在某一行全为零（注意：自迁移概率w(i,i)可能非零，但条件要求对其他种群的迁移概率）
% 根据条件描述：对所有其他子种群j≠i，迁移概率w(i,j)=0 → 孤立子种群
% 因此，对于每个种群i，如果所有j≠i的w(i,j)都为零，则是孤立的。

% 创建掩码矩阵，忽略对角线（自迁移）
mask = ones(size(w));
mask(1:size(w,1)+1:end) = 0; % 将对角线置为零
% 检查每行（除对角元素外）是否全为零
rowSumsWithoutDiagonal = sum(w .* mask, 2);
hasIsolated = any(rowSumsWithoutDiagonal == 0);

% 输出结果
if isStronglyConnected
    disp('满足条件1: 无“单向隔绝”的迁移路径');
else
    disp('不满足条件1: 存在“单向隔绝”的迁移路径');
end

if ~hasIsolated
    disp('满足条件2: 无“孤立子种群”');
else
    disp('不满足条件2: 存在“孤立子种群”');
end

% 同时判断两个条件是否都满足
if isStronglyConnected && ~hasIsolated
    disp('该迁移概率矩阵同时满足条件1和条件2');
else
    disp('该迁移概率矩阵不满足所有条件');
end
% 归一化
% 计算 w 矩阵的行和
row_sum = sum(w, 2);
for i = 1:m
    for j = 1:m
        if row_sum(i) ~= 0    % 避免除以零的错误
            w(i, j) = w(i, j) / row_sum(i);
        end
    end
end

%% 子种群初始内部网络
% 计算度的 theta 阶矩（用于计算每个子种群的个体数）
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
kmaxreal = zeros(m, 1); % 存储每个子种群的最大度
nodedegree = cell(m, 1);
sumdeg = cell(m, 1);
A = cell(m, 1);
% 构建网络
for i = 1:m
    % [degree{i}, V{i}, link(i)] = degreedis(n(i), alpha1); % 子种群内部是幂律网络
    [degree{i}, V{i}, link(i)] = degreedis2(n(i), phi1); % 子种群内部是泊松网络
    kmaxreal(i) = max(find(V{i}));
    [nodedegree{i}, sumdeg{i}] = degreesequence(n(i), V{i}, kmaxreal(i));
    [A{i}] = Netbuilt(n(i), link(i), sumdeg{i}); 
end

%% 计算 r(i,k）
% 幂律概率
r = cell(m); 
for i =  1:m
    r{i}= zeros(1, kmaxreal(i)); 
    for k = 1:kmaxreal(i)
        r{i}(k) = k^(-alpha2) / sum((1:kmaxreal(i)).^(-alpha2));
    end
end
% 
% % 泊松概率
% r = cell(m);
% for i = 1:m
%     r{i}= zeros(1, kmaxreal(i));
%     for k = 1:kmaxreal(i)
%         r{i}(k) = ((phi2^k * exp(-phi2)) / factorial(k))/(sum(phi2.^(1:kmaxreal(i))*exp(-phi2)./factorial((1:kmaxreal(i)))));% 计算泊松概率
%     end
% end

%% 计算c
c=zeros(1,m);
k0=0;
for i=1:m
    for k=1:kmaxreal(i)
        c(i)=c(i)+k*r{i}(k);
    end
    k0=k0+2*kmaxreal(i);
end
%%----------------------------计算基本再生数-----------------------------%%
%% 求解全局稳定的平衡点
% 构建矩阵 A 和向量 b 用于线性方程组 Ax = b_vec
A = zeros(m+1,m);
for i = 1:m
    for j = 1:m
        if i == j
            A(i,j) = -1;
        else
            A(i,j) = w(j,i);
        end
    end
end
A(m+1,:) = ones(1,m); % 最后一行表示约束条件 sum(Ni) = N_total

b_vec = zeros(m+1,1);
b_vec(m+1) = Pop;

% 全局渐近稳定平衡点
N=lsqminnorm(A,b_vec);

%% 求解无病平衡点
% 生成 A_i 矩阵(m个)
A_i=cell(m);
for i = 1:m
    [A_i{i}] = generate_A_i(diff, c(i), kmaxreal(i));
end
% 生成矩阵 J
J = blkdiag(A_i{:});
% 生成向量b0_vec
b0_vec=zeros(1,sum(kmaxreal));
e0=0;
for i=1:m
    x=sum(w(:,i).*N);
    for k =1:kmaxreal(i)
        b0_vec(e0+k)=(-1)*diff*x*r{i}(k);
    end
    e0=e0+kmaxreal(i);
end
% 无病平衡点
S0=lsqminnorm(J,b0_vec');
%% 计算beta
beta=cell(1,m);
S=cell(1,m);
for i=1:m
    beta{i}=zeros(1,kmaxreal(i));
    S{i}=zeros(1,kmaxreal(i));
end
% 将无病平衡点转化为S{i}(k)形式
a0=1;
for i=1:m
    for k = 1:kmaxreal(i)
        S{i}(k)=S0(a0+k-1);
    end
    a0=a0+kmaxreal(i);
end
% 计算beta{i}(k)
for i=1:m
    for k = 1:kmaxreal(i)
        beta{i}(k)= (lambda*k)/sum((1:kmaxreal(i)).*S{i}(1:kmaxreal(i)));
    end
end

%% 计算基本再生数
% 计算矩阵F
F_all = cell(m, 1);
for i=1:m
    F_all{i}=zeros(kmaxreal(i),kmaxreal(i));
    for  p = 1:kmaxreal(i)
        for  q = 1:kmaxreal(i)
            F_all{i}(p,q)=q*beta{i}(p)*S{i}(p);
        end
    end
end
F = blkdiag(F_all{:});

%% 计算矩阵V
% 定义V_i
V_all = cell(m);
for i = 1:m
    V_i = zeros(kmaxreal(i), kmaxreal(i));
    for p = 1:kmaxreal(i)
        for q = 1:kmaxreal(i)
            if p == 1
                if q == 1
                    V_i(p, q) = diff*(c(i)+1) + gamma;
                elseif q == 2
                    V_i(p, q) = (-2) * diff;
                end
            elseif p == kmaxreal(i)
                if q == kmaxreal(i)
                    V_i(p, q) = diff*(kmaxreal(i)+1) + gamma;
                elseif q == kmaxreal(i)-1
                    V_i(p, q) = (-1)*diff * c(i);
                end
            else
                if q == p-1
                    V_i(p, q) = -diff * c(i);
                elseif q == p
                    V_i(p, q) = diff * (c(i) + p + 1) + gamma;
                elseif q == p+1
                    V_i(p, q) = -(p+1) * diff;
                end
            end
        end
    end
    V_all{i} = V_i;
end


% 初始化矩阵V
V=cell(m,m);
for i = 1:m 
    for j=1:m
        V{i,j}=zeros(kmaxreal(i),kmaxreal(j));
    end
end

% 计算矩阵V
for i= 1:m
    for j = 1:m
        if i ==j
            V{i,i}=V_all{i}; % 对角线矩阵
        else
            for p= 1:kmaxreal(i)
                for q=1:kmaxreal(j)
                    V{i,j}(p,q)=w(j,i)*(-1)*diff*r{i}(p);
                end
            end

        end
    end
end
V_matrix = cell2mat(V); % 将元胞数组转化为矩阵形式
%% 求矩阵V的逆以及FV-1的谱半径
M=F*inv(V_matrix);
R0=max(abs(eigs(M,1,'largestabs')))
