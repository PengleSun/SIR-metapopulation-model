function [degree, V, link] = degreedis2(n, alpha)
% degreedis 返回指定子种群随机网络度分布，不同度节点数量，和总边数的2倍
% 输入n为对应子种群总节点数，alpha为泊松度分布系数

rng(1); % 种子值，固定值

kmax = floor(sqrt(n));
degree = zeros(kmax, 1);
V = zeros(kmax, 1);

TOT = 0;
for k = 2:kmax
    degree(k) = (alpha ^ k * exp(-alpha)) / factorial(k);
    TOT = TOT + degree(k);
end

% 确定度为k的节点数量
total = 0;
for k = 1:kmax
    V(k) = floor(n * degree(k) / TOT);
    total = total + V(k);
end

% 让节点数量总和total等于给定的总节点数n
while total < n
    for k = 2:kmax
        V(k) = V(k) + 1;
        total = total + 1;
        if total == n
            break;
        end
    end
end

% 计算总边数的2倍
link = 0;
for k = 1:kmax
    link = link + k * V(k);
end

if mod(link, 2) == 1 % 判断link的奇偶性
    V(2) = V(2) - 1;
    V(3) = V(3) + 1;
    link = link + 1;
end


end