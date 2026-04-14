function [nodedegree, sumdeg] = degreesequence(n, V, kmax)
% degreesequence 根据节点度分布生成度序列，并标记所属子种群
% 输入n为对应子种群总节点数，V为不同度节点数量，kmax为最大度值，subpop_index用于指定子种群（1表示子种群1，2表示子种群2）

rng(1); % 种子值，固定值

nodedegree = zeros(n, 1); % 存储每个节点的度
disordered = randperm(n); % 返回一个从1到n的随机排列数组
i = 1;
for k = 2:kmax
    add = 0; % 计数器变量，记录已赋予当前度值k的节点个数
    while add < V(k)
        j = disordered(i);
        nodedegree(j) = k; % 将度k随机赋给一个节点
        add = add + 1;
        if i < n
            i = i + 1;
        end
    end
end

sumdeg = zeros(n, 1); % 存储从第一个节点到第n个节点的度数累加和序列
sumdeg(1) = nodedegree(1);
for i = 2:n
    sumdeg(i) = sumdeg(i - 1) + nodedegree(i);
end

end