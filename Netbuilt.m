function [A] = Netbuilt(n, link, sumdeg)
% Netbuilt 用于构造网络，返回网络邻接矩阵
% 输入n为对应子种群总节点数，link为总边数的2倍，sumdeg为节点度数累加和序列，subpop_index用于指定子种群（1表示子种群1，2表示子种群2）

rng(1); % 种子值，固定值

A = zeros(n); % 邻接矩阵初始化
edge = zeros(1, link); % 边索引数组初始化

% 将所有的边分配给所有的节点
for k = 1:link
    if k <= sumdeg(1)
        edge(k) = 1;
    else
        for i = 2:n
            if sumdeg(i - 1) < k && k <= sumdeg(i)
                edge(k) = i;
                break;
            end
        end
    end
end

h = link;
for k = 1:link / 2 % 每两条边表示一条实际的边（无向网络）
    failed = 0;
    while failed < 2 * link && h > 0
        % failed<2*link可以防止程序由于最后剩余的两个短边不满足if条件（即形成自环或重边）导致死循环
        % 遇到死循环的时候一定要找一个循环退出的条件，前提是要保证已经运行足够多次
        m1 = randi(h); % 随机找一条边m1
        i = edge(m1); % 根据所选边索引m1获取对应的节点i
        m2 = randi(h);
        j = edge(m2);
        if i ~= j && A(i, j) == 0 && A(j, i) == 0 % 若无重边，无自环，则连边
            A(i, j) = 1;
            A(j, i) = 1;
            if m1 < m2 % 数组中同时删除两个元素注意先删除数组中位置靠后的那一个
                edge = [edge(1:m1 - 1), edge(m1 + 1:m2 - 1), edge(m2 + 1:end)];
            else
                edge = [edge(1:m2 - 1), edge(m2 + 1:m1 - 1), edge(m1 + 1:end)];
            end
            h = h - 2;
            failed = 0;
            break;
        else
            failed = failed + 1;
        end
    end
end

end