% 生成 A_i 矩阵的函数
function A_i = generate_A_i(diff, c, kmax)
    A_i = zeros(kmax,kmax);
    for i = 1:kmax
        if i == 1
            A_i(i, i) = -diff * (c + 1);
            A_i(i, i + 1) = 2 * diff;
        elseif i == kmax
            A_i(i, i - 1) = diff * c;
            A_i(i, i) = -diff * (1 + kmax);
        else
            A_i(i, i - 1) = diff * c;
            A_i(i, i) = -diff * (c + i + 1);
            A_i(i, i + 1) = (i + 1) * diff;
        end
    end
end
