function v_wall = wall_force(x, L)
    % 檢查粒子 x 是否在牆壁附近，回傳 v_wall 方向向量
    v_wall = [0, 0];
    if x(1) <= 0.1 * L(1)
        v_wall = v_wall + [1, 0];   % 左牆 → 向右排斥
    elseif x(1) >= 0.9 * L(1)
        v_wall = v_wall + [-1, 0];  % 右牆 → 向左排斥
    end
    if x(2) <= 0.1 * L(2)
        v_wall = v_wall + [0, 1];   % 下牆 → 向上排斥
    elseif x(2) >= 0.9 * L(2)
        v_wall = v_wall + [0, -1];  % 上牆 → 向下排斥
    end
    % 規一化
    if norm(v_wall) > 0
        v_wall = v_wall / norm(v_wall);
    end
end