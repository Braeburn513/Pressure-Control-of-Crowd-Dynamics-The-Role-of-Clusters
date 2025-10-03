function [X, V, pressure, total_energy, total_momentum_change, max_momentum_change] = colli(X, V, params)

    % 重要參數
    M = params.M;
    R = params.R;
    dt = params.dt;
    T_eff = params.T;
    
    % 位置更新公式
    X = X + V * dt;

    % 趨向力部分
    delta_V_drv = driving_force(V, T_eff);

    % 排斥力部分
    V = repulsive_force(X, V, R, params);

    % 更新速度
    V = delta_V_drv + V;

    % 處理碰撞
    [X, V, pressure, total_momentum_change, max_momentum_change] = process_collisions(X, V, params);

    % 碰撞後更新能量
    kinetic_energy = 0.5*M.*sum(V.^2, 2);
    total_energy = sum(kinetic_energy);
end