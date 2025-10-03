function [X, V, pressure, total_momentum_change, max_momentum_change] = process_collisions(X, V, params)

    % 重要參數
    L = params.L;
    L_wall = params.L_wall;
    M = params.M;
    R = params.R;
    dt = params.dt;
    group = params.group;
    n = params.n;
    gamma = params.gamma;
    gamma_gc = params.gamma_gc;
    gamma_gc_prime = params.gamma_gc_prime;

    function unit_v_ig = calculate_group_force(particle_idx, X, group, n, current_group)
        % 如果當前粒子是獨立粒子（群組0），返回零向量
        if current_group == 0
            unit_v_ig = [0, 0];
            return;
        end
        
        % 找到相同群組的所有粒子（排除自己）
        same_group_indices = find(group == current_group);
        same_group_indices(same_group_indices == particle_idx) = [];
        
        if isempty(same_group_indices)
            unit_v_ig = [0, 0];
            return;
        end
        
        % 計算群組作用力
        sum_force = [0, 0];
        x_current = X(particle_idx, :);
        
        for j = 1:length(same_group_indices)
            other_idx = same_group_indices(j);
            x_other = X(other_idx, :);
            d = x_other - x_current;
            distance = norm(d);
            
            if distance > 0
                force = d / distance^(n+1);
                sum_force = sum_force + force;
            end
        end
        
        % 正規化
        if norm(sum_force) > 0
            unit_v_ig = sum_force / norm(sum_force);
        else
            unit_v_ig = [0, 0];
        end
    end

    % 初始化 total_momentum_change
    total_momentum_change = 0;
    pressure = 0;
    momentum_changes = zeros(size(X, 1), 1); % 記錄每個粒子的總動量變化

    % 左側牆面碰撞
    i = X(:, 1) < R;
    if any(i)
        pre_collision_momentum = M(i) .* V(i, 1);
        X(i, 1) = 2 * R(i) - X(i, 1);
        V(i, 1) = -V(i, 1);
        post_collision_momentum = M(i) .* V(i, 1);
        momentum_change = abs(post_collision_momentum - pre_collision_momentum);
        momentum_changes(i) = momentum_changes(i) + momentum_change;
        total_momentum_change = total_momentum_change + sum(momentum_change);
        pressure = total_momentum_change / (L_wall * dt);
    end

    % 右側牆面碰撞
    i = X(:, 1) > L(1) - R;
    if any(i)
        pre_collision_momentum = M(i) .* V(i, 1);
        X(i, 1) = 2 * (L(1) - R(i)) - X(i, 1);
        V(i, 1) = -V(i, 1);
        post_collision_momentum = M(i) .* V(i, 1);
        momentum_change = abs(post_collision_momentum - pre_collision_momentum);
        momentum_changes(i) = momentum_changes(i) + momentum_change;
        total_momentum_change = total_momentum_change + sum(momentum_change);
        pressure = total_momentum_change / (L_wall * dt);
    end

    % 底部牆面碰撞
    i = X(:, 2) < R;
    if any(i)
        pre_collision_momentum = M(i) .* V(i, 2);
        X(i, 2) = 2 * R(i) - X(i, 2);
        V(i, 2) = -V(i, 2);
        post_collision_momentum = M(i) .* V(i, 2);
        momentum_change = abs(post_collision_momentum - pre_collision_momentum);
        momentum_changes(i) = momentum_changes(i) + momentum_change;
        total_momentum_change = total_momentum_change + sum(momentum_change);
        pressure = total_momentum_change / (L_wall * dt);
    end

    % 頂部牆面碰撞
    i = X(:, 2) > L(2) - R;
    if any(i)
        pre_collision_momentum = M(i) .* V(i, 2);
        X(i, 2) = 2 * (L(2) - R(i)) - X(i, 2);
        V(i, 2) = -V(i, 2);
        post_collision_momentum = M(i) .* V(i, 2);
        momentum_change = abs(post_collision_momentum - pre_collision_momentum);
        momentum_changes(i) = momentum_changes(i) + momentum_change;
        total_momentum_change = total_momentum_change + sum(momentum_change);
        pressure = total_momentum_change / (L_wall * dt);
    end

    % 粒子間的碰撞處理
    D = sqrt((X(:,1) - X(:,1)').^2 + (X(:,2) - X(:,2)').^2); % 歐幾里德距離矩陣
    R_sum = R + R';
    [I, J] = find(tril(D < R_sum, -1)); % 抓出碰撞的粒子對
    for k = 1:length(I)
        x1 = X(I(k), :);
        x2 = X(J(k), :); % Positions of particles
        v1 = V(I(k), :);
        v2 = V(J(k), :); % Velocities of particles
        m1 = M(I(k)); m2 = M(J(k)); % Masses of particles
        r = R_sum(I(k), J(k)); % Combined radii

        % 計算碰撞時間
        dx = x1 - x2;
        dv = v1 - v2;
        b = dx * dv';
        a = dv * dv';
        d = dx * dx';
        t = (b + sqrt(b ^ 2 + a * (r ^ 2 - d))) / a;

        % 碰撞後粒子位置
        x1 = x1 - v1*t;
        x2 = x2 - v2*t;

        % 計算動量變化
        pre_v1 = v1;
        pre_v2 = v2;

        % Calculate the normal vector for collision response
        c = (v1-v2)*(x1-x2)' / norm(x1-x2)^2; 

        if ~isfinite(c) || d>r^2 || t > dt || t<0
            continue;
        end
        
        % 計算彈性碰撞速度和方向
        v_ic = v1-2*m2/(m1+m2)*c*(x1-x2);
        v_jc = v2-2*m1/(m1+m2)*c*(x2-x1);
        unit_v_ic = v_ic/norm(v_ic);
        unit_v_jc = v_jc/norm(v_jc);

        %% 我們的碰撞模型Part 2,3

        % 靠牆速度項
        v_wall_i = wall_force(x1, L);
        v_wall_j = wall_force(x2, L);

        % 獲取兩個碰撞粒子的群組
        group_i = group(I(k));
        group_j = group(J(k));

        % 計算各自的群組作用力
        unit_v_ig = calculate_group_force(I(k), X, group, n, group_i);
        unit_v_jg = calculate_group_force(J(k), X, group, n, group_j);

        % 根據群組關係選擇適當的 gamma 參數
        if group_i == 0
            % 獨立粒子，沒有群組力，設置 gamma_param_i 為 0
            gamma_param_i = 0;
        elseif group_i == group_j && group_i ~= 0
            % 同群組碰撞（且都不是獨立粒子）
            gamma_param_i = gamma_gc;
        else
            % 不同群組碰撞或涉及獨立粒子
            gamma_param_i = gamma_gc_prime;
        end

        if group_j == 0
            % 獨立粒子，沒有群組力，設置 gamma_param_j 為 0
            gamma_param_j = 0;
        elseif group_j == group_i && group_j ~= 0
            % 同群組碰撞（且都不是獨立粒子）
            gamma_param_j = gamma_gc;
        else
            % 不同群組碰撞或涉及獨立粒子
            gamma_param_j = gamma_gc_prime;
        end

        % 更新粒子 I(k) 的速度
        if norm(v_wall_i) > 0
            V(I(k),:) = ((1-gamma)*(1-gamma_param_i)*(unit_v_ic) + ...
                         (1-gamma)*gamma_param_i*(unit_v_ig) + ...
                         gamma*(v_wall_i)) / ...
                         norm((1-gamma)*(1-gamma_param_i)*(unit_v_ic) + ...
                              (1-gamma)*gamma_param_i*(unit_v_ig) + ...
                              gamma*(v_wall_i)) * norm(v_ic);
        else
            V(I(k),:) = ((1-gamma_param_i)*(unit_v_ic) + ...
                         gamma_param_i*(unit_v_ig)) / ...
                         norm((1-gamma_param_i)*(unit_v_ic) + ...
                              gamma_param_i*(unit_v_ig)) * norm(v_ic);
        end

        % 更新粒子 J(k) 的速度
        if norm(v_wall_j) > 0
            V(J(k),:) = ((1-gamma)*(1-gamma_param_j)*(unit_v_jc) + ...
                         (1-gamma)*gamma_param_j*(unit_v_jg) + ...
                         gamma*(v_wall_j)) / ...
                         norm((1-gamma)*(1-gamma_param_j)*(unit_v_jc) + ...
                              (1-gamma)*gamma_param_j*(unit_v_jg) + ...
                              gamma*(v_wall_j)) * norm(v_jc);
        else
            V(J(k),:) = ((1-gamma_param_j)*(unit_v_jc) + ...
                         gamma_param_j*(unit_v_jg)) / ...
                         norm((1-gamma_param_j)*(unit_v_jc) + ...
                              gamma_param_j*(unit_v_jg)) * norm(v_jc);
        end
        
        %% Part 1
        % V(I(k),:) = v_ic;
        % V(J(k),:) = v_jc;

        % 計算動量變化
        delta_p1 = m1 * norm(V(I(k), :) - pre_v1);
        delta_p2 = m2 * norm(V(J(k), :) - pre_v2);
        momentum_changes(I(k)) = momentum_changes(I(k)) + delta_p1;
        momentum_changes(J(k)) = momentum_changes(J(k)) + delta_p2;

        X(I(k),:)  = x1 + V(I(k),:)*(dt-t);
        X(J(k),:)  = x2 + V(J(k),:)*(dt-t);
    end

    % 找出最大動量變化
    [max_change, max_idx] = max(momentum_changes);
    max_momentum_change = struct('value', max_change, 'particle_idx', max_idx);
end