function V = repulsive_force(X, V, R, params)
D = sqrt((X(:,1) - X(:,1)').^2 + (X(:,2) - X(:,2)').^2);
R_sum = R + R';
[I, J] = find(tril(D <= 2*R_sum & D > R_sum, -1));

for k = 1:length(I)
    i = I(k);
    j = J(k);
    x1 = X(i, :);
    x2 = X(j, :);
    d_ij = D(i, j);
    r_ij = R(i) + R(j);
    n_ij = (x1 - x2) / d_ij; % 單位法向量
    t_ij = [-n_ij(2), n_ij(1)]; % 單位切向量
    v_rel = V(j,:) - V(i,:); % 注意方向：以i為主角
    v_rel_n = dot(v_rel, n_ij);        
    v_rel_t = dot(v_rel, t_ij);
    A_i_push = v_rel_n;
    A_i_slide = v_rel_t;
    B_i_push = R(i) * 0.01;
    B_i_slide = R(i) * 0.01;
    
    if v_rel_n > 0
        % pushing force
        v_push_i = A_i_push * exp((r_ij - d_ij) / B_i_push) * n_ij;
        v_push_j = -v_push_i;
    
        % sliding force
        v_slide_i = A_i_slide * exp((r_ij - d_ij) / B_i_slide) * t_ij;
        v_slide_j = -v_slide_i;
    
        V(i, :) = V(i, :) + v_push_i + v_slide_i;
        V(j, :) = V(j, :) + v_push_j + v_slide_j;
    end
end

% Wall repulsion
L = params.L;
wall_thickness = 0.1;
for i = 1:size(X,1)
    % Distance to each wall
    d_left = X(i,1);
    d_right = L(1) - X(i,1);
    d_bottom = X(i,2);
    d_top = L(2) - X(i,2);

    % Check proximity to each wall and apply force if within threshold
    if d_left < wall_thickness && d_left > R(i)
        n = [1, 0]; % normal vector pointing right (away from left wall)
        v_rel_n = dot(V(i,:), n);
        if v_rel_n < 0  % Only if moving toward the wall
            A = -v_rel_n;
            B = R(i)*0.01;
            v_wr = A * exp((R(i) - d_left) / B) * n;
            V(i,:) = V(i,:) + v_wr;
        end
    end

    if d_right < wall_thickness && d_right > R(i)
        n = [-1, 0]; % normal vector pointing left (away from right wall)
        v_rel_n = dot(V(i,:), n);
        if v_rel_n < 0
            A = -v_rel_n;
            B = R(i)*0.01;
            v_wr = A * exp((R(i) - d_right) / B) * n;
            V(i,:) = V(i,:) + v_wr;
        end
    end

    if d_bottom < wall_thickness && d_bottom > R(i)
        n = [0, 1]; % normal vector pointing up (away from bottom wall)
        v_rel_n = dot(V(i,:), n);
        if v_rel_n < 0
            A = -v_rel_n;
            B = R(i)*0.01;
            v_wr = A * exp((R(i) - d_bottom) / B) * n;
            V(i,:) = V(i,:) + v_wr;
        end
    end

    if d_top < wall_thickness && d_top > R(i)
        n = [0, -1]; % normal vector pointing down (away from top wall)
        v_rel_n = dot(V(i,:), n);
        if v_rel_n < 0
            A = -v_rel_n;
            B = R(i)*0.01;
            v_wr = A * exp((R(i) - d_top) / B) * n;
            V(i,:) = V(i,:) + v_wr;
        end
    end
end

end