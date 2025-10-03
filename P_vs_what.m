% 看要掃描哪個參數，在function P_vs_what()裡面直接改: scan_what? = linspace(0, 1, 11);
% 記得for迴圈裡的內容也要改
% function mean_pressure = get_pressure(N, mass, radius, gamma_gc)的input和參數都要改

function P_vs_what()

    scan_gamma_gc = linspace(0, 1, 11);  
    N = 400;
    mass = 1;
    radius = 0.008;
    pressures = zeros(size(scan_gamma_gc));

    for i = 1:length(scan_gamma_gc)
        gamma_gc = scan_gamma_gc(i);
        pressures(i) = get_pressure(N, mass, radius, gamma_gc);
        fprintf('gamma_gc = %.2f -> pressure = %.4f\n', gamma_gc, pressures(i));
    end

    figure;
    plot(scan_gamma_gc, pressures, 'o-', 'LineWidth', 2);
    grid on;
    xlabel('\gamma_{gc}');
    ylabel('Pressure');
    title('Pressure vs. \gamma_{gc}');
end

function mean_pressure = get_pressure(N, mass, radius, gamma_gc) 
    % 參數
    L = [1, 1];
    L_wall = 2 * (L(1) + L(2));
    M = mass * ones(N, 1);
    R = radius * ones(N, 1);
    dt = 0.0002;
    t_end = 0.05;
    group_vector = [0, 100, 300]; % 這裡跟N要同步調整，N = sum(group_vector)，注意第一個index是獨立粒子
    group = create_groups(group_vector);
    n = 1;
    gamma = 0.2;
    gamma_gc_prime = gamma_gc;
    T_eff = 10; % 定義溫度
    rng(5132004, 'twister');

    params = struct('L', L, 'L_wall', L_wall, 'M', M, 'R', R, 'dt', dt, ...
                    'group', group, 'n', n, 'gamma_gc', gamma_gc, ...
                    'gamma', gamma, 'gamma_gc_prime', gamma_gc_prime, ...
                    'T', T_eff);

    M_x = ceil(sqrt(N));
    M_y = ceil(N / M_x);
    x = linspace(4 * radius, L(1) - 4 * radius, M_x);
    y = linspace(4 * radius, L(2) - 4 * radius, M_y);
    [X, Y] = meshgrid(x, y);
    X = [X(:), Y(:)];
    if size(X, 1) > N
        X = X(1:N, :);
    end
    
    % Uniform分布
    v_rms = sqrt(750 * T_eff); % v_rms正比於根號T
    v_max = v_rms * sqrt(3);
    speed = linspace(0, v_max, N)';
    theta = rand(N, 1) * 2 * pi;
    V = [speed .* cos(theta), speed .* sin(theta)];

    t = 0;
    time_data = [];
    momentum_data = [];
    max_momentum_changes = [];

    while t < t_end
        [X, V, ~, ~, total_momentum_change, max_momentum_change] = colli(X, V, params);
        t = t + dt;
        time_data = [time_data; t];
        
        if isempty(momentum_data)
            momentum_data = total_momentum_change;
        else
            momentum_data = [momentum_data; momentum_data(end) + total_momentum_change];
        end

        % 記錄最大動量變化
        max_momentum_changes = [max_momentum_changes; max_momentum_change.value];
    end

    % 顯示整個模擬期間的最大動量變化
    [overall_max, overall_idx] = max(max_momentum_changes);
    fprintf('最大動量變化: %.4f (粒子編號: %d)\n', overall_max, overall_idx);

    p_coeffs = polyfit(time_data, momentum_data, 1);
    mean_pressure = p_coeffs(1) / L_wall;
end