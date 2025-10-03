function P_visualization()
    % 掃描 gamma 和 gamma_gc 兩個參數
    scan_gamma = linspace(0, 1, 11);      % x 軸：gamma
    scan_gamma_gc = linspace(0, 1, 11);   % y 軸：gamma_gc
    N = 400;
    mass = 1;
    radius = 0.008;

    % 使用時間創建唯一的檔案名稱
    data_filename = sprintf('%s_data.mat', datestr(now, 'yyyymmdd_HHMM'));    

    % 初始化數據存儲
    gamma_values = [];
    gammagc_values = [];
    pressure_values = [];
    max_momentum_values = [];
    
    % 雙重循環掃描兩個參數
    for i = 1:length(scan_gamma)
        for j = 1:length(scan_gamma_gc)
            gamma_val = scan_gamma(i);
            gamma_gc_val = scan_gamma_gc(j);
            
            % 計算壓力
            [pressure, max_momentum] = get_pressure_3d(N, mass, radius, gamma_val, gamma_gc_val);

            % 儲存數據
            gamma_values = [gamma_values; gamma_val];
            gammagc_values = [gammagc_values; gamma_gc_val];
            pressure_values = [pressure_values; pressure];
            max_momentum_values = [max_momentum_values; max_momentum];
            
        end
    end

    % 儲存數據到檔案（包含所有重要參數）
    save(data_filename, 'gamma_values', 'gammagc_values', ...
        'pressure_values', 'max_momentum_values', 'scan_gamma', 'scan_gamma_gc', ...
        'N', 'mass', 'radius');
    fprintf('模擬數據已儲存至: %s\n', data_filename);
    
    % 使用 gridplot 繪製 2D 彩色圖
    figure;
    [XX, YY, ZZ] = gridplot(gamma_values, gammagc_values, pressure_values, ...
                           '\gamma', '\gamma_{gc}', 'Pressure', 'contourf');
    title('Pressure vs. \gamma and \gamma_{gc}');
    colorbar;
    figure;
    [XX_mom, YY_mom, ZZ_mom] = gridplot(gamma_values, gammagc_values, max_momentum_values, ...
                                       '\gamma', '\gamma_{gc}', 'Max Momentum Change', 'contourf');
    title('Max Momentum Change vs. \gamma and \gamma_{gc}');
    colorbar;
end

function [mean_pressure, max_momentum] = get_pressure_3d(N, mass, radius, gamma_val, gamma_gc_val)
    % 參數
    L = [1, 1];
    L_wall = 2 * (L(1) + L(2));
    M = mass * ones(N, 1);
    R = radius * ones(N, 1);
    dt = 0.0002;
    t_end = 0.05;
    group_vector = [320, 10, 10, 10, 10, 10, 10, 10, 10]; % 這裡跟N要同步調整，N = sum(group_vector)，注意第一個index是獨立粒子
    group = create_groups(group_vector);
    n = 1;
    gamma_gc_prime = gamma_gc_val;
    T_eff = 10; % 定義溫度
    rng(5132004, 'twister');

    params = struct('L', L, 'L_wall', L_wall, 'M', M, 'R', R, 'dt', dt, ...
                    'group', group, 'n', n, 'gamma_gc', gamma_gc_val, ...
                    'gamma', gamma_val, 'gamma_gc_prime', gamma_gc_prime, ...
                    'T', T_eff);

    % 位置和速度初始化（與之前相同）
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

    % 模擬主循環
    t = 0;
    time_data = [];
    momentum_data = [];
    max_momentum_changes = [];
    
    while t < t_end
        [X, V, ~, ~, total_momentum_change, max_momentum_change] = colli(X, V, params);
        t = t + dt;
        time_data = [time_data; t];
        max_momentum_changes = [max_momentum_changes; max_momentum_change.value];
        
        if isempty(momentum_data)
            momentum_data = total_momentum_change;
        else
            momentum_data = [momentum_data; momentum_data(end) + total_momentum_change];
        end
    end

    % 計算平均壓力
    p_coeffs = polyfit(time_data, momentum_data, 1);
    mean_pressure = p_coeffs(1) / L_wall;
    max_momentum = max(max_momentum_changes);
end