function plot_colli(group_vector, mass, radius)
    % 使用群組向量法，例如: plot_colli([0, 100, 300], 1, 0.008);
    
    % 計算總粒子數
    N = sum(group_vector);
    
    % 重要參數
    L = [1, 1]; % 盒子大小
    L_wall = 2*(L(1)+L(2)); % 盒子周長
    M = mass*ones(N, 1); % 質量矩陣
    R = radius*ones(N, 1); % 半徑矩陣
    dt = 0.0002; % time steps
    t_end = 0.05; % 總共要模擬多久
    T_eff = 10; % 定義溫度
    
    % 使用群組向量法創建群組
    group = create_groups(group_vector);
    
    n = 1; % n次方反比定律
    gamma = 0.4;
    gamma_gc = 0.4;
    gamma_gc_prime = 0.2;

    params.L = L;
    params.L_wall = L_wall;
    params.M = M;
    params.R = R;
    params.dt = dt;
    params.group = group;
    params.n = n;
    params.gamma = gamma;
    params.gamma_gc = gamma_gc;
    params.gamma_gc_prime = gamma_gc_prime;
    params.T = T_eff;

    % 儲存壓力、能量、動量資料
    pressure_data = [];
    time_data1 = [];
    energy_data = [];
    time_data2 = [];
    momentum_data = [];
    time_data3 = [];
    
    %% 隨機初始位置

    % 計算網格點數量
    M_x = ceil(sqrt(N)); % x 方向網格點數量
    M_y = ceil(N/M_x); % y 方向網格點數量
    % 生成固定網格點
    x = linspace(4*radius, L(1)-4*radius, M_x); % x方向均勻分布
    y = linspace(4*radius, L(2)-4*radius, M_y); % y方向均勻分布
    [X, Y] = meshgrid(x, y); % 生成網格點座標
    X = [X(:), Y(:)]; % 將網格點轉為 (M_x*M_y)*2 的矩陣
    % 如果 M_x*M_y > N，只取前 N 個點
    if size(X, 1)>N
    X = X(1:N, :);
    end
    
    %% 初始速度
    rng(5132004, 'twister'); % 設定種子碼
    
    % Uniform分布
    v_rms = sqrt(750 * T_eff); % v_rms正比於根號T
    v_max = v_rms * sqrt(3);
    speed = linspace(0, v_max, N)';  % 均勻分布的速度大小
    theta = rand(size(X, 1), 1) * 2 * pi;                % 隨機方向
    V(:, 1) = speed .* cos(theta);                       % x 分量
    V(:, 2) = speed .* sin(theta);                       % y 分量
    initial_V = V;
    initial_speeds = sqrt(sum(initial_V.^2, 2));

    % % Rayleigh分布
    % v_rms = sqrt(750 * T_eff); % v_rms正比於根號T
    % sigma = v_rms / sqrt(2);   % Rayleigh分布的尺度參數
    % speed = sigma * sqrt(-2 * log(rand(N, 1)));  % Rayleigh分布
    % theta = rand(N, 1) * 2 * pi;                % 隨機方向
    % V(:, 1) = speed .* cos(theta);              % x 分量
    % V(:, 2) = speed .* sin(theta);              % y 分量
    % initial_V = V;
    % initial_speeds = sqrt(sum(initial_V.^2, 2));

    %%
      
    % 模擬主循環
    t = 0;
    while t < t_end
        [X, V, pressure, total_energy, total_momentum_change] = colli(X, V, params);

        % 更新壓力數據
        t = t + dt;
        time_data1 = [time_data1; t];
        pressure_data = [pressure_data; mean(pressure)];

        % 更新能量數據
        time_data2 = [time_data2; t];
        energy_data = [energy_data; total_energy];

        % 更新動量數據（保持原本的寫法）
        time_data3 = [time_data3; t];
        if isempty(momentum_data)
            momentum_data = total_momentum_change;
        else
            momentum_data = [momentum_data, momentum_data(end) + total_momentum_change];
        end
    end

    % 這裡可以寫當模擬終止時要做什麼事
    fprintf('哈囉.\n');

    %% 使用 polyfit 進行擬合
    p_coeffs = polyfit(time_data3, momentum_data, 1);
    p_fit = @(t) polyval(p_coeffs, t);

    % 計算數值導數 dp/dt 作為 F(t)
    time_fitting = linspace(min(time_data3), max(time_data3), 100); 
    dp_dt = gradient(p_fit(time_fitting), mean(diff(time_fitting)));  % 近似微分

    % 計算 P(t) = F(t)/L
    mean_pressure = dp_dt/L_wall;
    
    % 繪製累積動量 vs 時間圖
    figure('Name', 'Accumulated Momentum vs Time');
    plot(time_data3, momentum_data, 'b-', 'LineWidth', 2);
    grid on;
    xlabel('Time');
    ylabel('Accumulated Momentum');
    title('Accumulated Momentum vs Time');

    % 繪製壓力 vs 時間圖
    figure;
    hold on; grid on;
    plot(time_data3, pressure_data, 'b', 'LineWidth', 2, 'DisplayName', 'Orig.');
    plot(time_fitting, mean_pressure, 'r-', 'LineWidth', 2, 'DisplayName', 'aft. Fitting');
    xlabel('Time');
    ylabel('Pressure');
    title('Pressure vs Time');
    legend;
    hold off;
    
    % 繪製能量 vs 時間圖
    figure;
    hold on; grid on;
    plot(time_data2, energy_data, 'k-', 'LineWidth', 2);
    xlabel('Time');
    ylabel('Total Energy');
    title('Total Energy vs Time');
    ylim([1.4e6, 1.6e6]);
    hold off;

    % 繪製速度分布圖
    figure('Name', 'Speed Distribution Comparison');
    subplot(2,1,1);
    histogram(initial_speeds, 'BinWidth', 10, 'FaceColor', 'b');
    title('Initial Speed Distribution');
    xlabel('Speed');
    ylabel('Number of Particles');
    grid on;
    final_speeds = sqrt(sum(V.^2, 2));
    subplot(2,1,2);
    histogram(final_speeds, 'BinWidth', 10, 'FaceColor', 'r');
    title('Final Speed Distribution');
    xlabel('Speed');
    ylabel('Number of Particles');
    grid on;
end

