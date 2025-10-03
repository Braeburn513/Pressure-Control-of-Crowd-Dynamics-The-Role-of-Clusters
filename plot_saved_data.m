function plot_saved_data()
    % 顯示當前資料夾中的所有模擬數據檔案
    data_files = dir('*data.mat');
    
    if isempty(data_files)
        fprintf('找不到任何模擬數據檔案 (*data.mat)\n');
        return;
    end
    
    % 顯示可用的檔案列表
    fprintf('可用的模擬數據檔案:\n');
    for i = 1:length(data_files)
        fprintf('%d: %s\n', i, data_files(i).name);
    end
    
    % 讓使用者選擇要載入的檔案
    file_index = input('請輸入要載入的檔案編號: ');
    
    if file_index < 1 || file_index > length(data_files)
        fprintf('無效的選擇\n');
        return;
    end
    
    % 載入數據
    filename = data_files(file_index).name;
    fprintf('正在載入: %s\n', filename);
    data = load(filename);
    
    % 讓使用者選擇要畫哪種圖
    fprintf('\n請選擇圖形類型:\n');
    fprintf('1: 2D彩色分布圖\n');
    fprintf('2: 折線圖\n');
    plot_type = input('請輸入選擇 (1 或 2): ');
    
    if plot_type == 1
        % 繪製 2D 彩色圖
        plot_2d_contour(data.gamma_values, data.gammagc_values, ...
                       data.pressure_values, data.max_momentum_values);
    elseif plot_type == 2
        % 繪製折線圖
        plot_line_charts(data.gamma_values, data.gammagc_values, ...
                        data.pressure_values, data.max_momentum_values, ...
                        data.scan_gamma, data.scan_gamma_gc);
    else
        fprintf('無效的選擇\n');
        return;
    end
end

function plot_2d_contour(gamma_values, gammagc_values, pressure_values, max_momentum_values)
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

function plot_line_charts(gamma_values, gammagc_values, pressure_values, max_momentum_values, scan_gamma, scan_gamma_gc)
    % 讓使用者選擇要固定哪個參數
    fprintf('\n請選擇要固定的參數:\n');
    fprintf('1: 固定 gamma\n');
    fprintf('2: 固定 gamma_{gc}\n');
    fixed_param = input('請輸入選擇 (1 或 2): ');
    
    if fixed_param == 1
        % 固定 gamma，繪製 P vs gamma_gc
        fprintf('\n可用的 gamma 值: ');
        fprintf('%.2f ', scan_gamma);
        fprintf('\n');
        
        gamma_fixed = input('請輸入要固定的 gamma 值 (0-1): ');
        
        % 找到最接近的 gamma 值
        [~, idx] = min(abs(scan_gamma - gamma_fixed));
        gamma_selected = scan_gamma(idx);
        
        % 找出所有對應的資料點
        indices = find(abs(gamma_values - gamma_selected) < 1e-6);
        
        if isempty(indices)
            fprintf('找不到對應的資料點\n');
            return;
        end
        
        % 提取數據並排序
        selected_gammagc = gammagc_values(indices);
        selected_pressure = pressure_values(indices);
        selected_momentum = max_momentum_values(indices);
        
        % 按 gamma_gc 排序
        [selected_gammagc, sort_idx] = sort(selected_gammagc);
        selected_pressure = selected_pressure(sort_idx);
        selected_momentum = selected_momentum(sort_idx);
        
        % 繪製壓力圖
        figure;
        plot(selected_gammagc, selected_pressure, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
        xlabel('\gamma_{gc}');
        ylabel('Pressure');
        title(sprintf('Pressure vs. \\gamma_{gc} at \\gamma = %.2f', gamma_selected));
        grid on;
        
        % 繪製最大動量變化圖
        figure;
        plot(selected_gammagc, selected_momentum, 's-', 'LineWidth', 2, 'MarkerSize', 8, 'Color', [0.85 0.33 0.10]);
        xlabel('\gamma_{gc}');
        ylabel('Max Momentum Change');
        title(sprintf('Max Momentum Change vs. \\gamma_{gc} at \\gamma = %.2f', gamma_selected));
        grid on;
        
    elseif fixed_param == 2
        % 固定 gamma_gc，繪製 P vs gamma
        fprintf('\n可用的 gamma_{gc} 值: ');
        fprintf('%.2f ', scan_gamma_gc);
        fprintf('\n');
        
        gammagc_fixed = input('請輸入要固定的 gamma_{gc} 值 (0-1): ');
        
        % 找到最接近的 gamma_gc 值
        [~, idx] = min(abs(scan_gamma_gc - gammagc_fixed));
        gammagc_selected = scan_gamma_gc(idx);
        
        % 找出所有對應的資料點
        indices = find(abs(gammagc_values - gammagc_selected) < 1e-6);
        
        if isempty(indices)
            fprintf('找不到對應的資料點\n');
            return;
        end
        
        % 提取數據並排序
        selected_gamma = gamma_values(indices);
        selected_pressure = pressure_values(indices);
        selected_momentum = max_momentum_values(indices);
        
        % 按 gamma 排序
        [selected_gamma, sort_idx] = sort(selected_gamma);
        selected_pressure = selected_pressure(sort_idx);
        selected_momentum = selected_momentum(sort_idx);
        
        % 繪製壓力圖
        figure;
        plot(selected_gamma, selected_pressure, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
        xlabel('\gamma');
        ylabel('Pressure');
        title(sprintf('Pressure vs. \\gamma at \\gamma_{gc} = %.2f', gammagc_selected));
        grid on;
        
        % 繪製最大動量變化圖
        figure;
        plot(selected_gamma, selected_momentum, 's-', 'LineWidth', 2, 'MarkerSize', 8, 'Color', [0.85 0.33 0.10]);
        xlabel('\gamma');
        ylabel('Max Momentum Change');
        title(sprintf('Max Momentum Change vs. \\gamma at \\gamma_{gc} = %.2f', gammagc_selected));
        grid on;
        
    else
        fprintf('無效的選擇\n');
        return;
    end
end

function [XX, YY, ZZ] = gridplot(x, y, z, xlabel_str, ylabel_str, zlabel_str, plot_type)
    % 將數據網格化
    unique_x = unique(x);
    unique_y = unique(y);
    [XX, YY] = meshgrid(unique_x, unique_y);
    ZZ = griddata(x, y, z, XX, YY);
    
    % 繪圖
    if strcmp(plot_type, 'contourf')
        contourf(XX, YY, ZZ, 100, 'LineColor', 'none');
        colormap(jet);
    else
        surf(XX, YY, ZZ);
        shading interp;
    end
    
    xlabel(xlabel_str);
    ylabel(ylabel_str);
    title(zlabel_str);
end