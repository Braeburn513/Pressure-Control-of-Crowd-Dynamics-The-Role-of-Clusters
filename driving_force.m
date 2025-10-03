function delta_V_drv = driving_force(V, T_eff)
    % 參數
    v_rms = sqrt(750 * T_eff); % v_rms正比於根號T
    v_desired = v_rms; % 期望速度大小(why v_desired = v_rms = sqrt(v_max² / 3)??????????)
    N = size(V, 1);
    e_hat = repmat([1, 0], N, 1);  % 期望方向單位向量 (N×2矩陣)
    
    % 計算driving force vector
    delta_V_drv = (v_desired .* e_hat - V);
end