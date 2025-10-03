function group = create_groups(group_vector)
    % group_vector: 例如 [300, 90, 6, 4] 表示300個獨立粒子，90個G(1)，6個G(2)，4個G(3)
    
    total_particles = sum(group_vector);
    group = zeros(total_particles, 1);
    
    current_index = 1;
    for i = 1:length(group_vector)
        group_size = group_vector(i);
        
        if i == 1
            % 第一個元素：獨立粒子（群組0）
            group(current_index:current_index+group_size-1) = 0;
        else
            % 其他元素：群組粒子（群組編號從1開始）
            group(current_index:current_index+group_size-1) = i-1;
        end
        
        current_index = current_index + group_size;
    end
end