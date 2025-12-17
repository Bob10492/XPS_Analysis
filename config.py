import os  # [新增] 引入操作系统模块处理路径

# ==========================================
# XPS分析配置文件 - Sm 3d 专用版 (适配最新主程序)
# ==========================================

# 1. 物理谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'Sm 3d',       # 必须与txt文件中的块名称匹配
    'target_lattice_be': 1083.2,  # Sm 3d5/2 (Sm3+) 标准位置
    'peak_search_range': [1080.0, 1086.0], # 仅在 3d5/2 区域寻找主峰进行校准
    
    # [新增] 拟合感兴趣区域 (ROI) [min, max]
    # Sm 3d 跨度较大 (1070-1120 eV)，设置ROI可以剔除边缘噪音
    'fitting_roi': [1075.0, 1118.0], 
    
    'photon_energy': 1486.69,     
}

# 2. 数据处理参数
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,          
    'interleave_check_ratio': 5,      
    
    'savgol_poly_order': 3,           
    'calibration_smooth_window': 11,  
    'peak_finding_smooth_window': 7,  
    
    'shirley_anchor_window': 20,      # Sm峰宽，锚点窗口可以稍大
    'shirley_max_iters': 50,          
    'shirley_tol': 1e-5               
}

# 3. 动态寻峰参数
PEAK_DETECTION_CONFIG = {
    'prominence': 0.02,   # 适中阈值，抓取主峰和明显的卫星峰
    'width': 1.0,         
    'distance': 15,       # Sm双峰间距大(~27eV)，大间距防止误判
    'height': 0.01,       
}

# 4. 拟合模型参数
FITTING_PARAMS = {
    'initial_width_guess': 2.5,   # Sm峰通常较宽
    'min_amplitude_guess': 0.02,      
    
    'width_min': 0.5,     
    'width_max': 6.0,     
    'center_drift': 2.0,  
    
    'solver_maxfev': 10000 
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    
    # [修改] 定义输出文件夹路径
    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出"
    
    # [修改] 如果文件夹不存在，自动创建
    if not os.path.exists(output_dir):
        try:
            os.makedirs(output_dir)
            print(f"已创建输出文件夹: {output_dir}")
        except OSError as e:
            print(f"创建文件夹失败: {e}")
            # 如果创建失败，回退到当前目录
            output_dir = "."

    # [修改] 拼接完整路径
    base_filename = f"XPS_{region_name.replace(' ', '_')}_Analysis_Result.png"
    full_path = os.path.join(output_dir, base_filename)
    
    return {
        'figure_size': (14, 7),
        
        # 启用自动量程，防止数据截断
        'x_axis_range': None,   
        
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        'labels': {
            'title_metric': 'Sm 3d Analysis'
        },

        'title_fontsize': 12,
        'label_fontsize': 10,
        
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        
        'cmap': 'plasma', # 使用紫色系配色，区别于Nd/Ce
        
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': full_path, 'dpi': 300}  # [修改] 使用 full_path
    }

PLOTTING_CONFIG = get_plotting_config()

# 6. 文件输入配置
FILE_CONFIG = {
    'input_files': [
        'zhangshuning-SNPC.vms.txt',
        'zhangshuning-SNPC-noncrystl.vms.txt'
    ],
    'sample_names': [
        'SNDC (Untreated)',
        'SNDC (Amorphous)'
    ]
}