import os

# ==========================================
# XPS分析配置文件 - 优化版 (支持手动调节锐利度)
# ==========================================

# 1. 物理谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'O 1s',        
    'target_lattice_be': 529.2,   
    'peak_search_range': [525.0, 534.0], 
    'fitting_roi': [522.0, 535.0], 
    'photon_energy': 1486.69,     
}

# 2. 数据处理参数
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,          
    'interleave_check_ratio': 5,      
    'savgol_poly_order': 3,           
    'calibration_smooth_window': 11,  
    'peak_finding_smooth_window': 7,  
    'shirley_anchor_window': 10,      
    'shirley_max_iters': 50,          
    'shirley_tol': 1e-5               
}

# 3. 动态寻峰参数
PEAK_DETECTION_CONFIG = {
    'prominence': 0.01,   
    'width': 0.8,         
    'distance': 1.5,      
    'height': 0.02,       
}

# 4. 拟合模型参数 (核心优化)
FITTING_PARAMS = {
    'initial_width_guess': 1.2,   
    'min_amplitude_guess': 0.02,      
    
    'width_min': 0.1,     
    'width_max': 2.0,     
    'center_drift': 2.0,  
    
    # [新增] 形状因子 Eta 控制 (0=纯高斯/圆润, 1=纯洛伦兹/尖锐)
    # 如果您觉得峰不够尖，请提高 initial_eta 和 eta_min
    'initial_eta': 0.9,   # 初始猜测：0.8 表示一开始就猜它是尖的
    'eta_min': 0.9,       # 下限：允许变成高斯，但保留一点点洛伦兹特征
    'eta_max': 1,       # 上限：允许变成纯洛伦兹
    
    'solver_maxfev': 10000 
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    
    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出"
    if not os.path.exists(output_dir):
        try: os.makedirs(output_dir)
        except: output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_Analysis_Result_500_(2).png"
    full_path = os.path.join(output_dir, base_filename)
    
    return {
        'figure_size': (14, 7),
        'x_axis_range': None,   
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        'labels': {'title_metric': 'O 1s Analysis'}, 
        'title_fontsize': 12,
        'label_fontsize': 10,
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        'cmap': 'coolwarm', 
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': full_path, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

# 6. 文件输入配置
FILE_CONFIG = {
    'input_files': [
        'ZSN.vms-2_Sample2.vms.txt'
    ],
    'sample_names': [
        'Sample 900 Red'
    ]
}