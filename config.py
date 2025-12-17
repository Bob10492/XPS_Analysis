# ==========================================
# XPS分析配置文件 - O 1s 专用版 (适配最新主程序)
# ==========================================

# 1. 物理谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'O 1s',        # 必须与txt文件中的块名称匹配
    'target_lattice_be': 529.2,   # CeO2 晶格氧标准位置
    'peak_search_range': [525.0, 534.0], # 校准搜索范围
    
    # [新增] 拟合感兴趣区域 (ROI) [min, max]
    # 作用：裁剪掉左右两侧无用的背景数据，防止Shirley基线被远端数据拉偏
    # 根据你的描述，左底角在 536.5 eV，所以我们截断在 538.0 eV 左右是非常安全的
    'fitting_roi': [526.0, 538.0], 
    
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
    'prominence': 0.03,   
    'width': 0.8,         
    'distance': 1.5,      
    'height': 0.02,       
}

# 4. 拟合模型参数
FITTING_PARAMS = {
    'initial_width_guess': 1.2,   
    'min_amplitude_guess': 0.02,      
    
    'width_min': 0.5,     
    'width_max': 4.0,     
    'center_drift': 2.0,  
    
    'solver_maxfev': 10000 
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    filename = f"XPS_{region_name.replace(' ', '_')}_Analysis_Result.png"
    
    return {
        'figure_size': (14, 7),
        
        'x_axis_range': None,   
        
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        'labels': {
            'title_metric': 'O 1s Analysis' # 具体的比例会在代码中动态追加
        },

        'title_fontsize': 12,
        'label_fontsize': 10,
        
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        
        'cmap': 'coolwarm', 
        
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': filename, 'dpi': 300}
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