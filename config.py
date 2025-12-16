# ==========================================
# XPS分析配置文件 - Nd 3d 专用版
# ==========================================

# 1. 物理谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'Nd 3d',       # 必须与txt文件中的块名称匹配
    'target_lattice_be': 983.0,   # Nd 3d5/2 (Nd3+) 的典型结合能位置
    'peak_search_range': [980.0, 986.0], # 仅在 3d5/2 主峰区域寻找基准进行校准
    'photon_energy': 1486.69,     # Al K-alpha 源
}

# 2. 数据处理参数 (算法控制)
DATA_PROCESSING_CONFIG = {
    # 解析参数
    'parse_skip_header': 12,          # 跳过头部行数
    'interleave_check_ratio': 5,      # 强度/传输比阈值
    
    # 平滑参数 (Savgol Filter)
    'savgol_poly_order': 3,           
    'calibration_smooth_window': 11,  # 校准用（大窗口）
    'peak_finding_smooth_window': 7,  # 寻峰用（小窗口，保留细节）
    
    # Shirley 基线参数
    'shirley_anchor_window': 20,      # 计算基线端点时，寻找最小值的范围
    'shirley_max_iters': 50,          
    'shirley_tol': 1e-5               
}

# 3. 动态寻峰参数 (决定"眼睛"的敏锐度)
PEAK_DETECTION_CONFIG = {
    'prominence': 0.03,   # Nd峰通常比Ce锐利，稍微提高阈值以忽略噪音
    'width': 1.0,         # 最小峰宽
    'distance': 15,       # 最小峰间距 (防止把双峰的微小分裂误判)
    'height': 0.02,       # 绝对高度阈值
}

# 4. 拟合模型参数
FITTING_PARAMS = {
    # 初始猜测
    'initial_width_guess': 2.0,       # Nd峰宽通常在 1.5-2.5 eV
    'min_amplitude_guess': 0.02,      
    
    # 边界约束
    'width_min': 0.5,     
    'width_max': 6.0,     
    'center_drift': 2.0,  # 允许左右漂移 2eV
    
    # 求解器
    'solver_maxfev': 10000 
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    filename = f"XPS_{region_name.replace(' ', '_')}_Dynamic_Fit.png"
    
    return {
        'figure_size': (14, 7),
        
        # [关键修改] Nd 3d 跨度较大 (970 - 1020 eV)
        # 'x_axis_range': [1020, 970],  
        'x_axis_range': None,
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        'labels': {
            'title_metric': 'Nd 3d Analysis (Dynamic Fit)'
        },

        'title_fontsize': 12,
        'label_fontsize': 10,
        
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        
        'cmap': 'viridis', # 使用蓝绿渐变色
        
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': filename, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

# 6. 文件输入配置 (保持不变)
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