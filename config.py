# ==========================================
# XPS分析配置文件 - Ce 3d 动态寻峰版
# ==========================================

# 1. 谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'Ce 3d',       
    'target_lattice_be': 916.6,   # 校准基准：Ce4+ 的 u''' 卫星峰
    'peak_search_range': [914.0, 919.0],  # 在此范围内寻找基准峰进行校准
    'photon_energy': 1486.69,
}

# 2. 动态寻峰参数 (替代了固定的 initial_guess)
# 这些参数决定了代码“眼睛”的敏锐度
PEAK_DETECTION_CONFIG = {
    'prominence': 0.05,   # 峰的相对突起高度 (0-1)，越小能发现越微弱的峰
    'width': 1.0,         # 峰的最小宽度 (数据点数)
    'distance': 10,       # 两个峰之间的最小距离 (数据点数)，防止识别杂噪
    'height': 0.02,       # 峰的绝对高度阈值
}

# 3. 拟合约束 (适用于所有动态发现的峰)
FITTING_BOUNDS = {
    'width_min': 0.5,     # 峰宽下限 (eV)
    'width_max': 5.0,     # 峰宽上限 (eV)
    'center_drift': 1.5   # 允许峰位在寻峰结果基础上左右移动的范围 (eV)
}

# 4. 绘图配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    filename = f"XPS_{region_name.replace(' ', '_')}_Dynamic_Fit.png"
    
    return {
        'figure_size': (14, 7),
        'x_axis_range': [930, 875], 
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        # 标签
        'labels': {
            'title_metric': 'Dynamic Peak Fitting'
        },

        'title_fontsize': 12,
        'label_fontsize': 10,
        
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        
        # 动态峰的颜色映射 (使用colormap)
        'cmap': 'viridis', 
        
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': filename, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

# 5. 文件配置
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