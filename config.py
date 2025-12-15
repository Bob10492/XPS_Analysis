# ==========================================
# XPS分析配置文件 - 全局控制中心
# ==========================================

# 1. 物理谱区配置 (根据元素修改这里)
SPECTRUM_CONFIG = {
    'region_name': 'Ce 3d',       # 必须与txt文件中的块名称匹配
    'target_lattice_be': 916.6,   # 校准基准：Ce4+ u''' 卫星峰
    'peak_search_range': [914.0, 919.0], # 校准峰搜索范围 [min, max]
    'photon_energy': 1486.69,     # Al K-alpha 源能量
}

# 2. 数据处理参数 (新增：控制平滑与基线)
DATA_PROCESSING_CONFIG = {
    # 解析参数
    'parse_skip_header': 12,          # 数据块开始后跳过的行数
    'interleave_check_ratio': 5,      # 判断交错数据的强度倍数阈值
    
    # 平滑参数 (Savgol Filter)
    'savgol_poly_order': 3,           # 多项式阶数
    'calibration_smooth_window': 11,  # 校准时的平滑窗口 (较大，防噪)
    'peak_finding_smooth_window': 7,  # 寻峰时的平滑窗口 (较小，保细节)
    
    # Shirley 基线参数
    'shirley_anchor_window': 20,      # 计算基线端点时，寻找最小值的范围(数据点数)
    'shirley_max_iters': 50,          # 最大迭代次数
    'shirley_tol': 1e-5               # 收敛阈值
}

# 3. 动态寻峰参数 (控制"眼睛"的灵敏度)
PEAK_DETECTION_CONFIG = {
    'prominence': 0.015,  # [关键] 相对突起高度 (0-1)，越小越灵敏，能抓到肩峰
    'width': 1.0,         # 最小峰宽 (数据点数)
    'distance': 10,       # 最小峰间距 (数据点数)
    'height': 0.02,       # 绝对高度阈值
}

# 4. 拟合模型参数 (控制拟合的自由度)
FITTING_PARAMS = {
    # 初始猜测
    'initial_width_guess': 1.5,       # 默认初始峰宽 (eV)
    'min_amplitude_guess': 0.02,      # 最小初始振幅 (防止极小值)
    
    # 边界约束
    'width_min': 0.5,     # 峰宽下限 (eV)
    'width_max': 5.0,     # 峰宽上限 (eV)
    'center_drift': 1.5,  # 允许峰位在寻峰结果基础上左右移动的范围 (eV)
    
    # 求解器参数
    'solver_maxfev': 10000 # 最大迭代次数 (防收敛失败)
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    # 自动生成文件名
    filename = f"XPS_{region_name.replace(' ', '_')}_Dynamic_Fit.png"
    
    return {
        'figure_size': (14, 7),
        'x_axis_range': [930, 875],   # Ce 3d 显示范围
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        'labels': {
            'title_metric': 'Dynamic Peak Fitting'
        },

        'title_fontsize': 12,
        'label_fontsize': 10,
        
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        
        'cmap': 'viridis', # 颜色映射
        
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