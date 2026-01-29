import os

# ==========================================
# XPS分析配置文件 - O 1s 专用版 (最终优化版)
# ==========================================

# 1. 物理谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'O 1s',        # [关键] 必须与txt文件中的区域名称完全一致
    'target_lattice_be': 529.2,   # CeO2 晶格氧标准位置，用于校准
    
    # [校准范围] 设置得较宽，防止因荷电效应导致的巨大位移导致找不到峰
    'peak_search_range': [523.0, 533.0], 
    
    # [ROI 裁剪] 这是一个核心优化点
    # 裁剪掉 544eV 处的平直背景，只保留 526-538eV 的有效数据
    # 这能防止 Shirley 基线被远端背景拉成直线
    'fitting_roi': [523.0, 533.0], 
    
    'photon_energy': 1486.69,     
}

# 2. 数据处理参数
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,          
    'interleave_check_ratio': 5,      
    
    'savgol_poly_order': 3,           
    'calibration_smooth_window': 11,  
    'peak_finding_smooth_window': 7,  
    
    'shirley_anchor_window': 10,      # 小窗口锚点，避免被边缘截断数据架空基线
    'shirley_max_iters': 100,          
    'shirley_tol': 1e-5               
}

# 3. 动态寻峰参数
PEAK_DETECTION_CONFIG = {
    'prominence': 0.005,   # 阈值适中，过滤基线噪音
    'width': 0.8,         # O 1s 峰通常比较锐利
    'distance': 1.1,      # 晶格氧和空位氧靠得较近，允许小间距
    'height': 0.02,       
}

# 4. 拟合模型参数
FITTING_PARAMS = {
    'initial_width_guess': 1.2,   
    'min_amplitude_guess': 0.04,      
    
    'width_min': 0.1,     
    'width_max': 6.0,     # 放宽上限，适应可能变宽的缺陷峰
    'center_drift': 2.0,  # 允许较大的漂移以适应不完美的校准
    
    'solver_maxfev': 10000 
}

# 5. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    
    # 定义输出路径 (请根据需要修改路径)
    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出"
    
    # 自动创建文件夹
    if not os.path.exists(output_dir):
        try: os.makedirs(output_dir)
        except: output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_Analysis_Result_900_还原.png"
    full_path = os.path.join(output_dir, base_filename)
    
    return {
        'figure_size': (14, 7),
        'x_axis_range': None,   # 设为 None，启用智能自动量程
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Normalized Intensity (a.u.)',
        
        # 标题会自动追加 "Vacancy Ratio: xx%" 的计算结果
        'labels': {'title_metric': 'O 1s Analysis'}, 
        
        'title_fontsize': 12,
        'label_fontsize': 10,
        'data_point': {'color': '#888888', 'size': 10, 'alpha': 0.4, 'label': 'Raw Data'},
        'fit_curve': {'color': 'k', 'linestyle': '--', 'linewidth': 1.5, 'label': 'Total Fit'},
        'background_line': {'color': 'k', 'linestyle': ':', 'alpha': 0.6, 'linewidth': 1.2, 'label': 'Shirley Background'},
        'cmap': 'coolwarm', # 红蓝对比色：蓝色(晶格氧) vs 红色(氧空位)
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': ':', 'alpha': 0.3},
        'output': {'filename': full_path, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

# ==========================================
# 6. 文件输入配置 (请在此处修改文件名！)
# ==========================================
FILE_CONFIG = {
    # 在这里填入你的新 txt 文件名
    # 如果只有一个文件，列表中只写一个即可
    'input_files': [
        'ZSN.vms-2_Sample2.vms.txt' 
    ],
    
    # 这里填入对应的样品名称，会显示在图表标题上
    'sample_names': [
        'New Sample O1s-1'
    ]
}