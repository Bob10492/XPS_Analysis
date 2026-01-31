import os

# ==========================================
# XPS分析配置文件 - O 1s 专用版 (SNDC材料)
# ==========================================

# 1. 物理谱区配置 (目标分析元素)
SPECTRUM_CONFIG = {
    'region_name': 'O 1s',        # 必须与 txt 文件中的 Block 名称匹配
    'fitting_roi': [522.0, 538.0], # O 1s 的有效数据范围 (包含晶格氧和吸附氧)
    'photon_energy': 1486.69,     
}

# 2. 荷电校正配置 (Charge Calibration)
# 逻辑：利用 C 1s (284.8 eV) 校准 O 1s 的位置
CALIBRATION_CONFIG = {
    'use_c1s_calibration': True,  # 开启 C 1s 校准
    'ref_region_name': 'C 1s',    # 参考元素名称
    'ref_energy': 284.8,          # 标准 C-C 键结合能
    'search_range': [280.0, 288.0]# C 1s 搜索范围
}

# 3. 数据处理参数
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,          
    'interleave_check_ratio': 5,      
    'savgol_poly_order': 3,           
    'calibration_smooth_window': 11,  
    'peak_finding_smooth_window': 5,  # 适中窗口，保留肩峰特征
    'shirley_anchor_window': 10,      # O 1s 峰较窄，锚点窗口不需要太大
    'shirley_max_iters': 50,          
    'shirley_tol': 1e-5               
}

# 4. 动态寻峰参数 (针对 O 1s 调整)
# 难点：O 1s 通常是一个尖锐的主峰(晶格氧)带一个明显的“右肩”(氧空位)
# 需要足够的灵敏度来把这个“肩”识别为一个独立的峰
PEAK_DETECTION_CONFIG = {
    'prominence': 0.01,   # 相比 Ce 3d，O 1s 信号强，可以适当提高阈值过滤噪音
    'width': 0.8,         # 最小峰宽，氧的峰通常比金属峰窄
    'distance': 1.2,      # 晶格氧(529)和缺陷氧(531.5)间距约 2.5eV，设为 1.2 足够分开它们
    'height': 0.05,       # 绝对高度阈值
}

# 5. 拟合模型参数
FITTING_PARAMS = {
    'initial_width_guess': 1.4,   # O 1s 典型半峰宽
    'min_amplitude_guess': 0.05,      
    
    'width_min': 0.8,     # 氧峰一般不会太窄
    'width_max': 2.5,     # 也不会像 Ce 那么宽，设低一点防止拟合出奇怪的宽包
    'center_drift': 1.0,  # O 1s 位置相对固定，允许漂移量小一点
    
    # 形状因子: O 1s 通常高斯成分较多 (Eta 较小)
    'initial_eta': 0,   # 初始猜测偏向高斯
    'eta_min': 0.0,       # 允许纯高斯
    'eta_max': 0.5,       
    
    'solver_maxfev': 10000 
}

# 6. 绘图与输出配置
def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']
    
    # 建议使用不同的文件夹，避免覆盖 Ce 的结果
    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_O1s"
    if not os.path.exists(output_dir):
        try: os.makedirs(output_dir)
        except: output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_SNDC_Analysis_10094.png"
    full_path = os.path.join(output_dir, base_filename)
    
    return {
        'figure_size': (10, 6), # O 1s 比较简单，不需要太宽的图
        'x_axis_range': [538, 525],   # 习惯：高结合能在左。关注 529-532 区域
        'x_label': 'Binding Energy (eV)',
        'y_label': 'Intensity (a.u.)',
        'labels': {'title_metric': f'{region_name} Spectrum (Charge Corrected)'}, 
        'title_fontsize': 14,
        'label_fontsize': 12,
        
        # 样式微调
        'data_point': {'color': 'black', 'size': 15, 'alpha': 0.2, 'label': 'Raw Data'},
        'fit_curve': {'color': '#1f77b4', 'linestyle': '-', 'linewidth': 2.0, 'label': 'Total Fit'}, # 蓝色主线
        'background_line': {'color': 'gray', 'linestyle': '--', 'alpha': 0.5, 'linewidth': 1.0, 'label': 'Shirley BG'},
        'cmap': 'coolwarm_r', # 使用冷暖色，红色代表晶格氧(低结合能)，蓝色代表缺陷(高结合能)
        
        'legend_location': 'upper left',
        'grid': {'visible': True, 'linestyle': '-.', 'alpha': 0.2},
        'output': {'filename': full_path, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

# 7. 文件输入配置
# 请替换为您实际的 SNDC 数据文件
FILE_CONFIG = {
    'input_files': [
        'ZSN-NCALN.vms.txt' # 这里填入包含 O 1s 和 C 1s 的文件
    ],
    'sample_names': [
        'SNDC-Sample'
    ]
}