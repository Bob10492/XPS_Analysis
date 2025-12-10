# ==========================================
# XPS分析配置文件
# ==========================================

# 1. 谱区配置
SPECTRUM_CONFIG = {
    'region_name': 'O 1s',  # 要分析的谱区名称
    'target_lattice_be': 529.2,  # 目标晶格氧峰位 (eV)
    'peak_search_range': [524.0, 530.5],  # 主峰搜索范围 [min, max] (eV)
    'photon_energy': 1486.69,  # 光子能量 (Al K-alpha源)
}

# 2. 拟合参数配置
FITTING_CONFIG = {
    # 初始猜测参数 [振幅, 中心, 宽度]
    'initial_guess': {
        'lattice_peak': [0.8, 529.2, 0.8],
        'vacancy_peak': [0.4, 531.5, 1.2],
        'background': [0.1, 0]
    },
    # 边界约束 [[下限], [上限]]
    'bounds': {
        'lattice_center': [528.9, 529.5],
        'vacancy_center': [530.5, 533.0],
        'amplitude': [0, 2.0],
        'width': [0.4, 3.0],
        'background': [-1, 1]
    }
}

# 3. 绘图配置
PLOTTING_CONFIG = {
    # 图形尺寸
    'figure_size': (14, 6),
    
    # 坐标轴设置
    'x_axis_range': [540, 526],  # X轴范围 [max, min] (XPS标准)
    'x_label': 'Binding Energy (eV)',
    'y_label': 'Normalized Intensity (a.u.)',
    
    # 字体设置
    'title_fontsize': 12,
    'title_fontweight': 'bold',
    'label_fontsize': 10,
    'legend_fontsize': 9,
    
    # 数据点样式
    'data_point': {
        'color': '#888888',
        'size': 15,
        'alpha': 0.6,
        'label': 'Calibrated Data'
    },
    
    # 拟合曲线样式
    'fit_curve': {
        'color': 'k',
        'linestyle': '--',
        'linewidth': 2,
        'label': 'Total Fit'
    },
    
    # 分量填充颜色
    'component_colors': {
        'lattice': '#4A90E2',  # 晶格氧 - 蓝色
        'vacancy': '#E94E77',  # 氧空位 - 红色
        'alpha': 0.5
    },
    
    # 图例位置
    'legend_location': 'upper left',
    
    # 网格设置
    'grid': {
        'visible': True,
        'linestyle': '--',
        'alpha': 0.3
    },
    
    # 输出设置
    'output': {
        'filename': 'XPS_Analysis_Result.png',
        'dpi': 300
    }
}

# 4. 文件配置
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