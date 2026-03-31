import os

# ==========================================
# XPS分析配置文件 - Sm 3d 专用版 (SNDC材料)
# 论文风格绘图版（不自动添加 (b) 标题）
# ==========================================

# 1. 物理谱区配置 (目标分析元素)
SPECTRUM_CONFIG = {
    'region_name': 'Sm 3d',
    'fitting_roi': [1070.0, 1122.0],
    'photon_energy': 1486.69,
}

# 2. 荷电校正配置
CALIBRATION_CONFIG = {
    'use_c1s_calibration': True,
    'ref_region_name': 'C 1s',
    'ref_energy': 284.8,
    'search_range': [280.0, 288.0]
}

# 3. 数据处理参数
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,
    'interleave_check_ratio': 5,
    'savgol_poly_order': 3,
    'calibration_smooth_window': 11,
    'peak_finding_smooth_window': 7,

    'baseline_lam': 1e6,
    'baseline_p': 0.001,
    'baseline_niter': 30,
}

MANUAL_PEAK_CONFIG = {
    'enabled': True,
    'manual_centers': [1119,1103,1096],
    'merge_tolerance': 0.6,
}

# 4. 动态寻峰参数
PEAK_DETECTION_CONFIG = {
    'prominence': 0.05,
    'width': 1.0,
    'distance': 2.0,
    'height': 0.03,
}

# 5. 拟合模型参数
FITTING_PARAMS = {
    'initial_width_guess': 2.5,
    'min_amplitude_guess': 0.02,
    'width_min': 1.0,
    'width_max': 5.0,
    'center_drift': 2.0,
    'initial_eta': 0.5,
    'eta_min': 0.0,
    'eta_max': 1,
    'solver_maxfev': 20000
}

# 6. 绘图与输出配置

def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']

    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_Sm3d"
    if not os.path.exists(output_dir):
        try:
            os.makedirs(output_dir)
        except Exception:
            output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_SNDC_Analysis_publication_v2.png"
    full_path = os.path.join(output_dir, base_filename)

    return {
        # 画布尺寸与坐标轴长宽比共同控制最终观感
        'figure_size': (5.8, 5.8),
        'axes_box_aspect': 0.9,

        # XPS常见从高结合能到低结合能反向显示
        'x_axis_range': [1122, 1070],

        # 坐标轴标题
        'x_label': '结合能/eV',
        'y_label': '强度/a.u.',
        'label_fontsize': 12,
        'tick_labelsize': 12,
        'label_fontweight': 'bold',

        # 是否显示普通标题（这里默认关闭；不自动添加(b)）
        'show_title': False,
        'title_fontsize': 15,

        # 原始数据点：参考图风格为黑边空心小圆点
        'data_point': {
            'color': 'black',
            'size': 9,
            'alpha': 1.0,
            'label': 'raw',
            'facecolors': 'white',
            'edgecolors': 'black',
            'linewidths': 0.8,
        },

        # 总拟合曲线
        'fit_curve': {
            'color': 'red',
            'linestyle': '-',
            'linewidth': 1.4,
            'label': 'sum'
        },

        # Shirley背景线
        'background_line': {
            'color': "#8f90c7",
            'linestyle': '-',
            'alpha': 0.95,
            'linewidth': 1.0,
            'label': 'background'
        },

        # 分峰自动配色
        'peak_cmap': 'Set3',
        'peak_alpha': 0.75,
        'peak_edgewidth': 0.8,

        # 百分比文字
        'show_peak_ratio_text': True,
        'peak_ratio_fontsize': 11,

        # 图例风格
        'legend_location': 'upper left',
        'legend_fontsize': 15,
        'legend_fontweight': 'bold',
        'legend_handlelength': 1.5,
        'legend_labelspacing': 0.35,

        # 坐标轴/刻度风格
        'spine_linewidth': 1.5,
        'tick_width': 1.2,
        'tick_length': 5,
        'tick_direction': 'in',
        'show_y_ticks': False,
        'show_y_ticklabels': False,
        'show_top_ticks': False,
        'show_right_ticks': False,

        # 无网格
        'grid': {'visible': False},

        # 输出
        'output': {'filename': full_path, 'dpi': 300}
    }


PLOTTING_CONFIG = get_plotting_config()

# 7. 文件输入配置
FILE_CONFIG = {
    'input_files': [
        '2.vms.txt'
    ],
    'sample_names': [
        'SNDC-NonCrystl-Sm3d'
    ]
}
