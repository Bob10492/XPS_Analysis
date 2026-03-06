import os

# ==========================================
# XPS分析配置文件 - O 1s 专用版
# 目标：在当前“两峰自动拟合”框架下，让总拟合曲线尽可能贴近真实数据点
# ==========================================

SPECTRUM_CONFIG = {
    'region_name': 'O 1s',
    'fitting_roi': [526.0, 536.0],
    'photon_energy': 1486.69,
}

CALIBRATION_CONFIG = {
    'use_c1s_calibration': True,
    'ref_region_name': 'C 1s',
    'ref_energy': 284.8,
    'search_range': [280.0, 288.0]
}

# ==========================================
# 数据预处理参数
# ==========================================
DATA_PROCESSING_CONFIG = {
    'parse_skip_header': 12,
    'interleave_check_ratio': 5,

    # 平滑不要太强，也不要太弱
    'savgol_poly_order': 3,
    'calibration_smooth_window': 11,
    'peak_finding_smooth_window': 5,

    # Shirley 背景：取中等偏稳的设置
    'shirley_anchor_window': 5,
    'shirley_max_iters': 100,
    'shirley_tol': 1e-5
}

# ==========================================
# 自动寻峰参数
# 目标：稳定识别两个主峰，不额外乱拆
# ==========================================
PEAK_DETECTION_CONFIG = {
    'prominence': 0.011,
    'width': 0.7,
    'distance': 0.9,
    'height': 0.015,
}

# ==========================================
# 拟合参数
# 目标：全区间折中最优，而不是只顾中间或只顾两端
# ==========================================
FITTING_PARAMS = {
    # 比“过宽版本”收一点，比“过窄版本”放一点
    'initial_width_guess': 1.25,

    # 弱峰允许参与，但不过度放大假峰
    'min_amplitude_guess': 0.008,

    # 峰宽区间采用中庸值，避免两端抬高，也避免中间塌陷
    'width_min': 0.35,
    'width_max': 2.8,

    # 峰中心允许适中漂移
    'center_drift': 1.2,

    'initial_eta': 0.5,
    'eta_min': 0.0,
    'eta_max': 1,

    # 给足拟合迭代次数
    'solver_maxfev': 60000
}

def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']

    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_O1s"
    if not os.path.exists(output_dir):
        try:
            os.makedirs(output_dir)
        except Exception:
            output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_SNDC_Analysis_6.png"
    full_path = os.path.join(output_dir, base_filename)

    return {
        'figure_size': (5.8, 5.8),
        'axes_box_aspect': 0.9,

        'x_axis_range': [536, 526],

        'x_label': '结合能/eV',
        'y_label': '强度/a.u.',
        'label_fontsize': 12,
        'tick_labelsize': 12,
        'label_fontweight': 'bold',

        'show_title': False,
        'title_fontsize': 15,

        'data_point': {
            'color': 'black',
            'size': 9,
            'alpha': 1.0,
            'label': 'raw',
            'facecolors': 'white',
            'edgecolors': 'black',
            'linewidths': 0.8,
        },

        'fit_curve': {
            'color': 'red',
            'linestyle': '-',
            'linewidth': 1.4,
            'label': 'sum'
        },

        'background_line': {
            'color': "#2336d8",
            'linestyle': '-',
            'alpha': 0.95,
            'linewidth': 1.0,
            'label': 'background'
        },

        'peak_cmap': 'Set3',
        'peak_alpha': 0.75,
        'peak_edgewidth': 0.8,

        'show_peak_ratio_text': True,
        'peak_ratio_fontsize': 11,

        'legend_location': 'upper left',
        'legend_fontsize': 7,
        'legend_fontweight': 'bold',
        'legend_handlelength': 1.5,
        'legend_labelspacing': 0.35,

        'spine_linewidth': 1.5,
        'tick_width': 1.2,
        'tick_length': 5,
        'tick_direction': 'in',
        'show_y_ticks': False,
        'show_y_ticklabels': False,
        'show_top_ticks': False,
        'show_right_ticks': False,

        'grid': {'visible': False},

        'output': {'filename': full_path, 'dpi': 300}
    }

PLOTTING_CONFIG = get_plotting_config()

FILE_CONFIG = {
    'input_files': [
        'zhangshuning-SNPC.vms.txt'
    ],
    'sample_names': [
        'SNDC-NonCrystl-O1s'
    ]
}