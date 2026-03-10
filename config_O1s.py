import os

# ==========================================
# XPS分析配置文件 - O 1s 专用版
# 目标：优先提高左侧宽峰（约 531–534 eV）的贴合度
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

    'savgol_poly_order': 3,
    'calibration_smooth_window': 11,
    'peak_finding_smooth_window': 3,

    # AsLS / 下包络基线参数
    'baseline_lam': 1e6,
    'baseline_p': 0.001,
    'baseline_niter': 30,
}

# ==========================================
# 自动寻峰参数
# 目标：稳定识别两个主峰，但让左峰初始位置更灵活
# ==========================================
PEAK_DETECTION_CONFIG = {
    'prominence': 0.009,
    'width': 0.6,
    'distance': 0.8,
    'height': 0.012,
}

MANUAL_PEAK_CONFIG = {
    'enabled': False,
    'manual_centers': [],
    'merge_tolerance': 0.6,
}
# ==========================================
# 拟合参数
# 目标：放宽左峰，使其更贴近 531–534 eV 区域原始数据
# ==========================================
FITTING_PARAMS = {
    # 比当前版本略放宽，让左峰不至于太尖太窄
    'initial_width_guess': 1.45,

    # 弱峰仍允许参与
    'min_amplitude_guess': 0.008,

    # 放宽峰宽上限，让左侧宽峰能吃住更大范围
    'width_min': 0.35,
    'width_max': 3.6,

    # 允许峰中心更自由一点，改善左峰位置
    'center_drift': 1.6,

    'initial_eta': 0.5,
    'eta_min': 0.0,
    'eta_max': 1,

    'solver_maxfev': 80000
}

def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']

    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_O1s"
    if not os.path.exists(output_dir):
        try:
            os.makedirs(output_dir)
        except Exception:
            output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_SNDC_Analysis_7.png"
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
        'YXY12_Sample2.vms.txt'
    ],
    'sample_names': [
        'SNDC-NonCrystl-O1s'
    ]
}