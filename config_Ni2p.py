import os

# ==========================================
# XPS分析配置文件 - Ni 2p 专用版
# ==========================================

SPECTRUM_CONFIG = {
    'region_name': 'Ni 2p',
    'fitting_roi': [850.0, 890.0],
    'photon_energy': 1486.69,
}

CALIBRATION_CONFIG = {
    'use_c1s_calibration': True,
    'ref_region_name': 'C 1s',
    'ref_energy': 284.8,
    'search_range': [280.0, 288.0]
}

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

PEAK_DETECTION_CONFIG = {
    'prominence': 0.02,
    'width': 0.5,
    'distance': 1.0,
    'height': 0.008,
}

MANUAL_PEAK_CONFIG = {
    'enabled': False,
    'manual_centers': [855.5, 861.5, 873.2, 879.5],
    'merge_tolerance': 0.5,
}

FITTING_PARAMS = {
    'initial_width_guess': 1.5,
    'min_amplitude_guess': 0.01,
    'width_min': 0.3,
    'width_max': 4.5,
    'center_drift': 1.0,
    'initial_eta': 0.45,
    'eta_min': 0.0,
    'eta_max': 1,
    'solver_maxfev': 50000
}

# 为了兼容你当前主文件的 import 结构，非 Ce 文件也保留这个空字典
CE3D_ASSIGNMENT_CONFIG = {}

def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']

    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_Ni2p"
    if not os.path.exists(output_dir):
        try:
            os.makedirs(output_dir)
        except Exception:
            output_dir = "."

    base_filename = f"XPS_{region_name.replace(' ', '_')}_Analysis.png"
    full_path = os.path.join(output_dir, base_filename)

    return {
        'figure_size': (5.8, 5.8),
        'axes_box_aspect': 0.9,

        'x_axis_range': [890, 850],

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
            'color': "#8f90c7",
            'linestyle': '-',
            'alpha': 0.95,
            'linewidth': 1.0,
            'label': 'background'
        },

        'peak_cmap': 'Set3',
        'peak_alpha': 0.75,
        'peak_edgewidth': 0.8,

        'show_peak_ratio_text': False,
        'peak_ratio_fontsize': 11,

        'legend_location': 'upper right',
        'legend_fontsize': 9,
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
        'Mike1.vms.txt'
    ],
    'sample_names': [
        'Sample-Ni2p'
    ]
}