import os

# ==========================================
# XPS分析配置文件 - Ce 3d 专用版 (SNDC材料)
# ==========================================

SPECTRUM_CONFIG = {
    'region_name': 'Ce 3d',
    'fitting_roi': [875.0, 925.0],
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
    'peak_finding_smooth_window': 20,

    # AsLS 基线参数
    'baseline_lam': 1e6,
    'baseline_p': 0.001,
    'baseline_niter': 30,
}

MANUAL_PEAK_CONFIG = {
    'enabled': False,
    'manual_centers': [],
    'merge_tolerance': 0.6,
}

PEAK_DETECTION_CONFIG = {
    'prominence': 0.010,
    'width': 1.0,
    'distance': 1.5,
    'height': 0.02,
}

FITTING_PARAMS = {
    'initial_width_guess': 2.0,
    'min_amplitude_guess': 0.02,
    'width_min': 0.8,
    'width_max': 4.5,
    'center_drift': 1.5,
    'initial_eta': 0.5,
    'eta_min': 0.0,
    'eta_max': 1,
    'solver_maxfev': 30000
}

def get_plotting_config():
    region_name = SPECTRUM_CONFIG['region_name']

    output_dir = r"C:\Users\10677\Desktop\XPS\图片输出_Ce3d"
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

        'x_axis_range': [925, 875],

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

        'show_peak_ratio_text': True,
        'peak_ratio_fontsize': 11,

        'legend_location': 'upper right',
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
        'ZSN-700.txt'
    ],
    'sample_names': [
        'SNDC-NonCrystl-Ce3d'
    ]
}