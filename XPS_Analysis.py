import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks

# 导入全套配置
from config import (
    SPECTRUM_CONFIG, 
    DATA_PROCESSING_CONFIG, 
    PEAK_DETECTION_CONFIG, 
    FITTING_PARAMS, 
    FILE_CONFIG, 
    PLOTTING_CONFIG
)

# ==========================================
# 1. 核心解析模块
# ==========================================
def parse_vms_txt(filepath, region_name=SPECTRUM_CONFIG['region_name']):
    with open(filepath, 'r') as f:
        lines = f.readlines()

    start_idx = -1
    for i, line in enumerate(lines):
        if region_name in line:
            start_idx = i
            break
    
    if start_idx == -1:
        print(f"Error: Region '{region_name}' not found in {filepath}")
        return None, None

    data_start_idx = -1
    start_ke = 0
    step = 0.1
    photon_energy = SPECTRUM_CONFIG['photon_energy']
    
    for i in range(start_idx, min(start_idx + 100, len(lines))):
        if "Kinetic Energy" in lines[i]:
            try:
                start_ke = float(lines[i+2].strip())
                step = float(lines[i+3].strip())
            except:
                pass
        if "pulse counting" in lines[i]:
            data_start_idx = i + 1 
            break

    if data_start_idx == -1: return None, None

    raw_values = []
    # [Config] 使用配置的跳过行数
    skip = DATA_PROCESSING_CONFIG['parse_skip_header']
    
    for i in range(data_start_idx + skip, len(lines)): 
        line = lines[i].strip()
        if not line: continue
        try:
            val = float(line)
            # [修正] 同时过滤极大值和无效的0/负值
            if val > 1e30 or val <= 0: continue 
            raw_values.append(val)
        except ValueError:
            break

    raw_values = np.array(raw_values)
    if len(raw_values) == 0: return None, None

    # 去除交错数据
    intensities = raw_values
    set_a = raw_values[0::2]
    set_b = raw_values[1::2]
    ratio_threshold = DATA_PROCESSING_CONFIG['interleave_check_ratio']
    
    if len(set_a) > 10:
        if np.mean(set_a) > np.mean(set_b) * ratio_threshold: intensities = set_a
        elif np.mean(set_b) > np.mean(set_a) * ratio_threshold: intensities = set_b

    ke_axis = start_ke + np.arange(len(intensities)) * step
    be_axis = photon_energy - ke_axis
    
    sorted_indices = np.argsort(be_axis)
    return be_axis[sorted_indices], intensities[sorted_indices]

# ==========================================
# 2. 预处理与校准
# ==========================================
def preprocess_and_calibrate(be, intensity):
    if be is None or len(be) == 0: return None, None, 0

    win_len = DATA_PROCESSING_CONFIG['calibration_smooth_window']
    poly_order = DATA_PROCESSING_CONFIG['savgol_poly_order']
    
    smooth_int = savgol_filter(intensity, win_len, poly_order)

    search_range = SPECTRUM_CONFIG['peak_search_range']
    mask = (be > search_range[0]) & (be < search_range[1])
    
    shift = 0
    if np.sum(mask) > 0:
        local_int = smooth_int[mask]
        local_be = be[mask]
        peak_idx = np.argmax(local_int)
        measured_pos = local_be[peak_idx]
        shift = SPECTRUM_CONFIG['target_lattice_be'] - measured_pos
    else:
        print(f"Warning: Calibration peak not found in {search_range}")

    return be + shift, intensity, shift

# ==========================================
# 3. Shirley 背底计算
# ==========================================
def calculate_shirley_bg(x, y):
    anchor_win = DATA_PROCESSING_CONFIG['shirley_anchor_window']
    max_iters = DATA_PROCESSING_CONFIG['shirley_max_iters']
    tol = DATA_PROCESSING_CONFIG['shirley_tol']
    
    y = np.maximum(y, 0)
    n = len(y)
    
    safe_win = min(anchor_win, n // 5)
    
    # [修正] 使用 np.mean 替代 np.min
    I_left = np.mean(y[:safe_win])
    I_right = np.mean(y[-safe_win:])
    
    bg = np.linspace(I_left, I_right, n)
    
    for _ in range(max_iters):
        diff = y - bg
        diff = np.maximum(diff, 0)
        cum_area = np.cumsum(diff)
        total_area = cum_area[-1]
        
        if total_area == 0: break
        
        bg_new = I_left + (I_right - I_left) * cum_area / total_area
        
        if np.max(np.abs(bg_new - bg)) < tol:
            bg = bg_new
            break
        bg = bg_new
    return bg

# ==========================================
# 4. 动态拟合核心逻辑
# ==========================================
def gaussian(x, amp, cen, wid):
    return amp * np.exp(-(x - cen)**2 / (2 * wid**2))

def make_pure_gaussian_model(n_peaks):
    def model(x, *params):
        y = np.zeros_like(x)
        for i in range(n_peaks):
            a = params[0 + i*3]
            c = params[1 + i*3]
            w = params[2 + i*3]
            y += gaussian(x, a, c, w)
        return y
    return model

def fit_dynamic(be, intensity, sample_name):
    max_val = np.max(intensity)
    norm_int = intensity / max_val
    
    bg_curve = calculate_shirley_bg(be, norm_int)
    
    peak_signal_for_fitting = norm_int - bg_curve
    peak_signal_for_fitting = np.maximum(peak_signal_for_fitting, 0)
    
    pf_win = DATA_PROCESSING_CONFIG['peak_finding_smooth_window']
    poly_order = DATA_PROCESSING_CONFIG['savgol_poly_order']
    norm_int_smooth = savgol_filter(norm_int, pf_win, poly_order) 
    
    peaks, properties = find_peaks(norm_int_smooth, 
                                   prominence=PEAK_DETECTION_CONFIG['prominence'],
                                   width=PEAK_DETECTION_CONFIG['width'],
                                   distance=PEAK_DETECTION_CONFIG['distance'],
                                   height=PEAK_DETECTION_CONFIG['height'])
    
    n_peaks = len(peaks)
    peak_positions = be[peaks]
    peak_heights = peak_signal_for_fitting[peaks]
    
    print(f"[{sample_name}] 检测到 {n_peaks} 个峰，位置(eV): {np.round(peak_positions, 1)}")
    
    if n_peaks == 0:
        return None, 0, max_val, bg_curve

    p0 = []
    lb = []
    ub = []
    
    drift = FITTING_PARAMS['center_drift']
    w_min, w_max = FITTING_PARAMS['width_min'], FITTING_PARAMS['width_max']
    init_w = FITTING_PARAMS['initial_width_guess']
    min_amp = FITTING_PARAMS['min_amplitude_guess']
    
    for i in range(n_peaks):
        initial_amp = max(peak_heights[i], min_amp)
        p0.extend([initial_amp, peak_positions[i], init_w]) 
        
        lb.extend([0, peak_positions[i] - drift, w_min])
        ub.extend([2.0, peak_positions[i] + drift, w_max])

    model_func = make_pure_gaussian_model(n_peaks)
    
    try:
        # [Config] 使用配置的 maxfev
        popt, pcov = curve_fit(model_func, be, peak_signal_for_fitting, 
                               p0=p0, bounds=(lb, ub), 
                               maxfev=FITTING_PARAMS['solver_maxfev'])
    except RuntimeError:
        print(f"[{sample_name}] Fit failed (convergence)")
        return None, 0, max_val, bg_curve

    return popt, n_peaks, max_val, bg_curve

# ==========================================
# 5. 绘图函数
# ==========================================
def plot_dynamic_result(ax, be, intensity, name):
    if be is None: return

    popt, n_peaks, max_val, bg_curve = fit_dynamic(be, intensity, name)
    norm_int = intensity / max_val
    plot_config = PLOTTING_CONFIG
    
    dc = plot_config['data_point']
    ax.scatter(be, norm_int, c=dc['color'], s=dc['size'], alpha=dc['alpha'], label=dc['label'])
    
    if popt is not None:
        # [修正] 强制使用数据的真实范围进行绘图计算
        x_min, x_max = np.min(be), np.max(be)
        x_eval = np.linspace(x_min, x_max, 500)
        
        bg_eval = np.interp(x_eval, be, bg_curve)
        model_func = make_pure_gaussian_model(n_peaks)
        y_pure_peaks = model_func(x_eval, *popt)
        y_total = y_pure_peaks + bg_eval
        
        bg_style = plot_config['background_line']
        ax.plot(x_eval, bg_eval, c=bg_style['color'], ls=bg_style['linestyle'], 
                alpha=bg_style['alpha'], lw=bg_style['linewidth'], label=bg_style['label'])
        
        fc = plot_config['fit_curve']
        ax.plot(x_eval, y_total, c=fc['color'], ls=fc['linestyle'], 
                lw=fc['linewidth'], label=fc['label'])
        
        cmap = plt.get_cmap(plot_config['cmap'])
        colors = [cmap(i) for i in np.linspace(0.2, 0.8, n_peaks)]
        
        for i in range(n_peaks):
            amp = popt[0 + i*3]
            cen = popt[1 + i*3]
            wid = popt[2 + i*3]
            y_peak_total = gaussian(x_eval, amp, cen, wid) + bg_eval
            ax.fill_between(x_eval, bg_eval, y_peak_total, alpha=0.4, color=colors[i],
                            label=f'Peak {i+1} ({cen:.1f} eV)')
            
        ax.set_title(f"{name}\nDetected Peaks: {n_peaks}", 
                    fontsize=plot_config['title_fontsize'], fontweight='bold')
    else:
        ax.set_title(f"{name} (No Peaks Detected)")

    ax.set_xlabel(plot_config['x_label'])
    ax.set_ylabel(plot_config['y_label'])
    
    # 智能量程逻辑
    valid_data = be[(be > 0) & (be < 1400)]
    if len(valid_data) > 0:
        data_max, data_min = np.max(valid_data), np.min(valid_data)
    else:
        data_max, data_min = np.max(be), np.min(be)
        
    config_range = plot_config.get('x_axis_range')
    
    use_auto_range = False
    if config_range is None:
        use_auto_range = True
    else:
        cfg_max, cfg_min = config_range
        # [优化] 如果配置范围有部分重合，也尽量使用配置范围，除非完全不搭界
        if (cfg_min > data_max) or (cfg_max < data_min):
            print(f"警告：配置文件中的范围 {config_range} 内无数据！(实际数据在 {data_min:.1f}-{data_max:.1f} eV)")
            print(">>> 已自动切换为全谱显示模式 <<<")
            use_auto_range = True
    
    if use_auto_range:
        margin = 2.0
        ax.set_xlim(data_max + margin, data_min - margin)
    else:
        ax.set_xlim(*config_range)
        
    # [修正] 强制使用 Config 中的位置
    ax.legend(loc=plot_config['legend_location'], fontsize=8, ncol=2) 
    
    gc = plot_config['grid']
    ax.grid(gc['visible'], ls=gc['linestyle'], alpha=gc['alpha'])

# ==========================================
# 6. 主程序
# ==========================================
def main():
    input_files = FILE_CONFIG['input_files']
    sample_names = FILE_CONFIG['sample_names']
    
    fig, axes = plt.subplots(1, len(input_files), figsize=PLOTTING_CONFIG['figure_size'])
    if len(input_files) == 1: axes = [axes]
    
    for i, (filepath, name) in enumerate(zip(input_files, sample_names)):
        be_raw, int_raw = parse_vms_txt(filepath)
        be_cal, int_cal, shift = preprocess_and_calibrate(be_raw, int_raw)
        
        if len(be_cal) > 0:
            print(f"[{name}] 数据范围: {np.max(be_cal):.1f} eV -> {np.min(be_cal):.1f} eV (校准偏移: {shift:+.2f} eV)")
        
        plot_dynamic_result(axes[i], be_cal, int_cal, name)
    
    plt.tight_layout()
    output_file = PLOTTING_CONFIG['output']['filename']
    plt.savefig(output_file, dpi=PLOTTING_CONFIG['output']['dpi'])
    print(f"Done! Saved to {output_file}")

if __name__ == "__main__":
    main()