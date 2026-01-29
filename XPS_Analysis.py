import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks, peak_widths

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
    skip = DATA_PROCESSING_CONFIG['parse_skip_header']
    
    for i in range(data_start_idx + skip, len(lines)): 
        line = lines[i].strip()
        if not line: continue
        try:
            val = float(line)
            if val > 1e30 or val <= 0: continue 
            raw_values.append(val)
        except ValueError:
            break

    raw_values = np.array(raw_values)
    if len(raw_values) == 0: return None, None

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

def apply_roi(be, intensity):
    roi = SPECTRUM_CONFIG.get('fitting_roi')
    if roi:
        mask = (be >= roi[0]) & (be <= roi[1])
        if np.sum(mask) > 10: 
            return be[mask], intensity[mask]
    return be, intensity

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
    if safe_win < 1: safe_win = 1
    
    def get_low_anchor(data_slice):
        sorted_slice = np.sort(data_slice)
        n_slice = len(sorted_slice)
        if n_slice == 0: return 0
        cutoff = max(1, n_slice // 2) 
        return np.mean(sorted_slice[:cutoff])

    I_left = get_low_anchor(y[:safe_win])
    I_right = get_low_anchor(y[-safe_win:])
    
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
# 4. 动态拟合核心逻辑 (升级为 Pseudo-Voigt)
# ==========================================

# [关键修改] Pseudo-Voigt 函数
# x: 能量轴
# amp: 振幅
# cen: 中心位置
# wid: 宽度参数 (注意：这里直接关联FWHM会更直观)
# eta: 形状因子 (0 = Gaussian, 1 = Lorentzian)
def pseudo_voigt(x, amp, cen, wid, eta):
    # Gaussian component (FWHM = 2*sqrt(ln2)*wid_g, here wid is sigma-like)
    # 为了统一控制，我们重新定义 wid 为 HWHM (Half Width Half Max) 或者 FWHM 相关的量
    # 这里沿用常见定义: wid 近似为 FWHM
    
    # Gaussian FWHM = wid -> sigma = wid / 2.3548
    sigma = wid / 2.35482
    g = np.exp(-((x - cen)**2) / (2 * sigma**2))
    
    # Lorentzian FWHM = wid -> gamma = wid / 2
    # L = 1 / (1 + ((x-c)/gamma)^2)
    l = 1 / (1 + ((x - cen) / (wid / 2))**2)
    
    # Linear Combination
    return amp * (eta * l + (1 - eta) * g)

def make_pseudo_voigt_model(n_peaks):
    def model(x, *params):
        y = np.zeros_like(x)
        # 每个峰4个参数: Amp, Cen, Wid, Eta
        for i in range(n_peaks):
            a = params[0 + i*4]
            c = params[1 + i*4]
            w = params[2 + i*4]
            e = params[3 + i*4]
            y += pseudo_voigt(x, a, c, w, e)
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
    
    # 寻峰
    peaks, properties = find_peaks(norm_int_smooth, 
                                   prominence=PEAK_DETECTION_CONFIG['prominence'],
                                   width=PEAK_DETECTION_CONFIG['width'],
                                   distance=PEAK_DETECTION_CONFIG['distance'],
                                   height=PEAK_DETECTION_CONFIG['height'])
    
    n_peaks = len(peaks)
    peak_positions = be[peaks]
    peak_heights = peak_signal_for_fitting[peaks]
    
    # 智能宽度估算
    measured_widths_points = properties['widths']
    
    print(f"[{sample_name}] 检测到 {n_peaks} 个峰，位置(eV): {np.round(peak_positions, 1)}")
    
    if n_peaks == 0:
        return None, 0, max_val, bg_curve

    p0 = []
    lb = []
    ub = []
    
    drift = FITTING_PARAMS['center_drift']
    w_min, w_max = FITTING_PARAMS['width_min'], FITTING_PARAMS['width_max']
    min_amp = FITTING_PARAMS['min_amplitude_guess']
    
    if len(be) > 1:
        step_eV = abs(be[0] - be[1])
    else:
        step_eV = 0.1

    for i in range(n_peaks):
        initial_amp = max(peak_heights[i], min_amp)
        
        # 宽度转换：find_peaks width 是 FWHM
        # 我们的 pseudo_voigt 函数直接接受 FWHM 作为 wid 参数
        fwhm_eV = measured_widths_points[i] * step_eV
        
        # [修改] 激进的初始宽度策略
        # 强制让初始猜测稍微"瘦"一点 (0.8倍)，逼迫算法去贴合尖顶
        this_init_w = np.clip(fwhm_eV * 0.8, 0.2, w_max * 0.8)

        # [修改] 增加 eta 参数，初始设为 0.8 (偏向 Lorentzian，更尖锐)
        p0.extend([initial_amp, peak_positions[i], this_init_w, 0.8]) 
        
        # [修改] 增加 eta 的边界 [0, 1]
        lb.extend([0, peak_positions[i] - drift, w_min, 0.0])
        ub.extend([2.0, peak_positions[i] + drift, w_max, 1.0])

    model_func = make_pseudo_voigt_model(n_peaks)
    
    # [修改] 激进的权重策略
    # 使用平方加权，极度放大高信号区域的权重
    # weights = signal^2
    weights = (peak_signal_for_fitting + 1e-5)**2
    # 归一化权重以防数值过大
    weights = weights / np.max(weights)
    # 取倒数作为 sigma (sigma ~ 1/weight)
    sigma_weights = 1.0 / (weights + 1e-5)

    try:
        popt, pcov = curve_fit(model_func, be, peak_signal_for_fitting, 
                               p0=p0, bounds=(lb, ub), 
                               sigma=sigma_weights,
                               absolute_sigma=False,
                               maxfev=FITTING_PARAMS['solver_maxfev'])
        
        print(f"  > 拟合结果详情 ({sample_name}):")
        for i in range(n_peaks):
            a = popt[0 + i*4]
            c = popt[1 + i*4]
            w = popt[2 + i*4]
            e = popt[3 + i*4]
            print(f"    Peak {i+1}: Cen={c:.2f}, FWHM={w:.2f}, Amp={a:.2f}, Eta={e:.2f}")

    except RuntimeError:
        print(f"[{sample_name}] Fit failed (convergence)")
        return None, 0, max_val, bg_curve

    return popt, n_peaks, max_val, bg_curve

# ==========================================
# 5. 绘图函数 (适配 Pseudo-Voigt)
# ==========================================
def plot_dynamic_result(ax, be, intensity, name):
    if be is None: return

    be_roi, int_roi = apply_roi(be, intensity)
    
    popt, n_peaks, max_val, bg_curve = fit_dynamic(be_roi, int_roi, name)
    norm_int = int_roi / max_val
    plot_config = PLOTTING_CONFIG
    
    dc = plot_config['data_point']
    ax.scatter(be_roi, norm_int, c=dc['color'], s=dc['size'], alpha=dc['alpha'], label=dc['label'])
    
    title_text = f"{name}"
    
    if popt is not None:
        x_min, x_max = np.min(be_roi), np.max(be_roi)
        x_eval = np.linspace(x_min, x_max, 500)
        
        bg_eval = np.interp(x_eval, be_roi, bg_curve)
        model_func = make_pseudo_voigt_model(n_peaks)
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
        
        peak_areas = []
        for i in range(n_peaks):
            amp = popt[0 + i*4]
            wid = popt[2 + i*4]
            eta = popt[3 + i*4]
            # Pseudo-Voigt Area Approximation
            # Gaussian Area (normalized height 1, FWHM=w) = w * 1.064
            # Lorentzian Area (normalized height 1, FWHM=w) = w * 1.571
            # Total Area = Amp * (Eta * Area_L + (1-Eta) * Area_G)
            area_g = wid * 1.06447 # 1.06447 = 0.5 * sqrt(pi/ln2) * sqrt(pi) ... approx
            area_l = wid * 1.5708  # pi/2
            area = amp * (eta * area_l + (1 - eta) * area_g)
            peak_areas.append(area)
            
        total_area = sum(peak_areas)
        
        for i in range(n_peaks):
            amp = popt[0 + i*4]
            cen = popt[1 + i*4]
            wid = popt[2 + i*4]
            eta = popt[3 + i*4]
            
            y_peak_total = pseudo_voigt(x_eval, amp, cen, wid, eta) + bg_eval
            
            if total_area > 0:
                ratio = (peak_areas[i] / total_area) * 100
            else:
                ratio = 0
            
            label_text = f'Peak {i+1} ({cen:.1f} eV)\nRatio: {ratio:.1f}%'
            
            ax.fill_between(x_eval, bg_eval, y_peak_total, alpha=0.4, color=colors[i], label=label_text)
            
        ax.set_title(title_text, fontsize=plot_config['title_fontsize'], fontweight='bold')
    else:
        ax.set_title(f"{name} (No Peaks Detected)")

    ax.set_xlabel(plot_config['x_label'])
    ax.set_ylabel(plot_config['y_label'])
    
    config_range = plot_config.get('x_axis_range')
    if config_range is None:
        data_max, data_min = np.max(be_roi), np.min(be_roi)
        margin = 1.0 
        ax.set_xlim(data_max + margin, data_min - margin)
    else:
        ax.set_xlim(*config_range)
        
    ax.legend(loc=plot_config['legend_location'], fontsize=8, ncol=1) 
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