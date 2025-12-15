import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks

# 导入配置
from config import SPECTRUM_CONFIG, PEAK_DETECTION_CONFIG, FITTING_BOUNDS, FILE_CONFIG, PLOTTING_CONFIG

# ==========================================
# 1. 核心解析模块 (保持不变)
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
    for i in range(data_start_idx + 12, len(lines)): 
        line = lines[i].strip()
        if not line: continue
        try:
            val = float(line)
            raw_values.append(val)
        except ValueError:
            break

    raw_values = np.array(raw_values)
    if len(raw_values) == 0: return None, None

    # 去除交错数据
    intensities = raw_values
    set_a = raw_values[0::2]
    set_b = raw_values[1::2]
    if len(set_a) > 10:
        if np.mean(set_a) > np.mean(set_b) * 5: intensities = set_a
        elif np.mean(set_b) > np.mean(set_a) * 5: intensities = set_b

    ke_axis = start_ke + np.arange(len(intensities)) * step
    be_axis = photon_energy - ke_axis
    
    sorted_indices = np.argsort(be_axis)
    return be_axis[sorted_indices], intensities[sorted_indices]

# ==========================================
# 2. 预处理与校准
# ==========================================
def preprocess_and_calibrate(be, intensity):
    if be is None or len(be) == 0: return None, None, 0

    smooth_int = savgol_filter(intensity, 11, 3)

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
# 3. 核心算法：Shirley 背底计算 (修正基线锚定)
# ==========================================
def calculate_shirley_bg(x, y, tol=1e-5, max_iters=50):
    y = np.maximum(y, 0)
    n = len(y)
    
    # [修正] 智能锚点选择
    # 不直接取端点值，而是在两端一定范围内寻找"局部最低点"
    # 这样可以防止基线因为端点处于峰的半山腰而浮在空中
    # 比如：左端找前15个点中的最小值，右端找后15个点中的最小值
    search_width = min(20, n // 10)
    
    # 低结合能端 (通常在数组左侧，如果排序是低->高)
    I_left = np.min(y[:search_width])
    # 高结合能端
    I_right = np.min(y[-search_width:])
    
    # 初始化背景
    bg = np.linspace(I_left, I_right, n)
    
    for _ in range(max_iters):
        diff = y - bg
        diff = np.maximum(diff, 0)
        cum_area = np.cumsum(diff)
        total_area = cum_area[-1]
        
        if total_area == 0: break
        
        # Shirley 迭代公式
        bg_new = I_left + (I_right - I_left) * cum_area / total_area
        
        # 约束：背景不能高于数据点 (防止穿模)
        # bg_new = np.minimum(bg_new, y) # 可选约束，Shirley本身通常不需要强制此约束，但加上更稳健
        
        if np.max(np.abs(bg_new - bg)) < tol:
            bg = bg_new
            break
        bg = bg_new
    return bg

# ==========================================
# 4. 动态拟合核心逻辑 (修正寻峰参数)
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
    
    # 2. 计算 Shirley 背景 (保留用于拟合)
    bg_curve = calculate_shirley_bg(be, norm_int)
    
    # 计算纯峰信号
    peak_signal_for_fitting = norm_int - bg_curve
    peak_signal_for_fitting = np.maximum(peak_signal_for_fitting, 0)
    
    # [修正] 寻峰参数优化
    # 1. 降低平滑力度：从15降到7，保留尖锐的肩峰特征
    norm_int_smooth = savgol_filter(norm_int, 7, 3) 
    
    # 2. 强制覆盖配置中的 prominence，使用更灵敏的值
    # 对于Ce谱图，肩峰可能非常微弱，设为0.015通常能抓到shoulder
    sensitive_prominence = 0.015
    
    peaks, properties = find_peaks(norm_int_smooth, 
                                   prominence=sensitive_prominence, # 使用更灵敏的阈值
                                   width=PEAK_DETECTION_CONFIG['width'],
                                   distance=PEAK_DETECTION_CONFIG['distance'],
                                   height=PEAK_DETECTION_CONFIG['height'])
    
    n_peaks = len(peaks)
    peak_positions = be[peaks]
    peak_heights = peak_signal_for_fitting[peaks]
    
    print(f"[{sample_name}] 检测到 {n_peaks} 个峰，位置(eV): {np.round(peak_positions, 1)}")
    
    if n_peaks == 0:
        return None, 0, max_val, bg_curve

    # 5. 构建初始猜测参数
    p0 = []
    lb = []
    ub = []
    drift = FITTING_BOUNDS['center_drift']
    w_min, w_max = FITTING_BOUNDS['width_min'], FITTING_BOUNDS['width_max']
    
    for i in range(n_peaks):
        initial_amp = max(peak_heights[i], 0.02)
        p0.extend([initial_amp, peak_positions[i], 1.5]) 
        
        lb.extend([0, peak_positions[i] - drift, w_min])
        ub.extend([2.0, peak_positions[i] + drift, w_max])

    # 6. 执行拟合
    model_func = make_pure_gaussian_model(n_peaks)
    
    try:
        popt, pcov = curve_fit(model_func, be, peak_signal_for_fitting, p0=p0, bounds=(lb, ub), maxfev=10000)
    except RuntimeError:
        print(f"[{sample_name}] Fit failed (convergence)")
        return None, 0, max_val, bg_curve

    return popt, n_peaks, max_val, bg_curve

# ==========================================
# 5. 绘图函数 (保持美观的填充逻辑)
# ==========================================
def plot_dynamic_result(ax, be, intensity, name):
    if be is None: return

    popt, n_peaks, max_val, bg_curve = fit_dynamic(be, intensity, name)
    norm_int = intensity / max_val
    plot_config = PLOTTING_CONFIG
    
    dc = plot_config['data_point']
    ax.scatter(be, norm_int, c=dc['color'], s=dc['size'], alpha=dc['alpha'], label='Raw Data')
    
    if popt is not None:
        x_eval = np.linspace(np.min(be), np.max(be), 500)
        bg_eval = np.interp(x_eval, be, bg_curve)
        
        model_func = make_pure_gaussian_model(n_peaks)
        y_pure_peaks = model_func(x_eval, *popt)
        y_total = y_pure_peaks + bg_eval
        
        ax.plot(x_eval, bg_eval, 'k:', alpha=0.6, linewidth=1.2, label='Shirley Background')
        fc = plot_config['fit_curve']
        ax.plot(x_eval, y_total, c=fc['color'], ls=fc['linestyle'], lw=fc['linewidth'], label='Total Fit')
        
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
    ax.set_xlim(*plot_config['x_axis_range'])
    ax.legend(loc='best', fontsize=8, ncol=2) 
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
        
        print(f"Processing {name}... Calibration Shift: {shift:.2f} eV")
        plot_dynamic_result(axes[i], be_cal, int_cal, name)
    
    plt.tight_layout()
    output_file = PLOTTING_CONFIG['output']['filename']
    plt.savefig(output_file, dpi=PLOTTING_CONFIG['output']['dpi'])
    print(f"Done! Saved to {output_file}")

if __name__ == "__main__":
    main()