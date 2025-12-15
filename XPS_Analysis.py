import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks

# 导入配置
from config import SPECTRUM_CONFIG, PEAK_DETECTION_CONFIG, FITTING_BOUNDS, FILE_CONFIG, PLOTTING_CONFIG

# ==========================================
# 1. 核心解析模块 (保持稳健)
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
    for i in range(data_start_idx + 12, len(lines)): # skip header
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

    # 平滑去噪，利于寻峰
    smooth_int = savgol_filter(intensity, 11, 3)

    # 寻找校准基准峰 (配置中的 peak_search_range)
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
# 3. 动态拟合核心逻辑 (Dynamic Fitting)
# ==========================================
def gaussian(x, amp, cen, wid):
    return amp * np.exp(-(x - cen)**2 / (2 * wid**2))

# 构建多峰叠加模型
def make_multi_gaussian_model(n_peaks):
    def model(x, *params):
        # params layout: [bg_const, bg_slope, a1, c1, w1, a2, c2, w2, ...]
        y = params[0] + params[1] * x # Linear background
        for i in range(n_peaks):
            a = params[2 + i*3]
            c = params[3 + i*3]
            w = params[4 + i*3]
            y += gaussian(x, a, c, w)
        return y
    return model

def fit_dynamic(be, intensity, sample_name):
    # 1. 归一化
    max_val = np.max(intensity)
    norm_int = intensity / max_val
    
    # 2. 动态寻峰 (scipy.signal.find_peaks)
    # 这里的参数决定了能发现多少个峰
    peaks, properties = find_peaks(norm_int, 
                                   prominence=PEAK_DETECTION_CONFIG['prominence'],
                                   width=PEAK_DETECTION_CONFIG['width'],
                                   distance=PEAK_DETECTION_CONFIG['distance'],
                                   height=PEAK_DETECTION_CONFIG['height'])
    
    n_peaks = len(peaks)
    peak_positions = be[peaks]
    peak_heights = properties['peak_heights']
    
    print(f"[{sample_name}] 检测到 {n_peaks} 个峰，位置(eV): {np.round(peak_positions, 1)}")
    
    if n_peaks == 0:
        return None, 0, max_val

    # 3. 构建初始猜测参数 (p0)
    # Background: [0.1, 0]
    p0 = [0.1, 0] 
    
    # Bounds
    # bg_const, bg_slope
    lb = [-0.5, -0.5]
    ub = [1.0, 0.5]
    
    drift = FITTING_BOUNDS['center_drift']
    w_min, w_max = FITTING_BOUNDS['width_min'], FITTING_BOUNDS['width_max']
    
    for i in range(n_peaks):
        # Initial guess for this peak
        p0.extend([peak_heights[i], peak_positions[i], 1.5]) # Amp, Cen, Wid
        
        # Bounds for this peak
        # Amp: 0 - 2.0
        # Cen: detected +/- drift
        # Wid: 0.5 - 5.0
        lb.extend([0, peak_positions[i] - drift, w_min])
        ub.extend([2.0, peak_positions[i] + drift, w_max])

    # 4. 执行拟合
    model_func = make_multi_gaussian_model(n_peaks)
    
    try:
        popt, pcov = curve_fit(model_func, be, norm_int, p0=p0, bounds=(lb, ub), maxfev=5000)
    except RuntimeError:
        print(f"[{sample_name}] Fit failed (convergence)")
        return None, 0, max_val

    return popt, n_peaks, max_val

# ==========================================
# 4. 绘图函数 (支持任意数量的峰)
# ==========================================
def plot_dynamic_result(ax, be, intensity, name):
    if be is None: return

    popt, n_peaks, max_val = fit_dynamic(be, intensity, name)
    norm_int = intensity / max_val
    plot_config = PLOTTING_CONFIG
    
    # 原始数据
    dc = plot_config['data_point']
    ax.scatter(be, norm_int, c=dc['color'], s=dc['size'], alpha=dc['alpha'], label='Raw Data')
    
    if popt is not None:
        x_eval = np.linspace(np.min(be), np.max(be), 500)
        
        # 计算总拟合曲线
        model_func = make_multi_gaussian_model(n_peaks)
        y_fit = model_func(x_eval, *popt)
        
        fc = plot_config['fit_curve']
        ax.plot(x_eval, y_fit, c=fc['color'], ls=fc['linestyle'], lw=fc['linewidth'], label='Total Fit')
        
        # 绘制背景
        bg = popt[0] + popt[1] * x_eval
        ax.plot(x_eval, bg, 'k:', alpha=0.3, linewidth=1)
        
        # 循环绘制每个子峰
        cmap = plt.get_cmap(plot_config['cmap'])
        colors = [cmap(i) for i in np.linspace(0.2, 0.8, n_peaks)]
        
        for i in range(n_peaks):
            amp = popt[2 + i*3]
            cen = popt[3 + i*3]
            wid = popt[4 + i*3]
            
            y_peak = gaussian(x_eval, amp, cen, wid) + bg
            
            # 填充颜色
            ax.fill_between(x_eval, bg, y_peak, alpha=0.4, color=colors[i],
                            label=f'Peak {i+1} ({cen:.1f} eV)')
            
        ax.set_title(f"{name}\nDetected Peaks: {n_peaks}", 
                    fontsize=plot_config['title_fontsize'], fontweight='bold')
    else:
        ax.set_title(f"{name} (No Peaks Detected)")

    ax.set_xlabel(plot_config['x_label'])
    ax.set_ylabel(plot_config['y_label'])
    ax.set_xlim(*plot_config['x_axis_range'])
    ax.legend(loc='best', fontsize=8, ncol=2) # 分两列显示图例，防止太长
    gc = plot_config['grid']
    ax.grid(gc['visible'], ls=gc['linestyle'], alpha=gc['alpha'])

# ==========================================
# 5. 主程序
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