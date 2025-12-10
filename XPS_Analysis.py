import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

# 先导入配置
from config import SPECTRUM_CONFIG, FITTING_CONFIG, FILE_CONFIG
from config import PLOTTING_CONFIG  # 这会调用函数生成动态配置
# ==========================================
# 1. 核心解析模块 (使用配置参数)
# ==========================================
def parse_vms_txt(filepath, region_name=SPECTRUM_CONFIG['region_name']):
    """
    Robustly parses Kratos .vms.txt files, handling interleaved data.
    """
    with open(filepath, 'r') as f:
        lines = f.readlines()

    start_idx = -1
    for i, line in enumerate(lines):
        if region_name in line and "1s" in line:
            start_idx = i
            break
    
    if start_idx == -1:
        print(f"Error: Region {region_name} not found in {filepath}")
        return None, None

    data_start_idx = -1
    start_ke = 0
    step = 0.1
    photon_energy = SPECTRUM_CONFIG['photon_energy']
    
    # Search for metadata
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

    if data_start_idx == -1:
        return None, None

    raw_values = []
    buffer_skip = 12 # Skip header stats
    
    for i in range(data_start_idx + buffer_skip, len(lines)):
        line = lines[i].strip()
        if not line: continue
        try:
            val = float(line)
            raw_values.append(val)
        except ValueError:
            break

    raw_values = np.array(raw_values)
    
    if len(raw_values) == 0:
        return None, None

    # De-interleave logic
    set_a = raw_values[0::2]
    set_b = raw_values[1::2]
    intensities = raw_values
    
    if len(set_a) > 10 and len(set_b) > 10:
        mean_a = np.mean(set_a)
        mean_b = np.mean(set_b)
        if mean_a > mean_b * 5:
            intensities = set_a
        elif mean_b > mean_a * 5:
            intensities = set_b

    # Generate Binding Energy Axis
    ke_axis = start_ke + np.arange(len(intensities)) * step
    be_axis = photon_energy - ke_axis
    
    # Sort for processing
    sorted_indices = np.argsort(be_axis)
    return be_axis[sorted_indices], intensities[sorted_indices]

# ==========================================
# 2. 新增：数据预处理与校准模块
# ==========================================
def preprocess_and_calibrate(be, intensity, target_lattice_be=529.2):
    """
    1. 平滑数据以减少噪点干扰峰值定位。
    2. 寻找主峰（晶格氧）位置。
    3. 计算偏移量并校准能量轴。
    """
    if be is None or len(be) == 0:
        return None, None, 0

    # 简单平滑，防止噪点被误判为最高峰
    # window_length must be odd and <= len(x)
    window_len = min(11, len(intensity) if len(intensity) % 2 != 0 else len(intensity)-1)
    if window_len > 3:
        smooth_int = savgol_filter(intensity, window_len, 3)
    else:
        smooth_int = intensity

    # 寻找Lattice Oxygen的主峰 (通常在 528 - 530 eV 之间)
    # 限制搜索范围，避免受高结合能端的杂峰影响
    mask = (be > 524.0) & (be < 530.5)
    
    if np.sum(mask) == 0:
        print("Warning: No data in Lattice Oxygen range (528-530.5 eV). Cannot calibrate.")
        return be, intensity, 0

    # 在限定范围内找最大值索引
    local_indices = np.where(mask)[0]
    local_int = smooth_int[mask]
    peak_idx_local = np.argmax(local_int)
    peak_idx_global = local_indices[peak_idx_local]
    
    measured_peak_pos = be[peak_idx_global]
    
    # 计算校准偏移量 (Shift)
    # Shift = Standard - Measured
    shift = target_lattice_be - measured_peak_pos
    
    calibrated_be = be + shift
    
    return calibrated_be, intensity, shift

# ==========================================
# 3. 拟合逻辑 (使用配置参数)
# ==========================================
def gaussian(x, amp, cen, wid):
    return amp * np.exp(-(x - cen)**2 / (2 * wid**2))

def two_peaks_model(x, a1, c1, w1, a2, c2, w2, const, slope):
    return gaussian(x, a1, c1, w1) + gaussian(x, a2, c2, w2) + const + slope * x

def fit_xps_spectrum(be, intensity, sample_name):
    max_int = np.max(intensity)
    norm_int = intensity / max_int
    
    # 初始猜测 (基于已校准数据)
    # Peak 1 (Lattice): 锁定在 529.2 eV 附近
    # Peak 2 (Vacancy): 预计在 531.0 - 532.0 eV 之间
    p0 = [0.8, 529.2, 0.8,   # Lattice
          0.4, 531.5, 1.2,   # Vacancy
          0.1, 0]            # Background
    
    # 严格的边界限制 (Bounds)
    # Lattice Center: 允许在 529.2 ± 0.3 eV 微调
    # Vacancy Center: 允许在 530.5 - 533.0 eV 之间
    bounds = ([0,   528.9, 0.4,  0,   530.5, 0.5, -1, -1],
              [2.0, 529.5, 1.5,  2.0, 533.0, 3.0,  1,  1])
    
    try:
        popt, pcov = curve_fit(two_peaks_model, be, norm_int, p0=p0, bounds=bounds)
    except RuntimeError:
        print(f"Fit failed for {sample_name}")
        return None

    # 计算面积占比
    area1 = popt[0] * popt[2] * np.sqrt(2 * np.pi) # Lattice Area
    area2 = popt[3] * popt[5] * np.sqrt(2 * np.pi) # Vacancy Area
    
    vacancy_ratio = area2 / (area1 + area2) * 100
    
    return popt, vacancy_ratio, max_int

# ==========================================
# 4. 绘图函数 (使用配置参数)
# ==========================================
def plot_spectrum(ax, be, intensity, name):
    if be is None: 
        return

    res = fit_xps_spectrum(be, intensity, name)
    norm_int = intensity / np.max(intensity)
    
    # 从配置获取绘图参数
    plot_config = PLOTTING_CONFIG
    
    # 画原始数据点
    data_config = plot_config['data_point']
    ax.scatter(be, norm_int, color=data_config['color'], 
               s=data_config['size'], alpha=data_config['alpha'], 
               label=data_config['label'])
    
    if res:
        popt, ratio, _ = res
        x_eval = np.linspace(np.min(be), np.max(be), 500)
        y_fit = two_peaks_model(x_eval, *popt)
        
        # 分量计算
        bg = popt[6] + popt[7]*x_eval
        y_lat = gaussian(x_eval, popt[0], popt[1], popt[2]) + bg
        y_vac = gaussian(x_eval, popt[3], popt[4], popt[5]) + bg
        
        # 绘图 - 使用配置的颜色和样式
        fit_config = plot_config['fit_curve']
        ax.plot(x_eval, y_fit, color=fit_config['color'], 
                linestyle=fit_config['linestyle'], 
                linewidth=fit_config['linewidth'], 
                label=fit_config['label'])
        
        # 分量填充
        colors = plot_config['component_colors']
        ax.fill_between(x_eval, bg, y_lat, alpha=colors['alpha'], 
                        color=colors['lattice'],
                        label=f'Lattice O ({popt[1]:.1f} eV)\nArea: {100-ratio:.1f}%')
        
        ax.fill_between(x_eval, bg, y_vac, alpha=colors['alpha'], 
                        color=colors['vacancy'],
                        label=f'Vacancy O ({popt[4]:.1f} eV)\nArea: {ratio:.1f}%')
        
        ax.set_title(f"{name}\nOxygen Vacancy Ratio: {ratio:.1f}%", 
                    fontsize=plot_config['title_fontsize'], 
                    fontweight=plot_config['title_fontweight'])
    else:
        ax.set_title(f"{name} (Fit Failed)")

    # 坐标轴设置
    ax.set_xlabel(plot_config['x_label'], fontsize=plot_config['label_fontsize'])
    ax.set_ylabel(plot_config['y_label'], fontsize=plot_config['label_fontsize'])
    ax.set_xlim(*plot_config['x_axis_range'])
    
    # 图例和网格
    ax.legend(loc=plot_config['legend_location'], fontsize=plot_config['legend_fontsize'])
    
    grid_config = plot_config['grid']
    ax.grid(grid_config['visible'], linestyle=grid_config['linestyle'], 
            alpha=grid_config['alpha'])

# ==========================================
# 5. 主程序
# ==========================================
def main():
    # 从配置获取文件信息
    input_files = FILE_CONFIG['input_files']
    sample_names = FILE_CONFIG['sample_names']
    
    if len(input_files) != len(sample_names):
        print("Error: Number of input files and sample names must match")
        return
    
    # 读取数据
    data_pairs = []
    for filepath in input_files:
        be_raw, int_raw = parse_vms_txt(filepath)
        data_pairs.append((be_raw, int_raw))
    
    # 预处理与校准
    calibrated_data = []
    shifts = []
    for be_raw, int_raw in data_pairs:
        be_cal, int_cal, shift = preprocess_and_calibrate(be_raw, int_raw)
        calibrated_data.append((be_cal, int_cal))
        shifts.append(shift)
    
    # 打印校准结果
    for i, (name, shift) in enumerate(zip(sample_names, shifts)):
        print(f"校准结果: {name} 偏移 {shift:+.2f} eV")
    
    # 绘图
    plot_config = PLOTTING_CONFIG
    fig, axes = plt.subplots(1, len(input_files), 
                            figsize=plot_config['figure_size'])
    
    if len(input_files) == 1:
        axes = [axes]  # 确保单文件情况也能正确处理
    
    for i, (ax, (be, intensity), name) in enumerate(zip(axes, calibrated_data, sample_names)):
        plot_spectrum(ax, be, intensity, name)
    
    plt.tight_layout()
    plt.savefig(plot_config['output']['filename'], dpi=plot_config['output']['dpi'])
    print(f"分析完成！结果已保存为: {plot_config['output']['filename']}")

if __name__ == "__main__":
    main()