import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

# ==========================================
# 1. 核心解析模块 (保持不变，负责稳健读取数据)
# ==========================================
def parse_vms_txt(filepath, region_name="O 1s"):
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
    photon_energy = 1486.69 # Al K-alpha source
    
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
# 3. 拟合逻辑 (针对校准后的数据优化)
# ==========================================
def gaussian(x, amp, cen, wid):
    return amp * np.exp(-(x - cen)**2 / (2 * wid**2))

def two_peaks_model(x, a1, c1, w1, a2, c2, w2, const, slope):
    return gaussian(x, a1, c1, w1) + gaussian(x, a2, c2, w2) + const + slope * x

def fit_o1s_calibrated(be, intensity, sample_name):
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
# 4. 主程序与绘图
# ==========================================
file_snpc = 'zhangshuning-SNPC.vms.txt'
file_non = 'zhangshuning-SNPC-noncrystl.vms.txt'

# 1. 读取
be_snpc_raw, int_snpc_raw = parse_vms_txt(file_snpc, "O 1s")
be_non_raw, int_non_raw = parse_vms_txt(file_non, "O 1s")

# 2. 预处理与校准 (Calibration Step)
# 强制将主峰对齐到 529.2 eV
be_snpc, int_snpc, shift1 = preprocess_and_calibrate(be_snpc_raw, int_snpc_raw, target_lattice_be=529.2)
be_non, int_non, shift2 = preprocess_and_calibrate(be_non_raw, int_non_raw, target_lattice_be=529.2)

print(f"校准结果: SNPC 偏移 {shift1:+.2f} eV, Non-crystal 偏移 {shift2:+.2f} eV")

# 3. 绘图
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

def plot_final(ax, be, intensity, name):
    if be is None: return

    res = fit_o1s_calibrated(be, intensity, name)
    
    norm_int = intensity / np.max(intensity)
    # 画原始数据点
    ax.scatter(be, norm_int, color='#888888', s=15, alpha=0.6, label='Calibrated Data')
    
    if res:
        popt, ratio, _ = res
        x_eval = np.linspace(np.min(be), np.max(be), 500)
        y_fit = two_peaks_model(x_eval, *popt)
        
        # 分量计算
        bg = popt[6] + popt[7]*x_eval
        y_lat = gaussian(x_eval, popt[0], popt[1], popt[2]) + bg
        y_vac = gaussian(x_eval, popt[3], popt[4], popt[5]) + bg
        
        # 绘图 - 填充颜色
        ax.plot(x_eval, y_fit, 'k--', linewidth=2, label='Total Fit')
        
        # 晶格氧 (Lattice) - 蓝色
        ax.fill_between(x_eval, bg, y_lat, alpha=0.5, color='#4A90E2', 
                        label=f'Lattice O ({popt[1]:.1f} eV)\nArea: {100-ratio:.1f}%')
        
        # 氧空位 (Vacancy) - 橙色/红色
        ax.fill_between(x_eval, bg, y_vac, alpha=0.5, color='#E94E77', 
                        label=f'Vacancy O ({popt[4]:.1f} eV)\nArea: {ratio:.1f}%')
        
        ax.set_title(f"{name}\nOxygen Vacancy Ratio: {ratio:.1f}%", fontsize=12, fontweight='bold')
    else:
        ax.set_title(f"{name} (Fit Failed)")

    ax.set_xlabel("Binding Energy (eV)", fontsize=10)
    ax.set_ylabel("Normalized Intensity (a.u.)", fontsize=10)
    
    # XPS 标准：结合能从高到低排列
    ax.set_xlim(538, 526) 
    ax.legend(loc='upper left', fontsize=9)
    ax.grid(True, linestyle='--', alpha=0.3)

plot_final(axes[0], be_snpc, int_snpc, "SNDC (Untreated)")
plot_final(axes[1], be_non, int_non, "SNDC (Amorphous)")

plt.tight_layout()
plt.savefig("O1s_Calibrated_Final.png", dpi=300)