import numpy as np
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import platform
import os
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks

# ==========================================
# 0. 强力字体配置模块 (彻底修复乱码)
# ==========================================
def configure_fonts():
    """
    深度修复中文乱码问题。
    策略：优先在系统中寻找宋体文件并强制加载，确保中文显示正常。
    """
    # 1. 解决负号显示为方块的问题
    plt.rcParams['axes.unicode_minus'] = False
    
    # 2. 尝试寻找特定的中文字体文件
    # Windows 下宋体通常是 simsun.ttc
    font_files = [
        r'C:\Windows\Fonts\simsun.ttc',    # Windows 宋体
        r'C:\Windows\Fonts\simhei.ttf',    # Windows 黑体
        r'C:\Windows\Fonts\msyh.ttc',      # Windows 微软雅黑
        '/System/Library/Fonts/STHeiti Light.ttc', # Mac
        '/System/Library/Fonts/PingFang.ttc',      # Mac
    ]
    
    selected_font = None
    
    for fpath in font_files:
        if os.path.exists(fpath):
            try:
                # 加载字体
                prop = fm.FontProperties(fname=fpath)
                # 获取字体在 matplotlib 中的注册名
                font_name = prop.get_name()
                selected_font = font_name
                print(f"  [Font] 成功加载中文字体文件: {fpath} ({font_name})")
                
                # 将其设为默认 Serif 字体
                plt.rcParams['font.family'] = 'serif'
                # 关键：将中文字体放在 Times New Roman 前面，或者单独使用
                # 为了防止乱码，这里我们将中文字体设为首选。
                # 宋体(SimSun)包含的英文本身就是 Serif 风格，满足要求。
                plt.rcParams['font.serif'] = [font_name, 'Times New Roman']
                break
            except Exception as e:
                print(f"  [Font] 加载 {fpath} 失败: {e}")
                continue
                
    if not selected_font:
        print("  [Font] 警告: 未找到标准中文字体文件，尝试使用通用名称回退...")
        # 回退方案
        plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'SimSun', 'Arial']
        plt.rcParams['font.serif'] = ['SimSun', 'Times New Roman', 'SimHei']
        plt.rcParams['font.family'] = 'serif'

configure_fonts()

# ==========================================
# 配置导入模块
# ==========================================
try:
    from config import (
        SPECTRUM_CONFIG, 
        CALIBRATION_CONFIG,
        DATA_PROCESSING_CONFIG, 
        PEAK_DETECTION_CONFIG, 
        FITTING_PARAMS, 
        FILE_CONFIG, 
        PLOTTING_CONFIG
    )
except ImportError:
    # 兼容性后备
    from config_ce import (
        SPECTRUM_CONFIG, 
        CALIBRATION_CONFIG,
        DATA_PROCESSING_CONFIG, 
        PEAK_DETECTION_CONFIG, 
        FITTING_PARAMS, 
        FILE_CONFIG, 
        PLOTTING_CONFIG
    )

# ==========================================
# 1. 核心解析模块 (增强版)
# ==========================================
def parse_vms_txt(filepath, target_region_name):
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    start_idx = -1
    target_lower = target_region_name.lower().replace(" ", "") 
    
    for i, line in enumerate(lines):
        line_clean = line.lower().replace(" ", "")
        if target_lower in line_clean and len(line) < 100:
            if "label" in line.lower(): continue 
            start_idx = i
            break
    
    if start_idx == -1:
        return None, None

    start_ke = 0.0
    step = 0.1 
    photon_energy = SPECTRUM_CONFIG['photon_energy']
    
    header_search_end = min(start_idx + 100, len(lines))
    
    for k in range(start_idx, header_search_end):
        line_str = lines[k]
        if "Step(meV)" in line_str:
            try:
                parts = line_str.split(':')
                val = float(parts[-1].strip())
                step = val / 1000.0 
            except: pass
        
        if "Kinetic Energy" in line_str:
            try:
                start_ke = float(lines[k+1].strip())
            except: 
                try: start_ke = float(lines[k+2].strip())
                except: pass

    data_candidates = []
    current_block = []
    
    for i in range(start_idx + 1, len(lines)):
        line = lines[i].strip()
        
        if len(line) < 50 and '/' in line and any(c.isalpha() for c in line):
            if current_block: data_candidates.append(current_block)
            current_block = []
            break
            
        if not line: 
            if current_block: 
                data_candidates.append(current_block)
                current_block = []
            continue
            
        try:
            val = float(line)
            if -1e5 < val < 1e30: 
                current_block.append(val)
            else:
                if current_block: 
                    data_candidates.append(current_block)
                    current_block = []
        except ValueError:
            if current_block: 
                data_candidates.append(current_block)
                current_block = []

    if current_block: data_candidates.append(current_block)

    if not data_candidates: return None, None
    best_block = max(data_candidates, key=len)
    if len(best_block) < 10: return None, None
    
    raw_values = np.array(best_block)

    intensities = raw_values
    set_a = raw_values[0::2]
    set_b = raw_values[1::2]
    ratio_threshold = DATA_PROCESSING_CONFIG['interleave_check_ratio']
    
    if len(set_a) > 10 and len(set_b) > 10:
        mean_a = np.mean(set_a)
        mean_b = np.mean(set_b)
        if mean_b > 0 and mean_a > mean_b * ratio_threshold: intensities = set_a
        elif mean_a > 0 and mean_b > mean_a * ratio_threshold: intensities = set_b

    if start_ke <= 0:
        start_ke = photon_energy - 100 
    
    ke_axis = start_ke + np.arange(len(intensities)) * step
    be_axis = photon_energy - ke_axis
    
    sorted_indices = np.argsort(be_axis)
    return be_axis[sorted_indices], intensities[sorted_indices]

# ==========================================
# 2. 荷电校正模块
# ==========================================
def calculate_charge_shift(filepath):
    if not CALIBRATION_CONFIG['use_c1s_calibration']:
        return 0.0

    region = CALIBRATION_CONFIG['ref_region_name']
    be, intensity = parse_vms_txt(filepath, region)
    
    if be is None:
        print(f"  [Calibration] 提示: 未找到 {region}，Shift=0。")
        return 0.0

    win_len = DATA_PROCESSING_CONFIG['calibration_smooth_window']
    poly = DATA_PROCESSING_CONFIG['savgol_poly_order']
    
    if len(intensity) <= win_len:
        print(f"  [Calibration] 警告: {region} 点数过少，Shift=0。")
        return 0.0
        
    try: smooth_int = savgol_filter(intensity, win_len, poly)
    except: return 0.0

    cfg_min, cfg_max = CALIBRATION_CONFIG['search_range']
    search_min = min(cfg_min, 275.0)
    search_max = max(cfg_max, 295.0)
    
    mask = (be > search_min) & (be < search_max)
    
    if np.sum(mask) == 0:
        print(f"  [Calibration] 警告: 在 {search_min}-{search_max} eV 范围内未找到数据。")
        return 0.0

    local_be = be[mask]
    local_int = smooth_int[mask]
    
    if len(local_int) == 0: return 0.0
    
    peaks, properties = find_peaks(local_int, prominence=(np.max(local_int) - np.min(local_int)) * 0.1)
    
    if len(peaks) > 0:
        best_idx = peaks[np.argmax(local_int[peaks])]
        measured_pos = local_be[best_idx]
        print(f"  [Calibration] 检测到候选峰: {measured_pos:.2f} eV")
    else:
        peak_idx = np.argmax(local_int)
        measured_pos = local_be[peak_idx]
    
    ref_val = CALIBRATION_CONFIG['ref_energy']
    shift = ref_val - measured_pos
    
    print(f"  [Calibration] {region} 最终锁定: {measured_pos:.2f} eV (标准 {ref_val} eV) -> Shift: {shift:+.2f} eV")
    return shift

# ==========================================
# 3. 预处理 (应用偏移与 ROI)
# ==========================================
def preprocess_target_spectrum(be, intensity, shift_val):
    if be is None: return None, None
    corrected_be = be + shift_val
    
    win_len = DATA_PROCESSING_CONFIG['peak_finding_smooth_window']
    poly = DATA_PROCESSING_CONFIG['savgol_poly_order']
    
    if len(intensity) > win_len:
        try: smooth_int = savgol_filter(intensity, win_len, poly)
        except: smooth_int = intensity
    else: smooth_int = intensity
    
    return corrected_be, smooth_int

def apply_roi(be, intensity):
    roi = SPECTRUM_CONFIG.get('fitting_roi')
    if roi:
        mask = (be >= roi[0]) & (be <= roi[1])
        if np.sum(mask) > 5: 
            return be[mask], intensity[mask]
    return be, intensity

# ==========================================
# 4. Shirley 背底算法
# ==========================================
def calculate_shirley_bg(x, y):
    anchor_win = DATA_PROCESSING_CONFIG['shirley_anchor_window']
    max_iters = DATA_PROCESSING_CONFIG['shirley_max_iters']
    tol = DATA_PROCESSING_CONFIG['shirley_tol']
    
    y = np.maximum(y, 0)
    n = len(y)
    safe_win = max(1, min(anchor_win, n // 5))
    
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
# 5. 动态拟合核心
# ==========================================
def pseudo_voigt(x, amp, cen, wid, eta):
    if wid == 0: wid = 1e-5
    sigma = wid / 2.35482
    g = np.exp(-((x - cen)**2) / (2 * sigma**2))
    l = 1 / (1 + ((x - cen) / (wid / 2))**2)
    return amp * (eta * l + (1 - eta) * g)

def make_model(n_peaks):
    def model(x, *params):
        y = np.zeros_like(x)
        for i in range(n_peaks):
            a, c, w, e = params[i*4 : (i+1)*4]
            y += pseudo_voigt(x, a, c, w, e)
        return y
    return model

def fit_spectrum(be, intensity, sample_name):
    max_val = np.max(intensity)
    if max_val == 0: max_val = 1.0
    norm_int = intensity / max_val
    
    bg_curve = calculate_shirley_bg(be, norm_int)
    peak_signal = np.maximum(norm_int - bg_curve, 0)
    
    try:
        peaks, props = find_peaks(peak_signal, 
                                  prominence=PEAK_DETECTION_CONFIG['prominence'],
                                  width=PEAK_DETECTION_CONFIG['width'],
                                  height=PEAK_DETECTION_CONFIG['height'])
    except: peaks = []
    
    n_peaks = len(peaks)
    
    if n_peaks == 0:
        return None, 0, max_val, bg_curve
        
    peak_pos = be[peaks]
    peak_h = peak_signal[peaks]
    
    print(f"  [{sample_name}] 检测到 {n_peaks} 个峰: {np.round(peak_pos, 1)} eV")

    p0, lb, ub = [], [], []
    drift = FITTING_PARAMS['center_drift']
    w_min, w_max = FITTING_PARAMS['width_min'], FITTING_PARAMS['width_max']
    
    for i in range(n_peaks):
        p0.extend([peak_h[i], peak_pos[i], FITTING_PARAMS['initial_width_guess'], FITTING_PARAMS['initial_eta']])
        lb.extend([0, peak_pos[i]-drift, w_min, FITTING_PARAMS['eta_min']])
        ub.extend([2.0, peak_pos[i]+drift, w_max, FITTING_PARAMS['eta_max']])

    model = make_model(n_peaks)
    weights = 1.0 / (peak_signal**2 + 1e-4)
    
    try:
        popt, _ = curve_fit(model, be, peak_signal, p0=p0, bounds=(lb, ub), sigma=weights, maxfev=FITTING_PARAMS['solver_maxfev'])
    except:
        print(f"  [{sample_name}] 拟合不收敛!")
        return None, 0, max_val, bg_curve
        
    return popt, n_peaks, max_val, bg_curve

# ==========================================
# 6. 绘图与结果输出 (中文修复版)
# ==========================================
def plot_result(ax, be, intensity, sample_name, filename, shift):
    if be is None or len(be) == 0: 
        ax.set_title(f"{sample_name} (无数据)")
        return
    
    be_roi, int_roi = apply_roi(be, intensity)
    if len(be_roi) == 0:
        ax.set_title(f"{sample_name} (ROI 空)")
        return
    
    popt, n_peaks, max_val, bg_curve = fit_spectrum(be_roi, int_roi, sample_name)
    norm_int = int_roi / max_val
    
    pc = PLOTTING_CONFIG
    
    # 兼容性处理
    dp_args = pc['data_point'].copy()
    if 'size' in dp_args: dp_args['s'] = dp_args.pop('size')
    
    # [定制] 原始数据
    dp_args['label'] = '原始数据'
    ax.scatter(be_roi, norm_int, **dp_args)
    
    clean_filename = os.path.basename(filename)
    title_str = f"{sample_name} [{clean_filename}]"
    
    if popt is not None:
        x_smooth = np.linspace(be_roi.min(), be_roi.max(), 500)
        bg_smooth = np.interp(x_smooth, be_roi, bg_curve)
        
        model = make_model(n_peaks)
        y_fit = model(x_smooth, *popt) + bg_smooth
        
        # [定制] 拟合曲线
        bg_style = pc['background_line'].copy()
        bg_style['label'] = 'Shirley 背景'
        ax.plot(x_smooth, bg_smooth, **bg_style)
        
        fit_style = pc['fit_curve'].copy()
        fit_style['label'] = '拟合总谱'
        ax.plot(x_smooth, y_fit, **fit_style)
        
        try: cmap = plt.get_cmap(pc['cmap'])
        except: cmap = plt.get_cmap('viridis')
            
        colors = [cmap(i) for i in np.linspace(0.2, 0.9, n_peaks)]
        
        total_area = 0
        areas = []
        for i in range(n_peaks):
            a, _, w, e = popt[i*4 : (i+1)*4]
            area = a * w * (1.065 + 0.506*e) 
            areas.append(area)
            total_area += area
            
        for i in range(n_peaks):
            a, c, w, e = popt[i*4 : (i+1)*4]
            y_sub = pseudo_voigt(x_smooth, a, c, w, e) + bg_smooth
            ratio = (areas[i]/total_area)*100 if total_area>0 else 0
            
            # [定制] 标签: 数字/单位(Times) + 中文(SimSun)
            label = f'{c:.1f} eV (占比: {ratio:.1f}%)'
            ax.fill_between(x_smooth, bg_smooth, y_sub, color=colors[i], alpha=0.4, label=label)
            
        ax.set_title(title_str, fontsize=pc['title_fontsize'])
    else:
        ax.set_title(f"{title_str} - 未检测到峰")

    ax.set_xlabel("结合能/eV", fontsize=pc['label_fontsize'])
    ax.set_ylabel("相对强度/a.u.", fontsize=pc['label_fontsize'])
    
    if pc['x_axis_range']: ax.set_xlim(pc['x_axis_range'])
    
    # [修改] 使用配置文件中的位置，如果未定义则默认为 'upper left'
    # 注意：这里增加了 fontsize 参数，保持图例字体合适
    loc = pc.get('legend_location', 'upper left')
    ax.legend(loc=loc, fontsize=9)
    ax.grid(**pc['grid'])

# ==========================================
# 7. 主程序入口
# ==========================================
def main():
    input_files = FILE_CONFIG['input_files']
    sample_names = FILE_CONFIG['sample_names']
    target_region = SPECTRUM_CONFIG['region_name']
    
    if not input_files:
        print("Error: 未在配置文件中指定 input_files")
        return

    fig, axes = plt.subplots(len(input_files), 1, figsize=PLOTTING_CONFIG['figure_size'])
    if len(input_files) == 1: axes = [axes]
    elif not isinstance(axes, (list, np.ndarray)): axes = [axes]
    axes = np.array(axes).flatten()
    
    print("=== 开始 XPS 分析流程 (荷电校正模式) ===")
    print("注意：图表标题仅包含文件名，校正偏移量仅在控制台显示。")
    
    for i, (fpath, sname) in enumerate(zip(input_files, sample_names)):
        print(f"\n>> 处理样品: {sname} ({fpath})")
        
        # 1. 计算 C 1s 偏移
        shift = calculate_charge_shift(fpath)
        
        # 2. 读取并处理 目标元素
        be_raw, int_raw = parse_vms_txt(fpath, target_region)
        
        if be_raw is None:
            print(f"   Error: 无法在文件中找到目标区域 {target_region}")
            axes[i].text(0.5, 0.5, f"Region {target_region} not found\nin {fpath}", 
                         ha='center', va='center', transform=axes[i].transAxes)
            axes[i].set_title(sname)
            continue
            
        # 3. 应用偏移
        be_cal, int_smooth = preprocess_target_spectrum(be_raw, int_raw, shift)
        
        # 4. 绘图与拟合
        plot_result(axes[i], be_cal, int_smooth, sname, fpath, shift)
    
    plt.tight_layout()
    
    try:
        outfile = PLOTTING_CONFIG['output']['filename']
        plt.savefig(outfile, dpi=300, bbox_inches='tight')
        print(f"\nDone! 结果已保存至: {outfile}")
    except Exception as e:
        print(f"\n保存图片失败: {e} (请检查配置文件中的路径是否存在)")

if __name__ == "__main__":
    main()