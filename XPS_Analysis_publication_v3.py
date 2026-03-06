import numpy as np
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib.patheffects as pe
import os
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks

# ==========================================
# 0. 强力字体配置模块
# ==========================================
def configure_fonts():
    """
    更稳妥的中文字体配置：
    1. 优先选择支持中文且更容易体现粗体效果的无衬线字体；
    2. 避免把中文轴标题强行放到 serif 体系里，导致粗体不明显；
    3. 保留负号正常显示。
    """
    plt.rcParams['axes.unicode_minus'] = False

    preferred_fonts = [
        r'C:\Windows\Fonts\msyh.ttc',      # Microsoft YaHei
        r'C:\Windows\Fonts\msyhbd.ttc',    # Microsoft YaHei Bold
        r'C:\Windows\Fonts\simhei.ttf',    # SimHei
        r'C:\Windows\Fonts\simsun.ttc',    # SimSun
        '/System/Library/Fonts/PingFang.ttc',
        '/System/Library/Fonts/STHeiti Medium.ttc',
        '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
        '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc',
    ]

    available_names = []
    selected_font_path = None
    for fpath in preferred_fonts:
        if os.path.exists(fpath):
            try:
                prop = fm.FontProperties(fname=fpath)
                font_name = prop.get_name()
                available_names.append(font_name)
                if selected_font_path is None:
                    selected_font_path = fpath
                print(f"  [Font] 检测到可用中文字体: {fpath} ({font_name})")
            except Exception as e:
                print(f"  [Font] 加载 {fpath} 失败: {e}")

    fallback_names = ['Microsoft YaHei', 'SimHei', 'PingFang SC', 'Noto Sans CJK SC', 'Arial Unicode MS', 'DejaVu Sans']
    font_list = available_names + [n for n in fallback_names if n not in available_names]

    # 中文标签更适合无衬线；英文数字仍可正常显示
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = font_list
    plt.rcParams['axes.labelweight'] = 'bold'
    plt.rcParams['font.weight'] = 'normal'

    return selected_font_path


SELECTED_CJK_FONT_PATH = configure_fonts()

plt.rcParams['axes.unicode_minus'] = False


# ==========================================
# 配置导入模块
# ==========================================
from config_O1s import (
    SPECTRUM_CONFIG,
    CALIBRATION_CONFIG,
    DATA_PROCESSING_CONFIG,
    PEAK_DETECTION_CONFIG,
    FITTING_PARAMS,
    FILE_CONFIG,
    PLOTTING_CONFIG,
)



def get_axis_label_fontproperties(pc):
    """
    为坐标轴标题单独构造字体属性。
    这样可以避免 rcParams 在中文粗体上的表现不稳定。
    """
    weight = pc.get('label_fontweight', 'bold')
    size = pc.get('label_fontsize', 18)

    if SELECTED_CJK_FONT_PATH and os.path.exists(SELECTED_CJK_FONT_PATH):
        return fm.FontProperties(fname=SELECTED_CJK_FONT_PATH, weight=weight, size=size)

    family_candidates = plt.rcParams.get('font.sans-serif', ['DejaVu Sans'])
    return fm.FontProperties(family=family_candidates[0], weight=weight, size=size)

# ==========================================
# 1. 核心解析模块
# ==========================================
def parse_vms_txt(filepath, target_region_name):
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    start_idx = -1
    target_lower = target_region_name.lower().replace(" ", "")

    for i, line in enumerate(lines):
        line_clean = line.lower().replace(" ", "")
        if target_lower in line_clean and len(line) < 100:
            if "label" in line.lower():
                continue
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
            except Exception:
                pass

        if "Kinetic Energy" in line_str:
            try:
                start_ke = float(lines[k + 1].strip())
            except Exception:
                try:
                    start_ke = float(lines[k + 2].strip())
                except Exception:
                    pass

    data_candidates = []
    current_block = []

    for i in range(start_idx + 1, len(lines)):
        line = lines[i].strip()

        if len(line) < 50 and '/' in line and any(c.isalpha() for c in line):
            if current_block:
                data_candidates.append(current_block)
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

    if current_block:
        data_candidates.append(current_block)

    if not data_candidates:
        return None, None

    best_block = max(data_candidates, key=len)
    if len(best_block) < 10:
        return None, None

    raw_values = np.array(best_block)
    intensities = raw_values
    set_a = raw_values[0::2]
    set_b = raw_values[1::2]
    ratio_threshold = DATA_PROCESSING_CONFIG['interleave_check_ratio']

    if len(set_a) > 10 and len(set_b) > 10:
        mean_a = np.mean(set_a)
        mean_b = np.mean(set_b)
        if mean_b > 0 and mean_a > mean_b * ratio_threshold:
            intensities = set_a
        elif mean_a > 0 and mean_b > mean_a * ratio_threshold:
            intensities = set_b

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

    try:
        smooth_int = savgol_filter(intensity, win_len, poly)
    except Exception:
        return 0.0

    cfg_min, cfg_max = CALIBRATION_CONFIG['search_range']
    search_min = min(cfg_min, 275.0)
    search_max = max(cfg_max, 295.0)

    mask = (be > search_min) & (be < search_max)
    if np.sum(mask) == 0:
        print(f"  [Calibration] 警告: 在 {search_min}-{search_max} eV 范围内未找到数据。")
        return 0.0

    local_be = be[mask]
    local_int = smooth_int[mask]
    if len(local_int) == 0:
        return 0.0

    peaks, _ = find_peaks(local_int, prominence=(np.max(local_int) - np.min(local_int)) * 0.1)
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
    if be is None:
        return None, None

    corrected_be = be + shift_val
    win_len = DATA_PROCESSING_CONFIG['peak_finding_smooth_window']
    poly = DATA_PROCESSING_CONFIG['savgol_poly_order']

    if len(intensity) > win_len:
        try:
            smooth_int = savgol_filter(intensity, win_len, poly)
        except Exception:
            smooth_int = intensity
    else:
        smooth_int = intensity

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
        if total_area == 0:
            break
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
    if wid == 0:
        wid = 1e-5
    sigma = wid / 2.35482
    g = np.exp(-((x - cen) ** 2) / (2 * sigma ** 2))
    l = 1 / (1 + ((x - cen) / (wid / 2)) ** 2)
    return amp * (eta * l + (1 - eta) * g)


def make_model(n_peaks):
    def model(x, *params):
        y = np.zeros_like(x)
        for i in range(n_peaks):
            a, c, w, e = params[i * 4:(i + 1) * 4]
            y += pseudo_voigt(x, a, c, w, e)
        return y
    return model


def fit_spectrum(be, intensity, sample_name):
    max_val = np.max(intensity)
    if max_val == 0:
        max_val = 1.0
    norm_int = intensity / max_val

    bg_curve = calculate_shirley_bg(be, norm_int)
    peak_signal = np.maximum(norm_int - bg_curve, 0)

    try:
        peaks, props = find_peaks(
            peak_signal,
            prominence=PEAK_DETECTION_CONFIG['prominence'],
            width=PEAK_DETECTION_CONFIG['width'],
            height=PEAK_DETECTION_CONFIG['height']
        )
    except Exception:
        peaks = []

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
        lb.extend([0, peak_pos[i] - drift, w_min, FITTING_PARAMS['eta_min']])
        ub.extend([2.0, peak_pos[i] + drift, w_max, FITTING_PARAMS['eta_max']])

    model = make_model(n_peaks)
    weights = 1.0 / (peak_signal ** 2 + 1e-4)

    try:
        popt, _ = curve_fit(
            model,
            be,
            peak_signal,
            p0=p0,
            bounds=(lb, ub),
            sigma=weights,
            maxfev=FITTING_PARAMS['solver_maxfev']
        )
    except Exception:
        print(f"  [{sample_name}] 拟合不收敛!")
        return None, 0, max_val, bg_curve

    return popt, n_peaks, max_val, bg_curve

# ==========================================
# 6. 论文风格辅助函数
# ==========================================
def apply_publication_style(ax, pc):
    # 四边边框加粗
    for spine in ax.spines.values():
        spine.set_linewidth(pc.get('spine_linewidth', 1.5))
        spine.set_color('black')

    # X轴：仅底部刻度，朝内
    ax.tick_params(
        axis='x',
        which='both',
        direction=pc.get('tick_direction', 'in'),
        bottom=True,
        top=pc.get('show_top_ticks', False),
        labelbottom=True,
        width=pc.get('tick_width', 1.2),
        length=pc.get('tick_length', 5),
        labelsize=pc.get('tick_labelsize', 11)
    )

    # Y轴：默认隐藏刻度和数字，但保留左边框
    show_y_ticks = pc.get('show_y_ticks', False)
    show_y_ticklabels = pc.get('show_y_ticklabels', False)
    ax.tick_params(
        axis='y',
        which='both',
        direction=pc.get('tick_direction', 'in'),
        left=show_y_ticks,
        right=pc.get('show_right_ticks', False),
        labelleft=show_y_ticklabels,
        width=pc.get('tick_width', 1.2),
        length=pc.get('tick_length', 5) if show_y_ticks else 0,
        labelsize=pc.get('tick_labelsize', 11)
    )

    # 加粗坐标轴标题
    ax.xaxis.label.set_fontweight(pc.get('label_fontweight', 'bold'))
    ax.yaxis.label.set_fontweight(pc.get('label_fontweight', 'bold'))

    # 控制坐标区域纵横比，避免图看起来过扁
    try:
        ax.set_box_aspect(pc.get('axes_box_aspect', 0.9))
    except Exception:
        pass

    # 无网格
    ax.grid(False)


def make_ordered_legend(ax, pc, n_peaks=None):
    desired_order = []
    if n_peaks is not None:
        desired_order.extend([f'peak{i+1}' for i in range(n_peaks)])
    else:
        desired_order.extend(['peak1', 'peak2', 'peak3', 'peak4', 'peak5', 'peak6'])

    desired_order.extend(['sum', 'background', 'raw'])

    handles, labels = ax.get_legend_handles_labels()
    label_to_handle = {label: handle for handle, label in zip(handles, labels)}

    ordered_labels = [lab for lab in desired_order if lab in label_to_handle]
    ordered_handles = [label_to_handle[lab] for lab in ordered_labels]

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper left',
            bbox_to_anchor=(0.02, 0.98),
            borderaxespad=0.0,
            fontsize=pc.get('legend_fontsize', 8),
            frameon=False,
            fancybox=False,
            borderpad=0.15,
            handlelength=1.5,
            handletextpad=0.5,
            labelspacing=0.35
        )
        for text in leg.get_texts():
            text.set_fontweight(pc.get('legend_fontweight', 'bold'))
        return leg
    return None
    desired_order = []
    if n_peaks is not None:
        desired_order.extend([f'peak{i+1}' for i in range(n_peaks)])
    else:
        desired_order.extend(['peak1', 'peak2', 'peak3', 'peak4', 'peak5', 'peak6'])

    desired_order.extend(['sum', 'background', 'raw'])

    handles, labels = ax.get_legend_handles_labels()
    label_to_handle = {label: handle for handle, label in zip(handles, labels)}

    ordered_labels = [lab for lab in desired_order if lab in label_to_handle]
    ordered_handles = [label_to_handle[lab] for lab in ordered_labels]

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper left',
            bbox_to_anchor=(0.02, 0.98),
            borderaxespad=0.0,
            fontsize=pc.get('legend_fontsize', 8),
            frameon=False,
            fancybox=False,
            borderpad=0.15,
            handlelength=1.5,
            handletextpad=0.5,
            labelspacing=0.35
        )
        for text in leg.get_texts():
            text.set_fontweight(pc.get('legend_fontweight', 'bold'))
        return leg
    return None
    # 根据实际峰数动态生成顺序，避免 peak6 丢失
    desired_order = []
    if n_peaks is not None:
        desired_order.extend([f'peak{i+1}' for i in range(n_peaks)])
    else:
        desired_order.extend(['peak1', 'peak2', 'peak3', 'peak4', 'peak5', 'peak6'])

    desired_order.extend(['sum', 'background', 'raw'])

    handles, labels = ax.get_legend_handles_labels()
    label_to_handle = {label: handle for handle, label in zip(handles, labels)}

    ordered_labels = [lab for lab in desired_order if lab in label_to_handle]
    ordered_handles = [label_to_handle[lab] for lab in ordered_labels]

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper left',
            bbox_to_anchor=(0.02, 0.98),   # 放回图内左上
            borderaxespad=0.0,
            fontsize=pc.get('legend_fontsize', 8),
            frameon=False,
            fancybox=False,
            borderpad=0.15,
            handlelength=1.5,
            handletextpad=0.5,
            labelspacing=0.35
        )
        for text in leg.get_texts():
            text.set_fontweight(pc.get('legend_fontweight', 'bold'))
        return leg
    return None
    desired_order = ['peak1', 'peak2', 'peak3', 'peak4', 'peak5', 'sum', 'background', 'raw']
    handles, labels = ax.get_legend_handles_labels()
    label_to_handle = {label: handle for handle, label in zip(handles, labels)}
    ordered_labels = [lab for lab in desired_order if lab in label_to_handle]
    ordered_handles = [label_to_handle[lab] for lab in ordered_labels]

    if ordered_handles:
        leg = ax.legend(
            # 
            loc='upper left',
            bbox_to_anchor=(1.02, 1.00),
            fontsize=10,
            frameon=False,
            fancybox=False,
            borderpad=0.2,
            handlelength=1.8,
            handletextpad=0.6
        )
        for text in leg.get_texts():
            text.set_fontweight(pc.get('legend_fontweight', 'bold'))
        return leg
    return None

# ==========================================
# 7. 绘图与结果输出（论文风格版，不自动添加(b)）
# ==========================================
def get_songti_fontproperties(size=None, weight='normal'):
    songti_candidates = [
        r'C:\Windows\Fonts\STZHONGS.TTF',
        r'C:\Windows\Fonts\STSONG.TTF',
        r'C:\Windows\Fonts\simsun.ttc',
        r'C:\Windows\Fonts\SimSun.ttc',
        '/System/Library/Fonts/Supplemental/Songti.ttc',
        '/System/Library/Fonts/STSong.ttc',
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Bold.ttc',
    ]

    for fpath in songti_candidates:
        if os.path.exists(fpath):
            try:
                return fm.FontProperties(fname=fpath, size=size, weight=weight)
            except Exception:
                continue

    return fm.FontProperties(size=size, weight=weight)
    songti_candidates = [
        r'C:\Windows\Fonts\STZHONGS.TTF',
        r'C:\Windows\Fonts\STSONG.TTF',
        r'C:\Windows\Fonts\simsun.ttc',
        r'C:\Windows\Fonts\SimSun.ttc',
        '/System/Library/Fonts/Supplemental/Songti.ttc',
        '/System/Library/Fonts/STSong.ttc',
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Bold.ttc',
    ]

    for fpath in songti_candidates:
        if os.path.exists(fpath):
            try:
                return fm.FontProperties(fname=fpath, size=size, weight=weight)
            except Exception:
                continue

    return fm.FontProperties(size=size, weight=weight)
    """
    优先寻找真正可用于宋体风格且支持较粗显示的字体。
    Windows 下 SimSun 往往没有明显 bold，因此优先尝试更适合的宋体类字体。
    """
    songti_candidates = [
        # Windows 常见宋体/宋体风格字体
        r'C:\Windows\Fonts\STZHONGS.TTF',   # 华文中宋
        r'C:\Windows\Fonts\STSONG.TTF',     # 华文宋体（部分系统有）
        r'C:\Windows\Fonts\simsun.ttc',     # 宋体
        r'C:\Windows\Fonts\SimSun.ttc',

        # macOS
        '/System/Library/Fonts/STHeiti Light.ttc',
        '/System/Library/Fonts/Supplemental/Songti.ttc',
        '/System/Library/Fonts/STSong.ttc',

        # Linux / 思源宋体 / Noto Serif CJK
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Regular.ttc',
        '/usr/share/fonts/truetype/noto/NotoSerifCJK-Bold.ttc',
    ]

    for fpath in songti_candidates:
        if os.path.exists(fpath):
            try:
                return fm.FontProperties(fname=fpath, size=size, weight=weight)
            except Exception:
                continue

    return fm.FontProperties(size=size, weight=weight)
    songti_candidates = [
        r'C:\Windows\Fonts\simsun.ttc',
        r'C:\Windows\Fonts\SimSun.ttc',
        '/System/Library/Fonts/STSong.ttc',
        '/System/Library/Fonts/Supplemental/Songti.ttc',
    ]
    for fpath in songti_candidates:
        if os.path.exists(fpath):
            return fm.FontProperties(fname=fpath, size=size, weight=weight)
    return fm.FontProperties(size=size, weight=weight)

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

    # 原始数据点：空心黑边圆点
    dp_args = pc['data_point'].copy()
    if 'size' in dp_args:
        dp_args['s'] = dp_args.pop('size')
    dp_args['label'] = 'raw'
    ax.scatter(be_roi, norm_int, **dp_args)

    clean_filename = os.path.basename(filename)
    title_str = f"{sample_name} [{clean_filename}]"

    if popt is not None:
        x_smooth = np.linspace(be_roi.min(), be_roi.max(), 600)
        bg_smooth = np.interp(x_smooth, be_roi, bg_curve)

        model = make_model(n_peaks)
        y_fit = model(x_smooth, *popt) + bg_smooth

        # 背景线
        bg_style = pc['background_line'].copy()
        bg_style['label'] = 'background'
        ax.plot(x_smooth, bg_smooth, **bg_style)

        # 总拟合曲线
        fit_style = pc['fit_curve'].copy()
        fit_style['label'] = 'sum'
        ax.plot(x_smooth, y_fit, **fit_style)

        cmap_name = pc.get('peak_cmap', 'Set3')
        cmap = plt.get_cmap(cmap_name)
        if n_peaks == 1:
            colors = [cmap(0.5)]
        else:
            colors = [cmap(v) for v in np.linspace(0.15, 0.85, n_peaks)]

        total_area = 0.0
        areas = []
        for i in range(n_peaks):
            a, _, w, e = popt[i * 4:(i + 1) * 4]
            area = a * w * (1.065 + 0.506 * e)
            areas.append(area)
            total_area += area

        for i in range(n_peaks):
            a, c, w, e = popt[i * 4:(i + 1) * 4]
            y_component = pseudo_voigt(x_smooth, a, c, w, e)
            y_sub = y_component + bg_smooth
            ratio = (areas[i] / total_area) * 100 if total_area > 0 else 0

            ax.fill_between(
                x_smooth,
                bg_smooth,
                y_sub,
                color=colors[i],
                alpha=pc.get('peak_alpha', 0.75),
                edgecolor=colors[i],
                linewidth=pc.get('peak_edgewidth', 0.8),
                label=f'peak{i + 1}'
            )

            if pc.get('show_peak_ratio_text', True):
                peak_height = pseudo_voigt(np.array([c]), a, c, w, e)[0]
                text_y = np.interp(c, x_smooth, bg_smooth) + 0.55 * peak_height
                ax.text(
                    c,
                    text_y,
                    f'{ratio:.2f}%',
                    ha='center',
                    va='center',
                    fontsize=pc.get('peak_ratio_fontsize', 10),
                    fontweight='bold'
                )

        if pc.get('show_title', False):
            ax.set_title(title_str, fontsize=pc.get('title_fontsize', 14), fontweight='bold')
        else:
            ax.set_title('')
    else:
        ax.set_title(f"{title_str} - 未检测到峰")

    # label_fp = get_axis_label_fontproperties(pc)
    label_fp = get_songti_fontproperties(
        size=pc.get('label_fontsize', 10),
        weight=pc.get('label_fontweight', 'bold')
    )

    xlabel_obj = ax.set_xlabel(
        pc.get('x_label', '结合能/eV'),
        fontproperties=label_fp,
        labelpad=8
    )

    ylabel_obj = ax.set_ylabel(
        pc.get('y_label', '强度/a.u.'),
        fontproperties=label_fp,
        labelpad=10
    )

    # 如果字体本身没有真正 bold，就用描边做“视觉加粗”
    xlabel_obj.set_path_effects([
        pe.withStroke(linewidth=0.6, foreground='black')
    ])
    ylabel_obj.set_path_effects([
        pe.withStroke(linewidth=0.6, foreground='black')
    ])

    if pc.get('x_axis_range'):
        ax.set_xlim(pc['x_axis_range'])

    apply_publication_style(ax, pc)
    make_ordered_legend(ax, pc, n_peaks=n_peaks if popt is not None else None)

# ==========================================
# 8. 主程序入口
# ==========================================
def main():
    input_files = FILE_CONFIG['input_files']
    sample_names = FILE_CONFIG['sample_names']
    target_region = SPECTRUM_CONFIG['region_name']

    if not input_files:
        print("Error: 未在配置文件中指定 input_files")
        return

    fig, axes = plt.subplots(len(input_files), 1, figsize=PLOTTING_CONFIG['figure_size'])
    if len(input_files) == 1:
        axes = [axes]
    elif not isinstance(axes, (list, np.ndarray)):
        axes = [axes]
    axes = np.array(axes).flatten()

    print("=== 开始 XPS 分析流程 (论文风格版，不自动添加(b)) ===")

    for i, (fpath, sname) in enumerate(zip(input_files, sample_names)):
        print(f"\n>> 处理样品: {sname} ({fpath})")

        shift = calculate_charge_shift(fpath)
        be_raw, int_raw = parse_vms_txt(fpath, target_region)

        if be_raw is None:
            print(f"   Error: 无法在文件中找到目标区域 {target_region}")
            axes[i].text(
                0.5, 0.5,
                f"Region {target_region} not found\nin {fpath}",
                ha='center', va='center', transform=axes[i].transAxes
            )
            axes[i].set_title(sname)
            continue

        be_cal, int_smooth = preprocess_target_spectrum(be_raw, int_raw, shift)
        plot_result(axes[i], be_cal, int_smooth, sname, fpath, shift)

    plt.tight_layout(pad=0.8)

    try:
        outfile = PLOTTING_CONFIG['output']['filename']
        plt.savefig(outfile, dpi=PLOTTING_CONFIG['output'].get('dpi', 300))
        print(f"\nDone! 结果已保存至: {outfile}")
    except Exception as e:
        print(f"\n保存图片失败: {e} (请检查配置文件中的路径是否存在)")

    plt.show()


if __name__ == "__main__":
    main()
