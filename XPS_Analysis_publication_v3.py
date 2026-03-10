import numpy as np
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib.patheffects as pe
import os
import re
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
    MANUAL_PEAK_CONFIG,
    PEAK_DETECTION_CONFIG,
    FITTING_PARAMS,
    FILE_CONFIG,
    PLOTTING_CONFIG,
    # MANUAL_PEAK_CONFIG,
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
from scipy import sparse
from scipy.sparse.linalg import spsolve

def calculate_shirley_bg(x, y):
    lam = DATA_PROCESSING_CONFIG['baseline_lam']
    p = DATA_PROCESSING_CONFIG['baseline_p']
    niter = DATA_PROCESSING_CONFIG['baseline_niter']

    y = np.asarray(y, dtype=float)
    n = len(y)

    D = sparse.diags([1, -2, 1], [0, 1, 2], shape=(n - 2, n), format='csc')
    w = np.ones(n)

    for _ in range(niter):
        W = sparse.spdiags(w, 0, n, n, format='csc')
        Z = W + lam * (D.T @ D)
        z = spsolve(Z, w * y)
        w = p * (y > z) + (1 - p) * (y <= z)

    return z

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
        peaks = np.array([], dtype=int)

    # ===== 手动补峰 =====
    if MANUAL_PEAK_CONFIG.get('enabled', False):
        manual_centers = MANUAL_PEAK_CONFIG.get('manual_centers', [])
        merge_tol = MANUAL_PEAK_CONFIG.get('merge_tolerance', 0.6)

        peak_pos_auto = be[peaks] if len(peaks) > 0 else np.array([])

        for cen in manual_centers:
            # 如果自动峰里已经有靠近这个位置的峰，就不重复补
            if len(peak_pos_auto) > 0 and np.any(np.abs(peak_pos_auto - cen) <= merge_tol):
                continue

            # 找到最接近手动峰位的那个数据点索引
            idx = np.argmin(np.abs(be - cen))
            peaks = np.append(peaks, idx)

    # 去重 + 按结合能排序
    peaks = np.unique(peaks)
    peak_pos = be[peaks]
    sort_idx = np.argsort(peak_pos)[::-1]   # 如果你想按从大到小 eV 排
    peaks = peaks[sort_idx]

    n_peaks = len(peaks)
    if n_peaks == 0:
        return None, 0, max_val, bg_curve

    peak_pos = be[peaks]
    peak_h = peak_signal[peaks]

    # 避免手动补峰位置处信号太小，导致初始幅值为 0
    peak_h = np.maximum(peak_h, FITTING_PARAMS['min_amplitude_guess'])

    print(f"  [{sample_name}] 检测到 {n_peaks} 个峰: {np.round(peak_pos, 2)} eV")

    p0, lb, ub = [], [], []
    drift = FITTING_PARAMS['center_drift']
    w_min, w_max = FITTING_PARAMS['width_min'], FITTING_PARAMS['width_max']

    for i in range(n_peaks):
        p0.extend([peak_h[i], peak_pos[i], FITTING_PARAMS['initial_width_guess'], FITTING_PARAMS['initial_eta']])
        lb.extend([0, peak_pos[i] - drift, w_min, FITTING_PARAMS['eta_min']])
        ub.extend([2.0, peak_pos[i] + drift, w_max, FITTING_PARAMS['eta_max']])

    model = make_model(n_peaks)
    # weights = 1.0 / (peak_signal ** 2 + 1e-4)
    weights = None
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
    handles, labels = ax.get_legend_handles_labels()

    peak_items = []
    other_items = {}

    for h, lab in zip(handles, labels):
        if ('eV' in lab and '%' in lab) or lab.startswith('peak'):
            peak_items.append((h, lab))
        else:
            other_items[lab] = h

    ordered_handles = [h for h, _ in peak_items]
    ordered_labels = [lab for _, lab in peak_items]

    for lab in ['sum', 'background', 'raw']:
        if lab in other_items:
            ordered_handles.append(other_items[lab])
            ordered_labels.append(lab)

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper right',
            bbox_to_anchor=(1.00, 0.98),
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
    handles, labels = ax.get_legend_handles_labels()

    peak_items = []
    other_items = {}

    for h, lab in zip(handles, labels):
        # 新格式峰标签：例如 "916.0 eV, 17.57%"
        if ('eV' in lab and '%' in lab) or lab.startswith('peak'):
            peak_items.append((h, lab))
        else:
            other_items[lab] = h

    ordered_handles = [h for h, _ in peak_items]
    ordered_labels = [lab for _, lab in peak_items]

    for lab in ['sum', 'background', 'raw']:
        if lab in other_items:
            ordered_handles.append(other_items[lab])
            ordered_labels.append(lab)

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper right',
            bbox_to_anchor=(0.98, 0.98),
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
    handles, labels = ax.get_legend_handles_labels()

    peak_items = []
    other_items = {}

    for h, lab in zip(handles, labels):
        if ('eV' in lab and '%' in lab) or lab.startswith('peak'):
            peak_items.append((h, lab))
        else:
            other_items[lab] = h

    ordered_handles = [h for h, _ in peak_items]
    ordered_labels = [lab for _, lab in peak_items]

    for lab in ['sum', 'background', 'raw']:
        if lab in other_items:
            ordered_handles.append(other_items[lab])
            ordered_labels.append(lab)

    if ordered_handles:
        leg = ax.legend(
            ordered_handles,
            ordered_labels,
            loc='upper right',
            bbox_to_anchor=(0.98, 0.98),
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
            loc='upper right',
            bbox_to_anchor=(0.98, 0.98),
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

def peak_assign_ce3d(cen):
    """
    仅用于 Ce 3d：根据峰位返回 Ce 3d 的经验归属标签
    例如：
    916.0 -> "u''', Ce4+"
    885.0 -> "v', Ce3+"
    """

    assignments = [
        (916.5, "u''', Ce4+"),
        (906.8, "u'', Ce4+"),
        (900.5, "u, Ce4+"),
        (898.0, "u0 / v''', Ce3+ / Ce4+"),
        (888.5, "v'', Ce4+"),
        (885.0, "v', Ce3+"),
        (882.0, "v, Ce4+"),
        (880.5, "v0, Ce3+"),
    ]

    best_label = "unassigned"
    best_diff = 1e9

    for ref_cen, label in assignments:
        diff = abs(cen - ref_cen)
        if diff < best_diff:
            best_diff = diff
            best_label = label

    return best_label


def format_peak_legend_label(cen, area_pct, sample_name="", filename=""):
    """
    只在 Ce 3d 情况下显示：
        916.0 eV (u''', Ce4+), 17.57%
    其他元素显示：
        916.0 eV, 17.57%
    """

    text_to_check = f"{sample_name} {filename}".lower()

    # 只对 Ce 3d 启用特殊标签
    is_ce3d = ("ce3d" in text_to_check) or ("ce 3d" in text_to_check) or ("ce-3d" in text_to_check)

    if is_ce3d:
        assign_text = peak_assign_ce3d(cen)
        return f"{cen:.1f} eV ({assign_text}), {area_pct:.2f}%"
    else:
        return f"{cen:.1f} eV, {area_pct:.2f}%"

def plot_result(ax, be, intensity, sample_name, filename, shift):
    if be is None or len(be) == 0:
        ax.set_title(f"{sample_name} (无数据)")
        return

    be_roi, int_roi = apply_roi(be, intensity)
    if len(be_roi) == 0:
        ax.set_title(f"{sample_name} (ROI 空)")
        return

    popt, n_peaks, max_val, bg_curve = fit_spectrum(be_roi, int_roi, sample_name)
    pc = PLOTTING_CONFIG

    # 统一使用归一化强度
    norm_int = int_roi / max_val if max_val != 0 else int_roi

    # 画 raw
    dp_args = pc['data_point'].copy()
    if 'size' in dp_args:
        dp_args['s'] = dp_args.pop('size')
    dp_args['label'] = 'raw'
    ax.scatter(be_roi, norm_int, **dp_args)

    clean_filename = os.path.basename(filename)
    title_str = f"{sample_name} [{clean_filename}]"

    if popt is not None:
        x_smooth = np.linspace(be_roi.min(), be_roi.max(), 800)

        # 背景插值到平滑网格
        bg_smooth = np.interp(x_smooth, be_roi, bg_curve)

        # 峰模型与总拟合
        model = make_model(n_peaks)
        y_model = model(x_smooth, *popt)    # 仅峰，归一化尺度
        y_fit = y_model + bg_smooth         # 总拟合 = 峰 + 背景

        # 画 background
        bg_style = pc['background_line'].copy()
        bg_style['label'] = 'background'
        ax.plot(x_smooth, bg_smooth, **bg_style)

        # 画 sum
        fit_style = pc['fit_curve'].copy()
        fit_style['label'] = 'sum'
        ax.plot(x_smooth, y_fit, **fit_style)

        # 颜色
        cmap_name = pc.get('peak_cmap', 'Set3')
        cmap = plt.get_cmap(cmap_name)
        if n_peaks == 1:
            colors = [cmap(0.5)]
        else:
            colors = [cmap(v) for v in np.linspace(0.15, 0.85, n_peaks)]

        # 计算每个分峰曲线和面积
        peak_curves = []
        peak_areas = []

        for i in range(n_peaks):
            amp, cen, wid, eta = popt[i * 4:(i + 1) * 4]
            y_peak = pseudo_voigt(x_smooth, amp, cen, wid, eta)   # 归一化尺度
            peak_curves.append(y_peak)

            area = abs(np.trapz(y_peak, x_smooth))
            peak_areas.append(area)

        total_area = sum(peak_areas)

        # 画各分峰，并把面积百分比放进图例
        for i in range(n_peaks):
            amp, cen, wid, eta = popt[i * 4:(i + 1) * 4]
            y_peak = peak_curves[i]
            area_pct = peak_areas[i] / total_area * 100 if total_area > 0 else 0

            ax.fill_between(
                x_smooth,
                bg_smooth,
                bg_smooth + y_peak,
                color=colors[i % len(colors)],
                alpha=pc.get('peak_alpha', 0.55),
                edgecolor=colors[i % len(colors)],
                linewidth=pc.get('peak_edgewidth', 0.8),
                label=format_peak_legend_label(cen, area_pct, sample_name, filename)
            )

        if pc.get('show_title', False):
            ax.set_title(title_str, fontsize=pc.get('title_fontsize', 14), fontweight='bold')
        else:
            ax.set_title('')
    else:
        ax.set_title(f"{title_str} - 未检测到峰")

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
import re
import os

def make_output_figure_name(sample_name, source_txt_path, ext=".png"):
    """
    根据样品名 + 原始 txt 文件名，生成可追溯的输出图片文件名
    例：
    sample_name = "SNDC-NonCrystl-Ce3d"
    source_txt_path = "C:/.../zhangshuning-SNPC-noncrystl.vms.txt"

    输出：
    SNDC-NonCrystl-Ce3d__src-zhangshuning-SNPC-noncrystl.vms.png
    """
    src_base = os.path.basename(source_txt_path)

    # 去掉最后一个 .txt
    if src_base.lower().endswith(".txt"):
        src_base = src_base[:-4]

    # 清理非法文件名字符
    def clean_name(s):
        s = re.sub(r'[\\/:*?"<>|]', '_', s)
        s = s.strip()
        return s

    sample_name_clean = clean_name(sample_name)
    src_base_clean = clean_name(src_base)

    return f"{sample_name_clean}__src-{src_base_clean}{ext}"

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
        base_outfile = PLOTTING_CONFIG['output']['filename']
        output_dir = os.path.dirname(base_outfile)
        output_ext = os.path.splitext(base_outfile)[1] or ".png"

        # 用当前 main() 里已经存在的 input_files 生成可追溯文件名
        src_names = []
        for fp in input_files:
            src_base = os.path.basename(fp)
            if src_base.lower().endswith(".txt"):
                src_base = src_base[:-4]
            src_names.append(src_base)

        src_part = "+".join(src_names)

        outfile_stem = os.path.splitext(os.path.basename(base_outfile))[0]
        outfile_name = f"{outfile_stem}__src-{src_part}{output_ext}"
        outfile = os.path.join(output_dir, outfile_name) if output_dir else outfile_name

        plt.savefig(outfile, dpi=PLOTTING_CONFIG['output'].get('dpi', 300))
        print(f"\nDone! 结果已保存至: {outfile}")
    except Exception as e:
        print(f"\n保存图片失败: {e} (请检查配置文件中的路径是否存在)")

    plt.show()


if __name__ == "__main__":
    main()
