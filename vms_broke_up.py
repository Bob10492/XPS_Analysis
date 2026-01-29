import os

def split_mixed_vamas(filepath):
    """
    读取混合的 VAMAS 文件，并尝试将其按样品拆分。
    假设测量顺序是：Sample 1 (所有元素) -> Sample 2 (所有元素)
    """
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    # 1. 扫描所有 Block 的头部信息
    # VAMAS 格式中，每个 Block 的开始通常都有一个标识行，比如 "O 1s/126"
    # 我们寻找包含元素名称的行来定位 Block
    
    block_indices = []
    block_names = []
    
    # 常见的 XPS 区域名称
    target_regions = ['wide', 'O 1s', 'C 1s', 'Sm 3d', 'Nd 3d', 'Ce 3d']
    
    print(f"正在扫描文件: {filepath} ...")
    
    for i, line in enumerate(lines):
        # 简单的启发式搜索：如果行包含区域名，且看起来像是一个Block头（周围是参数）
        for region in target_regions:
            # 匹配规则：行包含区域名，且行长度较短（防止匹配到正文数据）
            if region in line and len(line) < 50:
                # 进一步确认：往下看几行应该有 "Kratos" 或 日期 或 "XPS" 字样
                context = "".join(lines[i:i+20])
                if "XPS" in context or "Acquired On" in context:
                    block_indices.append(i)
                    block_names.append(line.strip())
                    print(f"  Found Block [{len(block_indices)}]: {line.strip()} at line {i}")
                    break
    
    if not block_indices:
        print("未找到任何可识别的数据块！")
        return

    # 2. 智能分组
    # 假设有两个样品，且测试元素相同。那么 Block 的名称序列应该会出现重复。
    # 例如: [wide, O1s, C1s, Sm3d...] -> [wide, O1s, C1s, Sm3d...]
    # 我们寻找序列的“断点”
    
    split_index = -1
    
    # 策略：找到第二个 'wide' (全谱) 出现的位置，通常标志着第二个样品测试的开始
    wide_count = 0
    for idx, name in enumerate(block_names):
        if 'wide' in name:
            wide_count += 1
            if wide_count == 2:
                split_index = idx
                break
    
    if split_index == -1:
        print("警告：无法自动识别两个样品的分割点（未找到第二个 'wide' 谱图）。")
        print("将尝试直接对半拆分...")
        split_index = len(block_indices) // 2

    # 3. 确定行号分割点
    # Sample 1: 从文件头 到 Sample 2 第一个 Block 的开始前
    # Sample 2: 从 Sample 2 第一个 Block 开始 到 文件尾
    
    # 获取 Sample 2 起始块在原文件中的行号
    # block_indices[split_index] 是第二个样品的起始行
    # 我们需要保留 Header（文件头），通常是前几行
    
    # VAMAS Header 通常在前十几行，直到第一个 Block 开始
    header_end = block_indices[0] 
    header_lines = lines[:header_end]
    
    # 分割点行号
    split_line_no = block_indices[split_index]
    
    # Sample 1 Data
    # 包含：Header + (Block 0 到 Block split-1)
    # 注意：实际上 VAMAS 结构比较松散，我们简单地把文件切成两半可能破坏结构
    # 但对于我们的解析器 parse_vms_txt 来说，只要能找到 Block 就行
    
    # 构造 Sample 1 内容
    # 从头开始，直到 Sample 2 开始前
    sample1_content = lines[:split_line_no]
    
    # 构造 Sample 2 内容
    # Header + Sample 2 的所有 Block
    # 为了让 Sample 2 的文件也能被独立读取，最好把通用的 Header 复制一份过去
    sample2_content = header_lines + lines[split_line_no:]
    
    # 4. 保存文件
    base_name = os.path.splitext(filepath)[0]
    file1 = f"{base_name}_Sample1.vms.txt"
    file2 = f"{base_name}_Sample2.vms.txt"
    
    with open(file1, 'w', encoding='utf-8') as f1:
        f1.writelines(sample1_content)
    
    with open(file2, 'w', encoding='utf-8') as f2:
        f2.writelines(sample2_content)
        
    print("-" * 30)
    print(f"拆分完成！")
    print(f"Sample 1 保存为: {file1} (包含块: {block_names[:split_index]})")
    print(f"Sample 2 保存为: {file2} (包含块: {block_names[split_index:]})")
    print("-" * 30)
    print("建议：请手动检查这两个文件的内容，确认是否正确分割了两个样品的数据。")

if __name__ == "__main__":
    # 在这里填入你上传的混合文件名
    input_file = "ZSN.vms-2.txt" 
    
    if os.path.exists(input_file):
        split_mixed_vamas(input_file)
    else:
        print(f"找不到文件: {input_file}")