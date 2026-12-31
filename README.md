# FAST_UWB_Combine

用于 500 米口径球面射电望远镜（FAST）超宽带（UWB）数据拼接的 Python 程序。

该程序将 **UWB1、UWB2、UWB3、UWB4** 四个子波段的观测数据合并为连续的宽带数据。根据接收机实测性能（[Performance of FAST with an Ultra-Wide Bandwidth Receiver at 500–3300 MHz](https://doi.org/10.1088/1674-4527/acd58e)），单个观测数据仅贡献其所属频率范围内的通道（硬编码）：

| 子波段 | 频率范围 |
|--------|----------|
| UWB-1  | 500 – 950 MHz |
| UWB-2  | 950 – 1750 MHz |
| UWB-3  | 1750 – 2550 MHz |
| UWB-4  | 2550 – 3300 MHz |

---

## 核心功能

- **自动化文件组识别**：智能识别符合 FAST 命名模式的数据文件
- **频率拼接校准**：精确拼接相邻波段的频谱数据
- **数据裁剪与反转**：按预设截断频率处理各波段数据
- **FITS 格式兼容**：保持标准 FITS 格式，更新所有相关头信息
- **质量验证**：自动验证输出数据完整性和正确性
- **批量处理**：批量处理多个观测数据集

---

## 技术特性

- **语言**：Python 3，依赖 Astropy、NumPy 等标准科学计算库
- **容错机制**：内置安全检查和异常处理，防止数据损坏
- **命令行界面**：提供灵活的参数配置和目录管理
- **输出验证**：自动检查输出文件完整性和数据维度
- **内存映射**：使用 `memmap` 处理大文件，减少内存占用

---

## 处理流程

1. **扫描与分组**：自动识别匹配的文件组
2. **参数提取**：读取频率、带宽、通道数等关键参数
3. **数据处理**：裁剪、反转并校准各波段数据
4. **数据拼接**：沿频率轴拼接四波段数据
5. **头文件更新**：更新 FITS 头文件反映合并后参数
6. **文件生成**：输出合并后的 FITS 文件
7. **质量验证**：验证输出数据完整性和正确性

---

## 使用示例

```bash
# 默认：从 3300 MHz 向下取 10240 个通道
python fast_uwb_combine.py ./orig_dir

# 从 3500 MHz 向下取 10240 个通道
python fast_uwb_combine.py -max 3500 -nchan 10240 ./orig_dir

# 从 100 MHz 向上取 8196 个通道
python fast_uwb_combine.py -min 100 -nchan 8196 ./orig_dir

# 指定输出目录
python fast_uwb_combine.py -o ./out ./orig_dir

# 只处理编号 20
python fast_uwb_combine.py -num 20 ./orig_dir

# 处理多个指定编号
python fast_uwb_combine.py -num 101,30,15 ./orig_dir

# 合并后随机抽样验证
python fast_uwb_combine.py -test ./orig_dir

# 验证已有合并文件
python fast_uwb_combine.py -testfits merged.fits ./orig_dir

# 处理前清空输出目录
python fast_uwb_combine.py -clean -o ./out
```

---

## 系统要求

- **Python 3.9+**

- **Astropy ≥ 5.0**

- **NumPy = 1.24**

- **足够磁盘空间存放中间文件和输出**

---

## 许可与数据政策

- **本项目遵循FAST数据政策，仅供FAST合作者使用。**
  
- **使用时请遵守FAST数据管理政策。**

- **建议在处理关键数据前先用测试数据验证配置。**

- **对于科学发表，请引用相关参考文献。**

---

## 联系与反馈

如有问题或建议，请联系：**liyifeng@ntsc.ac.cn**
