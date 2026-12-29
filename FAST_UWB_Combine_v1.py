#!/usr/bin/env python3
"""
自动合并UWB四个波段，可选频率裁剪，并取N个通道（默认10240），严格保持原始数据不插值。

每个波段只贡献其所属频率范围内的通道（硬编码）:
  UWB-1:    0–950  MHz
  UWB-2:  950–1750 MHz
  UWB-3: 1750–2550 MHz
  UWB-4: 2550–3500 MHz
默认从 3300 MHz 向下取 10240 个通道。

用法：
  python 程序                                        # 默认 3300 向下 10240
  python 程序 -max 3500 -nchan 10240                # 从3500MHz向下取
  python 程序 -min 100  -nchan 10240                # 从100MHz向上取
  python 程序 -o ./myoutput                         # 指定输出目录
  python 程序 ./data -o ./out
  python 程序 -num 20                               # 只处理编号20
  python 程序 -num 101,30,15
  python 程序 -test                                 # 合并后随机抽样验证
  python 程序 -testfits merged.fits ./orig_dir
  python 程序 -clean -o ./out                       # 处理前清空输出目录

中断处理：
  运行中按一次 Ctrl+C  → 在当前安全点退出，清理 .fits.tmp 临时文件
  连按两次 Ctrl+C      → 强制立即退出（.fits.tmp 由下次启动时自动清理）
"""

import os
import sys
import re
import signal
import argparse
import numpy as np
from astropy.io import fits
from datetime import datetime
from collections import defaultdict


BAND_FREQ_RANGES = [
    (0.0,    950.0),   # UWB1
    (950.0,  1750.0),  # UWB2
    (1750.0, 2550.0),  # UWB3
    (2550.0, 3500.0),  # UWB4
]

# 全局中断标记
_INTERRUPTED = False


def print_progress(msg):
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


def _install_signal_handlers():
    """安装 SIGINT / SIGTERM 处理：第一次温和退出，第二次强制退出"""
    def handler(signum, frame):
        global _INTERRUPTED
        sig_name = signal.Signals(signum).name if hasattr(signal, 'Signals') else str(signum)
        if _INTERRUPTED:
            print_progress(f"再次收到 {sig_name}，强制退出！")
            raise KeyboardInterrupt
        _INTERRUPTED = True
        print_progress(f"收到 {sig_name}，将在当前安全点退出（再按一次 Ctrl+C 强制退出）...")
    signal.signal(signal.SIGINT, handler)
    signal.signal(signal.SIGTERM, handler)


def _cleanup_tmp_files(directory):
    """清理目录中遗留的 *.fits.tmp 临时文件"""
    if not os.path.isdir(directory):
        return 0
    n = 0
    for fname in os.listdir(directory):
        if fname.endswith('.fits.tmp'):
            full = os.path.join(directory, fname)
            try:
                os.remove(full)
                n += 1
            except Exception as e:
                print_progress(f"  无法清理 {full}: {e}")
    if n:
        print_progress(f"清理了 {n} 个遗留的 .fits.tmp 临时文件")
    return n


def _cleanup_output_fits(directory):
    """删除目录中所有 .fits 和 .fits.tmp（需用户 -clean 明确触发）"""
    if not os.path.isdir(directory):
        return 0
    n = 0
    for fname in os.listdir(directory):
        if fname.endswith('.fits') or fname.endswith('.fits.tmp'):
            full = os.path.join(directory, fname)
            try:
                os.remove(full)
                n += 1
            except Exception as e:
                print_progress(f"  无法删除 {full}: {e}")
    return n


def detect_data_column(hdu):
    names = hdu[1].data.dtype.names
    if 'DATA' in names:
        return 'DATA'
    elif 'data' in names:
        return 'data'
    raise KeyError("找不到数据列（'DATA'或'data'）")


# ---------------------------------------------------------------------------
# 计算输出通道选择方案
# 返回 (selected_list, freq_out_array)
#   selected_list: [(freq, file_idx, in_ch), ...]  按频率升序
# ---------------------------------------------------------------------------
def _compute_selection(freqs_4bands, eps, f_min, f_max, nchan_target, take_lowest):
    channels = []
    for file_idx in range(4):
        freq_sub = np.asarray(freqs_4bands[file_idx])
        band_lo, band_hi = BAND_FREQ_RANGES[file_idx]
        mask = (freq_sub >= band_lo) & (freq_sub <= band_hi)
        for ch in np.where(mask)[0]:
            channels.append((float(freq_sub[ch]), file_idx, int(ch)))
    if not channels:
        raise ValueError("波段范围内无有效通道")
    channels.sort(key=lambda x: x[0])

    # 按频率重叠分组
    groups = []
    i = 0
    while i < len(channels):
        g = [channels[i]]
        j = i + 1
        while j < len(channels) and channels[j][0] - g[-1][0] < eps:
            g.append(channels[j])
            j += 1
        groups.append(g)
        i = j

    # 重叠区保留文件索引最大的
    selected = [max(g, key=lambda x: x[1]) for g in groups]
    freq_arr = np.array([s[0] for s in selected], dtype=np.float32)

    # 频率裁剪
    mask = np.ones(freq_arr.shape, dtype=bool)
    if f_min is not None:
        mask &= (freq_arr >= f_min)
    if f_max is not None:
        mask &= (freq_arr <= f_max)
    if not np.any(mask):
        raise ValueError("指定频率范围内无有效通道")
    selected = [s for s, m in zip(selected, mask) if m]
    freq_arr = freq_arr[mask]

    # 取 N 个通道
    if len(selected) > nchan_target:
        if take_lowest:
            idx = np.sort(np.argsort(freq_arr)[:nchan_target])
        else:
            idx = np.sort(np.argsort(-freq_arr)[:nchan_target])
        selected = [selected[i] for i in idx]
        freq_arr = freq_arr[idx]

    return selected, freq_arr


def _check_all_freq_same(hdus, nsubint, atol=1e-4):
    """向量化检查所有子积分频率与 sub 0 是否一致（一次性读取整列）"""
    if nsubint <= 1:
        return True
    for fi in range(4):
        try:
            freq_col = hdus[fi][1].data['DAT_FREQ']
        except KeyError:
            return False
        f0 = np.asarray(freq_col[0])
        diffs = np.abs(np.asarray(freq_col) - f0[np.newaxis, :]).max()
        if diffs > atol:
            return False
    return True


def _extract_data_3d(hdus, data_col, sub, per_band_pos, per_band_in_chs,
                     nsamp, npol, target_nchan, data_dtype):
    """为单个子积分提取所有选中通道数据（fancy index 块读）"""
    out = np.empty((nsamp, npol, target_nchan), dtype=data_dtype)
    for fi in range(4):
        pos = per_band_pos[fi]
        if len(pos) == 0:
            continue
        in_chs = per_band_in_chs[fi]
        src = np.asarray(hdus[fi][1].data[data_col][sub])
        if src.ndim == 4:
            src = src[..., 0]
        out[:, :, pos] = src[:, :, in_chs]
    return out


def _extract_aux_2d(hdus, col_name, sub, per_band_pos, per_band_in_chs,
                    target_nchan, npol, dtype):
    out = np.empty((target_nchan, npol), dtype=dtype)
    for fi in range(4):
        pos = per_band_pos[fi]
        if len(pos) == 0:
            continue
        in_chs = per_band_in_chs[fi]
        aux = np.asarray(hdus[fi][1].data[col_name][sub]).reshape(-1, npol)
        out[pos, :] = aux[in_chs, :]
    return out


def _extract_aux_1d(hdus, col_name, sub, per_band_pos, per_band_in_chs,
                    target_nchan, dtype):
    out = np.empty(target_nchan, dtype=dtype)
    for fi in range(4):
        pos = per_band_pos[fi]
        if len(pos) == 0:
            continue
        in_chs = per_band_in_chs[fi]
        arr = np.asarray(hdus[fi][1].data[col_name][sub])
        out[pos] = arr[in_chs]
    return out


# ---------------------------------------------------------------------------
# 合并一个编号组（内存优化版：不累积 data_list，直接写入 new_data）
# ---------------------------------------------------------------------------
def merge_band_group(file1, file2, file3, file4, output_file,
                     f_min=None, f_max=None, nchan_target=10240):
    print_progress(f"处理组: {os.path.basename(file1)[:15]}... → {output_file}")

    hdus = [fits.open(f, memmap=True) for f in [file1, file2, file3, file4]]
    try:
        data_col = detect_data_column(hdus[0])

        nsubint = hdus[0][1].header['NAXIS2']
        nsamp = hdus[0][1].header['NSBLK']
        npol = hdus[0][1].header['NPOL']
        chan_bw = hdus[0][1].header['CHAN_BW']

        for i, h in enumerate(hdus):
            if (h[1].header['NAXIS2'] != nsubint or
                h[1].header['NSBLK'] != nsamp or
                h[1].header['NPOL'] != npol):
                raise ValueError(f"文件{i+1}参数不一致")
        print_progress(f"  子积分={nsubint}, 采样点={nsamp}, 极化={npol}, 带宽={chan_bw} MHz")

        all_colnames = [col.name for col in hdus[0][1].columns]
        orig_dtype = hdus[0][1].data.dtype
        primary_header = hdus[0][0].header.copy()
        table_header = hdus[0][1].header.copy()

        other_columns = {}
        for colname in all_colnames:
            if colname not in (data_col, 'DAT_FREQ', 'DAT_OFFS', 'DAT_SCL', 'DAT_WTS'):
                other_columns[colname] = hdus[0][1].data[colname].copy()

        has_offs = 'DAT_OFFS' in all_colnames
        has_scl = 'DAT_SCL' in all_colnames
        has_wts = 'DAT_WTS' in all_colnames
        eps = chan_bw * 0.5

        # 仅 -min 指定（且无 -max）→ 向上取最低 N 个；否则 → 向下取最高 N 个
        take_lowest = (f_min is not None and f_max is None)
        if take_lowest:
            print_progress(f"  模式: 从 {f_min} MHz 向上取最低 {nchan_target} 个通道")
        else:
            print_progress(f"  模式: 从 {f_max if f_max is not None else 'inf'} MHz 向下取最高 {nchan_target} 个通道")

        data_shape = hdus[0][1].data[data_col].shape
        data_has_extra_dim = (len(data_shape) == 5)
        data_dtype = hdus[0][1].data[data_col].dtype.base
        print_progress(f"  数据 shape: {data_shape}{'（含尾部维度1）' if data_has_extra_dim else ''}")

        print_progress("  检查频率跨子积分一致性 ...")
        same_freq = _check_all_freq_same(hdus, nsubint)
        print_progress(f"  频率跨子积分一致: {same_freq}")

        # --- 用子积分 0 先算 selection，确定 target_nchan ---
        freq0 = [np.asarray(hdus[fi][1].data['DAT_FREQ'][0]) for fi in range(4)]
        sel_0, freq_0 = _compute_selection(
            freq0, eps, f_min, f_max, nchan_target, take_lowest)
        target_nchan = len(sel_0)
        print_progress(f"  最终输出通道数: {target_nchan}")

        # --- 预先构造 new_data（只一份；内存峰值 = 输出大小） ---
        data_shape_out = ((nsamp, npol, target_nchan, 1)
                          if data_has_extra_dim else (nsamp, npol, target_nchan))
        new_dtype = []
        for name in orig_dtype.names:
            field = orig_dtype[name]
            if name == data_col:
                new_dtype.append((name, field.base, data_shape_out))
            elif name == 'DAT_FREQ':
                new_dtype.append((name, field.base, (target_nchan,)))
            elif name == 'DAT_WTS':
                new_dtype.append((name, field.base, (target_nchan,)))
            elif name in ('DAT_OFFS', 'DAT_SCL'):
                new_dtype.append((name, field.base, (target_nchan * npol,)))
            else:
                new_dtype.append((name, field))

        new_data = np.zeros(nsubint, dtype=new_dtype)
        for colname, arr in other_columns.items():
            new_data[colname] = arr

        # -------------------------------------------------------------------
        # 快速路径：所有子积分频率一致 → selection 只算一次，全 sub 复用
        # -------------------------------------------------------------------
        if same_freq:
            sel_file_idx = np.array([s[1] for s in sel_0], dtype=np.int32)
            sel_in_ch = np.array([s[2] for s in sel_0], dtype=np.int32)
            per_band_pos = {}
            per_band_in_chs = {}
            for fi in range(4):
                pos = np.where(sel_file_idx == fi)[0]
                per_band_pos[fi] = pos
                per_band_in_chs[fi] = sel_in_ch[pos]

            print_progress("  逐子积分批量提取数据（直接写入输出）...")
            for sub in range(nsubint):
                if _INTERRUPTED:
                    raise KeyboardInterrupt("用户中断")
                if sub == 0 or (sub + 1) % 50 == 0 or sub == nsubint - 1:
                    print_progress(f"    子积分 {sub + 1}/{nsubint}")

                out_3d = _extract_data_3d(
                    hdus, data_col, sub, per_band_pos, per_band_in_chs,
                    nsamp, npol, target_nchan, data_dtype)
                if data_has_extra_dim:
                    new_data[data_col][sub] = out_3d[..., np.newaxis]
                else:
                    new_data[data_col][sub] = out_3d
                new_data['DAT_FREQ'][sub] = freq_0

                if has_offs:
                    new_data['DAT_OFFS'][sub] = _extract_aux_2d(
                        hdus, 'DAT_OFFS', sub, per_band_pos, per_band_in_chs,
                        target_nchan, npol, np.float32).flatten()
                if has_scl:
                    new_data['DAT_SCL'][sub] = _extract_aux_2d(
                        hdus, 'DAT_SCL', sub, per_band_pos, per_band_in_chs,
                        target_nchan, npol, np.float32).flatten()
                if has_wts:
                    new_data['DAT_WTS'][sub] = _extract_aux_1d(
                        hdus, 'DAT_WTS', sub, per_band_pos, per_band_in_chs,
                        target_nchan, np.float32)

        # -------------------------------------------------------------------
        # 慢路径：频率跨子积分不一致 → 逐子积分重算 selection
        # -------------------------------------------------------------------
        else:
            print_progress("  逐子积分重新计算通道选择（直接写入输出）...")
            for sub in range(nsubint):
                if _INTERRUPTED:
                    raise KeyboardInterrupt("用户中断")
                if sub == 0 or (sub + 1) % 50 == 0 or sub == nsubint - 1:
                    print_progress(f"    子积分 {sub + 1}/{nsubint}")

                freq_sub = [np.asarray(hdus[fi][1].data['DAT_FREQ'][sub])
                            for fi in range(4)]
                sel, freq_out = _compute_selection(
                    freq_sub, eps, f_min, f_max, nchan_target, take_lowest)
                n_cur = len(sel)
                if n_cur != target_nchan:
                    raise ValueError(
                        f"子积分 {sub+1} 输出通道数 ({n_cur}) 与预期 ({target_nchan}) 不一致")

                sel_file_idx = np.array([s[1] for s in sel], dtype=np.int32)
                sel_in_ch = np.array([s[2] for s in sel], dtype=np.int32)
                per_band_pos = {}
                per_band_in_chs = {}
                for fi in range(4):
                    pos = np.where(sel_file_idx == fi)[0]
                    per_band_pos[fi] = pos
                    per_band_in_chs[fi] = sel_in_ch[pos]

                out_3d = _extract_data_3d(
                    hdus, data_col, sub, per_band_pos, per_band_in_chs,
                    nsamp, npol, target_nchan, data_dtype)
                if data_has_extra_dim:
                    new_data[data_col][sub] = out_3d[..., np.newaxis]
                else:
                    new_data[data_col][sub] = out_3d
                new_data['DAT_FREQ'][sub] = freq_out

                if has_offs:
                    new_data['DAT_OFFS'][sub] = _extract_aux_2d(
                        hdus, 'DAT_OFFS', sub, per_band_pos, per_band_in_chs,
                        target_nchan, npol, np.float32).flatten()
                if has_scl:
                    new_data['DAT_SCL'][sub] = _extract_aux_2d(
                        hdus, 'DAT_SCL', sub, per_band_pos, per_band_in_chs,
                        target_nchan, npol, np.float32).flatten()
                if has_wts:
                    new_data['DAT_WTS'][sub] = _extract_aux_1d(
                        hdus, 'DAT_WTS', sub, per_band_pos, per_band_in_chs,
                        target_nchan, np.float32)

        print_progress(f"最终输出通道数: {target_nchan}")

        # -------- 更新主头 --------
        if target_nchan > 0:
            obs_f_min = float(new_data['DAT_FREQ'][0][0])
            obs_f_max = float(new_data['DAT_FREQ'][0][-1])
            primary_header['OBSFREQ'] = (obs_f_min + obs_f_max) / 2.0
            primary_header['OBSBW'] = obs_f_max - obs_f_min
        primary_header['OBSNCHAN'] = target_nchan
        primary_header['FRONTEND'] = 'UWB'
        if 'DM' in primary_header:
            del primary_header['DM']

        new_table_header = table_header.copy()
        for key in list(new_table_header.keys()):
            if key.startswith(('TFORM', 'TZERO', 'TSCAL', 'TDIM')):
                del new_table_header[key]
        new_table_header['NCHAN'] = target_nchan

        new_table = fits.BinTableHDU(data=new_data, header=new_table_header)
        for i, name in enumerate(new_data.dtype.names):
            unit_key = f'TUNIT{i+1}'
            if unit_key in table_header:
                new_table.header[unit_key] = table_header[unit_key]

        new_primary = fits.PrimaryHDU(header=primary_header)

        # -------- 原子写入：先写 .fits.tmp 再 rename --------
        tmp_output_file = output_file + '.tmp'
        print_progress(f"写入文件: {output_file}（临时: {os.path.basename(tmp_output_file)}）")
        try:
            fits.HDUList([new_primary, new_table]).writeto(tmp_output_file, overwrite=True)
            os.replace(tmp_output_file, output_file)
        except BaseException:
            try:
                if os.path.exists(tmp_output_file):
                    os.remove(tmp_output_file)
                    print_progress(f"已清理临时文件: {tmp_output_file}")
            except Exception:
                pass
            raise
        print_progress("完成")
    finally:
        for h in hdus:
            try:
                h.close()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# 随机抽样验证：随机选子积分 + 随机选通道段
# ---------------------------------------------------------------------------
def verify_merged_file(merged_path, original_dir,
                       n_sample_subs=10, n_segments=8, segment_len=64,
                       seed=42):
    rng = np.random.default_rng(seed)
    print_progress(f"验证文件: {merged_path}")
    try:
        basename = os.path.basename(merged_path)
        m = re.search(r'UWB_(\d{4})\.fits$', basename)
        if not m:
            print_progress(f"错误: 无法从文件名提取编号: {basename}")
            return False
        number = m.group(1)

        orig_files = {}
        for band in [1, 2, 3, 4]:
            pattern = f"UWB{band}_{number}.fits"
            found = None
            for f in os.listdir(original_dir):
                if f.endswith(pattern):
                    found = os.path.join(original_dir, f)
                    break
            if not found:
                print_progress(f"错误: 找不到 {pattern}")
                return False
            orig_files[band] = found

        merged_hdu = fits.open(merged_path, memmap=True)
        merged_data_col = detect_data_column(merged_hdu)
        nsub = merged_hdu[1].header['NAXIS2']
        nsamp = merged_hdu[1].header['NSBLK']
        npol = merged_hdu[1].header['NPOL']
        chan_bw = merged_hdu[1].header['CHAN_BW']
        eps = chan_bw * 0.5
        nchan = int(merged_hdu[1].header.get(
            'NCHAN', merged_hdu[1].data['DAT_FREQ'].shape[1]))

        orig_hdus, orig_data_cols = {}, {}
        for band in [1, 2, 3, 4]:
            hdul = fits.open(orig_files[band], memmap=True)
            orig_hdus[band] = hdul
            orig_data_cols[band] = detect_data_column(hdul)
            if (hdul[1].header['NAXIS2'] != nsub or
                hdul[1].header['NSBLK'] != nsamp or
                hdul[1].header['NPOL'] != npol):
                print_progress(f"错误: {orig_files[band]} 维度与合并文件不匹配")
                return False

        if nsub <= n_sample_subs:
            check_subs = list(range(nsub))
        else:
            check_subs = sorted(rng.choice(nsub, size=n_sample_subs, replace=False).tolist())
        print_progress(f"  随机抽样 {len(check_subs)} 个子积分: "
                       f"{check_subs[:20]}{'...' if len(check_subs) > 20 else ''}")

        n_checked = 0
        n_failed = 0
        all_match = True

        for sub in check_subs:
            if _INTERRUPTED:
                print_progress("  验证被中断")
                break

            merged_freqs = np.asarray(merged_hdu[1].data['DAT_FREQ'][sub])
            if not np.all(np.diff(merged_freqs) > 0):
                print_progress(f"  [FAIL] 子积分{sub}: merged 频率非严格升序")
                all_match = False
                n_failed += 1

            if nchan <= segment_len:
                segments = [(0, nchan)]
            else:
                starts = rng.choice(nchan - segment_len + 1,
                                    size=min(n_segments, nchan - segment_len + 1),
                                    replace=False)
                segments = [(int(s), int(s) + segment_len) for s in starts]
                segments.append((0, min(segment_len, nchan)))
                segments.append((max(0, nchan - segment_len), nchan))
                segments = sorted(set(segments))

            orig_freqs_by_band = {
                b: np.asarray(orig_hdus[b][1].data['DAT_FREQ'][sub])
                for b in [1, 2, 3, 4]
            }

            for (c0, c1) in segments:
                for ch in range(c0, c1):
                    freq_m = float(merged_freqs[ch])
                    candidates = []
                    for b in [1, 2, 3, 4]:
                        band_lo, band_hi = BAND_FREQ_RANGES[b - 1]
                        orig_f = orig_freqs_by_band[b]
                        in_range = (orig_f >= band_lo) & (orig_f <= band_hi)
                        if not np.any(in_range):
                            continue
                        diff = np.abs(orig_f - freq_m)
                        diff = np.where(in_range, diff, np.inf)
                        mi = int(np.argmin(diff))
                        if diff[mi] < eps:
                            candidates.append((b, mi))
                    if not candidates:
                        print_progress(
                            f"  [FAIL] 子积分{sub} 通道{ch} 频率{freq_m} "
                            f"在原始数据（合法波段范围）中无匹配")
                        all_match = False
                        n_failed += 1
                        continue
                    chosen_band, chosen_ch = max(candidates, key=lambda x: x[0])

                    src = np.asarray(
                        orig_hdus[chosen_band][1].data[orig_data_cols[chosen_band]][sub, :, :, chosen_ch])
                    if src.ndim == 3:
                        src = src[..., 0]
                    tgt = np.asarray(
                        merged_hdu[1].data[merged_data_col][sub, :, :, ch])
                    if tgt.ndim == 3:
                        tgt = tgt[..., 0]

                    if not np.allclose(src, tgt, rtol=1e-6, atol=1e-6):
                        print_progress(
                            f"  [FAIL] 子积分{sub} 通道{ch} freq={freq_m:.3f} "
                            f"来源=UWB{chosen_band} ch{chosen_ch} 数据不一致")
                        all_match = False
                        n_failed += 1
                    n_checked += 1

            if (sub + 1) % max(1, len(check_subs) // 5) == 0:
                print_progress(f"  已验证子积分 {sub+1}/{nsub}"
                               f"（累计检查 {n_checked} 通道，失败 {n_failed}）")

        for hdul in orig_hdus.values():
            hdul.close()
        merged_hdu.close()

        print_progress(f"验证结果: 检查通道数={n_checked}, 失败数={n_failed}")
        if all_match:
            print_progress(f"验证通过: {merged_path}")
        else:
            print_progress(f"验证失败: {merged_path}")
        return all_match
    except Exception as e:
        print_progress(f"验证过程中出错: {e}")
        import traceback
        traceback.print_exc()
        return False


# ---------------------------------------------------------------------------
# 扫描目录并处理
# ---------------------------------------------------------------------------
def scan_and_process(input_dir, output_dir, f_min=None, f_max=None,
                     nchan_target=10240, number_filter=None, test_mode=False,
                     clean_first=False):
    global _INTERRUPTED          # ← 必须在函数体内第一次使用之前

    # ---- 前置检查 ----
    if not os.path.exists(input_dir):
        print_progress(f"错误: 输入目录不存在: {input_dir}")
        return
    if not os.path.isdir(input_dir):
        print_progress(f"错误: 输入路径不是目录: {input_dir}")
        return
    if not os.access(input_dir, os.R_OK | os.X_OK):
        try:
            import pwd, grp
            st = os.stat(input_dir)
            owner = pwd.getpwuid(st.st_uid).pw_name
            group = grp.getgrgid(st.st_gid).gr_name
            mode = oct(st.st_mode & 0o777)
        except Exception:
            owner = group = '?'; mode = '?'
        print_progress(f"错误: 当前用户无权限读取输入目录")
        print_progress(f"       目录: {input_dir}")
        print_progress(f"       属主: {owner}:{group}, 权限: {mode}")
        print_progress(f"       建议: 用 sudo 运行，或让管理员 chmod a+rX 该目录")
        return

    os.makedirs(output_dir, exist_ok=True)
    if not os.access(output_dir, os.W_OK):
        print_progress(f"错误: 输出目录不可写: {output_dir}")
        return

    # ---- 清理遗留临时文件 ----
    _cleanup_tmp_files(output_dir)
    if clean_first:
        n = _cleanup_output_fits(output_dir)
        print_progress(f"已按 -clean 删除输出目录中的 {n} 个 .fits 文件")

    # ---- 扫描输入 ----
    pattern = re.compile(r'UWB([1-4])_(\d{4})\.fits$', re.IGNORECASE)
    groups = defaultdict(dict)
    for fname in os.listdir(input_dir):
        match = pattern.search(fname)
        if match:
            band = int(match.group(1))
            number = match.group(2)
            groups[number][band] = os.path.join(input_dir, fname)

    if not groups:
        print_progress("未找到任何符合 *UWB[1-4]_xxxx.fits 的文件")
        return

    if number_filter is not None:
        groups = {num: files for num, files in groups.items()
                  if num in number_filter}
        if not groups:
            print_progress(f"未找到指定编号 {sorted(number_filter)} 的组")
            return

    # 按编号从小到大处理
    numbers_sorted = sorted(groups.keys())
    print_progress(f"发现 {len(numbers_sorted)} 个编号组（按编号升序处理）")

    processed_files = []
    for idx, number in enumerate(numbers_sorted, 1):
        if _INTERRUPTED:
            print_progress(f"用户中断，跳过剩余 {len(numbers_sorted) - idx + 1} 个组")
            break

        files = groups[number]
        if len(files) != 4:
            print_progress(
                f"[{idx}/{len(numbers_sorted)}] 警告: 编号 {number} 缺少波段 "
                f"（现有 {sorted(files.keys())}），跳过")
            continue

        print_progress(f"[{idx}/{len(numbers_sorted)}] === 编号 {number} ===")
        file1 = files[1]; file2 = files[2]; file3 = files[3]; file4 = files[4]
        first_name = os.path.basename(file1)
        prefix = first_name.split('UWB1')[0] if 'UWB1' in first_name else ''
        out_fname = f"{prefix}UWB_{number}.fits"
        out_path = os.path.join(output_dir, out_fname)
        try:
            merge_band_group(file1, file2, file3, file4, out_path,
                             f_min, f_max, nchan_target)
            processed_files.append(out_path)
        except KeyboardInterrupt:
            print_progress(f"处理编号 {number} 时被用户中断")
            _INTERRUPTED = True
            break
        except Exception as e:
            print_progress(f"处理编号 {number} 失败: {e}")
            import traceback
            traceback.print_exc()
            continue

    if _INTERRUPTED:
        print_progress(f"已处理 {len(processed_files)}/{len(numbers_sorted)} 个组后被中断")

    if test_mode and processed_files and not _INTERRUPTED:
        print_progress("开始随机抽样验证合并结果 ...")
        n_pass = 0
        for merged_file in processed_files:
            if _INTERRUPTED:
                print_progress("验证被中断")
                break
            ok = verify_merged_file(merged_file, input_dir)
            n_pass += 1 if ok else 0
        print_progress(f"验证汇总: {n_pass}/{len(processed_files)} 通过")


def main():
    parser = argparse.ArgumentParser(
        description="自动合并UWB四个波段，可选频率裁剪，并取N个通道（默认10240）。"
                    "波段范围硬编码: UWB-1:0-950, UWB-2:950-1750, "
                    "UWB-3:1750-2550, UWB-4:2550-3500 MHz。"
    )
    parser.add_argument("input_dir", nargs='?', default='.',
                        help="输入目录（默认当前目录）")
    parser.add_argument("-o", "--output", default=None,
                        help="输出目录（默认 ./combined_<通道数>）")
    parser.add_argument("-min", "--freq_min", type=float, default=None,
                        help="最低频率 (MHz)。若仅指定 -min（无 -max），"
                             "则从该频率向上取最低N个通道。")
    parser.add_argument("-max", "--freq_max", type=float, default=None,
                        help="最高频率 (MHz)。若仅指定 -max（无 -min），"
                             "则从该频率向下取最高N个通道；"
                             "两者都未指定时默认 3300（向下取）。")
    parser.add_argument("-nchan", "--nchan", type=int, default=10240,
                        help="输出通道数（默认10240）")
    parser.add_argument("-num", "--number", type=str, default=None,
                        help="只处理指定编号的组，多个用逗号分隔，如 101,30,15；"
                             "不足4位自动补零（30 → 0030）")
    parser.add_argument("-test", action="store_true",
                        help="合并后随机抽样验证生成的文件")
    parser.add_argument("-testfits", nargs=2, metavar=('FITS_FILE', 'ORIG_DIR'),
                        help="单独验证已合并的FITS文件（随机抽样）")
    parser.add_argument("-clean", action="store_true",
                        help="处理前先删除输出目录中所有 .fits 和 .fits.tmp（需交互确认）")

    args = parser.parse_args()

    # 安装中断处理（必须在任何工作之前）
    _install_signal_handlers()

    if args.testfits:
        merged_file, orig_dir = args.testfits
        verify_merged_file(merged_file, orig_dir)
        return

    f_min = args.freq_min
    f_max = args.freq_max
    if f_min is None and f_max is None:
        f_max = 3300.0
    if f_min is not None and f_max is not None and f_min >= f_max:
        print("错误: freq_min 必须小于 freq_max")
        sys.exit(1)
    if args.nchan <= 0:
        print("错误: nchan 必须为正整数")
        sys.exit(1)

    number_filter = None
    if args.number:
        number_filter = set()
        for tok in args.number.split(','):
            tok = tok.strip()
            if not tok:
                continue
            if tok.isdigit() and len(tok) < 4:
                number_filter.add(tok.zfill(4))
            else:
                number_filter.add(tok)

    output_dir = args.output or f"./combined_{args.nchan}"
    print_progress(f"输出目录: {output_dir}")

    # -clean 二次确认
    if args.clean and os.path.isdir(output_dir):
        n_target = sum(1 for f in os.listdir(output_dir)
                       if f.endswith('.fits') or f.endswith('.fits.tmp'))
        if n_target > 0:
            print(f"警告: -clean 将删除 {output_dir} 中的 {n_target} 个 .fits/.fits.tmp 文件")
            resp = input("确认删除? [y/N]: ").strip().lower()
            if resp != 'y':
                print("已取消")
                return

    scan_and_process(args.input_dir, output_dir, f_min, f_max,
                     args.nchan, number_filter, args.test, args.clean)


if __name__ == "__main__":
    main()