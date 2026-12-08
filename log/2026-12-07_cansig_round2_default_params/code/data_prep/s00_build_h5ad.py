"""
s00_build_h5ad.py —— 把 3CA 下载的原始文件转成 h5ad（与 CanSig 的构建方式完全相同）

为什么需要这一步
----------------
CanSig 原本用 `ccafetcher.py` 从 3CA 下载 zip 包再转成 h5ad。2026-12-04 核实时，
3ca.csv 里的旧 Dropbox 链接已经失效，3CA 官网改为提供 tar.gz。解压后的目录结构
（Cells.csv / Genes.txt / Exp_data_*.mtx / Samples.csv）与旧 zip 包相同，
所以这里**直接调用 CanSig 自己的 `AnndataDir` 类**来构建 AnnData，保证与 CanSig 一致：
  - 计数矩阵：mtx 转置成 细胞 × 基因，float32；
  - obs：Cells.csv 按 sample/patient 与 Samples.csv 合并（得到 technology 等列）；
  - uns["count_type"]：取矩阵文件名，例如 "Exp_data_UMIcounts" 或 "Exp_data_TPM"，
    CanSig 的预处理会据此判断是 UMI 还是 TPM。

输出文件名沿用 CanSig 配置中的写法：
  Kim_lung.h5ad、Ji_skin.h5ad、Neftel_brain_SmartSeq2.h5ad、Neftel_brain_10X.h5ad

用法
----
  python -I s00_build_h5ad.py <3CA 解压后的 Data_xxx 目录> <输出名前缀，如 Kim_lung> <输出目录>
"""
import sys
import pathlib
import importlib.util

import pandas as pd

# ---- 参数 ------------------------------------------------------------------
CANSIG_REPO = pathlib.Path("<NMFBENCH_ROOT>/code/CanSig-benchmark")
# 来源：CanSig-benchmark main 分支（2026-12-04 克隆），未做任何修改


def load_cansig_fetcher():
    """以模块方式载入 CanSig 的 ccafetcher.py，只为使用其中的 AnndataDir 类。"""
    spec = importlib.util.spec_from_file_location("ccafetcher", CANSIG_REPO / "ccafetcher.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    data_dir = pathlib.Path(sys.argv[1])   # 例如 .../extracted/Data_Kim2020_Lung/Data_Kim2020_Lung
    prefix = sys.argv[2]                   # 例如 Kim_lung
    out_dir = pathlib.Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)

    fetcher = load_cansig_fetcher()

    # 样本层元数据：Samples.csv 在数据目录的根部（Neftel 的两个子目录共用这一份）
    samples = pd.read_csv(data_dir / "Samples.csv")
    print(f"[样本元数据] {data_dir/'Samples.csv'}：{len(samples)} 行，列 = {list(samples.columns)[:8]} ...")

    # 情况 1：数据直接在根目录（Kim、Ji）
    # 情况 2：数据分在子目录（Neftel：10X/ 和 SmartSeq2/）
    candidates = [("", data_dir)] + [("_" + d.name, d) for d in sorted(data_dir.iterdir()) if d.is_dir()]

    n_written = 0
    for suffix, folder in candidates:
        adir = fetcher.AnndataDir(folder)
        if not adir.is_valid():
            continue
        out_path = out_dir / f"{prefix}{suffix}.h5ad"
        if out_path.exists():
            print(f"[跳过] {out_path} 已存在，不覆盖")
            continue
        print(f"[构建] {folder} -> {out_path}")
        adata = adir.create_anndata(samples)
        print(f"        细胞 × 基因 = {adata.n_obs} × {adata.n_vars}；count_type = {adata.uns['count_type']}")
        print(f"        样本数 = {adata.obs['sample'].nunique()}；technology = {adata.obs['technology'].unique().tolist()}")
        print(f"        cell_type 计数：{adata.obs['cell_type'].value_counts().to_dict()}")
        adata.write_h5ad(out_path)
        n_written += 1

    if n_written == 0:
        print("[注意] 没有写出任何文件：目录无效，或输出已存在。")


if __name__ == "__main__":
    main()
