import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import os
import subprocess
from pathlib import Path
import time
import numpy as np
import pandas as pd
from tqdm import tqdm

# --------------------------------------------------
# 0. Prepare environment for ipSAE
# --------------------------------------------------

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

IPSAE_PY = "/home/gaecri/Documents/Projects/Softwares/utils/ipsae.py"


# --------------------------------------------------
# 1. Run ipSAE
# --------------------------------------------------

def _run_single_ipsae_1(task):
    """Ejecuta ipSAE para una fila validada."""
    idx, model_name, json_file, cif_file, pae_cutoff, dist_cutoff, ipsae_py = task
    try:
        subprocess.run(
            [
                "python3",
                str(ipsae_py),
                str(json_file),
                str(cif_file),
                str(pae_cutoff),
                str(dist_cutoff),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        return {"idx": idx, "model_name": model_name, "status": "success"}
    except subprocess.CalledProcessError as exc:
        return {
            "idx": idx,
            "model_name": model_name,
            "status": "error",
            "error": exc.stderr.strip() if exc.stderr else str(exc),
        }


def run_af3_ipsae_1_parallel(
    model_df,
    ipsae_py=IPSAE_PY,
    pae_cutoff=10,
    dist_cutoff=10,
    limit=None,
    max_workers=22,
    skip_existing=True,
):
    """Ejecuta ipSAE en paralelo para las filas de `model_df`."""
    pae_tag = f"{int(pae_cutoff):02d}"
    dist_tag = f"{int(dist_cutoff):02d}"
    subset_df = model_df if limit is None else model_df.head(limit)

    tasks = []
    for idx, row in subset_df.iterrows():
        json_file = row.get("full_data_json_path")
        cif_file = row.get("cif_path")
        model_name = row.get("model_name", f"row_{idx}")

        if pd.isna(json_file) or pd.isna(cif_file):
            print(f"Skipping row {idx} ({model_name}): missing input paths")
            continue

        cif_path = Path(cif_file)
        out_base = cif_path.parent / f"{cif_path.stem}_{pae_tag}_{dist_tag}"
        expected_outputs = [
            out_base.with_suffix(".txt"),
            out_base.with_suffix(".pml"),
            out_base.with_name(f"{out_base.name}_byres.txt"),
        ]

        if skip_existing and all(p.exists() for p in expected_outputs):
            continue

        tasks.append((idx, model_name, json_file, cif_path, pae_cutoff, dist_cutoff, ipsae_py))

    if not tasks:
        print("No pending ipSAE tasks to run.")
        return []

    errors = []
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(_run_single_ipsae_1, t) for t in tasks]
        with tqdm(total=len(futures), desc="ipSAE calculations") as pbar:
            for fut in as_completed(futures):
                res = fut.result()
                if res["status"] == "error":
                    errors.append(res)
                    tqdm.write(f"af3 ipSAE failed for {res['model_name']}: {res['error']}")
                pbar.update(1)

    print(
        f"ipSAE finished: {len(tasks) - len(errors)}/{len(tasks)} succeeded, "
        f"{len(errors)} failed."
    )
    return errors


# --------------------------------------------------
# 2. Append ipSAE output to DataFrame
# --------------------------------------------------

def summarize_ipsae_1_output(txt_path):
    """Resume métricas por par de cadenas ordenadas (ej. 'A-B') desde un .txt de ipSAE."""
    df = pd.read_csv(txt_path, sep=r"\s+", comment="#")
    if df.empty:
        return pd.DataFrame()

    df = df.rename(columns={"Chn1": "chain_1", "Chn2": "chain_2"})
    c1 = df["chain_1"].astype(str)
    c2 = df["chain_2"].astype(str)

    swap = c1 > c2
    df["pair"] = (
        pd.Series(np.where(swap, c2, c1), index=df.index)
        + "-"
        + pd.Series(np.where(swap, c1, c2), index=df.index)
    )

    agg_spec = {}
    for col in ("ipSAE", "pDockQ2", "LIS"):
        if col in df.columns:
            agg_spec[f"{col}_mean"] = (col, "mean")
            agg_spec[f"{col}_min"] = (col, "min")
            agg_spec[f"{col}_max"] = (col, "max")

    if "ipTM_af" in df.columns:
        agg_spec["ipTM_af"] = ("ipTM_af", "first")

    if not agg_spec:
        return pd.DataFrame()

    return df.groupby("pair", as_index=False).agg(**agg_spec)


def _resolve_cutoffs(model_df, cutoffs):
    """Devuelve una lista ordenada de tuplas (pae, dist)."""
    if cutoffs is None or (
        isinstance(cutoffs, (tuple, list))
        and len(cutoffs) == 2
        and cutoffs[0] is None
        and cutoffs[1] is None
    ):
        pattern = re.compile(r"^.+_(\d{2})_(\d{2})\.txt$")
        found = set()
        for _, row in model_df.iterrows():
            folder_path = row.get("folder_path")
            model_name = row.get("model_name")
            if pd.isna(folder_path) or pd.isna(model_name):
                continue
            folder = Path(folder_path)
            if not folder.exists():
                continue
            for txt_file in folder.glob(f"{model_name}_*_*[0-9][0-9].txt"):
                match = pattern.match(txt_file.name)
                if match:
                    found.add((int(match.group(1)), int(match.group(2))))
        return sorted(found)

    if (
        isinstance(cutoffs, (tuple, list))
        and len(cutoffs) == 2
        and all(isinstance(x, (int, float)) for x in cutoffs)
    ):
        return [(int(cutoffs[0]), int(cutoffs[1]))]

    return [(int(p), int(d)) for p, d in cutoffs]


def append_ipsae_1_output(model_df, cutoffs=(10, 10), pair="A-B"):
    """
    Añade columnas `{metric}_{stat}_{pair}_{pae}_{dist}` a `model_df` y devuelve el DataFrame.
    - `cutoffs`: `(pae, dist)`, lista `[(8, 8), (14, 14)]`, o `(None, None)` para detectar existentes.
    - `pair`: `"A-B"` o `["A-B", "A-C", "B-C"]`.
    """
    pairs = [pair] if isinstance(pair, str) else list(pair)
    cutoff_list = _resolve_cutoffs(model_df, cutoffs)
    if not cutoff_list:
        return model_df.copy()

    metrics = ["ipSAE", "pDockQ2", "LIS"]
    stats = ["mean", "min", "max"]
    updates_by_idx = {}

    for idx, row in model_df.iterrows():
        folder_path = row.get("folder_path")
        model_name = row.get("model_name", f"row_{idx}")
        if pd.isna(folder_path):
            continue

        row_dict = {}
        for pae_c, dist_c in cutoff_list:
            pae_tag = f"{pae_c:02d}"
            dist_tag = f"{dist_c:02d}"
            txt_path = Path(folder_path) / f"{model_name}_{pae_tag}_{dist_tag}.txt"

            if not txt_path.exists() or txt_path.stat().st_size == 0:
                continue

            try:
                summary_df = summarize_ipsae_1_output(txt_path)
            except Exception as exc:
                print(f"Skipping row {idx} ({model_name}): failed to parse {txt_path} ({exc})")
                continue

            if summary_df.empty or "pair" not in summary_df.columns:
                continue

            by_pair = summary_df.set_index("pair")
            for current_pair in pairs:
                if current_pair not in by_pair.index:
                    continue
                pair_row = by_pair.loc[current_pair]
                if isinstance(pair_row, pd.DataFrame):
                    pair_row = pair_row.iloc[0]

                suffix = f"{current_pair}_{pae_tag}_{dist_tag}"
                for metric in metrics:
                    for stat in stats:
                        src_col = f"{metric}_{stat}"
                        if src_col in pair_row.index:
                            row_dict[f"{metric}_{stat}_{suffix}"] = pair_row[src_col]

                if "ipTM_af" in pair_row.index:
                    row_dict[f"ipTM_af_{suffix}"] = pair_row["ipTM_af"]

        if row_dict:
            updates_by_idx[idx] = row_dict

    if not updates_by_idx:
        return model_df.copy()

    updates_df = pd.DataFrame.from_dict(updates_by_idx, orient="index")
    out_df = model_df.copy()

    new_cols = [c for c in updates_df.columns if c not in out_df.columns]
    if new_cols:
        out_df = pd.concat(
            [out_df, pd.DataFrame(np.nan, index=out_df.index, columns=new_cols)],
            axis=1,
        )

    for col in updates_df.columns:
        out_df.loc[updates_df.index, col] = updates_df[col]

    return out_df.copy()


# --------------------------------------------------
# Main execution
# --------------------------------------------------

max_workers = 20
base_csv = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/AF3S_ipSAE_full_scores_HDD.csv"
output_csv_path = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/AF3S_ipSAE_full_scores_parallel_HDD.csv"

start_time = time.time()
print("Started:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

# Carga el CSV acumulado si existe para conservar columnas de cutoffs anteriores
source_csv = output_csv_path if Path(output_csv_path).exists() else base_csv
model_df = pd.read_csv(source_csv).reset_index(drop=True)

pae_cutoff = 10
dist_cutoff = 10

# 1. Calcular ipSAE en paralelo
errors = run_af3_ipsae_1_parallel(
    model_df=model_df,
    ipsae_py=IPSAE_PY,
    pae_cutoff=pae_cutoff,
    dist_cutoff=dist_cutoff,
    limit=None,
    max_workers=max_workers,
    skip_existing=True,
)

end_time = time.time()
print("Finished:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
print(
    f"Total execution time: {end_time - start_time:.2f} seconds "
    f"for {max_workers} worker threads and pae_cutoff={pae_cutoff}, dist_cutoff={dist_cutoff}"
)

with open("execution_time_ipSAE.txt", "a") as f:
    f.write(
        f"Total execution time: {end_time - start_time:.2f} seconds "
        f"for {max_workers} worker threads and pae_cutoff={pae_cutoff}, dist_cutoff={dist_cutoff}\n"
    )

# 2. Resumir y anexar métricas (usa (None, None) para recolectar todos los cutoffs existentes en disco)
pae_cutoff = None
dist_cutoff = None

model_df = append_ipsae_1_output(
    model_df=model_df,
    cutoffs=(pae_cutoff, dist_cutoff),
    pair=["A-B", "A-C", "B-C"],
)

# Drop the following columns if they exist
columns_to_drop = [
    "full_data_json_path",
    "summary_json_path",
    "cif_path",
]

model_df = model_df.drop(columns=[c for c in columns_to_drop if c in model_df.columns])

model_df.to_csv(output_csv_path, index=False)
print(f"Updated DataFrame saved to: {output_csv_path}")